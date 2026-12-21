"""FastAPI application: static SPA + REST + WebSocket. See docs/engine/UI.md for the endpoint list."""
from __future__ import annotations

import asyncio
import json
import mimetypes
import os
import time
import uuid

from fastapi import Body, FastAPI, File, HTTPException, Query, UploadFile, WebSocket, WebSocketDisconnect
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles

from . import layers as L
from .bridge import Bridge, RuntimeUnavailable, jsonable, make_bridge

UI_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'ui')
mimetypes.add_type('text/javascript', '.mjs')
mimetypes.add_type('text/javascript', '.js')
mimetypes.add_type('application/geo+json', '.geojson')
VERSION = '0.1.0'

RUN_LAYERS = [  # per-run layers produced by the engine (scope 'run'); url filled with the selected run id
    dict(id='candidates', title='Candidate trajectories (colour = family)', group='Engine results', evidence='modelled',
         visible=True, style={'kind': 'family_lines', 'width': 1.4}, path='trajectories.geojson'),
    dict(id='resting', title='Resting locations: accepted / rejected', group='Engine results', evidence='modelled',
         visible=True, style={'kind': 'resting'}, path='resting.geojson'),
    dict(id='density', title='Resting-location probability density', group='Engine results', evidence='modelled',
         visible=False, style={'kind': 'heatmap'}, path='resting.geojson'),
    dict(id='particles', title='Live particles (latest stage)', group='Engine results', evidence='modelled',
         visible=True, style={'kind': 'particles'}, path='particles.geojson'),
]


def _err(e: Exception):
    if isinstance(e, RuntimeUnavailable):
        return HTTPException(503, str(e))
    if type(e).__name__ == 'DataMissing':          # mh370engine.runtime.api.DataMissing: caches not built yet
        return HTTPException(409, str(e))
    if isinstance(e, KeyError):
        return HTTPException(404, f'not found: {e}')
    if isinstance(e, ValueError):
        return HTTPException(422, str(e))
    return HTTPException(500, f'{type(e).__name__}: {e}')


def _call(fn, *a, **kw):
    try:
        return fn(*a, **kw)
    except HTTPException:
        raise
    except Exception as e:  # map to HTTP status
        raise _err(e)


def _valid_geojson(d) -> dict:
    if not isinstance(d, dict):
        raise ValueError('GeoJSON must be an object')
    if d.get('type') == 'Feature':
        d = {'type': 'FeatureCollection', 'features': [d]}
    if d.get('type') != 'FeatureCollection' or not isinstance(d.get('features'), list):
        raise ValueError('expected a GeoJSON FeatureCollection or Feature')
    ok = {'Point', 'MultiPoint', 'LineString', 'MultiLineString', 'Polygon', 'MultiPolygon'}
    for f in d['features']:
        g = f.get('geometry') or {}
        if f.get('type') != 'Feature' or g.get('type') not in ok or 'coordinates' not in g:
            raise ValueError('every feature needs a Point/Line/Polygon geometry')
        p = f.setdefault('properties', {}) or {}
        f['properties'] = p
        if p.get('evidence') not in L.EVIDENCE_CLASSES:
            p['evidence'] = 'speculative'  # user-imported geometry: hypothesis until stated otherwise
    return d


def create_app(store: str | None = None, fixture: str | None = None, bridge: Bridge | None = None,
               imports_dir: str | None = None) -> FastAPI:
    app = FastAPI(title='MH370 engine UI server', version=VERSION, docs_url='/api/docs', openapi_url='/api/openapi.json')
    B = bridge or make_bridge(store, fixture)
    app.state.bridge = B
    imports_dir = imports_dir or os.path.join(L.ROOT, 'runs', 'ui_imports')
    imports: dict[str, dict] = {}
    if os.path.isdir(imports_dir):
        for fn in os.listdir(imports_dir):
            if fn.endswith('.geojson'):
                try:
                    imports[fn[:-8]] = json.load(open(os.path.join(imports_dir, fn)))
                except ValueError:
                    pass

    # ------------------------------------------------------------------ meta
    @app.get('/api/health')
    def health():
        return {'ok': True, 'version': VERSION, 'runtime': B.mode}

    @app.get('/api/info')
    def info():
        return {'version': VERSION, 'runtime': B.info(), 'evidence_classes': L.EVIDENCE_CLASSES,
                'coverage_classes': {'confirmed': 'confirmed sonar/bathymetry coverage',
                                     'traced_derived': 'traced from published maps',
                                     'nominal': 'nominal boundary (box/outline, not swaths)',
                                     'estimated': 'estimated from ship positions (AIS)',
                                     'known_gap': 'known gap / reported but unmapped'},
                'time_origin': '2014-03-07T00:00:00Z (t in seconds)'}

    # ------------------------------------------------------------------ layers
    @app.get('/api/layers')
    def list_layers():
        out = L.catalogue()
        for r in RUN_LAYERS:
            out.append({**{k: v for k, v in r.items() if k != 'path'}, 'scope': 'run',
                        'url': '/api/runs/{run_id}/' + r['path']})
        for k, d in imports.items():
            out.append(dict(id='import:' + k, title=d.get('name') or f'Imported: {k}', group='Imported', evidence='speculative',
                            visible=True, scope='static', style={'kind': 'generic', 'color': '#d53f8c'},
                            url=f'/api/imports/{k}'))
        return out

    @app.get('/api/layers/{layer_id}')
    def get_layer(layer_id: str, alt_ft: float | None = Query(None, ge=0, le=50000)):
        try:
            return JSONResponse(L.build(layer_id, alt_ft=alt_ft))
        except KeyError:
            raise HTTPException(404, f'unknown layer {layer_id}')

    @app.get('/api/evidence/bto')
    def bto_table():
        return [dict(obs_id=a[0], t=a[1], bto_us=a[2], sigma_us=a[3], label=a[5]) for a in L.BTO_ARCS]

    # ------------------------------------------------------------------ geojson import / export
    @app.post('/api/geojson/import')
    async def import_geojson(file: UploadFile | None = File(None), name: str | None = Query(None)):
        if file is None:
            raise HTTPException(422, 'upload a .geojson file as multipart field "file"')
        raw = await file.read()
        if len(raw) > 50e6:
            raise HTTPException(413, 'file too large (50 MB max)')
        try:
            d = _valid_geojson(json.loads(raw))
        except ValueError as e:
            raise HTTPException(422, str(e))
        k = time.strftime('%Y%m%d%H%M%S') + '-' + uuid.uuid4().hex[:6]
        d['name'] = name or os.path.basename(file.filename or k)
        imports[k] = d
        os.makedirs(imports_dir, exist_ok=True)
        json.dump(d, open(os.path.join(imports_dir, k + '.geojson'), 'w'))
        return {'id': 'import:' + k, 'url': f'/api/imports/{k}', 'features': len(d['features']), 'name': d['name']}

    @app.get('/api/imports/{k}')
    def get_import(k: str):
        if k not in imports:
            raise HTTPException(404, 'no such import')
        return imports[k]

    @app.delete('/api/imports/{k}')
    def del_import(k: str):
        if imports.pop(k, None) is None:
            raise HTTPException(404, 'no such import')
        p = os.path.join(imports_dir, k + '.geojson')
        if os.path.exists(p):
            os.remove(p)
        return {'deleted': k}

    @app.get('/api/export/geojson')
    def export_geojson(layers: str = Query('flight_track,bto_arcs,viirs,cov_confirmed,cov_traced'),
                       run_id: str | None = None):
        feats = []
        for lid in [x for x in layers.split(',') if x]:
            if lid in L.LAYERS:
                d = L.build(lid)
            elif lid.startswith('import:') and lid[7:] in imports:
                d = imports[lid[7:]]
            elif run_id and lid in ('candidates', 'resting', 'particles'):
                d = _call({'candidates': B.trajectories_geojson, 'resting': B.resting, 'particles': B.particles}[lid], run_id)
            else:
                raise HTTPException(404, f'unknown layer {lid}')
            for f in d['features']:
                feats.append({**f, 'properties': {**f.get('properties', {}), 'layer': lid}})
        body = {'type': 'FeatureCollection', 'name': 'MH370 engine UI export', 'features': feats,
                'properties': {'exported': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'layers': layers,
                               'run_id': run_id, 'fixture': B.fixture}}
        return Response(json.dumps(jsonable(body)), media_type='application/geo+json',
                        headers={'Content-Disposition': 'attachment; filename="mh370_export.geojson"'})

    # ------------------------------------------------------------------ configs
    @app.get('/api/schema')
    def schema():
        return _call(B.schema)

    @app.get('/api/presets')
    def presets():
        return _call(B.presets)

    @app.get('/api/presets/{pid}')
    def preset(pid: str):
        return _call(B.load_preset, pid)

    @app.post('/api/validate')
    def validate(config: dict = Body(..., embed=True)):
        return {'errors': _call(B.validate, config)}

    @app.get('/api/drafts')
    def drafts():
        return B.list_drafts()

    @app.post('/api/drafts')
    def new_draft(config: dict = Body(..., embed=True)):
        return _call(B.save_draft, config)

    @app.get('/api/drafts/{draft_id}')
    def get_draft(draft_id: str):
        return _call(B.get_draft, draft_id)

    @app.put('/api/drafts/{draft_id}')
    def put_draft(draft_id: str, config: dict = Body(..., embed=True)):
        return _call(B.save_draft, config, draft_id)

    # ------------------------------------------------------------------ experiments & runs
    @app.get('/api/experiments')
    def experiments():
        return _call(B.experiments)

    @app.post('/api/experiments')
    def create_experiment(config: dict = Body(..., embed=True)):
        """Validate and launch (runtime creates the experiment row + runs and spawns workers)."""
        return {'run_ids': _call(B.launch, config)}

    @app.get('/api/experiments/{exp_id}')
    def experiment(exp_id: str):
        return _call(B.experiment, exp_id)

    @app.post('/api/runs/{run_id}/{action}')
    def control(run_id: str, action: str):
        if action not in ('start', 'pause', 'resume', 'stop'):
            raise HTTPException(404, 'action must be start|pause|resume|stop')
        return _call(B.control, run_id, action)

    @app.get('/api/runs/{run_id}')
    def run(run_id: str):
        return _call(B.run, run_id)

    @app.get('/api/runs/{run_id}/stages')
    def stages(run_id: str):
        return _call(B.stages, run_id)

    @app.get('/api/runs/{run_id}/analyses')
    def analyses(run_id: str, kind: str | None = None):
        return _call(B.analyses, run_id, kind)

    @app.get('/api/runs/{run_id}/particles.geojson')
    def particles(run_id: str, stage: int | None = None):
        return _call(B.particles, run_id, stage)

    @app.get('/api/runs/{run_id}/trajectories')
    def trajectories(run_id: str, kind: str | None = None, family: str | None = None, limit: int = Query(200, le=5000)):
        return _call(B.trajectories, run_id, kind, family, limit)

    @app.get('/api/runs/{run_id}/trajectories.geojson')
    def trajectories_geojson(run_id: str, kind: str | None = None, family: str | None = None,
                             limit: int = Query(200, le=2000)):
        return _call(B.trajectories_geojson, run_id, kind, family, limit)

    @app.get('/api/runs/{run_id}/resting.geojson')
    def resting(run_id: str):
        return _call(B.resting, run_id)

    @app.get('/api/runs/{run_id}/trajectories/{traj_id}')
    def history(run_id: str, traj_id: str):
        return _call(B.history, run_id, traj_id)

    @app.get('/api/runs/{run_id}/export.geojson')
    def run_export(run_id: str):
        return Response(json.dumps(_call(B.export_geojson, run_id)), media_type='application/geo+json',
                        headers={'Content-Disposition': f'attachment; filename="run_{run_id}.geojson"'})

    @app.get('/api/compare')
    def compare(run_ids: str = Query(..., description='comma-separated run ids')):
        return _call(B.compare, [r for r in run_ids.split(',') if r])

    @app.get('/api/events')
    def events(after: int = 0, run_id: str | None = None, limit: int = Query(500, le=5000)):
        return _call(B.events_since, after, run_id, limit)

    @app.get('/api/resources')
    def resources(run_id: str | None = None, n: int = Query(60, le=2000)):
        return _call(B.resources, run_id, n)

    # ------------------------------------------------------------------ live feed
    @app.websocket('/ws/live')
    async def live(ws: WebSocket):
        """Pushes {'type':'hello'} then, every ~0.5 s, new store events ({'type':'event', ...}); after 'stage' and
        'discovery' events a fresh particle snapshot ({'type':'particles', geojson}) for the subscribed run; and
        every 2 s a run status ({'type':'status', run}). Client may send {"run_id": "..."} to (re)subscribe."""
        await ws.accept()
        run_id = ws.query_params.get('run_id')
        after = int(ws.query_params.get('after', 0))
        await ws.send_json({'type': 'hello', 'runtime': B.info()})
        if B.mode == 'unavailable':
            await ws.send_json({'type': 'unavailable', 'message': B.message})
        last_status = 0.0
        try:
            while True:
                try:
                    msg = await asyncio.wait_for(ws.receive_json(), timeout=0.5)
                    if isinstance(msg, dict) and 'run_id' in msg:
                        run_id = msg['run_id'] or None
                        await ws.send_json({'type': 'subscribed', 'run_id': run_id})
                except asyncio.TimeoutError:
                    pass
                if B.mode == 'unavailable':
                    continue
                try:
                    evs = await asyncio.to_thread(B.events_since, after, run_id, 200)
                except Exception as e:
                    await ws.send_json({'type': 'error', 'message': str(e)})
                    await asyncio.sleep(2)
                    continue
                need_particles = False
                for e in evs:
                    after = max(after, int(e.get('id', after)))
                    await ws.send_json({'type': 'event', 'event': e, 'fixture': B.fixture})
                    need_particles |= e.get('type') in ('stage', 'discovery')
                if run_id and need_particles:
                    p = await asyncio.to_thread(B.particles, run_id)
                    await ws.send_json({'type': 'particles', 'run_id': run_id, 'geojson': p})
                if run_id and time.time() - last_status > 2:
                    last_status = time.time()
                    try:
                        r = await asyncio.to_thread(B.run, run_id)
                        await ws.send_json({'type': 'status', 'run': r})
                    except Exception:
                        pass
        except WebSocketDisconnect:
            return

    # ------------------------------------------------------------------ static SPA
    @app.get('/')
    def index():
        return FileResponse(os.path.join(UI_DIR, 'index.html'), headers={'Cache-Control': 'no-cache'})

    app.mount('/', StaticFiles(directory=UI_DIR, html=False), name='ui')
    return app
