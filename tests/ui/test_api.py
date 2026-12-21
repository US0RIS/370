"""API tests for mh370engine.server (FastAPI TestClient).

Three set-ups:
  * fixture mode  (tests/ui/fixtures/fixture_run.json, synthetic, development only)
  * engine mode against a stub that implements the documented runtime API (docs/engine/RUNTIME_API.md) with numpy
    arrays and JSON strings exactly as the store returns them -- checks the bridge's conversions, not science
  * unavailable mode (runtime not importable): evidence layers work, experiment endpoints answer 503
"""
import io
import json
import os

import numpy as np
import pytest
from fastapi.testclient import TestClient

from mh370engine.server.app import create_app
from mh370engine.server.bridge import Bridge

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE = os.path.join(HERE, 'fixtures', 'fixture_run.json')


@pytest.fixture(scope='module')
def fx(tmp_path_factory):
    return TestClient(create_app(fixture=FIXTURE, imports_dir=str(tmp_path_factory.mktemp('imports'))))


@pytest.fixture(scope='module')
def unavailable():
    return TestClient(create_app(bridge=Bridge('unavailable', message='stub: runtime missing')))


# ------------------------------------------------------------------ engine-mode stub (documented API shape)
class StubStore:
    def __init__(self):
        self.ctl = {}

    def list_experiments(self):
        return [{'id': 1, 'name': 'stub', 'preset': 'A', 'config_yaml': 'name: stub', 'config_hash': 'x', 'created_at': 't'}]

    def get_experiment(self, exp_id):
        return {'id': 1, 'name': 'stub', 'config': {'name': 'stub'}} if str(exp_id) == '1' else None

    def list_runs(self, experiment_id=None, status=None):
        return [{'id': 'r1', 'experiment_id': 1, 'status': 'running', 'progress': np.float64(0.5), 'stage': 3,
                 'n_stages': 10, 'result_json': '{}'}]

    def get_run(self, run_id):
        return self.list_runs()[0] if run_id == 'r1' else None

    def get_stages(self, run_id):
        return [{'run_id': run_id, 'stage': i, 'ess': 100.0 * i, 'log_z': -float(i), 'n_alive': 1000, 'n_families': 2} for i in range(3)]

    def latest_particles(self, run_id):
        return {'lat': np.array([-30.0, -31.0, np.nan]), 'lon': np.array([95.0, 94.0, 93.0]), 'w': np.array([0.2, 0.8, 0.1]),
                'family': np.array(['a', 'b', 'a'], dtype=object), 'loglik': np.zeros(3), 't': np.array([80000.0])}

    def particles_at(self, run_id, stage):
        return self.latest_particles(run_id)

    def get_trajectories(self, run_id, kind=None, family=None, preserved=None, limit=200):
        s = json.dumps({'end_lat': -31.0, 'end_lon': 94.0, 'end_t': 87600.0, 'chi2': 3.0, 'residuals': {'BTO-194102': 0.4},
                        'complexity': 3, 'plausibility': 0.5, 'unsearched_p': 0.7})
        return [{'id': 7, 'run_id': run_id, 'kind': 'posterior', 'family': 'a', 'weight': 0.1, 'loglik': -1.5,
                 'log_prior': -2.0, 'n_legs': 2, 'params_json': '{}', 'summary_json': s, 'preserved': 1}]

    def get_history(self, traj_id):
        if int(traj_id) != 7:
            return None
        t = np.arange(66000.0, 87700.0, 600.0)
        n = t.size
        return {'t': t, 'lat': np.linspace(6.5, -31, n), 'lon': np.linspace(96.5, 94, n), 'alt': np.full(n, 10668.0),
                'gs': np.full(n, 240.0), 'trk': np.full(n, 185.0), 'tas': np.full(n, 230.0), 'fuel': np.linspace(30000, 0, n),
                'leg_index': np.zeros(n, int)}

    def get_families(self, run_id):
        return [{'family': 'a', 'status': 'alive', 'mass': 1.0}]

    def events_since(self, after_id=0, run_id=None, types=None, limit=1000):
        ev = [{'id': i, 'run_id': 'r1', 'ts': 0.0, 'type': 'stage', 'level': 'info', 'payload': {'stage': i}} for i in (1, 2, 3)]
        return [e for e in ev if e['id'] > after_id][:limit]

    def latest_resources(self, run_id=None, n=1):
        return [{'cpu_pct': 50.0}]

    def get_analyses(self, run_id, kind=None):
        return [{'id': 1, 'run_id': run_id, 'kind': 'contradiction', 'result': {'verdict': 'not_found'}}]


class StubRuntime:
    calls = []

    def config_schema(self):
        return {'type': 'object', 'required': ['name'], 'properties': {'name': {'type': 'string'}}}

    def list_presets(self):
        return [{'id': 'A', 'name': 'strict', 'path': 'configs/experiments/A.yaml', 'description': ''}]

    def load_config(self, path):
        return {'name': 'from ' + path}

    def validate_config(self, cfg):
        return [] if 'name' in cfg else ['name: required']

    def launch(self, cfg, store=None, detach=True):
        self.calls.append(('launch', cfg, store, detach))
        return ['r9']

    def pause(self, run_id, store=None):
        self.calls.append(('pause', run_id))

    def resume(self, run_id, store=None):
        self.calls.append(('resume', run_id))

    def stop(self, run_id, store=None):
        self.calls.append(('stop', run_id))

    def export_geojson(self, run_id, path=None, store=None, kinds=None):
        return {'type': 'FeatureCollection', 'features': []}


@pytest.fixture(scope='module')
def eng(tmp_path_factory):
    rt = StubRuntime()
    b = Bridge('engine', rt, StubStore(), str(tmp_path_factory.mktemp('store') / 'x.sqlite'), 'stub engine')
    b.drafts_dir = str(tmp_path_factory.mktemp('drafts'))
    return TestClient(create_app(bridge=b)), rt


# ------------------------------------------------------------------ static / evidence layers
def test_health_and_index(fx):
    assert fx.get('/api/health').json()['ok']
    r = fx.get('/')
    assert r.status_code == 200 and 'maplibre' in r.text.lower() or 'js/main.js' in r.text
    js = fx.get('/vendor/maplibre-gl/maplibre-gl.mjs')
    assert js.status_code == 200 and 'javascript' in js.headers['content-type']
    assert fx.get('/vendor/maplibre-gl/maplibre-gl-worker.mjs').status_code == 200
    assert fx.get('/vendor/uplot/uPlot.iife.min.js').status_code == 200


def test_basemap_files_present(fx):
    for f in ('ne_50m_land.geojson', 'ne_50m_coastline.geojson'):
        r = fx.get('/basemap/' + f)
        assert r.status_code == 200, f'{f} missing: run python scripts/fetch_basemap.py'


def test_layer_catalogue(fx):
    cat = fx.get('/api/layers').json()
    ids = {l['id'] for l in cat}
    for need in ('flight_track', 'radar_regions', 'bto_arcs', 'viirs', 'debris', 'cov_confirmed', 'cov_traced', 'cov_nominal',
                 'cov_estimated', 'search_gaps', 'search_current', 'candidates', 'resting', 'density', 'particles'):
        assert need in ids
    for l in cat:
        assert l['evidence'] in ('observed', 'inferred', 'modelled', 'speculative')


@pytest.mark.parametrize('lid', ['flight_track', 'radar_regions', 'bto_arcs', 'viirs', 'debris', 'cov_confirmed', 'cov_traced',
                                 'cov_nominal', 'cov_estimated', 'search_gaps', 'search_current', 'project_paths'])
def test_static_layers_geojson(fx, lid):
    d = fx.get(f'/api/layers/{lid}').json()
    assert d['type'] == 'FeatureCollection' and len(d['features']) > 0
    for f in d['features']:
        assert f['properties'].get('evidence') in ('observed', 'inferred', 'modelled', 'speculative'), (lid, f['properties'])
        assert f['geometry']['type'] in ('Point', 'LineString', 'MultiLineString', 'Polygon', 'MultiPolygon')


def test_bto_arcs_physics_consistency(fx):
    """The 7th arc drawn at sea level must pass within ~0.3 deg of the project's published 7th-arc point at 35S."""
    d = fx.get('/api/layers/bto_arcs').json()
    arcs = {f['properties']['obs_id']: f for f in d['features'] if f['properties']['layer_part'] == 'arc'}
    assert {'BTO-194102', 'BTO-204104', 'BTO-214126', 'BTO-224121', 'BTO-001059', 'BTO-001929'} <= set(arcs)
    c = np.array([p for line in arcs['BTO-001929']['geometry']['coordinates'] for p in line])
    i = np.argmin(abs(c[:, 1] + 35))
    assert abs(c[i, 1] + 35) < 0.2 and abs(c[i, 0] - 92.77) < 0.3
    alt = fx.get('/api/layers/bto_arcs?alt_ft=40000').json()
    assert alt['features'][0]['properties']['display_alt_ft'] == 40000


def test_coverage_provenance_classes(fx):
    seen = set()
    for lid, cls in (('cov_confirmed', 'confirmed'), ('cov_traced', 'traced_derived'), ('cov_nominal', 'nominal'), ('cov_estimated', 'estimated')):
        for f in fx.get(f'/api/layers/{lid}').json()['features']:
            assert f['properties']['prov_class'] == cls
            seen.add(cls)
    assert len(seen) == 4


def test_debris_cites_source(fx):
    for f in fx.get('/api/layers/debris').json()['features']:
        assert 'debris_finds' in f['properties']['source'] and f['properties']['found']


def test_unknown_layer_404(fx):
    assert fx.get('/api/layers/nope').status_code == 404


# ------------------------------------------------------------------ import / export
def test_geojson_import_export_roundtrip(fx):
    g = {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'properties': {'name': 'test'},
                                                    'geometry': {'type': 'Point', 'coordinates': [90, -30]}}]}
    r = fx.post('/api/geojson/import?name=t.geojson', files={'file': ('t.geojson', io.BytesIO(json.dumps(g).encode()), 'application/geo+json')})
    assert r.status_code == 200, r.text
    lid = r.json()['id']
    assert any(l['id'] == lid for l in fx.get('/api/layers').json())
    d = fx.get(r.json()['url']).json()
    assert d['features'][0]['properties']['evidence'] == 'speculative'
    ex = fx.get(f'/api/export/geojson?layers=viirs,{lid}')
    assert ex.status_code == 200 and 'attachment' in ex.headers['content-disposition']
    layers = {f['properties']['layer'] for f in ex.json()['features']}
    assert layers == {'viirs', lid}
    assert fx.delete(r.json()['url']).status_code == 200


def test_geojson_import_rejects_garbage(fx):
    r = fx.post('/api/geojson/import', files={'file': ('x.json', io.BytesIO(b'{"type":"Nope"}'), 'application/json')})
    assert r.status_code == 422


# ------------------------------------------------------------------ fixture mode (experiments)
def test_fixture_flagged(fx):
    info = fx.get('/api/info').json()
    assert info['runtime']['mode'] == 'fixture' and info['runtime']['fixture'] is True
    assert fx.get('/api/runs/fx-run-1').json()['fixture'] is True


def test_fixture_experiment_endpoints(fx):
    exps = fx.get('/api/experiments').json()
    assert exps and exps[0]['runs']
    run = exps[0]['runs'][0]['id']
    tj = fx.get(f'/api/runs/{run}/trajectories.geojson').json()
    assert tj['features'] and tj['features'][0]['properties']['evidence'] == 'modelled'
    rest = fx.get(f'/api/runs/{run}/resting.geojson').json()
    assert {f['properties']['accepted'] for f in rest['features']} == {True, False}
    p = fx.get(f'/api/runs/{run}/particles.geojson').json()
    assert len(p['features']) > 10
    tid = tj['features'][0]['properties']['traj_id']
    h = fx.get(f'/api/runs/{run}/trajectories/{tid}').json()
    for k in ('t', 'lat', 'lon', 'alt', 'gs', 'trk', 'fuel', 'leg_index'):
        assert len(h['history'][k]) == len(h['history']['t'])
    assert fx.get(f'/api/runs/{run}/stages').json()
    assert fx.get('/api/events?after=0').status_code == 200


def test_fixture_control_and_schema(fx):
    assert fx.post('/api/runs/fx-run-2/resume').status_code == 200
    assert fx.post('/api/runs/fx-run-2/pause').status_code == 200
    assert fx.post('/api/runs/fx-run-2/explode').status_code == 404
    sch = fx.get('/api/schema').json()
    assert sch['type'] == 'object'
    bad = fx.post('/api/validate', json={'config': {'name': 1}}).json()
    assert bad['errors']
    # launching is disabled in fixture mode
    assert fx.post('/api/experiments', json={'config': fx.get('/api/presets/B').json()}).status_code >= 400


def test_websocket_live_feed(fx):
    with fx.websocket_connect('/ws/live?run_id=fx-run-1') as ws:
        assert ws.receive_json()['type'] == 'hello'
        got = set()
        for _ in range(8):
            m = ws.receive_json()
            got.add(m['type'])
            if {'event', 'particles'} <= got:
                break
        assert 'event' in got


# ------------------------------------------------------------------ engine mode (stub of the documented runtime API)
def test_engine_bridge_conversions(eng):
    c, rt = eng
    exps = c.get('/api/experiments').json()
    assert exps[0]['runs'][0]['progress'] == 0.5 and 'config_yaml' not in exps[0]
    p = c.get('/api/runs/r1/particles.geojson').json()
    assert len(p['features']) == 2  # NaN particle dropped
    t = c.get('/api/runs/r1/trajectories').json()
    assert t[0]['summary']['end_lat'] == -31.0
    g = c.get('/api/runs/r1/trajectories.geojson').json()
    assert g['features'][0]['properties']['accepted'] is True
    h = c.get('/api/runs/r1/trajectories/7').json()
    assert h['row']['summary']['complexity'] == 3 and len(h['history']['lat']) > 10
    assert c.get('/api/runs/r1/trajectories/8').status_code == 404
    assert c.get('/api/runs/zz').status_code == 404
    assert 'fixture' not in c.get('/api/runs/r1').json()


def test_engine_control_and_launch(eng):
    c, rt = eng
    for a in ('pause', 'resume', 'stop'):
        assert c.post(f'/api/runs/r1/{a}').status_code == 200
    assert ('pause', 'r1') in rt.calls and ('stop', 'r1') in rt.calls
    assert c.post('/api/experiments', json={'config': {}}).status_code == 422
    r = c.post('/api/experiments', json={'config': {'name': 'x'}})
    assert r.json()['run_ids'] == ['r9'] and rt.calls[-1][3] is True
    assert c.get('/api/presets/A').json()['name'].startswith('from')


def test_engine_drafts(eng):
    c, _ = eng
    d = c.post('/api/drafts', json={'config': {'name': 'd'}}).json()
    assert d['errors'] == []
    assert c.put(f"/api/drafts/{d['id']}", json={'config': {}}).json()['errors']
    assert any(x['id'] == d['id'] for x in c.get('/api/drafts').json())


# ------------------------------------------------------------------ unavailable
def test_unavailable_mode(unavailable):
    c = unavailable
    assert c.get('/api/info').json()['runtime']['mode'] == 'unavailable'
    assert c.get('/api/experiments').status_code == 503
    assert c.get('/api/runs/x/trajectories.geojson').status_code == 503
    assert c.get('/api/layers/flight_track').status_code == 200
    with c.websocket_connect('/ws/live') as ws:
        assert ws.receive_json()['type'] == 'hello'
        assert ws.receive_json()['type'] == 'unavailable'
