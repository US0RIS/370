"""Bridge between the web server and the engine runtime (docs/engine/RUNTIME_API.md).

The server only *reads* the store and issues *control* commands; all science lives in mh370engine.runtime / solver.

Three modes:
  engine       mh370engine.runtime importable and a Store opened at the workspace path (default runs/mh370.sqlite)
  fixture      DEVELOPMENT ONLY, explicit --fixture flag: a small recorded JSON file in tests/ui/fixtures/ that mimics
               the Store read API. Every payload is tagged fixture=True and the UI shows a red banner. Never default.
  unavailable  runtime not importable: evidence layers still work; experiment endpoints answer 503 with the reason.
"""
from __future__ import annotations

import json
import math
import os
import threading
import time
import uuid
from typing import Any

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ACCEPTED_KINDS = {'posterior', 'map', 'family_rep', 'feasible', 'best_fit', 'pt', 'joined'}


class RuntimeUnavailable(RuntimeError):
    pass


def jsonable(x: Any) -> Any:
    """numpy / NaN-safe conversion for JSON responses."""
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        if x.dtype.kind in 'fc':
            return [None if not math.isfinite(v) else round(float(v), 6) for v in x.ravel().tolist()] \
                if x.ndim == 1 else [jsonable(r) for r in x]
        if x.dtype.kind in 'iub':
            return x.tolist()
        return [jsonable(v) for v in x.tolist()]
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return None if not math.isfinite(v) else v
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, bytes):
        return None
    return x


def _decimate(n: int, k: int = 160) -> np.ndarray:
    return np.unique(np.linspace(0, n - 1, min(n, k)).round().astype(int)) if n else np.zeros(0, int)


class Bridge:
    """Uniform server-side facade over (runtime module, store)."""

    def __init__(self, mode: str, rt: Any = None, store: Any = None, store_path: str | None = None, message: str = '',
                 fixture_path: str | None = None):
        self.mode, self.rt, self.store, self.store_path, self.message = mode, rt, store, store_path, message
        self.fixture_path = fixture_path
        self._hist_cache: dict = {}
        self._lock = threading.Lock()
        self.drafts_dir = os.path.join(ROOT, 'runs', 'ui_drafts')

    # ------------------------------------------------------------------ info
    @property
    def fixture(self) -> bool:
        return self.mode == 'fixture'

    def info(self) -> dict:
        d = {'mode': self.mode, 'store': self.store_path, 'message': self.message, 'fixture': self.fixture,
             'fixture_path': self.fixture_path}
        if self.mode == 'engine':
            try:
                from mh370engine.bootstrap import engine_data_ready
                ok, msg = engine_data_ready()
            except Exception as e:  # never break /api/info
                ok, msg = False, f'data check failed: {type(e).__name__}: {e}'
            d['data_ready'] = ok
            if not ok:
                d['data_message'] = msg
        return d

    def _need(self):
        if self.mode == 'unavailable' or self.store is None:
            raise RuntimeUnavailable(self.message or 'engine runtime not available')

    def _tag(self, d):
        if self.fixture and isinstance(d, dict):
            d['fixture'] = True
        return d

    # ------------------------------------------------------------------ configs
    def schema(self) -> dict:
        self._need()
        return self.rt.config_schema()

    def presets(self) -> list:
        self._need()
        return jsonable(self.rt.list_presets())

    def load_preset(self, preset_id: str) -> dict:
        self._need()
        for p in self.rt.list_presets():
            if str(p.get('id')) == str(preset_id):
                return jsonable(self.rt.load_config(p['path']))
        raise KeyError(preset_id)

    def validate(self, cfg: dict) -> list[str]:
        self._need()
        return list(self.rt.validate_config(cfg))

    # drafts: configs edited in the UI but not launched yet (server-local JSON files, not science)
    def list_drafts(self) -> list[dict]:
        if not os.path.isdir(self.drafts_dir):
            return []
        out = []
        for fn in sorted(os.listdir(self.drafts_dir)):
            if fn.endswith('.json'):
                d = json.load(open(os.path.join(self.drafts_dir, fn)))
                out.append({'id': fn[:-5], 'name': d.get('config', {}).get('name', fn[:-5]), 'updated': d.get('updated')})
        return out

    def save_draft(self, cfg: dict, draft_id: str | None = None) -> dict:
        os.makedirs(self.drafts_dir, exist_ok=True)
        draft_id = draft_id or time.strftime('%Y%m%d-%H%M%S-') + uuid.uuid4().hex[:6]
        if not all(c.isalnum() or c in '-_' for c in draft_id):
            raise ValueError('bad draft id')
        errs = self.validate(cfg) if self.mode != 'unavailable' else ['runtime unavailable: not validated']
        d = {'config': cfg, 'errors': errs, 'updated': time.strftime('%Y-%m-%dT%H:%M:%S')}
        tmp = os.path.join(self.drafts_dir, draft_id + '.json.tmp')
        json.dump(d, open(tmp, 'w'), indent=1)
        os.replace(tmp, os.path.join(self.drafts_dir, draft_id + '.json'))
        return {'id': draft_id, **d}

    def get_draft(self, draft_id: str) -> dict:
        p = os.path.join(self.drafts_dir, os.path.basename(draft_id) + '.json')
        if not os.path.exists(p):
            raise KeyError(draft_id)
        return {'id': draft_id, **json.load(open(p))}

    # ------------------------------------------------------------------ experiments / runs
    def experiments(self) -> list[dict]:
        self._need()
        exps = jsonable(self.store.list_experiments())
        runs = jsonable(self.store.list_runs())
        by = {}
        for r in runs:
            r.pop('result_json', None)
            by.setdefault(r.get('experiment_id'), []).append(r)
        for e in exps:
            e.pop('config_yaml', None)
            e['runs'] = by.get(e.get('id'), [])
        return exps

    def experiment(self, exp_id) -> dict:
        self._need()
        e = jsonable(self.store.get_experiment(exp_id))
        if not e:
            raise KeyError(exp_id)
        e['runs'] = jsonable(self.store.list_runs(experiment_id=exp_id))
        return self._tag(e)

    def run(self, run_id) -> dict:
        self._need()
        r = jsonable(self.store.get_run(run_id))
        if not r:
            raise KeyError(run_id)
        r.pop('result_json', None)
        r['families'] = jsonable(self.store.get_families(run_id))
        return self._tag(r)

    def stages(self, run_id) -> list:
        self._need()
        return jsonable(self.store.get_stages(run_id))

    def analyses(self, run_id, kind=None) -> list:
        self._need()
        return jsonable(self.store.get_analyses(run_id, kind=kind))

    def resources(self, run_id=None, n=60) -> list:
        self._need()
        return jsonable(self.store.latest_resources(run_id=run_id, n=n))

    def launch(self, cfg: dict) -> list:
        self._need()
        errs = self.validate(cfg)
        if errs:
            raise ValueError('; '.join(errs))
        kw = {'store': self.store_path, 'detach': True} if self.store_path else {'detach': True}
        return jsonable(self.rt.launch(cfg, **kw))

    def control(self, run_id, action: str) -> dict:
        self._need()
        fn = {'pause': 'pause', 'resume': 'resume', 'stop': 'stop', 'start': 'resume'}.get(action)
        if not fn:
            raise ValueError(f'unknown action {action}')
        kw = {'store': self.store_path} if self.store_path else {}
        res = getattr(self.rt, fn)(run_id, **kw)
        return {'run_id': run_id, 'action': action, 'result': jsonable(res)}

    def events_since(self, after_id=0, run_id=None, limit=500) -> list:
        self._need()
        return jsonable(self.store.events_since(after_id=after_id, run_id=run_id, limit=limit))

    # ------------------------------------------------------------------ particles / trajectories
    def particles(self, run_id, stage=None) -> dict:
        self._need()
        p = self.store.particles_at(run_id, stage) if stage is not None else self.store.latest_particles(run_id)
        feats = []
        if p is not None:
            lat, lon = np.asarray(p['lat']), np.asarray(p['lon'])
            w = np.asarray(p.get('w', np.ones_like(lat)), float)
            wn = w / w.max() if w.size and w.max() > 0 else w
            fam = p.get('family', [''] * lat.size)
            for i in range(lat.size):
                if np.isfinite(lat[i]) and np.isfinite(lon[i]):
                    feats.append({'type': 'Feature', 'geometry': {'type': 'Point', 'coordinates': [round(float(lon[i]), 4), round(float(lat[i]), 4)]},
                                  'properties': {'w': round(float(wn[i]), 5), 'family': str(fam[i]), 'evidence': 'modelled'}})
        t = p.get('t') if p is not None else None
        return self._tag({'type': 'FeatureCollection', 'features': feats,
                          'properties': {'run_id': run_id, 'stage': stage, 't': jsonable(np.asarray(t).ravel()[0] if t is not None and np.size(t) else None)}})

    def _history(self, traj_id) -> dict:
        with self._lock:
            h = self._hist_cache.get(traj_id)
        if h is None:
            h = self.store.get_history(traj_id)
            if h is None:
                raise KeyError(traj_id)
            h = {k: np.asarray(v) for k, v in h.items()}
            with self._lock:
                if len(self._hist_cache) > 2000:
                    self._hist_cache.clear()
                self._hist_cache[traj_id] = h
        return h

    def trajectories(self, run_id, kind=None, family=None, limit=200) -> list:
        self._need()
        rows = self.store.get_trajectories(run_id, kind=kind, family=family, limit=limit)
        out = []
        for r in rows:
            r = dict(r)
            r.pop('history', None)
            for k in ('summary_json', 'params_json'):
                if isinstance(r.get(k), str):
                    try:
                        r[k[:-5]] = json.loads(r.pop(k))
                    except ValueError:
                        pass
            r.setdefault('summary', r.pop('summary_json', {}) or {})
            out.append(r)
        return jsonable(out)

    def trajectories_geojson(self, run_id, kind=None, family=None, limit=200) -> dict:
        feats = []
        for r in self.trajectories(run_id, kind=kind, family=family, limit=limit):
            try:
                h = self._history(r['id'])
            except Exception:
                continue
            idx = _decimate(len(h['t']))
            coords = [[round(float(h['lon'][i]), 4), round(float(h['lat'][i]), 4)] for i in idx
                      if np.isfinite(h['lat'][i]) and np.isfinite(h['lon'][i])]
            if len(coords) < 2:
                continue
            s = r.get('summary') or {}
            feats.append({'type': 'Feature', 'geometry': {'type': 'LineString', 'coordinates': coords},
                          'properties': {'traj_id': r['id'], 'family': str(r.get('family')), 'kind': r.get('kind'),
                                         'weight': r.get('weight'), 'loglik': r.get('loglik'), 'n_legs': r.get('n_legs'),
                                         'complexity': s.get('complexity'), 'end_lat': s.get('end_lat'),
                                         'end_lon': s.get('end_lon'), 'evidence': 'modelled',
                                         'accepted': self._accepted(r)}})
        return self._tag({'type': 'FeatureCollection', 'features': feats})

    @staticmethod
    def _accepted(r: dict) -> bool:
        """Display rule for accepted vs rejected resting locations: the runtime's explicit flag if present
        (summary.accepted / summary.admissible), else a finite log-likelihood and an inference kind."""
        s = r.get('summary') or {}
        for k in ('accepted', 'admissible', 'feasible', 'hard_ok'):
            if k in s and s[k] is not None:
                return bool(s[k])
        ll = r.get('loglik')
        return (ll is not None and math.isfinite(float(ll))) and r.get('kind') in ACCEPTED_KINDS

    def resting(self, run_id, limit=2000) -> dict:
        feats = []
        for r in self.trajectories(run_id, limit=limit):
            s = r.get('summary') or {}
            if s.get('end_lat') is None or s.get('end_lon') is None:
                continue
            feats.append({'type': 'Feature', 'geometry': {'type': 'Point', 'coordinates': [s['end_lon'], s['end_lat']]},
                          'properties': {'traj_id': r['id'], 'family': str(r.get('family')), 'kind': r.get('kind'),
                                         'weight': r.get('weight') or 0.0, 'accepted': self._accepted(r),
                                         'unsearched_p': s.get('unsearched_p'), 'end_t': s.get('end_t'),
                                         'evidence': 'modelled'}})
        return self._tag({'type': 'FeatureCollection', 'features': feats})

    def history(self, run_id, traj_id) -> dict:
        self._need()
        h = self._history(traj_id)
        row = None
        for r in self.trajectories(run_id, limit=5000):
            if str(r['id']) == str(traj_id):
                row = r
                break
        return self._tag({'traj_id': traj_id, 'run_id': run_id, 'row': row,
                          'history': {k: jsonable(v) for k, v in h.items()}})

    def compare(self, run_ids: list) -> dict:
        self._need()
        if not hasattr(self.rt, 'compare'):
            raise RuntimeUnavailable('runtime has no compare()')
        kw = {'store': self.store_path} if self.store_path else {}
        return self._tag(jsonable(self.rt.compare(run_ids, **kw)))

    def export_geojson(self, run_id) -> dict:
        self._need()
        if hasattr(self.rt, 'export_geojson'):
            kw = {'store': self.store_path} if self.store_path else {}
            return self._tag(jsonable(self.rt.export_geojson(run_id, **kw)))
        return self.trajectories_geojson(run_id)


# ---------------------------------------------------------------------------------------------- fixture
class FixtureStore:
    """Read API of mh370engine.runtime.store.Store backed by a recorded JSON fixture (development only)."""

    def __init__(self, path: str):
        self.d = json.load(open(path))
        if not self.d.get('_FIXTURE'):
            raise ValueError('not a UI fixture file (missing _FIXTURE marker)')
        self._t0 = time.time()

    def list_experiments(self):
        return self.d['experiments']

    def get_experiment(self, exp_id):
        return next((e for e in self.d['experiments'] if str(e['id']) == str(exp_id)), None)

    def list_runs(self, experiment_id=None, status=None):
        return [r for r in self.d['runs'] if (experiment_id is None or str(r['experiment_id']) == str(experiment_id))
                and (status is None or r['status'] == status)]

    def get_run(self, run_id):
        return next((r for r in self.d['runs'] if str(r['id']) == str(run_id)), None)

    def get_stages(self, run_id):
        return [s for s in self.d['stages'] if s['run_id'] == run_id]

    def latest_particles(self, run_id):
        snaps = [p for p in self.d['particles'] if p['run_id'] == run_id]
        return {k: np.asarray(v) for k, v in snaps[-1].items() if k != 'run_id'} if snaps else None

    def particles_at(self, run_id, stage):
        snaps = [p for p in self.d['particles'] if p['run_id'] == run_id and p['stage'] == int(stage)]
        return {k: np.asarray(v) for k, v in snaps[-1].items() if k != 'run_id'} if snaps else None

    def get_trajectories(self, run_id, kind=None, family=None, preserved=None, limit=200):
        return [{k: v for k, v in t.items() if k != 'history'} for t in self.d['trajectories']
                if t['run_id'] == run_id and (kind is None or t['kind'] == kind)
                and (family is None or str(t['family']) == str(family))][:limit]

    def get_history(self, traj_id):
        t = next((t for t in self.d['trajectories'] if str(t['id']) == str(traj_id)), None)
        return t['history'] if t else None

    def get_families(self, run_id):
        return [f for f in self.d['families'] if f['run_id'] == run_id]

    def events_since(self, after_id=0, run_id=None, types=None, limit=1000):
        # replay recorded events progressively (1 per 0.5 s) so the live feed can be exercised
        n = int((time.time() - self._t0) / 0.5) + 1
        ev = [e for e in self.d['events'][:n] if e['id'] > after_id and (run_id is None or e['run_id'] == run_id)]
        return ev[:limit]

    def latest_resources(self, run_id=None, n=1):
        return self.d.get('resources', [])[-n:]

    def get_analyses(self, run_id, kind=None):
        return [a for a in self.d.get('analyses', []) if a['run_id'] == run_id and (kind is None or a['kind'] == kind)]


class FixtureRuntime:
    """Control/config side for fixture mode: control commands are recorded, nothing is computed."""

    def __init__(self, store: FixtureStore):
        self.s = store

    def config_schema(self):
        return self.s.d['schema']

    def list_presets(self):
        return self.s.d.get('presets', [])

    def load_config(self, path):
        return next(p['config'] for p in self.s.d.get('presets', []) if p['path'] == path)

    def validate_config(self, cfg):
        try:
            import jsonschema
            v = jsonschema.Draft202012Validator(self.s.d['schema'])
            return [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in v.iter_errors(cfg)]
        except ImportError:
            return []

    def launch(self, cfg, store=None, detach=True):
        raise RuntimeError('fixture mode: launching is disabled (no engine)')

    def _ctl(self, run_id, status):
        r = self.s.get_run(run_id)
        if r is None:
            raise KeyError(run_id)
        r['status'] = status
        return {'status': status}

    def pause(self, run_id, store=None):
        return self._ctl(run_id, 'paused')

    def resume(self, run_id, store=None):
        return self._ctl(run_id, 'running')

    def stop(self, run_id, store=None):
        return self._ctl(run_id, 'stopped')


# ---------------------------------------------------------------------------------------------- factory
def make_bridge(store_path: str | None = None, fixture: str | None = None) -> Bridge:
    if fixture:
        s = FixtureStore(fixture)
        return Bridge('fixture', FixtureRuntime(s), s, None,
                      'DEVELOPMENT FIXTURE: synthetic recorded data, not engine results', fixture_path=fixture)
    store_path = store_path or os.path.join(ROOT, 'runs', 'mh370.sqlite')
    try:
        from mh370engine import runtime as rt  # type: ignore
        from mh370engine.runtime.store import Store  # type: ignore
    except Exception as e:  # runtime not yet installed / import error
        return Bridge('unavailable', message=f'mh370engine.runtime not importable ({type(e).__name__}: {e})',
                      store_path=store_path)
    try:  # the runtime imports without the numerical core; experiments need it (numba, scipy, ...)
        import mh370engine.traj.propagator  # noqa: F401
        import mh370engine.obs  # noqa: F401
    except Exception as e:
        return Bridge('unavailable', rt=rt, message=f'engine core not importable ({type(e).__name__}: {e}); run '
                      f'"python -m pip install -r requirements.txt"', store_path=store_path)
    try:
        os.makedirs(os.path.dirname(store_path), exist_ok=True)
        store = Store(store_path)
    except Exception as e:
        return Bridge('unavailable', rt=rt, message=f'cannot open store {store_path}: {e}', store_path=store_path)
    return Bridge('engine', rt, store, store_path, f'engine runtime, store {store_path}')
