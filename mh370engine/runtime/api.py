"""Public runtime API (see docs/engine/RUNTIME_API.md): launch / pause / resume / stop / status / compare / export."""
from __future__ import annotations
import copy, math, os, subprocess, sys, time
import numpy as np
import yaml

from .store import Store
from .config import load_config, validate_config, config_schema, list_presets, deep_merge
from ..api import ConstraintMode

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# the workspace store the UI server reads (mh370engine/server/bridge.py), independent of the caller's cwd
DEFAULT_STORE = os.path.join(ROOT, 'runs', 'mh370.sqlite')


def _store(store):
    return store if isinstance(store, Store) else Store(store or DEFAULT_STORE)


# --------------------------------------------------------------------------------------------- variants
def _set_dotted(d, path, value):
    keys = path.split('.'); cur = d
    for k in keys[:-1]: cur = cur.setdefault(k, {})
    cur[keys[-1]] = value


def expand_variants(cfg: dict) -> list[tuple[str, dict]]:
    """Preset F (ablation: one run per removed group) and H-style sweeps -> list of (label, config)."""
    base = copy.deepcopy(cfg); out = []
    ab = cfg.get('ablation')
    sw = (cfg.get('sweep') or {}).get('variants')
    if ab:
        groups = ab.get('groups', 'all')
        if groups == 'all':
            from .core_adapter import load_observations
            from .config import apply_rules
            obs, _ = load_observations(cfg)
            obs, _ = apply_rules(obs, (cfg.get('constraints') or {}).get('rules', []))
            groups = sorted({o.group or o.id for o in obs
                             if (o.mode.value if isinstance(o.mode, ConstraintMode) else o.mode) in ('hard', 'prob')})
        if ab.get('include_baseline', True): out.append(('baseline', base))
        for g in groups:
            v = copy.deepcopy(base)
            v.setdefault('constraints', {}).setdefault('rules', []).append({'match': {'group': g}, 'mode': 'off', 'note': f'ablation: remove {g}'})
            out.append((f'minus:{g}', v))
    elif sw:
        for var in sw:
            v = copy.deepcopy(base)
            for k, val in var['set'].items(): _set_dotted(v, k, val)
            out.append((var['label'], v))
    else:
        out.append(('main', base))
    return out


# --------------------------------------------------------------------------------------------- process control
def _spawn_worker(store_path, run_id=None, loop=False):
    cmd = [sys.executable, '-m', 'mh370engine', 'worker', '--store', store_path]
    if run_id: cmd += ['--run', run_id]
    if loop: cmd += ['--loop']
    kw = dict(cwd=ROOT, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if os.name == 'nt':
        kw['creationflags'] = subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP
    else:
        kw['start_new_session'] = True
    env = dict(os.environ); env['PYTHONPATH'] = ROOT + os.pathsep + env.get('PYTHONPATH', '')
    return subprocess.Popen(cmd, env=env, **kw)


def pid_alive(pid) -> bool:
    if not pid: return False
    try:
        import psutil
        if not psutil.pid_exists(int(pid)): return False
        p = psutil.Process(int(pid))
        return p.status() != psutil.STATUS_ZOMBIE
    except ImportError:
        try:
            os.kill(int(pid), 0); return True
        except OSError:
            return False
    except Exception:
        return False


class DataMissing(RuntimeError):
    """The default (real-data) core needs caches that are not built yet (see mh370engine/bootstrap.py)."""


def uses_real_core(cfg: dict) -> bool:
    """True if the config runs the real propagator / observation models / evidence registry (no test factories)."""
    m = cfg.get('model') or {}
    return not ((m.get('propagator') or {}).get('factory') or (m.get('observation_models') or {}).get('factory')
                or m.get('observations_inline') is not None)


def check_engine_data(cfg: dict):
    """Raise DataMissing with instructions if a real-data config cannot run because caches are missing."""
    if not uses_real_core(cfg):
        return
    # find_spec, not import: importing numba here would fix its thread count before the worker applies
    # resources.threads_per_worker (foreground runs execute in this process)
    import importlib.util
    lack = [m for m in ('numba', 'scipy', 'pandas', 'yaml') if importlib.util.find_spec(m) is None]
    if lack:
        raise DataMissing(f'engine core cannot run: missing Python packages {lack}. Install the requirements: '
                          f'"python -m pip install -r requirements.txt".')
    from ..bootstrap import engine_data_ready
    ok, msg = engine_data_ready()
    if not ok:
        raise DataMissing(msg)


def _n_workers(w, cfg) -> int:
    """workers: a number, or 0 = automatic: one worker per CPU core, at most one per ~1.2 GB of available memory
    (a worker uses ~0.9 GB on preset B). Replicas are independent runs, so separate single-threaded workers use the
    cores far better than threads inside one worker (the core's Numba kernels scale poorly beyond 1-2 threads)."""
    w = int(w or 0)
    if w > 0: return w
    n = os.cpu_count() or 1
    try:
        import psutil
        n = min(n, max(1, int(psutil.virtual_memory().available / 1.2e9)))
    except Exception:
        pass
    return max(1, n)


def launch(cfg_or_path, store=None, detach=True, workers=None) -> list[str]:
    cfg = load_config(cfg_or_path)
    check_engine_data(cfg)
    S = _store(store or cfg.get('store'))
    eid = S.create_experiment(cfg['name'], cfg.get('preset'), yaml.safe_dump(cfg, sort_keys=False))
    rids = []
    for label, vc in expand_variants(cfg):
        for rep in range(int(cfg.get('replicas', 1))):
            seed = int(cfg.get('seed', 0)) + 1000 * rep
            rids.append(S.create_run(eid, rep, seed, label, vc))
    n = max(1, min(_n_workers(workers if workers is not None else cfg.get('workers', 1), cfg), len(rids)))
    S.add_event(None, 'log', {'msg': f'experiment {eid}: {len(rids)} runs, {n} workers', 'experiment': eid, 'runs': rids})
    if detach:
        for _ in range(n): _spawn_worker(S.path, loop=True)
    else:
        from .runner import worker_main
        if n == 1:
            for r in rids: worker_main(S.path, r)
        else:
            import multiprocessing as mp
            ctx = mp.get_context('spawn')      # Windows-safe
            procs = [ctx.Process(target=worker_main, args=(S.path, None, True)) for _ in range(n)]
            for p in procs: p.start()
            for p in procs: p.join()
    return rids


def pause(run_id, store=None):
    S = _store(store); S.set_control(run_id, 'pause'); S.add_event(run_id, 'log', {'msg': 'pause requested'})


def stop(run_id, store=None):
    S = _store(store); S.set_control(run_id, 'stop'); S.add_event(run_id, 'log', {'msg': 'stop requested'})
    r = S.get_run(run_id)
    if r and r['status'] in ('queued', 'running', 'paused') and not pid_alive(r['pid']):
        S.set_status(run_id, 'stopped', 'stopped (no live worker)')


def resume(run_id, store=None, detach=True):
    """Continue a paused run; if its worker died (crash/reboot) or it was stopped, respawn it from the last checkpoint."""
    S = _store(store); r = S.get_run(run_id)
    if r is None: raise KeyError(run_id)
    S.set_control(run_id, 'run')
    if r['status'] == 'completed': return 'already completed'
    if r['status'] in ('running', 'paused') and pid_alive(r['pid']) and r['pid'] != os.getpid():
        return 'signalled live worker'
    S.update_run(run_id, status='queued', message='resume requested (respawn from checkpoint)')
    if detach:
        _spawn_worker(S.path, run_id=run_id); return 'respawned worker'
    from .runner import worker_main
    worker_main(S.path, run_id); return 'ran in foreground'


def status(run_id=None, store=None):
    S = _store(store)
    if run_id:
        r = S.get_run(run_id)
        if r is None: return None
        r.pop('config_json', None); r.pop('result_json', None)
        r['alive'] = pid_alive(r['pid']); r['resources'] = S.latest_resources(run_id, 1)
        r['control'] = S.get_control(run_id)
        return r
    out = S.list_runs()
    for r in out: r['alive'] = pid_alive(r['pid']) if r['status'] in ('running', 'paused') else False
    return out


# --------------------------------------------------------------------------------------------- compare / export
def compare(run_ids, store=None) -> dict:
    S = _store(store); runs = []
    for rid in run_ids:
        r = S.get_run(rid) or {}
        res = r.get('result') or {}; s = res.get('smc') or {}
        fam = {k: v.get('mass', 0.0) for k, v in (s.get('structural_families') or {}).items() if v.get('status') != 'dead'}
        runs.append({'run_id': rid, 'label': r.get('label'), 'status': r.get('status'), 'logZ': s.get('logZ'),
                     'end_lat_q': s.get('end_lat_q'), 'end_lon_q': s.get('end_lon_q'), 'family_mass': fam,
                     'feasibility': (res.get('feasibility') or {}).get('verdict'),
                     'contradiction': (res.get('contradiction') or {}).get('verdict'), 'headline': res.get('headline')})
    pairs = []
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            a, b = runs[i], runs[j]
            keys = set(a['family_mass']) | set(b['family_mass'])
            tv = 0.5 * sum(abs(a['family_mass'].get(k, 0) - b['family_mass'].get(k, 0)) for k in keys) if keys else None
            dlz = (a['logZ'] - b['logZ']) if (a['logZ'] is not None and b['logZ'] is not None) else None
            dmed = None
            if a['end_lat_q'] and b['end_lat_q']:
                from ..analysis.reachability import gc_km
                dmed = float(gc_km(a['end_lat_q'][2], a['end_lon_q'][2], b['end_lat_q'][2], b['end_lon_q'][2]))
            pairs.append({'a': a['run_id'], 'b': b['run_id'], 'delta_logZ': dlz, 'family_tv': tv, 'median_end_distance_km': dmed})
    out = {'runs': runs, 'pairs': pairs,
           'note': 'delta_logZ is a log Bayes factor only when both runs use the same observations with the same modes '
                   '(e.g. ablation variants differ in their data, so their evidences are not comparable as model evidence).'}
    # replica agreement and the pooled estimate (with jackknife standard errors) when the runs are replicas of one config
    from .runner import Runner
    from ..analysis import diagnostics as DG, pooling as PL
    reps = []
    for rid in run_ids:
        s = ((S.get_run(rid) or {}).get('result') or {}).get('smc') or {}
        if s.get('end_lat_q'): reps.append(Runner._rep(s))
    if len(reps) >= 2 and len({r.get('label') for r in runs}) == 1:
        out['replica_agreement'] = DG.replica_agreement(reps)
        out['pooled'] = PL.pool_replicas(reps); out['pooled']['verdict'] = DG.pooled_verdict(out['pooled'])
    return out


def _circle(lat, lon, r_km, n=72):
    from ..analysis.reachability import dest_km
    la, lo = dest_km(lat, lon, np.linspace(0, 360, n + 1), r_km)
    return [[float(x), float(y)] for x, y in zip(lo, la)]


def export_geojson(run_id, path=None, store=None, kinds=None, include_particles=True, include_observations=True) -> dict:
    S = _store(store); feats = []
    kinds = kinds or ['posterior', 'map', 'family_rep', 'feasible', 'best_fit', 'discovery', 'pt', 'joined', 'backward']
    for k in kinds:
        for t in S.get_trajectories(run_id, kind=k, limit=500):
            h = S.get_history(t['id'])
            if h is None: continue
            coords = [[float(lo), float(la)] for la, lo in zip(h['lat'], h['lon']) if np.isfinite(la) and np.isfinite(lo)]
            props = {'traj_id': t['id'], 'kind': t['kind'], 'family': t['family'], 'weight': t['weight'], 'loglik': t['loglik'],
                     'n_legs': t['n_legs'], 'preserved': bool(t['preserved']), 't_start': float(h['t'][0]), 't_end': float(h['t'][-1]),
                     **{kk: vv for kk, vv in (t['summary'] or {}).items() if isinstance(vv, (int, float, str, bool)) or vv is None}}
            if len(coords) >= 2:
                feats.append({'type': 'Feature', 'geometry': {'type': 'LineString', 'coordinates': coords}, 'properties': props})
                feats.append({'type': 'Feature', 'geometry': {'type': 'Point', 'coordinates': coords[-1]},
                              'properties': {**props, 'feature': 'end_point'}})
    if include_particles:
        p = S.latest_particles(run_id)
        if p is not None:
            for i in range(len(p['lat'])):
                feats.append({'type': 'Feature', 'geometry': {'type': 'Point', 'coordinates': [float(p['lon'][i]), float(p['lat'][i])]},
                              'properties': {'feature': 'particle', 'stage': int(p['stage']), 't': float(p['t']), 'w': float(p['w'][i]),
                                             'family': str(p['family'][i])}})
    if include_observations:
        r = S.get_run(run_id) or {}
        for o in (((r.get('result') or {}).get('problem') or {}).get('observations') or []):
            g = o.get('geo') if isinstance(o.get('geo'), dict) else None
            props = {'feature': 'observation', 'obs_id': o['id'], 'kind': o['kind'], 't': o['t'], 'mode': o['mode'], 'group': o['group']}
            geom = None
            if g and g.get('type') == 'ring':
                geom = {'type': 'LineString', 'coordinates': _circle(g['center'][0], g['center'][1], g['radius_km'])}
            elif g and g.get('type') == 'point' and 'lat' in g:
                geom = {'type': 'Point', 'coordinates': [g['lon'], g['lat']]}
            elif g and g.get('type') in ('Polygon', 'MultiPolygon', 'LineString', 'Point') and 'coordinates' in g:
                geom = {'type': g['type'], 'coordinates': g['coordinates']}
            else:
                v = o.get('value')
                if isinstance(v, dict) and 'lat' in v and 'lon' in v: geom = {'type': 'Point', 'coordinates': [v['lon'], v['lat']]}
                elif isinstance(v, (list, tuple)) and len(v) == 2 and all(isinstance(x, (int, float)) for x in v):
                    geom = {'type': 'Point', 'coordinates': [v[1], v[0]]}
            if geom: feats.append({'type': 'Feature', 'geometry': geom, 'properties': props})
    fc = {'type': 'FeatureCollection', 'features': feats,
          'properties': {'run_id': run_id, 'generator': 'mh370engine.runtime.export_geojson',
                         'note': 'trajectories are model outputs of this run; observation geometry as supplied by the evidence registry'}}
    if path:
        import json
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        json.dump(fc, open(path, 'w'))
    return fc
