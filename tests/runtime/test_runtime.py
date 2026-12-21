"""Runtime integration tests on the synthetic test-double config (tests/runtime/synthetic.yaml)."""
import copy, json, os, signal, subprocess, sys, threading, time
import numpy as np
import pytest
import yaml

from mh370engine import runtime as rt
from mh370engine.runtime import Store
from mh370engine.runtime.config import load_config, validate_config, apply_rules, parse_time, list_presets
from mh370engine.runtime.runner import Runner, worker_main
from tests.solver import fakes

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CFG = os.path.join(ROOT, 'tests', 'runtime', 'synthetic.yaml')


def cfg(**over):
    d = yaml.safe_load(open(CFG))
    for k, v in over.items():
        cur = d; ks = k.split('.')
        for kk in ks[:-1]: cur = cur.setdefault(kk, {})
        cur[ks[-1]] = v
    return d


def wait(pred, timeout=120, step=0.2):
    t0 = time.time()
    while time.time() - t0 < timeout:
        v = pred()
        if v: return v
        time.sleep(step)
    raise TimeoutError


# ------------------------------------------------------------------------------------------- config
def test_presets_validate_and_schema_file_in_sync():
    ps = list_presets()
    assert [p['id'] for p in ps] == list('ABCDEFGH')
    for p in ps:
        c = load_config(p['id'])
        assert c['name'].startswith(p['id'] + '_')
        assert c['model']['prior']['start']['lat'].get('anchor')       # data only via the evidence registry
    on_disk = json.load(open(os.path.join(ROOT, 'configs', 'experiments', 'schema.json')))
    assert on_disk == rt.config_schema()
    a = load_config('A'); rules = a['constraints']['rules']
    assert any(r['match'].get('kind') == 'viirs_light' and r['mode'] == 'hard' for r in rules)
    assert load_config('C')['constraints']['rules'][-1] == {'match': {'kind': 'viirs_light'}, 'mode': 'off'}
    assert load_config('F')['ablation']['mode'] == 'remove_each_group'
    assert len(load_config('H')['sweep']['variants']) == 3


def test_invalid_config_is_rejected():
    d = cfg(); d['solver']['pipeline'] = ['smc', 'nonsense']
    assert validate_config(d)
    d = cfg(); d['constraints'] = {'rules': [{'match': {'colour': 'red'}, 'mode': 'hard'}]}
    assert any('unknown match key' in e for e in validate_config(d))


def test_rules_and_double_counting():
    a = fakes.pos_obs('A', 10, 0, 0, 100, group='g'); b = fakes.pos_obs('B', 20, 0, 0, 100, group='g')
    out, audit = apply_rules([a, b], [{'match': {'group': 'g'}, 'mode': 'hard', 'tol_sigma': 2},
                                      {'match': {'id': 'B'}, 'mode': 'diag', 'sigma_scale': 2.0}])
    assert out[0].mode.value == 'hard' and out[0].tol_sigma == 2 and out[1].mode.value == 'diag' and out[1].sigma == 200
    b2 = fakes.pos_obs('B2', 20, 0, 0, 100); b2.depends_on = ['A']
    with pytest.raises(ValueError): apply_rules([a, b2], [])
    assert parse_time('18:22:12') == 66132 and parse_time('+1d 00:19:29.416') == 86400 + 1169.416
    assert parse_time('2014-03-08T00:11:00Z') == 86400 + 660


def test_variants_expand_ablation_and_sweep():
    d = cfg(); d['ablation'] = {'mode': 'remove_each_group', 'groups': 'all'}
    labels = [l for l, _ in rt.expand_variants(load_config(d))]
    assert labels == ['baseline', 'minus:g1', 'minus:g2', 'minus:g3']
    d = cfg(); d['sweep'] = {'variants': [{'label': 'a', 'set': {'model.t_end': 3600}}, {'label': 'b', 'set': {'model.t_end': 5400}}]}
    v = rt.expand_variants(load_config(d))
    assert [x[1]['model']['t_end'] for x in v] == [3600, 5400]


# ------------------------------------------------------------------------------------------- store / end-to-end
def test_end_to_end_run_store_export_compare(tmp_path):
    db = str(tmp_path / 'db.sqlite')
    rids = rt.launch(CFG, store=db, detach=False)
    S = Store(db)
    r = S.get_run(rids[0])
    assert r['status'] == 'completed', r['message']
    res = r['result']
    assert res['smc']['status'] == 'completed' and np.isfinite(res['smc']['logZ'])
    assert res['feasibility']['probabilistic'] is False
    assert S.get_stages(rids[0]) and S.latest_particles(rids[0]) is not None
    tr = S.get_trajectories(rids[0], kind='posterior')
    assert tr and {'residuals', 'predicted', 'measured', 'obs_t', 'violations'} <= set(tr[0]['summary'])
    h = S.get_history(tr[0]['id'])
    assert {'t', 'lat', 'lon', 'alt', 'vs', 'hdg', 'trk', 'gs'} <= set(h)
    ev = S.events_since(0, rids[0])
    types = {e['type'] for e in ev}
    assert {'stage', 'discovery', 'checkpoint', 'status'} <= types
    assert any(e['payload'].get('what') == 'new_best_fit' for e in ev if e['type'] == 'discovery')
    assert any(t['preserved'] for t in S.get_trajectories(rids[0], limit=1000))
    fc = rt.export_geojson(rids[0], str(tmp_path / 'x.geojson'), store=db)
    kinds = {f['geometry']['type'] for f in fc['features']}
    assert 'LineString' in kinds and 'Point' in kinds and os.path.exists(tmp_path / 'x.geojson')
    rid2 = rt.launch(CFG, store=db, detach=False)[0]
    cmp = rt.compare([rids[0], rid2], store=db)
    assert cmp['pairs'][0]['delta_logZ'] == pytest.approx(0.0, abs=1e-9)      # same seed -> identical
    S.add_layer(rids[0], 'coverage_gaps', {'type': 'FeatureCollection', 'features': []}, {'source': 'test'})
    assert S.get_layers(rids[0])[0]['name'] == 'coverage_gaps'
    st = rt.status(store=db)
    assert len(st) == 2


def test_contradictory_config_yields_verdict(tmp_path):
    d = cfg()
    d['model']['observations_inline'] = [
        {'kind': 'position', 'id': 'A', 't': 1800, 'lat': -3.55, 'lon': -0.05, 'sigma': 3000, 'group': 'gA', 'mode': 'hard'},
        {'kind': 'position', 'id': 'B', 't': 3600, 'lat': 12.0, 'lon': 0.0, 'sigma': 3000, 'group': 'gB', 'mode': 'hard'}]
    d['model']['t_end'] = 3600
    d['solver'] = {'pipeline': ['smc', 'contradiction', 'ranking'], 'smc': {'n_particles': 200, 'n_mcmc': 2},
                   'contradiction': {'max_events': 0, 'seeds': [0], 'methods': ['de'], 'max_evals_per_run': 500}}
    db = str(tmp_path / 'db.sqlite')
    rid = rt.launch(d, store=db, detach=False)[0]
    res = Store(db).get_run(rid)['result']
    assert res['smc']['status'] == 'no_admissible_particles' and res['smc']['verdict'] == 'not_found'
    assert 'families' not in res['smc'] or res['smc']['families'] == []
    assert not Store(db).get_trajectories(rid, kind='posterior')
    c = res['contradiction']
    assert c['verdict'] == 'proved_infeasible' and sorted(c['deletion_filter']['iis']) in (['gA', 'gB'], ['gB'])


def test_pause_resume_stop_control(tmp_path):
    d = cfg(); d['solver']['smc'] = {'n_particles': 600, 'n_mcmc': 3}; d['solver']['pipeline'] = ['smc', 'pt']
    d['solver']['pt'] = {'n_chains': 2, 'n_temps': 2, 'n_iter': 400}
    db = str(tmp_path / 'db.sqlite')
    c = load_config(d); S = Store(db)
    eid = S.create_experiment('t', None, yaml.safe_dump(c)); rid = S.create_run(eid, 0, 5, 'main', c)
    th = threading.Thread(target=lambda: worker_main(db, rid), daemon=True); th.start()
    wait(lambda: S.get_run(rid)['status'] == 'running' and S.get_stages(rid))
    rt.pause(rid, store=db)
    wait(lambda: S.get_run(rid)['status'] == 'paused')
    n_ev = len(S.events_since(0, rid, types=['progress'])); time.sleep(1.5)
    assert len(S.events_since(0, rid, types=['progress'])) == n_ev            # no work while paused
    assert S.latest_checkpoint(rid) is not None
    rt.resume(rid, store=db)
    wait(lambda: S.get_run(rid)['status'] == 'running')
    rt.stop(rid, store=db)
    wait(lambda: S.get_run(rid)['status'] == 'stopped'); th.join(10)
    assert not th.is_alive()
    # resume after stop respawns from the checkpoint and completes (foreground here)
    rt.resume(rid, store=db, detach=False)
    assert S.get_run(rid)['status'] == 'completed'


def test_checkpoint_kill_resume_is_bit_identical(tmp_path):
    d = cfg(seed=21); d['solver'] = {'pipeline': ['smc', 'pt'], 'smc': {'n_particles': 2500, 'n_mcmc': 4},
                                     'pt': {'n_chains': 2, 'n_temps': 2, 'n_iter': 60}, 'n_posterior_store': 20}
    d['model']['propagator']['kwargs'] = {'substep': 20.0}
    d['resources'] = {'monitor_every_s': 2.0, 'gpu': False}
    cpath = str(tmp_path / 'c.yaml'); yaml.safe_dump(d, open(cpath, 'w'))
    ref_db = str(tmp_path / 'ref.sqlite')
    ref = Store(ref_db).get_run(rt.launch(cpath, store=ref_db, detach=False)[0])['result']
    db = str(tmp_path / 'kill.sqlite')
    env = dict(os.environ, PYTHONPATH=ROOT)
    out = subprocess.run([sys.executable, '-m', 'mh370engine', 'run', cpath, '--store', db], cwd=ROOT, env=env,
                         capture_output=True, text=True, timeout=60)
    rid = json.loads(out.stdout)['runs'][0]
    S = Store(db)
    wait(lambda: S.get_run(rid)['pid'] and len(S.get_stages(rid)) >= 1 and S.latest_checkpoint(rid), timeout=120, step=0.05)
    pid = S.get_run(rid)['pid']
    os.kill(pid, signal.SIGKILL)
    wait(lambda: not rt.api.pid_alive(pid), timeout=20)
    assert S.get_run(rid)['status'] == 'running'          # crashed mid-run: status still says running
    action = rt.resume(rid, store=db, detach=False)
    assert action == 'ran in foreground'
    r = S.get_run(rid)
    assert r['status'] == 'completed'
    assert any('resumed from checkpoint' in e['payload'].get('msg', '') for e in S.events_since(0, rid, types=['log']))
    assert r['result']['smc']['logZ'] == ref['smc']['logZ']
    assert r['result']['smc']['end_lat_q'] == ref['smc']['end_lat_q']
    assert r['result']['pt']['acceptance'] == ref['pt']['acceptance']


def test_concurrent_experiments_with_worker_pool(tmp_path):
    db = str(tmp_path / 'db.sqlite')
    d = cfg(); d['solver'] = {'pipeline': ['smc'], 'smc': {'n_particles': 200, 'n_mcmc': 2}}; d['replicas'] = 2; d['workers'] = 2
    r1 = rt.launch(d, store=db, detach=False)              # 2 replicas on a 2-process spawn pool
    d2 = copy.deepcopy(d); d2['name'] = 'second'; d2['seed'] = 99
    r2 = rt.launch(d2, store=db, detach=True)              # detached workers
    S = Store(db)
    wait(lambda: all(S.get_run(r)['status'] == 'completed' for r in r1 + r2), timeout=180)
    pids = {S.get_run(r)['pid'] for r in r1}
    assert len(r1) == 2 and os.getpid() not in pids
    res = [S.get_run(r)['result']['smc']['logZ'] for r in r1]
    assert res[0] != res[1]                                 # replicas use different seeds


def test_replicas_are_pooled_in_diagnostics_and_compare(tmp_path):
    """3 stratified replicas run one after another: the last one's diagnostics pool all of them (analysis/pooling.py)
    with jackknife standard errors and a verdict; PT runs only on replica 0 (pt.replicas = 1); `compare` pools too."""
    db = str(tmp_path / 'db.sqlite')
    d = cfg(); d['replicas'] = 3; d['workers'] = 1
    d['model']['prior']['lateral_modes'] = {'CTT': 1, 'CTH': 1}
    d['solver'] = {'pipeline': ['smc', 'pt', 'diagnostics'], 'smc': {'n_particles': 200, 'n_mcmc': 2, 'stratify': 'lat_mode'},
                   'pt': {'n_chains': 2, 'n_temps': 2, 'n_iter': 10, 'replicas': 1}}
    rids = rt.launch(d, store=db, detach=False)
    S = Store(db)
    runs = [S.get_run(r) for r in rids]
    assert all(r['status'] == 'completed' for r in runs)
    assert 'pt' in runs[0]['result'] and 'pt' not in runs[1]['result'] and 'pt' not in runs[2]['result']
    sd = runs[0]['result']['smc']['strata_detail']
    assert set(sd) == {'CTT', 'CTH'} and 'end_band_mass' in sd['CTT']['dists'] and len(sd['CTT']['x']['end_lat']) == 400
    diag = runs[2]['result']['diagnostics']
    po = diag['pooled']
    assert po['n'] == 3 and diag['replica_agreement']['n'] == 3
    assert np.isclose(sum(v['mass'] for v in po['strata'].values()), 1.0)
    assert all(np.isfinite(v['mass_se']) for v in po['strata'].values())
    assert np.isfinite(po['logZ_se']) and 'end_band_mass' in po['predicted_tv_repeat']
    assert set(po['verdict']) >= {'pooled_converged', 'pooled_resting_point_converged'}
    c = rt.compare(rids, db)
    assert c['pooled']['n'] == 3 and abs(c['pooled']['logZ'] - po['logZ']) < 1e-9
