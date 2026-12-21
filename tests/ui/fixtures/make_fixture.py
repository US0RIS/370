"""Generate tests/ui/fixtures/fixture_run.json -- a SYNTHETIC, recorded stand-in for the runtime store.

FIXTURE ONLY. Used by tests/ui and by `python -m mh370engine.server --fixture ...` during UI development. The
trajectories are dumb kinematic shapes (straight tracks with random speeds) and the "residuals" are random numbers:
nothing here is an engine result or a statement about where MH370 is. The file carries `_FIXTURE: true`; the
server refuses to load a file without it and the UI shows a red FIXTURE banner whenever it is served.

    python tests/ui/fixtures/make_fixture.py
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(370)
R = 6371008.8

SCHEMA = {
    '$schema': 'https://json-schema.org/draft/2020-12/schema',
    'title': 'Experiment (FIXTURE schema, shape follows docs/engine/RUNTIME_API.md section 3)',
    'type': 'object',
    'required': ['name', 'solver', 'budgets'],
    'properties': {
        'name': {'type': 'string', 'description': 'experiment name'},
        'extends': {'type': 'string', 'enum': ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H'], 'description': 'preset to inherit from'},
        'seed': {'type': 'integer', 'minimum': 0},
        'replicas': {'type': 'integer', 'minimum': 1, 'maximum': 64, 'default': 4},
        'physics': {'type': 'object', 'properties': {
            'tier': {'type': 'integer', 'enum': [0, 1, 2], 'default': 1},
            'bank_deg': {'type': 'number', 'minimum': 5, 'maximum': 35, 'default': 25},
            'wind': {'type': 'string', 'enum': ['era5', 'none'], 'default': 'era5'}}},
        'observations': {
            'type': 'object', 'description': 'per-observation constraint mode and uncertainty override',
            'additionalProperties': {'type': 'object', 'properties': {
                'mode': {'type': 'string', 'enum': ['hard', 'prob', 'diag', 'off']},
                'tol_sigma': {'type': 'number', 'minimum': 0.5, 'maximum': 10},
                'sigma': {'type': ['number', 'null'], 'description': 'override measurement sigma (native units)'}}}},
        'solver': {'type': 'object', 'required': ['n_particles'], 'properties': {
            'method': {'type': 'string', 'enum': ['smc', 'pt', 'de'], 'default': 'smc'},
            'n_particles': {'type': 'integer', 'minimum': 100, 'maximum': 10000000},
            'ess_target': {'type': 'number', 'minimum': 0.1, 'maximum': 0.99, 'default': 0.5},
            'min_family_quota': {'type': 'integer', 'minimum': 0},
            'max_legs': {'type': 'integer', 'minimum': 1, 'maximum': 40},
            'complexity_penalty': {'type': 'number', 'minimum': 0},
            'arc_guided_proposals': {'type': 'boolean', 'default': True}}},
        'budgets': {'type': 'object', 'properties': {
            'wall_minutes': {'type': 'number', 'minimum': 1},
            'max_evals': {'type': 'integer', 'minimum': 1000},
            'max_memory_gb': {'type': 'number', 'minimum': 0.5},
            'checkpoint_minutes': {'type': 'number', 'minimum': 1, 'default': 10}}},
    },
}
OBS = ['RADAR-182212', 'BTO-182527', 'BFO-182527', 'VIIRS-185537', 'BTO-194102', 'BTO-204104', 'BTO-214126',
       'BTO-224121', 'BFO-231400', 'BTO-001059', 'BTO-001929', 'BFO-001929', 'COVERAGE-SEABED']
CFG = {'name': 'fixture-demo', 'extends': 'B', 'seed': 1, 'replicas': 2,
       'physics': {'tier': 1, 'bank_deg': 25, 'wind': 'era5'},
       'observations': {o: {'mode': 'diag' if o.startswith('VIIRS') else 'prob', 'tol_sigma': 3.0, 'sigma': None} for o in OBS},
       'solver': {'method': 'smc', 'n_particles': 20000, 'ess_target': 0.5, 'min_family_quota': 200, 'max_legs': 6,
                  'complexity_penalty': 1.0, 'arc_guided_proposals': True},
       'budgets': {'wall_minutes': 120, 'max_evals': 50000000, 'max_memory_gb': 8, 'checkpoint_minutes': 10}}
OBS_T = {'BTO-182527': 66327.4, 'BTO-194102': 70862.9, 'BTO-204104': 74464.9, 'BTO-214126': 78086.9,
         'BTO-224121': 81681.9, 'BTO-001059': 87059.9, 'BTO-001929': 87569.4}
OBS_V = {'BTO-182527': 12520, 'BTO-194102': 11500, 'BTO-204104': 11740, 'BTO-214126': 12780, 'BTO-224121': 14540,
         'BTO-001059': 18040, 'BTO-001929': 18400}


def dest(lat, lon, brg, d):
    p1, l1, b, dd = math.radians(lat), math.radians(lon), math.radians(brg), d / R
    p2 = math.asin(math.sin(p1) * math.cos(dd) + math.cos(p1) * math.sin(dd) * math.cos(b))
    l2 = l1 + math.atan2(math.sin(b) * math.sin(dd) * math.cos(p1), math.cos(dd) - math.sin(p1) * math.sin(p2))
    return math.degrees(p2), math.degrees(l2)


def synth_traj(i, fam_track):
    """A synthetic path: NW leg, turn south at a random time, then a straight track. Not physics."""
    t = np.arange(66132.0, 88200.0, 120.0)
    lat, lon = 6.5, 96.5
    t_turn = 67000 + rng.uniform(0, 1500)
    trk2 = fam_track + rng.normal(0, 2.5)
    gs2 = rng.uniform(220, 250)
    t_exh = 87400 + rng.uniform(-200, 400)
    L = {k: [] for k in ('t', 'lat', 'lon', 'alt', 'gs', 'trk', 'tas', 'fuel', 'leg_index', 'vs', 'hdg', 'mass')}
    fuel, alt = 33500 - (66132 - 60000) * 1.9, 10668.0
    for tk in t:
        if tk < t_turn:
            trk, gs, leg = 296.0, 245.0, 0
        else:
            trk, gs, leg = trk2, gs2, 1
        if tk > t_exh:
            gs = max(80, gs - (tk - t_exh) * 0.9)
            alt = max(0.0, alt - 120 * 120 / 60)
        vs = -(120 * 2.0) / 60 if tk > t_exh and alt > 0 else 0.0
        lat, lon = dest(lat, lon, trk, gs * 120.0)
        fuel = max(0.0, fuel - 1.95 * 120 * (gs / 240))
        for k, v in zip(L, (tk, lat, lon, alt, gs, trk, gs * 0.97, fuel, leg, vs, (trk + 3) % 360, 174000 + fuel)):
            L[k].append(round(float(v), 5))
        if alt <= 0:
            break
    fam = f'F{int(fam_track)}'
    res = {o: round(float(rng.normal(0, 1.2)), 3) for o in OBS}
    pred = {o: round(OBS_V[o] - res[o] * 29, 1) for o in OBS_V}
    s = {'end_lat': L['lat'][-1], 'end_lon': L['lon'][-1], 'end_t': L['t'][-1], 'chi2': round(sum(v * v for v in res.values()), 3),
         'residuals': res, 'predicted': pred, 'measured': OBS_V, 'obs_t': OBS_T,
         'complexity': 2 + int(rng.integers(0, 3)), 'plausibility': round(float(rng.uniform(0, 1)), 3),
         'unsearched_p': round(float(rng.uniform(0, 1)), 3), 'accepted': bool(rng.uniform() > 0.3),
         'violations': {o: abs(v) > 3 for o, v in res.items()}}
    return {'id': f'fx-traj-{i:03d}', 'run_id': 'fx-run-1', 'kind': 'posterior' if i % 7 else 'family_rep', 'family': fam,
            'weight': round(float(rng.uniform(0.001, 0.02)), 5), 'loglik': round(-0.5 * s['chi2'], 3),
            'log_prior': -2.0, 'n_legs': 2, 'summary': s, 'preserved': 1, 'history': L}


def main():
    trajs = [synth_traj(i, [180, 186, 192][i % 3]) for i in range(30)]
    stages = []
    lz = 0.0
    labels = ['18:25 BTO/BFO', '18:40 call', 'VIIRS 18:55', 'Arc 1 19:41', 'Arc 2 20:41', 'Arc 3 21:41', 'Arc 4 22:41',
              '23:14 call', 'Arc 6 00:11', 'Arc 7 00:19']
    for k, lab in enumerate(labels):
        lz += float(rng.normal(-3, 1))
        stages.append({'run_id': 'fx-run-1', 'stage': k, 't_obs': 66327 + k * 2200, 'label': lab, 'n_temper': int(rng.integers(1, 6)),
                       'ess': round(float(rng.uniform(0.5, 0.9)) * 20000), 'log_z_inc': 0, 'log_z': round(lz, 3),
                       'n_alive': int(20000 - k * 600), 'acc_rate': round(float(rng.uniform(0.2, 0.5)), 3),
                       'n_families': 3, 'wall_s': 30 * (k + 1)})
    parts = []
    for k in range(len(labels)):
        n = 400
        tr = [trajs[j] for j in rng.integers(0, len(trajs), n)]
        frac = (k + 1) / len(labels)
        lat = [t['history']['lat'][min(len(t['history']['lat']) - 1, int(frac * len(t['history']['lat'])))] + rng.normal(0, 0.3) for t in tr]
        lon = [t['history']['lon'][min(len(t['history']['lon']) - 1, int(frac * len(t['history']['lon'])))] + rng.normal(0, 0.3) for t in tr]
        parts.append({'run_id': 'fx-run-1', 'stage': k, 't': [66327 + k * 2200], 'lat': [round(x, 4) for x in lat],
                      'lon': [round(x, 4) for x in lon], 'w': [round(float(x), 5) for x in rng.uniform(0, 1, n)],
                      'family': [t['family'] for t in tr], 'loglik': [round(float(x), 3) for x in rng.normal(-5, 2, n)]})
    events = []
    eid = 1
    for k, s in enumerate(stages):
        events.append({'id': eid, 'run_id': 'fx-run-1', 'ts': 1766300000 + k * 30, 'type': 'stage', 'level': 'info',
                       'payload': {kk: s[kk] for kk in ('stage', 'label', 'ess', 'log_z', 'n_alive', 'n_families', 'acc_rate')}})
        eid += 1
        events.append({'id': eid, 'run_id': 'fx-run-1', 'ts': 1766300000 + k * 30 + 1, 'type': 'progress', 'level': 'info',
                       'payload': {'progress': round((k + 1) / len(stages), 3), 'stage': k, 'n_stages': len(stages),
                                   'evals': (k + 1) * 2_000_000, 'wall_s': 30 * (k + 1)}})
        eid += 1
        if k == 4:
            events.append({'id': eid, 'run_id': 'fx-run-1', 'ts': 1766300000 + k * 30 + 2, 'type': 'family_died', 'level': 'warning',
                           'payload': {'family': 'F198', 'stage': k, 'killed_by': 'BTO-204104'}})
            eid += 1
    fams = [{'run_id': 'fx-run-1', 'family': f, 'key_json': '{}', 'first_stage': 0, 'last_stage': 9, 'status': 'alive',
             'killed_by': None, 'mass': m, 'log_evidence': None, 'n_particles': 0} for f, m in (('F180', 0.3), ('F186', 0.45), ('F192', 0.25))]
    fams.append({'run_id': 'fx-run-1', 'family': 'F198', 'key_json': '{}', 'first_stage': 0, 'last_stage': 4, 'status': 'dead',
                 'killed_by': 'BTO-204104', 'mass': 0.0, 'log_evidence': None, 'n_particles': 0})
    d = {'_FIXTURE': True,
         '_NOTE': 'SYNTHETIC UI DEVELOPMENT FIXTURE. Not engine output; not a statement about MH370. Generated by tests/ui/fixtures/make_fixture.py.',
         'schema': SCHEMA,
         'presets': [{'id': 'B', 'name': 'FIXTURE preset B', 'path': 'fixture://B', 'description': 'fixture preset', 'config': CFG}],
         'experiments': [{'id': 'fx-exp-1', 'name': 'FIXTURE demo experiment', 'preset': 'B', 'config': CFG,
                          'config_hash': 'fixture', 'created_at': '2026-12-21T00:00:00'}],
         'runs': [{'id': 'fx-run-1', 'experiment_id': 'fx-exp-1', 'replica': 0, 'seed': 1, 'label': 'replica 0', 'status': 'running',
                   'progress': 0.6, 'stage': 6, 'n_stages': 10, 'message': 'fixture', 'created_at': '2026-12-21T00:00:00'},
                  {'id': 'fx-run-2', 'experiment_id': 'fx-exp-1', 'replica': 1, 'seed': 2, 'label': 'replica 1', 'status': 'paused',
                   'progress': 0.3, 'stage': 3, 'n_stages': 10, 'message': 'fixture', 'created_at': '2026-12-21T00:00:00'}],
         'stages': stages, 'particles': parts, 'trajectories': trajs, 'families': fams, 'events': events,
         'resources': [{'run_id': 'fx-run-1', 'ts': 1766300000 + i * 10, 'cpu_pct': 80 + i % 7, 'rss_mb': 900 + i,
                        'sys_mem_pct': 40, 'gpu_util': None, 'gpu_mem_mb': None} for i in range(30)],
         'analyses': [{'id': 1, 'run_id': 'fx-run-1', 'kind': 'contradiction',
                       'result': {'verdict': 'not_found', 'subset': ['VIIRS', 'BTO'], 'detail': 'FIXTURE example'}}]}
    out = os.path.join(HERE, 'fixture_run.json')
    json.dump(d, open(out, 'w'), separators=(',', ':'))
    print(out, os.path.getsize(out) // 1024, 'KiB')


if __name__ == '__main__':
    main()
