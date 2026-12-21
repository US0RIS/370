"""E21 minimal physical relaxations (non-probabilistic).

For a conflicting constraint set, make ONE physical knob a free search dimension (box much wider than its published
range) and minimise |knob - nominal| subject to every constraint at 3 sigma (KnobPenalty: 1e3 * constraint penalty +
|delta| / scale). The smallest feasible change found is an UPPER bound on the true minimal change (an optimiser can miss
smaller ones). Every reported value is re-verified: the knob is fixed at the found value and a plain feasibility search
must return a witness.

Slack-type relaxations (how far must ONE evidence group move?) use the L1 minimal relaxation with all other groups
weighted x1000 (feasibility.Penalty power=1, group_weights).

  python run_knobs.py K01 [K02 ...]  -> experiments/E21_contradictions/knobs/<K>.json
"""
import json, os, sys, time, traceback
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
from run_tests import SAT, load_pool, pool_seeds, log, FUEL0_FIXED

KDIR = os.path.join(L.OUT, 'knobs'); os.makedirs(KDIR, exist_ok=True)
SVF = {**SAT, 'viirs': 'hard', 'logon': 'hard'}
SVC = {**SAT, 'viirs': 'hard', 'cov_p2': 'hard'}
SVFC = {**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}
SF = {**SAT, 'logon': 'hard'}

# name: (groups, knob spec, note).  knob spec: ('knob', {name: (ref, scale)}, nuisance/start overrides)
#                                              ('slack', group_to_relax)
KNOBS = {
    'K01_pda_SVF':   (SVF, ('knob', {'pda': (0.015, 0.001)}, {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06}}}),
                      'fuel-flow factor (PDA) needed for SATCOM+VIIRS+fuel'),
    'K02_fuel0_SVF': (SVF, ('knob', {'start.fuel': (34212.2, 34.2)}, {'start': {'fuel': {'dist': 'uniform', 'lo': 31000.0, 'hi': 38000.0}}}),
                      'fuel on board at 18:22 needed'),
    'K03_kT_SVF':    (SVF, ('knob', {'kT': (0.03, 0.001)}, {'nuisance': {'kT': {'dist': 'uniform', 'lo': -0.10, 'hi': 0.10}}}),
                      'ISA-deviation fuel-flow coefficient needed (temperature effect)'),
    'K04_bfo_SVF':   (SVF, ('knob', {'bfo_bias': (0.0, 0.2)}, {'nuisance': {'bfo_bias': {'dist': 'uniform', 'lo': -40.0, 'hi': 40.0}}}),
                      'BFO bias needed'),
    'K05_wind_SVF':  (SVF, ('knob', {'wind_bias_u': (0.0, 0.2), 'wind_bias_v': (0.0, 0.2)},
                            {'nuisance': {'wind_bias_u': {'dist': 'uniform', 'lo': -20.0, 'hi': 20.0},
                                          'wind_bias_v': {'dist': 'uniform', 'lo': -20.0, 'hi': 20.0}}}),
                      'uniform ERA5 wind bias needed (L1 in m/s)'),
    'K06_viirsmiss_SVF': (SVF, ('slack', 'viirs'), 'how far from the pixel must the path pass (SATCOM+fuel exact)'),
    'K07_logon_SVF': (SVF, ('slack', 'logon'), 'fuel-exhaustion timing shortfall (SATCOM+VIIRS exact)'),
    'K08_satcom_SVF': (SVF, ('slack', 'satcom'), 'SATCOM residual needed (VIIRS+fuel exact)'),
    'K09_pda_SF':    (SF, ('knob', {'pda': (0.015, 0.001)}, {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06}}}),
                      'PDA range compatible with SATCOM+fuel (no VIIRS)'),
    'K10_viirsmiss_SVC': (SVC, ('slack', 'viirs'), 'pixel miss needed to end outside P2 (SATCOM+P2 exact)'),
    'K11_cov_SVC':   (SVC, ('slack', 'coverage'), 'coverage violation needed (SATCOM+VIIRS exact)'),
    'K12_pda_SVFC':  (SVFC, ('knob', {'pda': (0.015, 0.001)}, {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06}}}),
                      'PDA needed for the full preset-A set'),
    'K13_bfo_SVC':   (SVC, ('knob', {'bfo_bias': (0.0, 0.2)}, {'nuisance': {'bfo_bias': {'dist': 'uniform', 'lo': -40.0, 'hi': 40.0}}}),
                      'BFO bias needed for SATCOM+VIIRS+P2'),
    'K14_pda_hi_SF': (SF, ('knob', {'pda': (0.060, 0.001)}, {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06}}}),
                      'largest PDA compatible with SATCOM+fuel (pull to +6%)'),
    'K15_pda_lo_SF': (SF, ('knob', {'pda': (-0.060, 0.001)}, {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06}}}),
                      'smallest PDA compatible with SATCOM+fuel (pull to -6%)'),
    'K16_pda_hi_SVF': (SVF, ('knob', {'pda': (0.060, 0.001)}, {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06}}}),
                      'largest PDA compatible with SATCOM+VIIRS+fuel'),
    'K17_pda_SVFC_glide': (SVFC, ('knob', {'pda': (0.015, 0.001)},
                                  {'nuisance': {'pda': {'dist': 'uniform', 'lo': -0.06, 'hi': 0.06},
                                                'eof_family': {'dist': 'bernoulli', 'p': 1.0},
                                                'eof_glide_dpsi': {'dist': 'uniform', 'lo': -180.0, 'hi': 180.0},
                                                'eof_glide_kcas': {'dist': 'uniform', 'lo': 220.0, 'hi': 270.0},
                                                'eof_ld': {'dist': 'uniform', 'lo': 15.0, 'hi': 19.0}}}),
                           'PDA needed for the full preset-A set when a piloted glide is allowed'),
    'K18_fuel0_SVFC_glide': (SVFC, ('knob', {'start.fuel': (34212.2, 34.2)},
                                  {'start': {'fuel': {'dist': 'uniform', 'lo': 31000.0, 'hi': 38000.0}},
                                   'nuisance': {'eof_family': {'dist': 'bernoulli', 'p': 1.0},
                                                'eof_glide_dpsi': {'dist': 'uniform', 'lo': -180.0, 'hi': 180.0},
                                                'eof_glide_kcas': {'dist': 'uniform', 'lo': 220.0, 'hi': 270.0},
                                                'eof_ld': {'dist': 'uniform', 'lo': 15.0, 'hi': 19.0}}}),
                           'FOB needed for the full preset-A set when a piloted glide is allowed'),
}
STRUCTS = ('LNAV/MACH+turn', 'CTT/MACH+turn', 'LNAV/LRC+turn', 'CTT/LRC+turn')


def run_knob(name, max_evals=4000):
    groups, spec, note = KNOBS[name]
    # one knob at a time: FOB fixed at the Boeing value unless it is the knob -- for sets that contain the fuel-exhaustion
    # constraint. Sets without it (VIIRS x coverage) keep the FOB prior box (FOB only matters there through the 00:19 BTOs).
    kw = {'start': {'fuel': FUEL0_FIXED}} if 'logon' in groups else {}
    if spec[0] == 'knob':
        for k, v in spec[2].items(): kw[k] = {**kw.get(k, {}), **v}
    pb = L.make_problem(groups, **kw)
    gm = L.group_map(pb); cons = [i for v in gm.values() for i in v]
    pool = load_pool()
    structs = [s for s in L.structures('base') if s[0] in STRUCTS]
    if spec[0] == 'knob':
        pen = L.KnobPenalty(pb, cons, knobs=spec[1], power=2)
    else:
        gw = {g: 1000.0 for g in ('radar', 'satcom', 'logon', 'viirs', 'coverage', 'physics')}; gw[spec[1]] = 1.0
        pen = L.StrictPenalty(pb, cons, power=1, group_weights=gw)
    t0 = time.time(); runs = []
    log(name, note)
    for st in structs:
        codec = L.make_codec(pb, st)
        xs = pool_seeds(pool, st, pb, want_viirs=('viirs' in groups))(codec)
        for sd in (0, 1):
            r = L._run('cmaes', pb, codec, pen, sd, max_evals, False, x0=xs[sd % len(xs)]).to_dict()
            r['structure'] = st[0]
            prog = r['best_program']
            sm = L.summarize(pb, prog, cons)
            if spec[0] == 'knob':
                kv = {n: (prog['start'][n[6:]] if n.startswith('start.') else prog['nuisance'][n]) for n in spec[1]}
            else:
                kv = {'slack_' + spec[1]: r['group_slack'].get(spec[1], None)}
            zmax = {i: z for i, z in sm['z'].items() if z is not None and z > pb.obs[i].tol_sigma + 1e-6}
            if 'LOGON-001929' in cons and not sm['airborne_at_logon']: zmax['LOGON-001929(airborne)'] = 'impact before log-on'
            runs.append({'structure': st[0], 'seed': sd, 'feasible_flag': r['feasible'], 'best_penalty': r['best_penalty'],
                         'knob': kv, 'violations': zmax, 'n_evals': r['n_evals'], 'summary': {k: v for k, v in sm.items() if k != 'z'},
                         'z': sm['z']})
            log(f'  {st[0]:18s} s{sd} feas={r["feasible"]} pen={r["best_penalty"]:.4g} knob={kv} viol={list(zmax)[:4]} '
                f'MEFE={sm["t_mefe"]} imp={sm["t_impact"]} FL{sm["alt_ft_1941"]/100:.0f} end={sm["end_lat"]:.2f},{sm["end_lon"]:.2f}')
    res = {'name': name, 'note': note, 'groups': groups, 'spec': spec[:2] if spec[0] == 'knob' else spec, 'runs': runs,
           'wall_s': time.time() - t0, 'probabilistic': False}
    # verification of the best feasible knob value
    feas = [r for r in runs if r['feasible_flag'] and not r['violations']]
    if spec[0] == 'knob' and feas:
        best = min(feas, key=lambda r: sum(abs(r['knob'][n] - spec[1][n][0]) / spec[1][n][1] for n in spec[1]))
        res['best'] = best
        fixed = {}
        for n, v in best['knob'].items():
            if n.startswith('start.'): fixed.setdefault('start', {})[n[6:]] = {'dist': 'fixed', 'value': v}
            else: fixed.setdefault('nuisance', {})[n] = {'dist': 'fixed', 'value': v}
        if 'logon' in groups: fixed.setdefault('start', {}).setdefault('fuel', FUEL0_FIXED)
        pb2 = L.make_problem(groups, **fixed)
        st = [s for s in structs if s[0] == best['structure']][0]
        prog = best['summary']['program']
        s = L.search(pb2, cons, [st], seeds=(0,), methods=('cmaes',), max_evals=1500,
                     x0s={st[0]: lambda c: [L.x_from_program(c, prog, pb2.space)]}, log=log)
        res['verification'] = {'knob_fixed': best['knob'], 'witness': bool(s['witness']),
                               'summary': L.summarize(pb2, s['witness']['best_program'], cons) if s['witness'] else None}
        log(name, 'BEST', best['structure'], best['knob'], 'verified' if s['witness'] else 'NOT verified')
    elif spec[0] == 'slack':
        best = min(runs, key=lambda r: r['best_penalty'])
        res['best'] = best
        log(name, 'BEST slack', best['structure'], best['knob'], best['violations'])
    L.jdump(res, os.path.join(KDIR, name + '.json'))
    return res


if __name__ == '__main__':
    for n in sys.argv[1:]:
        try: run_knob(n)
        except Exception: traceback.print_exc()
