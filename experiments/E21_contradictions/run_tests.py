"""E21 feasibility / contradiction tests (non-probabilistic, ADR-3/ADR-11).

  python run_tests.py pool                 # phase 0: witnesses for SATCOM(+VIIRS) per structure -> data/cache/e21/pool.json
  python run_tests.py test T4 [T5 ...]     # feasibility tests -> experiments/E21_contradictions/tests/<T>.json
  python run_tests.py list

Each test: analytic reachability (engine), then structured searches: per structure CMA-ES warm-started from two
different pool witnesses (seeds 0, 1) + DE from a Latin-hypercube start (seed 0, global). Verdict by the engine's
analysis.contradiction.verdict_from_search on the runs (seed agreement, coverage, bound activity, complexity gain);
a witness = feasible. No verdict here is a proof unless it is 'proved_infeasible' (analytic).
"""
import json, os, sys, time, traceback
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L

SAT = {'radar': 'hard', 'bto': 'hard', 'bfo': 'hard'}
FUEL0_FIXED = {'dist': 'fixed', 'value': 34212.2045}
TESTS = {
    # name: (groups, structure kind, extra problem kwargs, note)
    'T01_sat':                (dict(SAT), 'base', {}, 'radar + BTO + BFO'),
    'T02_sat_fuel':           ({**SAT, 'logon': 'hard'}, 'base', {}, 'SATCOM + log-on/fuel exhaustion'),
    'T03_sat_viirs':          ({**SAT, 'viirs': 'hard'}, 'base', {}, 'SATCOM + VIIRS hard'),
    'T04_sat_viirs_fuel':     ({**SAT, 'viirs': 'hard', 'logon': 'hard'}, 'base', {}, 'SATCOM + VIIRS + fuel'),
    'T05_sat_cov':            ({**SAT, 'cov_p2': 'hard'}, 'base', {}, 'SATCOM + confirmed-sonar exclusion (POD 0.925, thr 0.5)'),
    'T06_sat_fuel_cov':       ({**SAT, 'logon': 'hard', 'cov_p2': 'hard'}, 'base', {}, 'SATCOM + fuel + P2'),
    'T07_sat_viirs_cov':      ({**SAT, 'viirs': 'hard', 'cov_p2': 'hard'}, 'base', {}, 'SATCOM + VIIRS + P2'),
    'T08_A_all':              ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'base', {}, 'preset A set'),
    'T09_sat_fuel_covall':    ({**SAT, 'logon': 'hard', 'cov_all': 'strict'}, 'base', {}, 'SATCOM + fuel + every layer strict (G)'),
    'T10_radar_viirs_fuel':   ({'radar': 'hard', 'viirs': 'hard', 'logon': 'hard'}, 'base', {}, 'no SATCOM'),
    'T11_bto_viirs_fuel':     ({'radar': 'hard', 'bto': 'hard', 'viirs': 'hard', 'logon': 'hard'}, 'base', {}, 'no BFO'),
    'T12_bfo_viirs_fuel':     ({'radar': 'hard', 'bfo': 'hard', 'viirs': 'hard', 'logon': 'hard'}, 'base', {}, 'no BTO'),
    'T13_sat_viirs_fuel_late': ({**SAT, 'viirs': 'hard', 'logon': 'hard'}, 'late', {}, 'changes after 19:41 allowed'),
    'T14_A_all_late':         ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'late', {}, 'preset A, changes after 19:41'),
    'T15_sat_viirs_fuel_climb': ({**SAT, 'viirs': 'hard', 'logon': 'hard'}, 'climb', {}, 'climb between 18:40 and 19:41'),
    'T16_A_all_glide':        ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'base',
                               {'nuisance': {'eof_family': {'dist': 'bernoulli', 'p': 1.0},
                                             'eof_glide_dpsi': {'dist': 'uniform', 'lo': -180.0, 'hi': 180.0},
                                             'eof_glide_kcas': {'dist': 'uniform', 'lo': 220.0, 'hi': 270.0},
                                             'eof_ld': {'dist': 'uniform', 'lo': 15.0, 'hi': 19.0}}},
                               'preset A with a piloted glide after MEFE (EOF family 1)'),
    'T17_sat_viirs_cov_glide': ({**SAT, 'viirs': 'hard', 'cov_p2': 'hard'}, 'base',
                               {'nuisance': {'eof_family': {'dist': 'bernoulli', 'p': 1.0},
                                             'eof_glide_dpsi': {'dist': 'uniform', 'lo': -180.0, 'hi': 180.0},
                                             'eof_glide_kcas': {'dist': 'uniform', 'lo': 220.0, 'hi': 270.0},
                                             'eof_ld': {'dist': 'uniform', 'lo': 15.0, 'hi': 19.0}}},
                               'SATCOM + VIIRS + P2 with a piloted glide'),
    # fuel on board at 18:22 fixed at the Boeing value (34,212 kg) instead of the prior box N(34212, 350) +-4 sigma
    'T02F_sat_fuel_fuel0fixed': ({**SAT, 'logon': 'hard'}, 'base', {'start': {'fuel': FUEL0_FIXED}}, 'SATCOM + fuel, FOB fixed'),
    'T04F_sat_viirs_fuel_fuel0fixed': ({**SAT, 'viirs': 'hard', 'logon': 'hard'}, 'base', {'start': {'fuel': FUEL0_FIXED}},
                                       'SATCOM + VIIRS + fuel, FOB fixed'),
    'T08F_A_all_fuel0fixed': ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'base', {'start': {'fuel': FUEL0_FIXED}},
                              'preset A, FOB fixed'),
    'T13F_sat_viirs_fuel_late_fuel0fixed': ({**SAT, 'viirs': 'hard', 'logon': 'hard'}, 'late', {'start': {'fuel': FUEL0_FIXED}},
                                            'changes after 19:41, FOB fixed'),
    'T15F_sat_viirs_fuel_climb_fuel0fixed': ({**SAT, 'viirs': 'hard', 'logon': 'hard'}, 'climb', {'start': {'fuel': FUEL0_FIXED}},
                                             'climb 18:40-19:41, FOB fixed'),
    # deletion-filter tests (drop radar / BTO / BFO from the conflicting sets)
    'D1_bto_bfo_fuel_F': ({'bto': 'hard', 'bfo': 'hard', 'logon': 'hard'}, 'base', {'start': {'fuel': FUEL0_FIXED}}, 'no radar, FOB fixed'),
    'D2_radar_bfo_fuel_F': ({'radar': 'hard', 'bfo': 'hard', 'logon': 'hard'}, 'base', {'start': {'fuel': FUEL0_FIXED}}, 'no BTO, FOB fixed'),
    'D3_radar_bto_fuel_F': ({'radar': 'hard', 'bto': 'hard', 'logon': 'hard'}, 'base', {'start': {'fuel': FUEL0_FIXED}}, 'no BFO, FOB fixed'),
    'D4_radar_bto_cov': ({'radar': 'hard', 'bto': 'hard', 'cov_p2': 'hard'}, 'base', {}, 'no BFO, P2'),
    'D5_radar_bfo_cov': ({'radar': 'hard', 'bfo': 'hard', 'cov_p2': 'hard'}, 'base', {}, 'no BTO, P2'),
    'D6_bto_bfo_cov': ({'bto': 'hard', 'bfo': 'hard', 'cov_p2': 'hard'}, 'base', {}, 'no radar, P2'),
    'T16F_A_all_glide_fuel0fixed': ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'base',
                               {'start': {'fuel': FUEL0_FIXED},
                                'nuisance': {'eof_family': {'dist': 'bernoulli', 'p': 1.0},
                                             'eof_glide_dpsi': {'dist': 'uniform', 'lo': -180.0, 'hi': 180.0},
                                             'eof_glide_kcas': {'dist': 'uniform', 'lo': 220.0, 'hi': 270.0},
                                             'eof_ld': {'dist': 'uniform', 'lo': 15.0, 'hi': 19.0}}},
                               'preset A + piloted glide, FOB fixed'),
    'T05M_sat_cov_othermodes': (dict(SAT, cov_p2='hard'), 'modes', {}, 'SATCOM + P2 with CMT/CMH/CTH structures'),
    'T02M_sat_fuel_othermodes_F': ({**SAT, 'logon': 'hard'}, 'modes', {'start': {'fuel': FUEL0_FIXED}}, 'SATCOM + fuel, CMT/CMH/CTH, FOB fixed'),
    'T05L_sat_cov_late': (dict(SAT, cov_p2='hard'), 'late', {}, 'SATCOM + P2, a change after 19:41 allowed'),
    'T07L_sat_viirs_cov_late': ({**SAT, 'viirs': 'hard', 'cov_p2': 'hard'}, 'late', {}, 'SATCOM + VIIRS + P2, change after 19:41'),
    'T14F_A_all_late_fuel0fixed': ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'late', {'start': {'fuel': FUEL0_FIXED}},
                                   'preset A, change after 19:41, FOB fixed'),
    'T14R_A_all_late': ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_p2': 'hard'}, 'late', {}, 'preset A, change after 19:41 (rerun, richer pool)'),
    'T09L_sat_fuel_covall_late_F': ({**SAT, 'logon': 'hard', 'cov_all': 'strict'}, 'late', {'start': {'fuel': FUEL0_FIXED}},
                                    'SATCOM + fuel + every layer strict, change after 19:41, FOB fixed'),
    'T18L_A_covall_late_F': ({**SAT, 'viirs': 'hard', 'logon': 'hard', 'cov_all': 'strict'}, 'late', {'start': {'fuel': FUEL0_FIXED}},
                             'SATCOM + VIIRS + fuel + every layer strict, change after 19:41, FOB fixed'),
}
POOL = os.path.join(L.CACHE, 'pool.json')
TDIR = os.path.join(L.OUT, 'tests')
os.makedirs(TDIR, exist_ok=True)
SEEDS_E05 = [dict(alt_ft=41000, mach=0.835, trk1=185.5), dict(alt_ft=39300, mach=0.82, trk1=185.0),
             dict(alt_ft=26000, mach=0.775, trk1=185.85), dict(alt_ft=35000, mach=0.82, trk1=188.0, lrc=0.99)]


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def load_pool():
    return json.load(open(POOL)) if os.path.exists(POOL) else []


def pool_seeds(pool, st, pb, want_viirs=True, k=2):
    """x0 list for a structure from pool witnesses (any structure) mapped through their physical parameters."""
    label, lm, sm, ev, taub = st
    cands = [p for p in pool if ('viirs' in p['groups']) or not want_viirs]
    cands = sorted(cands, key=lambda p: (p['structure'] != label, -(p['summary'].get('mefe_s') or 0)))
    out = []
    def f(codec):
        xs = []
        for p in cands:
            s = p['summary']; prog = p['program']
            if p['structure'] == label:
                xs.append(L.x_from_program(codec, prog, pb.space))
            else:
                mach = prog['leg0']['spd_param'] if prog['leg0']['spd_mode'] == 'MACH' else 0.82
                xs.append(L.seed_vector(codec, pb, alt_ft=s['alt_ft_1941'], trk0=prog['leg0']['lat_param'],
                                        t_turn=pb.space.t_of(prog['events'][0]['tau']), trk1=prog['events'][0]['val'],
                                        mach=mach, lrc=(prog['leg0']['spd_param'] if prog['leg0']['spd_mode'] == 'LRC' else 1.0),
                                        alt2_ft=s['alt_ft_1941'], fuel=prog['start']['fuel'],
                                        extra={'n.bfo_bias': prog['nuisance'].get('bfo_bias', 0.0)}))
            if len(xs) >= k: break
        if not xs:
            xs = [L.seed_vector(codec, pb, **SEEDS_E05[i]) for i in range(k)]
        return xs
    return f


def build_pool(which='viirs'):
    groups = {**SAT, 'viirs': 'hard'} if which == 'viirs' else dict(SAT)
    pb = L.make_problem(groups)
    cons = [i for v in L.group_map(pb).values() for i in v]
    for st in L.structures('base'):
        pool = load_pool()
        if any(p['structure'] == st[0] and sorted(p['groups']) == sorted(groups) for p in pool): continue
        codec = L.make_codec(pb, st)
        xs = [L.seed_vector(codec, pb, **SEEDS_E05[i]) for i in range(4)]
        w, runs = L.find_witness(groups, st, xs, log=log, pb=pb, cons=cons)
        if w:
            sm = L.summarize(pb, w['best_program'])
            pool = load_pool()
            pool.append({'groups': list(groups), 'structure': st[0], 'program': w['best_program'],
                         'summary': {k: v for k, v in sm.items() if k not in ('program',)}})
            L.jdump(pool, POOL)
            log('witness', st[0], sorted(groups), 'end', round(sm['end_lat'], 2), 'MEFE', sm['t_mefe'], 'impact', sm['t_impact'],
                'FL', round(sm['alt_ft_1941'] / 100))
        else:
            log('no witness', st[0], sorted(groups))


def build_pool_diverse():
    """SATCOM-only witnesses spread along the arc (different turn times / speeds / FL) so that posterior samplers are
    also seeded away from the VIIRS-route family."""
    groups = dict(SAT)
    pb = L.make_problem(groups)
    cons = [i for v in L.group_map(pb).values() for i in v]
    combos = [(67500, 37000, 0.82, 186), (68400, 35000, 0.80, 188), (69300, 39000, 0.84, 184), (66900, 33000, 0.78, 190),
              (68000, 41000, 0.83, 182), (70200, 37000, 0.82, 186), (67200, 39000, 0.80, 180), (69000, 35000, 0.84, 192)]
    for lab in ('CTT/MACH+turn', 'LNAV/MACH+turn'):
        st = [x for x in L.structures('base') if x[0] == lab][0]
        codec = L.make_codec(pb, st)
        for (tt, fl, m, trk) in combos:
            x0 = [L.seed_vector(codec, pb, alt_ft=fl, mach=m, trk1=trk, t_turn=tt)]
            w, runs = L.find_witness(groups, st, x0, log=log, pb=pb, cons=cons)
            if w:
                sm = L.summarize(pb, w['best_program'])
                pool = load_pool()
                pool.append({'groups': list(groups), 'structure': st[0], 'program': w['best_program'], 'diverse': True,
                             'summary': {k: v for k, v in sm.items() if k not in ('program',)}})
                L.jdump(pool, POOL)
                log('diverse witness', lab, 'turn', L.hms(tt), 'end', round(sm['end_lat'], 2), 'FL', round(sm['alt_ft_1941'] / 100),
                    'viirs miss', sm.get('viirs_miss_km'), 'MEFE', sm['t_mefe'])


def run_test(name, max_evals=4000):
    groups, skind, pkw, note = TESTS[name]
    pb = L.make_problem(groups, **pkw)
    gm = L.group_map(pb)
    cons = [i for v in gm.values() for i in v]
    pool = load_pool()
    structs = L.structures(skind)
    t0 = time.time()
    log(name, note, {k: len(v) for k, v in gm.items()})
    v0, d0 = L.verdict(pb, cons, {'runs': [], 'witness': None})
    if v0 == 'proved_infeasible':
        res = {'name': name, 'groups': groups, 'verdict': v0, 'detail': d0}
        L.jdump(res, os.path.join(TDIR, name + '.json')); return res
    runs, witness = [], None
    for st in structs:
        x0 = {st[0]: pool_seeds(pool, st, pb, want_viirs=('viirs' in groups))}
        s = L.search(pb, cons, [st], seeds=(0, 1), methods=('cmaes',), max_evals=max_evals, x0s=x0, log=log)
        runs += s['runs']
        if s['witness']: witness = s['witness']; break
        s = L.search(pb, cons, [st], seeds=(0,), methods=('de',), max_evals=max_evals, log=log)
        runs += s['runs']
        if s['witness']: witness = s['witness']; break
    search = {'runs': runs, 'witness': witness}
    v, d = L.verdict(pb, cons, search)
    best = min(runs, key=lambda r: r['best_penalty'])
    res = {'name': name, 'note': note, 'groups': groups, 'structures': [s[0] for s in structs], 'verdict': v, 'detail': d,
           'n_evals': int(sum(r['n_evals'] for r in runs)), 'wall_s': time.time() - t0,
           'runs': [{k: r[k] for k in ('method', 'structure', 'seed', 'feasible', 'best_penalty', 'n_evals', 'at_bound', 'coverage',
                                       'group_slack', 'warm', 'wall_s')} for r in runs],
           'best': L.summarize(pb, (witness or best)['best_program'], cons), 'best_structure': (witness or best)['structure'],
           'probabilistic': False, 'note_engine': L.F.NOTE}
    L.jdump(res, os.path.join(TDIR, name + '.json'))
    if witness and ('viirs' in groups or True):
        pool2 = load_pool()
        sm = res['best']
        pool2.append({'groups': list(groups), 'structure': witness['structure'], 'program': witness['best_program'],
                      'summary': {k: v for k, v in sm.items() if k != 'program'}, 'from_test': name})
        L.jdump(pool2, POOL)
    b = res['best']
    log(name, 'VERDICT', v, '| best', res['best_structure'], 'MEFE', b['t_mefe'], 'impact', b['t_impact'], 'end',
        round(b['end_lat'], 2), round(b['end_lon'], 2), 'FL', round(b['alt_ft_1941'] / 100),
        '| worst z', sorted(((k, round(z, 1)) for k, z in b['z'].items() if z is not None and z > 3), key=lambda x: -x[1])[:5])
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'pool': build_pool(sys.argv[2] if len(sys.argv) > 2 else 'viirs')
    elif sys.argv[1] == 'diverse': build_pool_diverse()
    elif sys.argv[1] == 'list':
        for k, v in TESTS.items(): print(k, v[3])
    elif sys.argv[1] == 'test':
        for n in sys.argv[2:]:
            try: run_test(n)
            except Exception:
                traceback.print_exc()
