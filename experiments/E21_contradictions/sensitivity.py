"""Local physical sensitivities of fuel-exhaustion timing for pool witnesses (SATCOM(+VIIRS)-feasible programs).

For each witness: MEFE and impact time vs PDA, fuel on board at 18:22, kT (ISA-deviation coefficient) and a uniform
wind bias, holding the path program fixed (the path itself moves slightly with wind; BTO/BFO are re-scored so the
z of the SATCOM data are reported too). Converts the log-on requirement (MEFE 100-240 s before 00:19:29 and still
airborne at 00:19:29) into the change of each knob needed for THAT path. Deterministic; no search.
Output: sensitivity.json
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
from mh370engine.solver.program import Program
from run_tests import load_pool, SAT


def evaluate(pb, prog_dict, nuis=None, fuel=None):
    d = json.loads(json.dumps(prog_dict))
    for k, v in (nuis or {}).items(): d['nuisance'][k] = v
    if fuel is not None: d['start']['fuel'] = fuel
    prog = Program.from_dicts([d], max(pb.space.max_events, len(d['events'])))
    ids = L.active_ids(pb)
    r = pb.evaluate(prog, pb.space.T, ids, want_hist=True, want_diag=True, mode_override=L.ConstraintMode.PROB)
    h = r.hist
    from mh370engine.solver.problem import zscore
    zs = {i: float(zscore(pb.obs[i], r.diag.get(i), r.ll[i])[0]) for i in ids if pb.obs[i].kind in ('bto', 'bfo')}
    return {'mefe_s': float(h.t_exhaust[0]), 'impact_s': float(h.t_impact[0]) if np.isfinite(h.t_impact[0]) else None,
            'max_z_satcom': max(zs.values()) if zs else None}


def main():
    pool = load_pool()
    grid = {'pda': [-0.02, -0.01, 0.0, 0.005, 0.01, 0.015, 0.02, 0.03],
            'kT': [0.0, 0.015, 0.03, 0.045, 0.06]}
    out = []
    for p in pool:
        groups = {g: 'hard' for g in p['groups']}
        pb = L.make_problem(groups)
        prog = p['program']
        prog = json.loads(json.dumps(prog)); prog['start']['fuel'] = 34212.2045      # FOB at the Boeing nominal value
        prog['nuisance'].pop('pda', None); prog['nuisance'].pop('kT', None)
        nominal = evaluate(pb, prog)
        rec = {'structure': p['structure'], 'groups': p['groups'], 'FL': round(p['summary']['alt_ft_1941'] / 100),
               'end_lat': p['summary']['end_lat'], 'nominal': nominal, 'sweeps': {}}
        for k, vals in grid.items():
            rec['sweeps'][k] = [{'v': v, **evaluate(pb, prog, nuis={k: v})} for v in vals]
        f0 = prog['start']['fuel']
        rec['sweeps']['fuel0'] = [{'v': f0 + dv, **evaluate(pb, prog, fuel=f0 + dv)} for dv in (-700, -350, 0, 350, 700, 1400)]
        rec['sweeps']['wind_v'] = [{'v': v, **evaluate(pb, prog, nuis={'wind_bias_v': v})} for v in (-5, -2, 0, 2, 5)]
        # linear slopes (minutes of endurance per unit)
        def slope(sw):
            x = np.array([s['v'] for s in sw]); y = np.array([s['mefe_s'] for s in sw]) / 60.0
            return float(np.polyfit(x, y, 1)[0])
        rec['slopes_min_per_unit'] = {k: slope(v) for k, v in rec['sweeps'].items()}
        # requirement: MEFE in [00:19:29-240, 00:19:29-100] and impact after 00:19:29 (uncontrolled EOF default)
        lo, hi = L.LOGON_T - 240.0, L.LOGON_T - 100.0
        imp_lag = (nominal['impact_s'] - nominal['mefe_s']) if nominal['impact_s'] else None
        if imp_lag: lo = max(lo, L.LOGON_T - imp_lag)
        rec['mefe_window_required'] = [L.hms(lo), L.hms(hi)]
        rec['impact_lag_s'] = imp_lag
        need = 0.0 if lo <= nominal['mefe_s'] <= hi else (lo - nominal['mefe_s'] if nominal['mefe_s'] < lo else hi - nominal['mefe_s'])
        rec['mefe_shift_needed_s'] = need
        rec['knob_change_needed'] = {k: (need / 60.0) / s if s else None for k, s in rec['slopes_min_per_unit'].items()}
        print(p['structure'], p['groups'], 'FL', rec['FL'], 'MEFE', L.hms(nominal['mefe_s']), 'impact', L.hms(nominal['impact_s']),
              'shift needed', round(need), 's; slopes', {k: round(v, 2) for k, v in rec['slopes_min_per_unit'].items()},
              'change', {k: (round(v, 4) if v is not None else None) for k, v in rec['knob_change_needed'].items()})
        out.append(rec)
    L.jdump(out, os.path.join(L.OUT, 'sensitivity.json'))


if __name__ == '__main__':
    main()
