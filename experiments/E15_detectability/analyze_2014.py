"""Summarise the A3 same-night 2014 positive-control trials (out/gts2014_trials.jsonl) -> results_2014.json."""
import json, sys, collections
from pathlib import Path
D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parents[1]))
from mh370detect.stats import wilson, fmt
R = [json.loads(l) for l in open(D / 'out/gts2014_trials.jsonl')]
ac = [r for r in R if r['kind'] == 'aircraft']; nt = [r for r in R if r['kind'] == 'aircraft_not_tested']
out = dict(timing=json.loads((D / 'out/gts2014_timing.json').read_text()), n_tested=len(ac), n_not_tested=len(nt))
why = collections.Counter()
for r in nt:
    rs = []
    if r['tier'] == 'C': rs.append('interp span >10 min')
    if r['alt_m'] < 6100 or r['alt_m'] != r['alt_m']: rs.append('alt<6100 m')
    if not r['far20']: rs.append('<20 km from land')
    if r['sza'] < 108: rs.append('sun')
    if r['moon_alt'] >= 0: rs.append('moon up')
    if not r['valid']: rs.append('outside valid data')
    if r.get('edge_km') is not None and r['edge_km'] < 30: rs.append('<30 km from edge')
    why[' & '.join(rs) or 'other'] += 1
out['not_tested_reasons'] = dict(why.most_common())
for tier in ('A', 'B'):
    a = [r for r in ac if r['tier'] == tier]
    c1 = [r for r in R if r['kind'] == 'N1' and r['tier'] == tier]; c2 = [r for r in R if r['kind'] == 'N2' and r['tier'] == tier]
    out[f'tier{tier}'] = dict(aircraft=fmt(sum(r['res']['det'] for r in a), len(a)), aircraft_z12=fmt(sum(r['res']['det_z12'] for r in a), len(a)),
                             N1=fmt(sum(r['res']['det'] for r in c1), len(c1)), N2=fmt(sum(r['res']['det'] for r in c2), len(c2)))
out['trials'] = [dict(flight=r['flight'], t_utc='%02d:%02d:%04.1f' % ((r['t'] % 86400) // 3600, (r['t'] % 3600) // 60, r['t'] % 60),
                      day=int((r['t'] - 1394150400) // 86400) + 7, lat=round(r['true_lat'], 3), lon=round(r['true_lon'], 3), alt_m=r['alt_m'],
                      tier=r['tier'], gap_min=r['gap_min'], span_min=r['span_min'], vza=round(r['vza'], 1), R_km=r['R_km'],
                      det=r['res']['det'], z_max_in_R=r['res']['z_max_in_R'], dets=r['res']['dets'], edge_time_check_s=r.get('t_edge_check'))
                 for r in ac]
out['not_tested_list'] = [dict(flight=r['flight'], t=round((r['t'] % 86400) / 3600, 3), lat=round(r['true_lat'], 2), lon=round(r['true_lon'], 2),
                               alt_m=r['alt_m'], tier=r['tier'], gap_min=round(r['gap_min'], 1), far20=r['far20'], sza=round(r['sza']),
                               moon_alt=round(r['moon_alt'], 1)) for r in nt]
ex = [r for r in R if r['kind'] == 'aircraft_exploratory']
out['exploratory_alt_assumed_10668m'] = [dict(flight=r['flight'], t_utc='%02d:%02d:%04.1f' % ((r['t'] % 86400) // 3600, (r['t'] % 3600) // 60, r['t'] % 60),
    lat=round(r['true_lat'], 3), lon=round(r['true_lon'], 3), tier=r['tier'], gap_min=r['gap_min'], vza=round(r['vza'], 1), R_km=r['R_km'],
    det=r['res']['det'], z_max_in_R=r['res']['z_max_in_R'], dets=r['res']['dets']) for r in ex]
(D / 'results_2014.json').write_text(json.dumps(out, indent=1, default=float))
print(json.dumps({k: v for k, v in out.items() if k != 'not_tested_list'}, indent=1, default=float))
