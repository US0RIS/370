"""Collect E21 outputs into markdown tables (printed) and summary.json."""
import glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L

OUT = L.OUT


def tests():
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, 'tests', '*.json'))):
        d = json.load(open(f)); b = d.get('best') or {}
        z = b.get('z') or {}
        worst = sorted(((k, v) for k, v in z.items() if v is not None and v > 3.0), key=lambda kv: -kv[1])[:3]
        fob = (b.get('program') or {}).get('start', {}).get('fuel')
        rows.append({'test': d['name'], 'groups': '+'.join(k if v == 'hard' else f'{k}({v})' for k, v in d['groups'].items()),
                     'note': d.get('note', ''), 'verdict': d['verdict'], 'structure': d.get('best_structure'),
                     'n_evals': d.get('n_evals'), 'end': f"{b.get('end_lat', float('nan')):.2f}S {b.get('end_lon', float('nan')):.2f}E".replace('-', ''),
                     'FL': round(b.get('alt_ft_1941', 0) / 100), 'MEFE': b.get('t_mefe'), 'impact': b.get('t_impact'),
                     'FOB': round(fob) if fob else None, 'events': b.get('events'),
                     'worst_z': ', '.join(f'{k} {v:.1f}' for k, v in worst),
                     'seed_agreement': (d.get('detail') or {}).get('seed_agreement'), 'at_bound': (d.get('detail') or {}).get('at_bound'),
                     'coverage_1d': (d.get('detail') or {}).get('coverage_1d')})
    return rows


def knobs():
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, 'knobs', '*.json'))):
        d = json.load(open(f))
        best = d.get('best') or {}
        ver = d.get('verification') or {}
        s = best.get('summary') or {}
        rows.append({'knob': d['name'], 'note': d['note'], 'best': best.get('knob'), 'structure': best.get('structure'),
                     'verified': ver.get('witness'), 'end': f"{s.get('end_lat', float('nan')):.2f}, {s.get('end_lon', float('nan')):.2f}",
                     'FL': round(s.get('alt_ft_1941', 0) / 100), 'MEFE': s.get('t_mefe'),
                     'all_feasible_values': [r['knob'] for r in d['runs'] if r['feasible_flag'] and not r['violations']],
                     'violations_of_best': best.get('violations')})
    return rows


def md(rows, cols):
    s = '| ' + ' | '.join(cols) + ' |\n|' + '---|' * len(cols) + '\n'
    for r in rows: s += '| ' + ' | '.join(str(r.get(c, '')) for c in cols) + ' |\n'
    return s


if __name__ == '__main__':
    T = tests(); K = knobs()
    print(md(T, ['test', 'groups', 'note', 'verdict', 'structure', 'end', 'FL', 'MEFE', 'impact', 'FOB', 'worst_z', 'seed_agreement', 'at_bound']))
    print(md(K, ['knob', 'note', 'best', 'structure', 'verified', 'end', 'FL', 'MEFE', 'all_feasible_values']))
    L.jdump({'tests': T, 'knobs': K}, os.path.join(OUT, 'summary.json'))
