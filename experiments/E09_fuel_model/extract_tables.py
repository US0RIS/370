"""E09: extract the B777-200ER / Trent 892B weight x flight-level performance grids from B. Ulich's public
'9M-MRO Fuel Model' workbook (V5.6, SHA-256 a45373a2...f75a3) into data/cache/fuel/tables.json (gitignored).

Provenance: Ulich states the grids are transcribed from Boeing FPPM tables (some marked as from a confidential
source); MRC and CI=52 grids are his reconstructions. Cell colours mark the class (legend on each sheet). We keep
the class of every cell and never redistribute the values (data/cache is gitignored). The workbook is read with
openpyxl (data_only, no macro execution). Colour->class mapping follows the sheet legends (same mapping as the
extract.py of gmkf7vfyfb-web/flight-mh370-revisited, re-implemented here).
"""
import json, hashlib, sys, openpyxl
WB = 'data/cache/fuel/ulich_9M-MRO_fuel_model_v5.6.xlsm'
SHA = 'a45373a2c1a66e920510145a45bfd576a316deced64dde472f8fbb86971f75a3'
SHEETS = {'lrc_mach': 'LRC Mach', 'lrc_ff': 'LRC FF', 'm084_ff': 'M0.84 FF', 'hold_mach': 'Holding Mach',
          'hold_ff': 'Holding FF', 'mrc_mach': 'MRC Mach', 'mrc_ff': 'MRC FF', 'ci52_mach': 'CI=52 Mach', 'ci52_ff': 'CI=52 FF'}

def cls(c, sheet):
    f = c.fill
    if f is None or not f.fill_type: return 'derived'
    col = f.fgColor
    if col.type == 'rgb': return {'FF99FF99': 'fppm-open', 'FFFFFF00': 'fppm-confidential'}.get(col.rgb, 'derived')
    if col.type == 'theme':
        t = round(col.tint, 2)
        if col.theme == 2 and t < 0: return 'filler'
        if col.theme == 9 and t < 0: return 'vmo-limit' if sheet == 'LRC KIAS' else 'unlabelled'
        if col.theme == 8: return 'fppm-optimum'
    return 'derived'

def grid(ws):
    rows = list(ws.iter_rows(max_row=60))
    lab = next(c for r in rows for c in r if isinstance(c.value, str) and c.value.startswith('Flight Level'))
    hdr = next(r for r in rows[lab.row:] if sum(isinstance(c.value, (int, float)) for c in r) >= 3)
    flc = [c for c in hdr if isinstance(c.value, (int, float))]
    wcol = flc[0].column - 2
    body = []
    for r in rows[hdr[0].row:]:
        w = r[wcol].value
        if not isinstance(w, (int, float)): break
        body.append(r)
    out = dict(fl=[float(c.value) for c in flc], w=[float(r[wcol].value) for r in body], v=[], c=[])
    for r in body:
        out['v'].append([float(r[h.column - 1].value) if isinstance(r[h.column - 1].value, (int, float)) else None for h in flc])
        out['c'].append([cls(r[h.column - 1], ws.title) if isinstance(r[h.column - 1].value, (int, float)) else None for h in flc])
    return out

h = hashlib.sha256(open(WB, 'rb').read()).hexdigest(); assert h == SHA, h
wb = openpyxl.load_workbook(WB, data_only=True)
T = {k: grid(wb[s]) for k, s in SHEETS.items()}
for k, g in T.items():
    from collections import Counter
    cnt = Counter(c for row in g['c'] for c in row if c)
    print(f"{k:10s} FL {g['fl'][0]:.0f}-{g['fl'][-1]:.0f}  W {g['w'][0]:.0f}-{g['w'][-1]:.0f} t  {dict(cnt)}")
json.dump(dict(source=WB, sha256=SHA, tables=T), open('data/cache/fuel/tables.json', 'w'))
