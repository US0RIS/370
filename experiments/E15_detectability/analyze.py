"""E15 analysis: detection probabilities, false-positive rates, strata, parallax test, intensities, thermal.
Reads out/{npp,j01}_*.jsonl (+ out/era5_sac.json if present) and out/f16_*.jsonl. Writes results.json and tables.md."""
import sys, json, glob
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from mh370detect.stats import wilson, fmt, corrected, table
from mh370detect.geo import gc_dist_km, gc_bearing

D = REPO / 'experiments/E15_detectability'
rows = []
for f in sorted(glob.glob(str(D / 'out/npp_*.jsonl')) + glob.glob(str(D / 'out/j01_*.jsonl'))):
    rows += [json.loads(l) for l in open(f)]
sac = json.loads((D / 'out/era5_sac.json').read_text()) if (D / 'out/era5_sac.json').exists() else {}
AC = [r for r in rows if r['kind'] == 'aircraft']
N1 = [r for r in rows if r['kind'] == 'N1']
N2 = [r for r in rows if r['kind'] == 'N2']
for r in rows:
    r['d1det'] = bool(r.get('d1', {}).get('det'))
    r['d1z12'] = bool(r.get('d1', {}).get('det') and r['d1']['z_max'] >= 12)
    r['d2det'] = bool((r.get('d2') or {}).get('det'))
    r['dark'] = r.get('lza', 0) >= 90
    i5 = r.get('i5') or {}
    r['cloud'] = i5.get('cloud')
    r['d3det'] = (i5.get('d3b') or {}).get('det') if i5.get('d3b') else None
    r['d3olsdet'] = (i5.get('d3ols') or {}).get('det') if i5.get('d3ols') else None
    r['d3hot'] = (i5.get('d3a_hot') or {}).get('det') if i5.get('d3a_hot') else None
    r['d3cold'] = (i5.get('d3a_cold') or {}).get('det') if i5.get('d3a_cold') else None
    s = sac.get(f"{r.get('sat')}|{r.get('date')}|{r.get('hex')}")
    r['forms'] = s['forms_0.32'] if s else None
    r['persist'] = s['persist_0.32'] if s else None
    if 'track' in r and 'vaz' in r and r.get('track') is not None:
        rel = abs(((r['track'] - r['vaz']) + 180) % 360 - 180)
        r['relaz'] = min(rel, 180 - rel)
res = {'n': dict(aircraft=len(AC), N1=len(N1), N2=len(N2), dates=sorted({r['date'] for r in AC}),
                 sats=sorted({r['sat'] for r in AC}), granules=len({r['gran'] for r in AC}))}
md = []


def block(name, key, sel=None):
    a = [r for r in AC if (sel is None or sel(r))]
    n1 = [r for r in N1 if (sel is None or sel(r))]
    n2 = [r for r in N2 if (sel is None or sel(r))]
    ka = sum(bool(r[key]) for r in a if r[key] is not None); na = sum(r[key] is not None for r in a)
    k1 = sum(bool(r[key]) for r in n1 if r[key] is not None); m1 = sum(r[key] is not None for r in n1)
    k2 = sum(bool(r[key]) for r in n2 if r[key] is not None); m2 = sum(r[key] is not None for r in n2)
    pa = wilson(ka, na); p1 = wilson(k1, m1); p2 = wilson(k2, m2)
    pfp = (k1 + k2) / (m1 + m2) if (m1 + m2) else np.nan
    out = dict(aircraft=(ka, na) + tuple(pa), N1=(k1, m1) + tuple(p1), N2=(k2, m2) + tuple(p2),
               p_corr=corrected(pa[0], pfp) if na else None)
    md.append(f'| {name} | {fmt(ka, na)} | {fmt(k1, m1)} | {fmt(k2, m2)} | '
              f'{out["p_corr"]:.3f} |' if na else f'| {name} | 0 | | | |')
    return out


def strat(key, title, fn):
    md.append(f'\n**{title}** ({key})\n\n| stratum | aircraft | N1 random | N2 time-shift | P_corr |\n|---|---|---|---|---|')
    vals = sorted({fn(r) for r in AC if fn(r) is not None}, key=str)
    return {str(v): block(str(v), key, lambda r, v=v: fn(r) == v) for v in vals}


def vzabin(r):
    v = r.get('vza')
    if v is None: return None
    return '0-20' if v < 20 else '20-40' if v < 40 else '40-55' if v < 55 else '55-70'


def altbin(r):
    a = r.get('alt_baro') or (r.get('h_m', 0) / 0.3048)
    return '20-30k' if a < 30000 else '30-35k' if a < 35000 else '35-40k' if a < 40000 else '>=40k'


def relbin(r):
    x = r.get('relaz')
    return None if x is None else ('0-30' if x < 30 else '30-60' if x < 60 else '60-90')


md.append('## DNB lights, detector D1 (z>=6, point-like, ±2 px)\n\n| set | aircraft | N1 random | N2 time-shift | P_corr |\n|---|---|---|---|---|')
res['D1_all'] = block('all', 'd1det')
res['D1_dark'] = block('moon down (LZA>=90)', 'd1det', lambda r: r['dark'])
res['D1_dark_clear'] = block('moon down, I5-clear', 'd1det', lambda r: r['dark'] and r['cloud'] is False)
res['D1_z12_all'] = block('z>=12 (candidate level), all', 'd1z12')
res['D1_z12_dark'] = block('z>=12, moon down', 'd1z12', lambda r: r['dark'])
res['D2_all'] = block('D2 (E12 census on 15" regrid), all', 'd2det')
res['D2_dark'] = block('D2, moon down', 'd2det', lambda r: r['dark'])
res['D1_by_class_dark'] = strat('d1det', 'by type class, moon down', lambda r: r.get('tclass') if r['dark'] else None)
res['D1_by_vza_dark'] = strat('d1det', 'by view zenith, moon down', lambda r: vzabin(r) if r['dark'] else None)
res['D1_by_alt_dark'] = strat('d1det', 'by altitude, moon down', lambda r: altbin(r) if r['dark'] else None)
res['D1_by_moon'] = strat('d1det', 'by moon', lambda r: 'dark' if r['dark'] else 'moonlit')
res['D1_by_cloud_dark'] = strat('d1det', 'by I5 cloud flag, moon down', lambda r: r['cloud'] if r['dark'] else None)
res['D1_by_relaz_dark'] = strat('d1det', 'by |heading - satellite azimuth| folded, moon down', lambda r: relbin(r) if r['dark'] else None)
res['D1_by_sat_dark'] = strat('d1det', 'by satellite, moon down', lambda r: r['sat'] if r['dark'] else None)
WT = lambda r: r.get('tclass') == 'widebody_twin'
md.append('\n**MH370-like strata (moon down)**\n\n| set | aircraft | N1 random | N2 time-shift | P_corr |\n|---|---|---|---|---|')
res['MH370_stratum'] = block('widebody twin, VZA 20-40, moon down', 'd1det', lambda r: r['dark'] and WT(r) and vzabin(r) == '20-40')
res['MH370_stratum_B77'] = block('B77x only, VZA 20-55, moon down', 'd1det', lambda r: r['dark'] and str(r.get('t_type', '')).startswith('B77') and r.get('vza', 99) < 55 and r.get('vza', 0) >= 20)
res['MH370_stratum_wide_all_vza'] = block('widebody twin, all VZA, moon down', 'd1det', lambda r: r['dark'] and WT(r))
res['MH370_stratum_D2'] = block('D2: widebody twin, VZA 20-40, moon down', 'd2det', lambda r: r['dark'] and WT(r) and vzabin(r) == '20-40')
res['MH370_stratum_z12'] = block('z>=12: widebody twin, VZA 20-40, moon down', 'd1z12', lambda r: r['dark'] and WT(r) and vzabin(r) == '20-40')

# ---- P3 parallax: detected peaks vs true sub-aircraft position ----
par = []
for r in AC:
    d1 = r.get('d1', {})
    if not d1.get('det') or 'peak_lat' not in d1:
        continue
    disp = gc_dist_km(r['true_lat'], r['true_lon'], d1['peak_lat'], d1['peak_lon'])
    brg = gc_bearing(r['true_lat'], r['true_lon'], d1['peak_lat'], d1['peak_lon'])
    away = (r['vaz'] + 180) % 360
    along = disp * np.cos(np.radians(brg - away)); perp = disp * np.sin(np.radians(brg - away))
    pred = r['shift_km']
    par.append((pred, along, perp, r['h_m'] * np.tan(np.radians(r['vza'])) / 1000))
if par:
    P = np.array(par)
    slope = float((P[:, 0] * P[:, 1]).sum() / (P[:, 0] ** 2).sum())
    resid = P[:, 1] - slope * P[:, 0]
    # bootstrap slope
    rng = np.random.default_rng(0); bs = []
    for _ in range(2000):
        i = rng.integers(0, len(P), len(P)); bs.append((P[i, 0] * P[i, 1]).sum() / (P[i, 0] ** 2).sum())
    # alternative hypothesis: shift TOWARD the satellite (slope -1)
    res['P3_parallax'] = dict(n=len(P), slope=slope, slope_95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                              along_resid_rms_km=float(np.sqrt((resid ** 2).mean())), perp_rms_km=float(np.sqrt((P[:, 2] ** 2).mean())),
                              pred_shift_km_range=[float(P[:, 0].min()), float(P[:, 0].max())],
                              flat_vs_exact_shift_ratio_median=float(np.median(P[:, 3] / P[:, 0])))
    np.save(D / 'out/parallax_points.npy', P)

# ---- P4 intensities ----
I = np.array([r['d1']['I_W_sr'] for r in AC if r['d1det'] and r['dark'] and 'I_W_sr' in r['d1']])
Iw = np.array([r['d1']['I_W_sr'] for r in AC if r['d1det'] and r['dark'] and WT(r) and 'I_W_sr' in r['d1']])
cand = json.loads((D / 'candidate_intensity.json').read_text())
sig = np.array([r['d1']['s'] for r in AC if r['dark']]) * 1e9
res['P4_intensity'] = dict(n_detected=len(I), I_quantiles_W_sr=dict(zip(['p10', 'p25', 'p50', 'p75', 'p90'], np.percentile(I, [10, 25, 50, 75, 90]).round(2).tolist())) if len(I) else None,
                           widebody_I_quantiles=np.percentile(Iw, [10, 50, 90]).round(2).tolist() if len(Iw) > 2 else None,
                           candidate_I_W_sr=[cand['I_W_sr_component'], cand['I_W_sr_peak_x_pixel']],
                           frac_detected_I_ge_candidate=float((I >= cand['I_W_sr_component']).mean()) if len(I) else None,
                           swath_noise_sigma_nW_median=float(np.median(sig)) if len(sig) else None,
                           candidate_grid_noise_sigma_nW=cand['d1_on_grid']['s'])

# ---- physical threshold: peak excess radiance at the predicted pixel (z_max * s), sensor-noise independent ----
# P(aircraft adds a peak excess >= T) corrected for noise exceedances in N1/N2 controls (same 5x5 max statistic).
def exc(r):
    d = r.get('d1') or {}
    return d['z_max'] * d['s'] * 1e9 if 'z_max' in d else None
phys = {}
for T in (0.35, 0.5, 0.707, 1.0, 1.5):
    for lab, sel in (('all_dark', lambda r: r['dark']), ('npp_dark', lambda r: r['dark'] and r['sat'] == 'npp'),
                     ('widebody_dark', lambda r: r['dark'] and WT(r)),
                     ('widebody_npp_dark_vza20_55', lambda r: r['dark'] and WT(r) and r['sat'] == 'npp' and 20 <= r.get('vza', 0) < 55),
                     ('B77x_dark', lambda r: r['dark'] and str(r.get('t_type', '')).startswith('B77')),
                     ('B77x_npp_dark', lambda r: r['dark'] and r['sat'] == 'npp' and str(r.get('t_type', '')).startswith('B77')),
                     ('B77x_dark_sideview', lambda r: r['dark'] and str(r.get('t_type', '')).startswith('B77') and (r.get('relaz') or 0) >= 60)):
        a = [exc(r) for r in AC if sel(r) and exc(r) is not None]
        if lab.startswith('B77x'):
            hx = {r['hex'] for r in AC if sel(r)}
            c = [exc(r) for r in N1 + N2 if r.get('hex') in hx and r['dark'] and exc(r) is not None]
        else:
            c = [exc(r) for r in N1 + N2 if sel(r) and exc(r) is not None]
        if not a or not c:
            continue
        pa = np.mean(np.array(a) >= T); pc = np.mean(np.array(c) >= T)
        # bootstrap CI of corrected value
        rng = np.random.default_rng(1); bs = []
        A = np.array(a); C = np.array(c)
        for _ in range(1000):
            x = rng.choice(A, len(A)); y = rng.choice(C, len(C))
            bs.append(corrected(np.mean(x >= T), np.mean(y >= T)))
        phys[f'T{T}_{lab}'] = dict(n_ac=len(a), p_ac=float(pa), n_ctrl=len(c), p_ctrl=float(pc), p_corr=float(corrected(pa, pc)),
                                   ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])
res['phys_threshold_nW'] = phys
res['noise_sigma_nW_by_sat'] = {s_: float(np.median([r['d1']['s'] * 1e9 for r in AC if r['sat'] == s_ and r['dark']])) for s_ in {r['sat'] for r in AC}}
res['noise_sigma_nW_by_sat_vza'] = {f'{s_}|{vzabin(r0)}': None for s_ in [] for r0 in []}
for s_ in {r['sat'] for r in AC}:
    for vb in ('0-20', '20-40', '40-55', '55-70'):
        v = [r['d1']['s'] * 1e9 for r in AC if r['sat'] == s_ and r['dark'] and vzabin(r) == vb]
        if v:
            res['noise_sigma_nW_by_sat_vza'][f'{s_}|{vb}'] = float(np.median(v))

# ---- logistic model P(D1 det) ~ widebody + B77 + vza + relaz + sat (moon down) -> candidate geometry ----
def logit_fit(X, y, l2=1e-3):
    w = np.zeros(X.shape[1])
    for _ in range(100):
        p = 1 / (1 + np.exp(-X @ w)); g = X.T @ (y - p) - l2 * w
        H = -(X.T * (p * (1 - p))) @ X - l2 * np.eye(len(w))
        step = np.linalg.solve(H, g); w -= step
        if np.abs(step).max() < 1e-8: break
    return w
dk = [r for r in AC if r['dark'] and r.get('relaz') is not None]
def feats(wide, b77, vza, relaz, npp):
    return np.array([1.0, wide, b77, vza / 50.0, relaz / 90.0, npp])
if len(dk) > 50:
    X = np.array([feats(WT(r), str(r.get('t_type', '')).startswith('B77'), r['vza'], r['relaz'], r['sat'] == 'npp') for r in dk])
    y = np.array([r['d1det'] for r in dk], float)
    w = logit_fit(X, y)
    xc = feats(1, 1, 37.4, abs(((188 - 98) + 180) % 360 - 180) if abs(((188 - 98) + 180) % 360 - 180) <= 90 else 180 - abs(((188 - 98) + 180) % 360 - 180), 1)
    rng = np.random.default_rng(2); bs = []
    for _ in range(1000):
        i = rng.integers(0, len(y), len(y))
        try:
            wb = logit_fit(X[i], y[i]); bs.append(1 / (1 + np.exp(-xc @ wb)))
        except np.linalg.LinAlgError:
            pass
    res['logit_D1'] = dict(n=len(y), coef=dict(zip(['const', 'widebody', 'B77x', 'vza/50', 'relaz/90', 'npp'], w.round(3).tolist())),
                           candidate_features=xc.tolist(), p_candidate=float(1 / (1 + np.exp(-xc @ w))),
                           p_candidate_95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])

# ---- thermal ----
md.append('\n## I5 thermal (D3) and OLS-degraded (D3-OLS)\n\n| set | aircraft | N1 random | N2 (+120 s) | P_corr |\n|---|---|---|---|---|')
for k, lab in (('d3det', 'D3b contrail, I5 375 m'), ('d3olsdet', 'D3-OLS contrail, 2.7 km 8-bit'), ('d3hot', 'D3a hot point'), ('d3cold', 'D3a cold point')):
    res[k + '_all'] = block(lab + ', all', k)
    res[k + '_clear'] = block(lab + ', I5-clear', k, lambda r: r['cloud'] is False)
    if sac:
        res[k + '_forms'] = block(lab + ', ERA5 SAC forms (eta .32)', k, lambda r: r['forms'] is True)
        res[k + '_noform'] = block(lab + ', ERA5 SAC no formation', k, lambda r: r['forms'] is False)
        res[k + '_persist'] = block(lab + ', ERA5 persistent (RHi>=100%)', k, lambda r: r['persist'] is True)
        res[k + '_forms_clear'] = block(lab + ', SAC forms & clear', k, lambda r: r['forms'] is True and r['cloud'] is False)
if sac:
    res['sac_fraction_aircraft'] = dict(forms=float(np.mean([r['forms'] for r in AC if r['forms'] is not None])),
                                        persist=float(np.mean([r['persist'] for r in AC if r['persist'] is not None])))

# ---- F16 OLS direct test ----
F = []
for f in sorted(glob.glob(str(D / 'out/f16_*.jsonl'))):
    F += [json.loads(l) for l in open(f)]
F = [r for r in F if r['kind'] != 'empty']
if F:
    for r in F:
        r['d4c'] = (r.get('d4c') or {}).get('det') if r.get('d4c') else None
        r['d4v'] = (r.get('d4v') or {}).get('det') if r.get('d4v') else None
        s = sac.get(f"f16|{r.get('date')}|{r.get('hex')}") if r['kind'] == 'aircraft' else None
        r['forms'] = s['forms_0.32'] if s else None
    md.append('\n## DMSP F16 OLS direct test (EOG 30" orbits, 2016-07-01 / 2016-08-01)\n\n| set | aircraft | N1 random | N2 time-shift | P_corr |\n|---|---|---|---|---|')
    AC_, N1_, N2_ = AC, N1, N2
    AC, N1, N2 = [r for r in F if r['kind'] == 'aircraft'], [r for r in F if r['kind'] == 'N1'], [r for r in F if r['kind'] == 'N2']
    for k, lab in (('d4c', 'D4c contrail (TIR)'), ('d4v', 'D4v lights (VIS)')):
        for st in ('water20', 'coast', 'land'):
            res[f'F16_{k}_{st}'] = block(f'{lab}, {st}', k, lambda r, st=st: r.get('stratum') == st)
        res[f'F16_{k}_all'] = block(f'{lab}, all strata', k)
        if sac:
            res[f'F16_{k}_forms'] = block(f'{lab}, ERA5 SAC forms', k, lambda r: r.get('forms') is True)
    res['F16_n'] = dict(aircraft=len(AC), N1=len(N1), N2=len(N2))
    AC, N1, N2 = AC_, N1_, N2_

json.dump(res, open(D / 'results.json', 'w'), indent=1, default=float)
(D / 'tables.md').write_text('\n'.join(md) + '\n')
print('\n'.join(md))
print(json.dumps({k: res[k] for k in res if k.startswith('P') or k == 'n' or k.startswith('sac')}, indent=1, default=float))
