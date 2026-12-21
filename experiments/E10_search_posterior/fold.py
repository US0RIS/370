"""E10 step 2: posterior over the seabed impact location.

  p(x | data, null search) ∝ Σ_mode π_mode ∫ L_sat(θ) L_fuel(θ) p(θ|mode) p(x | end(θ), descent) Π_l [1 - c_l(x) POD_l(x)] dθ

(a) L_sat: E02 BTO/BFO likelihood; (b) L_fuel: E09 fuel-exhaustion likelihood (variants); both evaluated on the
importance samples of sample.py. (c) descent: A 'unpiloted' (along-track U(-20,+10) NM from the cruise-propagated
00:19:29 point, cross-track N(-3, 8) NM, left negative; Boeing App. 1.6E simulator box 10 NM ahead / 10 NM left, MEFE
~2-3 min before 00:19:29); B 'piloted glide' (uniform direction, distance U(0,125) NM; Boeing driftdown 0.0034 NM/ft).
(d) negative search: geographic coverage c_l(x) (layers from coverage_layers.py) times CONDITIONAL detection
probability POD_l(x) = POD_flat_l * g(slope), g = 1 below 8 deg, linear to r_steep at >= 20 deg (slope from AusSeabed
150 m bathymetry at ~0.5 km scale; where no bathymetry, g = layer-mean). Coverage and POD are kept separate in output.
All variants are listed in VARIANTS; results -> out/posterior_summary.json, out/sensitivity.csv, figures."""
import json, glob, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = 'experiments/E10_search_posterior/out/'
MODES = ['LNAV', 'CTT', 'CTH', 'CMT', 'CMH']
NM = 1.852
cg = np.load(OUT + 'coverage_grid.npz'); GLAT, GLON = cg['lat'], cg['lon']; G = 0.01

def load(use2314=True):
    D = {}
    for m in MODES:
        f = 'data/cache/e10_is/' + m + ('' if use2314 else '_no2314') + '_is.npz'   # importance samples (regenerable, ~60 MB, gitignored)
        try: D[m] = dict(np.load(f))
        except FileNotFoundError: pass
    return D

def gfac(slope, r_steep, s0=8.0, s1=20.0):
    g = np.clip(1 - (1 - r_steep) * (slope - s0) / (s1 - s0), r_steep, 1.0)
    return g

def null_likelihood(lat, lon, V):
    """P(not detected | wreck at (lat, lon)) under variant V; also returns per-point coverage (any layer) and POD."""
    iy = np.clip(np.floor((GLAT[0] + G / 2 - lat) / G).astype(int), 0, GLAT.size - 1)
    ix = np.clip(np.floor((lon - GLON[0] + G / 2) / G).astype(int), 0, GLON.size - 1)
    inside = (lat <= GLAT[0]) & (lat >= GLAT[-1]) & (lon >= GLON[0]) & (lon <= GLON[-1])
    s = cg['slope'][iy, ix]
    pn = np.ones(lat.shape); cov_any = np.zeros(lat.shape, bool)
    for lay, (pod_flat, r_steep, cfrac) in V['layers'].items():
        if lay is None or pod_flat <= 0: continue
        c = (cg[lay][iy, ix] > 0) & inside
        g = gfac(s, r_steep); sl = cg['slope'][cg[lay] > 0]; sl = sl[np.isfinite(sl)]
        gmean = float(np.mean(gfac(sl, r_steep))) if sl.size else float(np.mean(gfac(cg['slope'][np.isfinite(cg['slope'])][::97], r_steep)))
        g = np.where(np.isfinite(g), g, gmean)
        pn *= 1 - c * cfrac * pod_flat * g
        cov_any |= c
    return pn, cov_any

def descend(lat, lon, trk, rng, w_glide):
    n = lat.size; glide = rng.random(n) < w_glide
    a = rng.uniform(-20, 10, n); c = rng.normal(-3, 8, n)                          # unpiloted
    th = rng.uniform(0, 2 * np.pi, n); r = rng.uniform(0, 125, n)                  # piloted glide
    tr = np.radians(trk)
    de = np.where(glide, r * np.sin(th), a * np.sin(tr) + c * np.cos(tr)) * NM      # c>0 = right of track
    dn = np.where(glide, r * np.cos(th), a * np.cos(tr) - c * np.sin(tr)) * NM
    return lat + dn / 111.195, lon + de / (111.195 * np.cos(np.radians(lat))), glide

BASE_LAYERS = {'p2': (0.92, 0.7, 1.0), 'bf14': (0.9, 0.7, 1.0), 'oi18': (0.90, 0.8, 0.97), 'oi18u': (0.90, 0.8, 0.5), 'oi25': (0.90, 0.8, 0.8)}
def V_(name, **kw):
    v = dict(name=name, fuel='Lf_main', use2314=True, mode_prior='equal', w_glide=0.10, layers=dict(BASE_LAYERS))
    lay = kw.pop('layers', {}); v.update(kw); v['layers'] = {**v['layers'], **lay}
    v['layers'] = {k: x for k, x in v['layers'].items() if x is not None}
    return v
VARIANTS = [
    V_('BASE'),
    V_('no fuel likelihood', fuel=None),
    V_('fuel: b ~ N(0.99,0.02) (less burn)', fuel='Lf_b_low'),
    V_('fuel: b ~ N(1.03,0.02) (more burn)', fuel='Lf_b_high'),
    V_('fuel: Boeing 17:07-18:28 path only', fuel='Lf_a1_boeing'),
    V_('fuel: all fuel sigmas doubled', fuel='Lf_wide'),
    V_('fuel: 18:28-19:41 at cruise Mach', fuel='Lf_cruise'),
    V_('fuel: 18:28-19:41 slow/loiter', fuel='Lf_slow'),
    V_('fuel: no envelope cut', fuel='Lf_noenv'),
    V_('fuel: SDU boot 2:40 (ATSB) only', fuel='Lf_boot_atsb_only'),
    V_('without 23:14 BFO', use2314=False),
    V_('mode prior: true-reference modes only', mode_prior='true'),
    V_('mode prior: LNAV only', mode_prior='lnav'),
    V_('mode prior: magnetic x10', mode_prior='mag10'),
    V_('glide weight 0', w_glide=0.0),
    V_('glide weight 0.25', w_glide=0.25),
    V_('glide weight 0.5', w_glide=0.5),
    V_('POD P2 0.80, OI 0.80', layers={'p2': (0.80, 0.7, 1.0), 'oi18': (0.80, 0.8, 0.97)}),
    V_('POD P2 0.97, OI 0.97', layers={'p2': (0.97, 0.7, 1.0), 'oi18': (0.97, 0.8, 0.97)}),
    V_('steep-slope POD factor 0.3', layers={'p2': (0.92, 0.3, 1.0), 'oi18': (0.90, 0.3, 0.97)}),
    V_('no slope dependence', layers={'p2': (0.92, 1.0, 1.0), 'oi18': (0.90, 1.0, 0.97)}),
    V_('no 2018 coverage', layers={'oi18': None, 'oi18u': None}),
    V_('2018 = CAPTION outline x0.85', layers={'oi18': None, 'oi18u': None, 'oi18c': (0.90, 0.8, 0.85)}),
    V_('no 2025-26 coverage', layers={'oi25': None}),
    V_('no search at all', layers={k: None for k in BASE_LAYERS}),
]
MODE_PRIORS = {'equal': {m: 0.2 for m in MODES}, 'true': {'LNAV': 1 / 3, 'CTT': 1 / 3, 'CTH': 1 / 3, 'CMT': 0, 'CMH': 0},
               'lnav': {'LNAV': 1, 'CTT': 0, 'CTH': 0, 'CMT': 0, 'CMH': 0}, 'mag10': {'LNAV': 1, 'CTT': 1, 'CTH': 1, 'CMT': 10, 'CMH': 10}}

def particles(D, V, M=150000, seed=0):
    rng = np.random.default_rng(seed)
    pri = MODE_PRIORS[V['mode_prior']]; Z = {}; W = []
    for m, d in D.items():
        lw = d['lw_sat'] + (np.log(np.maximum(d[V['fuel']], 1e-300)) if V['fuel'] else 0.0)
        Z[m] = np.log(np.mean(np.exp(lw - lw.max()))) + lw.max()
    zmax = max(Z.values()); post_mode = {m: pri[m] * np.exp(Z[m] - zmax) for m in D}; s = sum(post_mode.values())
    post_mode = {m: v / s for m, v in post_mode.items()}
    lat, lon, trk, mode = [], [], [], []
    for m, d in D.items():
        k = int(round(post_mode[m] * M))
        if k == 0: continue
        lw = d['lw_sat'] + (np.log(np.maximum(d[V['fuel']], 1e-300)) if V['fuel'] else 0.0)
        w = np.exp(lw - lw.max()); w /= w.sum()
        idx = rng.choice(len(w), k, p=w)
        lat.append(d['lat'][idx, 0]); lon.append(d['lon'][idx, 0]); trk.append(d['trk'][idx]); mode += [m] * k
    lat, lon, trk = map(np.concatenate, (lat, lon, trk))
    ilat, ilon, glide = descend(lat, lon, trk, rng, V['w_glide'])
    return dict(lat=ilat, lon=ilon, glide=glide, mode=np.array(mode), post_mode=post_mode, logZ=Z,
                ess={m: float(1 / np.sum((lambda w: (w / w.sum()) ** 2)(np.exp((D[m]['lw_sat'] + (np.log(np.maximum(D[m][V['fuel']], 1e-300)) if V['fuel'] else 0)) - (D[m]['lw_sat'] + (np.log(np.maximum(D[m][V['fuel']], 1e-300)) if V['fuel'] else 0)).max())))) for m in D})

def wq(x, w, q):
    o = np.argsort(x); c = np.cumsum(w[o]); c /= c[-1]
    return [float(np.interp(qq / 100, c, x[o])) for qq in q]

def summarize(P, V):
    pn, cov = null_likelihood(P['lat'], P['lon'], V)
    w0 = np.ones_like(pn) / pn.size; w1 = pn / pn.sum()
    bands = [(-90, -39.5), (-39.5, -36), (-36, -33), (-33, -30), (-30, -25), (-25, 0)]
    r = dict(variant=V['name'], **{f'mode_{m}': round(P['post_mode'].get(m, 0), 3) for m in MODES})
    r['frac_prior_in_coverage'] = round(float(cov.mean()), 3)
    r['P_null_given_model'] = round(float(pn.mean()), 3)            # predictive probability that all searches miss
    r['P_in_coverage_after_null'] = round(float(np.sum(w1 * cov)), 3)
    for tag, w in [('pre', w0), ('post', w1)]:
        q = wq(P['lat'], w, [2.5, 16, 50, 84, 97.5])
        r[f'{tag}_lat_med'] = round(q[2], 2); r[f'{tag}_lat_68'] = f'{q[1]:.1f} to {q[3]:.1f}'; r[f'{tag}_lat_95'] = f'{q[0]:.1f} to {q[4]:.1f}'
    dpx = np.hypot((P['lat'] + 37.36) * 111.195, (P['lon'] - 89.53) * 111.195 * np.cos(np.radians(37.36))) / NM
    r['pre_mass_within30NM_viirs_end'] = round(float(np.sum(w0 * (dpx < 30))), 4); r['post_mass_within30NM_viirs_end'] = round(float(np.sum(w1 * (dpx < 30))), 4)
    for a, b in bands:
        r[f'post_frac_{a}_{b}'] = round(float(np.sum(w1 * ((P['lat'] >= a) & (P['lat'] < b)))), 3)
    return r, pn, cov

if __name__ == '__main__':
    Dw, Dn = load(True), load(False); rows = []; keep = {}
    for V in VARIANTS:
        D = Dw if V['use2314'] else Dn
        if V['fuel'] and any(V['fuel'] not in d for d in D.values()): continue
        P = particles(D, V); r, pn, cov = summarize(P, V); rows.append(r); print(json.dumps(r), flush=True)
        if V['name'] in ('BASE', 'no fuel likelihood', 'glide weight 0.5', 'no 2018 coverage'): keep[V['name']] = (P, pn, cov)
    df = pd.DataFrame(rows); df.to_csv(OUT + 'sensitivity.csv', index=False)
    # figures for BASE
    P, pn, cov = keep['BASE']
    fig, ax = plt.subplots(1, 3, figsize=(20, 8))
    ext = [84, 106, -42, -20]; bx = np.arange(ext[0], ext[1] + 0.1, 0.2); by = np.arange(ext[2], ext[3] + 0.1, 0.2)
    sh = lambda a: a.set_xlim(ext[:2]) or a.set_ylim(ext[2:]) or a.set_aspect(1 / np.cos(np.radians(32)))
    lay = (cg['p2'] > 0) * 1 + (cg['oi18'] > 0) * 2 + (cg['oi25'] > 0) * 3
    for a in ax[:2]:
        for ln, col in [('p2', 'tab:blue'), ('oi18', 'tab:green'), ('oi25', 'tab:purple')]:
            a.contour(GLON[::4], GLAT[::4], cg[ln][::4, ::4], [0.5], colors=col, linewidths=0.6)
    for a, w, t in [(ax[0], np.ones_like(pn), 'SATCOM x fuel x descent (before search)'), (ax[1], pn, 'after 2014-17 + 2018 + 2025-26 null searches')]:
        H, _, _ = np.histogram2d(P['lon'], P['lat'], [bx, by], weights=w / w.sum())
        a.pcolormesh(bx, by, np.ma.masked_equal(H.T, 0), cmap='magma_r', shading='auto'); sh(a); a.set_title(t + '\n(contours: blue 2014-17, green OI 2018 traced, purple 2025-26 AIS)'); a.grid(alpha=0.3)
    ax[0].plot(89.53, -37.36, 'c*', ms=12, label='VIIRS-pixel path end (E05)'); ax[0].legend(loc='upper left')
    bins = np.arange(-42, -19, 0.5)
    for name, (Pk, pnk, _) in keep.items():
        ax[2].hist(Pk['lat'], bins, weights=pnk / pnk.sum(), histtype='step', lw=1.5, label=f'{name} (after search)', density=True)
    Pn = keep['no fuel likelihood'][0]
    ax[2].hist(Pn['lat'], bins, histtype='step', ls='--', color='grey', label='no fuel, before search', density=True)
    ax[2].hist(P['lat'], bins, histtype='step', ls='--', color='k', label='BASE before search', density=True)
    ax[2].set_xlabel('impact latitude'); ax[2].legend(fontsize=8); ax[2].set_title('latitude marginal')
    plt.savefig('figures/E10_posterior.png', dpi=100, bbox_inches='tight')
    # latitude marginal table (1 deg) for BASE
    lb = np.arange(-42, -19, 1.0)
    h0, _ = np.histogram(P['lat'], lb); h1, _ = np.histogram(P['lat'], lb, weights=pn)
    pd.DataFrame(dict(lat_lo=lb[:-1], lat_hi=lb[1:], pre=(h0 / h0.sum()).round(4), post=(h1 / h1.sum()).round(4))).to_csv(OUT + 'latitude_marginal_BASE.csv', index=False)
    json.dump(dict(rows=rows), open(OUT + 'posterior_summary.json', 'w'), indent=1)
    print(df[['variant', 'pre_lat_med', 'post_lat_med', 'post_lat_68', 'post_lat_95', 'P_null_given_model', 'frac_prior_in_coverage']].to_string())
