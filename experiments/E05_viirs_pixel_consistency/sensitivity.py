"""E05 round 2: test the Ulich-Bodin route v3.6 family (as described publicly, 12-13 Dec 2026) against the
18:25-18:28 BTO/BFO, the 18:40 C-channel BFO and the 18:55:37 pixel, with Monte Carlo over the uncertainties.

Route family (mh370map.com summary of the 13 Dec 2026 live stream; no numeric route table is public):
  18:22:12 last radar ~10 NM beyond MEKAR on N571 (Ulich: confirmed to 1-2 NM by NDA radar data)
  right offset of ~15 NM via a 40-45 deg turn, then parallel to N571 (~296 deg)
  turn south 18:36:39 -> 18:40:13 to a constant TRUE track ~186 deg, constant speed and altitude
  passes the pixel at 18:55:37.
We parametrise this family, sample it, and also fit it by optimisation.

Usage: python experiments/E05_viirs_pixel_consistency/sensitivity.py [N]
"""
import sys, json
sys.path.insert(0, 'src')
import numpy as np
from scipy.optimize import minimize
from satcom import aircraft_state, bto_model, bfo_up_and_comp, range_rate_ges, F_DOWN, C, geodetic_to_ecef
from data_io import load_atsb_ephemeris
from flight import Wind, fl_to_pressure, gc_dest, gc_bearing

rng = np.random.default_rng(20261221)
eph = load_atsb_ephemeris(); wind = Wind()
hms = lambda h, m, s: h * 3600 + m * 60 + s
KT = 0.514444; NM = 1852.0
BTO_BIAS = -495679.0; BFO_BIAS = 150.0
MEKAR = (6.503889, 96.491111)
N571_TRK = gc_bearing(6.503889, 96.491111, 7.6, 94.0)  # placeholder overwritten below
N571_TRK = 296.0     # Ulich: "about 296 deg after MEKAR and NILAM"
PIX_RAW = (5.3686, 94.1292)
VIEW_ZEN = 37.4      # deg, satellite to the east -> elevated object appears displaced WEST of true position

# ---- observations --------------------------------------------------------------------------------
BTO_OBS = [  # (t, corrected BTO us, sigma us)
    (hms(18, 25, 27.421), 12520, 62), (hms(18, 25, 34.461), 12600, 43),
    (hms(18, 27, 3.905), 12560, 29), (hms(18, 27, 4.405), 12520, 29), (hms(18, 27, 8.404), 12520, 29),
    (hms(18, 28, 5.904), 12500, 29), (hms(18, 28, 14.904), 12480, 29)]
BFO_28 = [(hms(18, 28, 5.904), 144), (hms(18, 28, 10.260), 148), (hms(18, 28, 14.904), 143)]
BFO_25 = [(hms(18, 25, 27.421), 142), (hms(18, 27, 3.905), 176), (hms(18, 27, 8.404), 172)]  # post-log-on, OCXO warm-up suspect
BFO_40 = [(hms(18, 39, 55.354), 88), (hms(18, 40, 56.354), 90)]
T_PIX = hms(18, 55, 37)
AFC = lambda t: np.interp(t, [hms(18, 25, 0), hms(19, 41, 0)], [10.7, -0.5])


def pixel_true(alt_m):
    """Parallax-corrected aircraft position for an assumed altitude (shift east along the satellite azimuth)."""
    d = alt_m * np.tan(np.radians(VIEW_ZEN))
    # azimuth to satellite: east-ish; mh370map gives 9.3 km E / 1.6 km S at 38 kft -> az ~ 99 deg
    return gc_dest(PIX_RAW[0], PIX_RAW[1], 99.0, d)


def fly(p, dt=4.0, t_end=T_PIX + 1):
    """Vectorised kinematic simulation. p: dict of route parameters (scalars or equal-length arrays).
    Returns time grid and (nt, n) arrays lat, lon, trk, gs, plus alt (n,)."""
    n = max(np.size(v) for v in p.values())
    g = {k: np.broadcast_to(np.asarray(v, float), (n,)).copy() for k, v in p.items()}
    alt = g['fl'] * 30.48; pres = fl_to_pressure(g['fl'])
    lat, lon = gc_dest(np.full(n, MEKAR[0]), np.full(n, MEKAR[1]), N571_TRK, g['d_beyond'] * NM)
    lat, lon = gc_dest(lat, lon, N571_TRK + 90, g['xtrk0'] * NM)
    t = hms(18, 22, 12); trk = np.full(n, N571_TRK)
    T, LA, LO, TR, GS = [], [], [], [], []
    xoff = np.zeros(n); phase = np.zeros(n, int)
    while t <= t_end:
        u, v, Tk = wind(t, pres, lat, lon)
        tas = g['mach'] * np.sqrt(1.4 * 287.05 * Tk)
        phase[(phase == 0) & (t >= g['t_off'])] = 1
        phase[(phase == 1) & (xoff >= g['off_nm'] * NM)] = 2
        phase[((phase == 0) | (phase == 2)) & (t >= g['t_turn'])] = 3
        target = np.where(phase == 1, N571_TRK + g['off_ang'],
                 np.where(phase == 2, N571_TRK + g['par_dtrk'], np.where(phase == 3, g['final_trk'], N571_TRK)))
        rate = np.degrees(9.80665 * np.tan(np.radians(g['bank'])) / tas)
        dlt = (target - trk + 540) % 360 - 180
        dlt = np.where((phase == 3) & (dlt > 0), dlt - 360, dlt)   # the south turn is a LEFT turn from ~296
        trk = trk + np.clip(dlt, -rate * dt, rate * dt)
        tr = np.radians(trk)
        cross = -u * np.cos(tr) + v * np.sin(tr); along = u * np.sin(tr) + v * np.cos(tr)
        gs = tas * np.cos(np.arcsin(np.clip(cross / tas, -1, 1))) + along
        T.append(t); LA.append(lat.copy()); LO.append(lon.copy()); TR.append(trk % 360); GS.append(gs)
        xoff = xoff + np.where(phase == 1, gs * np.sin(np.radians(trk - N571_TRK)) * dt, 0.0)
        lat, lon = gc_dest(lat, lon, trk, gs * dt)
        t += dt
    return np.array(T), np.array(LA), np.array(LO), np.array(TR), np.array(GS), alt


def at(tq, T, *arrs):
    """Interpolate (nt, n) arrays at times tq (m,) -> (m, n). Track is unwrapped first."""
    tq = np.atleast_1d(tq); out = []
    for a in arrs:
        out.append(np.stack([np.interp(tq, T, a[:, j]) for j in range(a.shape[1])], -1))
    return out


def predict(p):
    """Vectorised predictions; arrays have shape (n_obs, n_samples)."""
    T, LA, LO, TR, GS, alt = fly(p)
    n = LA.shape[1]
    g = lambda k: np.broadcast_to(np.asarray(p.get(k, 0.0), float), (n,))
    out = {}
    tb = np.array([o[0] for o in BTO_OBS]); la, lo = at(tb, T, LA, LO)
    out['bto'] = bto_model(tb[:, None], geodetic_to_ecef(la, lo, alt[None, :]), eph, BTO_BIAS)

    def bfo(obs, vs, extra):
        tt = np.array([o[0] for o in obs]); la, lo, tr, gs = at(tt, T, LA, LO, TR, GS)
        r, v, vh = aircraft_state(la, lo, alt[None, :], tr, gs, vs[None, :] * np.ones_like(la))
        t2 = tt[:, None] * np.ones_like(la)
        return (bfo_up_and_comp(t2, r, v, vh, eph) - F_DOWN / C * range_rate_ges(t2, eph) + AFC(t2) + BFO_BIAS
                + extra[None, :])
    z = np.zeros(n)
    out['bfo28'] = bfo(BFO_28, z, g('bfo_off'))
    out['bfo25'] = bfo(BFO_25, z, g('bfo_off'))
    out['bfo40'] = bfo(BFO_40, g('vs40'), g('bfo_off') + g('afc40'))
    la, lo = [x[0] for x in at(T_PIX, T, LA, LO)]
    pl, plo = pixel_true(alt)
    out['pix_miss_km'] = np.hypot((la - pl) * 111.2, (lo - plo) * 111.2 * np.cos(np.radians(pl)))
    out['pos_1840'] = [x[0] for x in at(hms(18, 40, 0), T, LA, LO)]
    out['trk_1856'] = TR[-1]
    out['gs_kt'] = np.median(GS, 0) / KT
    return out


def chi2(o, use25=False, pix_sigma=1.0, bfo_sig=7.0):
    col = lambda L, i: np.array([b[i] for b in L])[:, None]
    c = {}
    c['bto'] = np.sum(((o['bto'] - col(BTO_OBS, 1)) / col(BTO_OBS, 2)) ** 2, 0)
    c['bfo28'] = np.sum(((o['bfo28'] - col(BFO_28, 1)) / bfo_sig) ** 2, 0)
    c['bfo40'] = np.sum(((o['bfo40'] - col(BFO_40, 1)) / bfo_sig) ** 2, 0)
    c['bfo25'] = np.sum(((o['bfo25'] - col(BFO_25, 1)) / bfo_sig) ** 2, 0) if use25 else 0.0 * c['bto']
    c['pix'] = (o['pix_miss_km'] / pix_sigma) ** 2
    c['satcom'] = c['bto'] + c['bfo28'] + c['bfo40'] + c['bfo25']
    c['total'] = c['satcom'] + c['pix']
    return c


NOMINAL = dict(d_beyond=10.0, xtrk0=0.0, mach=0.84, fl=380, t_off=hms(18, 23, 0), off_ang=42.0, off_nm=15.0,
               par_dtrk=0.0, t_turn=hms(18, 36, 39), bank=25.0, final_trk=186.0, vs40=0.0, afc40=0.0, bfo_off=0.0)


def sample(n):
    """Prior over the route family plus nuisance terms (all stated in README)."""
    U = rng.uniform; Nn = rng.normal
    return dict(
        d_beyond=U(6, 14, n), xtrk0=Nn(0, 1.5, n),                 # radar fix: +-1-2 NM (Ulich), widened
        mach=U(0.78, 0.86, n), fl=U(300, 410, n),
        t_off=U(hms(18, 22, 12), hms(18, 26, 0), n), off_ang=U(30, 50, n),
        off_nm=U(10, 20, n), par_dtrk=Nn(0, 2.0, n),
        t_turn=U(hms(18, 30, 0), hms(18, 42, 0), n), bank=U(10, 30, n),
        final_trk=U(178, 196, n),
        vs40=Nn(0, 1.0, n),          # m/s at 18:40 (near-level flight)
        afc40=Nn(0, 3.0, n),         # Hz: eclipse / interpolation error in delta f_sat + delta f_AFC
        bfo_off=Nn(0, 2.0, n))       # Hz: slow BFO bias drift


KEYS = ['d_beyond', 'xtrk0', 'mach', 'fl', 't_off', 'off_ang', 'off_nm', 'par_dtrk', 't_turn', 'bank', 'final_trk']
BOUNDS = [(4, 16), (-4, 4), (0.74, 0.87), (250, 430), (hms(18, 22, 12), hms(18, 30, 0)), (10, 70), (3, 30),
          (-8, 8), (hms(18, 28, 0), hms(18, 46, 0)), (5, 35), (170, 200)]


def fit(start, fixed=None, use_pix=True, rounds=6, batch=1500):
    """Vectorised stochastic local search (shrinking Gaussian proposals inside BOUNDS)."""
    fixed = fixed or {}
    free = [k for k in KEYS if k not in fixed]
    cur = dict(NOMINAL); cur.update({k: float(start[k]) for k in KEYS}); cur.update(fixed)
    o = predict(cur); c = chi2(o); best = float((c['total'] if use_pix else c['satcom'])[0])
    for r in range(rounds):
        sc = 0.25 * 0.55 ** r
        p = {k: np.full(batch, float(v)) for k, v in cur.items()}
        for k, (lo, hi) in zip(KEYS, BOUNDS):
            if k in free:
                p[k] = np.clip(cur[k] + rng.normal(0, sc * (hi - lo), batch), lo, hi)
        o = predict(p); c = chi2(o); v = c['total'] if use_pix else c['satcom']
        i = int(np.argmin(v))
        if v[i] < best:
            best = float(v[i]); cur = {k: float(p[k][i]) for k in p}
    return cur, best


def j(x):
    x = np.asarray(x, float)
    return x.round(2).tolist()


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    res = {}
    o = predict(NOMINAL); c = chi2(o)
    res['nominal'] = dict(chi2={k: j(v) for k, v in c.items()}, bto=j(o['bto'][:, 0]), bfo28=j(o['bfo28'][:, 0]),
                          bfo40=j(o['bfo40'][:, 0]), pix_miss_km=j(o['pix_miss_km']),
                          pos_1840=[j(x) for x in o['pos_1840']], gs_kt=j(o['gs_kt']))
    print('NOMINAL', json.dumps(res['nominal']))
    S = sample(N); O = {}; Cc = {}
    for i0 in range(0, N, 2000):
        sub = {k: v[i0:i0 + 2000] for k, v in S.items()}
        o = predict(sub); c = chi2(o)
        for k, v in [('c_' + k2, c[k2]) for k2 in ('bto', 'bfo28', 'bfo40', 'satcom')] + \
                    [('pix_miss_km', o['pix_miss_km']), ('trk_1856', o['trk_1856']), ('gs_kt', o['gs_kt']),
                     ('lat_1855', None), ]:
            if v is None: continue
            O.setdefault(k, []).append(v)
        print(i0, flush=True)
    O = {k: np.concatenate(v) for k, v in O.items()}
    np.savez_compressed('experiments/E05_viirs_pixel_consistency/out_sensitivity_mc.npz', **S, **O)
    sat = O['c_satcom']; miss = O['pix_miss_km']
    ok = sat < 21.03  # chi2(12 dof) 95th percentile
    res['mc'] = dict(N=N, frac_satcom_ok=float(ok.mean()),
                     frac_pix_2km_given_ok=float((miss[ok] < 2).mean()),
                     frac_pix_5km_given_ok=float((miss[ok] < 5).mean()),
                     miss_km_pct_given_ok=j(np.percentile(miss[ok], [5, 25, 50, 75, 95])))
    from scipy.stats import spearmanr
    P = KEYS + ['vs40', 'afc40', 'bfo_off']
    res['mc']['spearman_param_vs_pixmiss_given_satcom_ok'] = {k: round(float(spearmanr(S[k][ok], miss[ok])[0]), 3) for k in P}
    res['mc']['spearman_param_vs_satcom_chi2'] = {k: round(float(spearmanr(S[k], sat)[0]), 3) for k in P}
    # parameter ranges among samples that satisfy satcom AND pass within 2 km of the pixel
    hit = ok & (miss < 2)
    res['mc']['param_range_satcom_ok_and_pix2km'] = {k: j(np.percentile(S[k][hit], [5, 50, 95])) for k in P} if hit.sum() > 10 else None
    res['mc']['n_hit'] = int(hit.sum())
    print('MC', json.dumps(res['mc'], indent=1), flush=True)
    pick = lambda i: {k: float(S[k][i]) for k in S}
    S_list_best = [pick(i) for i in np.argsort(sat + miss ** 2)[:6]]
    # 3) optimisation: best route of this family, with and without the pixel
    best = None
    starts = [NOMINAL] + S_list_best
    for st in starts[:3]:
        p, v = fit(st)
        if best is None or v < best[1]: best = (p, v)
    o = predict(best[0]); c = chi2(o)
    res['best_with_pixel'] = dict(params={k: float(best[0][k]) for k in KEYS}, chi2={k: j(v) for k, v in c.items()},
                                  pix_miss_km=j(o['pix_miss_km']),
                                  bto_resid=j(o['bto'][:, 0] - np.array([b[1] for b in BTO_OBS])),
                                  bfo28=j(o['bfo28'][:, 0]), bfo40=j(o['bfo40'][:, 0]),
                                  gs_kt=j(o['gs_kt']), trk_1856=j(o['trk_1856']))
    pb, vb = fit(best[0], use_pix=False)
    o2 = predict(pb); c2 = chi2(o2)
    res['best_without_pixel'] = dict(params={k: float(pb[k]) for k in KEYS}, chi2={k: j(v) for k, v in c2.items()}, pix_miss_km=j(o2['pix_miss_km']))
    # 4) the 18:25-18:27 BFOs (warm-up suspect) included as a sensitivity
    res['best_with_pixel']['chi2_incl_bfo25'] = j(chi2(o, use25=True)['bfo25'])
    res['best_with_pixel']['bfo25_pred'] = j(o['bfo25'][:, 0])
    # 5) fixed turn timing per Ulich (18:36:39 start) vs free
    pf, vf = fit(best[0], fixed=dict(t_turn=hms(18, 36, 39)))
    res['fixed_turn_183639'] = dict(chi2={k: j(v) for k, v in chi2(predict(pf)).items()}, params={k: float(pf[k]) for k in KEYS})
    # 6) radar fix displaced by +-3 NM along / across track: refit
    res['radar_shift'] = {}
    for lab, fx in [('along-3', dict(d_beyond=7.0)), ('along+3', dict(d_beyond=13.0)),
                    ('cross-3', dict(xtrk0=-3.0)), ('cross+3', dict(xtrk0=3.0))]:
        pr, vr = fit(best[0], fixed=fx); res['radar_shift'][lab] = round(vr, 2)
    # 7) altitude sensitivity (parallax and TAS)
    res['fl_scan'] = {}
    for fl in [300, 340, 380, 410]:
        pr, vr = fit(best[0], fixed=dict(fl=fl)); res['fl_scan'][fl] = dict(chi2=round(vr, 2), mach=round(pr['mach'], 3))
    json.dump(res, open('experiments/E05_viirs_pixel_consistency/results_sensitivity.json', 'w'), indent=1, default=float)
    print(json.dumps({k: res[k] for k in res if k != 'mc'}, indent=1, default=float))


if __name__ == '__main__':
    main()
