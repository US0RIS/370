"""E05: Is the Ulich & Bodin (2026) VIIRS-DNB candidate (18:55:37 UTC, 5.3686N 94.1292E; parallax-corrected
5.3572N 94.2083E per Pinho 2026 audit README) consistent with the Inmarsat data under constant-mode flight
from the pixel to 00:19?  Compare best fit with the unconstrained 19:41-start ensemble (E02).
Grid search over (track/heading, Mach, FL) per mode and per pixel-position variant."""
import sys, json; sys.path.insert(0, 'src')
import numpy as np
from satcom import *
from data_io import load_atsb_ephemeris
from flight import Wind, Declination, propagate, MODES
eph = load_atsb_ephemeris(); wind = Wind(); decl = Declination()
BTO_BIAS = -495679.0; BFO_BIAS = 150.0
hms = lambda h, m, s, d=0: d * 86400 + h * 3600 + m * 60 + s
TP = hms(18, 55, 37.06)
BTO_OBS = [(hms(19, 41, 2.906), 11500, 29), (hms(20, 41, 4.904), 11740, 29), (hms(21, 41, 26.905), 12780, 29),
           (hms(22, 41, 21.906), 14540, 29), (hms(0, 10, 59.928, 1), 18040, 29), (hms(0, 19, 29.416, 1), 18400, 62),
           (hms(0, 19, 37.443, 1), 18380, 43)]
t2314 = hms(23, 14, 0.904); afc2314 = np.interp(t2314, [hms(22, 41, 0), hms(0, 11, 0, 1)], [-28.5, -37.7])
BFO_OBS = [(hms(19, 41, 2.906), 111, 7, -0.5), (hms(20, 41, 4.904), 141, 7, -1.5), (hms(21, 41, 26.905), 168, 7, -18.0),
           (hms(22, 41, 21.906), 204, 7, -28.5), (hms(0, 10, 59.928, 1), 252, 7, -37.7), (t2314, 216, 7, afc2314)]
TIMES = sorted(set([TP] + [b[0] for b in BTO_OBS] + [b[0] for b in BFO_OBS]))
idx = {t: i for i, t in enumerate(TIMES)}

def ll_terms(out, fl):
    alt = fl * 100 * 0.3048; chi = 0
    for t, z, s in BTO_OBS:
        i = idx[t]; r = geodetic_to_ecef(out['lat'][i], out['lon'][i], alt)
        chi = chi + ((bto_model(t, r, eph, BTO_BIAS) - z) / s) ** 2
    for t, z, s, afc in BFO_OBS:
        i = idx[t]; r, v, vh = aircraft_state(out['lat'][i], out['lon'][i], alt, out['track'][i], out['gs'][i], 0.0)
        pred = bfo_up_and_comp(t, r, v, vh, eph) - F_DOWN / C * range_rate_ges(t, eph) + afc + BFO_BIAS
        chi = chi + ((pred - z) / s) ** 2
    return chi

res = {}
for pname, (plat, plon) in {'raw': (5.3686, 94.1292), 'parallax': (5.3572, 94.2083)}.items():
    for mode in MODES:
        mi = MODES.index(mode)
        best = None
        prm_rng = np.arange(160, 215, 0.25)
        for stage in range(2):
            P, M, F = np.meshgrid(prm_rng, np.arange(0.72, 0.87, 0.005), np.arange(250, 431, 10), indexing='ij')
            P, M, F = P.ravel(), M.ravel(), F.ravel()
            chi = np.empty(P.size)
            for s in range(0, P.size, 40000):
                sl = slice(s, s + 40000); n = P[sl].size
                out = propagate(np.full(n, plat), np.full(n, plon), mi, P[sl], M[sl], F[sl], TP, TIMES, wind, decl, dt=120.0)
                chi[sl] = ll_terms(out, F[sl])
            k = np.nanargmin(chi); best = (float(P[k]), float(M[k]), float(F[k]), float(chi[k]))
            prm_rng = np.arange(best[0] - 1.5, best[0] + 1.5, 0.05)
        print(pname, mode, 'param=%.2f mach=%.3f FL=%d chi2=%.2f' % best, flush=True)
        res[f'{pname}_{mode}'] = dict(param=best[0], mach=best[1], fl=best[2], chi2=best[3], n_meas=len(BTO_OBS) + len(BFO_OBS))
json.dump(res, open('experiments/E05_viirs_pixel_consistency/results.json', 'w'), indent=1)
