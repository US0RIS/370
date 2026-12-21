"""E10: the E02 BTO/BFO likelihood as an importable function (identical measurements, sigmas and model to
experiments/E02_path_ensemble/ensemble.py; copied so it can be evaluated on new proposal samples)."""
import numpy as np
from satcom import *
from data_io import load_atsb_ephemeris
from flight import propagate, MODES
BTO_BIAS = -495679.0; BFO_BIAS = 150.0
hms = lambda h, m, s, d=0: d * 86400 + h * 3600 + m * 60 + s
T0 = hms(19, 41, 2.906)
BTO_OBS = [(hms(20, 41, 4.904), 11740, 29), (hms(21, 41, 26.905), 12780, 29), (hms(22, 41, 21.906), 14540, 29),
           (hms(0, 10, 59.928, 1), 18040, 29), (hms(0, 19, 29.416, 1), 23000 - 4600, 62), (hms(0, 19, 37.443, 1), 49660 - 4 * 7820, 43)]
BFO_BASE = [(T0, 111, 7, -0.5), (hms(20, 41, 4.904), 141, 7, -1.5), (hms(21, 41, 26.905), 168, 7, -18.0),
            (hms(22, 41, 21.906), 204, 7, -28.5), (hms(0, 10, 59.928, 1), 252, 7, -37.7)]
t2314 = hms(23, 14, 0.904)
BFO_2314 = (t2314, 216, 7, float(np.interp(t2314, [hms(22, 41, 0), hms(0, 11, 0, 1)], [-28.5, -37.7])))
LO = np.array([-12.0, 120.0, 0.70, 250, -60]); HI = np.array([12.0, 240.0, 0.86, 430, 60])
eph = load_atsb_ephemeris()

def times(use2314):
    bfo = BFO_BASE + ([BFO_2314] if use2314 else [])
    return sorted(set([T0] + [b[0] for b in BTO_OBS] + [b[0] for b in bfo])), bfo

def start_lon(lat0, bto):
    a = np.full(lat0.shape, 70.0); b = np.full(lat0.shape, 130.0)
    for _ in range(40):
        m = 0.5 * (a + b)
        f = bto_model(T0, geodetic_to_ecef(lat0, m, 10668.0), eph, BTO_BIAS) - bto
        a = np.where(f < 0, m, a); b = np.where(f < 0, b, m)
    return 0.5 * (a + b)

def loglike(X, mode_i, wind, decl, use2314=True, extra_times=()):
    TIMES, BFO_OBS = times(use2314)
    TT = sorted(set(TIMES) | set(extra_times))
    lat0, prm, mach, fl, e0 = X.T
    lon0 = start_lon(lat0, 11500 - e0)
    out = propagate(lat0, lon0, mode_i, prm, mach, fl, T0, TT, wind, decl, dt=120.0)
    ll = -0.5 * (e0 / 29.0) ** 2
    idx = {t: i for i, t in enumerate(TT)}
    alt = fl * 100 * 0.3048
    for t, z, s in BTO_OBS:
        i = idx[t]; r = geodetic_to_ecef(out['lat'][i], out['lon'][i], alt)
        ll += -0.5 * ((bto_model(t, r, eph, BTO_BIAS) - z) / s) ** 2
    for t, z, s, afc in BFO_OBS:
        i = idx[t]
        r, v, vh = aircraft_state(out['lat'][i], out['lon'][i], alt, out['track'][i], out['gs'][i], 0.0)
        pred = bfo_up_and_comp(t, r, v, vh, eph) - F_DOWN / C * range_rate_ges(t, eph) + afc + BFO_BIAS
        ll += -0.5 * ((pred - z) / s) ** 2
    ll = np.where(np.isfinite(ll), ll, -1e30)
    return ll, out, np.array(TT)
