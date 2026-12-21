"""Satcom port vs src/satcom.py (equality to 1e-6) and the E01 in-flight regression."""
import os
import numpy as np
import pandas as pd

from tests.core.conftest import ROOT


def test_port_equals_src_satcom(src_modules):
    satcom, data_io, _ = src_modules
    from mh370engine.obs import satcom as S
    eph0 = data_io.load_atsb_ephemeris(); eph = S.load_ephemeris()
    rng = np.random.default_rng(3)
    n = 300
    t = rng.uniform(16.6 * 3600, 24.3 * 3600, n)
    lat = rng.uniform(-40, 10, n); lon = rng.uniform(85, 105, n); h = rng.uniform(0, 12000, n)
    trk = rng.uniform(0, 360, n); gs = rng.uniform(100, 280, n); vs = rng.uniform(-50, 10, n)
    r0, v0, vh0 = satcom.aircraft_state(lat, lon, h, trk, gs, vs)
    r1, v1, vh1 = S.aircraft_state(lat, lon, h, trk, gs, vs)
    assert np.max(np.abs(r0 - r1)) < 1e-6 and np.max(np.abs(v0 - v1)) < 1e-9
    b0 = satcom.bto_model(t, r0, eph0, -495679.0); b1 = S.bto_model(t, r1, eph, -495679.0)
    assert np.max(np.abs(b0 - b1)) < 1e-6
    ta, fa = data_io.load_afc_table()
    f0 = (satcom.bfo_up_and_comp(t, r0, v0, vh0, eph0) - satcom.F_DOWN / satcom.C * satcom.range_rate_ges(t, eph0)
          + np.interp(t, ta, fa) + 150.0)
    f1 = S.predict_bfo(t, lat, lon, h, trk, gs, vs, bias=150.0)
    assert np.max(np.abs(f0 - f1)) < 1e-6
    assert np.max(np.abs(S.predict_bto(t, lat, lon, h) - b0)) < 1e-6


def test_e01_inflight_regression(src_modules):
    """E01: 22 in-flight R1200 bursts 16:42-17:07 vs ADS-B; with the E01 KLIA-calibrated bias (-495,659 us) the BTO
    residuals are -21 +- 19 us (README). Recomputed here with the engine port."""
    _, data_io, _ = src_modules
    from mh370engine.obs import satcom as S
    cal = np.load(os.path.join(ROOT, 'experiments/E01_satcom_model/calibration.npy'), allow_pickle=True).item()
    assert abs(cal['BTO_BIAS'] - (-495659)) < 1.0
    cwd = os.getcwd(); os.chdir(ROOT)
    try:
        su = data_io.load_su_log(); ad = data_io.load_adsb().dropna(subset=['lat', 'lon', 'alt', 'course', 'sog'])
    finally:
        os.chdir(cwd)
    fl = su[(su.t > 16 * 3600 + 42 * 60) & (su.t < 17 * 3600 + 8 * 60) & su.ctype.str.contains('R-Channel') & su.bto.notna()]
    res = []
    for _, r in fl.iterrows():
        j = np.argmin(abs(ad.t.values - r.t)); a = ad.iloc[j]
        if abs(a.t - r.t) > 60 or np.isnan(r.bfo):
            continue
        dt = r.t - a.t; gs = a.sog * 0.514444; tr = np.radians(a.course)
        lat = a.lat + gs * dt * np.cos(tr) / 111195; lon = a.lon + gs * dt * np.sin(tr) / (111195 * np.cos(np.radians(a.lat)))
        res.append(r.bto - S.predict_bto(r.t, lat, lon, a.alt * 0.3048, bias=cal['BTO_BIAS']))
    res = np.array(res, float)
    assert len(res) == 22
    assert abs(res.mean() - (-21)) < 1.5
    assert abs(res.std(ddof=1) - 19) < 1.5
    # with the ATSB bias the mean residual moves by +20 us (bias difference)
    assert abs((res + cal['BTO_BIAS'] - (-495679.0)).mean() - (-1)) < 1.5


def test_bfo_vertical_speed_sensitivity_at_0019():
    """Holland 2017 Sec. IV-B: about -1.7 Hz per 100 fpm descent near the 7th arc at 00:19."""
    from mh370engine.obs import satcom as S
    t = 24 * 3600 + 19 * 60 + 29.4
    a = S.predict_bfo(t, -37.5, 89.0, 10000.0, 180.0, 230.0, 0.0)
    b = S.predict_bfo(t, -37.5, 89.0, 10000.0, 180.0, 230.0, -100 * 0.3048 / 60)
    assert -1.9 < (b - a) < -1.5
