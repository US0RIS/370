"""Offline unit tests for mh370ols (no network). Run: python -m pytest tests/ols -q"""
import os

import numpy as np
import pytest

from mh370ols import geometry as g, inject, detect, calib, ensemble as E
from mh370ols.formats import native

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
EPH16 = os.path.join(ROOT, "data/cache/dmsp_eph/f16.cdf")


def test_scan_angle_inverse_and_nadir():
    s = np.arange(0, 1465, 7.0)
    a = g.scan_angle(s, "TS", 16)
    assert np.allclose(g.sample_from_angle(a, "TS", 16), s, atol=1e-6)
    # nadir near sample 732 and swath half-angle ~56 deg
    assert abs(g.sample_from_angle(0.0, "TS", 16) - 732) < 1.0
    assert 55 < np.degrees(g.scan_angle(0, "TS", 16)) < 57


def test_ecef_roundtrip():
    lat, lon, h = np.array([-30.0, 10.0]), np.array([92.0, -170.0]), np.array([0.0, 11.0])
    la, lo, hh = g.ecef_to_geodetic(g.geodetic_to_ecef(lat, lon, h))
    assert np.allclose(la, lat, atol=1e-9) and np.allclose(lo, lon, atol=1e-9) and np.allclose(hh, h, atol=1e-6)


def _fake_eph():
    t = np.arange(0, 1200.0, 1.0)
    lat = -60 + t * 0.0587       # ~ascending, 6.5 km/s
    lon = 90 + 0 * t
    return g.Ephemeris(t, lat, lon, np.full_like(t, 850.0))


def test_forward_inverse_consistency():
    e = _fake_eph()
    t = np.array([600.0]); la, lo, al = e.subsat(t); hd = e.heading_west_of_north(t)
    plat, plon = g.geolocate_scans(la, lo, al, hd, np.array([200.0, 732.0, 1300.0]), "TS", 16)
    tt, ang, _ = g.scan_time_of_points(e, g.geodetic_to_ecef(plat[0], plon[0], 0))
    assert np.allclose(tt, 600.0, atol=0.2)
    assert np.allclose(g.sample_from_angle(ang, "TS", 16), [200, 732, 1300], atol=1.0)


def test_native_roundtrip(tmp_path):
    e = _fake_eph()
    t = np.arange(100, 160, 0.42)
    la, lo, al = e.subsat(t); hd = e.heading_west_of_north(t)
    tir = (np.arange(len(t))[:, None] + np.arange(1465)[None]) % 256
    vis = np.arange(1465)[None].repeat(len(t), 0) % 64
    p = tmp_path / "F16TEST.OIS"
    native.write_ois(str(p), 16, t + 1.4e9, la, lo, al, hd, tir, vis)
    sc = native.decode(str(p))
    assert sc.meta["endian"].startswith("big") and sc.test_label and sc.shape == (len(t), 1465)
    assert np.allclose(sc.tb, 190 + 0.47 * tir, atol=1e-4)
    assert np.allclose(sc.scan_meta["time"], t + 1.4e9, atol=1e-3)
    # gzip transparency
    import gzip, shutil
    with open(p, "rb") as fi, gzip.open(str(p) + ".gz", "wb") as fo:
        shutil.copyfileobj(fi, fo)
    assert native.decode(str(p) + ".gz").shape == sc.shape


def test_native_bad_file(tmp_path):
    p = tmp_path / "junk.OIS"
    p.write_bytes(os.urandom(3040 * 5))
    with pytest.raises(native.NativeFormatError):
        native.decode(str(p))


def test_injection_and_filter_detect_bright_contrail():
    rng = np.random.default_rng(0)
    tb = (285 + 0.47 * np.round(rng.normal(0, 0.3, (120, 120)) / 0.47)).astype(np.float32)
    r = np.linspace(30, 90, 40); c = np.full(40, 60.0)
    inj = inject.inject_contrail(tb, r, c, 1.0, 2.7, tau=1.0, width_km=1.0)
    assert inject.contrail_peak_dT(285, 1.0, 1.0, 2.7) > 5
    obs = np.ones_like(tb, bool)
    f0 = detect.segment_filter(*detect.prepare(tb, obs), r[None], c[None], native_px=2.7)
    f1 = detect.segment_filter(*detect.prepare(inj, obs), r[None], c[None], native_px=2.7)
    assert f1["center"][0] - f0["center"][0] < -3


def test_planck_roundtrip():
    T = np.array([200.0, 250.0, 300.0])
    assert np.allclose(calib.inv_planck(calib.planck(T)), T, atol=1e-6)


@pytest.mark.skipif(not os.path.exists(EPH16), reason="SSJ ephemeris not cached")
def test_projection_matches_e13_pass_timing():
    T0 = E.T0_2014
    ens = E.Ensemble.from_e02(ROOT, n=300)
    eph = g.Ephemeris.from_ssj_cdf(EPH16, T0 + 21 * 3600, T0 + 24 * 3600)
    pr = E.project(ens, eph, (T0 + 22 * 3600, T0 + 22.6 * 3600))
    ts = pr["t_scan"][pr["inside_swath"]] - T0
    assert pr["inside_swath"].mean() > 0.95
    assert 22 * 3600 + 21 * 60 < np.median(ts) < 22 * 3600 + 29 * 60   # E13: 22:22:40-22:28:00
