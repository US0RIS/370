"""Inmarsat classic-aero BTO/BFO forward model: a port of src/satcom.py (E01-validated) with vectorised helpers.

The equations, constants and the ephemeris interpolation are identical to src/satcom.py; tests/core/test_satcom.py
checks equality with the original to 1e-6 (us / Hz). Additions: loaders (ATSB Table 4 ephemeris, delta f_sat +
delta f_AFC table) that do not depend on the current directory, and `predict_bto` / `predict_bfo` working directly on
StateHistory-style arrays (lat, lon, geometric height, track, ground speed, vertical speed).

  BTO = (2/c)(|r_s - r_a| + |r_s - r_g|) * 1e6 + bias                 [us]
  BFO = df_up + df_comp - (f_down/c) d/dt|r_s - r_g| + (df_sat + df_AFC)(t) + bias      [Hz]
     df_up   = -(f_up/c) d/dt|r_s - r_a|                (aircraft -> satellite, Earth-fixed velocities)
     df_comp = -(f_up/c) v_h . u(r_nom - r_a)          (AES pre-compensation: nominal satellite 0N 64.5E, 35786 km,
                                                         horizontal aircraft velocity only)
Sources: Ashton et al. 2015 (J. Navigation 68(1)); ATSB 'MH370 Definition of Underwater Search Areas' (June 2014,
Table 4 satellite state and df_sat+df_AFC); BTO bias -495,679 us and BFO bias 150 Hz (ATSB); E01 reproduces
-495,659 +- 29 us (KLIA gate) and in-flight BTO residuals -21 +- 19 us.
"""
from __future__ import annotations
import os
import numpy as np

C = 299792458.0
F_UP = 1646.6525e6
F_DOWN = 3615.1525e6
WGS_A = 6378137.0
WGS_F = 1 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)
PERTH_GES = (-31.8023, 115.8888, 22.0)
BTO_BIAS_ATSB = -495679.0      # us (ATSB June 2014)
BFO_BIAS_ATSB = 150.0          # Hz (ATSB June 2014)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
EPH_CSV = os.path.join(ROOT, 'data/raw/inmarsat3f1/atsb_jun2014_table4_satellite_ecef_sladen.csv')
AFC_CSV = os.path.join(ROOT, 'data/raw/inmarsat3f1/atsb_jun2014_table4_sat_afc_bfo_sladen.csv')


def geodetic_to_ecef(lat, lon, h=0.0):
    lat = np.radians(lat); lon = np.radians(lon)
    n = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
    x = (n + h) * np.cos(lat) * np.cos(lon)
    y = (n + h) * np.cos(lat) * np.sin(lon)
    z = (n * (1 - WGS_E2) + h) * np.sin(lat)
    return np.stack(np.broadcast_arrays(x, y, z), axis=-1)


def ecef_to_geodetic(r):
    r = np.asarray(r, float)
    x, y, z = r[..., 0], r[..., 1], r[..., 2]
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - WGS_E2))
    for _ in range(6):
        n = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1 - WGS_E2 * n / (n + h)))
    return np.degrees(lat), np.degrees(lon), h


def enu_basis(lat, lon):
    lat = np.radians(lat); lon = np.radians(lon)
    e = np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)], -1)
    n = np.stack([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)], -1)
    u = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)
    return e, n, u


def aircraft_state(lat, lon, h, track_deg, gs, vs=0.0):
    """ECEF position, ECEF velocity (incl. vertical) and horizontal velocity from track/gs/vs (m/s)."""
    lat = np.asarray(lat, float); lon = np.asarray(lon, float)
    r = geodetic_to_ecef(lat, lon, h)
    e, n, u = enu_basis(lat, lon)
    tr = np.radians(track_deg)
    gs = np.asarray(gs, float); vs = np.asarray(vs, float)
    vh = gs[..., None] * (np.sin(tr)[..., None] * e + np.cos(tr)[..., None] * n)
    v = vh + vs[..., None] * u
    return r, v, vh


class Ephemeris:
    """Tabulated ECEF ephemeris, cubic Hermite interpolation (identical to src/satcom.Ephemeris)."""

    def __init__(self, t, pos, vel):
        self.t = np.asarray(t, float); self.p = np.asarray(pos, float); self.v = np.asarray(vel, float)

    def _seg(self, t):
        i = np.clip(np.searchsorted(self.t, t) - 1, 0, len(self.t) - 2)
        t0, t1 = self.t[i], self.t[i + 1]; h = (t1 - t0)
        s = ((t - t0) / h)[..., None]
        return i, h, s

    def pos(self, t):
        t = np.asarray(t, float); i, h, s = self._seg(t)
        p0, p1, v0, v1 = self.p[i], self.p[i + 1], self.v[i] * h[..., None], self.v[i + 1] * h[..., None]
        return ((2 * s ** 3 - 3 * s ** 2 + 1) * p0 + (s ** 3 - 2 * s ** 2 + s) * v0
                + (-2 * s ** 3 + 3 * s ** 2) * p1 + (s ** 3 - s ** 2) * v1)

    def vel(self, t):
        t = np.asarray(t, float); i, h, s = self._seg(t)
        p0, p1, v0, v1 = self.p[i], self.p[i + 1], self.v[i] * h[..., None], self.v[i + 1] * h[..., None]
        return ((6 * s ** 2 - 6 * s) * p0 + (3 * s ** 2 - 4 * s + 1) * v0 + (-6 * s ** 2 + 6 * s) * p1
                + (3 * s ** 2 - 2 * s) * v1) / h[..., None]


_EPH = None
_AFC = None


def load_ephemeris() -> Ephemeris:
    """ATSB June 2014 Table 4 (Inmarsat) satellite ECEF state, 16:30-00:20, as in src/data_io.load_atsb_ephemeris."""
    global _EPH
    if _EPH is None:
        import pandas as pd
        a = pd.read_csv(EPH_CSV)
        a.columns = ['t', 'x', 'y', 'z', 'vx', 'vy', 'vz']
        secs = []
        for s in a.t:
            hh, mm, ss = map(int, s.split(':')); secs.append(hh * 3600 + mm * 60 + ss + (86400 if hh < 12 else 0))
        _EPH = Ephemeris(secs, a[['x', 'y', 'z']].values * 1e3, a[['vx', 'vy', 'vz']].values * 1e3)
    return _EPH


def load_afc_table():
    """(t [s], df_sat + df_AFC [Hz]) from ATSB June 2014 Table 4."""
    global _AFC
    if _AFC is None:
        import pandas as pd
        a = pd.read_csv(AFC_CSV)
        a.columns = ['t', 'f']
        secs = [int(s[:2]) * 3600 + int(s[3:5]) * 60 + (86400 if int(s[:2]) < 12 else 0) for s in a.t]
        _AFC = (np.array(secs, float), a.f.values.astype(float))
    return _AFC


def afc(t):
    """Linear interpolation of df_sat + df_AFC (flat extrapolation outside 16:30-00:19, as E01)."""
    ta, fa = load_afc_table()
    return np.interp(t, ta, fa)


_SAT_NOM = None


def sat_nominal():
    global _SAT_NOM
    if _SAT_NOM is None:
        _SAT_NOM = geodetic_to_ecef(0.0, 64.5, 35786e3)
    return _SAT_NOM


def bto_model(t, r_a, eph, bias, ges=PERTH_GES):
    rs = eph.pos(t); rg = geodetic_to_ecef(*ges)
    return 2.0 / C * (np.linalg.norm(rs - r_a, axis=-1) + np.linalg.norm(rs - rg, axis=-1)) * 1e6 + bias


def bfo_up_and_comp(t, r_a, v_a, vh_a, eph):
    rs = eph.pos(t); vs = eph.vel(t)
    d = rs - r_a; rng = np.linalg.norm(d, axis=-1)
    rdot = np.sum(d * (vs - v_a), axis=-1) / rng
    df_up = -F_UP / C * rdot
    dn = sat_nominal() - r_a; un = dn / np.linalg.norm(dn, axis=-1)[..., None]
    df_comp = -F_UP / C * np.sum(vh_a * un, axis=-1)
    return df_up + df_comp


def range_rate_ges(t, eph, ges=PERTH_GES):
    rs = eph.pos(t); vs = eph.vel(t); rg = geodetic_to_ecef(*ges)
    d = rs - rg
    return np.sum(d * vs, axis=-1) / np.linalg.norm(d, axis=-1)


# --------------------------------------------------------------------------------------------- array helpers
def predict_bto(t, lat, lon, h, bias=BTO_BIAS_ATSB, eph=None):
    """BTO (us) for aircraft at (lat, lon, geometric height h) at time(s) t (broadcast)."""
    eph = eph or load_ephemeris()
    t = np.asarray(t, float)
    r = geodetic_to_ecef(lat, lon, h)
    return bto_model(np.broadcast_to(t, r.shape[:-1]), r, eph, bias)


def predict_bfo(t, lat, lon, h, trk, gs, vs, bias=BFO_BIAS_ATSB, afc_value=None, eph=None):
    """BFO (Hz). afc_value: df_sat+df_AFC (Hz) to use; default: ATSB table interpolated at t."""
    eph = eph or load_ephemeris()
    r, v, vh = aircraft_state(lat, lon, h, trk, gs, vs)
    tt = np.broadcast_to(np.asarray(t, float), r.shape[:-1])
    a = afc(tt) if afc_value is None else afc_value
    return bfo_up_and_comp(tt, r, v, vh, eph) - F_DOWN / C * range_rate_ges(tt, eph) + a + bias


