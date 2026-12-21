"""Inmarsat classic-aero BTO/BFO forward model for MH370 (9M-MRO).

All geometry is ECEF (WGS-84), metres, seconds. The satellite ephemeris is pluggable:
`Ephemeris` objects expose pos(t) and vel(t) in ECEF for t in seconds since 2014-03-07 00:00 UTC.

Model (after Ashton et al. 2015, J. Navigation 68(1); ATSB 2014; DSTG 2016):
  BTO = (2/c) * (|r_s - r_a| + |r_s - r_g|) + BTO_bias
  BFO = df_up + df_comp + df_down_and_EAFC + BFO_bias
     df_up   = -(f_up/c) * d/dt |r_s - r_a|                 (L-band, aircraft->satellite)
     df_comp = -(f_up/c) * v_a_horiz . u(r_s_nom - r_a)     (AES pre-compensation, nominal sat at 0N 64.5E,
                                                            horizontal velocity only)
     df_down = -(f_down/c) * d/dt |r_s - r_g|               (C-band, satellite->Perth GES)
     df_sat + df_AFC: satellite translation-oscillator offset + Perth enhanced AFC; NOT modelled from first
                       principles; supplied as the ATSB (June 2014, Table 4) time series.
"""
import numpy as np

C = 299792458.0
F_UP = 1646.6525e6      # Hz, L-band AES transmit (Ashton et al. 2015)
F_DOWN = 3615.1525e6    # Hz, C-band satellite->GES
WGS_A = 6378137.0
WGS_F = 1 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)
OMEGA_E = 7.2921150e-5  # rad/s

# Ground stations (approximate; uncertainty ~100 m is irrelevant at BTO resolution)
PERTH_GES = (-31.8023, 115.8888, 22.0)
KLIA_GATE_C1 = (2.7464, 101.7112, 30.0)   # approx gate position used for pre-takeoff calibration


def geodetic_to_ecef(lat, lon, h=0.0):
    lat = np.radians(lat); lon = np.radians(lon)
    n = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
    x = (n + h) * np.cos(lat) * np.cos(lon)
    y = (n + h) * np.cos(lat) * np.sin(lon)
    z = (n * (1 - WGS_E2) + h) * np.sin(lat)
    return np.stack([x, y, z], axis=-1)


def ecef_to_geodetic(r):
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
    """ECEF position and ECEF (Earth-fixed) velocity from track (deg true), ground speed, vertical speed (m/s)."""
    r = geodetic_to_ecef(lat, lon, h)
    e, n, u = enu_basis(np.asarray(lat, float), np.asarray(lon, float))
    tr = np.radians(track_deg)
    v = (np.asarray(gs)[..., None] * (np.sin(tr)[..., None] * e + np.cos(tr)[..., None] * n)
         + np.asarray(vs)[..., None] * u)
    vh = np.asarray(gs)[..., None] * (np.sin(tr)[..., None] * e + np.cos(tr)[..., None] * n)
    return r, v, vh


class Ephemeris:
    """Tabulated ECEF ephemeris with cubic Hermite interpolation (positions + velocities)."""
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
        return ((2*s**3 - 3*s**2 + 1) * p0 + (s**3 - 2*s**2 + s) * v0
                + (-2*s**3 + 3*s**2) * p1 + (s**3 - s**2) * v1)

    def vel(self, t):
        t = np.asarray(t, float); i, h, s = self._seg(t)
        p0, p1, v0, v1 = self.p[i], self.p[i + 1], self.v[i] * h[..., None], self.v[i + 1] * h[..., None]
        return ((6*s**2 - 6*s) * p0 + (3*s**2 - 4*s + 1) * v0 + (-6*s**2 + 6*s) * p1 + (3*s**2 - 2*s) * v1) / h[..., None]


SAT_NOMINAL = None  # set lazily


def sat_nominal():
    global SAT_NOMINAL
    if SAT_NOMINAL is None:
        SAT_NOMINAL = geodetic_to_ecef(0.0, 64.5, 35786e3)
    return SAT_NOMINAL


def bto_model(t, r_a, eph, bias, ges=PERTH_GES):
    rs = eph.pos(t); rg = geodetic_to_ecef(*ges)
    return 2.0 / C * (np.linalg.norm(rs - r_a, axis=-1) + np.linalg.norm(rs - rg, axis=-1)) * 1e6 + bias


def bfo_up_and_comp(t, r_a, v_a, vh_a, eph):
    """Uplink Doppler + AES compensation (Hz). r_a, v_a ECEF; v_a includes vertical speed; vh_a horizontal only."""
    rs = eph.pos(t); vs = eph.vel(t)
    d = rs - r_a; rng = np.linalg.norm(d, axis=-1)
    rdot = np.sum(d * (vs - v_a), axis=-1) / rng
    df_up = -F_UP / C * rdot
    dn = sat_nominal() - r_a; un = dn / np.linalg.norm(dn, axis=-1)[..., None]
    df_comp = -F_UP / C * np.sum(vh_a * un, axis=-1)  # AES removes the (nominal) Doppler of its own horizontal motion
    return df_up + df_comp


def range_rate_ges(t, eph, ges=PERTH_GES):
    rs = eph.pos(t); vs = eph.vel(t); rg = geodetic_to_ecef(*ges)
    d = rs - rg
    return np.sum(d * vs, axis=-1) / np.linalg.norm(d, axis=-1)
