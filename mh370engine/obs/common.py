"""Shared helpers for observation models: mode handling (api.ConstraintMode), state interpolation, geometry."""
from __future__ import annotations
import math
import numpy as np

from ..api import ConstraintMode, Observation, StateHistory

LOG2PI = math.log(2.0 * math.pi)
HARD, PROB, DIAG, OFF = ConstraintMode.HARD, ConstraintMode.PROB, ConstraintMode.DIAG, ConstraintMode.OFF


def mode_of(obs: Observation) -> ConstraintMode:
    m = obs.mode
    return m if isinstance(m, ConstraintMode) else ConstraintMode(str(m))


def n_of(hist: StateHistory) -> int:
    return int(np.asarray(hist.lat).shape[1])


def off_result(n: int):
    nan = np.full(n, np.nan)
    return np.zeros(n), {'residual': nan, 'predicted': nan, 'z': nan, 'mode': 'off'}


def finish(obs: Observation, ll: np.ndarray, z: np.ndarray, diag: dict):
    """Apply the constraint mode. ll: PROB log-likelihood (N,); z: standardised discrepancy (N,) used for HARD
    (accept if z <= obs.tol_sigma). NaN in ll/z (e.g. a particle not yet started) -> -inf for HARD/PROB."""
    m = mode_of(obs)
    ll = np.asarray(ll, float); z = np.asarray(z, float)
    diag['z'] = z
    diag['mode'] = m.value
    if m == HARD:
        out = np.where(np.isfinite(z) & (z <= obs.tol_sigma), 0.0, -np.inf)
    elif m == PROB:
        out = np.where(np.isnan(ll), -np.inf, ll)
    else:
        out = np.zeros_like(ll)
    return out, diag


def gauss_ll(r, s):
    r = np.asarray(r, float); s = np.asarray(s, float)
    return -0.5 * (r / s) ** 2 - np.log(s) - 0.5 * LOG2PI


def state_at(hist: StateHistory, t) -> dict:
    """Fields at time t, each (N,). Uses StateHistory.at (linear; circular for hdg/trk). Outside the grid -> NaN."""
    t = float(t)
    tt = np.asarray(hist.t, float)
    if t < tt[0] - 1e-6 or t > tt[-1] + 1e-6 or tt.size < 2:
        n = n_of(hist)
        nan = np.full(n, np.nan)
        return {k: nan for k in ('lat', 'lon', 'alt', 'tas', 'gs', 'vs', 'bank', 'mass', 'fuel', 'hdg', 'trk')}
    d = hist.at(t)
    return {k: v[0] for k, v in d.items()}


def nuisance(params, key, n, default=0.0):
    """Per-particle nuisance value from params.nuisance (scalar or (N,)), else default."""
    v = (getattr(params, 'nuisance', None) or {}).get(key, default) if params is not None else default
    return np.broadcast_to(np.asarray(v, float), (n,))


_ATM = None


def atmosphere():
    global _ATM
    if _ATM is None:
        from ..physics.atmosphere import Atmosphere
        _ATM = Atmosphere.load()
    return _ATM


def geometric_height(t, alt, lat, lon, alt_model='era5'):
    """Geometric height above the ellipsoid (m) for a pressure altitude (m).
    'era5': ERA5 geopotential at that pressure (ISA outside the cube); below 500 m the pressure altitude is used.
    'pressure': pressure altitude used as geometric height (as in E01/E05).
    The geoid undulation (MSL vs ellipsoid, |N| < ~110 m in this region) is ignored: < 1 us in BTO."""
    alt = np.asarray(alt, float)
    if alt_model == 'pressure':
        return alt
    ok = np.isfinite(alt) & np.isfinite(lat) & np.isfinite(lon)
    h = np.array(alt, float, copy=True)
    if np.any(ok):
        g = atmosphere().geometric_altitude(t, np.where(ok, alt, 0.0), np.where(ok, lat, 0.0), np.where(ok, lon, 0.0))
        h = np.where(ok & (alt > 500.0), g, alt)
    return h


def local_en_km(lat, lon, lat0, lon0):
    """Local east/north offsets (km) of (lat, lon) from (lat0, lon0) on the sphere (small-offset approximation,
    adequate below ~50 km)."""
    R = 6371.0088
    dlat = np.radians(np.asarray(lat, float) - lat0)
    dlon = np.radians((np.asarray(lon, float) - lon0 + 540.0) % 360.0 - 180.0)
    return R * dlon * np.cos(np.radians(0.5 * (np.asarray(lat, float) + lat0))), R * dlat


def maha2(de, dn, cov):
    """Squared Mahalanobis distance of (de, dn) (N,) under 2x2 covariances cov (N,2,2) or (2,2)."""
    cov = np.asarray(cov, float)
    a, b, d = cov[..., 0, 0], cov[..., 0, 1], cov[..., 1, 1]
    det = a * d - b * b
    return (d * de * de - 2 * b * de * dn + a * dn * dn) / det, det


def cov_axes(sig_along, sig_cross, axis_deg):
    """2x2 covariance in (east, north) for an ellipse with sigma `sig_along` along bearing axis_deg."""
    th = np.radians(np.asarray(axis_deg, float))
    ux, uy = np.sin(th), np.cos(th)          # along unit vector (east, north)
    vx, vy = uy, -ux                         # cross
    sa2 = np.asarray(sig_along, float) ** 2; sc2 = np.asarray(sig_cross, float) ** 2
    c = np.empty(np.broadcast(th, sa2, sc2).shape + (2, 2))
    c[..., 0, 0] = sa2 * ux * ux + sc2 * vx * vx
    c[..., 0, 1] = sa2 * ux * uy + sc2 * vx * vy
    c[..., 1, 0] = c[..., 0, 1]
    c[..., 1, 1] = sa2 * uy * uy + sc2 * vy * vy
    return c
