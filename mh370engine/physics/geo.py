"""Geodesy and time helpers shared by the engine (NumPy and Numba versions).

Conventions follow mh370engine/api.py: time in seconds since 2014-03-07T00:00:00Z, angles in degrees,
lengths in metres. Horizontal kinematics use a sphere of radius R_E (mean Earth radius); satellite geometry
(BTO/BFO, VIIRS line of sight) uses the WGS-84 ellipsoid. The spherical approximation for flight kinematics
introduces distance errors of up to ~0.3 % (sphere vs. ellipsoid), i.e. ~1 km per 300 km flown along a meridian.
That is below the wind-field uncertainty and is the same approximation used by src/flight.py and E02/E05.
"""
from __future__ import annotations
import math
import numpy as np
import numba as nb

R_E = 6371008.8                  # mean Earth radius (m), IUGG
G0 = 9.80665                     # standard gravity (m/s^2)
KT = 0.514444                    # m/s per knot
NM = 1852.0                      # m per nautical mile
FT = 0.3048                      # m per foot
FPM = FT / 60.0                  # m/s per ft/min
WGS_A = 6378137.0
WGS_F = 1 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)

T_REF = np.datetime64('2014-03-07T00:00:00')


def utc(s: str) -> float:
    """'2014-03-07T18:22:12Z' or '2014-03-07 18:22:12.5' -> seconds since 2014-03-07T00:00:00Z."""
    s = s.strip().replace(' ', 'T').rstrip('Z')
    return float((np.datetime64(s, 'ms') - T_REF) / np.timedelta64(1, 'ms')) / 1000.0


def hms(h, m, s, day=7):
    """Clock time on 7 or 8 March 2014 -> seconds since 2014-03-07Z."""
    return (day - 7) * 86400.0 + h * 3600.0 + m * 60.0 + s


def fmt_time(t: float) -> str:
    """seconds since 2014-03-07Z -> 'HH:MM:SS.s' (with '+1d' prefix on 8 March)."""
    d = int(t // 86400); r = t - 86400 * d
    s = f"{int(r // 3600):02d}:{int(r % 3600 // 60):02d}:{r % 60:04.1f}"
    return ('+1d ' if d else '') + s


# ---------------------------------------------------------------- sphere (NumPy)
def gc_dest(lat, lon, brg, dist):
    """Destination after `dist` m along initial bearing `brg` (deg) on the sphere."""
    p1, l1, b = np.radians(lat), np.radians(lon), np.radians(brg)
    d = np.asarray(dist, float) / R_E
    p2 = np.arcsin(np.sin(p1) * np.cos(d) + np.cos(p1) * np.sin(d) * np.cos(b))
    l2 = l1 + np.arctan2(np.sin(b) * np.sin(d) * np.cos(p1), np.cos(d) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), (np.degrees(l2) + 540.0) % 360.0 - 180.0


def gc_bearing(lat, lon, lat2, lon2):
    p1, p2 = np.radians(lat), np.radians(lat2); dl = np.radians(np.asarray(lon2) - lon)
    return np.degrees(np.arctan2(np.sin(dl) * np.cos(p2),
                                 np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl))) % 360.0


def gc_dist(lat, lon, lat2, lon2):
    p1, p2 = np.radians(lat), np.radians(lat2)
    dp = p2 - p1; dl = np.radians(np.asarray(lon2) - lon)
    a = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_E * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def local_xy_km(lat, lon, lat0, lon0):
    """Azimuthal-equidistant-like local offsets (east, north) in km of (lat, lon) from (lat0, lon0).
    Exact distance and bearing (sphere); used for small-offset likelihoods (radar, pixel)."""
    d = gc_dist(lat0, lon0, lat, lon) / 1000.0
    b = np.radians(gc_bearing(lat0, lon0, lat, lon))
    return d * np.sin(b), d * np.cos(b)


# ---------------------------------------------------------------- ellipsoid (NumPy)
def geodetic_to_ecef(lat, lon, h=0.0):
    lat = np.radians(lat); lon = np.radians(lon)
    n = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
    x = (n + h) * np.cos(lat) * np.cos(lon)
    y = (n + h) * np.cos(lat) * np.sin(lon)
    z = (n * (1 - WGS_E2) + h) * np.sin(lat)
    return np.stack(np.broadcast_arrays(x, y, z), axis=-1)


def ecef_to_geodetic(r):
    x, y, z = r[..., 0], r[..., 1], r[..., 2]
    lon = np.arctan2(y, x); p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - WGS_E2))
    for _ in range(8):
        n = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1 - WGS_E2 * n / (n + h)))
    n = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
    h = p / np.cos(lat) - n
    return np.degrees(lat), np.degrees(lon), h


def enu_basis(lat, lon):
    lat = np.radians(lat); lon = np.radians(lon)
    e = np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)], -1)
    n = np.stack([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)], -1)
    u = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)
    return e, n, u


def geometric_from_geopotential(z_geopot):
    """ERA5 geopotential (m^2/s^2) -> geometric height above mean sea level (m), spherical Earth."""
    H = np.asarray(z_geopot) / G0
    return R_E * H / (R_E - H)


# ---------------------------------------------------------------- sphere (Numba, scalar)
@nb.njit(cache=True, fastmath=True, inline='always')
def nb_gc_step(lat, lon, trk_deg, dist):
    """Move dist (m) along initial true track trk (deg) from (lat, lon) (deg). Returns (lat2, lon2) deg."""
    p1 = math.radians(lat); l1 = math.radians(lon); b = math.radians(trk_deg); d = dist / R_E
    sp1 = math.sin(p1); cp1 = math.cos(p1); sd = math.sin(d); cd = math.cos(d)
    sp2 = sp1 * cd + cp1 * sd * math.cos(b)
    if sp2 > 1.0: sp2 = 1.0
    if sp2 < -1.0: sp2 = -1.0
    p2 = math.asin(sp2)
    l2 = l1 + math.atan2(math.sin(b) * sd * cp1, cd - sp1 * sp2)
    lon2 = math.degrees(l2)
    if lon2 > 180.0: lon2 -= 360.0
    if lon2 < -180.0: lon2 += 360.0
    return math.degrees(p2), lon2


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_bearing(lat, lon, lat2, lon2):
    p1 = math.radians(lat); p2 = math.radians(lat2); dl = math.radians(lon2 - lon)
    b = math.degrees(math.atan2(math.sin(dl) * math.cos(p2),
                                math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl)))
    return b % 360.0


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_dist(lat, lon, lat2, lon2):
    p1 = math.radians(lat); p2 = math.radians(lat2)
    a = math.sin(0.5 * (p2 - p1)) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(0.5 * math.radians(lon2 - lon)) ** 2
    if a > 1.0: a = 1.0
    return 2.0 * R_E * math.asin(math.sqrt(a))


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_wrap180(a):
    return (a + 540.0) % 360.0 - 180.0
