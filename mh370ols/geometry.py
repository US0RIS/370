"""OLS scan geometry, ephemeris handling, forward/inverse geolocation and parallax.

Scan model: NGDC / Unidata `DMSPiosp.OLSSensorModel` (E. R. Davis 1994), as published in the Unidata
netCDF-Java source (thredds/cdm/.../iosp/dmsp/DMSPiosp.java):

    angle(s) = 1.00967 * cos(s / Ntot * 2.66874 + B) - scannerOffset      [rad, positive = port/left of heading]

with Ntot = 1464.436 (smooth) or 7322.179 (fine), s the 0-based sample index, and B = 0.23686 (LS/TS for F16+;
0.23591 for TS on F11-F15) or 0.23665 (fine).  Nadir (angle 0) is at s ~= 732 (smooth).  The line of sight is
the satellite->tangent-plane point at alt*tan(angle) along the scan line, scan line = up x heading (assumed
perpendicular to the heading, as in the NGDC code).

Differences from the Unidata implementation (documented in FORMATS.md):
  * returns geodetic latitude (Unidata returns geocentric latitude, labelled geodetic);
  * WGS-84 ellipsoid (a = 6378.137 km) instead of a = 6378.14 km (difference < 3 m);
  * vectorised; the inverse (ground/airborne point -> scan time, sample) is added.
"""
from __future__ import annotations

import numpy as np

A_KM = 6378.137
F = 1 / 298.257223563
B_KM = A_KM * (1 - F)
E2 = F * (2 - F)
OMEGA_E = 7.2921150e-5  # rad/s

PEAK = 1.00967
M_CONST = 2.66874
NTOT = {"LS": 1464.436, "TS": 1464.436, "LF": 7322.179, "TF": 7322.179}
NSAMP = {"LS": 1465, "TS": 1465, "LF": 7322, "TF": 7322}
B_CONST = {0: {"LS": 0.23686, "TS": 0.23591, "LF": 0.23665, "TF": 0.23665},   # F11-F15
           1: {"LS": 0.23686, "TS": 0.23686, "LF": 0.23665, "TF": 0.23665}}   # F16-F20


def _grp(sat):
    return 0 if int(sat) <= 15 else 1


def scan_angle(sample, dtype="TS", sat=16, scanner_offset=0.0):
    """Scan angle [rad] (positive to the left of the heading) for 0-based sample index (float ok)."""
    s = np.asarray(sample, dtype=float)
    return PEAK * np.cos(s / NTOT[dtype] * M_CONST + B_CONST[_grp(sat)][dtype]) - scanner_offset


def sample_from_angle(angle, dtype="TS", sat=16, scanner_offset=0.0):
    """Inverse of scan_angle (0-based, float). NaN outside the scan."""
    c = (np.asarray(angle, float) + scanner_offset) / PEAK
    with np.errstate(invalid="ignore"):
        return (np.arccos(c) - B_CONST[_grp(sat)][dtype]) * NTOT[dtype] / M_CONST


# ----------------------------------------------------------------------------------------- ellipsoid helpers
def geodetic_to_ecef(lat, lon, h_km=0.0):
    la, lo = np.radians(lat), np.radians(lon)
    N = A_KM / np.sqrt(1 - E2 * np.sin(la) ** 2)
    x = (N + h_km) * np.cos(la) * np.cos(lo)
    y = (N + h_km) * np.cos(la) * np.sin(lo)
    z = (N * (1 - E2) + h_km) * np.sin(la)
    return np.stack(np.broadcast_arrays(x, y, z), -1)


def ecef_to_geodetic(p):
    p = np.asarray(p, float)
    x, y, z = p[..., 0], p[..., 1], p[..., 2]
    lon = np.degrees(np.arctan2(y, x))
    r = np.hypot(x, y)
    lat = np.arctan2(z, r * (1 - E2))
    for _ in range(5):
        N = A_KM / np.sqrt(1 - E2 * np.sin(lat) ** 2)
        h = r / np.cos(lat) - N
        lat = np.arctan2(z, r * (1 - E2 * N / (N + h)))
    N = A_KM / np.sqrt(1 - E2 * np.sin(lat) ** 2)
    h = r / np.cos(lat) - N
    return np.degrees(lat), (lon + 180) % 360 - 180, h


def geocentric_to_geodetic_lat(latc):
    return np.degrees(np.arctan(np.tan(np.radians(latc)) / (1 - E2)))


def up_vector(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def ray_ellipsoid(P, d, h_km=0.0):
    """Nearest intersection of rays P + t d with the ellipsoid raised by h_km (approximate: a+h, b+h)."""
    a, b = A_KM + h_km, B_KM + h_km
    P = np.asarray(P, float); d = np.asarray(d, float)
    qa = (d[..., 0] ** 2 + d[..., 1] ** 2) / a ** 2 + d[..., 2] ** 2 / b ** 2
    qb = 2 * ((P[..., 0] * d[..., 0] + P[..., 1] * d[..., 1]) / a ** 2 + P[..., 2] * d[..., 2] / b ** 2)
    qc = (P[..., 0] ** 2 + P[..., 1] ** 2) / a ** 2 + P[..., 2] ** 2 / b ** 2 - 1
    disc = qb ** 2 - 4 * qa * qc
    with np.errstate(invalid="ignore"):
        t = (-qb - np.sqrt(disc)) / (2 * qa)
    t = np.where(disc >= 0, t, np.nan)
    return P + t[..., None] * d


def gcd_km(lat1, lon1, lat2, lon2):
    a, b, c, d = map(np.radians, (lat1, lon1, lat2, lon2))
    return 6371.0 * np.arccos(np.clip(np.sin(a) * np.sin(c) + np.cos(a) * np.cos(c) * np.cos(b - d), -1, 1))


# ----------------------------------------------------------------------------------------- ephemeris
class Ephemeris:
    """Sub-satellite ephemeris, Earth-fixed. t: POSIX seconds (float64). lat geodetic deg, lon deg, alt km."""

    def __init__(self, t, lat, lon, alt_km, source=""):
        o = np.argsort(t)
        self.t = np.asarray(t, float)[o]
        self.lat = np.asarray(lat, float)[o]
        self.lon = np.asarray(lon, float)[o]
        self.alt = np.asarray(alt_km, float)[o]
        self.source = source
        self.P = geodetic_to_ecef(self.lat, self.lon, self.alt)          # satellite position (ECEF km)
        self.G = geodetic_to_ecef(self.lat, self.lon, 0.0)               # sub-satellite ground point
        self.V = np.gradient(self.P, self.t, axis=0)                      # ECEF velocity
        self.VG = np.gradient(self.G, self.t, axis=0)

    @classmethod
    def from_ssj_cdf(cls, path, t0=None, t1=None):
        import cdflib
        c = cdflib.CDF(path)
        t = (np.array(cdflib.cdfepoch.to_datetime(c.varget("Epoch")), dtype="datetime64[ms]")
             - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")
        latc = c.varget("SC_GEOCENTRIC_LAT"); lon = c.varget("SC_GEOCENTRIC_LON"); R = c.varget("SC_GEOCENTRIC_R")
        # convert geocentric (lat, lon, R) -> ECEF -> geodetic
        la, lo = np.radians(latc), np.radians(lon)
        P = np.stack([R * np.cos(la) * np.cos(lo), R * np.cos(la) * np.sin(lo), R * np.sin(la)], -1)
        lat, lon2, h = ecef_to_geodetic(P)
        m = np.ones(len(t), bool)
        if t0 is not None: m &= t >= t0
        if t1 is not None: m &= t <= t1
        return cls(t[m], lat[m], lon2[m], h[m], source=f"SPDF SSJ CDF {path}")

    @classmethod
    def from_ssusi(cls, paths, t0=None, t1=None):
        """SPDF DMSP SSUSI SDR-disk netCDF files (F16-F19; used by workstream B, E15 run_ols16.py):
        DMSP_COORDS_TIME (s of the day named in the file's start stamp), DMSP_LATITUDE/LONGITUDE (deg, taken as
        geodetic), DMSP_ALTITUDE (km)."""
        import calendar, datetime as dt, re, h5py
        T, LA, LO, AL = [], [], [], []
        for p in paths:
            m = re.search(r"_(\d{4})(\d{3})T", p)
            day = dt.date(int(m.group(1)), 1, 1) + dt.timedelta(days=int(m.group(2)) - 1)
            base = calendar.timegm(day.timetuple())
            with h5py.File(p, "r") as f:
                T.append(base + f["DMSP_COORDS_TIME"][:].ravel()); LA.append(f["DMSP_LATITUDE"][:].ravel())
                LO.append(f["DMSP_LONGITUDE"][:].ravel()); AL.append(f["DMSP_ALTITUDE"][:].ravel())
        t = np.concatenate(T); la = np.concatenate(LA); lo = np.concatenate(LO); al = np.concatenate(AL)
        t, i = np.unique(t, return_index=True)
        m = np.ones(len(t), bool)
        if t0 is not None: m &= t >= t0
        if t1 is not None: m &= t <= t1
        return cls(t[m], la[i][m], ((lo[i][m] + 180) % 360) - 180, al[i][m], source="SPDF SSUSI SDR-disk")

    @classmethod
    def from_csu_fcdr(cls, paths, t0=None, t1=None):
        """CSU SSM/I-SSMIS FCDR V02 (NOAA CDR, s3://noaa-cdr-microwave-imager-brit-temp-csu-pds), F15-F18:
        scan_time_lores, spacecraft_lat/lon/alt_lores (as used by E14 f15_ephemeris_ssmi.py). Same spacecraft as
        the OLS, so this is a second ephemeris and timing source independent of SPDF SSJ."""
        import netCDF4 as N
        T, LA, LO, AL = [], [], [], []
        for p in paths:
            d = N.Dataset(p)
            tv = d["scan_time_lores"]
            tt = N.num2date(tv[:], tv.units, only_use_cftime_datetimes=False)
            T.append((np.array(tt, dtype="datetime64[ms]") - np.datetime64("1970-01-01")) / np.timedelta64(1, "s"))
            LA.append(np.asarray(d["spacecraft_lat_lores"][:], float)); LO.append(np.asarray(d["spacecraft_lon_lores"][:], float))
            AL.append(np.asarray(d["spacecraft_alt_lores"][:], float))
        t = np.concatenate(T); t, i = np.unique(t, return_index=True)
        la = np.concatenate(LA)[i]; lo = ((np.concatenate(LO)[i] + 180) % 360) - 180; al = np.concatenate(AL)[i]
        m = np.ones(len(t), bool)
        if t0 is not None: m &= t >= t0
        if t1 is not None: m &= t <= t1
        return cls(t[m], la[m], lo[m], al[m], source="CSU SSM/I-SSMIS FCDR V02 spacecraft position")

    @classmethod
    def from_npz_2014(cls, path):
        """E14 cache format data/cache/e14/f15_eph_20140307.npz (t = s since 2014-03-07 00:00, lat, lon, alt km)."""
        z = np.load(path)
        t0 = (np.datetime64("2014-03-07T00:00") - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")
        return cls(t0 + z["t"], z["lat"], z["lon"], z["alt"], source=f"E14 SSM/I-derived ephemeris {path}")

    @classmethod
    def from_tle(cls, line1, line2, t0, t1, step=1.0):
        from sgp4.api import Satrec, jday
        sat = Satrec.twoline2rv(line1, line2)
        t = np.arange(t0, t1 + step, step)
        dt = (t / 86400.0) + 2440587.5
        jd = np.floor(dt - 0.5) + 0.5; fr = dt - jd
        e, r, v = sat.sgp4_array(jd, fr)
        # TEME -> ECEF by GMST rotation (polar motion ignored; < 20 m)
        T = (jd + fr - 2451545.0) / 36525.0
        gmst = np.radians((280.46061837 + 360.98564736629 * (jd + fr - 2451545.0) + 0.000387933 * T ** 2) % 360)
        x = r[:, 0] * np.cos(gmst) + r[:, 1] * np.sin(gmst)
        y = -r[:, 0] * np.sin(gmst) + r[:, 1] * np.cos(gmst)
        lat, lon, h = ecef_to_geodetic(np.stack([x, y, r[:, 2]], -1))
        return cls(t, lat, lon, h, source="TLE/SGP4")

    def at(self, t):
        t = np.asarray(t, float)
        P = np.stack([np.interp(t, self.t, self.P[:, k]) for k in range(3)], -1)
        V = np.stack([np.interp(t, self.t, self.V[:, k]) for k in range(3)], -1)
        return P, V

    def heading_west_of_north(self, t):
        """Ground-track heading, degrees west of north (NGDC convention)."""
        P, V = self.at(t)
        lat, lon, _ = ecef_to_geodetic(P)
        n = up_vector(lat, lon)
        north = np.stack([-np.sin(np.radians(lat)) * np.cos(np.radians(lon)),
                          -np.sin(np.radians(lat)) * np.sin(np.radians(lon)), np.cos(np.radians(lat))], -1)
        west = np.cross(n, north)
        vt = V - (V * n).sum(-1, keepdims=True) * n
        return np.degrees(np.arctan2((vt * west).sum(-1), (vt * north).sum(-1)))

    def subsat(self, t):
        P, _ = self.at(t)
        lat, lon, h = ecef_to_geodetic(P)
        return lat, lon, h


# ----------------------------------------------------------------------------------------- forward geolocation
def scan_frame(sat_lat, sat_lon, heading_won):
    """Unit vectors (up, heading, left) at the sub-satellite point. heading in degrees west of north."""
    n = up_vector(sat_lat, sat_lon)
    la, lo = np.radians(sat_lat), np.radians(sat_lon)
    north = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], -1)
    west = np.cross(n, north)
    hd = np.radians(heading_won)[..., None]
    h = np.sin(hd) * west + np.cos(hd) * north
    left = np.cross(n, h)
    return n, h, left


def geolocate_scans(sat_lat, sat_lon, sat_alt, heading_won, samples=None, dtype="TS", sat=16,
                    scanner_offset=0.0, h_km=0.0):
    """Geodetic lat/lon of every (scan, sample). Inputs per scan (1-D, geodetic deg / km / deg west of north).
    Returns lat, lon arrays (nscan, nsamp)."""
    sat_lat = np.atleast_1d(np.asarray(sat_lat, float)); sat_lon = np.atleast_1d(np.asarray(sat_lon, float))
    sat_alt = np.atleast_1d(np.asarray(sat_alt, float)); hdg = np.atleast_1d(np.asarray(heading_won, float))
    if samples is None:
        samples = np.arange(NSAMP[dtype])
    so = np.broadcast_to(np.asarray(scanner_offset, float), sat_lat.shape)
    ang = scan_angle(samples[None, :], dtype, sat, so[:, None])                    # (nscan, nsamp)
    n, h, left = scan_frame(sat_lat, sat_lon, hdg)
    G = geodetic_to_ecef(sat_lat, sat_lon, 0.0)
    P = G + n * sat_alt[:, None]
    d = (-n[:, None, :] + np.tan(ang)[..., None] * left[:, None, :])
    X = ray_ellipsoid(np.broadcast_to(P[:, None, :], d.shape), d, h_km)
    lat, lon, _ = ecef_to_geodetic(X)
    return lat, lon


# ----------------------------------------------------------------------------------------- inverse geometry
def scan_time_of_points(eph: Ephemeris, P_target, t_guess=None, iters=4):
    """Time at which the OLS scan plane (perpendicular to the ground track through the satellite) contains the
    ECEF point(s) P_target (km). Uses nearest-track initialisation + Newton on f(t) = (X - G(t)) . VG(t).
    Also returns the scan angle (rad, + left) and the off-nadir ground distance (km)."""
    P_target = np.atleast_2d(np.asarray(P_target, float))
    if t_guess is None:
        from scipy.spatial import cKDTree
        tree = cKDTree(eph.G)
        _, i = tree.query(P_target)
        t = eph.t[i].astype(float)
    else:
        t = np.broadcast_to(np.asarray(t_guess, float), P_target.shape[:1]).copy()
    for _ in range(iters):
        G = np.stack([np.interp(t, eph.t, eph.G[:, k]) for k in range(3)], -1)
        VG = np.stack([np.interp(t, eph.t, eph.VG[:, k]) for k in range(3)], -1)
        f = ((P_target - G) * VG).sum(-1)
        fp = -(VG * VG).sum(-1)
        t = t - f / fp
    Ps, V = eph.at(t)
    lat, lon, alt = ecef_to_geodetic(Ps)
    hdg = eph.heading_west_of_north(t)
    n, h, left = scan_frame(lat, lon, hdg)
    G = geodetic_to_ecef(lat, lon, 0.0)
    Psat = G + n * alt[:, None]
    los = P_target - Psat
    # angle from nadir measured in the (n, left) plane
    ang = np.arctan2((los * left).sum(-1), -(los * n).sum(-1))
    inside = (t >= eph.t[0]) & (t <= eph.t[-1])
    return np.where(inside, t, np.nan), ang, Psat


def apparent_ground_point(Psat, P_air):
    """Extend satellite->aircraft line of sight to the ellipsoid surface: the sea-level position at which a
    sensor that assumes surface targets places the airborne object (full parallax)."""
    d = P_air - Psat
    X = ray_ellipsoid(Psat, d, 0.0)
    return ecef_to_geodetic(X)[:2]


def view_zenith_deg(Psat, lat, lon):
    X = geodetic_to_ecef(lat, lon, 0.0)
    n = up_vector(lat, lon)
    d = Psat - X
    return np.degrees(np.arccos((d * n).sum(-1) / np.linalg.norm(d, axis=-1)))
