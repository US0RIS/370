"""VIIRS IDPS SDR readers (DNB and I5) with per-pixel scan time and nearest-pixel lookup."""
import datetime as dt
import numpy as np
import h5py
from scipy.spatial import cKDTree
from .geo import lla2ecef

IET_UNIX = 378691200.0       # seconds between 1958-01-01 and 1970-01-01
SCAN_PERIOD = 1.7864         # s
EV_SWEEP = 0.56              # s, approximate duration of the earth-view sweep


def leap_seconds(unix_t):
    """TAI-UTC (IET counts leap seconds since 1958; verified: 37 s on 2024-11-01 from file attributes)."""
    if unix_t >= 1483228800:   # 2017-01-01
        return 37.0
    if unix_t >= 1435708800:   # 2015-07-01
        return 36.0
    if unix_t >= 1341100800:   # 2012-07-01
        return 35.0
    return 34.0


def iet2unix(iet):
    t = np.asarray(iet, float) / 1e6 - IET_UNIX
    return t - leap_seconds(float(np.nanmax(t)))


class SwathGeo:
    """Generic swath geolocation with a coarse KD-tree + local refinement."""

    def _build(self, lat, lon, step=4):
        self.lat, self.lon = lat, lon
        ok = np.isfinite(lat) & (lat > -91) & (lat < 91)
        self.valid_geo = ok
        rr, cc = np.mgrid[0:lat.shape[0]:step, 0:lat.shape[1]:step]
        m = ok[rr, cc]
        self._rc = np.stack([rr[m], cc[m]], -1)
        self._tree = cKDTree(lla2ecef(lat[rr[m], cc[m]], lon[rr[m], cc[m]]))
        self._step = step

    def nearest(self, la, lo):
        """(row, col, dist_km) of the pixel centre nearest to (la, lo)."""
        p = lla2ecef(la, lo)
        d, i = self._tree.query(p)
        r0, c0 = self._rc[i]
        s = self._step + 1
        r1, r2 = max(r0 - s, 0), min(r0 + s + 1, self.lat.shape[0])
        c1, c2 = max(c0 - s, 0), min(c0 + s + 1, self.lat.shape[1])
        sub = lla2ecef(self.lat[r1:r2, c1:c2], self.lon[r1:r2, c1:c2])
        dd = np.linalg.norm(sub - p, axis=-1)
        dd[~self.valid_geo[r1:r2, c1:c2]] = np.inf
        k = np.unravel_index(np.argmin(dd), dd.shape)
        return r1 + k[0], c1 + k[1], float(dd[k] / 1000)


class DNBGranule(SwathGeo):
    def __init__(self, sdr_path, geo_path):
        with h5py.File(geo_path) as g:
            G = g['All_Data/VIIRS-DNB-GEO_All']
            lat = G['Latitude'][:]; lon = G['Longitude'][:]
            self.vza = G['SatelliteZenithAngle'][:]; self.vaz = G['SatelliteAzimuthAngle'][:]
            self.sza = G['SolarZenithAngle'][:]; self.lza = G['LunarZenithAngle'][:]
            self.moon_illum = float(G['MoonIllumFraction'][0])
            self.midtime = iet2unix(G['MidTime'][:])
            self.scpos = G['SCPosition'][:].astype(float)
            self.scvel = G['SCVelocity'][:].astype(float)
        with h5py.File(sdr_path) as s:
            self.rad = s['All_Data/VIIRS-DNB-SDR_All/Radiance'][:]
            self.qf = s['All_Data/VIIRS-DNB-SDR_All/QF1_VIIRSDNBSDR'][:]
        self.rad = np.where((self.rad > -1) & (self.rad < 1e-3), self.rad, np.nan).astype(np.float32)  # W cm-2 sr-1
        self.rows_per_scan = lat.shape[0] // len(self.midtime)
        self._build(lat, lon)

    def pixel_time(self, row, col, use_sweep=False):
        t = self.midtime[min(row // self.rows_per_scan, len(self.midtime) - 1)]
        if use_sweep:
            t += (col - self.lat.shape[1] / 2) / self.lat.shape[1] * EV_SWEEP
        return float(t)

    def sat_pos(self, row):
        return self.scpos[min(row // self.rows_per_scan, len(self.scpos) - 1)]

    def pixel_area_km2(self, row, col):
        r = int(np.clip(row, 1, self.lat.shape[0] - 2)); c = int(np.clip(col, 1, self.lat.shape[1] - 2))
        from .geo import gc_dist_km
        dy = gc_dist_km(self.lat[r - 1, c], self.lon[r - 1, c], self.lat[r + 1, c], self.lon[r + 1, c]) / 2
        dx = gc_dist_km(self.lat[r, c - 1], self.lon[r, c - 1], self.lat[r, c + 1], self.lon[r, c + 1]) / 2
        return float(dx * dy), float(dx), float(dy)


class I5Granule(SwathGeo):
    def __init__(self, sdr_path, geo_path):
        with h5py.File(geo_path) as g:
            G = g['All_Data/VIIRS-IMG-GEO-TC_All']
            lat = G['Latitude'][:]; lon = G['Longitude'][:]
            self.vza = G['SatelliteZenithAngle'][:]
            self.midtime = iet2unix(G['MidTime'][:])
            self.scpos = G['SCPosition'][:].astype(float)
        with h5py.File(sdr_path) as s:
            S = s['All_Data/VIIRS-I5-SDR_All']
            raw = S['BrightnessTemperature'][:]
            fac = S['BrightnessTemperatureFactors'][:]
        bt = raw.astype(np.float32) * fac[0] + fac[1]
        bt[raw >= 65528] = np.nan
        self.bt = bt
        self.rows_per_scan = lat.shape[0] // len(self.midtime)
        self._build(lat, lon, step=8)

    def pixel_time(self, row, col):
        return float(self.midtime[min(row // self.rows_per_scan, len(self.midtime) - 1)])
