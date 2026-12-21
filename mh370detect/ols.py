"""DMSP OLS helpers: spacecraft ephemeris (SSUSI SDR-disk 2013-2017, SSJ CDF up to 2014), cross-track scan-time
solver, line-of-sight apparent position, and a reader for EOG/World Bank 30" OLS orbit COGs.

E16 (NOAA F16/F17 OLS for 7-8 Mar 2014) can use `Ephemeris.from_ssj_cdf('data/cache/dmsp_eph/f16.cdf')`
(E13's SPDF SSJ files: geocentric lat/lon/radius, 1 s) + `scan_time()` to assign a scan time to every pixel and
`apparent()` for the parallax-shifted position of an aircraft / contrail at height h, then run
`mh370detect.detect.contrail_test` / `point_source` with the thresholds measured in E15.
"""
import re, calendar, datetime as dt
import numpy as np
from . import geo, fetch

SSUSI = 'https://spdf.gsfc.nasa.gov/pub/data/dmsp/dmsp{sat}/ssusi/data/sdr-disk/{y}/{doy:03d}/'


def dn2k(dn):
    """OLS 8-bit TIR DN -> K, linear over 190-310 K (verified sign on EOG files: warm sea ~ DN 210-238)."""
    return 190.0 + np.asarray(dn, float) * 120.0 / 255.0


class Ephemeris:
    def __init__(self, t, xyz):
        o = np.argsort(t)
        t, idx = np.unique(np.asarray(t)[o], return_index=True)
        self.t = t
        self.xyz = np.asarray(xyz)[o][idx]

    @classmethod
    def from_ssusi(cls, sat, date):
        """sat 'f16'|'f17'|'f18'; date 'YYYY-MM-DD'. Downloads SPDF SSUSI SDR-disk files of the day and neighbours."""
        import h5py
        d0 = dt.date.fromisoformat(date)
        T, X = [], []
        for dd in (d0 - dt.timedelta(days=1), d0, d0 + dt.timedelta(days=1)):
            url = SSUSI.format(sat=sat, y=dd.year, doy=dd.timetuple().tm_yday)
            try:
                html = fetch._get(url).decode()
            except Exception:
                continue
            names = sorted(set(re.findall(rf'(dmsp{sat}_ssusi_sdr-disk_[^"]+?\.nc)', html)))
            if dd != d0:
                names = names[-1:] if dd < d0 else names[:1]
            for nm in names:
                p = fetch.download(url + nm, fetch.CACHE / 'ssusi' / nm)
                with h5py.File(p) as f:
                    base = calendar.timegm(dd.timetuple())
                    T.append(base + f['DMSP_COORDS_TIME'][:].ravel())
                    X.append(geo.lla2ecef(f['DMSP_LATITUDE'][:].ravel(), f['DMSP_LONGITUDE'][:].ravel(),
                                          f['DMSP_ALTITUDE'][:].ravel() * 1000))
        return cls(np.concatenate(T), np.concatenate(X))

    @classmethod
    def from_ssj_cdf(cls, path):
        """SPDF SSJ precipitating-electrons-ions CDF: SC_GEOCENTRIC_LAT/LON/R (km), 1 s."""
        import cdflib
        c = cdflib.CDF(str(path))
        t = np.array(cdflib.cdfepoch.to_datetime(c.varget('Epoch')), dtype='datetime64[ms]').astype('int64') / 1000.0
        la = np.radians(c.varget('SC_GEOCENTRIC_LAT')); lo = np.radians(c.varget('SC_GEOCENTRIC_LON'))
        r = c.varget('SC_GEOCENTRIC_R') * 1000
        xyz = np.stack([r * np.cos(la) * np.cos(lo), r * np.cos(la) * np.sin(lo), r * np.sin(la)], -1)
        ok = np.isfinite(xyz).all(1)
        return cls(t[ok], xyz[ok])

    def pos(self, t):
        return np.array([np.interp(t, self.t, self.xyz[:, k]) for k in range(3)])

    def vel(self, t):
        return self.pos(t + 0.5) - self.pos(t - 0.5)

    def sub(self, t):
        la, lo, _ = geo.ecef2lla(self.pos(t)); return float(la), float(lo)

    def covered(self, t, pad=5):
        return self.t[0] + pad < t < self.t[-1] - pad

    def scan_time(self, la, lo, t0):
        """Time at which ground point (la, lo) lies in the cross-track scan plane (perpendicular to the velocity)."""
        P = geo.lla2ecef(la, lo)
        t = t0
        for _ in range(10):
            S = self.pos(t); v = self.vel(t)
            Sg = S / np.linalg.norm(S) * np.linalg.norm(P)
            vg = np.linalg.norm(v) * np.linalg.norm(P) / np.linalg.norm(S)
            dtt = np.dot(P - Sg, v / np.linalg.norm(v)) / vg
            t += dtt
            if abs(dtt) < 0.02:
                break
        return float(t)

    def apparent(self, t, lat, lon, h_m):
        """Ellipsoid-mapped (apparent) position of an object at height h_m seen at time t."""
        la, lo = geo.apparent_ground_point(self.pos(t), lat, lon, h_m)
        return float(la), float(lo)

    def view_zenith(self, t, la, lo):
        G = geo.lla2ecef(la, lo); S = self.pos(t)
        u = G / np.linalg.norm(G); w = (S - G) / np.linalg.norm(S - G)
        return float(np.degrees(np.arccos(np.clip(np.dot(u, w), -1, 1))))


class EOGOrbit:
    """EOG / World Bank 30" OLS orbit (s3://globalnightlight/F1xYYYY/F1xYYYYMMDDhhmm.night.OIS.{tir,vis,samples}.co.tif)."""

    def __init__(self, sat, date, hhmm, layers=('tir', 'vis', 'samples')):
        import rasterio
        y, m, d = date.split('-')
        self.stem = f'{sat.upper()}{y}/{sat.upper()}{y}{m}{d}{hhmm}.night.OIS'
        self.ds = {L: rasterio.open(f'/vsicurl/https://globalnightlight.s3.amazonaws.com/{self.stem}.{L}.co.tif') for L in layers}
        self.tr = self.ds[layers[0]].transform
        self.t_start = calendar.timegm(dt.datetime.strptime(y + m + d + hhmm, '%Y%m%d%H%M').timetuple())

    def window(self, la, lo, half=42):
        from rasterio.windows import Window
        L0 = next(iter(self.ds.values()))
        col = int((lo - self.tr.c) / self.tr.a); row = int((la - self.tr.f) / self.tr.e)
        if row - half < 0 or col - half < 0 or row + half + 1 > L0.height or col + half + 1 > L0.width:
            return None
        w = Window(col - half, row - half, 2 * half + 1, 2 * half + 1)
        out = {L: ds.read(1, window=w) for L, ds in self.ds.items()}
        out['lat0'] = self.tr.f + (row - half + 0.5) * self.tr.e
        out['lon0'] = self.tr.c + (col - half + 0.5) * self.tr.a
        out['cell'] = abs(self.tr.a)
        return out


def grid_sampler(img, lat0, lon0, cell):
    """Nearest-cell sampler (lat[], lon[]) -> values for a north-up regular grid whose first cell centre is (lat0, lon0)."""
    def f(lats, lons):
        r = np.round((lat0 - np.atleast_1d(lats)) / cell).astype(int)
        c = np.round((np.atleast_1d(lons) - lon0) / cell).astype(int)
        ok = (r >= 0) & (c >= 0) & (r < img.shape[0]) & (c < img.shape[1])
        v = np.full(r.shape, np.nan); v[ok] = img[r[ok], c[ok]]
        return v
    return f
