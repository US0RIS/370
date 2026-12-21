"""Vectorised ensemble flight propagation in ERA5 winds for MH370 path models.

Modes (autopilot lateral modes on a B777):
  LNAV : great-circle from start toward a fixed initial bearing (geodesic, spherical approx)
  CTT  : constant true track          CMT : constant magnetic track
  CTH  : constant true heading        CMH : constant magnetic heading
Speed: constant Mach (TAS from ERA5 temperature) at constant pressure altitude.
Time unit: seconds since 2014-03-07 00:00 UTC.
"""
import numpy as np, xarray as xr, datetime
from scipy.interpolate import RegularGridInterpolator

R_E = 6371008.8
KT = 0.514444
MODES = ['LNAV', 'CTT', 'CMT', 'CTH', 'CMH']


def fl_to_pressure(fl):
    h = np.asarray(fl, float) * 100 * 0.3048
    return np.where(h < 11000, 101325 * (1 - 2.25577e-5 * h) ** 5.25588, 22632.06 * np.exp(-(h - 11000) / 6341.62))


class Wind:
    def __init__(self, days=('20140307', '20140308')):
        u = xr.concat([xr.open_dataset(f'data/cache/era5_u_{d}.nc')['u'] for d in days], 'time')
        v = xr.concat([xr.open_dataset(f'data/cache/era5_v_{d}.nc')['v'] for d in days], 'time')
        T = xr.concat([xr.open_dataset(f'data/cache/era5_t_{d}.nc')['t'] for d in days], 'time')
        t = (u.time.values - np.datetime64('2014-03-07T00:00')) / np.timedelta64(1, 's')
        lev = np.log(u.level.values * 100.0)   # interpolate in log-pressure
        lat = u.latitude.values[::-1]; lon = u.longitude.values
        def mk(a):
            return RegularGridInterpolator((t, lev, lat, lon), a.values[:, :, ::-1, :], bounds_error=False, fill_value=None)
        self.fu, self.fv, self.fT = mk(u), mk(v), mk(T)

    def __call__(self, t, p, lat, lon):
        pts = np.stack([np.broadcast_to(t, lat.shape), np.log(p), lat, lon], -1)
        return self.fu(pts), self.fv(pts), self.fT(pts)


class Declination:
    """IGRF-13 declination on a 1-degree grid (2014-03-08)."""
    def __init__(self):
        import ppigrf
        self.lat = np.arange(-60, 31, 1.0); self.lon = np.arange(50, 131, 1.0)
        LO, LA = np.meshgrid(self.lon, self.lat)
        Be, Bn, Bu = ppigrf.igrf(LO.ravel(), LA.ravel(), 10.0, datetime.datetime(2014, 3, 8))
        d = np.degrees(np.arctan2(np.asarray(Be).ravel(), np.asarray(Bn).ravel())).reshape(LA.shape)
        self.f = RegularGridInterpolator((self.lat, self.lon), d, bounds_error=False, fill_value=None)

    def __call__(self, lat, lon):
        return self.f(np.stack([lat, lon], -1))


def gc_bearing(lat, lon, lat2, lon2):
    p1, p2 = np.radians(lat), np.radians(lat2); dl = np.radians(lon2 - lon)
    return np.degrees(np.arctan2(np.sin(dl) * np.cos(p2), np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl)))


def gc_dest(lat, lon, brg, dist):
    p1, l1, b = np.radians(lat), np.radians(lon), np.radians(brg); d = dist / R_E
    p2 = np.arcsin(np.sin(p1) * np.cos(d) + np.cos(p1) * np.sin(d) * np.cos(b))
    l2 = l1 + np.arctan2(np.sin(b) * np.sin(d) * np.cos(p1), np.cos(d) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), np.degrees(l2)


def propagate(lat0, lon0, mode, param, mach, fl, t0, times, wind, decl, dt=60.0):
    """Propagate N aircraft. mode: int array (index into MODES); param: bearing/track/heading (deg).
    Returns dict of arrays at requested `times` (sorted): lat, lon, track, gs (m/s)."""
    lat = np.array(lat0, float); lon = np.array(lon0, float); n = lat.size
    p = fl_to_pressure(fl) * np.ones(n)
    mode = np.asarray(mode) * np.ones(n, int)
    param = np.asarray(param, float) * np.ones(n)
    mach = np.asarray(mach, float) * np.ones(n)
    # LNAV: fix a far-away destination along the initial bearing
    dlat, dlon = gc_dest(lat, lon, param, 9.0e6)
    out = {k: np.full((len(times), n), np.nan) for k in ('lat', 'lon', 'track', 'gs')}
    t = float(t0); k = 0
    times = np.asarray(times, float)

    def rates(lat, lon, t):
        u, v, T = wind(t, p, lat, lon)
        tas = mach * np.sqrt(1.4 * 287.05 * T)
        dec = decl(lat, lon)
        hdg_cmd = np.empty(n); trk_cmd = np.full(n, np.nan)
        m0 = mode == 0
        trk_cmd[m0] = gc_bearing(lat[m0], lon[m0], dlat[m0], dlon[m0])
        trk_cmd[mode == 1] = param[mode == 1]
        trk_cmd[mode == 2] = param[mode == 2] + dec[mode == 2]
        is_trk = mode <= 2
        # solve heading for desired track with wind: crosswind correction
        tr = np.radians(trk_cmd[is_trk])
        cross = -u[is_trk] * np.cos(tr) + v[is_trk] * np.sin(tr)
        wca = np.arcsin(np.clip(cross / tas[is_trk], -1, 1))
        hdg_cmd[is_trk] = trk_cmd[is_trk] + np.degrees(wca)
        hdg_cmd[mode == 3] = param[mode == 3]
        hdg_cmd[mode == 4] = param[mode == 4] + dec[mode == 4]
        h = np.radians(hdg_cmd)
        ve = tas * np.sin(h) + u; vn = tas * np.cos(h) + v
        return ve, vn

    while k < len(times):
        while k < len(times) and times[k] <= t + 1e-6:
            ve, vn = rates(lat, lon, t)
            out['lat'][k] = lat; out['lon'][k] = lon
            out['track'][k] = np.degrees(np.arctan2(ve, vn)) % 360; out['gs'][k] = np.hypot(ve, vn)
            k += 1
        if k >= len(times): break
        h = min(dt, times[k] - t)
        ve, vn = rates(lat, lon, t)                         # RK2 (midpoint)
        latm = lat + 0.5 * h * vn / R_E * 180 / np.pi
        lonm = lon + 0.5 * h * ve / (R_E * np.cos(np.radians(lat))) * 180 / np.pi
        ve, vn = rates(latm, lonm, t + 0.5 * h)
        lat = lat + h * vn / R_E * 180 / np.pi
        lon = lon + h * ve / (R_E * np.cos(np.radians(latm))) * 180 / np.pi
        t += h
    return out
