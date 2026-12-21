"""ERA5 atmosphere cube (u, v, T, geopotential) with a fast Numba quadrilinear lookup, plus ISA.

Source data: the cached ERA5 pressure-level subsets data/cache/era5_{u,v,t,z}_2014030{7,8}.nc written by
src/fetch_era5.py (NSF-NCAR ds633.0 mirror; hourly, 0.25 deg; 15-23 UTC on 7 Mar and 00-02 UTC on 8 Mar 2014;
levels 100-1000 hPa; 25N-50S, 55-125E).

`build_cube()` subsets these to the corridor (default 15N-46S, 78-112E, all 27 levels), flips latitude to
ascending order, and writes one float32 array of shape (nt, nlev, nlat, nlon, 4) with the four variables
interleaved so that each corner fetch of the interpolation touches one 16-byte record
(data/cache/era5_cube_f32.npz, ~150 MB uncompressed).

Interpolation: linear in time, linear in ln(p), bilinear in lat/lon (i.e. quadrilinear), the same scheme as
src/flight.py's RegularGridInterpolator (linear in t, ln p, lat, lon), so results agree with E02/E05 to float32
round-off. Outside the cube horizontally or in time the lookup returns ISA temperature, zero wind and
geopotential of the ISA pressure altitude, and sets flag bit 1 (ATM_OUTSIDE). Pressures above the deepest level
(1000 hPa, i.e. below ~110 m) are clamped to that level and flag bit 2 (ATM_VCLAMP) is set.

Known limitations: ERA5 0.25 deg/hourly does not resolve convective-scale winds; the ERA5 wind uncertainty at
cruise levels over the tropical Indian Ocean is of order 2-3 m/s (vector RMS vs radiosondes) - this is not modelled
here and must be handled as a nuisance by the caller if needed.
"""
from __future__ import annotations
import os, math, hashlib, json
import numpy as np
import numba as nb

from .geo import G0

P0 = 101325.0
T0_ISA = 288.15
GAMMA = 1.4
R_AIR = 287.05287
ATM_OUTSIDE = 1
ATM_VCLAMP = 2

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DEFAULT_CUBE = os.path.join(ROOT, 'data/cache/era5_cube_f32.npz')
VARS = ('u', 'v', 't', 'z')


# ------------------------------------------------------------------------------------------- ISA
def isa_pressure(alt_m):
    """ISA pressure (Pa) at pressure altitude alt_m (valid to 20 km)."""
    h = np.asarray(alt_m, float)
    return np.where(h < 11000.0, P0 * (1 - 2.25577e-5 * h) ** 5.25588, 22632.06 * np.exp(-(h - 11000.0) / 6341.62))


def isa_temperature(alt_m):
    h = np.asarray(alt_m, float)
    return np.where(h < 11000.0, T0_ISA - 0.0065 * h, 216.65)


def pressure_to_alt(p):
    """Inverse of isa_pressure: pressure altitude (m) from static pressure (Pa)."""
    p = np.asarray(p, float)
    return np.where(p > 22632.06, (1 - (p / P0) ** (1 / 5.25588)) / 2.25577e-5, 11000.0 - 6341.62 * np.log(p / 22632.06))


def fl_to_pressure(fl):
    return isa_pressure(np.asarray(fl, float) * 30.48)


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_isa_p(h):
    if h < 11000.0:
        return P0 * (1.0 - 2.25577e-5 * h) ** 5.25588
    return 22632.06 * math.exp(-(h - 11000.0) / 6341.62)


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_isa_t(h):
    if h < 11000.0:
        return T0_ISA - 0.0065 * h
    return 216.65


# ------------------------------------------------------------------------------------------- cube build
def build_cube(out=DEFAULT_CUBE, lat_range=(-46.0, 15.0), lon_range=(78.0, 112.0), days=('20140307', '20140308'),
               cache_dir=os.path.join(ROOT, 'data/cache'), levels=None):
    """Build the compact float32 cube from the cached ERA5 netCDF files. Returns the output path."""
    import xarray as xr
    arrs = {}
    srcs = {}
    for v in VARS:
        das = []
        for d in days:
            fn = os.path.join(cache_dir, f'era5_{v}_{d}.nc')
            ds = xr.open_dataset(fn)
            srcs[fn] = ds.attrs.get('source', '')
            das.append(ds[v])
        arrs[v] = xr.concat(das, 'time')
    u = arrs['u']
    lat = u.latitude.values; lon = u.longitude.values; lev = u.level.values
    iy = np.where((lat >= lat_range[0]) & (lat <= lat_range[1]))[0]
    ix = np.where((lon >= lon_range[0]) & (lon <= lon_range[1]))[0]
    il = np.arange(lev.size) if levels is None else np.where(np.isin(lev, levels))[0]
    t = (u.time.values - np.datetime64('2014-03-07T00:00')) / np.timedelta64(1, 's')
    dt = np.diff(t)
    if not np.allclose(dt, dt[0]):
        raise ValueError('ERA5 times are not uniformly spaced')
    data = np.empty((t.size, il.size, iy.size, ix.size, 4), np.float32)
    for k, v in enumerate(VARS):
        a = arrs[v].values[:, il][:, :, iy][:, :, :, ix]
        data[..., k] = a[:, :, ::-1, :]          # latitude ascending
    lat_s = lat[iy][::-1]; lon_s = lon[ix]
    meta = dict(sources=srcs, lat_range=lat_range, lon_range=lon_range, built_from=list(VARS),
                note='axis order (time, level, lat ascending, lon, var[u,v,t,z]); level in hPa')
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    np.savez(out, data=data, t=t.astype(np.float64), lev_hpa=lev[il].astype(np.float64),
             lat=lat_s.astype(np.float64), lon=lon_s.astype(np.float64), meta=json.dumps(meta))
    return out


# ------------------------------------------------------------------------------------------- lookup kernels
@nb.njit(cache=True, fastmath=True, inline='always')
def _locate_uniform(x, x0, dx, n):
    f = (x - x0) / dx
    if f < 0.0 or f > n - 1:
        return -1, 0.0
    i = int(f)
    if i >= n - 1:
        i = n - 2
    return i, f - i


@nb.njit(cache=True, fastmath=True)
def nb_atmos(data, t0, dt, nt, lnp_lev, lat0, dlat, nlat, lon0, dlon, nlon, t, p, lat, lon):
    """Scalar quadrilinear lookup. Returns (u, v, T, z_geopot, flag)."""
    it, wt = _locate_uniform(t, t0, dt, nt)
    iy, wy = _locate_uniform(lat, lat0, dlat, nlat)
    ix, wx = _locate_uniform(lon, lon0, dlon, nlon)
    if it < 0 or iy < 0 or ix < 0:
        # ISA fallback: invert pressure altitude from p
        if p > 22632.06:
            h = (1.0 - (p / P0) ** (1.0 / 5.25588)) / 2.25577e-5
        else:
            h = 11000.0 - 6341.62 * math.log(p / 22632.06)
        return 0.0, 0.0, nb_isa_t(h), h * G0, ATM_OUTSIDE
    lnp = math.log(p)
    nl = lnp_lev.shape[0]
    flag = 0
    if lnp <= lnp_lev[0]:
        il = 0; wl = 0.0
        if lnp < lnp_lev[0]:
            flag = ATM_VCLAMP
    elif lnp >= lnp_lev[nl - 1]:
        il = nl - 2; wl = 1.0
        if lnp > lnp_lev[nl - 1]:
            flag = ATM_VCLAMP
    else:
        il = 0
        while lnp_lev[il + 1] < lnp:
            il += 1
        wl = (lnp - lnp_lev[il]) / (lnp_lev[il + 1] - lnp_lev[il])
    acc0 = 0.0; acc1 = 0.0; acc2 = 0.0; acc3 = 0.0
    for a in range(2):
        wa = wt if a == 1 else 1.0 - wt
        for b in range(2):
            wb = wl if b == 1 else 1.0 - wl
            for c in range(2):
                wc = wy if c == 1 else 1.0 - wy
                for d in range(2):
                    wd = wx if d == 1 else 1.0 - wx
                    w = wa * wb * wc * wd
                    acc0 += w * data[it + a, il + b, iy + c, ix + d, 0]
                    acc1 += w * data[it + a, il + b, iy + c, ix + d, 1]
                    acc2 += w * data[it + a, il + b, iy + c, ix + d, 2]
                    acc3 += w * data[it + a, il + b, iy + c, ix + d, 3]
    return acc0, acc1, acc2, acc3, flag


@nb.njit(cache=True, fastmath=True, parallel=True)
def _nb_atmos_vec(data, t0, dt, nt, lnp_lev, lat0, dlat, nlat, lon0, dlon, nlon, t, p, lat, lon, out, flags):
    for i in nb.prange(lat.shape[0]):
        u, v, T, z, f = nb_atmos(data, t0, dt, nt, lnp_lev, lat0, dlat, nlat, lon0, dlon, nlon, t[i], p[i], lat[i], lon[i])
        out[0, i] = u; out[1, i] = v; out[2, i] = T; out[3, i] = z; flags[i] = f


class Atmosphere:
    """Compact ERA5 cube with vectorised lookup. Use `Atmosphere.load()` (builds the cube if missing)."""

    def __init__(self, data, t, lev_hpa, lat, lon, meta=None):
        self.data = np.ascontiguousarray(data, np.float32)
        self.t = np.asarray(t, float); self.lev_hpa = np.asarray(lev_hpa, float)
        self.lat = np.asarray(lat, float); self.lon = np.asarray(lon, float)
        self.lnp = np.log(self.lev_hpa * 100.0)
        if np.any(np.diff(self.lnp) <= 0):
            raise ValueError('levels must be increasing in pressure')
        self.meta = meta or {}
        self.params = (self.data, float(self.t[0]), float(self.t[1] - self.t[0]), int(self.t.size), self.lnp,
                       float(self.lat[0]), float(self.lat[1] - self.lat[0]), int(self.lat.size),
                       float(self.lon[0]), float(self.lon[1] - self.lon[0]), int(self.lon.size))

    @classmethod
    def load(cls, path=DEFAULT_CUBE, build_if_missing=True, **build_kw):
        if not os.path.exists(path):
            if not build_if_missing:
                raise FileNotFoundError(path)
            build_cube(path, **build_kw)
        z = np.load(path, allow_pickle=False)
        return cls(z['data'], z['t'], z['lev_hpa'], z['lat'], z['lon'], json.loads(str(z['meta'])))

    def sample(self, t, p, lat, lon):
        """Vectorised lookup at (t [s], p [Pa], lat, lon). Returns dict u, v, T (K), z (m^2/s^2), flag (int8)."""
        lat = np.atleast_1d(np.asarray(lat, float)); shp = lat.shape
        lat = lat.ravel()
        b = lambda x: np.ascontiguousarray(np.broadcast_to(np.asarray(x, float), shp).ravel())
        t = b(t); p = b(p); lon = b(lon)
        out = np.empty((4, lat.size)); fl = np.empty(lat.size, np.int8)
        _nb_atmos_vec(*self.params, t, p, lat, lon, out, fl)
        return dict(u=out[0].reshape(shp), v=out[1].reshape(shp), T=out[2].reshape(shp), z=out[3].reshape(shp),
                    flag=fl.reshape(shp))

    def sample_alt(self, t, alt_m, lat, lon):
        """Lookup at pressure altitude (m)."""
        return self.sample(t, isa_pressure(alt_m), lat, lon)

    def geometric_altitude(self, t, alt_m, lat, lon):
        """Geometric height above MSL (m) of a pressure altitude, from ERA5 geopotential (ISA outside cube)."""
        from .geo import geometric_from_geopotential
        s = self.sample_alt(t, alt_m, lat, lon)
        return geometric_from_geopotential(s['z'])


def speed_of_sound(T):
    return np.sqrt(GAMMA * R_AIR * np.asarray(T))
