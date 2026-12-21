"""Magnetic declination from IGRF (ppigrf), tabulated on a 1-degree grid for fast lookup.

Same construction as src/flight.py::Declination (IGRF via ppigrf, epoch 2014-03-08, 10 km altitude, grid
60S-30N, 50E-130E), cached to data/cache/igrf_decl_20140308.npz. Bilinear interpolation; outside the grid the
nearest edge value is used (flag not needed: the grid covers every physically reachable position).
IGRF declination accuracy is ~0.3-0.5 deg over open ocean (IGRF-13 uncertainty estimates); the aircraft's
magnetic reference (ADIRU table) may differ from IGRF-2014 by a similar amount - not modelled.
Declination is positive east: true = magnetic + declination.
"""
from __future__ import annotations
import os, datetime
import numpy as np
import numba as nb

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DEFAULT = os.path.join(ROOT, 'data/cache/igrf_decl_20140308.npz')
LAT0, LAT1, LON0, LON1, STEP = -60.0, 30.0, 50.0, 130.0, 1.0


def build(path=DEFAULT, alt_km=10.0, date=datetime.datetime(2014, 3, 8)):
    import ppigrf
    lat = np.arange(LAT0, LAT1 + STEP / 2, STEP); lon = np.arange(LON0, LON1 + STEP / 2, STEP)
    LO, LA = np.meshgrid(lon, lat)
    Be, Bn, Bu = ppigrf.igrf(LO.ravel(), LA.ravel(), alt_km, date)
    d = np.degrees(np.arctan2(np.asarray(Be).ravel(), np.asarray(Bn).ravel())).reshape(LA.shape)
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    np.savez(path, decl=d, lat=lat, lon=lon, alt_km=alt_km, date=str(date))
    return path


class Declination:
    def __init__(self, path=DEFAULT):
        if not os.path.exists(path):
            build(path)
        z = np.load(path)
        self.grid = np.ascontiguousarray(z['decl'], np.float64)
        self.lat = z['lat']; self.lon = z['lon']
        self.params = (self.grid, float(self.lat[0]), float(self.lat[1] - self.lat[0]), int(self.lat.size),
                       float(self.lon[0]), float(self.lon[1] - self.lon[0]), int(self.lon.size))

    def __call__(self, lat, lon):
        lat = np.asarray(lat, float); lon = np.asarray(lon, float)
        b = np.broadcast_arrays(lat, lon)
        out = np.empty(b[0].shape)
        _vec(*self.params, b[0].ravel(), b[1].ravel(), out.reshape(-1))
        return out


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_decl(grid, lat0, dlat, nlat, lon0, dlon, nlon, lat, lon):
    fy = (lat - lat0) / dlat; fx = (lon - lon0) / dlon
    if fy < 0.0: fy = 0.0
    if fy > nlat - 1.000001: fy = nlat - 1.000001
    if fx < 0.0: fx = 0.0
    if fx > nlon - 1.000001: fx = nlon - 1.000001
    iy = int(fy); ix = int(fx); wy = fy - iy; wx = fx - ix
    return ((1 - wy) * ((1 - wx) * grid[iy, ix] + wx * grid[iy, ix + 1])
            + wy * ((1 - wx) * grid[iy + 1, ix] + wx * grid[iy + 1, ix + 1]))


@nb.njit(cache=True)
def _vec(grid, lat0, dlat, nlat, lon0, dlon, nlon, lat, lon, out):
    for i in range(lat.shape[0]):
        out[i] = nb_decl(grid, lat0, dlat, nlat, lon0, dlon, nlon, lat[i], lon[i])
