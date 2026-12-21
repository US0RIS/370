"""Common in-memory representation of one OLS orbit (or a window of it).

Two layouts share one class:
  kind='swath' : rows = scan lines (time-ordered), cols = scan samples (native NGDC files, netCDF swaths).
  kind='grid'  : rows/cols of a regular lat/lon grid (EOG / Light-Every-Night GeoTIFFs).
All arrays are 2-D with the same shape. Missing data are NaN in float arrays and False in `valid`.
Times are POSIX seconds (float64, UTC).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np


@dataclass
class Scene:
    kind: str                         # 'swath' | 'grid'
    sat: int                          # 15, 16, 17, 18 ...
    tb: np.ndarray                    # brightness temperature K (float32, NaN = missing)
    vis: Optional[np.ndarray]         # visible DN (float32, NaN = missing)
    lat: np.ndarray                   # geodetic deg (float64)
    lon: np.ndarray
    valid: np.ndarray                 # bool, usable pixel
    resolution: str = "smooth"        # 'smooth' | 'fine'
    time: Optional[np.ndarray] = None   # POSIX s per pixel (swath: per row broadcast; grid: from ephemeris)
    sample: Optional[np.ndarray] = None # 0-based scan sample index (float) per pixel, if known
    flags: Optional[np.ndarray] = None  # source flags (uint16 / int), format-specific
    transform: object = None           # rasterio Affine for grid scenes
    crs: str = "EPSG:4326"
    pixel_km: float = 2.7              # image pixel size (km): grid cell or native sample
    native_km: float = 2.7             # instrument resolution (smooth 2.7 km, fine 0.55 km)
    ephem: object = None               # geometry.Ephemeris if available
    scan_meta: dict = field(default_factory=dict)  # per-scan arrays for swath scenes (time, sat lat/lon/alt/heading, flags)
    meta: dict = field(default_factory=dict)
    name: str = ""
    test_label: bool = False           # True => outputs carry the TEST label (pre-registration §7)

    @property
    def shape(self):
        return self.tb.shape

    def window_latlon(self, lon0, lat0, lon1, lat1, pad=0):
        """Return a sub-scene covering the box (works for both layouts)."""
        m = (self.lon >= lon0) & (self.lon <= lon1) & (self.lat >= lat0) & (self.lat <= lat1)
        if not m.any():
            raise ValueError("box not covered by scene")
        r, c = np.nonzero(m)
        r0, r1 = max(r.min() - pad, 0), min(r.max() + pad + 1, self.shape[0])
        c0, c1 = max(c.min() - pad, 0), min(c.max() + pad + 1, self.shape[1])
        return self.sub(slice(r0, r1), slice(c0, c1))

    def sub(self, rs, cs):
        import copy
        s = copy.copy(self)
        for k in ("tb", "vis", "lat", "lon", "valid", "time", "sample", "flags"):
            v = getattr(self, k)
            if v is not None:
                setattr(s, k, v[rs, cs])
        if self.transform is not None:
            from rasterio.windows import Window
            from rasterio import windows
            s.transform = windows.transform(Window(cs.start, rs.start, cs.stop - cs.start, rs.stop - rs.start),
                                            self.transform)
        if self.kind == "swath" and self.scan_meta:
            s.scan_meta = {k: (v[rs] if hasattr(v, "__len__") and len(v) == self.shape[0] else v)
                           for k, v in self.scan_meta.items()}
        s.meta = dict(self.meta, window=[rs.start, rs.stop, cs.start, cs.stop])
        return s

    # ------------------------------------------------------------------ image-space coordinate mapping
    def latlon_to_rc(self, lat, lon):
        """Fractional (row, col) of geographic points. Grid: affine inverse. Swath: KD-tree + local linear fit."""
        lat = np.asarray(lat, float); lon = np.asarray(lon, float)
        if self.kind == "grid":
            inv = ~self.transform
            c, r = inv * (lon, lat)
            return np.asarray(r) - 0.5, np.asarray(c) - 0.5
        return _swath_latlon_to_rc(self, lat, lon)


_TREE_CACHE = {}


def _swath_latlon_to_rc(sc, lat, lon):
    from scipy.spatial import cKDTree
    from .geometry import geodetic_to_ecef
    key = id(sc.lat)
    if key not in _TREE_CACHE:
        ok = np.isfinite(sc.lat) & np.isfinite(sc.lon)
        rr, cc = np.nonzero(ok)
        X = geodetic_to_ecef(sc.lat[ok], sc.lon[ok], 0)
        _TREE_CACHE.clear()
        _TREE_CACHE[key] = (cKDTree(X), rr, cc)
    tree, rr, cc = _TREE_CACHE[key]
    P = geodetic_to_ecef(lat.ravel(), lon.ravel(), 0)
    d, i = tree.query(P)
    r0, c0 = rr[i], cc[i]
    # refine with the local Jacobian (finite differences on the lat/lon arrays)
    H, W = sc.lat.shape
    r0c = np.clip(r0, 1, H - 2); c0c = np.clip(c0, 1, W - 2)
    dlat_dr = (sc.lat[r0c + 1, c0c] - sc.lat[r0c - 1, c0c]) / 2
    dlon_dr = (sc.lon[r0c + 1, c0c] - sc.lon[r0c - 1, c0c]) / 2
    dlat_dc = (sc.lat[r0c, c0c + 1] - sc.lat[r0c, c0c - 1]) / 2
    dlon_dc = (sc.lon[r0c, c0c + 1] - sc.lon[r0c, c0c - 1]) / 2
    dlon_dr = (dlon_dr + 180) % 360 - 180; dlon_dc = (dlon_dc + 180) % 360 - 180
    det = dlat_dr * dlon_dc - dlat_dc * dlon_dr
    dla = lat.ravel() - sc.lat[r0, c0]
    dlo = (lon.ravel() - sc.lon[r0, c0] + 180) % 360 - 180
    with np.errstate(invalid="ignore", divide="ignore"):
        dr = (dla * dlon_dc - dlo * dlat_dc) / det
        dc = (dlat_dr * dlo - dlon_dr * dla) / det
    dr = np.where(np.isfinite(dr) & (np.abs(dr) < 3), dr, 0)
    dc = np.where(np.isfinite(dc) & (np.abs(dc) < 3), dc, 0)
    r = (r0 + dr).reshape(lat.shape); c = (c0 + dc).reshape(lat.shape)
    far = (d > 10.0).reshape(lat.shape)  # > 10 km from any pixel centre: outside the swath
    r = np.where(far, np.nan, r); c = np.where(far, np.nan, c)
    return r, c
