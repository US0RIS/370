"""Synthetic native OIS files for round-trip and end-to-end TESTS (never data).

`ois_from_grid` resamples a gridded scene (e.g. an EOG orbit window) into OLS smooth scan geometry for a given
ephemeris and time span. It writes an NGDC-layout file whose header `file ID` says SYNTHETIC, and the decoder
labels such files TEST.
"""
from __future__ import annotations

import numpy as np

from . import geometry as g, calib
from .formats import native


def ois_from_grid(grid, eph, t0, t1, sat, path, line_dt=0.42, file_id="SYNTHETIC TEST FILE (mh370ols.synth)"):
    t = np.arange(t0, t1, line_dt)
    lat, lon, alt = eph.subsat(t)
    hdg = eph.heading_west_of_north(t)
    plat, plon = g.geolocate_scans(lat, lon, alt, hdg, np.arange(1465), "TS", sat)
    r, c = grid.latlon_to_rc(plat, plon)
    ri = np.round(r).astype(float); ci = np.round(c).astype(float)
    ok = np.isfinite(ri) & np.isfinite(ci) & (ri >= 0) & (ri < grid.shape[0]) & (ci >= 0) & (ci < grid.shape[1])
    T = np.full(plat.shape, np.nan, np.float32); V = np.zeros(plat.shape, np.float32)
    T[ok] = grid.tb[ri[ok].astype(int), ci[ok].astype(int)]
    if grid.vis is not None:
        V[ok] = np.nan_to_num(grid.vis[ri[ok].astype(int), ci[ok].astype(int)])
    dn = np.where(np.isfinite(T), calib.k_to_dn(T), 0).astype(np.uint8)
    native.write_ois(path, sat, t, lat, lon, alt, hdg, dn, np.clip(V, 0, 63).astype(np.uint8), file_id=file_id)
    return dict(n_scans=len(t), frac_filled=float(np.isfinite(T).mean()), path=path)
