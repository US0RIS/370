"""Best-effort netCDF / HDF5 reader for converted OLS deliveries.

Recognised layouts:
  (1) the Unidata DMSP IOSP / CDL variable set (infraredImagery, visibleImagery, latitude, longitude, year,
      dayOfYear, secondsOfDay, satEphemLatitude/Longitude/Altitude/Heading, scannerOffset). This is what NCEI or
      a THREDDS server would give if the OIS file were converted with netCDF-Java;
  (2) generic: a 2-D thermal variable found by name (thermal|infrared|tir|ir|bt|tb), an optional visible variable,
      2-D or 1-D lat/lon, and an optional per-row time.
Thermal values are converted to K: if the variable has scale_factor/add_offset they are applied (xarray does it).
If the values stay in 0..255 with integer dtype, T = 190 + DN*120/255 is applied and recorded in meta.
On ambiguity a clear ValueError lists the variables found.
"""
from __future__ import annotations

import os
import re

import numpy as np

from ..scene import Scene
from .. import geometry as g


def _pick(names, pattern, exclude=None):
    c = [n for n in names if re.search(pattern, n, re.I) and not (exclude and re.search(exclude, n, re.I))]
    return c[0] if c else None


def read(path, sat=None):
    import xarray as xr
    try:
        ds = xr.open_dataset(path, mask_and_scale=True)
    except Exception:
        ds = xr.open_dataset(path, engine="h5netcdf", phony_dims="sort", mask_and_scale=True)
    names = list(ds.variables)
    two_d = [n for n in names if ds[n].ndim == 2]
    tv = "infraredImagery" if "infraredImagery" in names else _pick(two_d, r"therm|infrared|tir|^ir|_ir|bt|tb", r"lat|lon|qual|flag")
    if tv is None:
        raise ValueError(f"{path}: no thermal 2-D variable found among {two_d}")
    vv = "visibleImagery" if "visibleImagery" in names else _pick(two_d, r"vis|light|pmt", r"lat|lon|qual|flag")
    la = _pick(names, r"^lat|latitude", r"sat|ephem"); lo = _pick(names, r"^lon|longitude", r"sat|ephem")
    meta = {"file": path, "variables": names, "thermal_var": tv, "visible_var": vv}
    T = ds[tv].values
    if np.issubdtype(T.dtype, np.integer) or (np.nanmax(T) <= 255 and np.nanmin(T) >= 0 and "scale_factor" not in ds[tv].encoding):
        if np.nanmax(T) <= 255:
            T = 190.0 + T.astype(np.float32) * 120.0 / 255.0
            meta["thermal_calibration"] = "assumed T = 190 + DN*120/255 (8-bit OLS convention)"
    else:
        meta["thermal_calibration"] = "from file attributes (scale_factor/add_offset) or already K"
    T = T.astype(np.float32)
    V = ds[vv].values.astype(np.float32) if vv else None
    if la is None or lo is None:
        raise ValueError(f"{path}: latitude/longitude variables not found among {names}")
    lat = ds[la].values.astype(float); lon = ds[lo].values.astype(float)
    if lat.ndim == 1 and lon.ndim == 1:
        if lat.size == T.shape[0] and lon.size == T.shape[1]:
            lon, lat = np.meshgrid(lon, lat); kind = "grid"
        else:
            raise ValueError(f"{path}: 1-D lat/lon do not match the image shape {T.shape}")
    else:
        kind = "swath"
    lon = (lon + 180) % 360 - 180
    eph = None; time = None; sm = {}
    if "secondsOfDay" in names and "year" in names:
        y = ds["year"].values; d = ds["dayOfYear"].values; s = ds["secondsOfDay"].values
        t = ((np.array([f"{int(v):04d}-01-01" for v in y], "datetime64[D]") - np.datetime64("1970-01-01", "D")).astype(float) + d - 1) * 86400 + s
        time = np.broadcast_to(t[:, None], T.shape).copy()
        if "satEphemLatitude" in names:
            sl = ds["satEphemLongitude"].values; sl = np.where(sl > 180, sl - 360, sl)
            eph = g.Ephemeris(t, ds["satEphemLatitude"].values, sl, ds["satEphemAltitude"].values, "netCDF per-scan ephemeris")
            sm = dict(time=t, sat_lat=ds["satEphemLatitude"].values, sat_lon=sl, sat_alt=ds["satEphemAltitude"].values,
                      heading=ds["satEphemHeading"].values)
            if "scannerOffset" in names:
                sm["scanner_offset"] = ds["scannerOffset"].values
                # Unidata returns geocentric latitude for pixels: recompute geodetic from the scan model
                sat_id = sat or int(re.search(r"F(\d\d)", str(ds.attrs)).group(1)) if re.search(r"F(\d\d)", str(ds.attrs)) else (sat or 16)
                lat, lon = g.geolocate_scans(sm["sat_lat"], sl, sm["sat_alt"], sm["heading"],
                                             np.arange(T.shape[1]), "TS" if T.shape[1] < 2000 else "TF", sat_id,
                                             sm["scanner_offset"])
                meta["geolocation"] = "recomputed (geodetic) from per-scan ephemeris"
    else:
        tn = _pick(names, r"time|sec", r"lat|lon")
        if tn is not None and ds[tn].ndim == 1 and ds[tn].size == T.shape[0]:
            tv_ = ds[tn].values
            if np.issubdtype(tv_.dtype, np.datetime64):
                tv_ = (tv_ - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")
            time = np.broadcast_to(np.asarray(tv_, float)[:, None], T.shape).copy()
            meta["time_var"] = tn
    if sat is None:
        m = re.search(r"F(\d\d)", os.path.basename(path) + str(ds.attrs))
        sat = int(m.group(1)) if m else 16
    valid = np.isfinite(T) & np.isfinite(lat) & np.isfinite(lon)
    fine = T.shape[1] > 2000
    return Scene(kind=kind, sat=sat, tb=np.where(valid, T, np.nan), vis=V, lat=lat, lon=lon, valid=valid,
                 resolution="fine" if fine else "smooth", time=time,
                 sample=(np.broadcast_to(np.arange(T.shape[1], dtype=float)[None], T.shape).copy() if kind == "swath" else None),
                 pixel_km=0.55 if fine else 2.7, native_km=0.55 if fine else 2.7, ephem=eph, scan_meta=sm,
                 meta=meta, name=os.path.basename(path))
