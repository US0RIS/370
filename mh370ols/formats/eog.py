"""Reader for EOG / World Bank "Light Every Night" DMSP OLS orbit GeoTIFFs (open proxy for NCEI products).

Files per orbit segment  F{ss}{YYYYMMDDHHMM}.night.OIS.{vis,tir,samples,flag,li}.co.tif  (30 arc-second grid,
EPSG:4326, cloud-optimised). Per the World Bank readme (onl/wb-light-every-night-readme.md):
  vis     uint8  0-63 DN, nodata 255
  tir     uint8  T[K] = 190 + 0.4706*DN, nodata 255 (not unique -> use vis / flag)
  samples uint16 1..1465 smooth sample position along the scan, nodata 0
  flag    uint16 bit flags, nodata 2^15: 0 CLOUD1, 1 LIGHT1, 2 GLARE, 3 BAD_SCANLINE_OR_LIGHTNING, 4 PIXEL_CENTER,
          5 DAYTIME, 6 NIGHT_MARGINAL, 7 LIGHT2, 10 CLOUD2, 11 ZERO_LUNAR_ILLUM, 12 FIXED_GAIN, 13 CLOUDS_UNKNOWN,
          15 NO_DATA
  li      float32 lunar illuminance (lux), nodata -1 (observed -999.3 in 2014 files)
The grid oversamples the 2.7 km smooth pixels (~0.93 km cells); bit 4 marks cells at an OLS pixel centre.
The file name time is the start of the night segment (UTC, minute precision); pixel times are NOT in the files.
They are computed here from an ephemeris (SSJ CDF or TLE) if one is supplied.
"""
from __future__ import annotations

import os
import re

import numpy as np

from ..scene import Scene
from .. import geometry as g

LAYERS = ("tir", "vis", "samples", "flag", "li")
DEFAULT_LAYERS = ("tir", "vis", "samples", "flag")
FLAG_BITS = dict(CLOUD1=0, LIGHT1=1, GLARE=2, BAD_SCAN_OR_LIGHTNING=3, PIXEL_CENTER=4, DAYTIME=5,
                 NIGHT_MARGINAL=6, LIGHT2=7, CLOUD2=10, ZERO_LUNAR=11, FIXED_GAIN=12, CLOUDS_UNKNOWN=13, NO_DATA=15)
RX = re.compile(r"F(\d\d)(\d{4})(\d\d)(\d\d)(\d\d)(\d\d)\.night\.OIS\.(vis|tir|samples|flag|li)\.co\.tif$")
BUCKET = "https://globalnightlight.s3.amazonaws.com/"


def is_eog(path):
    return bool(RX.search(os.path.basename(path)))


def group(paths):
    """Group layer files by orbit prefix -> {prefix: {layer: path}}."""
    out = {}
    for p in paths:
        m = RX.search(os.path.basename(p))
        if m:
            pre = p[: p.rfind(".night.OIS.")]
            out.setdefault(pre, {})[m.group(7)] = p
    return out


def remote_prefix(sat, stamp):
    """e.g. remote_prefix(15, '201403072006') -> '/vsicurl/https://.../F152014/F15201403072006'"""
    return f"/vsicurl/{BUCKET}F{sat:02d}{stamp[:4]}/F{sat:02d}{stamp}"


def stamp_time(prefix):
    m = re.search(r"F(\d\d)(\d{4})(\d\d)(\d\d)(\d\d)(\d\d)$", prefix)
    sat = int(m.group(1))
    t = np.datetime64(f"{m.group(2)}-{m.group(3)}-{m.group(4)}T{m.group(5)}:{m.group(6)}")
    return sat, (t - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")


def read(prefix, bbox=None, layers=None, ephem=None, ephem_window_min=(-15, 75), decim=1, cache_dir=None):
    """Read an EOG orbit (all layers found) into a grid Scene.
    prefix: path or /vsicurl URL without '.night.OIS.<layer>.co.tif', or a dict {layer: path}.
    bbox: (lon0, lat0, lon1, lat1) window; default = whole file (large!).
    ephem: geometry.Ephemeris (or path to SSJ CDF) to compute per-pixel scan times."""
    import rasterio
    from rasterio.windows import from_bounds, Window
    files = prefix if isinstance(prefix, dict) else {k: f"{prefix}.night.OIS.{k}.co.tif" for k in (layers or DEFAULT_LAYERS)}
    pre_name = os.path.basename(next(iter(files.values()))).split(".night.")[0]
    sat, t_stamp = stamp_time(pre_name)
    arr = {}
    tr = None
    cache = None
    if cache_dir and bbox:
        os.makedirs(cache_dir, exist_ok=True)
        cache = os.path.join(cache_dir, f"{pre_name}_{'_'.join('%.3f' % v for v in bbox)}_d{decim}.npz")
        if os.path.exists(cache):
            z = np.load(cache)
            from affine import Affine
            arr = {k: z[k] for k in z.files if k != "transform"}
            tr = Affine(*z["transform"][:6])
            files = {}
    for k, f in files.items():
        if not (f.startswith("/vsi") or os.path.exists(f)):
            continue
        with rasterio.open(f) as r:
            w = from_bounds(*bbox, r.transform) if bbox else Window(0, 0, r.width, r.height)
            w = w.round_offsets().round_lengths()
            shp = (int(w.height) // decim, int(w.width) // decim)
            a = r.read(1, window=w, boundless=True, fill_value=r.nodata if r.nodata is not None else 0,
                       out_shape=shp)
            t_ = r.window_transform(w)
            if decim > 1:
                t_ = t_ * t_.scale(w.width / shp[1], w.height / shp[0])
            tr = tr or t_
            arr[k] = a
    if "tir" not in arr:
        raise FileNotFoundError(f"no tir layer for {pre_name}")
    if cache and not os.path.exists(cache):
        np.savez_compressed(cache, transform=np.array(tuple(tr)), **arr)
    H, W = arr["tir"].shape
    cols, rows = np.meshgrid(np.arange(W), np.arange(H))
    xs, ys = tr * (cols + 0.5, rows + 0.5)
    lon, lat = np.asarray(xs), np.asarray(ys)
    valid = np.ones((H, W), bool)
    if "samples" in arr:
        valid &= arr["samples"] > 0
    if "flag" in arr:
        valid &= (arr["flag"] & (1 << 15)) == 0
    if "vis" in arr:
        valid &= arr["vis"] != 255
    tb = np.where(valid, 190.0 + 0.4706 * arr["tir"].astype(np.float32), np.nan).astype(np.float32)
    vis = np.where(valid, arr["vis"].astype(np.float32), np.nan).astype(np.float32) if "vis" in arr else None
    sample = np.where(valid, arr["samples"].astype(float) - 1.0, np.nan) if "samples" in arr else None
    cell_km = abs(tr.a) * 111.32 * np.cos(np.radians(np.nanmean(lat))) if np.isfinite(lat).any() else 0.93
    cell_km = float(np.sqrt(cell_km * abs(tr.e) * 111.32))
    meta = dict(source="EOG/World Bank Light Every Night GeoTIFF", prefix=str(prefix if not isinstance(prefix, dict) else pre_name),
                file_stamp_utc=str(np.datetime64(int(t_stamp), "s")), bbox=bbox, decim=decim,
                li=None)
    if "li" in arr:
        li = arr["li"].astype(np.float32); li[li < 0] = np.nan
        meta["li_median_lux"] = float(np.nanmedian(li)) if np.isfinite(li).any() else None
    sc = Scene(kind="grid", sat=sat, tb=tb, vis=vis, lat=lat, lon=lon, valid=valid, resolution="smooth",
               sample=sample, flags=arr.get("flag"), transform=tr, pixel_km=cell_km, native_km=2.7, meta=meta,
               name=pre_name)
    if ephem is not None:
        if isinstance(ephem, str):
            ephem = g.Ephemeris.from_ssj_cdf(ephem, t_stamp + ephem_window_min[0] * 60, t_stamp + ephem_window_min[1] * 60)
        attach_times(sc, ephem)
    return sc


def attach_times(sc, eph, check=True, stride=8):
    """Per-pixel scan time from the ephemeris (computed on a stride grid and bilinearly interpolated; the time field
    is smooth). If the scene has a `samples` layer, the residual between the observed sample number and the one
    predicted from the geometry is reported as a geolocation/ephemeris check."""
    from scipy import ndimage as ndi
    sc.ephem = eph
    H, W = sc.shape
    rs = np.unique(np.r_[np.arange(0, H, stride), H - 1]); cs = np.unique(np.r_[np.arange(0, W, stride), W - 1])
    la = sc.lat[np.ix_(rs, cs)]; lo = sc.lon[np.ix_(rs, cs)]
    P = g.geodetic_to_ecef(la.ravel(), lo.ravel(), 0)
    tt, aa, _ = g.scan_time_of_points(eph, P)
    tt = tt.reshape(la.shape); aa = aa.reshape(la.shape)
    fr = np.interp(np.arange(H), rs, np.arange(len(rs))); fc = np.interp(np.arange(W), cs, np.arange(len(cs)))
    R, C = np.meshgrid(fr, fc, indexing="ij")
    T = ndi.map_coordinates(np.nan_to_num(tt - np.nanmin(tt)), [R, C], order=1) + np.nanmin(tt)
    sc.time = np.where(sc.valid, T, np.nan)
    sc.meta["time_source"] = eph.source
    if check and sc.sample is not None:
        sp = g.sample_from_angle(aa, "TS", sc.sat)
        obs = sc.sample[np.ix_(rs, cs)]
        d = (sp - obs)[np.isfinite(sp) & np.isfinite(obs)]
        if d.size:
            sc.meta["sample_residual_pct_5_50_95"] = [float(x) for x in np.percentile(d, [5, 50, 95])]
            sc.meta["sample_residual_n"] = int(d.size)
    return sc
