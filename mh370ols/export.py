"""Exports: GeoJSON (segments, candidates, census), PNG quicklooks, GeoTIFF (grid: affine; swath: GCPs)."""
from __future__ import annotations

import json
import os

import numpy as np


def _feat(geom, props):
    return {"type": "Feature", "geometry": geom, "properties": {k: _js(v) for k, v in props.items()}}


def _js(v):
    if isinstance(v, (np.floating, float)):
        return None if not np.isfinite(v) else float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.ndarray):
        return [_js(x) for x in v.tolist()]
    return v


def write_geojson(path, features, meta=None):
    fc = {"type": "FeatureCollection", "features": features}
    if meta:
        fc["metadata"] = {k: _js(v) for k, v in meta.items()}
    with open(path, "w") as f:
        json.dump(fc, f, indent=1)


def segment_features(proj, z, idx, extra=None):
    T0 = np.datetime64("1970-01-01T00:00:00")
    feats = []
    for j in idx:
        la, lo = proj["seg_lat"][j], proj["seg_lon"][j]
        ok = np.isfinite(la) & np.isfinite(lo)
        if ok.sum() < 2:
            continue
        ts = proj["t_scan"][j]
        props = dict(draw=int(j), z=z[j] if z is not None else None, mode=str(proj["mode"][j]), FL=float(proj["fl"][j]),
                     t_scan_utc=str(T0 + np.timedelta64(int(round(ts * 1000)), "ms")) if np.isfinite(ts) else None,
                     true_lat=proj["true_lat"][j], true_lon=proj["true_lon"][j],
                     apparent_lat=proj["app_lat"][j], apparent_lon=proj["app_lon"][j],
                     view_zenith_deg=proj["view_zenith_deg"][j])
        if extra:
            props.update({k: v[j] for k, v in extra.items()})
        feats.append(_feat({"type": "LineString", "coordinates": [[float(a), float(b)] for a, b in zip(lo[ok], la[ok])]}, props))
    return feats


def census_features(scene, cands, kind):
    feats = []
    for c in cands:
        r, k = c["row"], c["col"]
        feats.append(_feat({"type": "Point", "coordinates": [float(scene.lon[r, k]), float(scene.lat[r, k])]},
                           dict(c, kind=kind)))
    return feats


def quicklook(path, scene, proj=None, z=None, top=None, title="", census=None, label_test=False, vrange=None,
              max_census=150):
    """TB image (warm = dark) cropped to the posterior segments (+margin) when given; posterior segments thin blue,
    the 10 most negative-z segments red, the strongest blind-census features as orange circles."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = scene.tb
    r0, r1, c0, c1 = 0, T.shape[0], 0, T.shape[1]
    if proj is not None:
        r, c = scene.latlon_to_rc(proj["seg_lat"], proj["seg_lon"])
        m = 60
        r0 = int(max(np.nanmin(r) - m, 0)); r1 = int(min(np.nanmax(r) + m, T.shape[0]))
        c0 = int(max(np.nanmin(c) - m, 0)); c1 = int(min(np.nanmax(c) + m, T.shape[1]))
    sub = T[r0:r1, c0:c1]
    fig, ax = plt.subplots(figsize=(9, 9 * max(0.5, min(2.0, (r1 - r0) / max(c1 - c0, 1)))))
    v0, v1 = vrange or (np.nanpercentile(sub, 2), np.nanpercentile(sub, 99.5))
    im = ax.imshow(sub, cmap="gray_r", vmin=v0, vmax=v1, interpolation="nearest")
    fig.colorbar(im, ax=ax, shrink=0.6, label="brightness temperature (K)")
    if proj is not None:
        for j in range(0, r.shape[0], max(1, r.shape[0] // 400)):
            ax.plot(c[j] - c0, r[j] - r0, "-", color="#3b82f6", lw=0.6, alpha=0.6)
        if top is not None:
            for j in top[:10]:
                ax.plot(c[j] - c0, r[j] - r0, "-", color="#dc2626", lw=1.6)
    if census:
        cs = sorted(census, key=lambda q: -abs(q["z"]))[:max_census]
        cs = [q for q in cs if r0 <= q["row"] < r1 and c0 <= q["col"] < c1]
        ax.plot([q["col"] - c0 for q in cs], [q["row"] - r0 for q in cs], "o", mfc="none", mec="#f59e0b", ms=6, mew=0.8)
    ax.set_title(("TEST — NOT A RESULT\n" if label_test else "") + title, fontsize=10)
    ax.set_xlabel("column / sample"); ax.set_ylabel("row / scan line")
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


def write_geotiff(path, scene, arr, nodata=np.nan):
    import rasterio
    a = np.asarray(arr, np.float32)
    if scene.kind == "grid":
        with rasterio.open(path, "w", driver="GTiff", height=a.shape[0], width=a.shape[1], count=1, dtype="float32",
                           crs=scene.crs, transform=scene.transform, nodata=nodata, compress="deflate") as d:
            d.write(a, 1)
        return
    from rasterio.control import GroundControlPoint
    H, W = a.shape
    gcps = []
    for r in np.linspace(0, H - 1, 12).astype(int):
        for c in np.linspace(0, W - 1, 12).astype(int):
            if np.isfinite(scene.lat[r, c]):
                gcps.append(GroundControlPoint(row=r + 0.5, col=c + 0.5, x=float(scene.lon[r, c]), y=float(scene.lat[r, c])))
    with rasterio.open(path, "w", driver="GTiff", height=H, width=W, count=1, dtype="float32", nodata=nodata,
                       compress="deflate") as d:
        d.write(a, 1)
        d.gcps = (gcps, rasterio.crs.CRS.from_epsg(4326))
