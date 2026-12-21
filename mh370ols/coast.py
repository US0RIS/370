"""Geolocation check against Natural Earth 10 m coastlines (data/cache/ne/).

Method: rasterise land (+ minor islands) on the scene. The coast-edge pixels are those where land touches sea. The
score of a shift (dr, dc) is the mean thermal gradient magnitude |grad T| sampled on the coast edge after the shift,
using non-opaque-cloud pixels only. The best shift over a +/-4 native-pixel search, with its contrast (best / median score),
gives the geolocation offset. A night land/sea thermal contrast and some clear coast are required. If the contrast is < 1.3
the check is reported as inconclusive. Any fitted correction must use coasts > 300 km from posterior segments
(FREEZE §2.2); the `exclude` argument does this.
"""
from __future__ import annotations

import json
import os

import numpy as np
from scipy import ndimage as ndi

NE = ("data/cache/ne/ne_10m_land.geojson", "data/cache/ne/ne_10m_minor_islands.geojson")


def land_mask(scene, root="."):
    import rasterio.features as rf
    from shapely.geometry import shape, box
    lo0, lo1 = np.nanmin(scene.lon), np.nanmax(scene.lon); la0, la1 = np.nanmin(scene.lat), np.nanmax(scene.lat)
    bb = box(lo0 - 1, la0 - 1, lo1 + 1, la1 + 1)
    geoms = []
    for f in NE:
        p = os.path.join(root, f)
        if not os.path.exists(p):
            continue
        for ft in json.load(open(p))["features"]:
            gg = shape(ft["geometry"])
            if gg.intersects(bb):
                geoms.append(gg.intersection(bb))
    if not geoms:
        return np.zeros(scene.shape, bool)
    if scene.kind == "grid":
        return rf.rasterize(geoms, out_shape=scene.shape, transform=scene.transform).astype(bool)
    from rasterio.transform import from_origin
    res = 0.01
    W = int((lo1 - lo0 + 2) / res); H = int((la1 - la0 + 2) / res)
    tr = from_origin(lo0 - 1, la1 + 1, res, res)
    m = rf.rasterize(geoms, out_shape=(H, W), transform=tr).astype(bool)
    c = ((scene.lon - (lo0 - 1)) / res).astype(int).clip(0, W - 1)
    r = (((la1 + 1) - scene.lat) / res).astype(int).clip(0, H - 1)
    return m[r, c]


def check(scene, native_px=1.0, max_shift_native=4, exclude=None, root="."):
    land = land_mask(scene, root)
    if land.sum() == 0 or (~land).sum() == 0:
        return dict(status="no coastline in scene")
    edge = land ^ ndi.binary_erosion(land)
    if exclude is not None:
        edge &= ~exclude
    T = np.where(np.isfinite(scene.tb) & (scene.tb >= 245), scene.tb, np.nan)
    gr, gc = np.gradient(np.where(np.isfinite(T), T, np.nanmedian(T)))
    G = np.hypot(gr, gc)
    G = np.where(np.isfinite(T), G, np.nan)
    er, ec = np.nonzero(edge)
    if er.size < 20:
        return dict(status="too few coast pixels", n_edge=int(er.size))
    S = int(np.ceil(max_shift_native * native_px))
    scores = np.full((2 * S + 1, 2 * S + 1), np.nan)
    for i, dr in enumerate(range(-S, S + 1)):
        for j, dc in enumerate(range(-S, S + 1)):
            r = er + dr; c = ec + dc
            ok = (r >= 0) & (r < G.shape[0]) & (c >= 0) & (c < G.shape[1])
            v = G[r[ok], c[ok]]
            if np.isfinite(v).sum() > 20:
                scores[i, j] = np.nanmean(v)
    if not np.isfinite(scores).any():
        return dict(status="coast fully cloud-covered")
    i, j = np.unravel_index(np.nanargmax(scores), scores.shape)
    contrast = float(scores[i, j] / np.nanmedian(scores))
    # convention: the image feature lies at (edge + shift), i.e. the geolocation error is -shift
    return dict(status="ok" if contrast >= 1.3 else "inconclusive (low contrast)", best_shift_px=[int(i - S), int(j - S)],
                best_shift_native_px=[round((i - S) / native_px, 2), round((j - S) / native_px, 2)],
                contrast=round(contrast, 3), n_edge=int(er.size), score_at_zero=float(scores[S, S]),
                score_best=float(scores[i, j]))
