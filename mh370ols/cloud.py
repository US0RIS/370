"""Thermal-only cloud classification for night OLS data (no visible reflectance at night; moon-down passes).

Classes (uint8):
  0 CLEAR_UNIFORM   T >= T_clear - 6 K and local std (3x3 native px) <= 1.0 K
  1 LOW_OR_THIN     T_clear - 25 K <= T < T_clear - 6 K, uniform (warm stratocumulus decks, e.g. E11 end region)
  2 HETEROGENEOUS   local std > 1.0 K (cloud edges, broken cloud). A contrail test is still possible, but it is noisier.
  3 OPAQUE_HIGH     T < 245 K (FREEZE §2.3: unobservable for contrail detection)
  4 MID             otherwise (T between 245 K and T_clear - 25 K, uniform)
T_clear is a local clear-sky proxy: the 95th percentile of T in a ~150 km moving window, smoothed. Over open ocean at
night this approximates the SST minus the water-vapour deficit. The thresholds are fixed heuristics. They are documented in
FORMATS.md / README and frozen in FREEZE.md §2.3 (only the 245 K rule enters the decision statistic).
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

OPAQUE_HIGH_K = 245.0
NAMES = {0: "clear_uniform", 1: "low_or_thin", 2: "heterogeneous", 3: "opaque_high", 4: "mid"}


def _nanfilter(img, size, func):
    x = np.where(np.isfinite(img), img, np.nan)
    return ndi.generic_filter(x, func, size=size, mode="nearest")


def local_std(img, size):
    ok = np.isfinite(img)
    x = np.where(ok, img, 0.0)
    n = ndi.uniform_filter(ok.astype(float), size)
    m = ndi.uniform_filter(x, size) / np.maximum(n, 1e-9)
    m2 = ndi.uniform_filter(x * x, size) / np.maximum(n, 1e-9)
    s = np.sqrt(np.maximum(m2 - m * m, 0))
    return np.where(n > 0.3, s, np.nan)


def clear_sky_proxy(tb, win_px):
    d = max(1, win_px // 15)
    xs = tb[::d, ::d]
    lo = np.nanmin(xs) if np.isfinite(xs).any() else 0.0
    p95 = ndi.percentile_filter(np.where(np.isfinite(xs), xs, lo), 95, size=15, mode="nearest")
    p95 = ndi.gaussian_filter(np.where(np.isfinite(p95), p95, np.nanmedian(p95)), 2)
    z = ndi.zoom(p95, (tb.shape[0] / p95.shape[0], tb.shape[1] / p95.shape[1]), order=1)
    return z[: tb.shape[0], : tb.shape[1]]


def classify(scene):
    tb = scene.tb
    npx = max(3, int(round(3 * scene.native_km / scene.pixel_km)) | 1)
    s = local_std(tb, npx)
    win = int(round(150.0 / scene.pixel_km))
    Tc = clear_sky_proxy(tb, max(win, 15))
    cls = np.full(tb.shape, 4, np.uint8)
    uni = s <= 1.0
    cls[(tb >= Tc - 6) & uni] = 0
    cls[(tb < Tc - 6) & (tb >= Tc - 25) & uni] = 1
    cls[~uni & np.isfinite(s)] = 2
    cls[tb < OPAQUE_HIGH_K] = 3
    cls[~np.isfinite(tb)] = 255
    return cls, Tc, s


def observable(scene):
    """Pixels usable for the contrail statistic (FREEZE §2.3)."""
    return scene.valid & np.isfinite(scene.tb) & (scene.tb >= OPAQUE_HIGH_K)


def summary(cls):
    v = cls[cls != 255]
    n = max(v.size, 1)
    return {NAMES[k]: round(float((v == k).sum()) / n, 4) for k in NAMES}
