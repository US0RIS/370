"""Detectors.

  segment_filter   pre-registered S1 matched filter: mean T along a hypothesised contrail segment minus the mean of
                   parallel flank lines (FREEZE §4 S1). Vectorised over many segments.
  linear_census    blind oriented line filter over the whole image (S4) -> z map + candidate list.
  point_census     visible point sources (S3/S4); the E12 census detector (local median / MAD, local maxima).

Interfaces are image-space (row, col) and in units of *image pixels*. The scene's native/pixel km ratio converts
the km-defined kernel sizes, so the same code runs on native swaths (smooth or fine) and on 30" EOG grids.
If a package `mh370detect` (workstream B) is importable and exposes `line_filter_map(img, length_px, angles_deg)`
or `point_sources(img, ...)`, `linear_census` / `point_census` can delegate with `backend='mh370detect'`.
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy import ndimage as ndi


def _interp(img_f, w, r, c):
    """Bilinear sample of a NaN-aware image: img_f = image with NaN->0, w = observability (0/1) image."""
    coords = np.stack([r.ravel(), c.ravel()])
    ok = np.isfinite(coords).all(0)
    coords = np.where(ok, coords, 0)
    num = ndi.map_coordinates(img_f, coords, order=1, mode="constant", cval=0.0)
    den = ndi.map_coordinates(w, coords, order=1, mode="constant", cval=0.0)
    val = np.where(ok & (den > 0.74), num / np.maximum(den, 1e-9), np.nan)
    return val.reshape(r.shape)


def prepare(img, observable):
    w = (observable & np.isfinite(img)).astype(np.float32)
    return np.where(w > 0, img, 0).astype(np.float32), w


def segment_filter(img_f, w, seg_r, seg_c, native_px=1.0, flanks=(2, 3, 4), laterals=(-1, 0, 1)):
    """S1 filter for N segments of K points (seg_r, seg_c: (N, K) image coordinates, NaN allowed).
    Returns dict of arrays (N,): f (most negative over lateral offsets), cover, flank_cover, flank_std,
    asym (left-right flank difference), lateral (chosen offset), angle (image orientation, deg)."""
    seg_r = np.atleast_2d(seg_r).astype(float); seg_c = np.atleast_2d(seg_c).astype(float)
    N, K = seg_r.shape
    # direction from first to last finite point
    idx = np.arange(K)
    fin = np.isfinite(seg_r) & np.isfinite(seg_c)
    first = np.where(fin.any(1), np.argmax(fin, 1), 0)
    last = np.where(fin.any(1), K - 1 - np.argmax(fin[:, ::-1], 1), 0)
    dr = seg_r[np.arange(N), last] - seg_r[np.arange(N), first]
    dc = seg_c[np.arange(N), last] - seg_c[np.arange(N), first]
    L = np.hypot(dr, dc); L = np.where(L > 0, L, 1)
    nr, nc = -dc / L, dr / L                                   # unit normal in image space
    angle = (np.degrees(np.arctan2(dr, dc)) + 180) % 180
    best = dict(f=np.full(N, np.nan), cover=np.zeros(N), flank_cover=np.zeros(N), flank_std=np.full(N, np.nan),
                asym=np.full(N, np.nan), lateral=np.zeros(N), center=np.full(N, np.nan), flank=np.full(N, np.nan))
    for lat in laterals:
        o = lat * native_px
        cr = seg_r + o * nr[:, None]; cc = seg_c + o * nc[:, None]
        cen = _interp(img_f, w, cr, cc)
        fl_l, fl_r = [], []
        for d in flanks:
            dd = d * native_px
            fl_l.append(_interp(img_f, w, cr + dd * nr[:, None], cc + dd * nc[:, None]))
            fl_r.append(_interp(img_f, w, cr - dd * nr[:, None], cc - dd * nc[:, None]))
        fl_l = np.concatenate(fl_l, 1); fl_r = np.concatenate(fl_r, 1)
        fl = np.concatenate([fl_l, fl_r], 1)
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            cov = np.isfinite(cen).sum(1) / np.maximum(fin.sum(1), 1)
            fcov = np.isfinite(fl).sum(1) / np.maximum(2 * len(flanks) * fin.sum(1), 1)
            mc = np.nanmean(cen, 1); mf = np.nanmean(fl, 1)
            f = mc - mf
            sd = np.nanstd(fl, 1)
            asym = np.nanmean(fl_l, 1) - np.nanmean(fl_r, 1)
        take = np.isfinite(f) & (~np.isfinite(best["f"]) | (f < best["f"]))
        for k, v in (("f", f), ("cover", cov), ("flank_cover", fcov), ("flank_std", sd), ("asym", asym),
                     ("center", mc), ("flank", mf)):
            best[k] = np.where(take, v, best[k])
        best["lateral"] = np.where(take, lat, best["lateral"])
    best["angle"] = angle
    best["length_px"] = L
    return best


# --------------------------------------------------------------------------------------------- blind line census
def _line_kernels(length_px, angle_deg, native_px, flanks=(2, 3, 4)):
    """(line - left flank) and (line - right flank) kernels; the census uses max of the two (trough form, as S1)."""
    half = int(np.ceil(length_px / 2 + max(flanks) * native_px + 2))
    y, x = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
    a = np.radians(angle_deg)
    u = x * np.cos(a) + y * np.sin(a)          # along the line (image x = col, y = row)
    v = -x * np.sin(a) + y * np.cos(a)         # across
    along = np.abs(u) <= length_px / 2
    line = along & (np.abs(v) <= 0.5 * native_px)
    out = []
    for sgn in (1, -1):
        fl = along & (sgn * v >= (min(flanks) - 0.5) * native_px) & (sgn * v <= (max(flanks) + 0.5) * native_px)
        k = np.zeros_like(x)
        k[line] = 1.0 / line.sum()
        k[fl] = -1.0 / fl.sum()
        out.append(k)
    return out


def _fast_nanmedian(x, size):
    """Median filter that ignores NaN approximately: NaNs are replaced by the global median first (C speed)."""
    fill = np.nanmedian(x) if np.isfinite(x).any() else 0.0
    return ndi.median_filter(np.where(np.isfinite(x), x, fill), size=size, mode="nearest")


def local_robust_norm(F, valid, win_px):
    d = max(1, win_px // 10)
    Fs = np.where(valid, F, np.nan)[::d, ::d]
    med = _fast_nanmedian(Fs, 11)
    mad = _fast_nanmedian(np.abs(Fs - med), 11) * 1.4826
    up = lambda m: ndi.zoom(np.where(np.isfinite(m), m, np.nanmedian(m)), (F.shape[0] / m.shape[0], F.shape[1] / m.shape[1]), order=1)[: F.shape[0], : F.shape[1]]
    return (F - up(med)) / np.maximum(up(mad), 1e-3)


def linear_census(img, observable, native_px, length_native=6, angles=range(0, 180, 15), z_thr=-5.0,
                  win_km=150.0, pixel_km=2.7, backend="builtin"):
    """Oriented line matched filter (line minus flanks). Returns zmin map, angle map, candidate list."""
    if backend == "mh370detect":
        import mh370detect  # noqa: F401  (interface documented in module docstring)
        F, A = mh370detect.line_filter_map(img, length_native * native_px, list(angles))
    else:
        filled = np.where(observable & np.isfinite(img), img, np.nan)
        med = np.nanmedian(filled)
        filled = np.where(np.isfinite(filled), filled, med).astype(np.float32)
        F = None; A = None
        for a in angles:
            kl, kr = _line_kernels(length_native * native_px, a, native_px)
            r = np.maximum(ndi.convolve(filled, kl, mode="nearest"), ndi.convolve(filled, kr, mode="nearest"))
            if F is None:
                F, A = r, np.full(r.shape, a, np.float32)
            else:
                m = r < F; F = np.where(m, r, F); A = np.where(m, a, A)
    cov = ndi.uniform_filter(observable.astype(float), size=int(max(3, 4 * native_px)))
    valid = observable & (cov > 0.8)
    z = local_robust_norm(F, valid, int(win_km / pixel_km))
    z = np.where(valid, z, np.nan)
    zf = np.nan_to_num(z, nan=99.0)
    nms = int(max(3, 3 * native_px)) | 1
    mn = (zf == ndi.minimum_filter(zf, size=nms)) & (zf <= z_thr)
    rr, cc = np.nonzero(mn)
    cands = [dict(row=int(r), col=int(c), z=float(z[r, c]), angle=float(A[r, c])) for r, c in zip(rr, cc)]
    return z, A, cands


def point_census(vis, valid, native_px, z_thr=6.0, win_native=15, max_area_native=4, backend="builtin"):
    """E12-style point-source detector on the visible channel."""
    x = np.where(valid & np.isfinite(vis), vis, np.nan)
    win = int(max(5, win_native * native_px)) | 1
    d = max(1, win // 10)
    xs = x[::d, ::d]
    med = _fast_nanmedian(xs, 11)
    mad = _fast_nanmedian(np.abs(xs - med), 11) * 1.4826
    up = lambda m: ndi.zoom(np.where(np.isfinite(m), m, np.nanmedian(m) if np.isfinite(m).any() else 0), (x.shape[0] / m.shape[0], x.shape[1] / m.shape[1]), order=1)[: x.shape[0], : x.shape[1]]
    b, s = up(med), up(mad)
    s = np.maximum(s, 0.5)   # 6-bit data: MAD can be 0 on dark sea; floor at half a DN
    z = (x - b) / s
    zf = np.nan_to_num(z, nan=-99)
    nms = int(max(3, 2 * native_px)) | 1
    mx = (zf == ndi.maximum_filter(zf, size=nms)) & (zf >= z_thr)
    lab, n = ndi.label(zf >= 3)
    sizes = ndi.sum(np.ones_like(zf), lab, index=np.arange(1, n + 1)) if n else np.array([])
    out = []
    for r, c in np.argwhere(mx):
        a = sizes[lab[r, c] - 1] if lab[r, c] > 0 else 1
        if a <= max_area_native * native_px ** 2 * 2:
            out.append(dict(row=int(r), col=int(c), z=float(z[r, c]), area_px=int(a)))
    return z, out
