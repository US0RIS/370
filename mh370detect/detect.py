"""Sensor-agnostic detectors (frozen definitions: experiments/E15_detectability/FREEZE.md).

All functions take plain numpy arrays. Swath-specific geometry is passed in by the caller, so the DMSP OLS pipeline
(E16) can reuse them on its own arrays (e.g. point_source on OLS VIS, contrail_line on OLS TIR).
"""
import numpy as np
from scipy import ndimage as ndi

MAD_K = 1.4826


def robust_bg(chip, excl=9):
    """Median and 1.4826*MAD of a chip excluding its central excl x excl block."""
    c = chip.astype(float).copy()
    n0, n1 = c.shape
    r0, c0 = n0 // 2, n1 // 2
    h = excl // 2
    c[r0 - h:r0 + h + 1, c0 - h:c0 + h + 1] = np.nan
    v = c[np.isfinite(c)]
    if v.size < 50:
        return np.nan, np.nan
    b = np.median(v)
    return float(b), float(MAD_K * np.median(np.abs(v - b)))


def point_source(img, r, c, win=41, excl=9, box=2, zthr=6.0, max_area=12, sign=+1):
    """D1. z-score point-source test at pixel (r, c). sign=+1 bright, -1 dark.
    Returns dict(z_max, dr, dc, area, point_like, det, b, s, excess_sum) or None near edges."""
    h = win // 2
    if r - h < 0 or c - h < 0 or r + h + 1 > img.shape[0] or c + h + 1 > img.shape[1]:
        return None
    chip = img[r - h:r + h + 1, c - h:c + h + 1]
    b, s = robust_bg(chip, excl)
    if not np.isfinite(s) or s <= 0:
        return None
    z = sign * (chip - b) / s
    zc = z[h - box:h + box + 1, h - box:h + box + 1]
    if not np.isfinite(zc).any():
        return None
    k = np.unravel_index(np.nanargmax(zc), zc.shape)
    zmax = float(zc[k])
    pr, pc = h - box + k[0], h - box + k[1]
    lab, _ = ndi.label(np.nan_to_num(z, nan=-99) >= 3, structure=np.ones((3, 3)))
    L = lab[pr, pc]
    area = int((lab == L).sum()) if L > 0 else 0
    exc = float(np.nansum((chip - b)[lab == L])) if L > 0 else 0.0
    pl = 0 < area <= max_area
    return dict(z_max=zmax, dr=int(pr - h), dc=int(pc - h), area=area, point_like=bool(pl),
                det=bool(zmax >= zthr and pl), b=b, s=s, excess_sum=exc)


def regrid_nn(chip, lat, lon, cell_deg=15 / 3600):
    """Nearest-neighbour resample of a swath chip onto a regular lat/lon grid (EOG-like 15" product)."""
    from scipy.spatial import cKDTree
    la0 = np.nanmean(lat)
    x = lon * np.cos(np.radians(la0)); y = lat
    ok = np.isfinite(chip) & np.isfinite(lat)
    t = cKDTree(np.stack([x[ok], y[ok]], -1))
    gl = np.arange(np.nanmax(lat) - cell_deg / 2, np.nanmin(lat), -cell_deg)
    go = np.arange(np.nanmin(lon) + cell_deg / 2, np.nanmax(lon), cell_deg)
    GO, GL = np.meshgrid(go, gl)
    d, i = t.query(np.stack([GO.ravel() * np.cos(np.radians(la0)), GL.ravel()], -1))
    out = chip[ok][i].reshape(GL.shape).astype(float)
    pix = np.sqrt(np.nanmedian(np.diff(np.sort(x[ok]))) ** 2)  # unused guard
    out[(d > 1.5 * cell_deg).reshape(GL.shape)] = np.nan   # outside the chip footprint
    return out, gl, go


def census_grid(G, gl, go, la, lo, win=41, zthr=6.0, max_area=12, match_km=2.0):
    """D2. E12 census detector on a gridded image G (rows=lat desc, cols=lon), evaluated near (la, lo):
    3x3 local maxima with z>=zthr, z from 41x41-cell median/MAD centred on each cell, component (z>=3) <= max_area,
    nearest such detection within match_km. Returns dict(z_best, det, dist_km) (z_best = max z within match_km)."""
    from .geo import gc_dist_km
    i0 = int(np.argmin(np.abs(gl - la))); j0 = int(np.argmin(np.abs(go - lo)))
    h = win // 2
    R = int(np.ceil(match_km / 0.46)) + 2
    zs = np.full((2 * R + 1, 2 * R + 1), np.nan)
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            i, j = i0 + a, j0 + b
            if i - h < 0 or j - h < 0 or i + h + 1 > G.shape[0] or j + h + 1 > G.shape[1]:
                continue
            w = G[i - h:i + h + 1, j - h:j + h + 1]
            v = w[np.isfinite(w)]
            if v.size < 200:
                continue
            m = np.median(v); s = MAD_K * np.median(np.abs(v - m))
            if s > 0 and np.isfinite(G[i, j]):
                zs[a + R, b + R] = (G[i, j] - m) / s
    if not np.isfinite(zs).any():
        return None
    zf = np.nan_to_num(zs, nan=-99)
    mx = (zf == ndi.maximum_filter(zf, size=3)) & (zf >= zthr)
    lab, n = ndi.label(zf >= 3, structure=np.ones((3, 3)))
    best = dict(z_best=float(np.nanmax(zs[R - 4:R + 5, R - 4:R + 5])) if np.isfinite(zs[R - 4:R + 5, R - 4:R + 5]).any() else float('nan'),
                det=False, dist_km=None)
    for (a, b) in np.argwhere(mx):
        area = (lab == lab[a, b]).sum()
        if area > max_area:
            continue
        d = float(gc_dist_km(la, lo, gl[i0 + a - R], go[j0 + b - R]))
        if d <= match_km and (best['dist_km'] is None or d < best['dist_km']):
            best.update(det=True, dist_km=d, z_det=float(zs[a, b]))
    return best


def line_stat(sample, pts_main, pts_side_a, pts_side_b):
    """Mean of sample(main) minus mean of the two side lines. sample: callable (lat[], lon[]) -> values."""
    m = np.nanmean(sample(*pts_main)); sa = np.nanmean(sample(*pts_side_a)); sb = np.nanmean(sample(*pts_side_b))
    return float(m - np.nanmean([sa, sb]))


def contrail_test(sample, lat0, lon0, track, d_from=1.0, d_to=15.0, side_km=4.0, step_km=0.375,
                  shift=(0.0, 0.0), dthr=-1.0, zthr=-3.0, n_ctrl=36, excl_deg=15.0):
    """D3(b). Contrail line statistic behind an aircraft at apparent point (lat0, lon0) with ground track `track`.
    shift is unused (apparent point already includes parallax; contrail at aircraft height shares it).
    Control lines: n_ctrl rotations in 360/n_ctrl steps through the same point, excluding |angle - (track+180)| < excl_deg.
    Returns dict(dBT, z, det, ctrl_med, ctrl_sig)."""
    from .geo import gc_dest
    d = np.arange(d_from, d_to + 1e-9, step_km)

    def lines(brg):
        la, lo = gc_dest(lat0, lon0, brg, d)
        sa = gc_dest(la, lo, brg + 90, side_km); sb = gc_dest(la, lo, brg - 90, side_km)
        return (la, lo), sa, sb
    back = (track + 180) % 360
    s_main = line_stat(sample, *lines(back))
    ctrl = []
    for k in range(n_ctrl):
        a = k * 360.0 / n_ctrl
        if abs(((a - back) + 180) % 360 - 180) < excl_deg:
            continue
        ctrl.append(line_stat(sample, *lines(a)))
    ctrl = np.array(ctrl); ctrl = ctrl[np.isfinite(ctrl)]
    if ctrl.size < 10 or not np.isfinite(s_main):
        return None
    med = np.median(ctrl); sig = MAD_K * np.median(np.abs(ctrl - med))
    z = (s_main - med) / sig if sig > 0 else np.nan
    return dict(dBT=s_main, z=float(z), det=bool(s_main <= dthr and z <= zthr), ctrl_med=float(med), ctrl_sig=float(sig))


def ols_degrade(bt, px_km=0.375, fwhm_km=2.7, out_km=2.7, lo=190.0, hi=310.0, noise_k=0.5, rng=None):
    """Degrade a fine thermal image to DMSP OLS 'smooth' TIR: Gaussian PSF (FWHM 2.7 km), 2.7 km sampling,
    8-bit quantisation over lo..hi K, additive Gaussian noise. Returns (img_degraded, stride_px).
    The degraded image keeps the original pixel grid (each block holds its sample) so callers can sample it with
    the fine geolocation."""
    rng = rng or np.random.default_rng(0)
    sig = fwhm_km / 2.3548 / px_km
    x = np.where(np.isfinite(bt), bt, np.nanmedian(bt))
    sm = ndi.gaussian_filter(x, sig)
    stride = max(int(round(out_km / px_km)), 1)
    smp = sm[stride // 2::stride, stride // 2::stride]
    smp = smp + rng.normal(0, noise_k, smp.shape)
    q = (hi - lo) / 255.0
    smp = lo + np.clip(np.round((smp - lo) / q), 0, 255) * q
    out = np.kron(smp, np.ones((stride, stride)))[:bt.shape[0], :bt.shape[1]]
    if out.shape != bt.shape:
        pad = np.full(bt.shape, np.nan); pad[:out.shape[0], :out.shape[1]] = out; out = pad
    out[~np.isfinite(bt)] = np.nan
    return out.astype(np.float32), stride


def cloud_flag(bt_chip, bt_at, abs_k=270.0, rel_k=6.0):
    """Simple thermal cloud flag: BT at the point < 270 K or < 95th percentile of the chip - 6 K."""
    v = bt_chip[np.isfinite(bt_chip)]
    if v.size == 0 or not np.isfinite(bt_at):
        return None
    return bool(bt_at < abs_k or bt_at < np.percentile(v, 95) - rel_k)
