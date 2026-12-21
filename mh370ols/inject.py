"""Synthetic signal injection (contrails in TIR, point sources in the visible) into real backgrounds.

Contrail model (FREEZE §6): a line of width w_km and given ground locus (image coordinates), effective 11-um
absorption optical depth tau (emissivity e = 1 - exp(-tau)), temperature T_c. The pixel response is a Gaussian with
FWHM = native resolution, so the fill fraction at cross-line distance d is
    f(d) = w * exp(-d^2 / 2 s^2) / (s sqrt(2 pi)),   s = native_km / 2.355.
The along-line ends are tapered by the same Gaussian. The pixel BT is the single-layer radiance mix
(calib.mixed_bt), requantised to the 8-bit OLS step (0.47 K) on the original DN lattice.
"""
from __future__ import annotations

import numpy as np

from . import calib


def _seg_distance(rr, cc, r_pts, c_pts, row_km, col_km):
    """Distance (km) of pixel centres (rr, cc) to the polyline (r_pts, c_pts), plus along-line overshoot (km)."""
    P = np.stack([rr.ravel() * row_km, cc.ravel() * col_km], 1)
    Q = np.stack([r_pts * row_km, c_pts * col_km], 1)
    Q = Q[np.isfinite(Q).all(1)]
    best = np.full(len(P), np.inf); over = np.full(len(P), np.inf); bestd = np.full(len(P), np.inf)
    for a, b in zip(Q[:-1], Q[1:]):
        ab = b - a; L2 = max((ab ** 2).sum(), 1e-12)
        u = ((P - a) @ ab) / L2
        uc = np.clip(u, 0, 1)
        d = np.linalg.norm(P - (a + uc[:, None] * ab), axis=1)
        perp = np.abs((P - a) @ np.array([-ab[1], ab[0]])) / np.sqrt(L2)
        ov = np.maximum(0, np.maximum(-u, u - 1)) * np.sqrt(L2)
        take = d < bestd
        bestd = np.where(take, d, bestd); best = np.where(take, perp, best); over = np.where(take, ov, over)
    return best.reshape(rr.shape), over.reshape(rr.shape)


def inject_contrail(tb, r_pts, c_pts, pixel_km, native_km, tau, width_km=0.1, T_c=220.0, row_km=None, col_km=None,
                    requantize=True, offset=190.0, scale=120.0 / 255.0):
    """Return a copy of tb with a contrail injected along (r_pts, c_pts) (image coordinates)."""
    row_km = row_km or pixel_km; col_km = col_km or pixel_km
    out = tb.copy()
    fin = np.isfinite(r_pts) & np.isfinite(c_pts)
    if fin.sum() < 2:
        return out
    s = native_km / 2.355
    pad = int(np.ceil(3 * s / min(row_km, col_km))) + 2
    r0 = int(max(np.floor(np.nanmin(r_pts)) - pad, 0)); r1 = int(min(np.ceil(np.nanmax(r_pts)) + pad + 1, tb.shape[0]))
    c0 = int(max(np.floor(np.nanmin(c_pts)) - pad, 0)); c1 = int(min(np.ceil(np.nanmax(c_pts)) + pad + 1, tb.shape[1]))
    if r1 <= r0 or c1 <= c0:
        return out
    rr, cc = np.mgrid[r0:r1, c0:c1].astype(float)
    d, ov = _seg_distance(rr, cc, r_pts[fin], c_pts[fin], row_km, col_km)
    f = width_km * np.exp(-d ** 2 / (2 * s ** 2)) / (s * np.sqrt(2 * np.pi)) * np.exp(-ov ** 2 / (2 * s ** 2))
    e = f * (1 - np.exp(-tau))
    bg = out[r0:r1, c0:c1]
    new = calib.mixed_bt(np.where(np.isfinite(bg), bg, 280.0), T_c, e)
    if requantize:
        new = offset + scale * np.round((new - offset) / scale)
    out[r0:r1, c0:c1] = np.where(np.isfinite(bg), new, bg).astype(out.dtype)
    return out


def inject_point(vis, r, c, amp_dn, native_px, requantize=True, vmax=63):
    """Gaussian point source of peak amplitude amp_dn (DN above background), FWHM = 1 native pixel."""
    out = vis.copy()
    s = native_px / 2.355
    pad = int(np.ceil(4 * s)) + 1
    r0, r1 = max(int(r) - pad, 0), min(int(r) + pad + 1, vis.shape[0])
    c0, c1 = max(int(c) - pad, 0), min(int(c) + pad + 1, vis.shape[1])
    rr, cc = np.mgrid[r0:r1, c0:c1]
    add = amp_dn * np.exp(-((rr - r) ** 2 + (cc - c) ** 2) / (2 * s ** 2))
    v = out[r0:r1, c0:c1] + add
    if requantize:
        v = np.clip(np.round(v), 0, vmax)
    out[r0:r1, c0:c1] = np.where(np.isfinite(out[r0:r1, c0:c1]), v, out[r0:r1, c0:c1])
    return out


def contrail_peak_dT(T_bg, tau, width_km=0.1, native_km=2.7, T_c=220.0):
    """Analytic peak BT depression (K) at the line centre, before quantisation (for reporting)."""
    s = native_km / 2.355
    f = width_km / (s * np.sqrt(2 * np.pi))
    return T_bg - calib.mixed_bt(T_bg, T_c, f * (1 - np.exp(-tau)))
