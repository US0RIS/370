"""Resampling: systematic, and family-stratified systematic with minimum quotas (ADR-4).

Family-stratified resampling with weight compensation (proper weighting):
  family masses M_f = sum_{i in f} W_i (W normalised); allocate n_f particles to family f (proportional, with a
  minimum quota for every family whose mass exceeds `mass_floor`, total quota capped at quota_frac * N, largest
  remainder rounding); draw n_f particles inside f by systematic resampling on the within-family weights; give each
  of them weight M_f / n_f. For any test function h, E[sum_i W'_i h(x'_i)] = sum_f M_f * E_f[h] = sum_i W_i h(x_i)
  in expectation, so the particle system stays properly weighted for the same target and the evidence estimate is
  unaffected. Families that receive a quota larger than their proportional share are over-represented in *count*
  but carry proportionally smaller weights.
"""
from __future__ import annotations
import numpy as np


def systematic(rng, w: np.ndarray, n: int) -> np.ndarray:
    w = np.asarray(w, float); s = w.sum()
    if not s > 0: raise ValueError('systematic resampling with zero total weight')
    c = np.cumsum(w / s); c[-1] = 1.0
    u = (rng.random() + np.arange(n)) / n
    return np.searchsorted(c, u, side='left').clip(0, len(w) - 1)


def ess(W: np.ndarray) -> float:
    W = np.asarray(W, float); s = W.sum()
    if not (s > 0 and np.isfinite(s)): return 0.0
    with np.errstate(invalid='ignore', over='ignore'):
        v = float(s * s / np.sum(W * W))
    return v if np.isfinite(v) else 0.0


def allocate(masses: np.ndarray, N: int, min_quota: int, quota_frac: float, mass_floor: float) -> np.ndarray:
    m = np.asarray(masses, float); m = m / m.sum()
    F = len(m)
    elig = np.flatnonzero(m > mass_floor)
    q = np.zeros(F, int)
    if min_quota > 0 and len(elig):
        cap = int(quota_frac * N) // max(min_quota, 1)
        chosen = elig[np.argsort(-m[elig])][:max(cap, 0)]
        q[chosen] = min_quota
    # proportional share of the remaining budget on top of max(quota, proportional)
    n = np.maximum(q, np.floor(m * N).astype(int))
    # largest remainder until sum == N; if quotas overshoot, trim from the largest proportional families
    while n.sum() > N:
        over = np.flatnonzero(n > q); j = over[np.argmax(n[over] - m[over] * N)] if len(over) else np.argmax(n)
        n[j] -= 1
    rem = m * N - n
    k = N - n.sum()
    if k > 0:
        order = np.argsort(-rem)
        order = [j for j in order if m[j] > 0]
        for t in range(k): n[order[t % len(order)]] += 1
    n[m <= 0] = 0
    return n


def family_stratified(rng, W: np.ndarray, fam: np.ndarray, N: int, min_quota: int = 10, quota_frac: float = 0.5,
                      mass_floor: float = 1e-4):
    """Returns (indices (N,), new normalised weights (N,), allocation dict code -> n)."""
    W = np.asarray(W, float); W = W / W.sum()
    codes, inv = np.unique(fam, return_inverse=True)
    M = np.bincount(inv, weights=W, minlength=len(codes))
    n = allocate(M, N, min_quota, quota_frac, mass_floor)
    idx, neww = [], []
    for f in range(len(codes)):
        if n[f] == 0: continue
        members = np.flatnonzero(inv == f)
        sel = members[systematic(rng, W[members], n[f])]
        idx.append(sel); neww.append(np.full(n[f], M[f] / n[f]))
    idx = np.concatenate(idx); neww = np.concatenate(neww)
    return idx, neww / neww.sum(), {codes[f]: int(n[f]) for f in range(len(codes)) if n[f]}
