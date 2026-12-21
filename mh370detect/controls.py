"""Negative-control generators."""
import numpy as np


def same_column_points(gran, row, col, n=5, min_off=40, col_jit=10, margin=25, ok=None, rng=None, tries=200):
    """N1: n control pixels in the same granule, same scan column +-col_jit (same view zenith), at least
    min_off rows away along track, at least `margin` pixels from every edge, passing ok(row, col) -> bool."""
    rng = rng or np.random.default_rng(row * 7919 + col)
    nr, nc = gran.lat.shape
    out = []
    for _ in range(tries):
        r = int(rng.integers(margin, nr - margin))
        c = int(np.clip(col + rng.integers(-col_jit, col_jit + 1), margin, nc - margin - 1))
        if abs(r - row) < min_off or any(abs(r - a) < 5 and abs(c - b) < 5 for a, b in out):
            continue
        if ok is not None and not ok(r, c):
            continue
        out.append((r, c))
        if len(out) == n:
            break
    return out
