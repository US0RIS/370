"""Small statistics helpers."""
import numpy as np


def wilson(k, n, z=1.96):
    """Wilson score interval for k successes in n trials -> (p, lo, hi)."""
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(0.0, c - h), min(1.0, c + h))


def fmt(k, n):
    p, lo, hi = wilson(k, n)
    return f'{k}/{n} = {p:.3f} [{lo:.3f}, {hi:.3f}]' if n else '0/0'


def corrected(p_ac, p_fp):
    """Detection probability corrected for chance coincidences: (p_ac - p_fp)/(1 - p_fp)."""
    return (p_ac - p_fp) / (1 - p_fp) if p_fp < 1 else np.nan


def null_posterior_factor(p_det, prior_in_region=1.0):
    """Posterior probability that the target was in the imaged region after a null result,
    P(in | null) = pi (1 - p_det) / (pi (1 - p_det) + (1 - pi))."""
    pi = prior_in_region
    return pi * (1 - p_det) / (pi * (1 - p_det) + (1 - pi))


def table(rows, key, det_key='det'):
    """{stratum: (k, n)} from a list of dicts."""
    out = {}
    for r in rows:
        s = key(r)
        if s is None:
            continue
        k, n = out.get(s, (0, 0))
        out[s] = (k + int(bool(r.get(det_key))), n + 1)
    return dict(sorted(out.items(), key=lambda x: str(x[0])))
