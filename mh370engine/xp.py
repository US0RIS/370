"""Array-backend switch. Default NumPy; set MH370_XP=cupy to use CuPy where a module opts in.

The core kernels (traj/propagator.py, physics/*) are Numba CPU kernels and do not use this module; observation
models use NumPy. CuPy is not installed in this environment, so `xp` is NumPy here (documented in MODELS.md).
"""
from __future__ import annotations
import os
import numpy as np

BACKEND = 'numpy'
xp = np
if os.environ.get('MH370_XP', '').lower() == 'cupy':
    try:
        import cupy as _cp  # type: ignore
        xp = _cp
        BACKEND = 'cupy'
    except Exception:          # not installed / no GPU: stay on NumPy
        xp = np


def asnumpy(a):
    return a.get() if hasattr(a, 'get') else np.asarray(a)
