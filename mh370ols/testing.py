"""Helpers for TEST runs on stand-in orbits (never results; FREEZE §7).

`standin_ensemble` moves the E02 ensemble rigidly in time and longitude so that its geometry relative to a test
orbit's pass reproduces the geometry relative to the 2014 target pass. The reference is the time and longitude at
which each ground track crosses `lat_ref`. Passes in the other direction (ascending vs descending) are allowed. The
posterior is then mirrored with respect to the scan order, which is acceptable for a pipeline test.
"""
from __future__ import annotations

import copy

import numpy as np

from . import geometry as g


def crossing(eph, lat_ref, t_lo, t_hi):
    m = (eph.t >= t_lo) & (eph.t <= t_hi)
    t, la, lo = eph.t[m], eph.lat[m], eph.lon[m]
    s = np.sign(la - lat_ref)
    k = np.where(np.diff(s) != 0)[0]
    if not len(k):
        raise ValueError("no crossing of lat_ref in window")
    k = k[0]
    f = (lat_ref - la[k]) / (la[k + 1] - la[k])
    dl = (lo[k + 1] - lo[k] + 180) % 360 - 180
    return t[k] + f * (t[k + 1] - t[k]), lo[k] + f * dl


def standin_ensemble(ens, eph_target, target_window, eph_test, test_window, lat_ref=-20.0):
    t_a, l_a = crossing(eph_target, lat_ref, *target_window)
    t_b, l_b = crossing(eph_test, lat_ref, *test_window)
    e2 = copy.copy(ens)
    e2.t = ens.t + (t_b - t_a)
    e2.lon = (ens.lon + (l_b - l_a) + 180) % 360 - 180
    e2.label = ens.label + f" | TEST stand-in: dt={t_b - t_a:.0f}s dlon={l_b - l_a:.2f}deg"
    shift = dict(dt_s=float(t_b - t_a), dlon_deg=float(((l_b - l_a) + 180) % 360 - 180))
    return e2, shift
