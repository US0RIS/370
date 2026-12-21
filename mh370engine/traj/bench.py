"""Propagator benchmark: particle-hours of flight per second (Tier 0/1/2).

    python -m mh370engine.traj.bench [N] [hours] [threads]

Scenario: N particles start at the 18:22:12 radar fix region with a 3-leg program (offset NW leg, turn south
with a forced left turn, constant true track / LNAV mix, random Mach/FL/LRC), propagated for `hours` with the
default 10 s step and an output grid of one point per 10 minutes. Reported: wall time and particle-hours/s
(first call excluded: it includes Numba compilation or cache loading).
"""
from __future__ import annotations
import sys, time
import numpy as np
import numba as nb

from ..api import Leg, TrajectoryParams
from ..physics.geo import hms, FT
from ..physics.b777 import mass_state_1822
from .propagator import LegPropagator


def scenario(n, rng, hours=7.0):
    t0 = hms(18, 22, 12)
    lat0 = 6.58 + 0.02 * rng.standard_normal(n); lon0 = 96.34 + 0.02 * rng.standard_normal(n)
    fl = rng.uniform(300, 400, n); alt = fl * 100 * FT
    mass0, fuel0 = mass_state_1822(n, rng)
    lat_mode = rng.choice([0, 1, 2, 3], n)
    legs = [Leg('CTT', 296.0 + rng.normal(0, 2, n), 'MACH', rng.uniform(0.78, 0.84, n), alt, 5.0,
                t0 + rng.uniform(300, 900, n)),
            Leg(lat_mode, rng.uniform(175, 200, n), rng.choice([0, 2], n), np.where(rng.random(n) < 0.5, 1.0, 0.82),
                alt, 5.0, t0 + hours * 3600.0, bank=25.0, turn_dir=-1)]
    nuis = dict(pda=rng.normal(0.015, 0.01, n))
    return TrajectoryParams(t0=np.full(n, t0), lat0=lat0, lon0=lon0, alt0=alt, trk0=np.full(n, 296.0),
                            mass0=mass0, fuel0=fuel0, legs=legs, nuisance=nuis), t0


def run(n=100000, hours=7.0, threads=None, tiers=(0, 1, 2), prop=None, seed=1):
    if threads:
        nb.set_num_threads(threads)
    prop = prop or LegPropagator()
    rng = np.random.default_rng(seed)
    prm, t0 = scenario(n, rng, hours)
    grid = t0 + np.arange(0, hours * 3600 + 1, 600.0)
    small, _ = scenario(64, rng, 0.2)
    res = {}
    for tier in tiers:
        prop.propagate(small, grid[:3], tier=tier)          # compile / cache load
        t = time.perf_counter(); h = prop.propagate(prm, grid, tier=tier); dtw = time.perf_counter() - t
        res[tier] = dict(n=n, hours=hours, wall_s=dtw, particle_hours_per_s=n * hours / dtw,
                         frac_valid=float(h.valid.mean()), threads=nb.get_num_threads())
    return res


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    hrs = float(sys.argv[2]) if len(sys.argv) > 2 else 7.0
    th = int(sys.argv[3]) if len(sys.argv) > 3 else None
    for k, v in run(n, hrs, th).items():
        print(f"tier {k}: N={v['n']} {v['hours']} h  wall {v['wall_s']:.2f} s  "
              f"{v['particle_hours_per_s']:.3g} particle-h/s  threads={v['threads']}  valid={v['frac_valid']:.3f}")
