"""Shared fixtures for the core (physics / traj / obs / evidence) tests. Run from the repo root: pytest tests/core"""
import os
import sys
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


@pytest.fixture(scope='session')
def prop():
    from mh370engine.traj.propagator import LegPropagator
    return LegPropagator()


@pytest.fixture(scope='session')
def src_modules():
    """Import the E01-validated originals from src/ (they use cwd-relative paths)."""
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    cwd = os.getcwd(); os.chdir(ROOT)
    import satcom, data_io, flight  # noqa
    yield satcom, data_io, flight
    os.chdir(cwd)


def one(prop, legs, t0, lat0, lon0, alt0, trk0, fuel0=30000.0, zfw=174369.0, grid=None, tier=0, n=1, nuis=None):
    from mh370engine.api import TrajectoryParams
    f = lambda x: np.full(n, float(x))
    prm = TrajectoryParams(t0=f(t0), lat0=f(lat0), lon0=f(lon0), alt0=f(alt0), trk0=f(trk0), mass0=f(zfw + fuel0),
                           fuel0=f(fuel0), legs=legs, nuisance=nuis or {})
    return prm, prop.propagate(prm, np.asarray(grid, float), tier)
