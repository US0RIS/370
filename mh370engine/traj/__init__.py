"""Trajectory propagation (api.Propagator): LegPropagator (traj/propagator.py)."""
from .propagator import LegPropagator


def make_propagator(**kwargs):
    return LegPropagator(**kwargs)
