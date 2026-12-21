"""Propagator: lateral modes, exact leg-end events, turn physics, fuel/MEFE, EOF, validity flags, batching."""
import numpy as np
import pytest

from tests.core.conftest import one
from mh370engine.api import Leg, TrajectoryParams
from mh370engine.physics.geo import hms, gc_dist, gc_bearing, gc_dest, NM
from mh370engine.traj.propagator import (FLAG_MMO, FLAG_ALT, FLAG_MEFE, FLAG_IMPACT, FLAG_NO_FUEL_MODEL,
                                         FLAG_ATM_OUTSIDE)

T0 = hms(18, 22, 12)


def test_ctt_holds_track_in_wind(prop):
    legs = [Leg('CTT', 200.0, 'MACH', 0.8, 10668.0, 5.0, np.inf)]
    _, h = one(prop, legs, T0, 0.0, 95.0, 10668.0, 200.0, grid=T0 + np.arange(0, 7201, 600))
    assert np.allclose(h.trk[1:, 0], 200.0, atol=0.05)
    assert np.all(np.abs(((h.hdg[1:, 0] - 200.0) + 180) % 360 - 180) < 10)   # wind correction angle exists but small


def test_cth_holds_heading(prop):
    legs = [Leg('CTH', 180.0, 'MACH', 0.8, 10668.0, 5.0, np.inf)]
    _, h = one(prop, legs, T0, 0.0, 95.0, 10668.0, 180.0, grid=T0 + np.arange(0, 3601, 600))
    assert np.allclose(h.hdg[1:, 0], 180.0, atol=0.05)


def test_lnav_follows_great_circle(prop):
    lat0, lon0 = 0.0, 95.0
    legs = [Leg('LNAV', 190.0, 'MACH', 0.82, 10668.0, 5.0, np.inf)]
    _, h = one(prop, legs, T0, lat0, lon0, 10668.0, 190.0, grid=T0 + np.arange(0, 4 * 3600 + 1, 1800))
    # cross-track distance from the great circle (lat0, lon0, 190) stays below 0.5 km
    R = 6371.0088
    for k in range(1, h.t.size):
        d13 = gc_dist(lat0, lon0, h.lat[k, 0], h.lon[k, 0]) / 1e3 / R
        th13 = np.radians(gc_bearing(lat0, lon0, h.lat[k, 0], h.lon[k, 0])); th12 = np.radians(190.0)
        xt = np.arcsin(np.sin(d13) * np.sin(th13 - th12)) * R
        assert abs(xt) < 0.5


def test_lnav_offset(prop):
    legs = [Leg('LNAV', 180.0, 'MACH', 0.82, 10668.0, 5.0, np.inf, 25.0, 0, 15 * NM)]
    _, h = one(prop, legs, T0, 0.0, 95.0, 10668.0, 180.0, grid=T0 + np.array([0, 3600.0]))
    # 15 NM right of a southbound great circle = west
    assert abs((95.0 - h.lon[-1, 0]) * 111.195 - 15 * 1.852) < 1.0


def test_leg_end_exact_and_turn_radius(prop):
    """A 90 deg right turn at the leg end: the turn starts exactly at t_end and its radius is V^2/(g tan(bank))."""
    tend = T0 + 600.0
    legs = [Leg('CTH', 0.0, 'MACH', 0.8, 10668.0, 5.0, tend), Leg('CTH', 90.0, 'MACH', 0.8, 10668.0, 5.0, np.inf, 25.0, 1)]
    g = np.r_[T0, np.arange(tend - 20, tend + 400, 1.0)]
    _, h = one(prop, legs, T0, -60.0, 95.0, 10668.0, 0.0, grid=g)        # outside the cube: no wind (ISA)
    assert (h.flags[0] & FLAG_ATM_OUTSIDE)
    k = np.searchsorted(h.t, tend)
    assert abs(h.hdg[k, 0] - 0.0) < 1e-6 and h.hdg[k + 1, 0] > 0.1          # turn starts exactly at t_end
    tas = h.tas[k + 5, 0]
    rate = np.degrees(9.80665 * np.tan(np.radians(25.0)) / tas)
    assert abs((h.hdg[k + 60, 0] - h.hdg[k, 0]) / 60.0 - rate) < 0.01 * rate
    assert np.allclose(np.abs(h.bank[k + 5:k + 60, 0]), 25.0)


def test_left_forced_turn(prop):
    legs = [Leg('CTH', 296.0, 'MACH', 0.8, 10668.0, 5.0, T0 + 300), Leg('CTH', 186.0, 'MACH', 0.8, 10668.0, 5.0, np.inf, 25.0, -1)]
    _, h = one(prop, legs, T0, -60.0, 95.0, 10668.0, 296.0, grid=np.r_[T0, T0 + 330.0, T0 + 1200])
    assert 186.0 < h.hdg[1, 0] < 296.0        # turning left (decreasing heading)
    assert abs(h.hdg[2, 0] - 186.0) < 1e-6


def test_hold_stays_local(prop):
    legs = [Leg('HOLD', 90.0, 'MACH', 0.6, 6000.0, 5.0, np.inf, 25.0)]
    _, h = one(prop, legs, T0, 0.0, 95.0, 6000.0, 90.0, grid=T0 + np.arange(0, 3601, 60))
    d = gc_dist(0.0, 95.0, h.lat[:, 0], h.lon[:, 0])
    assert d.max() < 150e3                          # racetrack + intercept stays within ~100 km of the fix


def test_tier1_fuel_mefe_and_eof(prop):
    legs = [Leg('CTT', 185.85, 'MACH', 0.775, 26000 * 0.3048, 0.0, np.inf)]
    t0 = hms(18, 55, 37.06)
    _, h = one(prop, legs, t0, 5.36855, 94.12915, 26000 * 0.3048, 185.85, fuel0=30000.0,
               grid=np.arange(t0, hms(0, 40, 0, 8), 60.0), tier=1)
    assert h.flags[0] & FLAG_MEFE and h.flags[0] & FLAG_IMPACT
    assert 82000 < h.t_exhaust[0] < 84000            # E10 viirs_fuel_check: exhaustion ~22:45-23:18 for this case
    assert h.t_impact[0] > h.t_exhaust[0]
    k = np.searchsorted(h.t, h.t_exhaust[0])
    assert np.all(h.fuel[k:, 0] == 0.0) and np.all(h.engines[k:, 0] == 0)
    assert np.all(np.diff(h.fuel[:k, 0]) <= 0)
    # glide/spiral range after MEFE is bounded (L/D 17 from FL260 -> < 150 km)
    i = np.searchsorted(h.t, h.t_impact[0])
    assert gc_dist(h.lat[k, 0], h.lon[k, 0], h.lat[-1, 0], h.lon[-1, 0]) < 150e3


def test_tier2_flameout_order(prop):
    legs = [Leg('CTT', 186.0, 'MACH', 0.8, 11000.0, 5.0, np.inf)]
    _, h = one(prop, legs, T0, 6.5, 96.3, 11000.0, 186.0, fuel0=3000.0, nuis={'eof_imbalance': 400.0},
               grid=np.arange(T0, T0 + 3 * 3600, 60.0), tier=2)
    assert h.t_flameout1[0] < h.t_exhaust[0] < h.t_impact[0]
    k1 = np.searchsorted(h.t, h.t_flameout1[0]) + 1
    assert h.engines[k1, 0] == 1


def test_validity_flags(prop):
    legs = [Leg('CTT', 186.0, 'MACH', 0.89, 11000.0, 5.0, np.inf)]
    _, h = one(prop, legs, T0, 6.5, 96.3, 11000.0, 186.0, grid=[T0, T0 + 1200], tier=1)
    assert not h.valid[0] and (h.flags[0] & FLAG_MMO) and 'MMO' in h.why[0]
    legs = [Leg('CTT', 186.0, 'MACH', 0.82, 13700.0, 5.0, np.inf)]          # FL450 at 208 t
    _, h = one(prop, legs, T0, 6.5, 96.3, 13700.0, 186.0, grid=[T0, T0 + 1200], tier=1)
    assert not h.valid[0] and (h.flags[0] & FLAG_ALT)
    _, h = one(prop, legs, T0, 6.5, 96.3, 11000.0, 186.0, grid=[T0, T0 + 600], tier=0)
    assert h.flags[0] & FLAG_NO_FUEL_MODEL


def test_batch_consistency_and_late_start(prop):
    """Particles are independent: a batch equals separate runs; a particle starting later is NaN before t0."""
    legs = [Leg(np.array([1, 3]), np.array([190.0, 185.0]), np.array([0, 2]), np.array([0.8, 1.0]),
                np.array([10668.0, 11000.0]), np.array([5.0, 5.0]), np.array([np.inf, np.inf]))]
    prm = TrajectoryParams(t0=np.array([T0, T0 + 600]), lat0=np.array([6.5, 6.0]), lon0=np.array([96.3, 96.0]),
                           alt0=np.array([10668.0, 11000.0]), trk0=np.array([190.0, 185.0]),
                           mass0=np.array([208000.0, 208000.0]), fuel0=np.array([34000.0, 34000.0]), legs=legs)
    g = np.array([T0, T0 + 300, T0 + 3600])
    h = prop.propagate(prm, g, 1)
    assert np.isnan(h.lat[1, 1]) and np.isfinite(h.lat[2, 1])
    _, h0 = one(prop, [Leg('CTT', 190.0, 'MACH', 0.8, 10668.0, 5.0, np.inf)], T0, 6.5, 96.3, 10668.0, 190.0,
                fuel0=34000.0, zfw=174000.0, grid=g, tier=1)
    assert abs(h.lat[-1, 0] - h0.lat[-1, 0]) < 1e-9 and abs(h.fuel[-1, 0] - h0.fuel[-1, 0]) < 1e-6


def test_backward_not_supported(prop):
    prm = TrajectoryParams(t0=np.array([T0]), lat0=np.array([6.5]), lon0=np.array([96.3]), alt0=np.array([1e4]),
                           trk0=np.array([190.0]), mass0=np.array([2e5]), fuel0=np.array([3e4]),
                           legs=[Leg('CTT', 190.0, 'MACH', 0.8, 1e4, 5.0, -np.inf)], direction=-1)
    with pytest.raises(NotImplementedError):
        prop.propagate(prm, np.array([T0 - 600, T0]), 0)
