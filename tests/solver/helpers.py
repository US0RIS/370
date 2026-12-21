"""Synthetic problems on the TEST DOUBLES (tests/solver/fakes.py)."""
import numpy as np
from tests.solver import fakes
from mh370engine.solver.program import ProgramSpace, Program
from mh370engine.solver.problem import Problem

BASE = {'start': {'lat': {'dist': 'normal', 'mu': 0, 'sd': 0.02}, 'lon': {'dist': 'normal', 'mu': 0, 'sd': 0.02}, 'alt': 10000.0,
                  'trk': {'dist': 'uniform', 'lo': 150, 'hi': 210}, 'mass': 200000.0, 'fuel': 40000.0},
        'max_events': 4, 'changes_per_hour': 0.5, 'lateral_modes': {'CTT': 1},
        'leg0_lat_param': {'dist': 'uniform', 'lo': 150, 'hi': 210}, 'alt': 10000.0, 'vs': 5.0,
        'change_types': {'course': 0.8, 'speed': 0.2}}


def space(t_end=4 * 3600.0, **over):
    c = {**BASE, **over}
    return ProgramSpace.from_config(c, 0.0, t_end)


def truth_program(E=4, course2=230.0, t_turn=5400.0, mach=0.8):
    return Program.from_dicts([{'start': dict(lat=0, lon=0, alt=10000, trk=180, mass=2e5, fuel=4e4),
                                'leg0': dict(lat_mode='CTT', lat_param=180, spd_mode='MACH', spd_param=mach, alt_tgt=10000, vs=5,
                                             bank=25, turn_dir=0),
                                'events': [{'tau': t_turn, 'type': 'course', 'val': course2, 'bank': 25}]}], E)


def synthetic_obs(sp, truth, times, sigma=5000.0, noise_deg=0.02, seed=5, mode='prob'):
    prop = fakes.KinematicPropagator(substep=30.0)
    pb0 = Problem(sp, prop, [], fakes.make_models())
    h = pb0.propagate(truth, max(times))
    s = h.at(times)
    rng = np.random.default_rng(seed)
    return [fakes.pos_obs(f'P{int(t)}', t, s['lat'][i, 0] + rng.normal(0, noise_deg), s['lon'][i, 0] + rng.normal(0, noise_deg), sigma, mode=mode)
            for i, t in enumerate(times)], s


def problem(sp, obs, substep=30.0, dt=60.0):
    return Problem(sp, fakes.KinematicPropagator(substep=substep), obs, fakes.make_models(), dt=dt)
