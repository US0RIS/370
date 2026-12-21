"""Integration with the REAL core propagator (mh370engine.traj.LegPropagator: ERA5 winds, fuel model).
Observations are still SYNTHETIC test doubles (the real observation models are not used here)."""
import numpy as np
import pytest
from tests.solver import fakes
from mh370engine.solver.program import ProgramSpace, Program
from mh370engine.solver.problem import Problem
from mh370engine.solver.smc import ArcBridgingSMC, SMCConfig
from mh370engine.solver import backward as B

P = pytest.importorskip('mh370engine.traj.propagator')
CFG = {'start': {'lat': {'dist': 'normal', 'mu': 6.6, 'sd': 0.02}, 'lon': {'dist': 'normal', 'mu': 96.3, 'sd': 0.02}, 'alt': 10668.0,
                 'trk': {'dist': 'angle', 'lo': 180, 'hi': 330}, 'fuel': 33500.0, 'mass': {'fuel_plus': 174369.0}},
       'max_events': 4, 'lateral_modes': {'CTT': 1, 'LNAV': 1, 'CTH': 1}, 'speed_modes': {'MACH': 1},
       'leg0_lat_param': {'dist': 'angle', 'lo': 180, 'hi': 330}, 'alt': {'dist': 'uniform', 'lo': 9000, 'hi': 12000}}
T0 = 66132.0


@pytest.fixture(scope='module')
def prop():
    try:
        return P.LegPropagator()
    except Exception as e:      # ERA5 cube / tables missing in this checkout
        pytest.skip(f'real propagator unavailable: {e}')


def _truth():
    return Program.from_dicts([{'start': dict(lat=6.6, lon=96.3, alt=10668, trk=290, mass=174369 + 33500, fuel=33500),
                                'leg0': dict(lat_mode='CTT', lat_param=290, spd_mode='MACH', spd_param=0.82, alt_tgt=10668, vs=5,
                                             bank=25, turn_dir=0),
                                'events': [{'tau': 1800, 'type': 'course', 'val': 190, 'bank': 25}]}], 4)


def test_smc_with_real_propagator_recovers_synthetic_truth(prop):
    sp = ProgramSpace.from_config(CFG, T0, T0 + 3 * 3600)
    h = Problem(sp, prop, [], {}, dt=60).propagate(_truth(), 3 * 3600)
    assert h.valid.all()
    times = [T0 + 900, T0 + 2700, T0 + 5400, T0 + 8100, T0 + 10800]
    s = h.at(times)
    obs = [fakes.pos_obs(f'P{i}', t, s['lat'][i, 0], s['lon'][i, 0], 6000) for i, t in enumerate(times)]
    pb = Problem(sp, prop, obs, fakes.make_models(), dt=60)
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=1500, n_mcmc=4), seed=1)
    assert smc.run() == 'completed'
    r = pb.evaluate(smc.prog, sp.T, [])
    d = fakes.dist(np.sum(smc.W * r.feat['lat']), np.sum(smc.W * r.feat['lon']), s['lat'][-1, 0], s['lon'][-1, 0])
    assert d < 10e3 and r.valid.mean() > 0.99


def test_real_propagator_refuses_backward_and_fallback_is_used(prop):
    assert not getattr(prop, 'supports_backward', False)
    obs = [fakes.pos_obs('P', T0 + 1800, -1.0, 95.0, 8000)]
    pb = B.make_backward_problem({**CFG, 'start': {**CFG['start'], 'lat': {'dist': 'uniform', 'lo': -3, 'hi': 0},
                                                   'lon': {'dist': 'uniform', 'lo': 94, 'hi': 97}, 'trk': {'dist': 'angle'}},
                                  'leg0_lat_param': {'dist': 'angle'}},
                                 T0 + 3600, T0, prop, obs, fakes.make_models(), dt=120)
    assert pb.used_fallback and pb.tier == 0
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=300, n_mcmc=2), seed=0)
    assert smc.run() == 'completed'
