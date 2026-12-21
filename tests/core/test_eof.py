"""End of flight: family-0 impact-distance envelope (real propagator), the log-on 'still airborne' rule in every mode,
and the graded coverage edge distance. Checks that need the ERA5 cube are skipped when it is absent."""
from dataclasses import replace
from types import SimpleNamespace
import os

import numpy as np
import pytest

from mh370engine.api import Observation, ConstraintMode as CM
from mh370engine.obs.kinematic_models import LogonModel

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
T_LOGON = 86400 + 19 * 60 + 29.4


def _logon_obs(mode=CM.PROB):
    return Observation(id='LOGON-001929', kind='logon', t=T_LOGON, t_sigma=0.0, value='log-on', sigma=None, model='logon',
                       source='test', confidence='established', mode=mode, meta={'type': 'eof_logon'})


def _hist(t_impact):
    n = len(t_impact)
    return SimpleNamespace(t=np.array([T_LOGON - 600.0, T_LOGON + 600.0]), lat=np.zeros((2, n)), lon=np.zeros((2, n)),
                           t_exhaust=np.full(n, T_LOGON - 150.0), t_impact=np.asarray(t_impact, float),
                           flags=np.zeros(n, np.int64))


def test_logon_requires_airborne_in_every_mode():
    # impacted 60 s and 20 s before the log-on, 30 s after it, never
    h = _hist([T_LOGON - 60.0, T_LOGON - 20.0, T_LOGON + 30.0, np.nan])
    o = _logon_obs()
    ll, dg = LogonModel().loglik(h, o)
    z = dg['z']
    assert np.all(np.isfinite(ll)) and np.all(np.isfinite(z))                 # finite: ranking fit never inf
    assert z[0] > z[1] > o.tol_sigma and z[2] == 0.0 and z[3] == 0.0           # graded, violates only if impacted
    assert ll[0] < ll[1] < ll[2] - 3.0 and abs(ll[2] - ll[3]) < 0.01           # PROB penalises an early impact
    llh, dgh = LogonModel().loglik(h, replace(o, mode=CM.HARD))
    assert list(np.isfinite(llh)) == [False, False, True, True]


def test_feasibility_penalty_rejects_impact_before_logon():
    """feasibility.Penalty evaluates in PROB mode; z from it must violate the tolerance after an early impact."""
    from mh370engine.solver.problem import zscore
    o = _logon_obs()
    ll, dg = LogonModel().loglik(_hist([T_LOGON - 45.0, T_LOGON + 60.0]), o)
    z = zscore(o, dg, ll)
    assert z[0] > o.tol_sigma >= z[1]


def _problem():
    if not os.path.exists(os.path.join(ROOT, 'data/cache/era5_cube_f32.npz')):
        pytest.skip('ERA5 cube absent (python scripts/bootstrap_data.py)')
    from mh370engine.runtime.config import load_config
    from mh370engine.runtime.core_adapter import build_problem
    return build_problem(load_config(os.path.join(ROOT, 'configs/experiments/B_probabilistic_viirs.yaml')))[0]


def _family0_displacement(pb, nuis_rows):
    from mh370engine.solver.program import Program
    from mh370engine.physics.b777 import FUEL_1822_BOEING
    from mh370engine.analysis.reachability import gc_km
    T0 = pb.space.t0
    ds = [{'start': {'lat': 6.58688, 'lon': 96.33042, 'alt': 11000.0, 'trk': 296.0, 'mass': 0.0, 'fuel': FUEL_1822_BOEING},
           'leg0': {'lat_param': 296.0, 'spd_param': 0.7739, 'alt_tgt': 11000.0, 'vs': 7.0, 'bank': 25.0,
                    'lat_mode': 'CTT', 'spd_mode': 'MACH', 'turn_dir': 0.0},
           'events': [{'tau': 1500.0, 'type': 'course', 'val': 186.0, 't': T0 + 1500.0, 'bank': 25.0}],
           'nuisance': dict(nu, bfo_bias=1.3)} for nu in nuis_rows]
    h = pb.propagate(Program.from_dicts(ds, pb.space.max_events), pb.space.T)
    te, ti, t = np.asarray(h.t_exhaust, float), np.asarray(h.t_impact, float), np.asarray(h.t, float)
    lat, lon = np.asarray(h.lat), np.asarray(h.lon)
    n = len(ds)
    la = np.array([np.interp(te[k], t, lat[:, k]) for k in range(n)]); lo = np.array([np.interp(te[k], t, lon[:, k]) for k in range(n)])
    assert np.all(np.isfinite(te)) and np.all(np.isfinite(ti))
    return gc_km(la, lo, lat[-1], lon[-1]) / 1.852, ti - te


def test_family0_envelope_matches_published_simulations():
    """SIR 2018 s.1.6: end of flight within 10 NM beyond fuel exhaustion; ATSB 2015 (BEA): all within 20 NM."""
    from mh370engine.physics import eof
    pb = _problem()
    keys = ('eof_t_wl', 'eof_roll_dir', 'eof_roll_rate', 'eof_bank_max', 'eof_vs_max', 'eof_vs_tau')
    d0, t0 = _family0_displacement(pb, [{k: float(eof.DEFAULTS[k]) for k in keys} | {'eof_family': 0.0}])
    assert 7.0 <= d0[0] <= 14.0 and 120.0 <= t0[0] <= 240.0
    s = eof.sample_prior(120, np.random.default_rng(3), p_controlled=0.0)
    d, dt = _family0_displacement(pb, [{k: float(s[k][i]) for k in keys} | {'eof_family': 0.0} for i in range(120)])
    assert np.percentile(d, 97.5) <= 22.0 and 8.0 <= np.median(d) <= 15.0
    assert np.all(dt > 100.0)


def test_coverage_hard_z_is_graded_inside_the_excluded_region():
    from mh370engine.obs.coverage import CoverageModel, get_grid, LAYERS
    key = 'p2' if 'p2' in LAYERS else sorted(LAYERS)[0]
    try:
        g = get_grid(layers=[key])
    except Exception as e:                      # inputs are committed, but rasterio may be missing
        pytest.skip(f'coverage grid unavailable: {e}')
    f = g.fields[key]
    iy, ix = np.unravel_index(np.argmax(f), f.shape)          # deep inside the searched area
    lat_in, lon_in = float(g.lat[iy]), float(g.lon[ix])
    lat = np.array([lat_in, lat_in, -20.0]); lon = np.array([lon_in, lon_in + 0.05, 80.0])
    h = SimpleNamespace(t=np.array([0.0, 1.0]), lat=np.vstack([lat, lat]), lon=np.vstack([lon, lon]),
                        t_impact=np.full(3, np.nan), flags=np.zeros(3, np.int64))
    o = Observation(id='COV-T', kind='coverage', t=None, t_sigma=0.0, value={'layer': key}, sigma=None, model='coverage',
                    source='test', confidence='established', mode=CM.HARD, meta={'coverage_mode': 'strict'})
    ll, dg = CoverageModel().loglik(h, o)
    assert ll[0] == -np.inf and ll[2] == 0.0                     # accepted set unchanged
    assert dg['z'][0] > o.tol_sigma and dg['edge_km'][0] > 0.0 and dg['z'][2] < o.tol_sigma
    assert np.isclose(dg['z'][0], o.tol_sigma + 0.1 + dg['edge_km'][0])
