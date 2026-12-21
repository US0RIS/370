import numpy as np
from scipy.special import logsumexp
from tests.solver import fakes
from tests.solver.helpers import space, truth_program, synthetic_obs, problem
from mh370engine.solver.program import sample_prior
from mh370engine.solver.smc import ArcBridgingSMC, SMCConfig
from mh370engine.solver.pt import ParallelTempering, PTConfig, split_rhat
from mh370engine.solver.dedup import dedup


def _post(smc, pb):
    r = pb.evaluate(smc.prog, pb.space.T, [])
    W = smc.W
    return r, W


def test_hidden_truth_recovery():
    """Synthetic truth (2 legs) -> noisy positions -> SMC posterior must contain the truth end point."""
    sp = space(t_end=4 * 3600.0)
    truth = truth_program()
    times = [1800, 3600, 5400, 7200, 9000, 10800, 12600, 14400]
    obs, s = synthetic_obs(sp, truth, times)
    pb = problem(sp, obs)
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=600, n_mcmc=4), seed=1)
    assert smc.run() == 'completed'
    r, W = _post(smc, pb)
    mlat = np.sum(W * r.feat['lat']); mlon = np.sum(W * r.feat['lon'])
    slat = np.sqrt(np.sum(W * (r.feat['lat'] - mlat) ** 2))
    d_km = fakes.dist(mlat, mlon, s['lat'][-1, 0], s['lon'][-1, 0]) / 1000
    assert d_km < 15.0, d_km
    assert abs(mlat - s['lat'][-1, 0]) < 4 * max(slat, 0.01)
    # posterior favours a course change near the true one (230 deg) after the true turn time
    fams = smc.final_families()[0]
    assert sum(f['mass'] for f in fams if not f['family'].startswith('k0')) > 0.9
    assert all(np.isfinite(rec['log_z']) for rec in smc.records)


def test_evidence_matches_brute_force_importance_sampling():
    sp = space(t_end=3600.0, changes_per_hour=0.0,
               start={'lat': 0.0, 'lon': 0.0, 'alt': 10000.0, 'trk': {'dist': 'uniform', 'lo': 150, 'hi': 210},
                      'mass': 2e5, 'fuel': 4e4})
    sp.speed_ranges['MACH'] = __import__('mh370engine.solver.dists', fromlist=['Uniform']).Uniform(0.74, 0.84)
    obs = [fakes.pos_obs('A', 1800, -3.4, -0.3, 8000), fakes.pos_obs('B', 3600, -6.9, -0.7, 8000)]
    pb = problem(sp, obs, substep=120.0, dt=300.0)
    rng = np.random.default_rng(0)
    lls = []
    for _ in range(4):
        p = sample_prior(sp, rng, 50000)
        r = pb.evaluate(p, 3600.0, ['A', 'B'])
        lls.append(r.ll['A'] + r.ll['B'])
    ll = np.concatenate(lls)
    logZ_is = logsumexp(ll) - np.log(len(ll))
    zs = []
    for seed in (1, 2, 3):
        smc = ArcBridgingSMC(pb, SMCConfig(n_particles=1500, n_mcmc=10, ess_target=0.7), seed=seed)
        smc.run(); zs.append(smc.logZ)
    assert abs(np.mean(zs) - logZ_is) < 0.6, (zs, logZ_is)


def test_guided_extension_evidence_matches_brute_force():
    """Arc-guided multiple-try extension with the proper-weighting correction must give the same evidence as brute
    force importance sampling from the prior (a missing/incorrect correction would bias logZ by ~log K)."""
    sp = space(t_end=3600.0, changes_per_hour=1.0, max_events=2,
               start={'lat': 0.0, 'lon': 0.0, 'alt': 10000.0, 'trk': {'dist': 'uniform', 'lo': 150, 'hi': 210},
                      'mass': 2e5, 'fuel': 4e4})
    from mh370engine.solver import dists as D
    sp.speed_ranges['MACH'] = D.Uniform(0.74, 0.84)
    sp.lat_param = D.Uniform(150, 230)
    obs = [fakes.pos_obs('A', 1800, -3.4, -0.3, 15000), fakes.pos_obs('B', 3600, -6.6, -1.6, 15000)]
    pb = problem(sp, obs, substep=120.0, dt=300.0)
    rng = np.random.default_rng(0)
    lls = []
    for _ in range(6):
        p = sample_prior(sp, rng, 50000)
        r = pb.evaluate(p, 3600.0, ['A', 'B'])
        lls.append(r.ll['A'] + r.ll['B'])
    ll = np.concatenate(lls)
    logZ_is = logsumexp(ll) - np.log(len(ll))
    zs = []
    for seed in (1, 2, 3):
        smc = ArcBridgingSMC(pb, SMCConfig(n_particles=1500, n_mcmc=8, ess_target=0.7, guided=True, guided_k=8), seed=seed)
        smc.run(); zs.append(smc.logZ)
    assert abs(np.mean(zs) - logZ_is) < 0.6, (zs, logZ_is)


def test_disconnected_feasible_regions_both_found():
    """A ring observation intersects the reachable set in two disjoint arcs (east and west of south, at different
    latitudes). Both modes must survive with substantial mass (family-stratified resampling, ADR-4)."""
    sp = space(t_end=5400.0, changes_per_hour=0.2, max_events=2,
               start={'lat': {'dist': 'normal', 'mu': 0, 'sd': 0.01}, 'lon': {'dist': 'normal', 'mu': 0, 'sd': 0.01}, 'alt': 10000.0,
                      'trk': {'dist': 'angle'}, 'mass': 2e5, 'fuel': 4e4},
               leg0_lat_param={'dist': 'angle'})
    from mh370engine.solver import dists as D
    sp.speed_ranges['MACH'] = D.Uniform(0.79, 0.81)
    # reachable radius ~ 0.8*295*5400 = 1274 km; ring centred 1300 km SE: intersections are two separated arcs
    obs = [fakes.ring_obs('R', 5400, (-8.0, 8.0), 1300e3, 10e3)]
    pb = problem(sp, obs, substep=120.0, dt=300.0)
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=800, n_mcmc=4, min_quota=40), seed=4)
    smc.run()
    r, W = _post(smc, pb)
    # the two intersections lie on either side of the origin->centre line (bearing ~135 deg): ENE vs SSW of the start
    brg = fakes.bearing(0.0, 0.0, r.feat['lat'], r.feat['lon'])
    m1 = W[brg < 135].sum(); m2 = W[brg >= 135].sum()
    assert m1 > 0.15 and m2 > 0.15, (m1, m2)
    assert len(smc.final_families()[0]) >= 2


def test_contradictory_hard_constraints_return_failure_not_least_bad():
    sp = space(t_end=7200.0)
    obs = [fakes.pos_obs('A', 3600, -7.0, 0.0, 3000, mode='hard'), fakes.pos_obs('B', 7200, 20.0, 0.0, 3000, mode='hard')]
    pb = problem(sp, obs, substep=120.0, dt=300.0)
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=300, n_mcmc=2, rescue_attempts=1), seed=0)
    st = smc.run()
    assert st == 'no_admissible_particles'
    assert smc.fail_info['stage'] == 1 and smc.fail_info['kill_fraction']['B'] == 1.0
    assert smc.records[0]['n_alive'] > 0          # stage 0 (A alone) was satisfiable thanks to hard-constraint annealing
    assert smc.summary()['families'] == [] or all(f['mass'] == 0 for f in smc.summary()['families'])


def test_parallel_tempering_and_rhat():
    sp = space(t_end=3600.0, changes_per_hour=0.3, max_events=2)
    truth = truth_program(t_turn=99999.0)
    obs, _ = synthetic_obs(sp, truth, [1800, 3600], sigma=8000)
    pb = problem(sp, obs, substep=120.0, dt=300.0)
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=300, n_mcmc=3), seed=0); smc.run()
    init = smc.prog.take(np.argsort(-smc.W)[:3])
    pt = ParallelTempering(pb, init, PTConfig(n_chains=3, n_temps=3, n_iter=150), seed=1)
    pt.run()
    res = pt.result()
    assert res['n_samples'] > 50
    assert all(0 <= a <= 1 for a in res['swap_acc'])
    assert res['rhat']['ll'] < 1.5
    x = np.random.default_rng(0).normal(size=(400, 4))
    assert abs(split_rhat(x) - 1) < 0.05
    x[:, 0] += 3
    assert split_rhat(x) > 1.2


def test_dedup_merges_equivalent_paths():
    T = 50; t = np.linspace(0, 1, T)
    lat = np.stack([t, t + 1e-4, t + 2.0, t + 2.0 + 1e-4], 1); lon = np.zeros((T, 4)); alt = np.full((T, 4), 1e4)
    d = dedup(lat, lon, alt, np.array([0.1, 0.4, 0.3, 0.2]), threshold_m=1000.0)
    assert len(d['leaders']) == 2 and np.isclose(d['leader_weight'].sum(), 1.0)
    assert set(d['leaders']) == {1, 2}
