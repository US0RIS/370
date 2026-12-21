import numpy as np
from tests.solver import fakes
from tests.solver.helpers import space, truth_program, synthetic_obs, problem, BASE
from mh370engine.solver.smc import ArcBridgingSMC, SMCConfig
from mh370engine.solver import backward as B


def test_backward_reconstruction_recovers_start():
    sp = space(t_end=3 * 3600.0)
    truth = truth_program(t_turn=5400.0)
    times = [0.0, 1800, 3600, 5400, 7200, 9000, 10800]
    obs, s = synthetic_obs(sp, truth, times[1:], sigma=5000, noise_deg=0.01)
    # end-anchored prior: broad box around the end region (no knowledge of the start)
    cfg = dict(BASE); cfg['start'] = dict(BASE['start'])
    cfg['start'].update(lat={'dist': 'uniform', 'lo': s['lat'][-1, 0] - 1.0, 'hi': s['lat'][-1, 0] + 1.0},
                        lon={'dist': 'uniform', 'lo': s['lon'][-1, 0] - 1.0, 'hi': s['lon'][-1, 0] + 1.0},
                        trk={'dist': 'angle'})
    cfg['leg0_lat_param'] = {'dist': 'angle'}
    pb = B.make_backward_problem(cfg, 10800.0, 0.0, fakes.KinematicPropagator(substep=60.0), obs, fakes.make_models(), dt=120.0)
    assert pb.space.direction == -1 and pb.stages[0].tau == 0.0
    smc = ArcBridgingSMC(pb, SMCConfig(n_particles=800, n_mcmc=4), seed=2)
    assert smc.run() == 'completed'
    r = pb.evaluate(smc.prog, 9000.0, [])            # tau = 9000 s backwards = t 1800 s, the earliest observation
    lat0 = np.sum(smc.W * r.feat['lat']); lon0 = np.sum(smc.W * r.feat['lon'])
    assert fakes.dist(lat0, lon0, s['lat'][0, 0], s['lon'][0, 0]) / 1000 < 15.0
    r0 = pb.evaluate(smc.prog, pb.space.T, [])       # extrapolated start (t = 0) is unobserved: only loosely constrained
    assert fakes.dist(np.sum(smc.W * r0.feat['lat']), np.sum(smc.W * r0.feat['lon']), 0.0, 0.0) / 1000 < 100.0


def test_meet_in_the_middle_join_is_reverified_forwards():
    sp = space(t_end=3 * 3600.0)
    truth = truth_program(t_turn=7000.0)
    times = [1800, 3600, 5400, 7200, 9000, 10800]
    obs, s = synthetic_obs(sp, truth, times, sigma=5000, noise_deg=0.01)
    prop = fakes.KinematicPropagator(substep=60.0)
    tj = 5400.0
    fsp = space(t_end=tj)
    fwd_pb = problem(fsp, [o for o in obs if o.t <= tj], substep=60.0, dt=120.0)
    fwd = ArcBridgingSMC(fwd_pb, SMCConfig(n_particles=500, n_mcmc=3), seed=1); fwd.run()
    cfg = dict(BASE); cfg['start'] = dict(BASE['start'])
    cfg['start'].update(lat={'dist': 'uniform', 'lo': s['lat'][-1, 0] - 0.7, 'hi': s['lat'][-1, 0] + 0.7},
                        lon={'dist': 'uniform', 'lo': s['lon'][-1, 0] - 0.7, 'hi': s['lon'][-1, 0] + 0.7}, trk={'dist': 'angle'})
    cfg['leg0_lat_param'] = {'dist': 'angle'}
    bpb = B.make_backward_problem(cfg, 10800.0, tj, prop, [o for o in obs if o.t >= tj], fakes.make_models(), dt=120.0)
    bwd = ArcBridgingSMC(bpb, SMCConfig(n_particles=500, n_mcmc=3), seed=2); bwd.run()
    full = problem(sp, obs, substep=60.0, dt=120.0)
    res = B.meet_in_the_middle(fwd, bwd, full, tj, n_draw=200, tol_km=20.0, tol_trk=30.0)
    assert res['stats']['n_pairs'] > 0 and res['candidates']
    best = res['candidates'][0]
    # forward re-verification: the best joined program fits all six positions (chi2 per obs < 9 -> ll > -0.5*9*6 - norm)
    norm = -6 * np.log(2 * np.pi * 5000.0 ** 2)
    assert best['loglik_forward'] - norm > -0.5 * 9 * 6
