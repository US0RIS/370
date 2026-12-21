import numpy as np
from scipy.stats import poisson
from tests.solver.helpers import space, truth_program, problem
from mh370engine.solver.program import sample_prior, log_prior, to_params, sample_events_in, Program, _trunc_poisson


def test_prior_sample_and_density_consistent():
    sp = space()
    p = sample_prior(sp, np.random.default_rng(0), 4000)
    lp = log_prior(sp, p)
    assert np.all(np.isfinite(lp))
    k = p.n_events()
    mu = sp.lam * sp.T
    pk = poisson.pmf(np.arange(sp.max_events + 1), mu); pk /= pk.sum()
    emp = np.bincount(k, minlength=sp.max_events + 1) / len(k)
    assert np.allclose(emp, pk, atol=0.03)
    assert np.all(np.diff(p.ev_tau, axis=1)[np.isfinite(p.ev_tau[:, 1:])] >= 0)


def test_trunc_poisson():
    rng = np.random.default_rng(1)
    k = _trunc_poisson(rng, 2.0, np.full(20000, 3))
    pk = poisson.pmf(np.arange(4), 2.0); pk /= pk.sum()
    assert np.allclose(np.bincount(k, minlength=4) / len(k), pk, atol=0.02)


def test_to_params_padding_convention():
    sp = space()
    p = truth_program()
    tp = to_params(sp, p)
    assert len(tp.legs) == p.E + 1
    tend = [float(l.t_end[0]) for l in tp.legs]
    assert tend[0] == 5400.0 and tend[1] == np.inf and all(t == -np.inf for t in tend[2:])
    assert float(tp.legs[1].lat_param[0]) == 230.0 and float(tp.legs[0].lat_param[0]) == 180.0


def test_future_regeneration_keeps_past():
    sp = space()
    rng = np.random.default_rng(2)
    p = sample_prior(sp, rng, 500)
    before = p.copy()
    sample_events_in(sp, rng, p, np.arange(500), 3600.0)
    past_b = np.where(before.ev_tau <= 3600, before.ev_tau, np.inf); past_a = np.where(p.ev_tau <= 3600, p.ev_tau, np.inf)
    assert np.array_equal(np.sort(past_b, 1), np.sort(past_a, 1))
    assert np.all(np.isfinite(log_prior(sp, p)))


def test_serialisation_roundtrip():
    sp = space()
    p = sample_prior(sp, np.random.default_rng(3), 50)
    q = Program.from_arrays(p.to_arrays('x_'), 'x_')
    assert np.allclose(log_prior(sp, p), log_prior(sp, q))
    d = [p.to_dict(i, sp) for i in range(5)]
    r = Program.from_dicts(d, p.E)
    assert np.allclose(log_prior(sp, r), log_prior(sp, p.take(range(5))))


def test_mass_offset():
    from mh370engine.solver.program import ProgramSpace
    from tests.solver.helpers import BASE
    c = dict(BASE); c['start'] = dict(BASE['start']); c['start']['mass'] = {'fuel_plus': 100000.0}
    sp = ProgramSpace.from_config(c, 0.0, 3600.0)
    p = sample_prior(sp, np.random.default_rng(0), 10)
    tp = to_params(sp, p)
    assert np.allclose(tp.mass0, tp.fuel0 + 100000.0)
