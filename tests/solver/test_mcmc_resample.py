"""Correctness of the MH kernel (incl. reversible-jump birth/death ratios) and of family-stratified resampling."""
import numpy as np
from scipy.stats import poisson
from tests.solver.helpers import space, problem
from mh370engine.solver.program import sample_prior
from mh370engine.solver.mcmc import Kernel, Target
from mh370engine.solver.resample import family_stratified, systematic, allocate


def test_kernel_leaves_prior_invariant():
    """With no observations the target is the prior. Starting from 0 events, the RJ kernel must converge to the
    truncated-Poisson event-count distribution and keep the start/leg marginals: a direct test of the
    birth/death acceptance ratios and of the prior-redraw corrections."""
    sp = space(t_end=4 * 3600.0, changes_per_hour=0.75, max_events=4)
    pb = problem(sp, [], substep=600.0, dt=1800.0)
    rng = np.random.default_rng(0)
    p = sample_prior(sp, rng, 3000)
    p.ev_tau[:] = np.inf; p.ev_type[:] = -1          # start far from stationarity
    t = Target(pb, len(pb.stages) - 1, 1.0)
    k = Kernel(sp, {'bd': 0.6, 'rw_event': 0.2, 'redraw': 0.1, 'rw_start': 0.05, 'rw_leg0': 0.05})
    lt, parts = t(p)
    for _ in range(120):
        p, lt, parts, _, _ = k.step(p, lt, parts, t, rng)
    mu = sp.lam * sp.T
    pk = poisson.pmf(np.arange(5), mu); pk /= pk.sum()
    emp = np.bincount(p.n_events(), minlength=5) / p.n
    assert np.allclose(emp, pk, atol=0.04), (emp, pk)
    # event times uniform on [0, T]
    tau = p.ev_tau[np.isfinite(p.ev_tau)]
    assert abs(tau.mean() / sp.T - 0.5) < 0.04
    # start lat marginal N(0, 0.02)
    assert abs(p.start['lat'].std() - 0.02) < 0.003


def test_systematic_and_allocation():
    rng = np.random.default_rng(1)
    w = rng.random(100)
    idx = systematic(rng, w, 100000)
    assert np.allclose(np.bincount(idx, minlength=100) / 1e5, w / w.sum(), atol=0.002)
    n = allocate(np.array([0.9, 0.09, 0.01, 1e-9]), 100, 10, 0.5, 1e-4)
    assert n.sum() == 100 and n[1] >= 10 and n[2] >= 10 and n[3] == 0


def test_family_stratified_resampling_is_properly_weighted():
    rng = np.random.default_rng(2)
    N = 400
    W = rng.random(N) ** 4; W /= W.sum()
    fam = rng.integers(0, 6, N); fam[:3] = 9          # a tiny family that gets a quota
    h = np.sin(np.arange(N))                            # test function
    exact = np.sum(W * h)
    ests = []
    for _ in range(3000):
        idx, neww, alloc = family_stratified(rng, W, fam, N, min_quota=20, quota_frac=0.5, mass_floor=1e-6)
        ests.append(np.sum(neww * h[idx]))
    assert abs(np.mean(ests) - exact) < 4 * np.std(ests) / np.sqrt(len(ests)) + 1e-3
    assert alloc[9] >= 20
