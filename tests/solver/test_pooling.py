"""Stratified combiner (analysis/pooling.py): pooled estimates of independent replicas and their standard errors."""
import math
import numpy as np
from scipy.special import logsumexp

from tests.solver import fakes
from tests.solver.helpers import space, problem
from mh370engine.api import Observation, ConstraintMode, LATERAL_MODES
from mh370engine.analysis.pooling import pool_replicas
from mh370engine.analysis.diagnostics import pooled_verdict
from mh370engine.solver.program import sample_prior
from mh370engine.solver.smc import ArcBridgingSMC, SMCConfig
from mh370engine.solver import dists as D


def _synthetic_replica(rng, logZ, mu, sd_logz, n=300):
    """One 'replica' of a stratified run with known answer: per stratum an unbiased (mean-one lognormal) evidence
    estimate and an exact sample of the stratum's end-latitude distribution N(mu_m, 1)."""
    det = {}
    for m, (lz, mm) in enumerate(zip(logZ, mu)):
        x = rng.normal(mm, 1.0, n)
        b = np.floor(x).astype(int)
        det[f'S{m}'] = {'logZ': lz + sd_logz * rng.normal() - 0.5 * sd_logz ** 2,
                        'dists': {'end_band_mass': {f'{v:+d}': float(np.mean(b == v)) for v in np.unique(b)}},
                        'x': {'end_lat': x.tolist()}}
    return {'logZ': float(logsumexp([d['logZ'] for d in det.values()])), 'strata_detail': det}


def test_pooling_recovers_known_mixture_and_errors_are_calibrated():
    logZ = np.array([0.0, -0.7, -2.0]); mu = np.array([-36.0, -27.0, -33.0])
    P = np.exp(logZ - logsumexp(logZ))
    # exact answers: stratum masses, mass of band [-36, -35), median of the mixture
    from scipy.stats import norm
    band = float(np.sum(P * (norm.cdf(-35, mu, 1) - norm.cdf(-36, mu, 1))))
    grid = np.linspace(-45, -20, 20001); cdf = np.sum(P[:, None] * norm.cdf(grid[None], mu[:, None], 1), 0)
    med = float(np.interp(0.5, cdf, grid))
    rng = np.random.default_rng(1)
    zs = {'mass': [], 'band': [], 'med': []}
    for rep in range(150):
        reps = [_synthetic_replica(rng, logZ, mu, 0.6) for _ in range(6)]
        p = pool_replicas(reps)
        zs['mass'].append((p['strata']['S0']['mass'] - P[0]) / p['strata']['S0']['mass_se'])
        zs['band'].append((p['end_band_mass']['-36']['mass'] - band) / p['end_band_mass']['-36']['se'])
        zs['med'].append((p['end_lat_quantiles']['value'][2] - med) / p['end_lat_quantiles']['se'][2])
    for k, z in zs.items():
        z = np.array(z)
        # self-normalised (ratio) estimators have an O(1/R) bias, small against the O(1/sqrt(R)) se; with R = 6 the
        # jackknife se has 5 degrees of freedom, so z ~ t_5 (sd 1.29, P(|z| < 2) = 0.90)
        assert abs(np.mean(z)) < 0.5, (k, np.mean(z))
        assert 0.65 < np.std(z) < 1.7, (k, np.std(z))
        assert np.mean(np.abs(z) < 2.0) > 0.8, (k, np.mean(np.abs(z) < 2.0))   # t_5: 0.90 expected
    # the estimate itself, one more draw with many replicas
    p = pool_replicas([_synthetic_replica(rng, logZ, mu, 0.6) for _ in range(40)])
    assert abs(p['strata']['S0']['mass'] - P[0]) < 0.05 and abs(p['logZ'] - logsumexp(logZ)) < 0.2
    assert p['predicted_tv_repeat']['strata'] < 0.1 and p['min_n_eff_replicas'] > 10
    assert pooled_verdict(p)['pooled_resting_point_converged']


def test_pooling_weights_replicas_by_evidence_not_equally():
    """Replica 1 found only basin A (end -36), replica 2 found A and B (-27) with B twice as heavy. Correct pooling
    weights each replica's stratum posterior by its evidence estimate."""
    a = {'logZ': math.log(1.0), 'dists': {'end_band_mass': {'-36': 1.0}}, 'x': {'end_lat': [-35.5] * 10}}
    b = {'logZ': math.log(3.0), 'dists': {'end_band_mass': {'-36': 1 / 3, '-27': 2 / 3}}, 'x': {'end_lat': [-35.5] * 10 + [-26.5] * 20}}
    p = pool_replicas([{'logZ': a['logZ'], 'strata_detail': {'CTT': a}}, {'logZ': b['logZ'], 'strata_detail': {'CTT': b}}])
    # (1 * [A] + 3 * [A/3 + 2B/3]) / 4 = A/2 + B/2 ; equal weights would give A 2/3
    assert abs(p['end_band_mass']['-36']['mass'] - 0.5) < 1e-12 and abs(p['end_band_mass']['-27']['mass'] - 0.5) < 1e-12
    assert abs(p['logZ'] - math.log(2.0)) < 1e-12
    assert p['strata']['CTT']['n_eff_replicas'] < 1.6


class ModePenaltyModel:
    """TEST DOUBLE: log-likelihood -c for paths whose leg0 lateral mode is CTH, 0 otherwise."""
    name = 'fake_mode_penalty'

    def loglik(self, hist, obs, params):
        lat = np.asarray(params.legs[0].lateral)
        return np.where(lat == LATERAL_MODES.index('CTH'), -float(obs.value), 0.0), {}


def test_pooled_stratified_smc_matches_known_mode_weights_and_evidence():
    """Toy problem with a known answer: two autopilot modes, the CTH stratum is penalised by exp(-1.5); positions are
    mode-independent. P(CTT) = 1 / (1 + e^-1.5) = 0.8176. Independent stratified SMC replicas, pooled."""
    sp = space(t_end=3600.0, changes_per_hour=0.0, lateral_modes={'CTT': 1, 'CTH': 1},
               start={'lat': 0.0, 'lon': 0.0, 'alt': 10000.0, 'trk': {'dist': 'uniform', 'lo': 150, 'hi': 210}, 'mass': 2e5, 'fuel': 4e4})
    sp.speed_ranges['MACH'] = D.Uniform(0.74, 0.84)
    mo = Observation(id='M', kind='mode', t=1800.0, t_sigma=0.0, value=1.5, sigma=1.0, model='fake_mode_penalty',
                     source='SYNTHETIC test double', confidence='speculative', mode=ConstraintMode.PROB, tol_sigma=3.0, group='M')
    obs = [fakes.pos_obs('A', 1800, -3.4, -0.3, 8000), fakes.pos_obs('B', 3600, -6.9, -0.7, 8000), mo]
    from mh370engine.solver.problem import Problem
    pb = Problem(sp, fakes.KinematicPropagator(substep=120.0), obs, {**fakes.make_models(), 'fake_mode_penalty': ModePenaltyModel()}, dt=300.0)
    rng = np.random.default_rng(0)
    p = sample_prior(sp, rng, 100000)
    r = pb.evaluate(p, 3600.0, ['A', 'B', 'M'])
    ll = r.ll['A'] + r.ll['B'] + r.ll['M']
    logZ_is = logsumexp(ll) - np.log(p.n)
    w = np.exp(ll - ll.max()); q50 = np.interp(0.5, np.cumsum(w[np.argsort(r.feat['lat'])]) / w.sum(), np.sort(r.feat['lat']))
    reps = []
    for seed in range(4):
        smc = ArcBridgingSMC(pb, SMCConfig(n_particles=600, n_mcmc=6, ess_target=0.7, stratify='lat_mode'), seed=seed)
        assert smc.run() == 'completed'
        det = {}
        for m, c in enumerate(smc.strata_codes):
            rows = smc.S == m
            det[LATERAL_MODES[int(c)]] = {'logZ': float(smc.logZm[m]), 'dists': {},
                                          'x': {'end_lat': (smc.parts['feat']['lat'][rows].tolist(), smc.Wm[rows].tolist())}}
        reps.append({'logZ': smc.logZ, 'strata_detail': det})
    pooled = pool_replicas(reps)
    pc = 1.0 / (1.0 + math.exp(-1.5))
    assert abs(pooled['strata']['CTT']['mass'] - pc) < max(4 * pooled['strata']['CTT']['mass_se'], 0.03), pooled['strata']
    assert abs(pooled['logZ'] - logZ_is) < 0.5, (pooled['logZ'], logZ_is)
    assert abs(pooled['end_lat_quantiles']['value'][2] - q50) < 0.05, (pooled['end_lat_quantiles'], q50)
