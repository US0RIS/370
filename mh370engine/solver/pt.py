"""Parallel-tempering MCMC for posterior refinement of retained families.

C independent chains x K temperatures, vectorised as C*K particles (row = c*K + k). Tempered targets
    pi_beta(theta) ∝ p(theta) * L_prob(theta)^beta * 1_hard(theta),   1 = beta_0 > beta_1 > ... > beta_{K-1} > 0
(the prior is never tempered; hard constraints stay indicators at every temperature, so every chain lives in the
admissible set). Within-temperature moves: the same MH kernel as the SMC rejuvenation (random walk, prior re-draw /
mode switch, reversible-jump birth/death over the full window). Swaps between adjacent temperatures k, k+1 of the
same chain are accepted with probability min(1, exp((beta_k - beta_{k+1}) * (l_{k+1} - l_k))), the standard
replica-exchange ratio. Optional `restrict_family`: proposals that leave the chain's structural family are rejected,
which is MH on pi restricted to that family (a valid target: the conditional posterior given the family).
Diagnostics: split-R-hat across chains on scalar functionals (end lat/lon, log-likelihood, number of legs), per-move
acceptance, swap acceptance per temperature pair.
"""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
import numpy as np

from .program import Program
from .mcmc import Kernel, Target
from .smc import family_codes


@dataclass
class PTConfig:
    n_chains: int = 4
    n_temps: int = 6
    beta_min: float = 0.02
    betas: list | None = None
    n_iter: int = 400
    burn_frac: float = 0.3
    thin: int = 2
    restrict_family: bool = False
    move_probs: dict = field(default_factory=dict)
    replicas: int = 0                 # runtime: only replicas 0..replicas-1 of an experiment run PT (0 = all)

    @classmethod
    def from_dict(cls, d):
        return cls(**{k: v for k, v in (d or {}).items() if k in cls.__dataclass_fields__})

    def ladder(self):
        if self.betas: return np.asarray(self.betas, float)
        return np.geomspace(1.0, self.beta_min, self.n_temps) if self.n_temps > 1 else np.ones(1)


def split_rhat(x: np.ndarray) -> float:
    """x: (n_draws, n_chains). Gelman-Rubin split-R-hat (BDA3)."""
    n = x.shape[0] // 2
    if n < 2 or x.shape[1] < 1: return float('nan')
    y = np.concatenate([x[:n], x[n:2 * n]], axis=1)
    m = y.mean(0); v = y.var(0, ddof=1)
    W = v.mean(); B = n * m.var(ddof=1)
    if W <= 0: return 1.0 if B <= 0 else float('inf')
    var = (n - 1) / n * W + B / n
    return float(np.sqrt(var / W))


class _FamilyTarget(Target):
    def __init__(self, problem, beta, codes, cfg_smc):
        super().__init__(problem, len(problem.stages) - 1, 1.0, beta)
        self.codes = codes; self.c = cfg_smc

    def evaluate(self, prog):
        parts = super().evaluate(prog)
        if self.codes is not None:
            c, _ = family_codes(prog, parts['feat'], self.tau, self.c.lat_band, self.c.turn_deadband, structural=True)
            parts['ok'] = parts['ok'] & (c == self.codes)
        return parts


class ParallelTempering:
    def __init__(self, problem, init: Program, cfg: PTConfig, seed: int = 0, rng=None, smc_cfg=None):
        from .smc import SMCConfig
        self.pb = problem; self.cfg = cfg; self.rng = rng if rng is not None else np.random.default_rng(seed)
        self.betas = cfg.ladder(); K = len(self.betas); C = cfg.n_chains
        assert init.n == C, 'init must have one row per chain'
        self.prog = init.take(np.repeat(np.arange(C), K))
        self.beta = np.tile(self.betas, C)
        self.kernel = Kernel(problem.space, cfg.move_probs)
        self.smc_cfg = smc_cfg or SMCConfig()
        codes = None
        if cfg.restrict_family:
            t0 = Target(problem, len(problem.stages) - 1, 1.0)
            parts = t0.evaluate(self.prog)
            codes, _ = family_codes(self.prog, parts['feat'], t0.tau, self.smc_cfg.lat_band, self.smc_cfg.turn_deadband, structural=True)
        self.target = _FamilyTarget(problem, self.beta, codes, self.smc_cfg)
        self.lt, self.parts = self.target(self.prog)
        self.it = 0
        self.trace = {'lat': [], 'lon': [], 'll': [], 'k': []}
        self.samples: list[Program] = []; self.sample_ll = []
        self.swap_stats = np.zeros((K - 1, 2)) if K > 1 else np.zeros((0, 2))
        self.events = []

    def _swap(self):
        K = len(self.betas); C = self.cfg.n_chains
        if K < 2: return
        ll = self.parts['ll_done'] + self.parts['ll_cur']
        perm = np.arange(C * K)
        start = self.it % 2
        for c in range(C):
            for k in range(start, K - 1, 2):
                i, j = c * K + k, c * K + k + 1
                la = (self.betas[k] - self.betas[k + 1]) * (ll[j] - ll[i])
                self.swap_stats[k, 0] += 1
                if np.isfinite(la) and np.log(self.rng.random()) < la:
                    perm[i], perm[j] = j, i; self.swap_stats[k, 1] += 1
        if np.any(perm != np.arange(C * K)):
            self.prog = self.prog.take(perm)
            self.parts = {'lp': self.parts['lp'][perm], 'ok': self.parts['ok'][perm], 'll_done': self.parts['ll_done'][perm],
                          'll_cur': self.parts['ll_cur'][perm], 'feat': {k: v[perm] for k, v in self.parts['feat'].items()},
                          'll': {k: v[perm] for k, v in self.parts['ll'].items()}}
            self.lt = self.target.combine(self.parts)

    def advance(self):
        if self.it >= self.cfg.n_iter: return False
        self.kernel.adapt = self.it < self.cfg.burn_frac * self.cfg.n_iter
        self.prog, self.lt, self.parts, _, _ = self.kernel.step(self.prog, self.lt, self.parts, self.target, self.rng)
        self._swap()
        K = len(self.betas)
        cold = np.arange(self.cfg.n_chains) * K
        self.trace['lat'].append(self.parts['feat']['lat'][cold].copy()); self.trace['lon'].append(self.parts['feat']['lon'][cold].copy())
        self.trace['ll'].append((self.parts['ll_done'] + self.parts['ll_cur'])[cold].copy())
        self.trace['k'].append(self.prog.n_events()[cold].astype(float))
        if self.it >= self.cfg.burn_frac * self.cfg.n_iter and (self.it % self.cfg.thin == 0):
            self.samples.append(self.prog.take(cold)); self.sample_ll.append((self.parts['ll_done'] + self.parts['ll_cur'])[cold].copy())
        self.it += 1
        return True

    def run(self, callback=None, should_stop=None):
        while self.advance():
            if callback: callback(self)
            if should_stop:
                cmd = should_stop(self)
                if cmd in ('pause', 'stop'): return cmd
        return 'completed'

    def get_state(self):
        arr = self.prog.to_arrays('p_')
        return {'arrays': arr, 'meta': {'it': self.it, 'rng': self.rng.bit_generator.state, 'kernel': self.kernel.state(),
                                        'trace': {k: [list(map(float, x)) for x in v] for k, v in self.trace.items()},
                                        'swap': self.swap_stats.tolist(), 'cfg': asdict(self.cfg),
                                        'samples': [s.to_arrays() for s in self.samples], 'sample_ll': [x.tolist() for x in self.sample_ll]}}

    def load_state(self, st):
        m = st['meta']; self.prog = Program.from_arrays(st['arrays'], 'p_'); self.it = m['it']
        self.rng.bit_generator.state = m['rng']; self.kernel.load_state(m['kernel'])
        self.trace = {k: [np.asarray(x) for x in v] for k, v in m['trace'].items()}
        self.swap_stats = np.asarray(m['swap']).reshape(-1, 2)
        self.samples = [Program.from_arrays(s) for s in m['samples']]; self.sample_ll = [np.asarray(x) for x in m['sample_ll']]
        self.lt, self.parts = self.target(self.prog)

    def result(self):
        burn = int(self.cfg.burn_frac * len(self.trace['ll']))
        rh = {k: split_rhat(np.array(v[burn:])) for k, v in self.trace.items() if len(v) > burn + 4}
        samples = Program.concat(self.samples) if self.samples else None
        return {'rhat': rh, 'swap_acc': [float(a / n) if n else float('nan') for n, a in self.swap_stats],
                'acceptance': self.kernel.acceptance(), 'move_stats': self.kernel.state()['stats'], 'betas': self.betas.tolist(),
                'n_samples': 0 if samples is None else samples.n, 'samples': samples,
                'sample_ll': np.concatenate(self.sample_ll) if self.sample_ll else np.zeros(0)}
