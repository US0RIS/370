"""Problem = prior space + propagator + observations/models, organised into SMC stages (ADR-2, ADR-5).

The solver only talks to the core through the api.py contract:
  propagator.propagate(TrajectoryParams, t_grid, tier) -> StateHistory
  model.loglik(StateHistory, Observation, TrajectoryParams) -> (logL (N,), diag)
"""
from __future__ import annotations
from dataclasses import dataclass, field, replace
import numpy as np

from ..api import Observation, ConstraintMode, StateHistory
from .program import Program, ProgramSpace, to_params

HARD, PROB, DIAG, OFF = ConstraintMode.HARD, ConstraintMode.PROB, ConstraintMode.DIAG, ConstraintMode.OFF


def _mode(o: Observation) -> ConstraintMode:
    return o.mode if isinstance(o.mode, ConstraintMode) else ConstraintMode(o.mode)


@dataclass
class Stage:
    index: int
    tau: float                 # elapsed time (direction-aware) at which all stage observations are evaluable
    t: float                   # absolute time
    hard: list                 # Observation (mode HARD)
    prob: list                 # Observation (mode PROB)
    label: str = ''

    @property
    def obs_ids(self): return [o.id for o in self.hard + self.prob]


@dataclass
class EvalResult:
    ll: dict                   # obs id -> (N,) log-likelihood (0/-inf for HARD)
    valid: np.ndarray          # (N,) physics validity
    feat: dict                 # per-particle features at tau_upto: lat, lon, trk, gs, alt, net_turn, fuel
    hist: StateHistory | None = None
    diag: dict = field(default_factory=dict)   # obs id -> diagnostics dict (only if requested)

    def hard_ok(self, ids):
        ok = self.valid.copy()
        for i in ids: ok &= np.isfinite(self.ll[i]) & (self.ll[i] > -np.inf)
        return ok

    def sum(self, ids):
        s = np.zeros(len(self.valid))
        for i in ids: s = s + self.ll[i]
        return s


def ascending(h: StateHistory) -> StateHistory:
    """Return the history with time ascending (backward propagation produces descending grids)."""
    if len(h.t) < 2 or h.t[1] > h.t[0]: return h
    kw = {}
    for k in ('lat', 'lon', 'alt', 'tas', 'gs', 'hdg', 'trk', 'vs', 'bank', 'mass', 'fuel', 'engines', 'leg_index'):
        kw[k] = getattr(h, k)[::-1]
    return StateHistory(t=h.t[::-1], valid=h.valid, why=h.why, t_exhaust=h.t_exhaust, **kw)


def zscore(obs: Observation, diag: dict, ll: np.ndarray | None = None) -> np.ndarray | None:
    """Standardised |residual| per particle (max over components), if derivable. Order of preference:
    diag['z'] (models may provide it) > |diag['residual']| / obs.sigma (scalar or broadcastable sigma) > None."""
    if diag is None: return None
    if 'z' in diag:
        z = np.abs(np.asarray(diag['z'], float))
        return z.reshape(z.shape[0], -1).max(1) if z.ndim > 1 else z
    r = diag.get('residual')
    if r is None: return None
    try:
        r = np.asarray(r, float); s = np.asarray(obs.sigma, float)
    except (TypeError, ValueError):
        return None
    if r.ndim == 0: return None
    z = np.abs(r) / s if s.ndim == 0 else np.abs(r) / s.reshape((1,) + s.shape) if r.ndim == s.ndim + 1 else None
    if z is None: return None
    return z.reshape(z.shape[0], -1).max(1) if z.ndim > 1 else z


class Problem:
    def __init__(self, space: ProgramSpace, propagator, observations: list[Observation], models: dict, *,
                 dt: float = 60.0, tier: int = 1, merge_window: float = 180.0, max_batch: int = 20000):
        self.space, self.prop, self.models = space, propagator, models
        self.dt, self.tier, self.merge_window, self.max_batch = float(dt), int(tier), float(merge_window), int(max_batch)
        self.n_evals = 0            # particle-propagations
        self.n_calls = 0
        self.skipped: list[tuple[str, str]] = []
        d = space.direction
        if d == -1 and not getattr(propagator, 'supports_backward', False):
            raise ValueError('propagator does not declare supports_backward=True (ADR-13); use the kinematic fallback')
        self.obs = {o.id: o for o in observations}
        self.diag_obs = [o for o in observations if _mode(o) == DIAG]
        timed, timefree = [], []
        for o in observations:
            m = _mode(o)
            if m in (OFF, DIAG): continue
            if o.model not in models:
                raise KeyError(f'observation {o.id}: no observation model named {o.model!r} is loaded')
            if o.t is None: timefree.append(o); continue
            tau = float(space.tau_of(o.t))
            if tau < -1e-6 or tau > space.T + 1e-6:
                self.skipped.append((o.id, f'outside the simulated window (tau={tau:.0f}s)')); continue
            timed.append((tau, o))
        timed.sort(key=lambda x: x[0])
        groups: list[list] = []
        for tau, o in timed:
            if groups and tau - groups[-1][0][0] <= self.merge_window: groups[-1].append((tau, o))
            else: groups.append([(tau, o)])
        self.stages: list[Stage] = []
        for g in groups:
            tau = max(x[0] for x in g)
            obs = [x[1] for x in g]
            self.stages.append(Stage(len(self.stages), tau, float(space.t_of(tau)),
                                     [o for o in obs if _mode(o) == HARD], [o for o in obs if _mode(o) == PROB],
                                     label='+'.join(o.id for o in obs)[:120]))
        if timefree or not self.stages or self.stages[-1].tau < space.T - 1e-6:
            # final stage at the end of the window: time-free constraints (coverage, fuel, debris) need the full path
            self.stages.append(Stage(len(self.stages), space.T, float(space.t_of(space.T)),
                                     [o for o in timefree if _mode(o) == HARD], [o for o in timefree if _mode(o) == PROB],
                                     label='end:' + '+'.join(o.id for o in timefree)[:100]))

    # ------------------------------------------------------------------------------------------------ helpers
    def all_obs_ids(self, upto_stage: int | None = None, kind: str = 'both'):
        st = self.stages if upto_stage is None else self.stages[:upto_stage + 1]
        ids = []
        for s in st:
            if kind in ('both', 'hard'): ids += [o.id for o in s.hard]
            if kind in ('both', 'prob'): ids += [o.id for o in s.prob]
        return ids

    def grid(self, tau_upto: float) -> np.ndarray:
        tau_upto = float(min(max(tau_upto, 0.0), self.space.T))
        g = np.arange(0.0, tau_upto + 1e-9, self.dt)
        extra = [float(self.space.tau_of(o.t)) for o in self.obs.values() if o.t is not None]
        extra = [x for x in extra if 0.0 <= x <= tau_upto]
        g = np.unique(np.concatenate([g, extra, [tau_upto]]))
        if len(g) < 2: g = np.array([0.0, max(tau_upto, 1.0)])
        return self.space.t_of(g)

    def propagate(self, prog: Program, tau_upto: float) -> StateHistory:
        tp = to_params(self.space, prog)
        h = self.prop.propagate(tp, self.grid(tau_upto), tier=self.tier)
        self.n_evals += prog.n; self.n_calls += 1
        return ascending(h)

    def hard_z(self, prog: Program, tau_upto: float, obs_list):
        """max_o z_o / tol_o per particle for HARD observations (None if some model gives no residual/z)."""
        r = self.evaluate(prog, tau_upto, obs_list, want_diag=True, mode_override=PROB)
        zn = np.zeros(prog.n)
        for o in obs_list:
            z = zscore(o, r.diag.get(o.id), r.ll[o.id])
            if z is None: return None
            zn = np.maximum(zn, np.where(np.isfinite(z), z, np.inf) / o.tol_sigma)
        return np.where(r.valid, zn, np.inf)

    def evaluate(self, prog: Program, tau_upto: float, obs_list, want_hist=False, want_diag=False,
                 mode_override: ConstraintMode | None = None, relax: dict | None = None) -> EvalResult:
        """relax: {obs id: c} evaluates those HARD observations as the relaxed indicator 1[z/tol <= c] (annealing)."""
        """Propagate to tau_upto and evaluate `obs_list` (Observation objects or ids). Batches large N."""
        obs_list = [self.obs[o] if isinstance(o, str) else o for o in obs_list]
        if prog.n > self.max_batch:
            parts = [self.evaluate(prog.take(np.arange(s, min(s + self.max_batch, prog.n))), tau_upto, obs_list,
                                   want_hist=False, want_diag=want_diag, mode_override=mode_override, relax=relax)
                     for s in range(0, prog.n, self.max_batch)]
            cat = lambda ds: {k: np.concatenate([d[k] for d in ds]) for k in ds[0]}
            diag = {}
            if want_diag:
                for oid in parts[0].diag:
                    diag[oid] = {k: np.concatenate([p.diag[oid][k] for p in parts]) for k in parts[0].diag[oid]
                                 if isinstance(parts[0].diag[oid][k], np.ndarray) and parts[0].diag[oid][k].ndim >= 1
                                 and parts[0].diag[oid][k].shape[0] == min(self.max_batch, prog.n)}
            return EvalResult(cat([p.ll for p in parts]), np.concatenate([p.valid for p in parts]), cat([p.feat for p in parts]),
                              None, diag)
        h = self.propagate(prog, tau_upto)
        tp = to_params(self.space, prog)
        valid = np.asarray(h.valid, bool).copy()
        ll, diag = {}, {}
        for o in obs_list:
            if relax and o.id in relax:
                l, dg = self.models[o.model].loglik(h, replace(o, mode=PROB), tp)
                z = zscore(o, dg, l)
                z = np.where(np.isfinite(z), z, np.inf) / o.tol_sigma
                ll[o.id] = np.where(z <= relax[o.id], 0.0, -np.inf)
                if want_diag: diag[o.id] = dg
                continue
            oo = o if mode_override is None else replace(o, mode=mode_override)
            l, dg = self.models[o.model].loglik(h, oo, tp)
            l = np.asarray(l, float).reshape(-1)
            l = np.where(np.isnan(l), -np.inf, l)
            ll[o.id] = l
            if want_diag: diag[o.id] = dg
        t_end = float(self.space.t_of(min(tau_upto, self.space.T)))
        s = h.at(t_end)
        trk = h.trk
        if trk.shape[0] > 1:
            dtr = (np.diff(trk, axis=0) + 540.0) % 360.0 - 180.0
            net = np.nansum(dtr, axis=0) * (1 if self.space.direction == 1 else 1)
        else:
            net = np.zeros(prog.n)
        feat = {'lat': s['lat'][0], 'lon': s['lon'][0], 'trk': s['trk'][0], 'gs': s['gs'][0], 'alt': s['alt'][0],
                'fuel': s['fuel'][0], 'net_turn': net}
        return EvalResult(ll, valid, feat, h if want_hist else None, diag)
