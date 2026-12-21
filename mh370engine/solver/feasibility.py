"""Feasibility search (ADR-3): differential evolution and CMA-ES over fixed-structure leg programs with a
penalty / slack formulation.  NON-PROBABILISTIC: results say "a trajectory satisfying these constraints exists
(witness attached)" or "none found within budget". Hit frequencies, population densities and best-penalty values
are never probabilities and must not be reported as such.

Penalty for a candidate x (structure fixed, continuous parameters free):
    slack_o   = max(0, z_o - tol_o)          z_o = standardised |residual| of observation o (problem.zscore)
    s_g       = sum_{o in g} slack_o^p       p = 2 (feasibility, smooth) or 1 (minimal relaxation, sparse)
    penalty   = sum_g w_g s_g + physics_penalty * 1[invalid] + fit_weight * chi2_prob
Feasible  <=>  every slack_o == 0 and physics valid. An observation whose model provides no residual/z is treated
as a binary constraint (slack = binary_slack when its HARD evaluation fails).
"""
from __future__ import annotations
from dataclasses import dataclass, field, replace
import math, time
import numpy as np

from ..api import ConstraintMode, LATERAL_MODES, SPEED_MODES
from . import program as P
from .program import Program, ProgramSpace
from .problem import zscore

NOTE = 'Feasibility search (ADR-3): non-probabilistic; hit frequencies are not probabilities.'


# ----------------------------------------------------------------------------------------------------- structure
@dataclass
class Structure:
    lat_mode: str = 'CTT'
    spd_mode: str = 'MACH'
    events: list = field(default_factory=list)     # list of (type_name, mode_name or None)

    @property
    def label(self):
        return f"{self.lat_mode}/{self.spd_mode}+" + ','.join(t if m is None else f'{t}:{m}' for t, m in self.events) if self.events \
            else f'{self.lat_mode}/{self.spd_mode}'

    @property
    def complexity(self): return len(self.events)


def default_structures(space: ProgramSpace, max_events: int = 3, lateral=None) -> list[Structure]:
    lat = lateral or [LATERAL_MODES[c] for c in space.lateral.codes]
    spd = SPEED_MODES[int(space.speed.codes[np.argmax(space.speed.p[space.speed.codes])])]
    out = []
    for k in range(0, max_events + 1):
        for lm in lat:
            out.append(Structure(lm, spd, [('course', None)] * k))
    return out


class Codec:
    """Maps a fixed Structure to/from a continuous vector with box bounds."""
    def __init__(self, space: ProgramSpace, st: Structure, tau_max: float | None = None):
        self.space, self.st = space, st
        self.tau_max = space.T if tau_max is None else tau_max
        names, lo, hi, wrap = [], [], [], []
        def add(nm, d, b=None):
            if d is not None and d.fixed: return
            l, h = b if b is not None else d.bounds()
            names.append(nm); lo.append(l); hi.append(h); wrap.append(bool(d is not None and d.wrap))
        for k, d in space.start.items(): add(f's.{k}', d)
        add('l.lat_param', space.l0lp())
        add('l.spd_param', space.speed_ranges[st.spd_mode])
        add('l.alt_tgt', space.alt); add('l.vs', space.vs); add('l.bank', space.bank)
        for j, (ty, md) in enumerate(st.events):
            names.append(f'e{j}.tau'); lo.append(0.0); hi.append(self.tau_max); wrap.append(False)
            if ty in ('course', 'mode'): add(f'e{j}.val', space.lat_param); add(f'e{j}.aux', space.bank)
            elif ty == 'speed': add(f'e{j}.val', space.speed_ranges[md])
            elif ty == 'alt': add(f'e{j}.val', space.alt); add(f'e{j}.aux', space.vs)
        for k, d in space.nuisance.items(): add(f'n.{k}', d)
        self.names, self.lo, self.hi, self.wrap = names, np.array(lo, float), np.array(hi, float), np.array(wrap)
        self.D = len(names)

    def decode(self, X: np.ndarray) -> Program:
        X = np.atleast_2d(X); n = X.shape[0]; sp = self.space; st = self.st
        p = P.empty(n, max(sp.max_events, len(st.events)), list(sp.nuisance) + list(sp.nuisance_bool))
        col = {nm: X[:, i] for i, nm in enumerate(self.names)}
        mid = lambda d: np.full(n, d.bounds()[0] if d.fixed else 0.5 * sum(d.bounds()))
        for k, d in sp.start.items(): p.start[k] = col.get(f's.{k}', mid(d)).copy()
        p.leg0['lat_mode'][:] = LATERAL_MODES.index(st.lat_mode); p.leg0['spd_mode'][:] = SPEED_MODES.index(st.spd_mode)
        p.leg0['lat_param'] = col.get('l.lat_param', mid(sp.l0lp())).copy()
        p.leg0['spd_param'] = col.get('l.spd_param', mid(sp.speed_ranges[st.spd_mode])).copy()
        p.leg0['alt_tgt'] = col.get('l.alt_tgt', mid(sp.alt)).copy(); p.leg0['vs'] = col.get('l.vs', mid(sp.vs)).copy()
        p.leg0['bank'] = col.get('l.bank', mid(sp.bank)).copy()
        for j, (ty, md) in enumerate(st.events):
            tyc = P.EVENT_TYPES.index(ty)
            p.ev_tau[:, j] = col[f'e{j}.tau']; p.ev_type[:, j] = tyc
            if ty == 'mode': p.ev_mode[:, j] = LATERAL_MODES.index(md)
            if ty == 'speed': p.ev_mode[:, j] = SPEED_MODES.index(md)
            if ty in ('course', 'mode'):
                p.ev_val[:, j] = col.get(f'e{j}.val', mid(sp.lat_param)); p.ev_aux[:, j] = col.get(f'e{j}.aux', mid(sp.bank))
            elif ty == 'speed': p.ev_val[:, j] = col.get(f'e{j}.val', mid(sp.speed_ranges[md]))
            elif ty == 'alt':
                p.ev_val[:, j] = col.get(f'e{j}.val', mid(sp.alt)); p.ev_aux[:, j] = col.get(f'e{j}.aux', mid(sp.vs))
        for k, d in sp.nuisance.items(): p.nuis[k] = col.get(f'n.{k}', mid(d)).copy()
        for k, pr in sp.nuisance_bool.items(): p.nuis[k] = np.full(n, pr >= 0.5)
        p.sort_events()
        return p


# ----------------------------------------------------------------------------------------------------- penalty
class Penalty:
    def __init__(self, problem, constraint_ids, fit_ids=(), *, power=2, group_weights=None, fit_weight=0.0,
                 physics_penalty=1e4, binary_slack=10.0, tol_override=None):
        self.pb = problem
        self.cons = [problem.obs[i] for i in constraint_ids]
        self.fit = [problem.obs[i] for i in fit_ids]
        self.power, self.fit_weight, self.physics_penalty, self.binary_slack = power, fit_weight, physics_penalty, binary_slack
        self.gw = group_weights or {}
        self.tol = tol_override or {}
        self.n_evals = 0

    @staticmethod
    def group_of(o): return o.group or o.id

    def components(self, prog: Program, tau_upto=None):
        tau = self.pb.space.T if tau_upto is None else tau_upto
        obs = self.cons + [o for o in self.fit if o not in self.cons]
        r = self.pb.evaluate(prog, tau, obs, want_diag=True, mode_override=ConstraintMode.PROB)
        self.n_evals += prog.n
        z, slack = {}, {}
        hard_eval = None
        for o in self.cons:
            zo = zscore(o, r.diag.get(o.id), r.ll[o.id])
            if zo is None:
                if hard_eval is None: hard_eval = self.pb.evaluate(prog, tau, [replace(x, mode=ConstraintMode.HARD) for x in self.cons])
                bad = ~np.isfinite(hard_eval.ll[o.id])
                slack[o.id] = np.where(bad, self.binary_slack, 0.0); z[o.id] = np.where(bad, np.inf, 0.0)
            else:
                z[o.id] = zo; slack[o.id] = np.maximum(0.0, zo - self.tol.get(o.id, o.tol_sigma))
        chi2 = np.zeros(prog.n)
        for o in self.fit:
            zo = zscore(o, r.diag.get(o.id), r.ll[o.id])
            chi2 += zo ** 2 if zo is not None else -2.0 * np.where(np.isfinite(r.ll[o.id]), r.ll[o.id], -1e6)
            z.setdefault(o.id, zo if zo is not None else np.full(prog.n, np.nan))
        return r, z, slack, chi2

    def __call__(self, prog: Program):
        r, z, slack, chi2 = self.components(prog)
        gs = {}
        for o in self.cons:
            g = self.group_of(o); gs[g] = gs.get(g, 0.0) + np.nan_to_num(slack[o.id], nan=self.binary_slack, posinf=self.binary_slack) ** self.power
        pen = np.zeros(prog.n)
        for g, s in gs.items(): pen = pen + self.gw.get(g, 1.0) * s
        pen = pen + self.physics_penalty * (~r.valid) + self.fit_weight * chi2
        feas = r.valid.copy()
        for o in self.cons: feas &= (slack[o.id] <= 0)
        return pen, feas, {'group_slack': gs, 'z': z, 'chi2': chi2, 'valid': r.valid, 'feat': r.feat}


# ----------------------------------------------------------------------------------------------------- optimisers
@dataclass
class SearchResult:
    method: str
    structure: str
    seed: int
    feasible: bool
    best_penalty: float
    best_x: list
    best_program: dict | None
    group_slack: dict
    z: dict
    n_evals: int
    wall_s: float
    at_bound: list
    coverage: dict
    trace: list
    names: list
    complexity: int = 0
    probabilistic: bool = False
    note: str = NOTE

    def to_dict(self):
        d = dict(self.__dict__); return d


def _coverage(Xn: np.ndarray, bins: int = 10) -> dict:
    """Exploration coverage of the normalised box: mean fraction of occupied 1-D bins, and of 2-D bins over
    the first few dimension pairs."""
    if len(Xn) == 0: return {'1d': 0.0, '2d': 0.0, 'n': 0}
    idx = np.clip((Xn * bins).astype(int), 0, bins - 1)
    c1 = float(np.mean([len(np.unique(idx[:, d])) / bins for d in range(Xn.shape[1])]))
    pairs = [(i, j) for i in range(min(Xn.shape[1], 8)) for j in range(i + 1, min(Xn.shape[1], 8))]
    c2 = float(np.mean([len(np.unique(idx[:, i] * bins + idx[:, j])) / bins ** 2 for i, j in pairs])) if pairs else c1
    return {'1d': c1, '2d': c2, 'n': int(len(Xn))}


class _Recorder:
    def __init__(self, codec, pen, cap=20000, rng=None):
        self.codec, self.pen, self.cap = codec, pen, cap
        self.X = []; self.best = (np.inf, None, None, False); self.trace = []; self.n = 0
        self.rng = rng or np.random.default_rng(0)
        self.first_feasible = None

    def __call__(self, X):  # X: (S, D)
        X = np.atleast_2d(X)
        X = np.where(self.codec.wrap, X % 360.0, X)
        prog = self.codec.decode(X)
        pen, feas, info = self.pen(prog)
        pen = np.where(np.isfinite(pen), pen, 1e12)
        self.n += len(X)
        span = np.where(self.codec.hi > self.codec.lo, self.codec.hi - self.codec.lo, 1.0)
        self.X.append(((X - self.codec.lo) / span)[: max(1, self.cap // 50)])
        i = int(np.argmin(pen))
        if pen[i] < self.best[0] or (feas[i] and not self.best[3]):
            self.best = (float(pen[i]), X[i].copy(), {k: float(v[i]) for k, v in info['group_slack'].items()}, bool(feas[i]),
                         {k: (float(v[i]) if v is not None else None) for k, v in info['z'].items()})
        if feas.any() and self.first_feasible is None: self.first_feasible = self.n
        self.trace.append(self.best[0])
        return pen


def run_de(problem, codec: Codec, pen: Penalty, *, seed=0, maxiter=60, popsize=15, max_evals=None, stop_on_feasible=True,
           x0=None):
    from scipy.optimize import differential_evolution
    rec = _Recorder(codec, pen)
    t0 = time.time()
    lo, hi = codec.lo, codec.hi
    fixed = hi <= lo
    hi = np.where(fixed, lo + 1e-9, hi)
    if codec.D == 0:
        rec(np.zeros((1, 0)))
    else:
        def f(Xt):  # (D, S)
            return rec(Xt.T)
        def cb(*a, **k):
            if stop_on_feasible and rec.best[3]: return True
            if max_evals and rec.n >= max_evals: return True
            return False
        init = 'latinhypercube'
        if x0 is not None:
            rng = np.random.default_rng(seed)
            pop = lo + (hi - lo) * rng.random((popsize * codec.D, codec.D)); pop[0] = np.clip(x0, lo, hi); init = pop
        try:
            differential_evolution(f, list(zip(lo, hi)), vectorized=True, updating='deferred', polish=False, seed=seed,
                                   maxiter=maxiter, popsize=popsize, tol=0, atol=0, callback=cb, init=init)
        except StopIteration:
            pass
    return _result('de', codec, rec, seed, t0)


def run_cmaes(problem, codec: Codec, pen: Penalty, *, seed=0, maxiter=100, popsize=None, sigma0=0.3, max_evals=None,
              stop_on_feasible=True, x0=None, restarts=2):
    """Compact (mu/mu_w, lambda)-CMA-ES (Hansen 2016 tutorial defaults) in the normalised box [0,1]^D with
    reflection at the bounds and IPOP restarts (population doubles)."""
    rec = _Recorder(codec, pen); rng = np.random.default_rng(seed); t0 = time.time()
    D = codec.D
    if D == 0:
        rec(np.zeros((1, 0))); return _result('cmaes', codec, rec, seed, t0)
    span = np.where(codec.hi > codec.lo, codec.hi - codec.lo, 1e-9)
    lam0 = popsize or (4 + int(3 * math.log(D)))
    for r in range(restarts + 1):
        lam = lam0 * (2 ** r); mu = lam // 2
        w = np.log(mu + 0.5) - np.log(np.arange(1, mu + 1)); w /= w.sum(); mueff = 1 / np.sum(w ** 2)
        cc = (4 + mueff / D) / (D + 4 + 2 * mueff / D); cs = (mueff + 2) / (D + mueff + 5)
        c1 = 2 / ((D + 1.3) ** 2 + mueff); cmu = min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((D + 2) ** 2 + mueff))
        damps = 1 + 2 * max(0, math.sqrt((mueff - 1) / (D + 1)) - 1) + cs
        chiN = math.sqrt(D) * (1 - 1 / (4 * D) + 1 / (21 * D * D))
        m = rng.random(D) if (x0 is None or r > 0) else np.clip((np.asarray(x0) - codec.lo) / span, 0, 1)
        sigma = sigma0; pc = np.zeros(D); ps = np.zeros(D); C = np.eye(D)
        for g in range(maxiter):
            Bv, Dv = None, None
            evals, B = np.linalg.eigh(C); evals = np.maximum(evals, 1e-20); Dd = np.sqrt(evals)
            Z = rng.standard_normal((lam, D)); Y = Z * Dd @ B.T; Xn = m + sigma * Y
            Xn = np.abs(Xn); Xn = 1 - np.abs(1 - (Xn % 2))          # reflect into [0, 1]
            f = rec(codec.lo + Xn * span)
            o = np.argsort(f); Ysel = (Xn[o[:mu]] - m) / sigma
            m_old = m; m = m + sigma * (w @ Ysel)
            invsqrtC = B @ np.diag(1 / Dd) @ B.T
            ps = (1 - cs) * ps + math.sqrt(cs * (2 - cs) * mueff) * invsqrtC @ ((m - m_old) / sigma)
            hsig = np.linalg.norm(ps) / math.sqrt(1 - (1 - cs) ** (2 * (g + 1))) / chiN < 1.4 + 2 / (D + 1)
            pc = (1 - cc) * pc + hsig * math.sqrt(cc * (2 - cc) * mueff) * ((m - m_old) / sigma)
            C = (1 - c1 - cmu) * C + c1 * (np.outer(pc, pc) + (1 - hsig) * cc * (2 - cc) * C) + cmu * (Ysel.T * w) @ Ysel
            sigma *= math.exp((cs / damps) * (np.linalg.norm(ps) / chiN - 1))
            if stop_on_feasible and rec.best[3]: break
            if max_evals and rec.n >= max_evals: break
            if sigma < 1e-6 or np.max(Dd) * sigma < 1e-7: break
        if (stop_on_feasible and rec.best[3]) or (max_evals and rec.n >= max_evals): break
    return _result('cmaes', codec, rec, seed, t0)


def _result(method, codec, rec, seed, t0):
    pen, x, gs, feas = rec.best[:4]
    z = rec.best[4] if len(rec.best) > 4 else {}
    at_bound = []
    prog_d = None
    if x is not None:
        span = np.where(codec.hi > codec.lo, codec.hi - codec.lo, 1.0)
        xn = (x - codec.lo) / span
        at_bound = [codec.names[i] for i in range(codec.D) if not codec.wrap[i] and (xn[i] < 0.01 or xn[i] > 0.99)]
        prog_d = codec.decode(x[None, :]).to_dict(0, codec.space)
    Xn = np.concatenate(rec.X) if rec.X else np.zeros((0, codec.D))
    return SearchResult(method, codec.st.label, seed, bool(feas), float(pen), [] if x is None else x.tolist(), prog_d,
                        gs or {}, z or {}, rec.n, time.time() - t0, at_bound, _coverage(Xn), rec.trace[-200:], codec.names,
                        complexity=codec.st.complexity)


def search(problem, constraint_ids, *, fit_ids=(), structures=None, methods=('de', 'cmaes'), seeds=(0, 1), max_events=2,
           max_evals_per_run=20000, power=2, stop_on_feasible=True, group_weights=None, fit_weight=0.0, should_stop=None,
           de_kw=None, cma_kw=None, on_result=None):
    """Budgeted multi-structure, multi-seed, multi-method feasibility search. Returns dict with every run's
    SearchResult (as dict), the first feasible witness (if any), and the per-structure best penalties."""
    structures = structures or default_structures(problem.space, max_events)
    pen = Penalty(problem, constraint_ids, fit_ids, power=power, group_weights=group_weights, fit_weight=fit_weight)
    runs, witness = [], None
    for st in structures:
        codec = Codec(problem.space, st)
        for meth in methods:
            for sd in seeds:
                if should_stop and should_stop() in ('pause', 'stop'):
                    return {'runs': runs, 'witness': witness, 'interrupted': True, 'probabilistic': False, 'note': NOTE}
                if meth == 'de':
                    kw = dict(maxiter=200, popsize=10); kw.update(de_kw or {})
                    r = run_de(problem, codec, pen, seed=sd, max_evals=max_evals_per_run, stop_on_feasible=stop_on_feasible, **kw)
                else:
                    kw = dict(maxiter=300); kw.update(cma_kw or {})
                    r = run_cmaes(problem, codec, pen, seed=sd, max_evals=max_evals_per_run, stop_on_feasible=stop_on_feasible, **kw)
                runs.append(r.to_dict())
                if on_result: on_result(r)
                if r.feasible and witness is None:
                    witness = r.to_dict()
                    if stop_on_feasible:
                        return {'runs': runs, 'witness': witness, 'interrupted': False, 'probabilistic': False, 'note': NOTE}
    return {'runs': runs, 'witness': witness, 'interrupted': False, 'probabilistic': False, 'note': NOTE}
