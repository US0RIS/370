"""Arc-bridging sequential Monte Carlo (ADR-2) with family-stratified resampling (ADR-4).

Target sequence over full leg programs theta (prior p, stage likelihoods L_s):
    pi_{s,phi}(theta)  ∝  p(theta) * prod_{r<s} L_r(theta) * 1_hard_s(theta) * L_s^prob(theta)^phi ,  phi: 0 -> 1
Because L_r depends only on the part of theta before tau_r, the not-yet-observed part ("future": events after
tau_{s-1}) is distributed under pi_{s-1,1} exactly as under the prior. Each stage therefore:
  1. extend   – regenerate the future from the (memoryless, truncated Poisson) prior: an exact Gibbs step, weights
                unchanged. Optional arc-guided multiple-try extension (K prior futures, select one ∝ guide g) with the
                proper-weighting correction w *= mean_k(g_k) / g_selected (requires g > 0 on supp(pi_s)).
  2. hard     – incremental weight 1_hard_s (indicator constraints and physics validity become evaluable here).
  3. temper   – adaptive phi increments chosen by bisection so that the conditional ESS
                CESS = (sum_i W_i w_i)^2 / sum_i W_i w_i^2 >= ess_target (fraction of N); W *= L^dphi; logZ += log sum W w.
                After each increment: family-stratified resampling when ESS < resample_threshold * N, then n_mcmc
                Metropolis-Hastings rejuvenation moves (mcmc.Kernel) invariant for pi_{s,phi}.
The product of the normalised incremental weights estimates the marginal likelihood Z (unbiased in Z; logZ has the
usual small negative bias). Family evidence: Z_f = Z * M_f with M_f the final posterior mass of family f.
"""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
import math, time
import numpy as np

from . import program as P
from .program import Program, sample_prior, sample_events_in
from .mcmc import Kernel, Target
from .resample import family_stratified, ess as ess_of
from ..api import LATERAL_MODES


@dataclass
class SMCConfig:
    n_particles: int = 2000
    ess_target: float = 0.5           # CESS fraction for adaptive tempering
    resample_threshold: float = 0.5
    n_mcmc: int = 5                   # MH moves after every tempering increment
    max_temper_steps: int = 60
    min_quota: int = 10               # ADR-4 minimum particles per family
    quota_frac: float = 0.5
    mass_floor: float = 1e-4
    lat_band: float = 2.0             # deg, family end-latitude band
    turn_deadband: float = 30.0       # deg, net turn below this = 'S' (straight)
    guided: bool = False
    guided_k: int = 8
    guided_beta: float = 0.3          # guide g = L_s^beta * 1_hard
    rescue_attempts: int = 2
    hard_annealing: bool = True       # nested-tolerance annealing of hard constraints (needs model residuals/z)
    max_relax_steps: int = 40
    max_evals: float = float('inf')   # particle propagations budget
    max_wall_s: float = float('inf')
    move_probs: dict = field(default_factory=dict)
    pop_move: bool = True             # population-covariance random walk (mcmc 'rw_pop')
    n_mcmc_max: int = 0               # > n_mcmc: keep moving until min_moves accepted moves per particle (adaptive)
    min_moves: float = 0.0            # accepted moves each particle should have made (median) before stopping
    stratify: str = 'none'            # 'lat_mode': one independent sub-population per leg0 lateral mode (see below)
    fuel_lookahead: bool = False      # guide the middle stages with P(MEFE in the log-on window | state) (see below)
    lookahead_kappa: float = 0.02     # fractional sd of the predicted MEFE time per hour of horizon
    min_jump: float = 0.0             # > 0: keep moving (up to n_mcmc_max) until the median particle's accumulated
                                      # standardised squared jump of the stage-time state reaches min_jump (see _move)
    late_stages: int = 0              # the last `late_stages` stages use the late_* rejuvenation settings below
    late_n_mcmc: int = 0
    late_n_mcmc_max: int = 0
    late_min_moves: float = 0.0
    late_min_jump: float = 0.0
    strata_alloc: str = 'equal'       # 'equal' | 'sqrt_mass': particles per stratum at resampling (see _strata_counts)
    strata_min_frac: float = 0.05     # floor of the per-stratum allocation (fraction of N) with 'sqrt_mass'

    @classmethod
    def from_dict(cls, d):
        known = {k: v for k, v in (d or {}).items() if k in cls.__dataclass_fields__}
        return cls(**known)


def family_codes(prog: Program, feat: dict, tau_w: float, lat_band: float, deadband: float, structural: bool = False):
    """Vectorised ADR-4 family key: (#events in window, lateral-mode sequence, end-lat band, net turn sign).
    Returns (int64 codes (N,), dict code -> human-readable key)."""
    n = prog.n
    k = np.sum(prog.ev_tau <= tau_w, 1)
    seq = prog.leg0['lat_mode'].astype(np.int64) + 1
    last = prog.leg0['lat_mode'].copy()
    for j in range(prog.E):
        m = (prog.ev_tau[:, j] <= tau_w) & (prog.ev_type[:, j] == P.MODE) & (prog.ev_mode[:, j] != last)
        seq = np.where(m, seq * 8 + prog.ev_mode[:, j] + 1, seq); last = np.where(m, prog.ev_mode[:, j], last)
    turn = np.where(feat['net_turn'] > deadband, 2, np.where(feat['net_turn'] < -deadband, 0, 1))
    band = np.zeros(n, np.int64) if structural else (np.floor(np.nan_to_num(feat['lat']) / lat_band).astype(np.int64) + 100)
    code = ((k.astype(np.int64) * (1 << 30) + seq) * 256 + band) * 4 + turn
    names = {}
    for c in np.unique(code):
        i = int(np.flatnonzero(code == c)[0])
        s = int(seq[i]); digits = []
        while s > 0: digits.append(s % 8 - 1); s //= 8
        modes = '>'.join(LATERAL_MODES[d] for d in reversed(digits))
        lb = '' if structural else f'|lat[{(band[i] - 100) * lat_band:+.0f},{(band[i] - 99) * lat_band:+.0f})'
        names[int(c)] = f'k{int(k[i])}|{modes}{lb}|{"LSR"[turn[i]]}'
    return code, names


class ArcBridgingSMC:
    def __init__(self, problem, cfg: SMCConfig, seed: int = 0, rng=None, log=None):
        self.pb = problem; self.cfg = cfg
        self.rng = rng if rng is not None else np.random.default_rng(seed)
        self.kernel = Kernel(problem.space, cfg.move_probs, population=cfg.pop_move)
        self.log = log or (lambda *a, **k: None)
        self.stage = 0; self.phase = 'init'; self.phi = 0.0
        self.prog: Program | None = None; self.W = None; self.logZ = 0.0
        self.lt = None; self.parts = None
        self.records: list[dict] = []
        self.families: dict[str, dict] = {}   # structural family registry
        self.n_temper = 0; self.t_stage0 = time.time(); self.wall = 0.0
        self.status = 'running'; self.fail_info = None
        self.relax = None                     # current tolerance multiplier during hard-constraint annealing
        self.events: list[dict] = []          # emitted since last drain
        self._acc = []
        self.S = None; self.Wm = None; self.logZm = None; self.strata_codes = None    # stratification (cfg.stratify)
        if cfg.stratify not in ('none', None, 'lat_mode'):
            raise ValueError(f"smc.stratify must be 'none' or 'lat_mode', not {cfg.stratify!r}")
        self.kernel.fix_lat_mode = cfg.stratify == 'lat_mode'
        self._install_guides()

    def _install_guides(self):
        """fuel_lookahead: one guide observation per stage before the end-of-flight log-on stage (see
        obs.kinematic_models.LogonLookaheadModel). Guides change only the intermediate targets (Target telescopes them),
        never the final target or Z."""
        pb = self.pb
        if not self.cfg.fuel_lookahead:
            if getattr(pb, 'guides', None): pb.guides = {}
            return
        from dataclasses import replace as _replace
        from ..api import ConstraintMode
        from ..obs.kinematic_models import LogonLookaheadModel
        lg = [o for st in pb.stages for o in st.prob + st.hard if o.model == 'logon' and (o.meta or {}).get('type', 'eof_logon') == 'eof_logon']
        if not lg or pb.space.direction != 1:
            pb.guides = {}; return
        o = lg[0]
        s_log = next(i for i, st in enumerate(pb.stages) if o in st.prob + st.hard)
        pb.models.setdefault('logon_lookahead', LogonLookaheadModel())
        m = o.meta or {}
        meta = {'t_logon': float(o.t), 'delay_range_s': tuple(m.get('delay_range_s', (100.0, 240.0))),
                'edge_sigma_s': float(m.get('edge_sigma_s', 10.0)), 'kappa': float(self.cfg.lookahead_kappa)}
        pb.guides = {i: _replace(o, id=f'GUIDE-{o.id}-s{i}', kind='guide', t=float(pb.stages[i].t), model='logon_lookahead',
                                 mode=ConstraintMode.PROB, meta=dict(meta), group=None, depends_on=[o.id])
                     for i in range(s_log)}

    # ------------------------------------------------------------------------------------------- state
    def get_state(self) -> dict:
        arr = self.prog.to_arrays('p_') if self.prog is not None else {}
        meta = dict(stage=self.stage, phase=self.phase, phi=self.phi, logZ=self.logZ, records=self.records,
                    families=self.families, n_temper=self.n_temper, wall=self.wall, status=self.status, relax=self.relax,
                    fail_info=self.fail_info, kernel=self.kernel.state(), n_evals=self.pb.n_evals,
                    rng=self.rng.bit_generator.state, cfg=asdict(self.cfg))
        if self.S is not None:
            arr = {**arr, 'S': self.S, 'Wm': self.Wm}
            meta.update(logZm=[float(x) for x in self.logZm], strata_codes=[int(c) for c in self.strata_codes])
        return {'arrays': {**arr, **({'W': self.W} if self.W is not None else {})}, 'meta': meta}

    def load_state(self, st: dict):
        m = st['meta']; a = st['arrays']
        self.stage, self.phase, self.phi, self.logZ = m['stage'], m['phase'], m['phi'], m['logZ']
        self.records, self.families, self.n_temper, self.wall = m['records'], m['families'], m['n_temper'], m['wall']
        self.status, self.fail_info = m['status'], m['fail_info']
        self.relax = m.get('relax')
        self.kernel.load_state(m['kernel']); self.pb.n_evals = m['n_evals']
        self.rng.bit_generator.state = m['rng']
        if 'p_ev_tau' in a:
            self.prog = Program.from_arrays(a, 'p_'); self.W = np.asarray(a['W'])
            if 'S' in a:
                self.S = np.asarray(a['S']); self.Wm = np.asarray(a['Wm'])
                self.logZm = np.asarray(m['logZm'], float); self.strata_codes = np.asarray(m['strata_codes'])
            if self.phase == 'temper':
                self._refresh()
        self.t_stage0 = time.time()

    # ------------------------------------------------------------------------------------------- helpers
    @property
    def N(self): return self.cfg.n_particles

    def _target(self, phi=None):
        return Target(self.pb, self.stage, self.phi if phi is None else phi, relax=self.relax)

    def _refresh(self):
        t = self._target(); self.lt, self.parts = t(self.prog)

    def _emit(self, type_, **kw):
        self.events.append({'type': type_, **kw})

    def drain_events(self):
        e, self.events = self.events, []
        return e

    def ess(self): return ess_of(self.W)

    # ---- stratification: K independent sub-populations (one per leg0 lateral mode), each with its own normalised
    # weights Wm and evidence Z_m (log p(m) included); global weights W_i = Wm_i Z_{S_i} / sum_m Z_m. Mass moves
    # between strata only through the Z_m estimates, never through resampling noise.
    def _strata_init(self):
        sp = self.pb.space
        codes = np.array([c for c in sp.lateral.codes if sp.lateral.p[c] > 0])
        K = len(codes); cnt = np.full(K, self.N // K); cnt[: self.N % K] += 1
        self.S = np.repeat(np.arange(K), cnt); self.strata_codes = codes
        self.prog.leg0['lat_mode'] = codes[self.S].astype(self.prog.leg0['lat_mode'].dtype)
        p = sp.lateral.p[codes] / np.sum(sp.lateral.p[codes])
        self.logZm = np.log(p); self.Wm = 1.0 / cnt[self.S]
        self._sync()

    def _sync(self):
        ok = np.isfinite(self.logZm)
        mx = np.max(self.logZm[ok]) if ok.any() else 0.0
        self.logZ = float(mx + math.log(np.sum(np.exp(self.logZm[ok] - mx)))) if ok.any() else -np.inf
        f = np.where(ok, np.exp(np.where(ok, self.logZm, 0.0) - self.logZ), 0.0)
        self.W = self.Wm * f[self.S]

    def _reweight_log(self, lw):
        """W *= exp(lw) (lw may be -inf); logZ (and logZ_m) += log of the weighted mean. Returns False if all die."""
        lw = np.asarray(lw, float)
        if self.S is None:
            ok = np.isfinite(lw) & (self.W > 0)
            if not ok.any(): return False
            mx = float(np.max(lw[ok])); w = np.exp(np.where(ok, lw - mx, -np.inf))
            a = float(np.sum(self.W * w))
            if not a > 0: return False
            self.logZ += math.log(a / self.W.sum()) + mx; self.W = self.W * w / a
            return True
        for m in range(len(self.strata_codes)):
            r = self.S == m
            ok = r & np.isfinite(lw) & (self.Wm > 0)
            if not ok.any() or not np.isfinite(self.logZm[m]):
                self.logZm[m] = -np.inf; self.Wm[r] = 0.0; continue
            mx = float(np.max(lw[ok])); w = np.exp(np.where(ok, lw - mx, -np.inf))
            a = float(np.sum(self.Wm[r] * w[r]))
            if not a > 0:
                self.logZm[m] = -np.inf; self.Wm[r] = 0.0; continue
            self.logZm[m] += math.log(a / self.Wm[r].sum()) + mx; self.Wm[r] = self.Wm[r] * w[r] / a
        if not np.any(np.isfinite(self.logZm)): return False
        self._sync()
        return True

    def _reweight(self, w):
        w = np.asarray(w, float)
        with np.errstate(divide='ignore'):
            return self._reweight_log(np.log(w))

    def _needs_resample(self):
        if self.S is None: return self.ess() < self.cfg.resample_threshold * self.N
        for m in range(len(self.strata_codes)):
            r = self.S == m
            if np.isfinite(self.logZm[m]) and self.Wm[r].sum() > 0 and ess_of(self.Wm[r]) < self.cfg.resample_threshold * r.sum():
                return True
        return False

    def _strata_counts(self, alive):
        """Particles per stratum after resampling. 'equal': keep the current counts; slots of dead strata go to the live
        ones. 'sqrt_mass': a floor of strata_min_frac*N per live stratum, the rest in proportion to sqrt(current stratum
        mass) (largest remainder). The count only decides how many particles represent a stratum; each stratum keeps its
        own normalised weights and evidence, so the estimator is unchanged in expectation for any allocation that
        depends on the past only; sqrt(mass) spends the particles where the mode-weight error comes from (the strata
        with mass) and keeps the floor as a hedge for strata whose evidence can still rise later."""
        K = len(self.strata_codes)
        cnt = np.array([np.sum(self.S == m) for m in range(K)])
        live = np.flatnonzero(alive)
        if not len(live): return cnt
        if self.cfg.strata_alloc == 'sqrt_mass':
            P = np.where(alive, np.exp(np.where(np.isfinite(self.logZm), self.logZm - self.logZ, -np.inf)), 0.0)
            fl = max(int(self.cfg.strata_min_frac * self.N), 1)
            if fl * len(live) >= self.N: fl = self.N // len(live)
            rest = self.N - fl * len(live)
            sh = np.sqrt(P[live]); sh = sh / sh.sum() if sh.sum() > 0 else np.full(len(live), 1.0 / len(live))
            x = rest * sh; add = np.floor(x).astype(int)
            for j in np.argsort(-(x - add))[: rest - add.sum()]: add[j] += 1
            cnt = np.zeros(K, int); cnt[live] = fl + add
            return cnt
        if (~alive).any():        # slots of dead strata go to the live ones
            free = int(cnt[~alive].sum()); cnt[~alive] = 0
            add = np.full(len(live), free // len(live)); add[: free % len(live)] += 1
            cnt[live] += add
        return cnt

    def _resample(self):
        st = self.pb.stages[self.stage]
        codes, _ = family_codes(self.prog, self.parts['feat'], st.tau, self.cfg.lat_band, self.cfg.turn_deadband)
        if self.S is None:
            alive = self.W > 0
            idx, neww, alloc = family_stratified(self.rng, np.where(alive, self.W, 0.0), codes, self.N,
                                                 self.cfg.min_quota, self.cfg.quota_frac, self.cfg.mass_floor)
            self.prog = self.prog.take(idx); self.W = neww
        else:
            K = len(self.strata_codes)
            alive = np.array([np.isfinite(self.logZm[m]) and self.Wm[self.S == m].sum() > 0 for m in range(K)])
            cnt = self._strata_counts(alive)
            idx, S, Wm, alloc = [], [], [], {}
            for m in np.flatnonzero(alive):
                rows = np.flatnonzero(self.S == m)
                i_m, w_m, a_m = family_stratified(self.rng, self.Wm[rows], codes[rows], int(cnt[m]),
                                                  self.cfg.min_quota, self.cfg.quota_frac, self.cfg.mass_floor)
                idx.append(rows[i_m]); S.append(np.full(len(i_m), m)); Wm.append(w_m / w_m.sum())
                for k, v in a_m.items(): alloc[k] = alloc.get(k, 0) + v
            idx = np.concatenate(idx); self.S = np.concatenate(S); self.Wm = np.concatenate(Wm)
            self.prog = self.prog.take(idx); self._sync()
        self.lt = self.lt[idx]
        self.parts = {'lp': self.parts['lp'][idx], 'ok': self.parts['ok'][idx], 'll_done': self.parts['ll_done'][idx],
                      'll_cur': self.parts['ll_cur'][idx], 'feat': {k: v[idx] for k, v in self.parts['feat'].items()},
                      'll': {k: v[idx] for k, v in self.parts['ll'].items()}}
        return alloc

    def _late(self):
        c = self.cfg
        return c.late_stages > 0 and self.stage >= len(self.pb.stages) - c.late_stages

    JUMP_FEATS = ('lat', 'lon', 'gs', 'alt', 'fuel')

    def _move(self, n):
        """n_mcmc MH sweeps, then more (up to n_mcmc_max) until the median live particle has (a) made min_moves accepted
        moves and (b) accumulated a standardised squared jump >= min_jump. (b) measures how far the particles actually
        travelled: the jump of the stage-time state (lat, lon, ground speed, altitude, fuel), each coordinate divided by
        its weighted population sd at the start of the sweep. min_jump = 1 means the median particle moved about one
        posterior sd (summed over the coordinates) away from where resampling left it. Every sweep is pi-invariant; the
        number of sweeps is decided by a population statistic (a median over all particles, like min_moves), whose
        dependence on any single particle is O(1/N), the usual adaptive-SMC argument for leaving the target unchanged."""
        c = self.cfg
        late = self._late()
        if late:
            n = max(n, int(c.late_n_mcmc or 0))
            nmax = max(n, int(c.late_n_mcmc_max or c.n_mcmc_max or 0))
            min_moves, min_jump = (c.late_min_moves or c.min_moves), (c.late_min_jump or c.min_jump)
        else:
            nmax = max(n, int(c.n_mcmc_max or 0)); min_moves, min_jump = c.min_moves, c.min_jump
        t = self._target()
        acc = []
        if c.pop_move:
            self.kernel.set_population(self.prog, self.W if self.S is None else self.Wm, t.tau)
        live = self.W > 0
        moved = np.zeros(self.N); jump = np.zeros(self.N)
        sd = None
        if min_jump:
            # per-particle scale: the weighted sd within the particle's stratum (whole population if unstratified)
            groups = [np.ones(self.N, bool)] if self.S is None else [self.S == m for m in range(len(self.strata_codes))]
            Wg = self.W if self.S is None else self.Wm
            sd = {k: np.ones(self.N) for k in self.JUMP_FEATS}
            for r in groups:
                w = np.where(r, Wg, 0.0)
                if not w.sum() > 0: continue
                w = w / w.sum()
                for k in self.JUMP_FEATS:
                    x = np.nan_to_num(np.asarray(self.parts['feat'][k], float))
                    if k == 'lon':
                        x0 = x[np.argmax(w)]; x = (x - x0 + 180.0) % 360.0 - 180.0
                    m = np.sum(w * x); sd[k][r] = max(float(np.sqrt(np.sum(w * (x - m) ** 2))), 1e-9)
        i = 0
        while i < nmax:
            lt0 = self.lt.copy()
            f0 = {k: np.asarray(self.parts['feat'][k], float).copy() for k in sd} if sd else None
            self.prog, self.lt, self.parts, mv, a = self.kernel.step(self.prog, self.lt, self.parts, t, self.rng)
            if a == a: acc.append(a)
            moved += (self.lt != lt0)
            if sd:
                for k in sd:
                    d = np.asarray(self.parts['feat'][k], float) - f0[k]
                    if k == 'lon': d = (d + 180.0) % 360.0 - 180.0
                    jump += np.nan_to_num(d / sd[k]) ** 2
            i += 1
            if i >= n and (not min_moves or np.median(moved[live]) >= min_moves) \
                    and (not min_jump or np.median(jump[live]) >= min_jump):
                break
        self._acc += acc
        self.n_moves_last = i
        self.n_moves_total = getattr(self, 'n_moves_total', 0) + i
        self.jump_last = float(np.median(jump[live])) if sd else None
        return float(np.mean(acc)) if acc else float('nan')

    def budget_exceeded(self):
        return self.pb.n_evals >= self.cfg.max_evals or self.wall >= self.cfg.max_wall_s

    # ------------------------------------------------------------------------------------------- units of work
    def advance(self):
        """Do one unit of work. Returns False when finished (done/failed/budget)."""
        t_unit = time.time()
        try:
            if self.phase in ('done', 'failed', 'budget'): return False
            if self.budget_exceeded():
                self.phase = 'budget'; self.status = 'budget_exhausted'
                self._emit('warning', msg=f'budget exhausted at stage {self.stage} phi={self.phi:.3f}')
                return False
            if self.phase == 'init':
                self.prog = sample_prior(self.pb.space, self.rng, self.N); self.W = np.full(self.N, 1.0 / self.N)
                if self.cfg.stratify == 'lat_mode': self._strata_init()
                self.phase = 'hard'; self.t_stage0 = time.time()
                return True
            if self.phase == 'extend':
                self._extend(); self.phase = 'hard'; return True
            if self.phase == 'hard':
                return self._hard()
            if self.phase == 'temper':
                return self._temper()
        finally:
            self.wall += time.time() - t_unit
        return False

    def _extend(self):
        tau_prev = self.pb.stages[self.stage - 1].tau
        st = self.pb.stages[self.stage]
        if self.cfg.guided and st.prob:
            K = self.cfg.guided_k; N = self.N
            big = self.prog.take(np.repeat(np.arange(N), K))
            sample_events_in(self.pb.space, self.rng, big, np.arange(N * K), tau_prev)
            t = Target(self.pb, self.stage, 1.0)
            parts = t.evaluate(big)
            lg = np.where(parts['ok'], self.cfg.guided_beta * parts['ll_cur'], -np.inf).reshape(N, K)
            mx = np.max(lg, 1, keepdims=True)
            g = np.exp(lg - np.where(np.isfinite(mx), mx, 0.0))
            gs = g.sum(1)
            sel = np.zeros(N, int); alive = gs > 0
            u = self.rng.random(N)
            cg = np.cumsum(g, 1) / np.where(gs > 0, gs, 1.0)[:, None]
            sel[alive] = np.minimum((cg[alive] < u[alive, None]).sum(1), K - 1)
            rows = np.arange(N) * K + sel
            new = big.take(rows)
            # proper weighting: mean_k g_k / g_sel (common max factor cancels)
            corr = np.where(alive, (gs / K) / np.maximum(g[np.arange(N), sel], 1e-300), 0.0)
            Wn = self.W * corr
            if Wn.sum() > 0:
                self.prog = new; self._reweight(corr)
                self._emit('log', msg=f'guided extension stage {self.stage}: K={K}, alive {alive.mean():.2f}')
                return
            self._emit('warning', msg=f'guided extension killed all particles at stage {self.stage}; unguided fallback')
        sample_events_in(self.pb.space, self.rng, self.prog, np.arange(self.N), tau_prev)

    def _anneal_hard(self, st):
        """Subset-simulation style annealing for indicator constraints: nested sets {z/tol <= c_j}, c_j decreasing to 1,
        each chosen so that a fraction ess_target of the weight survives; incremental weight = indicator, so
        Z_{c_j}/Z_{c_{j-1}} is estimated by the surviving weight (exact for nested sets). MCMC under each relaxed target.
        Assumes the model's HARD rule is z <= tol (api.ObservationModel convention)."""
        zn = self.pb.hard_z(self.prog, st.tau, st.hard)
        if zn is None: return
        cprev = np.inf
        for it in range(self.cfg.max_relax_steps):
            alive = self.W > 0
            frac = float(self.W[alive & (zn <= 1.0)].sum())
            if frac >= self.cfg.ess_target: break
            o = np.argsort(np.where(alive, zn, np.inf)); cw = np.cumsum(self.W[o])
            c = float(zn[o][min(np.searchsorted(cw, self.cfg.ess_target), len(o) - 1)])
            c = max(min(c, 0.95 * cprev if np.isfinite(cprev) else c), 1.0)
            if not np.isfinite(c): break
            keep = zn <= c
            Wn = self.W * keep
            if not Wn.sum() > 0: break
            self._reweight(keep)
            self.relax = c; cprev = c
            self._refresh()
            if self._needs_resample(): self._resample()
            self._move(self.cfg.n_mcmc)
            self._emit('progress', stage=self.stage, phi=0.0, relax=c, ess=self.ess(), logZ=self.logZ)
            zn = self.pb.hard_z(self.prog, st.tau, st.hard)
            if c <= 1.0: break
        self.relax = None

    def _hard(self):
        st = self.pb.stages[self.stage]
        self.phi = 0.0
        if st.hard and self.cfg.hard_annealing:
            self._anneal_hard(st)
        prev = (self.prog.copy(), self.W.copy(), None if self.S is None else (self.S.copy(), self.Wm.copy(), self.logZm.copy(), self.logZ))
        for attempt in range(self.cfg.rescue_attempts + 1):
            self._refresh()
            ok = self.parts['ok']
            Wn = self.W * ok
            if Wn.sum() > 0: break
            if attempt == self.cfg.rescue_attempts or self.stage == 0:
                # Record which constraints killed everything (per observation kill fractions)
                kills = {oid: float(np.mean(~np.isfinite(self.parts['ll'][oid]) | (self.parts['ll'][oid] == -np.inf)))
                         for oid in self._target().hard}
                kills['physics'] = float(np.mean(~self.pb.evaluate(self.prog, st.tau, []).valid))
                self.fail_info = {'stage': self.stage, 'label': st.label, 'kill_fraction': kills}
                self.phase = 'failed'; self.status = 'no_admissible_particles'
                self._emit('warning', msg=f'all particles inadmissible at stage {self.stage} ({st.label})', detail=self.fail_info)
                self._record(st, acc=float('nan'))
                return False
            # rescue: restore, re-draw futures (guided if possible) and retry
            self._emit('log', msg=f'rescue attempt {attempt + 1} at stage {self.stage}')
            self.prog, self.W = prev[0].copy(), prev[1].copy()
            if prev[2] is not None:
                self.S, self.Wm, self.logZm, self.logZ = prev[2][0].copy(), prev[2][1].copy(), prev[2][2].copy(), prev[2][3]
            g0 = self.cfg.guided; self.cfg.guided = True
            self._extend(); self.cfg.guided = g0
        # family deaths caused by hard constraints
        fam_before = self._structural_mass(self.W)
        self._reweight(ok)
        fam_after = self._structural_mass(self.W)
        for f in fam_before:
            if fam_after.get(f, 0.0) <= 0:
                killers = [oid for oid in [o.id for o in st.hard] if np.any(~np.isfinite(self.parts['ll'][oid]))]
                self._family_died(f, killers or ['physics'])
        self.phase = 'temper'; self.n_temper = 0
        if not st.prob:
            self.phi = 1.0
        return self._temper(first=True)

    def _structural_mass(self, W):
        st = self.pb.stages[self.stage]
        codes, names = family_codes(self.prog, self.parts['feat'], st.tau, self.cfg.lat_band, self.cfg.turn_deadband, structural=True)
        out = {}
        for c, nm in names.items():
            m = float(W[codes == c].sum())
            if m > 0: out[nm] = out.get(nm, 0.0) + m
        return out

    def _family_died(self, f, killers):
        info = self.families.setdefault(f, {'first_stage': self.stage, 'last_stage': self.stage, 'status': 'alive'})
        if info['status'] == 'dead': return
        info.update(status='dead', killed_by=killers, died_stage=self.stage)
        self._emit('family_died', family=f, stage=self.stage, killed_by=killers)

    def _temper(self, first=False):
        st = self.pb.stages[self.stage]
        fam_before = self._structural_mass(self.W)
        if self.phi < 1.0:
            ll = np.where(np.isfinite(self.parts['ll_cur']), self.parts['ll_cur'], -np.inf)
            ll = np.where(self.W > 0, ll, -np.inf)
            target = self.cfg.ess_target

            groups = [None] if self.S is None else [self.S == m for m in range(len(self.strata_codes))
                                                    if np.isfinite(self.logZm[m]) and self.Wm[self.S == m].sum() > 0]

            def cess(d):
                lw = np.where(np.isfinite(ll), d * np.where(np.isfinite(ll), ll, 0.0), -np.inf)
                out = np.inf
                for r in groups:          # stratified: the smallest relative CESS over the live strata
                    Wr = self.W if r is None else np.where(r, self.Wm, 0.0)
                    f = np.isfinite(lw) & (Wr > 0)
                    if not f.any(): continue          # this stratum dies in the reweighting
                    m = np.max(lw[f]); w = np.exp(np.where(f, lw - m, -np.inf))
                    a = np.sum(Wr * w); b = np.sum(Wr * w * w)
                    out = min(out, (a * a / b / Wr.sum() if b > 0 else 0.0))
                return out, lw
            rem = 1.0 - self.phi
            c, _ = cess(rem)
            if c >= target or self.n_temper >= self.cfg.max_temper_steps - 1:
                d = rem
            else:
                lo, hi = 0.0, rem
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    if cess(mid)[0] >= target: lo = mid
                    else: hi = mid
                d = max(lo, 1e-6 * rem)
            _, lw = cess(d)
            if not self._reweight_log(lw):
                self.fail_info = {'stage': self.stage, 'label': st.label, 'reason': 'all weights zero in tempering'}
                self.phase = 'failed'; self.status = 'no_admissible_particles'; return False
            self.phi = min(1.0, self.phi + d); self.n_temper += 1
            if 1.0 - self.phi < 1e-9: self.phi = 1.0
            self.lt = self._target().combine(self.parts)
        resampled = None
        if self._needs_resample():
            resampled = self._resample()
        acc = self._move(self.cfg.n_mcmc)
        # families that lost all mass during tempering / resampling
        fam_after = self._structural_mass(self.W)
        for f in fam_before:
            if fam_after.get(f, 0.0) <= 0 and fam_before[f] > 0:
                self._family_died(f, [o.id for o in st.prob] if st.prob else ['mcmc/resampling'])
        self._emit('progress', stage=self.stage, phi=self.phi, ess=self.ess(), logZ=self.logZ, acc=acc,
                   resampled=resampled is not None)
        if self.phi >= 1.0:
            self._record(st, acc)
            if self.stage == len(self.pb.stages) - 1:
                self.phase = 'done'; self.status = 'completed'
                return False
            self.stage += 1; self.phase = 'extend'; self.phi = 0.0; self.t_stage0 = time.time()
        return True

    def _record(self, st, acc):
        fams = self._structural_mass(self.W) if self.W is not None and self.W.sum() > 0 else {}
        for f, m in fams.items():
            info = self.families.setdefault(f, {'first_stage': self.stage, 'last_stage': self.stage, 'status': 'alive'})
            if info.get('status') == 'dead': info.update(status='alive', revived_stage=self.stage)
            info['last_stage'] = self.stage; info['mass'] = m
            if info['first_stage'] == self.stage and 'announced' not in info:
                info['announced'] = True; self._emit('family_born', family=f, stage=self.stage)
        rec = dict(stage=self.stage, t=st.t, tau=st.tau, label=st.label, n_temper=self.n_temper, ess=self.ess(),
                   log_z=self.logZ, n_alive=int(np.sum(self.W > 0)), n_families=len(fams),
                   acc_rate=float(np.mean(self._acc)) if self._acc else float('nan'), wall_s=time.time() - self.t_stage0,
                   n_evals=self.pb.n_evals, scales=dict(self.kernel.scale))
        if self.S is not None: rec['strata'] = self.strata_summary()
        self._acc = []
        self.records.append(rec); self._emit('stage', **rec)

    # ------------------------------------------------------------------------------------------- driver
    def run(self, callback=None, should_stop=None):
        while True:
            more = self.advance()
            if callback: callback(self)
            if not more: return self.status
            if should_stop:
                cmd = should_stop(self)
                if cmd in ('pause', 'stop'): return cmd

    # ------------------------------------------------------------------------------------------- results
    def final_families(self):
        """Full ADR-4 families (with end-latitude band) at the last completed stage: mass, logZ_f, ESS, count."""
        if self.parts is None: self._refresh()
        st = self.pb.stages[min(self.stage, len(self.pb.stages) - 1)]
        codes, names = family_codes(self.prog, self.parts['feat'], st.tau, self.cfg.lat_band, self.cfg.turn_deadband)
        out = []
        for c, nm in names.items():
            m = codes == c; Wf = self.W[m]; M = float(Wf.sum())
            if M <= 0: continue
            out.append({'family': nm, 'mass': M, 'log_evidence': self.logZ + math.log(M), 'ess': ess_of(Wf),
                        'n_particles': int(m.sum()), 'code': int(c)})
        out.sort(key=lambda d: -d['mass'])
        return out, codes, names

    def strata_summary(self):
        if self.S is None: return None
        return {LATERAL_MODES[int(c)]: {'logZ': float(self.logZm[m]), 'mass': float(self.W[self.S == m].sum()),
                                        'n_particles': int(np.sum(self.S == m))} for m, c in enumerate(self.strata_codes)}

    def summary(self):
        ok = self.status in ('completed', 'budget_exhausted', 'running')
        fams = self.final_families()[0] if ok and self.prog is not None and self.W is not None and self.W.sum() > 0 else []
        return {'status': self.status, 'stage': self.stage, 'n_stages': len(self.pb.stages), 'logZ': self.logZ,
                'ess': self.ess() if self.W is not None else 0.0, 'n_evals': self.pb.n_evals, 'records': self.records,
                'families': fams, 'structural_families': self.families, 'fail_info': self.fail_info,
                'acceptance': self.kernel.acceptance(), 'skipped_obs': self.pb.skipped, 'strata': self.strata_summary(),
                'verdict': None if self.status != 'no_admissible_particles' else 'not_found',
                'verdict_note': None if self.status != 'no_admissible_particles' else
                ('no admissible particle within the particle budget at stage %s; this is NOT a proof of infeasibility '
                 '(run the feasibility/contradiction steps); no posterior or least-bad solution is reported' % (self.fail_info or {}).get('label'))}
