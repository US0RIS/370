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
        self.kernel = Kernel(problem.space, cfg.move_probs)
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

    # ------------------------------------------------------------------------------------------- state
    def get_state(self) -> dict:
        arr = self.prog.to_arrays('p_') if self.prog is not None else {}
        meta = dict(stage=self.stage, phase=self.phase, phi=self.phi, logZ=self.logZ, records=self.records,
                    families=self.families, n_temper=self.n_temper, wall=self.wall, status=self.status, relax=self.relax,
                    fail_info=self.fail_info, kernel=self.kernel.state(), n_evals=self.pb.n_evals,
                    rng=self.rng.bit_generator.state, cfg=asdict(self.cfg))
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

    def _resample(self):
        st = self.pb.stages[self.stage]
        codes, _ = family_codes(self.prog, self.parts['feat'], st.tau, self.cfg.lat_band, self.cfg.turn_deadband)
        alive = self.W > 0
        idx, neww, alloc = family_stratified(self.rng, np.where(alive, self.W, 0.0), codes, self.N,
                                             self.cfg.min_quota, self.cfg.quota_frac, self.cfg.mass_floor)
        self.prog = self.prog.take(idx); self.W = neww
        self.lt = self.lt[idx]
        self.parts = {'lp': self.parts['lp'][idx], 'ok': self.parts['ok'][idx], 'll_done': self.parts['ll_done'][idx],
                      'll_cur': self.parts['ll_cur'][idx], 'feat': {k: v[idx] for k, v in self.parts['feat'].items()},
                      'll': {k: v[idx] for k, v in self.parts['ll'].items()}}
        return alloc

    def _move(self, n):
        t = self._target()
        acc = []
        for _ in range(n):
            self.prog, self.lt, self.parts, mv, a = self.kernel.step(self.prog, self.lt, self.parts, t, self.rng)
            if a == a: acc.append(a)
        self._acc += acc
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
                self.logZ += math.log(Wn.sum() / self.W.sum()) if self.W.sum() > 0 else 0.0
                self.prog = new; self.W = Wn / Wn.sum()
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
            self.logZ += math.log(Wn.sum() / self.W.sum()); self.W = Wn / Wn.sum()
            self.relax = c; cprev = c
            self._refresh()
            if self.ess() < self.cfg.resample_threshold * self.N: self._resample()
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
        prev = (self.prog.copy(), self.W.copy())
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
            g0 = self.cfg.guided; self.cfg.guided = True
            self._extend(); self.cfg.guided = g0
        # family deaths caused by hard constraints
        fam_before = self._structural_mass(self.W)
        self.logZ += math.log(Wn.sum() / self.W.sum())
        self.W = Wn / Wn.sum()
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

            def cess(d):
                lw = np.where(np.isfinite(ll), d * np.where(np.isfinite(ll), ll, 0.0), -np.inf); m = np.max(lw[np.isfinite(lw)]) if np.any(np.isfinite(lw)) else 0.0
                w = np.exp(lw - m); a = np.sum(self.W * w); b = np.sum(self.W * w * w)
                return (a * a / b if b > 0 else 0.0), w, m
            rem = 1.0 - self.phi
            c, _, _ = cess(rem)
            if c >= target or self.n_temper >= self.cfg.max_temper_steps - 1:
                d = rem
            else:
                lo, hi = 0.0, rem
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    if cess(mid)[0] >= target: lo = mid
                    else: hi = mid
                d = max(lo, 1e-6 * rem)
            _, w, m = cess(d)
            inc = np.sum(self.W * w)
            if not inc > 0:
                self.fail_info = {'stage': self.stage, 'label': st.label, 'reason': 'all weights zero in tempering'}
                self.phase = 'failed'; self.status = 'no_admissible_particles'; return False
            self.logZ += math.log(inc) + m
            self.W = self.W * w; self.W /= self.W.sum()
            self.phi = min(1.0, self.phi + d); self.n_temper += 1
            if 1.0 - self.phi < 1e-9: self.phi = 1.0
            self.lt = self._target().combine(self.parts)
        resampled = None
        if self.ess() < self.cfg.resample_threshold * self.N:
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

    def summary(self):
        ok = self.status in ('completed', 'budget_exhausted', 'running')
        fams = self.final_families()[0] if ok and self.prog is not None and self.W is not None and self.W.sum() > 0 else []
        return {'status': self.status, 'stage': self.stage, 'n_stages': len(self.pb.stages), 'logZ': self.logZ,
                'ess': self.ess() if self.W is not None else 0.0, 'n_evals': self.pb.n_evals, 'records': self.records,
                'families': fams, 'structural_families': self.families, 'fail_info': self.fail_info,
                'acceptance': self.kernel.acceptance(), 'skipped_obs': self.pb.skipped,
                'verdict': None if self.status != 'no_admissible_particles' else 'not_found',
                'verdict_note': None if self.status != 'no_admissible_particles' else
                ('no admissible particle within the particle budget at stage %s; this is NOT a proof of infeasibility '
                 '(run the feasibility/contradiction steps); no posterior or least-bad solution is reported' % (self.fail_info or {}).get('label'))}
