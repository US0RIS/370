"""MCMC rejuvenation kernel on full leg programs (used by the SMC and by parallel tempering).

Target (per particle i, optional per-particle inverse temperature beta_i):
    log pi(theta) = log p(theta) + beta * [ sum_{completed prob obs} l_o + phi * sum_{current-stage prob obs} l_o ]
                    + log 1[all hard obs up to the stage satisfied and physics valid]
Moves (each a Metropolis-Hastings step leaving pi invariant):
  rw_*    symmetric Gaussian random walk on a block (start / leg0 / one event / nuisance); circular variables wrap,
          which keeps the proposal symmetric. Ratio = pi'/pi.
  redraw  independent re-draw of one discrete/continuous component from its prior conditional (e.g. lateral mode of
          leg0 = the "mode-switch" move, or all values of one event). q = prior => ratio = likelihood ratio only.
  bd      reversible-jump birth/death of a change event inside the evaluable window [0, W] (W = stage tau).
          Birth: time u ~ U(0, W), type and values ~ prior q_e. Death: one of the k in-window events, uniformly.
          alpha_birth = pi'/pi * (1/(k+1)) / ((1/W) q_e(e))     alpha_death = pi'/pi * ((1/W) q_e(e)) / (1/k)
          (the Jacobian is 1 because new values are drawn directly, not transformed). Events outside the window are
          untouched and not selectable, so forward and reverse moves select from the same set.
All particles share the move *type* of a step (each type is itself pi-invariant, and any sequence of pi-invariant
kernels is pi-invariant), except birth vs death, which are chosen independently per particle because only their
1/2-1/2 mixture is pi-invariant (tests/solver/test_mcmc_resample.py checks prior invariance of the RJ kernel).
Event-time random walks are rejected if they would leave the window or change the event order (keeps the
selection probability 1/k identical in both directions).
  rw_pop  population-adapted Gaussian random walk (SMC only; Kernel(population=True) + set_population()): particles
          are grouped by their discrete structure (lateral/speed mode, turn direction, number, types and modes of the
          in-window events); within a group all continuous coordinates (start, leg0, in-window event times/values,
          nuisances) move jointly, x' = x + s * L_g eps, with L_g the Cholesky factor of the group's weighted
          population covariance (circular coordinates unwrapped around the group's circular mean, plus a small
          diagonal floor) and s = 2.38 / sqrt(d_g) times an adaptive factor. The covariance is fixed during the move
          and the structure is unchanged by it, so each particle sees a symmetric proposal: ratio = pi'/pi. Proposals
          that leave the window or reorder events are rejected. This follows the posterior's correlation ridge (along
          the 7th arc, position / speed / fuel / turn time trade off), which the block random walks with prior-scale
          steps cross only with tiny steps. Groups with fewer than max(20, 2 d_g + 2) particles do not move.
"""
from __future__ import annotations
import math
import numpy as np

from . import program as P
from .program import Program, ProgramSpace, log_prior, sample_event_values, event_value_logq, SPEED_MODES


class Target:
    def __init__(self, problem, stage: int, phi: float = 1.0, beta=None, extra_obs=(), relax: float | None = None):
        self.pb = problem; self.stage = stage; self.phi = float(phi); self.beta = beta
        st = problem.stages
        self.tau = st[stage].tau
        self.hard = [o.id for s in st[:stage + 1] for o in s.hard]
        self.done = [o.id for s in st[:stage] for o in s.prob]
        self.cur = [o.id for o in st[stage].prob]
        self.extra = list(extra_obs)
        # nested-tolerance annealing of the current stage's HARD observations: indicator 1[z/tol <= relax]
        self.relax = {o.id: float(relax) for o in st[stage].hard} if relax is not None else None
        # SMC guides (twisting potentials, problem.guides {stage: Observation}): stage s's target carries G_s; the
        # previous stage's G_{s-1} is part of 'done' and divided out by 'cur', so at phi = 0 the target equals the
        # previous stage's final target and at phi = 1 it carries G_s only. No guide at the last stages.
        g = getattr(problem, 'guides', None) or {}
        self.g_prev = g.get(stage - 1); self.g_cur = g.get(stage)

    def evaluate(self, prog: Program):
        lp = log_prior(self.pb.space, prog)
        gl = [x for x in (self.g_prev, self.g_cur) if x is not None]
        r = self.pb.evaluate(prog, self.tau, self.hard + self.done + self.cur + self.extra + gl, relax=self.relax)
        ok = r.hard_ok(self.hard) & np.isfinite(lp)
        ll_done = r.sum(self.done); ll_cur = r.sum(self.cur)
        if self.g_prev is not None:
            gp = r.ll[self.g_prev.id]; ll_done = ll_done + gp; ll_cur = ll_cur - gp
        if self.g_cur is not None:
            ll_cur = ll_cur + r.ll[self.g_cur.id]
        return {'lp': lp, 'ok': ok, 'll_done': ll_done, 'll_cur': ll_cur, 'feat': r.feat, 'll': r.ll}

    def combine(self, parts, beta=None):
        b = self.beta if beta is None else beta
        b = 1.0 if b is None else b
        ll = parts['ll_done'] + self.phi * parts['ll_cur']
        lt = parts['lp'] + b * np.where(np.isfinite(ll), ll, -np.inf)
        return np.where(parts['ok'] & np.isfinite(lt), lt, -np.inf)

    def __call__(self, prog):
        parts = self.evaluate(prog)
        return self.combine(parts), parts


def _rows(parts, mask, new):
    """In-place update of cached parts at rows mask."""
    for k in ('lp', 'ok', 'll_done', 'll_cur'): parts[k][mask] = new[k][mask]
    for k in parts['feat']: parts['feat'][k][mask] = new['feat'][k][mask]
    for k in parts['ll']: parts['ll'][k][mask] = new['ll'][k][mask]


class Kernel:
    MOVES = ('rw_start', 'rw_leg0', 'rw_event', 'rw_nuis', 'redraw', 'bd', 'rw_pop')
    POP_TARGET_ACC = 0.25

    def __init__(self, space: ProgramSpace, move_probs: dict | None = None, adapt: bool = True, target_acc: float = 0.3,
                 tau_scale: float = 300.0, population: bool = False):
        self.space = space
        mp = {'rw_start': 0.2, 'rw_leg0': 0.2, 'rw_event': 0.2, 'rw_nuis': 0.05, 'redraw': 0.15, 'bd': 0.2,
              'rw_pop': 0.5 if population else 0.0}
        mp.update(move_probs or {})
        if not space.nuisance: mp['rw_nuis'] = 0.0
        if not population: mp['rw_pop'] = 0.0
        tot = sum(mp.values()); self.move_probs = {k: v / tot for k, v in mp.items()}
        self.scale = {k: 0.5 for k in self.MOVES}; self.scale['rw_pop'] = 1.0
        self.adapt = adapt; self.target_acc = target_acc; self.tau_scale = tau_scale
        self.stats = {k: [0, 0] for k in self.MOVES}   # proposals, accepts
        self.pop = None
        self.fix_lat_mode = False     # stratified SMC: leg0 lateral mode is the stratum label, never redrawn

    def state(self):
        return {'scale': dict(self.scale), 'stats': {k: list(v) for k, v in self.stats.items()}}

    def load_state(self, s):
        self.scale.update(s['scale']); self.stats.update({k: list(v) for k, v in s['stats'].items()})

    # ------------------------------------------------------------------------------------------- population move
    def _columns(self):
        sp = self.space
        cols = []          # (kind, name/slot, dist for scale/wrap)
        for k, d in sp.start.items():
            if not d.fixed: cols.append(('start', k, d))
        for k, d in (('lat_param', sp.l0lp()), ('alt_tgt', sp.alt), ('vs', sp.vs), ('bank', sp.bank)):
            if not d.fixed: cols.append(('leg0', k, d))
        cols.append(('leg0', 'spd_param', None))
        for k, d in sp.nuisance.items():
            if not d.fixed: cols.append(('nuis', k, d))
        return cols

    def _matrix(self, prog: Program, tau_w: float):
        """(X (N, D) with NaN for absent coordinates, wrap (N, D) bool, floor scale (N, D), group key (N,))."""
        sp = self.space; n = prog.n; E = prog.E
        cols = self._columns(); D0 = len(cols)
        X = np.full((n, D0 + 3 * E), np.nan); WR = np.zeros(X.shape, bool); SC = np.ones(X.shape)
        for c, (kind, k, d) in enumerate(cols):
            src = prog.start if kind == 'start' else prog.leg0 if kind == 'leg0' else prog.nuis
            X[:, c] = src[k]
            if d is not None:
                WR[:, c] = bool(d.wrap); SC[:, c] = max(d.scale(), 1e-9)
            else:
                for cc in sp.speed.codes:
                    m = prog.leg0['spd_mode'] == cc; SC[m, c] = max(sp.speed_ranges[SPEED_MODES[cc]].scale(), 1e-9)
        inw = prog.ev_tau <= tau_w
        kin = inw.sum(1)
        for j in range(E):
            m = inw[:, j]; ty = prog.ev_type[:, j]
            c = D0 + 3 * j
            X[m, c] = prog.ev_tau[m, j]; SC[:, c] = self.tau_scale
            lat = m & ((ty == P.COURSE) | (ty == P.MODE))
            X[lat, c + 1] = prog.ev_val[lat, j]; WR[lat, c + 1] = bool(sp.lat_param.wrap); SC[lat, c + 1] = max(sp.lat_param.scale(), 1e-9)
            if not sp.bank.fixed: X[lat, c + 2] = prog.ev_aux[lat, j]; SC[lat, c + 2] = max(sp.bank.scale(), 1e-9)
            al = m & (ty == P.ALT)
            X[al, c + 1] = prog.ev_val[al, j]; SC[al, c + 1] = max(sp.alt.scale(), 1e-9)
            if not sp.vs.fixed: X[al, c + 2] = prog.ev_aux[al, j]; SC[al, c + 2] = max(sp.vs.scale(), 1e-9)
            spd = m & (ty == P.SPEED)
            for cc in sp.speed.codes:
                mm = spd & (prog.ev_mode[:, j] == cc)
                X[mm, c + 1] = prog.ev_val[mm, j]; SC[mm, c + 1] = max(sp.speed_ranges[SPEED_MODES[cc]].scale(), 1e-9)
        key = np.stack([prog.leg0['lat_mode'], prog.leg0['spd_mode'], prog.leg0['turn_dir'], kin]
                       + [np.where(inw[:, j], prog.ev_type[:, j] * 16 + prog.ev_mode[:, j] + 1, -99) for j in range(E)], 1)
        key = np.ascontiguousarray(key.astype(np.int64))
        _, gid = np.unique(key, axis=0, return_inverse=True)
        gid = gid.reshape(-1)
        names = {int(g): key[np.flatnonzero(gid == g)[0]].tobytes() for g in np.unique(gid)}
        return X, WR, SC, gid, D0, names

    def set_population(self, prog: Program, W: np.ndarray, tau_w: float, floor: float = 1e-3):
        """Fix the per-group proposal covariances from the current (weighted) population."""
        X, WR, SC, gid, D0, names = self._matrix(prog, tau_w)
        W = np.asarray(W, float)
        groups = {}
        for g in np.unique(gid):
            rows = np.flatnonzero(gid == g)
            cols = np.flatnonzero(~np.any(np.isnan(X[rows]), 0))
            d = len(cols)
            w = W[rows]
            if d == 0 or len(rows) < max(20, 2 * d + 2) or not w.sum() > 0: continue
            w = w / w.sum()
            if 1.0 / np.sum(w * w) < d + 2: continue
            x = X[np.ix_(rows, cols)]; wr = WR[rows[0], cols]
            mu = (w[:, None] * x).sum(0)
            if wr.any():
                a = np.radians(x[:, wr]); mu[wr] = np.degrees(np.arctan2((w[:, None] * np.sin(a)).sum(0), (w[:, None] * np.cos(a)).sum(0)))
                x = x.copy(); x[:, wr] = (x[:, wr] - mu[wr] + 180.0) % 360.0 - 180.0
                mu = mu.copy(); mu[wr] = 0.0
            xc = x - (w[:, None] * x).sum(0)
            C = (w[:, None] * xc).T @ xc
            C = C + np.diag((floor * SC[rows[0], cols]) ** 2)
            try:
                L = np.linalg.cholesky(C)
            except np.linalg.LinAlgError:
                L = np.diag(np.sqrt(np.maximum(np.diag(C), 0.0)))
            groups[names[int(g)]] = (cols, L, wr)
        self.pop = {'tau_w': tau_w, 'groups': groups, 'D0': D0, 'n_groups': int(len(np.unique(gid))),
                    'frac_covered': float(np.mean([names[int(g)] in groups for g in gid])) if groups else 0.0}
        return self.pop

    def _propose_pop(self, prog: Program, tau_w: float, rng):
        n = prog.n; q = prog.copy(); corr = np.zeros(n); act = np.zeros(n, bool)
        if not self.pop or not self.pop['groups']: return q, corr, act
        X, WR, SC, gid, D0, names = self._matrix(prog, tau_w)
        cols_all = self._columns()
        s0 = self.scale['rw_pop']
        Xp = X.copy()
        for g, nm in names.items():
            if nm not in self.pop['groups']: continue
            cols, L, wr = self.pop['groups'][nm]
            rows = np.flatnonzero(gid == g)
            d = len(cols)
            dx = (rng.normal(0.0, 1.0, (len(rows), d)) @ L.T) * (2.38 / math.sqrt(d)) * s0
            x = X[np.ix_(rows, cols)] + dx
            if wr.any(): x[:, wr] = x[:, wr] % 360.0
            Xp[np.ix_(rows, cols)] = x
            act[rows] = True
        # write back
        for c, (kind, k, d) in enumerate(cols_all):
            dst = q.start if kind == 'start' else q.leg0 if kind == 'leg0' else q.nuis
            dst[k] = np.where(act, Xp[:, c], dst[k])
        E = prog.E
        for j in range(E):
            c = D0 + 3 * j
            m = act & ~np.isnan(X[:, c])
            q.ev_tau[m, j] = Xp[m, c]
            mv = m & ~np.isnan(X[:, c + 1]); q.ev_val[mv, j] = Xp[mv, c + 1]
            ma = m & ~np.isnan(X[:, c + 2]); q.ev_aux[ma, j] = Xp[ma, c + 2]
        # event times: stay in (0, tau_w] and keep their order (in-window events occupy the first slots, sorted)
        inw = prog.ev_tau <= tau_w
        t = q.ev_tau
        bad = np.any(inw & ((t <= 0.0) | (t > tau_w)), 1)
        for j in range(E - 1):
            bad |= inw[:, j + 1] & (t[:, j + 1] <= t[:, j])
        corr[act & bad] = -np.inf
        return q, corr, act

    def acceptance(self):
        p = sum(v[0] for v in self.stats.values()); a = sum(v[1] for v in self.stats.values())
        return a / p if p else float('nan')

    # ------------------------------------------------------------------------------------------- proposals
    def _rw(self, d, x, rng, s):
        if d.fixed: return x.copy()
        y = x + rng.normal(0, 1, x.shape) * d.scale() * s
        return y % d.wrap if d.wrap else y

    def propose(self, move, prog: Program, tau_w: float, rng):
        """Returns (proposal Program, log proposal-ratio correction (N,), active mask (N,))."""
        sp = self.space; n = prog.n; q = prog.copy(); corr = np.zeros(n); act = np.ones(n, bool)
        s = self.scale.get(move, 1.0)
        if move == 'rw_start':
            for k, d in sp.start.items(): q.start[k] = self._rw(d, prog.start[k], rng, s)
        elif move == 'rw_leg0':
            q.leg0['lat_param'] = self._rw(sp.l0lp(), prog.leg0['lat_param'], rng, s)
            for c in sp.speed.codes:
                m = prog.leg0['spd_mode'] == c
                if m.any(): q.leg0['spd_param'][m] = self._rw(sp.speed_ranges[SPEED_MODES[c]], prog.leg0['spd_param'][m], rng, s)
            q.leg0['alt_tgt'] = self._rw(sp.alt, prog.leg0['alt_tgt'], rng, s)
            q.leg0['vs'] = self._rw(sp.vs, prog.leg0['vs'], rng, s)
            q.leg0['bank'] = self._rw(sp.bank, prog.leg0['bank'], rng, s)
        elif move == 'rw_nuis':
            for k, d in sp.nuisance.items(): q.nuis[k] = self._rw(d, prog.nuis[k], rng, s)
        elif move in ('rw_event', 'redraw_event', 'death'):
            k = np.sum(prog.ev_tau <= tau_w, 1)
            act = k > 0
            j = np.minimum((rng.random(n) * np.maximum(k, 1)).astype(int), prog.E - 1)
            r = np.arange(n)
            if move == 'rw_event':
                ty = prog.ev_type[r, j]
                tau = prog.ev_tau[r, j] + rng.normal(0, 1, n) * self.tau_scale * s
                lo = np.where(j > 0, prog.ev_tau[r, np.maximum(j - 1, 0)], 0.0)
                hi = np.where(j + 1 < k, prog.ev_tau[r, np.minimum(j + 1, prog.E - 1)], tau_w)
                bad = (tau <= lo) | (tau >= hi) | (tau > tau_w)
                q.ev_tau[r, j] = np.where(act & ~bad, tau, prog.ev_tau[r, j])
                corr[bad & act] = -np.inf
                v = prog.ev_val[r, j].copy(); a = prog.ev_aux[r, j].copy()
                m = (ty == P.COURSE) | (ty == P.MODE)
                if m.any():
                    v[m] = self._rw(sp.lat_param, v[m], rng, s); a[m] = self._rw(sp.bank, a[m], rng, s)
                m = ty == P.ALT
                if m.any():
                    v[m] = self._rw(sp.alt, v[m], rng, s); a[m] = self._rw(sp.vs, a[m], rng, s)
                for c in sp.speed.codes:
                    m = (ty == P.SPEED) & (prog.ev_mode[r, j] == c)
                    if m.any(): v[m] = self._rw(sp.speed_ranges[SPEED_MODES[c]], v[m], rng, s)
                q.ev_val[r, j] = np.where(act, v, q.ev_val[r, j]); q.ev_aux[r, j] = np.where(act, a, q.ev_aux[r, j])
            elif move == 'redraw_event':
                ty = prog.ev_type[r, j]
                nty, nmode, nval, naux = sample_event_values(sp, rng, n, types=np.where(act, ty, 0))
                q.ev_mode[act, j[act]] = nmode[act]; q.ev_val[act, j[act]] = nval[act]; q.ev_aux[act, j[act]] = naux[act]
                lq_new = event_value_logq(sp, nty, nmode, nval, naux)
                lq_old = event_value_logq(sp, ty, prog.ev_mode[r, j], prog.ev_val[r, j], prog.ev_aux[r, j])
                corr = np.where(act, lq_old - lq_new, 0.0)        # prior-redraw: q = prior
            else:  # death
                lq = event_value_logq(sp, prog.ev_type[r, j], prog.ev_mode[r, j], prog.ev_val[r, j], prog.ev_aux[r, j])
                q.ev_tau[act, j[act]] = np.inf; q.ev_type[act, j[act]] = -1; q.ev_mode[act, j[act]] = -1
                q.sort_events()
                W = max(tau_w, 1e-9)
                corr = np.where(act, (-math.log(W) + lq) - (-np.log(np.maximum(k, 1))), 0.0)
        elif move == 'birth':
            ntot = np.sum(np.isfinite(prog.ev_tau), 1); k = np.sum(prog.ev_tau <= tau_w, 1)
            act = (ntot < prog.E) & (tau_w > 0)
            W = max(tau_w, 1e-9)
            u = rng.random(n) * W
            ty, mode, val, aux = sample_event_values(sp, rng, n)
            slot = prog.E - 1          # last slot is free whenever ntot < E (events are sorted, inf last)
            rr = np.flatnonzero(act)
            q.ev_tau[rr, slot] = u[rr]; q.ev_type[rr, slot] = ty[rr]; q.ev_mode[rr, slot] = mode[rr]
            q.ev_val[rr, slot] = val[rr]; q.ev_aux[rr, slot] = aux[rr]
            q.sort_events()
            lq = event_value_logq(sp, ty, mode, val, aux)
            corr = np.where(act, -np.log(k + 1.0) - (-math.log(W) + lq), 0.0)
        elif move == 'redraw_mode':
            q.leg0['lat_mode'] = sp.lateral.sample(rng, n)
            corr = sp.lateral.logpmf(prog.leg0['lat_mode']) - sp.lateral.logpmf(q.leg0['lat_mode'])
        elif move == 'redraw_speed':
            q.leg0['spd_mode'] = sp.speed.sample(rng, n)
            for c in sp.speed.codes:
                m = q.leg0['spd_mode'] == c
                if m.any(): q.leg0['spd_param'][m] = sp.speed_ranges[SPEED_MODES[c]].sample(rng, int(m.sum()))
            def lq(mo, pa):
                out = sp.speed.logpmf(mo)
                for c in sp.speed.codes:
                    m = mo == c
                    out = np.where(m, out + sp.speed_ranges[SPEED_MODES[c]].logpdf(np.where(m, pa, sp.speed_ranges[SPEED_MODES[c]].bounds()[0])), out)
                return out
            corr = lq(prog.leg0['spd_mode'], prog.leg0['spd_param']) - lq(q.leg0['spd_mode'], q.leg0['spd_param'])
        elif move == 'redraw_bool':
            names = list(sp.nuisance_bool)
            for nm in names:
                pr = sp.nuisance_bool[nm]; q.nuis[nm] = rng.random(n) < pr
                lpf = lambda b: np.where(b, math.log(max(pr, 1e-300)), math.log(max(1 - pr, 1e-300)))
                corr += lpf(prog.nuis[nm]) - lpf(q.nuis[nm])
        elif move == 'rw_pop':
            return self._propose_pop(prog, tau_w, rng)
        else:
            raise ValueError(move)
        return q, corr, act

    # ------------------------------------------------------------------------------------------- step
    def step(self, prog: Program, lt: np.ndarray, parts: dict, target: Target, rng, move: str | None = None):
        if move is None:
            names = list(self.move_probs); move = names[rng.choice(len(names), p=[self.move_probs[k] for k in names])]
        sub = move
        if move == 'redraw':
            opts = ['redraw_event'] if self.fix_lat_mode else ['redraw_mode', 'redraw_event']
            if len(self.space.speed.codes) > 1: opts.append('redraw_speed')
            if self.space.nuisance_bool: opts.append('redraw_bool')
            sub = opts[rng.integers(len(opts))]
        if move == 'bd':
            # Birth and death are NOT individually pi-invariant; only their mixture (p_b = p_d = 1/2) is. The choice
            # must therefore be made independently per particle (a common choice would bias the population).
            qb, cb, ab = self.propose('birth', prog, target.tau, rng)
            qd, cd, ad = self.propose('death', prog, target.tau, rng)
            isb = rng.random(prog.n) < 0.5
            q = qd; q.assign(isb, qb)
            corr = np.where(isb, cb, cd); act = np.where(isb, ab, ad)
        else:
            q, corr, act = self.propose(sub, prog, target.tau, rng)
        lt_q, parts_q = target(q)
        with np.errstate(invalid='ignore'):
            la = lt_q - lt + corr
        la = np.where(np.isfinite(lt_q) & act, la, -np.inf)
        acc = np.log(rng.random(prog.n)) < la
        prog.assign(acc, q)
        lt = np.where(acc, lt_q, lt)
        _rows(parts, acc, parts_q)
        nact = int(act.sum()); nacc = int(acc.sum())
        self.stats[move][0] += nact; self.stats[move][1] += nacc
        if self.adapt and move.startswith('rw') and nact:
            ta = self.POP_TARGET_ACC if move == 'rw_pop' else self.target_acc
            self.scale[move] = float(np.clip(self.scale[move] * math.exp(0.6 * (nacc / nact - ta)), 1e-3, 5.0))
        return prog, lt, parts, move, (nacc / nact if nact else float('nan'))
