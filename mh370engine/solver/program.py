"""Batched leg programs (ADR-1) and their prior.

A *program* is: start state (at fixed time t0) + an initial leg (leg0) + an ordered list of *change events*.
Each event happens at elapsed time tau (seconds since t0 in the direction of propagation) and overwrites a subset
of the active leg's fields:

  COURSE: lat_param <- val, bank <- aux           (course / heading / track change, same lateral mode)
  MODE:   lat_mode <- mode, lat_param <- val, bank <- aux   (lateral mode change)
  SPEED:  spd_mode <- mode, spd_param <- val
  ALT:    alt_tgt <- val, vs <- aux

Prior (all components independent):
  start fields ~ given dists; leg0 fields ~ given dists; nuisance ~ given dists;
  event times ~ homogeneous Poisson process of rate lam on [0, T] truncated at max_events in total
  (density lam^k exp(-lam T) / C, C constant); event type ~ Categorical(change_types); event values ~ type-specific
  dists (absolute, not relative, so births can propose from the prior exactly).
A geometric complexity penalty rho^k on top of a Poisson process of rate lam0 is the same prior as a Poisson process
of rate rho*lam0, so `changes_per_hour` is the single complexity knob (documented in SOLVER.md).
The Poisson process is memoryless: given the events before tau_s, the events after tau_s are again a (truncated)
Poisson process. The SMC uses that to regenerate the future exactly (a Gibbs step, no weight correction).

Time convention for direction = -1 (backward reconstruction): tau counts backwards from t0 (t = t0 - tau).
Leg fields keep their *physical* forward-time meaning (see ADR-13 in ARCHITECTURE.md).
"""
from __future__ import annotations
from dataclasses import dataclass, field
import math
import numpy as np
from scipy.stats import poisson

from ..api import Leg, TrajectoryParams, LATERAL_MODES, SPEED_MODES
from . import dists as D

COURSE, MODE, SPEED, ALT = 0, 1, 2, 3
EVENT_TYPES = ('course', 'mode', 'speed', 'alt')
START_FIELDS = ('lat', 'lon', 'alt', 'trk', 'mass', 'fuel')
LEG_CONT = ('lat_param', 'spd_param', 'alt_tgt', 'vs', 'bank')      # continuous leg0 fields
LEG_DISC = ('lat_mode', 'spd_mode', 'turn_dir')


# ----------------------------------------------------------------------------------------------------- space
@dataclass
class ProgramSpace:
    """Prior + bookkeeping for leg programs. Built from the experiment config `model.prior` block."""
    t0: float
    t_end: float                         # end of the simulated window (absolute time)
    direction: int = 1
    start: dict = field(default_factory=dict)         # name -> Dist
    lateral: D.Categorical = None
    speed: D.Categorical = None
    speed_ranges: dict = field(default_factory=dict)   # speed mode name -> Dist for spd_param
    lat_param: D.Dist = None             # course/heading/track value (default: full circle)
    leg0_lat_param: D.Dist = None        # optional narrower prior for the initial leg
    alt: D.Dist = None                   # target altitude (m)
    vs: D.Dist = None                    # climb/descent rate magnitude (m/s)
    bank: D.Dist = None                  # deg
    turn_dir_p: tuple = (1.0, 0.0, 0.0)  # P(0 shortest), P(-1 left), P(+1 right) for leg0
    changes_per_hour: float = 0.5
    change_types: D.Categorical = None
    max_events: int = 6
    nuisance: dict = field(default_factory=dict)       # name -> Dist
    nuisance_bool: dict = field(default_factory=dict)  # name -> P(True)
    mass_offset: float | None = None     # if set: mass0 = fuel0 + mass_offset (e.g. ZFW), start['mass'] is ignored

    @property
    def T(self):            # total window length in tau units
        return abs(self.t_end - self.t0)

    @property
    def lam(self):          # events per second
        return self.changes_per_hour / 3600.0

    def tau_of(self, t):
        return (np.asarray(t, float) - self.t0) * self.direction

    def t_of(self, tau):
        return self.t0 + self.direction * np.asarray(tau, float)

    # ---- construction from config
    @classmethod
    def from_config(cls, c: dict, t0: float, t_end: float, direction: int = 1) -> 'ProgramSpace':
        lat = D.Categorical(c.get('lateral_modes', {'LNAV': 1, 'CTT': 1, 'CTH': 1}), LATERAL_MODES)
        for i in lat.codes:
            if LATERAL_MODES[i] in ('WPT', 'HOLD'):
                raise ValueError('WPT/HOLD lateral modes are not sampled by the solver prior (need waypoint tables); '
                                 'use LNAV/CTT/CMT/CTH/CMH')
        spd = D.Categorical(c.get('speed_modes', {'MACH': 1}), SPEED_MODES)
        sr_cfg = c.get('speed_ranges', {})
        defaults = {'MACH': {'dist': 'uniform', 'lo': 0.70, 'hi': 0.86},
                    'CAS': {'dist': 'uniform', 'lo': 110.0, 'hi': 165.0},
                    'LRC': {'dist': 'uniform', 'lo': 0.97, 'hi': 1.03}}
        sranges = {k: D.make(sr_cfg.get(k, defaults[k])) for k in SPEED_MODES}
        mspec = c['start']['mass']
        mass_offset = None
        if isinstance(mspec, dict) and 'fuel_plus' in mspec:
            mass_offset = float(mspec['fuel_plus']); c = dict(c); c['start'] = dict(c['start']); c['start']['mass'] = 0.0
        start = {k: D.make(c['start'][k]) for k in START_FIELDS}
        ct = D.Categorical(c.get('change_types', {'course': 0.55, 'mode': 0.1, 'speed': 0.15, 'alt': 0.2}), EVENT_TYPES)
        nuis, nb = {}, {}
        for k, v in (c.get('nuisance') or {}).items():
            if isinstance(v, dict) and v.get('dist') == 'bernoulli': nb[k] = float(v['p'])
            else: nuis[k] = D.make(v)
        td = c.get('turn_dir_p', [1.0, 0.0, 0.0])
        return cls(t0=float(t0), t_end=float(t_end), direction=int(direction), start=start, lateral=lat, speed=spd,
                   speed_ranges=sranges, lat_param=D.make(c.get('lat_param', {'dist': 'angle'})),
                   leg0_lat_param=D.make(c['leg0_lat_param']) if c.get('leg0_lat_param') else None,
                   alt=D.make(c.get('alt', {'dist': 'uniform', 'lo': 3000.0, 'hi': 13100.0})),
                   vs=D.make(c.get('vs', {'dist': 'uniform', 'lo': 2.5, 'hi': 15.0})),
                   bank=D.make(c.get('bank', 25.0)), turn_dir_p=tuple(np.asarray(td, float) / np.sum(td)),
                   changes_per_hour=float(c.get('changes_per_hour', 0.5)), change_types=ct,
                   max_events=int(c.get('max_events', 6)), nuisance=nuis, nuisance_bool=nb, mass_offset=mass_offset)

    def describe(self) -> dict:
        return dict(t0=self.t0, t_end=self.t_end, direction=self.direction, mass_offset=self.mass_offset,
                    start={k: v.to_spec() for k, v in self.start.items()}, lateral=self.lateral.to_spec(),
                    speed=self.speed.to_spec(), changes_per_hour=self.changes_per_hour,
                    change_types=self.change_types.to_spec(), max_events=self.max_events,
                    nuisance={k: v.to_spec() for k, v in self.nuisance.items()})

    # ---- leg0 lateral param prior
    def l0lp(self):
        return self.leg0_lat_param or self.lat_param


# ----------------------------------------------------------------------------------------------------- program
@dataclass
class Program:
    start: dict          # name -> (N,)
    leg0: dict           # name -> (N,)
    ev_tau: np.ndarray   # (N, E) sorted ascending, +inf = unused
    ev_type: np.ndarray  # (N, E) int, -1 unused
    ev_mode: np.ndarray  # (N, E) int (lateral mode for MODE, speed mode for SPEED, else -1)
    ev_val: np.ndarray   # (N, E)
    ev_aux: np.ndarray   # (N, E)
    nuis: dict = field(default_factory=dict)

    @property
    def n(self): return self.ev_tau.shape[0]

    @property
    def E(self): return self.ev_tau.shape[1]

    def n_events(self, tau_max=np.inf):
        return np.sum(self.ev_tau <= tau_max, axis=1) if np.isfinite(tau_max) else np.sum(np.isfinite(self.ev_tau), 1)

    def take(self, idx) -> 'Program':
        idx = np.asarray(idx)
        return Program({k: v[idx].copy() for k, v in self.start.items()}, {k: v[idx].copy() for k, v in self.leg0.items()},
                       self.ev_tau[idx].copy(), self.ev_type[idx].copy(), self.ev_mode[idx].copy(),
                       self.ev_val[idx].copy(), self.ev_aux[idx].copy(), {k: v[idx].copy() for k, v in self.nuis.items()})

    def copy(self): return self.take(np.arange(self.n))

    def assign(self, mask, other: 'Program'):
        """In place: rows where mask is True are replaced by the corresponding rows of `other` (same N)."""
        for d, o in ((self.start, other.start), (self.leg0, other.leg0), (self.nuis, other.nuis)):
            for k in d: d[k][mask] = o[k][mask]
        for a in ('ev_tau', 'ev_type', 'ev_mode', 'ev_val', 'ev_aux'):
            getattr(self, a)[mask] = getattr(other, a)[mask]

    @staticmethod
    def concat(progs: list['Program']) -> 'Program':
        p0 = progs[0]
        cat = lambda get: np.concatenate([get(p) for p in progs])
        return Program({k: cat(lambda p: p.start[k]) for k in p0.start}, {k: cat(lambda p: p.leg0[k]) for k in p0.leg0},
                       cat(lambda p: p.ev_tau), cat(lambda p: p.ev_type), cat(lambda p: p.ev_mode),
                       cat(lambda p: p.ev_val), cat(lambda p: p.ev_aux), {k: cat(lambda p: p.nuis[k]) for k in p0.nuis})

    def sort_events(self):
        o = np.argsort(self.ev_tau, axis=1, kind='stable')
        for a in ('ev_tau', 'ev_type', 'ev_mode', 'ev_val', 'ev_aux'):
            setattr(self, a, np.take_along_axis(getattr(self, a), o, 1))

    # ---- serialisation (checkpoint / store)
    def to_arrays(self, prefix='') -> dict:
        out = {f'{prefix}s_{k}': v for k, v in self.start.items()}
        out.update({f'{prefix}l_{k}': v for k, v in self.leg0.items()})
        out.update({f'{prefix}n_{k}': v for k, v in self.nuis.items()})
        for a in ('ev_tau', 'ev_type', 'ev_mode', 'ev_val', 'ev_aux'): out[prefix + a] = getattr(self, a)
        return out

    @staticmethod
    def from_arrays(d: dict, prefix='') -> 'Program':
        g = lambda tag: {k[len(prefix) + 2:]: np.asarray(v) for k, v in d.items() if k.startswith(prefix + tag)}
        return Program(g('s_'), g('l_'), *(np.asarray(d[prefix + a]) for a in ('ev_tau', 'ev_type', 'ev_mode', 'ev_val', 'ev_aux')),
                       g('n_'))

    def to_dict(self, i: int, space: ProgramSpace | None = None) -> dict:
        """Human-readable JSON for one particle."""
        f = lambda x: float(x) if np.isfinite(x) else None
        d = {'start': {k: float(v[i]) for k, v in self.start.items()},
             'leg0': {k: (LATERAL_MODES[int(v[i])] if k == 'lat_mode' else SPEED_MODES[int(v[i])] if k == 'spd_mode'
                          else float(v[i])) for k, v in self.leg0.items()},
             'events': [], 'nuisance': {k: (bool(v[i]) if v.dtype == bool else float(v[i])) for k, v in self.nuis.items()}}
        for j in range(self.E):
            if not np.isfinite(self.ev_tau[i, j]): continue
            ty = int(self.ev_type[i, j]); e = {'tau': f(self.ev_tau[i, j]), 'type': EVENT_TYPES[ty], 'val': f(self.ev_val[i, j])}
            if space is not None: e['t'] = float(space.t_of(self.ev_tau[i, j]))
            if ty == MODE: e['mode'] = LATERAL_MODES[int(self.ev_mode[i, j])]
            if ty == SPEED: e['mode'] = SPEED_MODES[int(self.ev_mode[i, j])]
            if ty in (COURSE, MODE): e['bank'] = f(self.ev_aux[i, j])
            if ty == ALT: e['vs'] = f(self.ev_aux[i, j])
            d['events'].append(e)
        return d

    @staticmethod
    def from_dicts(ds: list[dict], E: int) -> 'Program':
        """Inverse of to_dict (used for hand-written/structured programs, e.g. feasibility templates)."""
        n = len(ds)
        start = {k: np.array([d['start'][k] for d in ds], float) for k in START_FIELDS}
        def leg(k, d):
            v = d['leg0'][k]
            if k == 'lat_mode': return LATERAL_MODES.index(v) if isinstance(v, str) else int(v)
            if k == 'spd_mode': return SPEED_MODES.index(v) if isinstance(v, str) else int(v)
            return v
        leg0 = {k: np.array([leg(k, d) for d in ds], np.int64 if k in LEG_DISC else float) for k in LEG_CONT + LEG_DISC}
        p = empty(n, E, list(ds[0].get('nuisance', {}).keys()))
        p.start, p.leg0 = start, leg0
        for i, d in enumerate(ds):
            for k, v in d.get('nuisance', {}).items(): p.nuis[k][i] = v
            for j, e in enumerate(d.get('events', [])):
                ty = EVENT_TYPES.index(e['type']); p.ev_tau[i, j] = e['tau']; p.ev_type[i, j] = ty; p.ev_val[i, j] = e['val']
                if ty == MODE: p.ev_mode[i, j] = LATERAL_MODES.index(e['mode']) if isinstance(e['mode'], str) else e['mode']
                if ty == SPEED: p.ev_mode[i, j] = SPEED_MODES.index(e['mode']) if isinstance(e['mode'], str) else e['mode']
                p.ev_aux[i, j] = e.get('bank', e.get('vs', 0.0))
        p.sort_events()
        return p


def empty(n, E, nuis_names=()) -> Program:
    return Program({k: np.zeros(n) for k in START_FIELDS},
                   {**{k: np.zeros(n) for k in LEG_CONT}, **{k: np.zeros(n, np.int64) for k in LEG_DISC}},
                   np.full((n, E), np.inf), np.full((n, E), -1, np.int64), np.full((n, E), -1, np.int64),
                   np.zeros((n, E)), np.zeros((n, E)), {k: np.zeros(n) for k in nuis_names})


# ----------------------------------------------------------------------------------------------------- prior
def sample_event_values(space: ProgramSpace, rng, n, types=None):
    """Draw (type, mode, val, aux) for n new events from the prior (types given or drawn)."""
    ty = space.change_types.sample(rng, n) if types is None else np.asarray(types, np.int64)
    mode = np.full(n, -1, np.int64); val = np.zeros(n); aux = np.zeros(n)
    m = (ty == COURSE) | (ty == MODE)
    if m.any():
        val[m] = space.lat_param.sample(rng, int(m.sum())); aux[m] = space.bank.sample(rng, int(m.sum()))
    m = ty == MODE
    if m.any(): mode[m] = space.lateral.sample(rng, int(m.sum()))
    m = ty == SPEED
    if m.any():
        mode[m] = space.speed.sample(rng, int(m.sum()))
        for c in np.unique(mode[m]):
            mm = m & (mode == c); val[mm] = space.speed_ranges[SPEED_MODES[c]].sample(rng, int(mm.sum()))
    m = ty == ALT
    if m.any():
        val[m] = space.alt.sample(rng, int(m.sum())); aux[m] = space.vs.sample(rng, int(m.sum()))
    return ty, mode, val, aux


def event_value_logq(space: ProgramSpace, ty, mode, val, aux):
    """log q_type(ty) + log q_val(mode, val, aux | ty) for event arrays of any shape; 0 where ty < 0."""
    ty = np.asarray(ty); out = np.zeros(ty.shape)
    tyc = np.where(ty < 0, 0, ty)
    out += np.where(ty >= 0, space.change_types.logpmf(tyc), 0.0)
    m = (ty == COURSE) | (ty == MODE)
    out += np.where(m, space.lat_param.logpdf(np.where(m, val, space.lat_param.bounds()[0]))
                    + space.bank.logpdf(np.where(m, aux, space.bank.bounds()[0])), 0.0)
    m = ty == MODE
    out += np.where(m, space.lateral.logpmf(np.where(m, mode, space.lateral.codes[0])), 0.0)
    m = ty == SPEED
    if np.any(m):
        out += np.where(m, space.speed.logpmf(np.where(m, mode, space.speed.codes[0])), 0.0)
        for c in space.speed.codes:
            mm = m & (mode == c)
            out += np.where(mm, space.speed_ranges[SPEED_MODES[c]].logpdf(np.where(mm, val, space.speed_ranges[SPEED_MODES[c]].bounds()[0])), 0.0)
    m = ty == ALT
    out += np.where(m, space.alt.logpdf(np.where(m, val, space.alt.bounds()[0])) + space.vs.logpdf(np.where(m, aux, space.vs.bounds()[0])), 0.0)
    return out


def _trunc_poisson(rng, mu, cap):
    """Vectorised draw k ~ Poisson(mu) conditioned on k <= cap (cap >= 0 integer arrays)."""
    mu = np.broadcast_to(np.asarray(mu, float), np.shape(cap)); cap = np.asarray(cap)
    u = rng.random(cap.shape)
    cdf_cap = poisson.cdf(cap, mu)
    target = u * cdf_cap
    k = np.zeros(cap.shape, np.int64); acc = poisson.pmf(0, mu)
    for j in range(1, int(cap.max(initial=0)) + 1):
        k = np.where((acc < target) & (j <= cap), j, k)
        acc = acc + poisson.pmf(j, mu)
    return k


def sample_events_in(space: ProgramSpace, rng, prog: Program, rows, tau_lo: float):
    """Replace all events with tau > tau_lo in `rows` by a fresh draw from the prior conditional (memoryless Poisson
    process on (tau_lo, T], truncated so that the total does not exceed max_events). In place."""
    rows = np.asarray(rows)
    if rows.size == 0: return
    sub_tau = prog.ev_tau[rows]
    fut = sub_tau > tau_lo
    for a in ('ev_tau', 'ev_type', 'ev_mode', 'ev_val', 'ev_aux'):
        arr = getattr(prog, a)[rows]
        arr[fut] = np.inf if a == 'ev_tau' else (-1 if a in ('ev_type', 'ev_mode') else 0.0)
        getattr(prog, a)[rows] = arr
    k_past = np.sum(np.isfinite(prog.ev_tau[rows]), 1)
    span = max(space.T - tau_lo, 0.0)
    k_new = _trunc_poisson(rng, space.lam * span, prog.E - k_past)
    tot = int(k_new.sum())
    if tot:
        ty, mode, val, aux = sample_event_values(space, rng, tot)
        taus = tau_lo + span * rng.random(tot)
        r = np.repeat(rows, k_new)
        # slot j within each row: after the k_past existing (which are sorted first because future ones were set inf)
        slot = np.concatenate([np.arange(k) for k in k_new]) + np.repeat(k_past, k_new)
        sub = prog.take(rows)  # ensure past events occupy first slots
        sub.sort_events()
        for a in ('ev_tau', 'ev_type', 'ev_mode', 'ev_val', 'ev_aux'): getattr(prog, a)[rows] = getattr(sub, a)
        prog.ev_tau[r, slot] = taus; prog.ev_type[r, slot] = ty; prog.ev_mode[r, slot] = mode
        prog.ev_val[r, slot] = val; prog.ev_aux[r, slot] = aux
    prog.sort_events()


def sample_prior(space: ProgramSpace, rng, n: int) -> Program:
    p = empty(n, space.max_events, list(space.nuisance) + list(space.nuisance_bool))
    for k in START_FIELDS: p.start[k] = space.start[k].sample(rng, n)
    p.leg0['lat_mode'] = space.lateral.sample(rng, n)
    p.leg0['lat_param'] = space.l0lp().sample(rng, n)
    p.leg0['spd_mode'] = space.speed.sample(rng, n)
    for c in np.unique(p.leg0['spd_mode']):
        m = p.leg0['spd_mode'] == c; p.leg0['spd_param'][m] = space.speed_ranges[SPEED_MODES[c]].sample(rng, int(m.sum()))
    p.leg0['alt_tgt'] = space.alt.sample(rng, n); p.leg0['vs'] = space.vs.sample(rng, n)
    p.leg0['bank'] = space.bank.sample(rng, n)
    p.leg0['turn_dir'] = rng.choice([0, -1, 1], size=n, p=space.turn_dir_p).astype(np.int64)
    for k, d in space.nuisance.items(): p.nuis[k] = d.sample(rng, n)
    for k, pr in space.nuisance_bool.items(): p.nuis[k] = rng.random(n) < pr
    sample_events_in(space, rng, p, np.arange(n), 0.0)
    return p


def log_prior(space: ProgramSpace, p: Program) -> np.ndarray:
    lp = np.zeros(p.n)
    for k in START_FIELDS: lp += space.start[k].logpdf(p.start[k])
    lp += space.lateral.logpmf(p.leg0['lat_mode']) + space.l0lp().logpdf(p.leg0['lat_param'])
    lp += space.speed.logpmf(p.leg0['spd_mode'])
    for c in range(len(SPEED_MODES)):
        m = p.leg0['spd_mode'] == c
        if m.any():
            lp[m] += space.speed_ranges[SPEED_MODES[c]].logpdf(p.leg0['spd_param'][m]) if space.speed.p[c] > 0 else -np.inf
    lp += space.alt.logpdf(p.leg0['alt_tgt']) + space.vs.logpdf(p.leg0['vs']) + space.bank.logpdf(p.leg0['bank'])
    tdp = np.log(np.maximum(np.asarray(space.turn_dir_p), 1e-300))
    lp += tdp[np.where(p.leg0['turn_dir'] == 0, 0, np.where(p.leg0['turn_dir'] < 0, 1, 2))]
    for k, d in space.nuisance.items(): lp += d.logpdf(p.nuis[k])
    for k, pr in space.nuisance_bool.items(): lp += np.where(p.nuis[k], math.log(max(pr, 1e-300)), math.log(max(1 - pr, 1e-300)))
    used = np.isfinite(p.ev_tau)
    k = used.sum(1)
    lp += k * math.log(max(space.lam, 1e-300)) - space.lam * space.T
    lp += np.sum(np.where(used, event_value_logq(space, p.ev_type, p.ev_mode, p.ev_val, p.ev_aux), 0.0), 1)
    out_of_window = np.any(used & ((p.ev_tau < 0) | (p.ev_tau > space.T)), 1)
    lp[out_of_window] = -np.inf
    return lp


# ----------------------------------------------------------------------------------------------------- conversion
def to_params(space: ProgramSpace, p: Program, family=None) -> TrajectoryParams:
    """Convert to the api.TrajectoryParams leg list (E+1 legs; padded legs skipped per api.py / ADR-13)."""
    n, E = p.n, p.E
    cur = {k: v.copy() for k, v in p.leg0.items()}
    k_used = np.sum(np.isfinite(p.ev_tau), 1)
    d = space.direction
    legs = []
    for j in range(E + 1):
        if j < E:
            tj = space.t_of(np.where(np.isfinite(p.ev_tau[:, j]), p.ev_tau[:, j], 0.0))
        else:
            tj = np.zeros(n)
        t_end = np.where(j < k_used, tj, np.where(j == k_used, d * np.inf, -d * np.inf))
        legs.append(Leg(lateral=cur['lat_mode'].copy(), lat_param=cur['lat_param'].copy(), speed_mode=cur['spd_mode'].copy(),
                        speed_param=cur['spd_param'].copy(), alt_target=cur['alt_tgt'].copy(), vs=cur['vs'].copy(),
                        t_end=t_end, bank=cur['bank'].copy(), turn_dir=(cur['turn_dir'].copy() if j == 0 else np.zeros(n, np.int64))))
        if j == E: break
        ty = p.ev_type[:, j]; v = p.ev_val[:, j]; a = p.ev_aux[:, j]; md = p.ev_mode[:, j]
        m = (ty == COURSE) | (ty == MODE)
        cur['lat_param'] = np.where(m, v, cur['lat_param']); cur['bank'] = np.where(m, a, cur['bank'])
        cur['lat_mode'] = np.where(ty == MODE, md, cur['lat_mode'])
        cur['spd_mode'] = np.where(ty == SPEED, md, cur['spd_mode']); cur['spd_param'] = np.where(ty == SPEED, v, cur['spd_param'])
        cur['alt_tgt'] = np.where(ty == ALT, v, cur['alt_tgt']); cur['vs'] = np.where(ty == ALT, a, cur['vs'])
    t0 = np.full(n, space.t0)
    mass0 = p.start['fuel'] + space.mass_offset if space.mass_offset is not None else p.start['mass'].copy()
    tp = TrajectoryParams(t0=t0, lat0=p.start['lat'].copy(), lon0=p.start['lon'].copy(), alt0=p.start['alt'].copy(),
                          trk0=p.start['trk'].copy(), mass0=mass0, fuel0=p.start['fuel'].copy(), legs=legs,
                          nuisance={k: v.copy() for k, v in p.nuis.items()}, family=family)
    if d != 1:
        tp.direction = d     # ADR-13 optional field; propagators without backward support must refuse it
    return tp


def leg_lateral_sequence(p: Program, tau_max: float) -> list[tuple]:
    """Per particle: compressed sequence of lateral-mode names over [0, tau_max] (consecutive duplicates merged)."""
    out = []
    for i in range(p.n):
        seq = [int(p.leg0['lat_mode'][i])]
        for j in range(p.E):
            if p.ev_tau[i, j] > tau_max: break
            if p.ev_type[i, j] == MODE and p.ev_mode[i, j] != seq[-1]: seq.append(int(p.ev_mode[i, j]))
        out.append(tuple(LATERAL_MODES[s] for s in seq))
    return out
