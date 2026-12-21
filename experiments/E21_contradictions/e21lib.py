"""E21 helper library: evidence groups, problem variants, structured feasibility searches, minimal-knob searches.

Everything goes through the integrated engine (mh370engine): build_problem (registry + obs models + LegPropagator),
solver.feasibility (DE / CMA-ES, Penalty), analysis.contradiction (verdict vocabulary, reachability).
Nothing here is probabilistic: feasibility witnesses are constructive; "no witness" is labelled with the engine's
verdict vocabulary and is never a proof unless the analytic reachability bound says so.
"""
from __future__ import annotations
import copy, json, math, os, sys, time
from dataclasses import replace
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if ROOT not in sys.path: sys.path.insert(0, ROOT)

from mh370engine import runtime as rt                                  # noqa: E402
from mh370engine.runtime.core_adapter import build_problem              # noqa: E402
from mh370engine.solver import feasibility as F                         # noqa: E402
from mh370engine.solver.program import Program                          # noqa: E402
from mh370engine.analysis import contradiction as C                     # noqa: E402
from mh370engine.analysis import reachability as R                      # noqa: E402
from mh370engine.api import ConstraintMode                              # noqa: E402

OUT = os.path.join(ROOT, 'experiments', 'E21_contradictions')
CACHE = os.path.join(ROOT, 'data', 'cache', 'e21')
os.makedirs(CACHE, exist_ok=True)

T19_41 = 70862.906          # 19:41:03 arc-2 BTO time (s since 7 Mar 00:00Z)
T18_40 = 67200.0
LOGON_T = 87569.416

# ------------------------------------------------------------------------------------------------ evidence groups
# Group name -> constraint rule(s). 'fuel' is the 00:19:29 log-on (fuel exhaustion 100-240 s before it), which is how
# the registry carries fuel information (CONSTRAINTS.md); the fuel MODEL (PDA, kT, fuel on board) is a set of knobs.
GROUP_RULES = {
    'radar':    [{'match': {'id': 'RADAR-182212'}}],
    'bto':      [{'match': {'kind': 'bto'}}],
    'bfo':      [{'match': {'kind': 'bfo'}}],
    'logon':    [{'match': {'id': 'LOGON-001929'}}],
    'viirs':    [{'match': {'kind': 'viirs_light'}, 'meta': {'p0': 0.0}}],
    'cov_p2':   [{'match': {'id': 'COV-P2'}}],                                   # confirmed sonar (POD 0.925)
    'cov_all':  [{'match': {'id': ['COV-P2', 'COV-BF14', 'COV-OI18', 'COV-OI25', 'COV-OI26']}}],
}
ALL_KINDS_OFF = {'match': {'kind': ['radar_position', 'bto', 'bfo', 'logon', 'viirs_light', 'coverage', 'fuel',
                                    'bfo_logon', 'fuel_derived', 'coverage_outline', 'radar_position_alt',
                                    'bto_uncalibrated', 'bfo_warmup', 'call']}, 'mode': 'off'}


def rules_for(groups: dict, tol=3.0):
    """groups: name -> mode ('hard' | 'prob' | 'diag' | 'strict' (coverage: POD=1 hard)). Unlisted groups are off."""
    rules = [copy.deepcopy(ALL_KINDS_OFF), {'match': {'kind': 'limits'}, 'mode': 'hard'},
             {'match': {'kind': 'debris'}, 'mode': 'off'}]
    for g, mode in groups.items():
        for r in GROUP_RULES[g]:
            r = copy.deepcopy(r)
            if mode == 'strict':
                r['mode'] = 'hard'; r['meta'] = {**r.get('meta', {}), 'strict': True}
            else:
                r['mode'] = mode
            if r['mode'] == 'hard': r['tol_sigma'] = tol
            rules.append(r)
    return rules


def make_cfg(groups: dict, nuisance=None, prior=None, tol=3.0, base='configs/experiments/A_strict_viirs.yaml', tier=None):
    cfg = rt.load_config(os.path.join(ROOT, base))
    cfg = copy.deepcopy(cfg)
    cfg['constraints'] = {'rules': rules_for(groups, tol)}
    if nuisance:
        cfg['model']['prior'].setdefault('nuisance', {}).update(nuisance)
    if prior:
        for k, v in prior.items(): cfg['model']['prior'][k] = v
    if tier is not None: cfg['model']['tier'] = tier
    return cfg


_CORE = {}


def make_problem(groups: dict, nuisance=None, prior=None, tol=3.0, start=None, tier=None):
    cfg = make_cfg(groups, nuisance, prior, tol, tier=tier)
    if start:
        cfg['model']['prior']['start'].update(start)
    if not _CORE:
        from mh370engine.runtime.core_adapter import load_propagator, load_models, load_observations
        _CORE['prop'] = load_propagator(cfg)[0]; _CORE['models'] = load_models(cfg)[0]; _CORE['obs'] = load_observations(cfg)[0]
    pb, info = build_problem(cfg, propagator=_CORE['prop'], models=_CORE['models'], observations=_CORE['obs'])
    return pb


def active_ids(pb):
    """HARD observation ids that are evaluable in the simulated window (skipped ones excluded)."""
    skipped = {i for i, _ in pb.skipped}
    return [o.id for o in pb.obs.values() if o.id not in skipped and
            (o.mode.value if hasattr(o.mode, 'value') else o.mode) == 'hard']


def group_map(pb):
    out = {}
    for i in active_ids(pb):
        o = pb.obs[i]
        g = {'radar_position': 'radar', 'bto': 'bto', 'bfo': 'bfo', 'viirs_light': 'viirs', 'coverage': 'coverage',
             'limits': 'physics'}.get(o.kind, o.kind)
        if o.id == 'LOGON-001929': g = 'logon'
        if o.id == 'LOGON-182527': continue           # no trajectory information (always z=0)
        out.setdefault(g, []).append(i)
    return out


# ------------------------------------------------------------------------------------------------ structures
# (label, lateral, speed, events [(type, mode)], tau bounds per event as (t_lo_abs, t_hi_abs) or None=whole window)
def structures(kind='base'):
    S = []
    turn = (None, T19_41)                   # the turn south happens before the 19:41 arc (single mode afterwards)
    late = (T19_41, None)                   # a change after 19:41 (piloted / mode change)
    if kind in ('base', 'full'):
        for lm in ('LNAV', 'CTT'):
            for sm in ('MACH', 'LRC'):
                S.append((f'{lm}/{sm}+turn', lm, sm, [('course', None)], [turn]))
        S.append(('LNAV/LRC+turn+alt', 'LNAV', 'LRC', [('course', None), ('alt', None)], [turn, (None, None)]))
        S.append(('CTT/MACH+turn+alt', 'CTT', 'MACH', [('course', None), ('alt', None)], [turn, (None, None)]))
    if kind == 'full':
        S.append(('CMT/MACH+turn', 'CMT', 'MACH', [('course', None)], [turn]))
        S.append(('LNAV/MACH+turn+late_course', 'LNAV', 'MACH', [('course', None), ('course', None)], [turn, late]))
        S.append(('LNAV/MACH+turn+late_speed', 'LNAV', 'MACH', [('course', None), ('speed', 'MACH')], [turn, late]))
    if kind == 'late':
        S.append(('LNAV/MACH+turn+late_course', 'LNAV', 'MACH', [('course', None), ('course', None)], [turn, late]))
        S.append(('LNAV/MACH+turn+late_speed', 'LNAV', 'MACH', [('course', None), ('speed', 'MACH')], [turn, late]))
        S.append(('CTT/MACH+turn+late_alt', 'CTT', 'MACH', [('course', None), ('alt', None)], [turn, late]))
        S.append(('LNAV/LRC+turn+late_alt', 'LNAV', 'LRC', [('course', None), ('alt', None)], [turn, late]))
    if kind == 'modes':
        for lm in ('CMT', 'CMH', 'CTH'):
            S.append((f'{lm}/MACH+turn', lm, 'MACH', [('course', None)], [turn]))
        S.append(('CMT/MACH+turn+alt', 'CMT', 'MACH', [('course', None), ('alt', None)], [turn, (None, None)]))
    if kind == 'climb':     # climb after 18:40 (alt event constrained to 18:40-19:41)
        for lm, sm in (('LNAV', 'LRC'), ('CTT', 'MACH'), ('LNAV', 'MACH')):
            S.append((f'{lm}/{sm}+turn+climb1840', lm, sm, [('course', None), ('alt', None)], [turn, (T18_40, T19_41)]))
    return S


def make_codec(pb, st):
    label, lm, sm, ev, taub = st
    codec = F.Codec(pb.space, F.Structure(lm, sm, list(ev)))
    for j, b in enumerate(taub):
        if b is None: continue
        k = codec.names.index(f'e{j}.tau')
        lo = 0.0 if b[0] is None else max(0.0, float(pb.space.tau_of(b[0])))
        hi = pb.space.T if b[1] is None else min(pb.space.T, float(pb.space.tau_of(b[1])))
        codec.lo[k], codec.hi[k] = lo, hi
    codec.st = F.Structure(lm, sm, list(ev))
    codec.label = label
    return codec


class StrictPenalty(F.Penalty):
    """feasibility.Penalty evaluates every observation in PROB mode to get z. Since the log-on model's 'fit=Infinity'
    fix, PROB-mode z of LOGON-001929 no longer contains the HARD-only condition 'still airborne at 00:19:29', so a plain
    Penalty would accept trajectories that impacted before the log-on. Here that condition is restored as a graded
    discrepancy: z_logon >= tol + (t_logon - t_impact) / edge_sigma for trajectories that impacted before the log-on."""
    def components(self, prog, tau_upto=None):
        pb = self.pb
        orig = pb.evaluate
        cache = {}
        def ev(*a, **k):
            k['want_hist'] = True
            res = orig(*a, **k); cache['h'] = res.hist; return res
        pb.evaluate = ev
        try:
            r, z, slack, chi2 = super().components(prog, tau_upto)
        finally:
            pb.evaluate = orig
        h = cache.get('h')
        for o in self.cons:
            if o.kind == 'coverage' and o.id in r.diag:
                # graded exclusion: inside the excluded region, z' = tol + 0.1 + (km to the nearest non-excluded cell),
                # so the optimiser sees a slope toward the edge. Feasibility (z <= tol <=> POD*C <= thr) is unchanged.
                dg = r.diag[o.id]
                dkm = coverage_edge_km(o, np.asarray(dg['lat'], float), np.asarray(dg['lon'], float))
                zz = np.where(z[o.id] > o.tol_sigma, o.tol_sigma + 0.1 + dkm, z[o.id])
                z[o.id] = zz; slack[o.id] = np.maximum(0.0, zz - self.tol.get(o.id, o.tol_sigma))
            if o.id == 'LOGON-001929' and h is not None and h.t_impact is not None:
                timp = np.asarray(h.t_impact, float)
                gone = np.isfinite(timp) & (timp <= o.t)
                if gone.any():
                    es = float((o.meta or {}).get('edge_sigma_s', 10.0))
                    zz = np.where(gone, np.maximum(z[o.id], o.tol_sigma + (o.t - np.where(gone, timp, o.t)) / es + 0.1), z[o.id])
                    z[o.id] = zz; slack[o.id] = np.maximum(0.0, zz - self.tol.get(o.id, o.tol_sigma))
        return r, z, slack, chi2


_EDGE = {}


def coverage_edge_km(o, lat, lon):
    """km from (lat, lon) to the nearest grid cell where the layer does NOT exclude (POD*C_conv <= threshold), using
    the engine's convolved coverage grid (obs/coverage.py) and an exact Euclidean distance transform (local metric at
    each row's latitude, adequate at <= 100 km)."""
    from mh370engine.obs.coverage import get_grid, LAYERS, LAT1, LON0, G
    from scipy import ndimage as ndi
    m = o.meta or {}
    key = o.value['layer'] if isinstance(o.value, dict) else str(o.value)
    strict = m.get('coverage_mode', 'probabilistic') == 'strict' or bool(m.get('strict', False))
    pod = 1.0 if strict else float(m.get('pod', LAYERS[key]['pod']))
    thr = float(m.get('hard_threshold', 0.5))
    k = (key, pod, thr)
    if k not in _EDGE:
        f = get_grid(layers=[key]).fields[key]
        excl = (pod * f) > thr
        lat0 = -37.0
        dist = ndi.distance_transform_edt(excl, sampling=(G * 111.195, G * 111.195 * np.cos(np.radians(lat0))))
        _EDGE[k] = dist.astype(np.float32)
    d = _EDGE[k]
    iy = np.floor((LAT1 - lat) / G).astype(np.int64); ix = np.floor((lon - LON0) / G).astype(np.int64)
    ok = np.isfinite(lat) & np.isfinite(lon) & (iy >= 0) & (iy < d.shape[0]) & (ix >= 0) & (ix < d.shape[1])
    out = np.zeros(lat.shape)
    out[ok] = d[iy[ok], ix[ok]]
    return out


class KnobPenalty(StrictPenalty):
    """Penalty + sum_k |knob_k - ref_k| / scale_k for nuisance/start knobs that are search dimensions (minimal physical
    relaxation). Feasibility is unchanged (constraints only); the knob term ranks feasible points by the size of the
    change. knobs: {name: (ref, scale)}; name is a nuisance key or 'start.<field>'."""
    def __init__(self, *a, knobs=None, big=1e3, **k):
        super().__init__(*a, **k); self.knobs, self.big = dict(knobs or {}), big

    def knob_values(self, prog):
        return {n: (prog.start[n[6:]] if n.startswith('start.') else prog.nuis[n]) for n in self.knobs}

    def __call__(self, prog):
        pen, feas, info = super().__call__(prog)
        d = np.zeros(prog.n)
        for n, v in self.knob_values(prog).items():
            ref, sc = self.knobs[n]; d = d + np.abs(v - ref) / sc
        return self.big * pen + d, feas, info


DE_POP, CMA_POP, CMA_SIGMA_WARM = 12, 48, 0.01


def _run(method, pb, codec, pen, seed, max_evals, stop_on_feasible, x0=None):
    if method == 'de':
        return F.run_de(pb, codec, pen, seed=seed, max_evals=max_evals, stop_on_feasible=stop_on_feasible, maxiter=10 ** 6,
                        popsize=DE_POP, x0=x0)
    return F.run_cmaes(pb, codec, pen, seed=seed, max_evals=max_evals, stop_on_feasible=stop_on_feasible, maxiter=10 ** 6,
                       restarts=3, x0=x0, popsize=CMA_POP, sigma0=(CMA_SIGMA_WARM if x0 is not None else 0.3))


def search(pb, cons, structs, seeds=(0, 1), methods=('cmaes', 'de'), max_evals=6000, stop_on_feasible=True, power=2,
           x0s=None, log=None, group_weights=None):
    pen = StrictPenalty(pb, cons, power=power, group_weights=group_weights)
    runs, witness = [], None
    for st in structs:
        codec = make_codec(pb, st)
        x0 = (x0s or {}).get(st[0])
        if callable(x0): x0 = x0(codec)
        for meth in methods:
            for si, sd in enumerate(seeds):
                t = time.time()
                xx = None
                if x0 is not None:
                    xx = np.asarray(x0[si % len(x0)] if isinstance(x0, list) else x0, float)
                r = _run(meth, pb, codec, pen, sd, max_evals, stop_on_feasible, x0=xx).to_dict()
                r['warm'] = xx is not None
                r['structure'] = st[0]
                runs.append(r)
                if log: log(f"  {st[0]:28s} {meth:5s} s{sd} feas={r['feasible']} pen={r['best_penalty']:.4g} evals={r['n_evals']} {time.time()-t:.0f}s")
                if r['feasible'] and witness is None:
                    witness = r
                    if stop_on_feasible:
                        return {'runs': runs, 'witness': witness}
    return {'runs': runs, 'witness': witness}


def verdict(pb, cons, s, agree_rtol=0.10):
    """Engine verdict (analysis.contradiction.verdict_from_search) + analytic reachability on the same obs."""
    obs = [pb.obs[i] for i in cons] + [C._start_shape_obs(pb)]
    reach = R.check(obs, vmax=330.0, spacing_km=5.0)
    if reach['proved_infeasible']:
        return 'proved_infeasible', {'reachability': reach}
    cfg = C.ContradictionConfig(agree_rtol=agree_rtol)
    v, d = C.verdict_from_search(s, cfg)
    return v, d


# ------------------------------------------------------------------------------------------------ summaries
def hms(t):
    if t is None or not np.isfinite(t): return None
    t = float(t) % 86400; return f'{int(t // 3600):02d}:{int(t % 3600 // 60):02d}:{int(t % 60):02d}'


def summarize(pb, prog_dict, ids=None):
    if prog_dict is None: return None
    prog = Program.from_dicts([prog_dict], max(pb.space.max_events, len(prog_dict['events'])))
    ids = ids or active_ids(pb)
    r = pb.evaluate(prog, pb.space.T, ids, want_hist=True, want_diag=True, mode_override=ConstraintMode.PROB)
    h = r.hist
    from mh370engine.solver.problem import zscore
    z = {}
    for i in ids:
        zz = zscore(pb.obs[i], r.diag.get(i), r.ll[i]); z[i] = None if zz is None else float(zz[0])
    out = {'end_lat': float(h.lat[-1, 0]), 'end_lon': float(h.lon[-1, 0]), 'valid': bool(r.valid[0]),
           't_mefe': hms(h.t_exhaust[0]) if h.t_exhaust is not None else None,
           'mefe_s': float(h.t_exhaust[0]) if h.t_exhaust is not None and np.isfinite(h.t_exhaust[0]) else None,
           't_impact': hms(h.t_impact[0]) if h.t_impact is not None else None,
           'fuel_at_0019': float(h.at(LOGON_T)['fuel'][0, 0]), 'z': z, 'program': prog_dict,
           'airborne_at_logon': bool(h.t_impact is None or not np.isfinite(h.t_impact[0]) or h.t_impact[0] > LOGON_T),
           'nuisance': prog_dict.get('nuisance', {})}
    for tt, nm in ((68137.0, '1855'), (T19_41, '1941'), (78086.9, '2141'), (87059.9, '0011')):
        s = h.at(tt)
        out[f'alt_ft_{nm}'] = float(s['alt'][0, 0] / 0.3048); out[f'lat_{nm}'] = float(s['lat'][0, 0])
        out[f'lon_{nm}'] = float(s['lon'][0, 0]); out[f'tas_{nm}'] = float(s['tas'][0, 0]); out[f'trk_{nm}'] = float(s['trk'][0, 0])
    if 'VIIRS-185537' in r.diag and 'miss_km' in r.diag['VIIRS-185537']:
        out['viirs_miss_km'] = float(r.diag['VIIRS-185537']['miss_km'][0])
    if 'LOGON-001929' in r.diag:
        out['logon_delay_s'] = float(r.diag['LOGON-001929']['residual'][0])
    ev = prog_dict.get('events', [])
    out['events'] = [{'type': e['type'], 't': hms(e.get('t', pb.space.t_of(e['tau']))), 'val': e['val']} for e in ev]
    return out


def jdump(obj, path):
    def conv(o):
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.bool_,)): return bool(o)
        return str(o)
    with open(path, 'w') as f: json.dump(obj, f, indent=1, default=conv)


# ------------------------------------------------------------------------------------------------ warm starts
RADAR = (6.57688, 96.34042)


def seed_vector(codec, pb, *, alt_ft=37000.0, trk0=296.0, t_turn=67020.0, trk1=186.0, mach=0.82, lrc=1.0,
                alt2_ft=None, t_alt=None, fuel=None, extra=None):
    """A warm-start vector for a structure, from the published VIIRS-route family (E05: NW on ~296 deg after 18:22,
    one left turn to ~186 deg around 18:36-18:40, constant Mach/FL). Values outside the box are clipped."""
    v = {'s.lat': RADAR[0], 's.lon': RADAR[1], 's.alt': alt_ft * 0.3048, 's.trk': trk0,
         's.fuel': fuel if fuel is not None else pb.space.start['fuel'].bounds()[0] * 0 + 34212.2,
         'l.lat_param': trk0, 'l.spd_param': mach if codec.st.spd_mode == 'MACH' else lrc, 'l.alt_tgt': alt_ft * 0.3048,
         'l.vs': 5.0, 'e0.tau': float(pb.space.tau_of(t_turn)), 'e0.val': trk1, 'n.bfo_bias': 0.0}
    for j, (ty, md) in enumerate(codec.st.events[1:], start=1):
        if ty == 'alt':
            v[f'e{j}.tau'] = float(pb.space.tau_of(t_alt if t_alt else 70000.0)); v[f'e{j}.val'] = (alt2_ft or alt_ft) * 0.3048
            v[f'e{j}.aux'] = 5.0
        elif ty == 'course':
            v[f'e{j}.tau'] = float(pb.space.tau_of(t_alt if t_alt else 75000.0)); v[f'e{j}.val'] = trk1
        elif ty == 'speed':
            v[f'e{j}.tau'] = float(pb.space.tau_of(t_alt if t_alt else 75000.0)); v[f'e{j}.val'] = mach
    v.update(extra or {})
    x = np.array([v.get(n, 0.5 * (codec.lo[i] + codec.hi[i])) for i, n in enumerate(codec.names)], float)
    return np.clip(x, codec.lo, np.maximum(codec.hi, codec.lo))


def x_from_program(codec, prog_dict, space):
    """Map a stored program dict back to a codec vector (same structure)."""
    v = {f's.{k}': prog_dict['start'][k] for k in prog_dict['start']}
    for k in ('lat_param', 'spd_param', 'alt_tgt', 'vs', 'bank'): v[f'l.{k}'] = prog_dict['leg0'][k]
    for j, e in enumerate(prog_dict['events']):
        v[f'e{j}.tau'] = e['tau']; v[f'e{j}.val'] = e['val']; v[f'e{j}.aux'] = e.get('bank', e.get('vs', 0.0))
    for k, val in prog_dict.get('nuisance', {}).items(): v[f'n.{k}'] = val
    x = np.array([v.get(n, 0.5 * (codec.lo[i] + codec.hi[i])) for i, n in enumerate(codec.names)], float)
    return np.clip(x, codec.lo, np.maximum(codec.hi, codec.lo))


def make_problem_early(groups: dict, t_end='19:50:00', **kw):
    """Same groups, simulated window ending at t_end (later observations are skipped by the Problem)."""
    cfg_t = {'t_end': t_end}
    pb = make_problem(groups, prior=None, **kw) if False else None
    cfg = make_cfg(groups, kw.get('nuisance'), kw.get('prior'), kw.get('tol', 3.0))
    if kw.get('start'): cfg['model']['prior']['start'].update(kw['start'])
    cfg['model']['t_end'] = t_end
    if not _CORE: make_problem(groups)
    pb, _ = build_problem(cfg, propagator=_CORE['prop'], models=_CORE['models'], observations=_CORE['obs'])
    return pb


def find_witness(groups, st, x0_list, pkw=None, evals1=2000, evals2=4000, log=None, pb=None, cons=None):
    """Two-stage warm search: (1) CMA-ES on the observations up to ~19:50 only (cheap), (2) CMA-ES on everything from
    the stage-1 optimum. Returns (witness dict or None, list of run dicts)."""
    pkw = pkw or {}
    pb = pb or make_problem(groups, **pkw)
    cons = cons or [i for v in group_map(pb).values() for i in v]
    pbe = make_problem_early(groups, **pkw)
    ce = [i for i in active_ids(pbe) if i != 'LOGON-182527' and pbe.obs[i].kind not in ('coverage',)]
    ce = [i for i in ce if i != 'LOGON-001929']
    runs = []
    for k, x0 in enumerate(x0_list):
        c1 = make_codec(pbe, st)
        r1 = _run('cmaes', pbe, c1, StrictPenalty(pbe, ce), k, evals1, True, x0=x0).to_dict()
        c2 = make_codec(pb, st)
        x1 = np.clip(np.asarray(r1['best_x']), c2.lo, np.maximum(c2.hi, c2.lo)) if r1['best_x'] else x0
        r2 = _run('cmaes', pb, c2, StrictPenalty(pb, cons), k, evals2, True, x0=x1).to_dict()
        r2['structure'] = st[0]; r2['stage1_penalty'] = r1['best_penalty']
        runs.append(r2)
        if log: log(f'  {st[0]:22s} seed{k} stage1 pen={r1["best_penalty"]:.3g} stage2 feas={r2["feasible"]} pen={r2["best_penalty"]:.4g}')
        if r2['feasible']: return r2, runs
    return None, runs
