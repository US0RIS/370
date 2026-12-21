"""Contradiction analysis (ADR-11).

Verdict vocabulary for "is this set of constraint groups jointly satisfiable?" (weakest to strongest):
  feasible                   a witness trajectory satisfying every constraint was found (constructive, certain
                             within the model and tolerances).
  not_found                  no witness within budget, and the search diagnostics are too weak to say more
                             (independent seeds disagree on the minimal penalty, or the parameter box was poorly covered).
  not_found_in_model_class   no witness; seeds agree and coverage is adequate, BUT the best compromise sits on a
                             parameter bound or improves with each added leg, i.e. the infeasibility may be an
                             artefact of the model class (bounds / max legs / allowed modes).
  numerically_infeasible     no witness; independent seeds and methods agree on a strictly positive minimal
                             penalty, coverage adequate, interior optimum, complexity saturated. Strong numerical
                             evidence, NOT a proof.
  proved_infeasible          an analytic conservative bound (reachability at vmax) excludes every trajectory, in
                             any model class, given the stated assumption.
Optimiser failure is never reported as disproof: only `proved_infeasible` is a proof.

(a) Deletion filter (Chinneck): start from an infeasible set S of groups; for each g, test S minus g; if S minus g is still
    not feasible, drop g permanently, else keep it. The result is an irreducible infeasible subset *conditional on the
    budgeted tests* unless all its removal tests ended in `proved_infeasible`.
(b) Minimal relaxation: minimise sum_g w_g * sum_{o in g} max(0, z_o - tol_o) (L1 slack, sparse) over the model class;
    report which groups must be relaxed and by how many sigma.
(c) Residual attribution: for a given trajectory, per-observation standardised residuals and share of chi^2.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
import numpy as np

from ..api import Observation, ConstraintMode
from ..solver import feasibility as F
from ..solver.problem import zscore
from . import reachability as R

VERDICTS = ('feasible', 'not_found', 'not_found_in_model_class', 'numerically_infeasible', 'proved_infeasible')


@dataclass
class ContradictionConfig:
    max_events: int = 2
    seeds: tuple = (0, 1, 2)
    methods: tuple = ('de', 'cmaes')
    max_evals_per_run: int = 6000
    vmax_mps: float = 330.0
    agree_rtol: float = 0.05
    coverage_min: float = 0.8
    complexity_gain: float = 0.05
    treat_prob_as_hard: bool = True       # prob observations of the tested groups become constraints at their tol
    spacing_km: float = 5.0
    include_diag: bool = False            # also test DIAG observations as constraints (e.g. coverage in preset D)

    @classmethod
    def from_dict(cls, d):
        d = dict(d or {})
        for k in ('seeds', 'methods'):
            if k in d: d[k] = tuple(d[k])
        return cls(**{k: v for k, v in d.items() if k in cls.__dataclass_fields__})


def group_of(o): return o.group or o.id


def groups_of(problem, include_prob=True, include_diag=False):
    # Observations the Problem skipped (outside the simulated window, e.g. ADSB-172018 / RADAR-180259-PERAK before
    # t0 = 18:22:12) are not evaluable: state_at() returns NaN there, the penalty turns NaN into binary slack, and every
    # test containing their group would come out infeasible. Exclude them (E21 fix).
    skipped = {i for i, _ in getattr(problem, 'skipped', [])}
    out = {}
    for o in problem.obs.values():
        if o.id in skipped: continue
        m = o.mode if isinstance(o.mode, ConstraintMode) else ConstraintMode(o.mode)
        if m == ConstraintMode.HARD or (include_prob and m == ConstraintMode.PROB) or (include_diag and m == ConstraintMode.DIAG):
            out.setdefault(group_of(o), []).append(o.id)
    return out


def _start_shape_obs(problem):
    """The start-state prior as a pseudo-observation for reachability (point, radius = 4 sigma or box half-diagonal)."""
    sp = problem.space
    la, lo = sp.start['lat'], sp.start['lon']
    (a1, a2), (b1, b2) = la.bounds(), lo.bounds()
    c = (0.5 * (a1 + a2), 0.5 * (b1 + b2))
    r = float(R.gc_km(c[0], c[1], a2, b2)) + 0.1
    return Observation(id='__start_prior__', kind='position', t=sp.t0, t_sigma=0.0, value=c, sigma=0.0, model='', source='prior',
                       confidence='prior', geo={'type': 'point', 'lat': c[0], 'lon': c[1], 'radius_km': r})


def verdict_from_search(search: dict, cfg: ContradictionConfig) -> tuple[str, dict]:
    if search.get('witness'): return 'feasible', {'witness_structure': search['witness']['structure']}
    runs = search['runs']
    if not runs: return 'not_found', {'reason': 'no search runs'}
    by_struct = {}
    for r in runs: by_struct.setdefault(r['structure'], []).append(r)
    # top structure = highest complexity searched
    cmax = max(r['complexity'] for r in runs)
    top = [r for r in runs if r['complexity'] == cmax]
    bests = np.array([r['best_penalty'] for r in top])
    best = float(bests.min())
    agree = bool(len(bests) > 1 and (bests.max() - best) <= cfg.agree_rtol * max(best, 1e-12))
    cov = float(np.mean([r['coverage']['1d'] for r in top]))
    at_bound = sorted({b for r in top if r['best_penalty'] <= best * (1 + cfg.agree_rtol) for b in r['at_bound']})
    by_c = {}
    for r in runs: by_c[r['complexity']] = min(by_c.get(r['complexity'], np.inf), r['best_penalty'])
    cs = sorted(by_c)
    still_improving = len(cs) > 1 and by_c[cs[-1]] < (1 - cfg.complexity_gain) * by_c[cs[-2]]
    diag = {'best_penalty': best, 'seed_agreement': agree, 'seed_penalties_top': bests.tolist(), 'coverage_1d': cov,
            'at_bound': at_bound, 'best_by_complexity': {int(k): float(v) for k, v in by_c.items()},
            'still_improving_with_complexity': bool(still_improving), 'n_evals': int(sum(r['n_evals'] for r in runs))}
    if not agree or cov < cfg.coverage_min: return 'not_found', diag
    if at_bound or still_improving: return 'not_found_in_model_class', diag
    return 'numerically_infeasible', diag


def feasibility_test(problem, group_ids: list[str], cfg: ContradictionConfig, groups: dict | None = None, should_stop=None,
                     include_start=True):
    """Is the conjunction of the given constraint groups satisfiable? Returns a dict with verdict and evidence."""
    groups = groups or groups_of(problem, include_diag=cfg.include_diag)
    ids = [i for g in group_ids for i in groups.get(g, [])]
    obs = [problem.obs[i] for i in ids]
    reach_obs = obs + ([_start_shape_obs(problem)] if include_start else [])
    reach = R.check(reach_obs, vmax=cfg.vmax_mps, spacing_km=cfg.spacing_km)
    out = {'groups': list(group_ids), 'obs': ids, 'reachability': reach}
    if reach['proved_infeasible']:
        out.update(verdict='proved_infeasible', detail={'violations': reach['violations'], 'assumption': reach['assumption']})
        return out
    if cfg.treat_prob_as_hard: cons = ids
    else: cons = [i for i in ids if (problem.obs[i].mode == ConstraintMode.HARD or problem.obs[i].mode == 'hard')]
    s = F.search(problem, cons, max_events=cfg.max_events, seeds=cfg.seeds, methods=cfg.methods,
                 max_evals_per_run=cfg.max_evals_per_run, should_stop=should_stop)
    v, d = verdict_from_search(s, cfg)
    out.update(verdict=v, detail=d, witness=s.get('witness'), interrupted=s.get('interrupted', False),
               probabilistic=False, note=F.NOTE)
    return out


def deletion_filter(problem, cfg: ContradictionConfig, group_ids: list[str] | None = None, should_stop=None, on_test=None):
    groups = groups_of(problem, include_diag=cfg.include_diag)
    S = list(group_ids or groups)
    tests = []
    first = feasibility_test(problem, S, cfg, groups, should_stop)
    tests.append({'removed': None, 'set': list(S), 'verdict': first['verdict'], 'detail': first.get('detail')})
    if on_test: on_test(tests[-1])
    if first['verdict'] == 'feasible':
        return {'all_feasible': True, 'iis': [], 'tests': tests, 'witness': first.get('witness'),
                'label': 'the full constraint set is jointly satisfiable (witness found)'}
    proved_all = first['verdict'] == 'proved_infeasible'
    for g in list(S):
        trial = [x for x in S if x != g]
        if not trial: break
        r = feasibility_test(problem, trial, cfg, groups, should_stop)
        tests.append({'removed': g, 'set': trial, 'verdict': r['verdict'], 'detail': r.get('detail')})
        if on_test: on_test(tests[-1])
        if r.get('interrupted'): return {'interrupted': True, 'tests': tests, 'iis': S}
        if r['verdict'] != 'feasible':
            S = trial
            proved_all = proved_all and r['verdict'] == 'proved_infeasible'
    return {'all_feasible': False, 'iis': S, 'tests': tests,
            'initial_verdict': first['verdict'],
            'label': ('irreducible infeasible subset (proved: every infeasibility determination was analytic)' if proved_all else
                      'irreducible infeasible subset CONDITIONAL on budgeted searches: groups were dropped when no witness '
                      'was found within budget; this is not a proof')}


def minimal_relaxation(problem, cfg: ContradictionConfig, group_ids=None, group_weights=None, should_stop=None):
    groups = groups_of(problem, include_diag=cfg.include_diag)
    G = list(group_ids or groups)
    ids = [i for g in G for i in groups[g]]
    s = F.search(problem, ids, max_events=cfg.max_events, seeds=cfg.seeds, methods=cfg.methods, power=1,
                 max_evals_per_run=cfg.max_evals_per_run, stop_on_feasible=True, group_weights=group_weights,
                 should_stop=should_stop)
    best = min(s['runs'], key=lambda r: r['best_penalty']) if s['runs'] else None
    if best is None: return {'relaxation': None}
    slack = {g: float(best['group_slack'].get(g, 0.0)) for g in G}
    return {'relaxation': {g: v for g, v in sorted(slack.items(), key=lambda kv: -kv[1])},
            'groups_to_relax': [g for g, v in slack.items() if v > 1e-6], 'total_weighted_slack': float(best['best_penalty']),
            'z': best['z'], 'program': best['best_program'], 'structure': best['structure'],
            'units': 'sigma beyond each observation tolerance (L1 sum per group)', 'probabilistic': False, 'note': F.NOTE}


def residual_attribution(problem, prog, obs_ids=None):
    """Per-observation standardised residuals and chi^2 shares for (each row of) a program."""
    ids = obs_ids or [o.id for o in problem.obs.values()]
    obs = [problem.obs[i] for i in ids]
    r = problem.evaluate(prog, problem.space.T, obs, want_diag=True, mode_override=ConstraintMode.PROB)
    rows = []
    for k in range(prog.n):
        z = {}
        for o in obs:
            zz = zscore(o, r.diag.get(o.id), r.ll[o.id])
            z[o.id] = float(zz[k]) if zz is not None else None
        tot = sum(v * v for v in z.values() if v is not None and np.isfinite(v))
        share = {i: (v * v / tot if (v is not None and tot > 0 and np.isfinite(v)) else None) for i, v in z.items()}
        worst = sorted([(i, v) for i, v in z.items() if v is not None], key=lambda kv: -abs(kv[1]))[:5]
        rows.append({'z': z, 'chi2': tot, 'share': share, 'worst': worst, 'valid': bool(r.valid[k])})
    return rows
