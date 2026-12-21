"""Multi-criteria ranking: Pareto fronts with every criterion kept separate and explained.

Criteria (direction):
  fit           chi^2 of the probabilistic observations (min)        how well the measurements are reproduced
  complexity    number of change events / legs (min)                  Occam: fewer manoeuvres
  plausibility  physical-plausibility score in [0, 1] (max)           heuristic envelope check, not a probability
  posterior     posterior mass of the candidate's family / weight (max)  only from SMC/PT (never from DE)
  unsearched    P(not detected | end point) from the coverage model (max)  where a new search could still find it
No criterion is combined with another into a single score; the Pareto front is the set of candidates not dominated
on all available criteria. Criteria missing for every candidate are dropped; missing for some → worst value.
"""
from __future__ import annotations
import numpy as np

CRITERIA = {
    'fit': ('min', 'chi-square of probabilistic observations at the candidate (lower = better fit)'),
    'complexity': ('min', 'number of manoeuvre events (lower = simpler)'),
    'plausibility': ('max', 'physical-plausibility score 0..1 from the state history (heuristic envelope check; not a probability)'),
    'posterior': ('max', 'posterior mass of the candidate (SMC/PT weight or family mass); absent for feasibility-search witnesses'),
    'unsearched': ('max', 'probability that the end point was NOT detected by searches so far (coverage model, POD-weighted)'),
}


def physical_plausibility(hist, idx=None, bank_max=30.0, vs_max=20.0, mach_max=0.87, alt_max=13100.0):
    """Score in [0, 1]: 1 - mean fraction of time outside a conservative normal-ops envelope (bank, |vs|, Mach, alt).
    Mach is estimated from TAS with ISA temperature at the pressure altitude. Invalid histories score 0."""
    from ..physics.atmosphere import isa_temperature
    T = isa_temperature(hist.alt)
    mach = hist.tas / np.sqrt(1.4 * 287.05287 * T)
    frac = (np.mean(np.abs(hist.bank) > bank_max, 0) + np.mean(np.abs(hist.vs) > vs_max, 0)
            + np.mean(mach > mach_max, 0) + np.mean(hist.alt > alt_max, 0)) / 4.0
    s = np.where(np.asarray(hist.valid, bool), 1.0 - frac, 0.0)
    return s if idx is None else s[idx]


def pareto_fronts(C: np.ndarray, directions: list[str]) -> np.ndarray:
    """C: (M, K) criteria; returns front index (0 = non-dominated) per row. NaNs are treated as worst."""
    M, K = C.shape
    X = C.astype(float).copy()
    for k, d in enumerate(directions):
        col = X[:, k]
        if d == 'max': col = -col
        col = np.where(np.isfinite(col), col, np.inf)
        X[:, k] = col
    front = np.full(M, -1); remaining = np.arange(M); f = 0
    while len(remaining):
        Y = X[remaining]
        le = np.all(Y[:, None, :] <= Y[None, :, :], axis=2); lt = np.any(Y[:, None, :] < Y[None, :, :], axis=2)
        dominated = np.any(le & lt, axis=0)
        nd = remaining[~dominated]
        front[nd] = f; remaining = remaining[dominated]; f += 1
    return front


def rank(candidates: list[dict], criteria=None) -> dict:
    criteria = list(criteria or CRITERIA)
    avail = [c for c in criteria if any(cand.get(c) is not None and np.isfinite(cand.get(c, np.nan)) for cand in candidates)]
    out = {'criteria': {c: {'direction': CRITERIA[c][0], 'meaning': CRITERIA[c][1]} for c in avail},
           'dropped_criteria': [c for c in criteria if c not in avail], 'candidates': []}
    if not candidates or not avail: return out
    C = np.array([[np.nan if cand.get(c) is None else float(cand[c]) for c in avail] for cand in candidates])
    fr = pareto_fronts(C, [CRITERIA[c][0] for c in avail])
    per_rank = {}
    for k, c in enumerate(avail):
        v = C[:, k] if CRITERIA[c][0] == 'min' else -C[:, k]
        v = np.where(np.isfinite(v), v, np.inf)
        per_rank[c] = np.argsort(np.argsort(v, kind='stable'), kind='stable') + 1
    for i, cand in enumerate(candidates):
        out['candidates'].append({**{k: v for k, v in cand.items()}, 'pareto_front': int(fr[i]),
                                  'rank_by': {c: int(per_rank[c][i]) for c in avail}})
    out['candidates'].sort(key=lambda d: (d['pareto_front'], d['rank_by'].get(avail[0], 0)))
    out['n_front0'] = int(np.sum(fr == 0))
    return out
