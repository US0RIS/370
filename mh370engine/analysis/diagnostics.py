"""Solver exploration diagnostics.

* smc_diagnostics: ESS / tempering / acceptance per stage, family survival table.
* replica_agreement: agreement of independent SMC replicas (different seeds): spread of log-evidence, total
  variation distance between their structural-family distributions, and end-point quantile differences. Large
  disagreement means the posterior summaries are not converged and must not be quoted as such.
* parameter_coverage: fraction of each prior range occupied by weighted particles (normalised 20-bin histograms with
  weight > 1/(20 N)); low coverage of a parameter whose posterior should be broad indicates poor mixing.
"""
from __future__ import annotations
import numpy as np


def smc_diagnostics(summary: dict) -> dict:
    recs = summary.get('records', [])
    return {'stages': [{k: r.get(k) for k in ('stage', 'label', 'n_temper', 'ess', 'log_z', 'n_alive', 'n_families', 'acc_rate')} for r in recs],
            'min_ess': float(min((r['ess'] for r in recs), default=np.nan)),
            'total_temper_steps': int(sum(r['n_temper'] for r in recs)),
            'mean_acceptance': float(np.nanmean([r['acc_rate'] for r in recs])) if recs else float('nan'),
            'families_dead': {f: v for f, v in summary.get('structural_families', {}).items() if v.get('status') == 'dead'},
            'families_alive': [f for f, v in summary.get('structural_families', {}).items() if v.get('status') != 'dead']}


def _tv(p: dict, q: dict) -> float:
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in keys)


def replica_agreement(replicas: list[dict]) -> dict:
    """replicas: list of dicts with 'logZ', 'family_mass' {name: mass}, 'end_lat_q' [q2.5, q50, q97.5], 'end_lon_q'."""
    if len(replicas) < 2: return {'n': len(replicas), 'note': 'need >= 2 replicas'}
    lz = np.array([r['logZ'] for r in replicas])
    tv = [_tv(replicas[i]['family_mass'], replicas[j]['family_mass']) for i in range(len(replicas)) for j in range(i + 1, len(replicas))]
    out = {'n': len(replicas), 'logZ_mean': float(lz.mean()), 'logZ_sd': float(lz.std(ddof=1)), 'family_tv_max': float(max(tv)),
           'family_tv_mean': float(np.mean(tv))}
    for k in ('end_lat_q', 'end_lon_q'):
        if all(k in r for r in replicas):
            a = np.array([r[k] for r in replicas]); out[k + '_spread'] = (a.max(0) - a.min(0)).tolist()
    out['converged'] = bool(out['logZ_sd'] < 1.0 and out['family_tv_max'] < 0.2)
    out['criteria'] = 'converged := sd(logZ) < 1 and max pairwise family TV distance < 0.2'
    return out


def parameter_coverage(prog, W, space, bins=20) -> dict:
    W = np.asarray(W, float); W = W / W.sum(); out = {}
    def cov(x, d):
        if d.fixed: return None
        lo, hi = d.bounds()
        if d.wrap: x = x % d.wrap
        h, _ = np.histogram(np.clip(x, lo, hi), bins=bins, range=(lo, hi), weights=W)
        return float(np.mean(h > 1.0 / (bins * len(W))))
    for k, d in space.start.items(): out[f'start.{k}'] = cov(prog.start[k], d)
    out['leg0.lat_param'] = cov(prog.leg0['lat_param'], space.l0lp())
    out['leg0.alt_tgt'] = cov(prog.leg0['alt_tgt'], space.alt)
    for k, d in space.nuisance.items(): out[f'nuis.{k}'] = cov(prog.nuis[k], d)
    k = prog.n_events()
    out['n_events_hist'] = {int(v): float(W[k == v].sum()) for v in np.unique(k)}
    return {k: v for k, v in out.items() if v is not None}
