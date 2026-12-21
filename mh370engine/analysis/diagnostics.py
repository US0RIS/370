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
    # normalise first: the structural-family masses passed in can sum to more than 1 (a family keeps the mass it
    # had when last seen), which gave TV distances > 1
    sp, sq = sum(p.values()) or 1.0, sum(q.values()) or 1.0
    keys = set(p) | set(q)
    return 0.5 * sum(abs(p.get(k, 0.0) / sp - q.get(k, 0.0) / sq) for k in keys)


def replica_agreement(replicas: list[dict]) -> dict:
    """replicas: list of dicts with 'logZ', 'family_mass' {name: mass}, 'end_lat_q' [q2.5, q50, q97.5], 'end_lon_q', and
    optionally 'end_band_mass' {1-deg end-latitude band: mass} and 'strata_mass' {leg0 lateral mode: mass}.
    Two verdicts: `converged` (structure: logZ and the structural-family distribution, which includes the
    autopilot-mode labels and event counts) and `resting_point_converged` (logZ and the distribution of the end point
    over 1-deg latitude bands, i.e. the answer to 'where does it end'). They can differ: replicas can agree on where the
    aircraft ends while splitting the mass differently between autopilot modes that predict the same end points."""
    if len(replicas) < 2: return {'n': len(replicas), 'note': 'need >= 2 replicas'}
    lz = np.array([r['logZ'] for r in replicas])
    pairs = [(i, j) for i in range(len(replicas)) for j in range(i + 1, len(replicas))]
    tv = [_tv(replicas[i]['family_mass'], replicas[j]['family_mass']) for i, j in pairs]
    out = {'n': len(replicas), 'logZ_mean': float(lz.mean()), 'logZ_sd': float(lz.std(ddof=1)), 'family_tv_max': float(max(tv)),
           'family_tv_mean': float(np.mean(tv))}
    for k in ('end_lat_q', 'end_lon_q'):
        if all(k in r for r in replicas):
            a = np.array([r[k] for r in replicas]); out[k + '_spread'] = (a.max(0) - a.min(0)).tolist()
    if all(r.get('end_band_mass') for r in replicas):
        out['end_band_tv_max'] = float(max(_tv(replicas[i]['end_band_mass'], replicas[j]['end_band_mass']) for i, j in pairs))
    if all(r.get('strata_mass') for r in replicas):
        out['strata_tv_max'] = float(max(_tv(replicas[i]['strata_mass'], replicas[j]['strata_mass']) for i, j in pairs))
    out['converged'] = bool(out['logZ_sd'] < 1.0 and out['family_tv_max'] < 0.2)
    if 'end_band_tv_max' in out:
        out['resting_point_converged'] = bool(out['logZ_sd'] < 1.0 and out['end_band_tv_max'] < 0.2)
    out['criteria'] = ('converged := sd(logZ) < 1 and max pairwise structural-family TV < 0.2; '
                       'resting_point_converged := sd(logZ) < 1 and max pairwise TV of the 1-deg end-latitude band masses < 0.2')
    return out


def pooled_verdict(pooled: dict, tv_max: float = 0.2, min_replicas: int = 3) -> dict:
    """Verdict for the pooled estimate of all replicas (analysis/pooling.py). The replica-agreement thresholds are about
    the TV distance between two independent estimates; for the pooled estimate the expected TV to an independent
    repeat with the same number of replicas is predicted from the jackknife standard errors (predicted_tv_repeat).
    `pooled_converged` := n >= 3 replicas, predicted TV < 0.2 for the autopilot-mode masses, the structural-family masses
    and the 1-deg end-band masses, logZ_se < 0.5, and no stratum with mass > 0.05 dominated by a single replica
    (n_eff_replicas >= 1.5). `pooled_resting_point_converged` drops the mode and family conditions."""
    n = int(pooled.get('n', 0)); pr = pooled.get('predicted_tv_repeat', {})
    lse = pooled.get('logZ_se', float('nan')); ne = pooled.get('min_n_eff_replicas', float('nan'))
    base = n >= min_replicas and lse == lse and lse < 0.5 and not (ne == ne and ne < 1.5)
    band = pr.get('end_band_mass', float('inf')) < tv_max
    struct = pr.get('family_mass', float('inf')) < tv_max and pr.get('strata', 0.0) < tv_max
    return {'pooled_converged': bool(base and band and struct), 'pooled_resting_point_converged': bool(base and band),
            'criteria': f'n >= {min_replicas}; logZ_se < 0.5; n_eff_replicas >= 1.5 in strata with mass > 0.05; '
                        f'predicted TV to an independent repeat < {tv_max} (end bands; + modes and families for pooled_converged)'}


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
