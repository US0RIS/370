"""Pooling independent SMC replicas into one estimate, with Monte Carlo standard errors (stratified combiner).

Every replica r is an independent SMC run on the same problem. With `stratify: lat_mode` it returns, per stratum m
(the leg0 autopilot mode), an evidence estimate Z_{m,r} (unbiased) and a weighted particle population for the
stratum's posterior pi_m. Without strata the whole run is one stratum.

Pooled estimator (unbiased in the evidence, consistent for every posterior expectation):

    Z_m      = (1/R) sum_r Z_{m,r}                         (per-stratum evidence: mean over replicas)
    pi_m(h)  = sum_r Z_{m,r} pi_{m,r}(h) / sum_r Z_{m,r}    (replica r's stratum posterior weighted by its evidence)
    P(m)     = Z_m / sum_k Z_k                             (mode weight: an evidence ratio, not a resampling outcome)
    pi(h)    = sum_m P(m) pi_m(h)

which is the same as pooling every particle of every replica with its unnormalised weight Z_{m,r} W_{m,r,i}
(Z_r pi_r(h) is unbiased for Z pi(h) for each independent SMC run, so the average over replicas is too). Weighting by
the evidence is what makes this correct: averaging the replicas' normalised posteriors with equal weights would not
be. A replica that under-explored a basin carries a smaller Z_{m,r} and therefore less weight in that stratum.

Standard errors: delete-one-replica jackknife over the R independent replicas (valid for the ratio estimators above
and for quantiles; needs R >= 2, reliable from R >= 4). `n_eff_replicas` = (sum_r Z_{m,r})^2 / sum_r Z_{m,r}^2 per
stratum: close to 1 means one replica dominates that stratum (the estimate is then heavy-tailed and its standard
error unreliable). `predicted_tv_repeat` = sum_k se_k / sqrt(pi) is the expected total-variation distance between this
pooled estimate and an independent repeat of it with the same number of replicas (E|X - Y| = 2 se / sqrt(pi) for two
independent normal estimates), the quantity the replica-agreement thresholds (TV < 0.2) are about.
"""
from __future__ import annotations
import math
import numpy as np

QUANTILES = (0.025, 0.16, 0.5, 0.84, 0.975)


def _lse(a):
    a = np.asarray(a, float)
    m = np.max(a) if a.size and np.any(np.isfinite(a)) else -np.inf
    return float(m + math.log(np.sum(np.exp(a - m)))) if np.isfinite(m) else -np.inf


def _wquant(x, w, qs):
    x = np.asarray(x, float); w = np.asarray(w, float)
    ok = np.isfinite(x) & (w > 0)
    if not ok.any(): return [float('nan')] * len(qs)
    x, w = x[ok], w[ok]
    o = np.argsort(x); x, w = x[o], w[o]
    c = (np.cumsum(w) - 0.5 * w) / w.sum()
    return [float(np.interp(q, c, x)) for q in qs]


def _xw(e):
    """A sample is either a list of equally weighted values or a pair (values, weights)."""
    if isinstance(e, (tuple, list)) and len(e) == 2 and (e[1] is None or np.ndim(e[1]) == 1) and np.ndim(e[0]) == 1:
        x = np.asarray(e[0], float)
        return x, (np.ones(len(x)) if e[1] is None else np.asarray(e[1], float))
    x = np.asarray(e, float)
    return x, np.ones(len(x))


def _replica_strata(rep: dict) -> dict:
    """Normalise one replica summary to {stratum: {'logZ', 'dists': {name: {key: p}}, 'x': {name: (values, weights)}}}."""
    if rep.get('strata_detail'):
        return rep['strata_detail']
    # unstratified replica: one stratum carrying the whole posterior
    one = {'logZ': rep['logZ'], 'dists': {}, 'x': {}}
    for k in ('end_band_mass', 'family_mass'):
        if rep.get(k): one['dists'][k] = rep[k]
    if rep.get('end_lat_sample') is not None:
        one['x']['end_lat'] = (rep['end_lat_sample'], rep.get('end_lat_sample_w'))
    if rep.get('final_structural_mass') and 'family_mass' not in one['dists']:
        one['dists']['family_mass'] = rep['final_structural_mass']
    return {'all': one}


def _estimate(reps: list[dict], idx) -> dict:
    """Pooled estimates from the replicas idx (list of indices into reps, already normalised by _replica_strata)."""
    strata = sorted({m for i in idx for m in reps[i]})
    lz = {m: np.array([reps[i][m]['logZ'] if m in reps[i] else -np.inf for i in idx], float) for m in strata}
    lZm = {m: _lse(lz[m]) - math.log(len(idx)) for m in strata}
    lZ = _lse(list(lZm.values()))
    P = {m: (math.exp(lZm[m] - lZ) if np.isfinite(lZm[m]) else 0.0) for m in strata}
    out = {'logZ': lZ, 'strata_logZ': lZm, 'strata_mass': P, 'dists': {}, 'quantiles': {}}
    # replica weights inside each stratum: Z_{m,r} / sum_r Z_{m,r}
    rw = {}
    for m in strata:
        a = lz[m]; s = _lse(a)
        rw[m] = np.exp(a - s) if np.isfinite(s) else np.zeros(len(a))
    names = sorted({n for i in idx for m in reps[i] for n in reps[i][m].get('dists', {})})
    for n in names:
        acc = {}
        for m in strata:
            for j, i in enumerate(idx):
                d = reps[i].get(m, {}).get('dists', {}).get(n)
                if not d or rw[m][j] == 0: continue
                tot = sum(d.values()) or 1.0
                for k, v in d.items():
                    acc[k] = acc.get(k, 0.0) + P[m] * rw[m][j] * v / tot
        out['dists'][n] = acc
    xn = sorted({n for i in idx for m in reps[i] for n in reps[i][m].get('x', {})})
    for n in xn:
        xs, ws = [], []
        for m in strata:
            for j, i in enumerate(idx):
                e = reps[i].get(m, {}).get('x', {}).get(n)
                if e is None or rw[m][j] == 0: continue
                x, w = _xw(e)
                if not len(x) or not w.sum() > 0: continue
                xs.append(x); ws.append(P[m] * rw[m][j] * w / w.sum())
        out['quantiles'][n] = _wquant(np.concatenate(xs), np.concatenate(ws), QUANTILES) if xs else [float('nan')] * len(QUANTILES)
    return out


def _jack(full, loo, R):
    """Delete-one jackknife standard error for a scalar."""
    v = np.array(loo, float)
    if R < 2 or not np.all(np.isfinite(v)): return float('nan')
    return float(math.sqrt((R - 1) / R * np.sum((v - v.mean()) ** 2)))


def pool_replicas(replicas: list[dict]) -> dict:
    """replicas: list of replica summaries. Each has 'logZ' and either 'strata_detail'
    {stratum: {'logZ': float, 'dists': {'end_band_mass': {...}, 'family_mass': {...}}, 'x': {'end_lat': (values, weights)}}}
    (stratified runs; dists normalised within the stratum) or the unstratified keys 'end_band_mass', 'family_mass',
    'end_lat_sample' (+ 'end_lat_sample_w'). Returns pooled estimates with jackknife standard errors."""
    reps = [_replica_strata(r) for r in replicas]
    R = len(reps)
    if R == 0: return {'n': 0}
    full = _estimate(reps, list(range(R)))
    loo = [_estimate(reps, [j for j in range(R) if j != i]) for i in range(R)] if R >= 2 else []
    out = {'n': R, 'logZ': full['logZ'], 'logZ_se': _jack(full['logZ'], [l['logZ'] for l in loo], R),
           'method': 'stratified pooling: Z_m = mean_r Z_{m,r}; within-stratum posterior weighted by Z_{m,r}; '
                     'delete-one-replica jackknife standard errors'}
    st = {}
    for m in full['strata_logZ']:
        lz = [r[m]['logZ'] if m in r else -np.inf for r in reps]
        a = np.array(lz, float); s = _lse(a)
        w = np.exp(a - s) if np.isfinite(s) else np.zeros(R)
        st[m] = {'mass': full['strata_mass'][m], 'mass_se': _jack(None, [l['strata_mass'].get(m, 0.0) for l in loo], R),
                 'logZ': full['strata_logZ'][m], 'logZ_se': _jack(None, [l['strata_logZ'].get(m, -np.inf) for l in loo], R),
                 'logZ_replicas': [float(x) for x in a], 'n_eff_replicas': float(1.0 / np.sum(w * w)) if w.sum() > 0 else 0.0}
    out['strata'] = st
    for n, d in full['dists'].items():
        keys = sorted(d, key=lambda k: -d[k])
        out[n] = {k: {'mass': d[k], 'se': _jack(None, [l['dists'].get(n, {}).get(k, 0.0) for l in loo], R)} for k in keys}
    for n, q in full['quantiles'].items():
        out[n + '_quantiles'] = {'q': list(QUANTILES), 'value': q,
                                 'se': [_jack(None, [l['quantiles'].get(n, [np.nan] * len(QUANTILES))[k] for l in loo], R) for k in range(len(q))]}
    pred = {}
    if len(st) > 1: pred['strata'] = sum(v['mass_se'] for v in st.values()) / math.sqrt(math.pi)
    for n in full['dists']:
        pred[n] = sum(v['se'] for v in out[n].values()) / math.sqrt(math.pi)
    out['predicted_tv_repeat'] = {k: float(v) for k, v in pred.items()}
    out['min_n_eff_replicas'] = float(min((v['n_eff_replicas'] for m, v in st.items() if v['mass'] > 0.05), default=float('nan')))
    return out
