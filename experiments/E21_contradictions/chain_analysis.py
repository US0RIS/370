"""Within-structure posterior summaries from the adaptive-Metropolis chain samples stored by pmc.py run2.

Why: the pooled IS weights (posterior_analysis.py) have ESS ~10, so the IS family masses are not estimable. The AM chains
(second half, thinned) are draws from the preset-B posterior of one (structure, EOF family). This script re-evaluates a
thinned set of them and reports within-structure fractions (VIIRS hit responsibility, end in searched area, glide),
end-latitude / FL / PDA / FOB quantiles, then mixes structures with weights from the IS evidences (per-seed logZ spread
is reported, because it dominates the uncertainty of the mix).
Variants by self-normalised re-weighting of the chain draws within each set (ESS reported): coverage strict (all
layers, POD*C>0.5 excluded), VIIRS certainly MH370 (p0=0), no fuel/log-on group.

usage: python chain_analysis.py [thin]     -> chain_posterior.json
"""
import glob, json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
import pmc
from mh370engine.obs.coverage import LAYERS

COV = {'COV-P2': 'p2', 'COV-BF14': 'bf14', 'COV-OI18': 'oi18', 'COV-OI25': 'oi25', 'COV-OI26': 'oi26'}
FAM_PRIOR = {0: 0.9, 1: 0.1}
CACHE = os.path.join(pmc.PDIR, 'chain_eval')
os.makedirs(CACHE, exist_ok=True)


def evaluate(f, thin):
    z = np.load(f, allow_pickle=True)
    s, fam, seed = str(z['struct']), int(z['fam']), int(z['seed'])
    out = os.path.join(CACHE, os.path.basename(f).replace('is_', 'ch_'))
    if os.path.exists(out):
        d = dict(np.load(out, allow_pickle=True))
        if int(d['thin']) == thin:
            d['struct'] = str(d['struct']); d['fam'] = int(d['fam']); d['seed'] = int(d['seed'])
            d['logZ'] = float(d['logZ']); return d
    pb = pmc.problem(fam)
    st = [x for x in L.structures('base') + L.structures('late') if x[0] == s][0]
    codec = L.make_codec(pb, st)
    X = z['chain_samples'][::thin]
    parts = [pmc.target(pb, codec, X[i:i + 800], fam) for i in range(0, len(X), 800)]
    c = {k: np.concatenate([p[2][k] for p in parts]) for k in parts[0][2]}
    d = {**c, 'X': X, 'names': z['names'], 'struct': s, 'fam': fam, 'seed': seed, 'logZ': float(z['logZ']),
         'ess_is': float(z['ess']), 'thin': thin}
    np.savez_compressed(out, **d)
    return d


def col(d, n):
    names = list(map(str, d['names']))
    return d['X'][:, names.index(n)] if n in names else np.full(len(d['X']), np.nan)


def feats(d):
    lh = math.log(0.5) + d['viirs_log_hit']; lb = math.log(0.5) + d['viirs_log_bg']
    n = len(d['X']); inside = np.zeros(n, bool); inside_strict = np.zeros(n, bool); pmiss = np.ones(n)
    for k, lay in COV.items():
        C = d['cov_C_' + k]; pod = LAYERS[lay]['pod']
        inside |= pod * C > 0.5; inside_strict |= C > 0.5; pmiss *= 1 - pod * C
    return {'r_hit': np.exp(lh - np.logaddexp(lh, lb)), 'inside': inside, 'inside_strict': inside_strict, 'pmiss': pmiss,
            'end_lat': d['end_lat'], 'end_lon': d['end_lon'], 'fl': d['alt_1941'] / 30.48, 'pda': col(d, 'n.pda'),
            'fob': col(d, 's.fuel'), 'post_mefe_km': d['post_mefe_km'], 'viirs_miss_km': d['viirs_miss_km'],
            'valid': d['valid']}


def dlog_variant(d, F, v):
    """log of (variant likelihood / B likelihood) per draw."""
    mix = np.logaddexp(math.log(0.5) + d['viirs_log_hit'], math.log(0.5) + d['viirs_log_bg'])
    covll = sum(d['cov_ll_' + k] for k in COV)
    if v == 'coverage_strict_all': return np.where(F['inside'], -np.inf, 0.0) - covll
    if v == 'coverage_strict_pod1': return np.where(F['inside_strict'], -np.inf, 0.0) - covll
    if v == 'viirs_certain_p0_0': return d['viirs_log_hit'] - mix
    if v == 'minus_viirs': return -mix
    if v == 'minus_fuel_logon': return -d['ll_logon']
    if v == 'minus_coverage': return -covll
    return np.zeros(len(d['X']))


def wq(x, w, q):
    ok = np.isfinite(x) & (w > 0)
    x, w = x[ok], w[ok]
    if len(x) == 0: return [None] * len(q)
    o = np.argsort(x); c = np.cumsum(w[o]); c /= c[-1]
    return [float(np.interp(qq, c, x[o])) for qq in q]


def summarise(sets, v):
    rows, W, Fs = [], [], []
    keys = sorted({(d['struct'], d['fam']) for d in sets})
    nstruct = {f: len({s for s, ff in keys if ff == f}) for f in (0, 1)}
    for (s, f) in keys:
        ds = [d for d in sets if d['struct'] == s and d['fam'] == f]
        lZs = []
        for d in ds:
            F = feats(d); dl = dlog_variant(d, F, v); dl = np.where(F['valid'], dl, -np.inf)
            m = np.max(dl[np.isfinite(dl)]) if np.any(np.isfinite(dl)) else -np.inf
            w = np.exp(dl - m) if np.isfinite(m) else np.zeros(len(dl))
            shift = (m + math.log(max(w.mean(), 1e-300))) if np.isfinite(m) else -np.inf
            lZs.append(float(d['logZ']) + shift)
            ess = float(w.sum() ** 2 / max((w ** 2).sum(), 1e-300))
            r = {'struct': s, 'fam': f, 'seed': int(d['seed']), 'logZ_B': float(d['logZ']), 'logZ_variant': lZs[-1],
                 'ess_within': ess, 'n': len(w)}
            if w.sum() > 0:
                wn = w / w.sum()
                r.update({'P_viirs_hit': float(np.sum(wn * F['r_hit'])), 'P_inside': float(np.sum(wn * F['inside'])),
                          'P_inside_pod1': float(np.sum(wn * F['inside_strict'])),
                          'end_lat_q': wq(F['end_lat'], wn, [0.05, 0.5, 0.95]), 'FL_q': wq(F['fl'], wn, [0.05, 0.5, 0.95]),
                          'pda_q': wq(F['pda'], wn, [0.05, 0.5, 0.95]), 'fob_q': wq(F['fob'], wn, [0.05, 0.5, 0.95]),
                          'viirs_miss_km_q': wq(F['viirs_miss_km'], wn, [0.05, 0.5, 0.95]),
                          'post_mefe_km_q': wq(F['post_mefe_km'], wn, [0.05, 0.5, 0.95])})
                W.append((s, f, int(d['seed']), wn)); Fs.append(F)
            rows.append(r)
    # mixture over (struct, fam): evidence = log-mean-exp of per-seed logZ; prior famprior/nstruct
    lz = {}
    for r in rows: lz.setdefault((r['struct'], r['fam']), []).append(r['logZ_variant'])
    post = {}
    for (s, f), l in lz.items():
        l = np.array(l); lme = float(np.logaddexp.reduce(l) - math.log(len(l))) if np.any(np.isfinite(l)) else -np.inf
        post[(s, f)] = (lme + math.log(FAM_PRIOR[f] / nstruct[f]), float(np.nanmin(l)), float(np.nanmax(l)))
    lw = np.array([p[0] for p in post.values()]); mass = np.exp(lw - np.max(lw)); mass /= mass.sum()
    mass = dict(zip(post.keys(), mass))
    # pooled features with weights mass(struct,fam) / nseeds * within-weights
    agg_w, agg = [], {k: [] for k in Fs[0]} if Fs else {}
    for (s, f, sd, wn), F in zip(W, Fs):
        nse = sum(1 for x in W if x[0] == s and x[1] == f)
        agg_w.append(mass[(s, f)] / nse * wn)
        for k in agg: agg[k].append(F[k])
    out = {'variant': v, 'per_set': rows,
           'struct_fam_mass': {f'{s}|f{f}': float(m) for (s, f), m in mass.items()},
           'logZ_seed_range': {f'{s}|f{f}': [p[1], p[2]] for (s, f), p in post.items()}}
    if agg_w:
        w = np.concatenate(agg_w); F = {k: np.concatenate(x) for k, x in agg.items()}
        glide = np.concatenate([np.full(len(x[3]), x[1] == 1) for x in W])
        hit = F['r_hit']
        fam = {}
        for vn, vw in (('viirs_hit', hit), ('viirs_unrelated', 1 - hit)):
            for cn, cm in (('in_searched_area(sonar_miss)', F['inside']), ('outside_by_glide', ~F['inside'] & glide),
                           ('outside_unpiloted', ~F['inside'] & ~glide)):
                fam[f'{vn}|{cn}'] = float(np.sum(w * vw * cm))
        out.update({'P_viirs_hit': float(np.sum(w * hit)), 'P_inside': float(np.sum(w * F['inside'])),
                    'P_glide': float(np.sum(w * glide)), 'resolution_families': fam,
                    'end_lat_q': wq(F['end_lat'], w, [0.025, 0.16, 0.5, 0.84, 0.975]),
                    'end_lon_q': wq(F['end_lon'], w, [0.025, 0.5, 0.975]),
                    'FL_q': wq(F['fl'], w, [0.025, 0.5, 0.975]), 'pda_q': wq(F['pda'], w, [0.025, 0.5, 0.975]),
                    'fob_q': wq(F['fob'], w, [0.025, 0.5, 0.975]),
                    'mean_P_not_detected_if_inside': float(np.sum(w * F['pmiss'] * F['inside']) / max(np.sum(w * F['inside']), 1e-300))})
    return out


VARIANTS = ['B_baseline', 'coverage_strict_all', 'coverage_strict_pod1', 'viirs_certain_p0_0', 'minus_viirs',
            'minus_fuel_logon', 'minus_coverage']


def main():
    thin = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    files = sorted(glob.glob(os.path.join(pmc.PDIR, 'is_*.npz')))
    sets = [evaluate(f, thin) for f in files]
    res = {'thin': thin, 'files': [os.path.basename(f) for f in files], 'variants': {}}
    for v in VARIANTS:
        r = summarise(sets, v); res['variants'][v] = r
        top = sorted(r['struct_fam_mass'].items(), key=lambda x: -x[1])[:4]
        print(f"{v:22s} P(hit)={r.get('P_viirs_hit', float('nan')):.3f} P(in)={r.get('P_inside', float('nan')):.3f} "
              f"P(glide)={r.get('P_glide', float('nan')):.3f} lat={['%.2f' % x for x in r.get('end_lat_q', [])]} "
              f"FL={['%.0f' % x for x in r.get('FL_q', [])]} PDA={['%.4f' % x for x in r.get('pda_q', [])]} "
              f"top={[(k, round(m, 3)) for k, m in top]}")
        if v == 'B_baseline':
            for row in r['per_set']:
                print('   ', row['struct'], 'f%d s%d' % (row['fam'], row['seed']), 'logZ %.2f' % row['logZ_B'],
                      'hit %.3f in %.3f lat %s FL %s pda %s fob %s' % (row.get('P_viirs_hit', np.nan), row.get('P_inside', np.nan),
                      ['%.2f' % x for x in row.get('end_lat_q', [])], ['%.0f' % x for x in row.get('FL_q', [])],
                      ['%.4f' % x for x in row.get('pda_q', [])], ['%.0f' % x for x in row.get('fob_q', [])]))
    L.jdump(res, os.path.join(L.OUT, 'chain_posterior.json'))


if __name__ == '__main__':
    main()
