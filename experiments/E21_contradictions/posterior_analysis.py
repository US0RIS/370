"""Posterior masses of the resolution families, and assumption on/off variants, from the MCMC-informed IS samples
(pmc.py run2 -> data/cache/e21/pmc/is_*.npz). Variants are importance re-weightings of the same samples; the
effective sample size of every variant is reported and variants with ESS < 50 are flagged as not estimable here.

Structure prior: equal over the structures present; EOF family prior 0.9 (uncontrolled) / 0.1 (piloted glide).
Seeds of the same (structure, family) are pooled (each is an independent unbiased IS estimator).
Output: posterior.json, printed tables.
"""
import glob, json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
from mh370engine.obs.coverage import LAYERS

COV = {'COV-P2': 'p2', 'COV-BF14': 'bf14', 'COV-OI18': 'oi18', 'COV-OI25': 'oi25', 'COV-OI26': 'oi26'}
FAM_PRIOR = {0: 0.9, 1: 0.1}


def lognorm(x, mu, sd): return -0.5 * ((x - mu) / sd) ** 2 - math.log(sd) - 0.5 * math.log(2 * math.pi)


def load(pattern='is_*.npz', structs=None):
    S = []
    for f in sorted(glob.glob(os.path.join(L.CACHE, 'pmc', pattern))):
        z = dict(np.load(f, allow_pickle=True))
        z['file'] = os.path.basename(f)
        z['struct'] = str(z['struct']); z['fam'] = int(z['fam']); z['seed'] = int(z['seed'])
        if structs and z['struct'] not in structs: continue
        S.append(z)
    return S


def col(z, name):
    names = list(map(str, z['names']))
    return z['X'][:, names.index(name)] if name in names else None


def ll_parts(z, p0=0.5, strict=False, groups=('radar', 'bto', 'bfo', 'logon', 'viirs', 'coverage')):
    tot = np.zeros(len(z['logw']))
    for g in ('radar', 'bto', 'bfo', 'logon'):
        if g in groups: tot += z['ll_' + g]
    if 'viirs' in groups:
        if p0 <= 0: tot += z['viirs_log_hit']
        else: tot += np.logaddexp(math.log(1 - p0) + z['viirs_log_hit'], math.log(p0) + z['viirs_log_bg'])
    if 'coverage' in groups:
        if strict:
            inside = np.zeros(len(tot), bool)
            for k in COV: inside |= z['cov_C_' + k] > 0.5
            tot += np.where(inside, -np.inf, 0.0)
        else:
            for k in COV: tot += z['cov_ll_' + k]
    return np.where(z['valid'], tot, -np.inf)


def ll_base(z): return ll_parts(z)


VARIANTS = {
    'B_baseline': dict(),
    'minus_radar': dict(groups=('bto', 'bfo', 'logon', 'viirs', 'coverage')),
    'minus_bto': dict(groups=('radar', 'bfo', 'logon', 'viirs', 'coverage')),
    'minus_bfo': dict(groups=('radar', 'bto', 'logon', 'viirs', 'coverage')),
    'minus_fuel_logon': dict(groups=('radar', 'bto', 'bfo', 'viirs', 'coverage')),
    'minus_viirs': dict(groups=('radar', 'bto', 'bfo', 'logon', 'coverage')),
    'minus_coverage': dict(groups=('radar', 'bto', 'bfo', 'logon', 'viirs')),
    'viirs_is_mh370_p0_0': dict(p0=0.0),
    'viirs_p0_0.9': dict(p0=0.9),
    'coverage_strict_all': dict(strict=True),
    'fuel_model_nearly_fixed': dict(extra='fuelfixed'),
    'fob_fixed': dict(extra='fobfixed'),
    'no_glide': dict(fam=0),
    'glide_prior_0.5': dict(famprior={0: 0.5, 1: 0.5}),
}


def extra_logw(z, extra):
    if extra == 'fuelfixed':
        pda, kT = col(z, 'n.pda'), col(z, 'n.kT')
        from mh370engine.solver import dists as D
        tp = D.make({'dist': 'truncnormal', 'mu': 0.015, 'sd': 0.010, 'lo': -0.03, 'hi': 0.06})
        tk = D.make({'dist': 'truncnormal', 'mu': 0.03, 'sd': 0.010, 'lo': 0.0, 'hi': 0.06})
        return lognorm(pda, 0.015, 0.002) - tp.logpdf(pda) + lognorm(kT, 0.03, 0.002) - tk.logpdf(kT)
    if extra == 'fobfixed':
        f = col(z, 's.fuel')
        return lognorm(f, 34212.2, 50.0) - lognorm(f, 34212.2, 350.0)
    return 0.0


def wquant(x, w, q):
    o = np.argsort(x); c = np.cumsum(w[o]); c /= c[-1]
    return [float(np.interp(qq, c, x[o])) for qq in q]


def features(z):
    p0 = 0.5
    lh = math.log(1 - p0) + z['viirs_log_hit']; lb = math.log(p0) + z['viirs_log_bg']
    r_hit = np.exp(lh - np.logaddexp(lh, lb))
    inside = np.zeros(len(z['logw']), bool); pmiss = np.ones(len(z['logw']))
    for k, lay in COV.items():
        C = z['cov_C_' + k]; pod = LAYERS[lay]['pod']
        inside |= (pod * C) > 0.5
        pmiss *= 1 - pod * C
    return {'r_hit': r_hit, 'inside': inside, 'pmiss': pmiss, 'pda': col(z, 'n.pda'), 'kT': col(z, 'n.kT'),
            'fob': col(z, 's.fuel'), 'end_lat': z['end_lat'], 'end_lon': z['end_lon'], 'fl1941': z['alt_1941'] / 30.48,
            'post_mefe_km': z['post_mefe_km'], 'mefe': z['mefe'], 'viirs_miss_km': z['viirs_miss_km']}


def analyse(S, name, spec):
    fam_prior = spec.get('famprior', FAM_PRIOR)
    structs = sorted({z['struct'] for z in S})
    keys = sorted({(z['struct'], z['fam']) for z in S})
    W, F, logZs, ess_all = [], [], {}, []
    for (s, f) in keys:
        if 'fam' in spec and f != spec['fam']: continue
        zs = [z for z in S if z['struct'] == s and z['fam'] == f]
        lw_list = []
        for z in zs:
            lw = z['logw'] - ll_base(z) + ll_parts(z, spec.get('p0', 0.5), spec.get('strict', False),
                                                  spec.get('groups', ('radar', 'bto', 'bfo', 'logon', 'viirs', 'coverage')))
            lw = lw + (extra_logw(z, spec['extra']) if 'extra' in spec else 0.0)
            lw = np.where(np.isfinite(lw), lw, -np.inf)
            lw_list.append(lw - math.log(len(lw)) - math.log(len(zs)))     # pooled estimator over seeds
        lw = np.concatenate(lw_list)
        logZ = float(np.logaddexp.reduce(lw))
        logZs[f'{s}|f{f}'] = {'logZ': logZ, 'per_seed': [float(np.logaddexp.reduce(x) + math.log(len(zs))) for x in lw_list]}
        prior = math.log(fam_prior[f] / len(structs))
        W.append(lw + prior)
        fz = [features(z) for z in zs]
        F.append({k: np.concatenate([q[k] for q in fz]) for k in fz[0]} | {'fam': np.full(len(lw), f),
                                                                           'struct': np.array([s] * len(lw))})
    lw = np.concatenate(W); Fz = {k: np.concatenate([q[k] for q in F]) for k in F[0]}
    w = np.exp(lw - np.max(lw)); w /= w.sum()
    ess = float(1.0 / np.sum(w ** 2))
    glide = Fz['fam'] == 1
    res = {'variant': name, 'ess': ess, 'estimable': ess >= 50, 'logZ_total': float(np.logaddexp.reduce(lw)), 'logZ_by_struct_fam': logZs,
           'struct_mass': {s: float(w[Fz['struct'] == s].sum()) for s in structs},
           'P_viirs_hit': float(np.sum(w * Fz['r_hit'])),
           'P_inside_searched (needs sonar miss)': float(w[Fz['inside']].sum()),
           'P_outside_by_glide': float(w[~Fz['inside'] & glide].sum()),
           'P_outside_unpiloted': float(w[~Fz['inside'] & ~glide].sum()),
           'P_glide': float(w[glide].sum()),
           'families': {}, 'end_lat_q': wquant(Fz['end_lat'], w, [0.025, 0.16, 0.5, 0.84, 0.975]),
           'end_lon_q': wquant(Fz['end_lon'], w, [0.025, 0.5, 0.975]),
           'FL1941_q': wquant(Fz['fl1941'], w, [0.025, 0.5, 0.975]),
           'pda_mean': float(np.sum(w * Fz['pda'])), 'pda_q': wquant(Fz['pda'], w, [0.025, 0.5, 0.975]),
           'kT_mean': float(np.sum(w * Fz['kT'])), 'fob_mean': float(np.sum(w * Fz['fob'])),
           'fob_q': wquant(Fz['fob'], w, [0.025, 0.5, 0.975]),
           'mefe_q': [L.hms(x) for x in wquant(np.nan_to_num(Fz['mefe'], nan=1e9), w, [0.025, 0.5, 0.975])]}
    # resolution families: VIIRS hit/unrelated x end in searched area (sonar miss) / glide out / unpiloted out
    hit = Fz['r_hit']
    for vn, vw in (('viirs_hit', hit), ('viirs_unrelated', 1 - hit)):
        for cn, cm in (('in_searched_area', Fz['inside']), ('outside_glide', ~Fz['inside'] & glide),
                       ('outside_unpiloted', ~Fz['inside'] & ~glide)):
            ww = w * vw * cm
            m = float(ww.sum())
            d = {'mass': m}
            if m > 1e-6:
                d['pda_mean'] = float(np.sum(ww * Fz['pda']) / m); d['fob_mean'] = float(np.sum(ww * Fz['fob']) / m)
                d['end_lat_median'] = wquant(Fz['end_lat'], ww, [0.5])[0]
                d['mean_P_not_detected_given_inside'] = float(np.sum(ww * Fz['pmiss']) / m)
                d['post_mefe_km_median'] = wquant(Fz['post_mefe_km'], ww, [0.5])[0]
            res['families'][f'{vn}|{cn}'] = d
    return res


def main():
    S = load()
    print('IS sample sets:', [(z['file'], round(float(z['logZ']), 2), round(float(z['ess']), 1)) for z in S])
    out = {'sets': [{'file': z['file'], 'struct': z['struct'], 'fam': z['fam'], 'seed': z['seed'], 'logZ': float(z['logZ']),
                     'ess': float(z['ess']), 'n': int(len(z['logw']))} for z in S], 'variants': {}}
    # seed agreement: analyse each seed separately for the baseline
    for sd in sorted({z['seed'] for z in S}):
        r = analyse([z for z in S if z['seed'] == sd], f'B_baseline_seed{sd}', {})
        out['variants'][f'B_baseline_seed{sd}'] = r
    for name, spec in VARIANTS.items():
        out['variants'][name] = analyse(S, name, spec)
    for name, r in out['variants'].items():
        print(f"{name:28s} ESS={r['ess']:7.1f} {'' if r['estimable'] else '(NOT ESTIMABLE)'} P(hit)={r['P_viirs_hit']:.3f} "
              f"P(in)={r['P_inside_searched (needs sonar miss)']:.3f} P(glide out)={r['P_outside_by_glide']:.3f} "
              f"P(out unpiloted)={r['P_outside_unpiloted']:.3f} lat50={r['end_lat_q'][2]:.2f} [{r['end_lat_q'][0]:.2f},{r['end_lat_q'][4]:.2f}] "
              f"FL={r['FL1941_q'][1]:.0f} [{r['FL1941_q'][0]:.0f},{r['FL1941_q'][2]:.0f}] PDA={r['pda_mean']*100:.2f}% FOB={r['fob_mean']:.0f} "
              f"structs={ {k: round(v, 2) for k, v in r['struct_mass'].items()} }")
    L.jdump(out, os.path.join(L.OUT, 'posterior.json'))


if __name__ == '__main__':
    main()
