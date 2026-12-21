"""E21 structured population Monte Carlo (adaptive importance sampling) under a preset-B-style likelihood.

Why: the engine's own SMC (configs/experiments/contradictions/E21_B_relaxed.yaml, 600 particles x 2 replicas) did not
converge (the two replicas collapsed onto different single families, CMT ~35S vs CMH ~30.6S), so its family masses
cannot be quoted. Here the posterior is computed in a SMALLER, explicit model class with the engine's own likelihoods:

  model class : one leg program per structure s in {LNAV, CTT} x {MACH, LRC}: start state (radar prior), initial leg
                (track 260-340, speed, altitude target + vertical speed), ONE course change before 19:41 (turn south),
                constant mode/speed/FL afterwards; optional 'late' structure adds one course change after 19:41.
  nuisances   : bfo_bias N(0,2) Hz, PDA ~ TN(1.5%, 1%) on [-3%, 6%], kT ~ TN(0.03, 0.01) on [0, 0.06], FOB N(34212, 350),
                EOF family 0 (uncontrolled) prior 0.9 / family 1 (piloted glide, dpsi N(0,30), 220-270 KCAS, L/D TN(17,1))
                prior 0.1 (E10 BASE).
  prior       : the engine space dists for every coordinate (codec box = their support/4-sigma box; turn time uniform
                18:22-19:41, new track uniform 0-360); structures equally likely a priori.
  likelihood  : engine observation models in PROB mode: radar, 14 BTO, 10 BFO, log-on (fuel exhaustion 100-240 s
                before 00:19:29), VIIRS mixture components (log_hit, log_bg), coverage per layer log(1 - POD*C).
                Per-sample components are stored, so variants (drop a group, VIIRS p0, strict coverage) are importance
                re-weightings of the same samples; ESS is reported per variant and a variant is flagged when ESS < 50.

PMC: Gaussian-mixture proposal in the normalised box, K components started at E21 pool witnesses (SATCOM(+VIIRS)
feasible programs) with sd 0.02, plus a 5% defensive component (sd 0.15 around the same centres); each iteration draws
N samples, weights w = prior * L / q, refits the mixture by one weighted EM step (sd floor 0.004). The final estimate
pools iterations >= 2 (each batch is an unbiased IS estimator of the same target).

  python pmc.py <structure> <eof_family 0|1> <seed> [N] [iters]   -> data/cache/e21/pmc/<struct>_<fam>_<seed>.npz
"""
import json, math, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
from mh370engine.solver import feasibility as F
from mh370engine.solver.problem import zscore
from run_tests import load_pool

PDIR = os.path.join(L.CACHE, 'pmc'); os.makedirs(PDIR, exist_ok=True)
GROUPS_B = {'radar': 'prob', 'bto': 'prob', 'bfo': 'prob', 'logon': 'prob', 'viirs': 'prob', 'cov_all': 'prob'}
NUIS = {'pda': {'dist': 'truncnormal', 'mu': 0.015, 'sd': 0.010, 'lo': -0.03, 'hi': 0.06},
        'kT': {'dist': 'truncnormal', 'mu': 0.03, 'sd': 0.010, 'lo': 0.0, 'hi': 0.06}}
GLIDE = {'eof_family': {'dist': 'bernoulli', 'p': 1.0},
         'eof_glide_kcas': {'dist': 'uniform', 'lo': 220.0, 'hi': 270.0},
         'eof_glide_dpsi': {'dist': 'truncnormal', 'mu': 0.0, 'sd': 30.0, 'lo': -120.0, 'hi': 120.0},
         'eof_ld': {'dist': 'truncnormal', 'mu': 17.0, 'sd': 1.0, 'lo': 15.0, 'hi': 19.0}}
COV = ['COV-P2', 'COV-BF14', 'COV-OI18', 'COV-OI25', 'COV-OI26']


def problem(fam):
    nu = dict(NUIS)
    nu.update(GLIDE if fam == 1 else {'eof_family': {'dist': 'bernoulli', 'p': 0.0}})
    return L.make_problem(GROUPS_B, nuisance=nu)


def dist_of(pb, codec, name):
    sp = pb.space
    if name.startswith('s.'): return sp.start[name[2:]]
    if name == 'l.lat_param': return sp.l0lp()
    if name == 'l.spd_param': return sp.speed_ranges[codec.st.spd_mode]
    if name == 'l.alt_tgt': return sp.alt
    if name == 'l.vs': return sp.vs
    if name.startswith('n.'): return sp.nuisance[name[2:]]
    return None


def log_prior(pb, codec, X):
    lp = np.zeros(len(X))
    for j, n in enumerate(codec.names):
        lo, hi = codec.lo[j], codec.hi[j]
        inb = (X[:, j] >= lo) & (X[:, j] <= hi)
        d = dist_of(pb, codec, n)
        if d is None:                                   # event tau / val: uniform on the codec box
            lp += np.where(inb, -math.log(max(hi - lo, 1e-12)), -np.inf)
        else:
            v = np.asarray(d.logpdf(X[:, j]), float)
            lp += np.where(inb, v, -np.inf)
    return lp


def components(pb, prog):
    skipped = {i for i, _ in pb.skipped}
    ids = [o.id for o in pb.obs.values() if o.id not in skipped and o.id != 'LOGON-182527' and
           (o.mode.value if hasattr(o.mode, 'value') else o.mode) in ('hard', 'prob')]
    r = pb.evaluate(prog, pb.space.T, ids, want_hist=True, want_diag=True, mode_override=L.ConstraintMode.PROB)
    h = r.hist; n = prog.n
    out = {'valid': r.valid.astype(bool)}
    g = {'radar': np.zeros(n), 'bto': np.zeros(n), 'bfo': np.zeros(n), 'logon': np.zeros(n)}
    for i in ids:
        o = pb.obs[i]
        if o.kind == 'bto': g['bto'] += r.ll[i]
        elif o.kind == 'bfo': g['bfo'] += r.ll[i]
        elif o.kind == 'radar_position': g['radar'] += r.ll[i]
        elif i == 'LOGON-001929': g['logon'] += r.ll[i]
        elif o.kind == 'viirs_light':
            out['viirs_log_hit'] = np.asarray(r.diag[i]['log_hit'], float)
            out['viirs_log_bg'] = np.asarray(r.diag[i]['log_bg'], float)
            out['viirs_miss_km'] = np.asarray(r.diag[i]['miss_km'], float)
        elif o.kind == 'coverage':
            out['cov_ll_' + i] = np.asarray(r.ll[i], float)
            out['cov_C_' + i] = np.asarray(r.diag[i]['predicted'], float)
    out.update({'ll_' + k: v for k, v in g.items()})
    out['end_lat'] = np.asarray(h.lat[-1], float); out['end_lon'] = np.asarray(h.lon[-1], float)
    out['mefe'] = np.asarray(h.t_exhaust, float)
    out['impact'] = np.asarray(h.t_impact, float) if h.t_impact is not None else np.full(n, np.nan)
    s = h.at(np.array([L.T19_41, 87059.9]))
    out['alt_1941'] = s['alt'][0]; out['tas_1941'] = s['tas'][0]; out['alt_0011'] = s['alt'][1]
    # position at MEFE (for the post-MEFE displacement = glide distance)
    te = np.where(np.isfinite(out['mefe']), out['mefe'], h.t[-1])
    i = np.clip(np.searchsorted(h.t, te), 0, len(h.t) - 1)
    la_m = h.lat[i, np.arange(n)]; lo_m = h.lon[i, np.arange(n)]
    out['post_mefe_km'] = L.R.gc_km(la_m, lo_m, out['end_lat'], out['end_lon'])
    return out


def ll_B(c):
    """Preset-B log-likelihood: all groups, VIIRS mixture p0=0.5, coverage POD-weighted over all layers."""
    p0 = 0.5
    lv = np.logaddexp(math.log(1 - p0) + c['viirs_log_hit'], math.log(p0) + c['viirs_log_bg'])
    tot = c['ll_radar'] + c['ll_bto'] + c['ll_bfo'] + c['ll_logon'] + lv
    for k in COV: tot = tot + c['cov_ll_' + k]
    return np.where(c['valid'], tot, -np.inf)


class GMM:
    """Full-covariance Gaussian mixture in the normalised box."""
    def __init__(self, mu, cov, w):
        self.mu = np.asarray(mu, float); self.cov = np.asarray(cov, float); self.w = np.asarray(w, float) / np.sum(w)
        self.L = np.linalg.cholesky(self.cov)
        self.logdet = 2 * np.sum(np.log(np.diagonal(self.L, axis1=1, axis2=2)), 1)

    def sample(self, rng, n):
        k = rng.choice(len(self.w), size=n, p=self.w)
        z = rng.standard_normal((n, self.mu.shape[1]))
        return self.mu[k] + np.einsum('nij,nj->ni', self.L[k], z)

    def comp_logpdf(self, X):
        D = X.shape[1]; out = []
        for m, Lc, ld, w in zip(self.mu, self.L, self.logdet, self.w):
            y = np.linalg.solve(Lc, (X - m).T)
            out.append(math.log(w) - 0.5 * np.sum(y * y, 0) - 0.5 * ld - 0.5 * D * math.log(2 * math.pi))
        return np.array(out)

    def logpdf(self, X):
        return np.logaddexp.reduce(self.comp_logpdf(X), axis=0)


SCALE = {'s.lat': 0.01, 's.lon': 0.01, 's.alt': 150.0, 's.trk': 2.0, 's.fuel': 300.0, 'l.lat_param': 1.0,
         'l.spd_param': 0.004, 'l.alt_tgt': 100.0, 'l.vs': 2.0, 'e0.tau': 30.0, 'e0.val': 0.2, 'n.pda': 0.008,
         'n.kT': 0.008, 'n.bfo_bias': 1.5, 'n.eof_glide_kcas': 15.0, 'n.eof_glide_dpsi': 25.0, 'n.eof_ld': 0.8,
         'e1.tau': 600.0, 'e1.val': 1.0, 'e1.aux': 2.0}


def run(struct_label, fam, seed, N=1200, iters=7):
    rng = np.random.default_rng(seed)
    pb = problem(fam)
    st = [s for s in L.structures('base') + L.structures('late') if s[0] == struct_label][0]
    codec = L.make_codec(pb, st)
    span = np.where(codec.hi > codec.lo, codec.hi - codec.lo, 1.0)
    pool = load_pool()
    from run_tests import pool_seeds
    xs = pool_seeds(pool, st, pb, want_viirs=False, k=8)(codec)
    # add the same witnesses with the nuisance/EOF coordinates at their prior means (seed mapping fills mid-box)
    centres = np.array([(np.asarray(x) - codec.lo) / span for x in xs])
    K = len(centres); D = codec.D
    sd0 = np.array([SCALE.get(n, 0.02 * span[j]) for j, n in enumerate(codec.names)]) / span
    cov_main = np.array([np.diag(sd0 ** 2)] * K)
    cov_def = np.array([np.diag((4 * sd0) ** 2)] * K)
    q = GMM(np.concatenate([centres, centres]), np.concatenate([cov_main, cov_def]),
            np.concatenate([np.full(K, 0.9 / K), np.full(K, 0.1 / K)]))
    batches = []
    t0 = time.time()
    for it in range(iters):
        U = q.sample(rng, N)
        X = codec.lo + U * span
        X = np.where(codec.wrap, X % 360.0, X)
        lq = q.logpdf(U) - np.sum(np.log(span))
        lp = log_prior(pb, codec, X)
        ok = np.isfinite(lp)
        c = components(pb, codec.decode(np.where(ok[:, None], X, codec.lo + 0.5 * span)))
        llb = ll_B(c)
        logw = np.where(ok, lp + llb - lq, -np.inf)
        batches.append({'X': X, 'U': U, 'logw': logw, 'lq': lq, 'lp': lp, **c})
        wn = np.exp(logw - np.max(logw)); ess = wn.sum() ** 2 / max((wn ** 2).sum(), 1e-300)
        print(f'{time.strftime("%H:%M:%S")} {struct_label} fam{fam} seed{seed} it{it} logZ_batch='
              f'{np.logaddexp.reduce(logw) - math.log(N):.2f} ESS={ess:.1f} ({time.time()-t0:.0f}s)', flush=True)
        # refit on all batches so far (recycled, each with its own weights): weighted EM step, full covariance
        allU = np.concatenate([b['U'] for b in batches]); allw = np.concatenate([b['logw'] for b in batches])
        if not np.isfinite(allw).any(): continue
        Wn = np.exp(allw - np.max(allw)); Wn /= Wn.sum()
        sel = Wn > 1e-8
        Us, Ws = allU[sel], Wn[sel]
        lr = q.comp_logpdf(Us)[:K]
        R = np.exp(lr - np.logaddexp.reduce(lr, axis=0))
        RW = R * Ws[None, :]; nk = RW.sum(1)
        mus, covs, ws = [], [], []
        for k in range(K):
            ek = (RW[k] ** 0 * 0 + RW[k]).sum() and (RW[k].sum() ** 2 / max((RW[k] ** 2).sum(), 1e-300))
            if nk[k] < 1e-4 or ek < 2 * D:          # too few effective points: keep centre, shrink toward the best ones
                m = q.mu[k] if nk[k] < 1e-4 else (RW[k][:, None] * Us).sum(0) / nk[k]
                mus.append(m); covs.append(np.diag(np.maximum(np.diagonal(q.cov[k]) * 0.7, (0.3 * sd0) ** 2)))
                ws.append(max(nk[k], 1e-3)); continue
            m = (RW[k][:, None] * Us).sum(0) / nk[k]
            dU = Us - m
            C = (RW[k][:, None, None] * np.einsum('ni,nj->nij', dU, dU)).sum(0) / nk[k]
            C = 1.5 * C + np.diag((0.1 * sd0) ** 2)
            mus.append(m); covs.append(C); ws.append(nk[k])
        mus = np.array(mus); covs = np.array(covs); ws = np.array(ws); ws = ws / ws.sum()
        q = GMM(np.concatenate([mus, mus]), np.concatenate([covs, covs * 9.0]),
                np.concatenate([0.9 * ws, np.full(K, 0.1 / K)]))
    keep = batches[2:]
    out = {k: np.concatenate([b[k] for b in keep]) for k in keep[0] if isinstance(keep[0][k], np.ndarray)}
    out['names'] = np.array(codec.names); out['lo'] = codec.lo; out['hi'] = codec.hi
    out['struct'] = struct_label; out['fam'] = fam; out['seed'] = seed; out['N'] = N; out['iters'] = iters
    path = os.path.join(PDIR, f'{struct_label.replace("/", "_").replace("+", "_")}_f{fam}_s{seed}.npz')
    np.savez_compressed(path, **out)
    wn = np.exp(out['logw'] - np.max(out['logw']))
    print('saved', path, 'logZ', np.logaddexp.reduce(out['logw']) - math.log(len(out['logw'])),
          'ESS', wn.sum() ** 2 / (wn ** 2).sum(), flush=True)




# ------------------------------------------------------------------------------------------------ MCMC-informed IS
def target(pb, codec, X, fam):
    lp = log_prior(pb, codec, X)
    ok = np.isfinite(lp)
    span = np.where(codec.hi > codec.lo, codec.hi - codec.lo, 1.0)
    c = components(pb, codec.decode(np.where(ok[:, None], X, codec.lo + 0.5 * span)))
    llb = ll_B(c)
    return np.where(ok, lp + llb, -np.inf), lp, c


def run2(struct_label, fam, seed, chains=64, steps=1500, n_is=4000, K=4):
    """Adaptive-Metropolis chains (Haario et al. 2001; pooled covariance) from pool witnesses, then importance sampling
    from a Gaussian mixture fitted to the chain samples (K-means clusters, covariance x2, 10% defensive x9 covariance).
    The IS step gives the evidence of (structure, EOF family) and properly weighted samples for every variant."""
    rng = np.random.default_rng(seed)
    pb = problem(fam)
    st = [s for s in L.structures('base') + L.structures('late') if s[0] == struct_label][0]
    codec = L.make_codec(pb, st); D = codec.D
    span = np.where(codec.hi > codec.lo, codec.hi - codec.lo, 1.0)
    from run_tests import pool_seeds
    xs = pool_seeds(load_pool(), st, pb, want_viirs=False, k=12)(codec)
    sd0 = np.array([SCALE.get(n, 0.02 * span[j]) for j, n in enumerate(codec.names)]) / span
    U = np.array([(np.asarray(xs[i % len(xs)]) - codec.lo) / span for i in range(chains)])
    U = U + 0.1 * sd0 * rng.standard_normal(U.shape)
    X = codec.lo + U * span
    lt, _, _ = target(pb, codec, X, fam)
    Sig = np.diag((0.3 * sd0) ** 2); hist = []; acc = []; lscale = math.log(0.3)
    t0 = time.time()
    for it in range(steps):
        Lc = np.linalg.cholesky(Sig * (math.exp(2 * lscale) * 2.38 ** 2 / D) + np.diag((1e-4 * sd0) ** 2))
        Up = U + rng.standard_normal(U.shape) @ Lc.T
        Xp = codec.lo + Up * span; Xp = np.where(codec.wrap, Xp % 360.0, Xp)
        ltp, _, _ = target(pb, codec, Xp, fam)
        a = np.log(rng.random(chains)) < (ltp - lt)
        U = np.where(a[:, None], (Xp - codec.lo) / span, U); lt = np.where(a, ltp, lt)
        acc.append(a.mean()); hist.append(U.copy())
        if it < steps // 2:                                     # adaptation only during burn-in
            lscale += (a.mean() - 0.25) / math.sqrt(it + 1)
            if it >= 100 and it % 50 == 0:
                Hc = np.array(hist[it // 2:])                       # (T, C, D): within-chain covariance, pooled
                dH = (Hc - Hc.mean(0, keepdims=True)).reshape(-1, D)
                Sig = np.cov(dH.T) + np.diag((0.01 * sd0) ** 2)
                lscale = math.log(1.0) if it == 100 else lscale
        if it % 250 == 0:
            print(f'{time.strftime("%H:%M:%S")} {struct_label} f{fam} s{seed} step {it} acc={np.mean(acc[-50:]):.2f} scale={math.exp(lscale):.3f} '
                  f'max lt={np.max(lt):.1f} median lt={np.median(lt):.1f} ({time.time()-t0:.0f}s)', flush=True)
    H = np.concatenate(hist[steps // 2::5])
    # --- K-means on chain samples (normalised coords scaled by sd0)
    Z = H / sd0
    cent = Z[rng.choice(len(Z), K, replace=False)]
    for _ in range(30):
        lab = np.argmin(((Z[:, None, :] - cent[None]) ** 2).sum(-1), 1)
        cent = np.array([Z[lab == k].mean(0) if (lab == k).sum() > D else cent[k] for k in range(K)])
    mus, covs, ws = [], [], []
    for k in range(K):
        Hk = H[lab == k]
        if len(Hk) <= 2 * D: continue
        mus.append(Hk.mean(0)); covs.append(2.0 * np.cov(Hk.T) + np.diag((0.05 * sd0) ** 2)); ws.append(len(Hk))
    mus = np.array(mus); covs = np.array(covs); ws = np.array(ws, float); ws /= ws.sum(); Kk = len(mus)
    q = GMM(np.concatenate([mus, mus]), np.concatenate([covs, 9 * covs]), np.concatenate([0.9 * ws, 0.1 * ws]))
    Uq = q.sample(rng, n_is)
    Xq = codec.lo + Uq * span; Xq = np.where(codec.wrap, Xq % 360.0, Xq)
    lq = q.logpdf((Xq - codec.lo) / span) - np.sum(np.log(span))
    parts = []
    for s0 in range(0, n_is, 1000):
        sl = slice(s0, s0 + 1000)
        ltq, lpq, c = target(pb, codec, Xq[sl], fam)
        parts.append((ltq, lpq, c))
    ltq = np.concatenate([p[0] for p in parts]); lpq = np.concatenate([p[1] for p in parts])
    c = {k: np.concatenate([p[2][k] for p in parts]) for k in parts[0][2]}
    logw = ltq - lq
    wn = np.exp(logw - np.max(logw)); ess = wn.sum() ** 2 / (wn ** 2).sum()
    logZ = float(np.logaddexp.reduce(logw) - math.log(n_is))
    out = {'X': Xq, 'logw': logw, 'lq': lq, 'lp': lpq, **c, 'names': np.array(codec.names), 'lo': codec.lo, 'hi': codec.hi,
           'chain_samples': codec.lo + H * span, 'acc': np.array(acc), 'struct': struct_label, 'fam': fam, 'seed': seed,
           'logZ': logZ, 'ess': ess, 'K': Kk}
    path = os.path.join(PDIR, f'is_{struct_label.replace("/", "_").replace("+", "_")}_f{fam}_s{seed}.npz')
    np.savez_compressed(path, **out)
    print(f'{time.strftime("%H:%M:%S")} saved {path} logZ={logZ:.2f} ESS={ess:.1f}/{n_is} K={Kk} acc={np.mean(acc[steps//2:]):.2f}', flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'pmc': run(a[1], int(a[2]), int(a[3]), *(int(x) for x in a[4:]))
    else: run2(a[0], int(a[1]), int(a[2]), *(int(x) for x in a[3:]))
