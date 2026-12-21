"""E02: Independent BTO/BFO path ensemble (constant-autopilot-mode paths from 19:41 to 00:19).
Adaptive importance sampling (population Monte Carlo with Student-t proposals, defensive uniform mixture).
Usage: python ensemble.py MODE [N] [--no2314]
"""
import sys, os, json; sys.path.insert(0, 'src')
import numpy as np
from satcom import *
from data_io import load_atsb_ephemeris
from flight import Wind, Declination, propagate, MODES

rng = np.random.default_rng(370)
MODE = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 120000
USE2314 = '--no2314' not in sys.argv
mode_i = MODES.index(MODE)
eph = load_atsb_ephemeris(); wind = Wind(); decl = Declination()
BTO_BIAS = -495679.0; BFO_BIAS = 150.0   # ATSB values; reproduced independently in E01 (-495659/-495680 in-flight, 149.6)
hms = lambda h, m, s, d=0: d * 86400 + h * 3600 + m * 60 + s
T0 = hms(19, 41, 2.906)
BTO_OBS = [(hms(20, 41, 4.904), 11740, 29), (hms(21, 41, 26.905), 12780, 29), (hms(22, 41, 21.906), 14540, 29),
           (hms(0, 10, 59.928, 1), 18040, 29), (hms(0, 19, 29.416, 1), 23000 - 4600, 62), (hms(0, 19, 37.443, 1), 49660 - 4 * 7820, 43)]
# BFO at handshakes; AFC term from ATSB Table 4 (19:41 -0.5, 20:41 -1.5, 21:41 -18.0, 22:41 -28.5, 00:11 -37.7)
BFO_OBS = [(T0, 111, 7, -0.5), (hms(20, 41, 4.904), 141, 7, -1.5), (hms(21, 41, 26.905), 168, 7, -18.0),
           (hms(22, 41, 21.906), 204, 7, -28.5), (hms(0, 10, 59.928, 1), 252, 7, -37.7)]
if USE2314:   # C-channel call; AFC linearly interpolated between 22:41 and 00:11 (assumption)
    t2314 = hms(23, 14, 0.904); afc = np.interp(t2314, [hms(22, 41, 0), hms(0, 11, 0, 1)], [-28.5, -37.7])
    BFO_OBS.append((t2314, 216, 7, afc))
TIMES = sorted(set([T0] + [b[0] for b in BTO_OBS] + [b[0] for b in BFO_OBS]))
LO = np.array([-12.0, 0, 0.70, 250, -60]); HI = np.array([12.0, 360, 0.86, 430, 60])  # lat0, param, mach, FL, BTO0 noise(us)
if MODE in ('LNAV', 'CTT', 'CMT', 'CTH', 'CMH'):
    LO[1], HI[1] = 120.0, 240.0
NAMES = ['lat0', 'param', 'mach', 'fl', 'bto0_err']

def start_lon(lat0, bto):
    """Longitude east of the sub-satellite point with given BTO at 19:41 (bisection, vectorised)."""
    a = np.full(lat0.shape, 70.0); b = np.full(lat0.shape, 130.0)
    for _ in range(40):
        m = 0.5 * (a + b)
        f = bto_model(T0, geodetic_to_ecef(lat0, m, 10668.0), eph, BTO_BIAS) - bto
        a = np.where(f < 0, m, a); b = np.where(f < 0, b, m)
    return 0.5 * (a + b)

def loglike(X):
    lat0, prm, mach, fl, e0 = X.T
    lon0 = start_lon(lat0, 11500 - e0)
    out = propagate(lat0, lon0, mode_i, prm, mach, fl, T0, TIMES, wind, decl, dt=120.0)
    ll = -0.5 * (e0 / 29.0) ** 2
    idx = {t: i for i, t in enumerate(TIMES)}
    alt = fl * 100 * 0.3048
    for t, z, s in BTO_OBS:
        i = idx[t]; r = geodetic_to_ecef(out['lat'][i], out['lon'][i], alt)
        ll += -0.5 * ((bto_model(t, r, eph, BTO_BIAS) - z) / s) ** 2
    for t, z, s, afc in BFO_OBS:
        i = idx[t]
        r, v, vh = aircraft_state(out['lat'][i], out['lon'][i], alt, out['track'][i], out['gs'][i], 0.0)
        pred = bfo_up_and_comp(t, r, v, vh, eph) - F_DOWN / C * range_rate_ges(t, eph) + afc + BFO_BIAS
        ll += -0.5 * ((pred - z) / s) ** 2
    ll = np.where(np.isfinite(ll), ll, -1e30)
    return ll, out

def t_logpdf(X, mu, S, nu=5):
    d = X.shape[1]; L = np.linalg.cholesky(S); z = np.linalg.solve(L, (X - mu).T)
    m = np.sum(z ** 2, 0)
    from scipy.special import gammaln
    return (gammaln((nu + d) / 2) - gammaln(nu / 2) - d / 2 * np.log(nu * np.pi) - np.sum(np.log(np.diag(L)))
            - (nu + d) / 2 * np.log1p(m / nu))

def t_sample(n, mu, S, nu=5):
    z = rng.multivariate_normal(np.zeros(len(mu)), S, n); g = rng.chisquare(nu, n) / nu
    return mu + z / np.sqrt(g)[:, None]

logU = -np.sum(np.log(HI - LO))
def logq(X, comps, alpha=0.1):
    lq = [np.log(alpha) + np.where(np.all((X >= LO) & (X <= HI), 1), logU, -np.inf)]
    for w, mu, S in comps:
        lq.append(np.log((1 - alpha) * w) + t_logpdf(X, mu, S))
    return np.logaddexp.reduce(np.array(lq), 0)

def sample_q(n, comps, alpha=0.1):
    nu_ = rng.binomial(n, alpha); X = [LO + (HI - LO) * rng.random((nu_, 5))]
    ks = rng.choice(len(comps), n - nu_, p=[c[0] for c in comps]) if comps else []
    for k, (w, mu, S) in enumerate(comps):
        m = int(np.sum(ks == k))
        if m: X.append(t_sample(m, mu, S))
    return np.vstack(X)

def evaluate(X):
    ok = np.all((X >= LO) & (X <= HI), 1)
    ll = np.full(len(X), -np.inf); out = None
    chunks = []
    for s in range(0, len(X), 40000):
        sl = slice(s, s + 40000); m = ok[sl]
        if m.any():
            l, o = loglike(X[sl][m]); tmp = np.full(m.shape, -np.inf); tmp[m] = l; ll[sl] = tmp
    return ll

comps = []
for it in range(5):
    n = N if it < 4 else 2 * N
    X = sample_q(n, comps) if comps else LO + (HI - LO) * rng.random((n, 5))
    ll = evaluate(X)
    lw = ll - (logq(X, comps) if comps else logU) + logU
    lw = np.where(np.isfinite(lw), lw, -np.inf)
    w = np.exp(lw - lw.max()); w /= w.sum()
    ess = 1 / np.sum(w ** 2)
    # refit proposal: up to 3 components via weighted k-means-lite on the top particles
    top = np.argsort(-w)[:4000]; Xt = X[top]; wt = w[top] / w[top].sum()
    from scipy.cluster.vq import kmeans2
    sc = (HI - LO)
    k = 3 if len(Xt) > 50 else 1
    cen, lab = kmeans2(Xt / sc, k, seed=it, minit='++')
    comps = []
    for j in range(k):
        m = lab == j
        if wt[m].sum() < 1e-3 or m.sum() < 10: continue
        mu = np.average(Xt[m], 0, wt[m]); S = np.cov(Xt[m].T, aweights=wt[m]) * 2.0 + np.diag((sc * 1e-3) ** 2)
        comps.append([wt[m].sum(), mu, S])
    tot = sum(c[0] for c in comps)
    for c in comps: c[0] /= tot
    best = X[np.argmax(ll)]
    print(f"[{MODE}] it{it} n={n} ESS={ess:.0f} maxLL={ll.max():.2f} best={dict(zip(NAMES, np.round(best, 3)))}", flush=True)

# final: posterior samples + end points
idx = rng.choice(len(X), 3000, p=w)
Xs = X[idx]
_, out = loglike(Xs)
lat_end = out['lat'][-2]; lon_end = out['lon'][-2]   # 00:19:29
lls, _ = loglike(X[np.argsort(-ll)[:1]])
chi2 = -2 * ll.max()
res = dict(mode=MODE, N=int(len(X)), ESS=float(ess), maxLL=float(ll.max()), chi2_min=float(chi2),
           n_meas=len(BTO_OBS) + len(BFO_OBS) + 1, use2314=USE2314,
           log_evidence=float(np.log(np.mean(np.exp(lw - lw.max()))) + lw.max()),
           best=dict(zip(NAMES, map(float, best))),
           end_lat_q=list(map(float, np.percentile(lat_end, [2.5, 16, 50, 84, 97.5]))),
           end_lon_q=list(map(float, np.percentile(lon_end, [2.5, 16, 50, 84, 97.5]))))
tag = MODE + ('' if USE2314 else '_no2314')
os.makedirs('experiments/E02_path_ensemble/out', exist_ok=True)
json.dump(res, open(f'experiments/E02_path_ensemble/out/{tag}.json', 'w'), indent=1)
np.savez_compressed(f'experiments/E02_path_ensemble/out/{tag}_samples.npz', X=Xs, lat=out['lat'], lon=out['lon'], times=np.array(TIMES))
print(json.dumps(res, indent=1))
