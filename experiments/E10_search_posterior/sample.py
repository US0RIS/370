"""E10 step 1: joint SATCOM x fuel posterior samples per autopilot mode, by importance sampling.
Proposal (two-stage adaptive importance sampling): stage 1 = 10 % uniform over the E02 prior box + KDE of the E02
posterior samples (+ a copy shifted 0.03 slower in Mach, since fuel favours slower solutions); stage 2 = 10 % uniform +
30 % KDE(E02) + 60 % KDE of stage-1 joint (SATCOM x fuel) posterior draws. Final weights use stage-2 samples only.
Weights w = L_sat * L_fuel * prior / q. Prior: E02's uniform box. Evidence Z_mode = mean(L_sat*L_fuel*prior/q).
Fuel variants are evaluated on the same samples (each a separate likelihood array).
Usage: python sample.py MODE N [--no2314]"""
import sys, os, json, numpy as np
sys.path[:0] = ['src', 'experiments/E09_fuel_model', 'experiments/E10_search_posterior']
from flight import Wind, Declination, MODES
from satlike import loglike, LO, HI, times
from fuellike import fuel_like, PRIOR_MAIN
MODE = sys.argv[1]; N = int(sys.argv[2]); USE2314 = '--no2314' not in sys.argv
tag = MODE + ('' if USE2314 else '_no2314')
mi = MODES.index(MODE); rng = np.random.default_rng(1000 + mi + (0 if USE2314 else 50))
wind = Wind(); decl = Declination()
E = np.load(f'experiments/E02_path_ensemble/out/{tag}_samples.npz')['X']
alpha = 0.10; logU = -np.sum(np.log(HI - LO))
class KDE:
    def __init__(self, centers, h, weights=None):
        self.c = centers; self.w = np.full(len(centers), 1 / len(centers)) if weights is None else weights / weights.sum()
        S = np.cov(centers.T, aweights=self.w) * h ** 2 + np.diag(((HI - LO) * 1e-3) ** 2)
        self.L = np.linalg.cholesky(S); self.Li = np.linalg.inv(self.L); self.logdet = np.sum(np.log(np.diag(self.L)))
    def sample(self, n):
        k = rng.choice(len(self.c), n, p=self.w); return self.c[k] + rng.standard_normal((n, 5)) @ self.L.T
    def logpdf(self, X):
        Z = X @ self.Li.T; Zc = self.c @ self.Li.T; out = np.empty(len(X)); lw = np.log(self.w)
        for s in range(0, len(X), 2000):
            d2 = ((Z[s:s + 2000, None, :] - Zc[None]) ** 2).sum(-1)
            out[s:s + 2000] = np.logaddexp.reduce(lw[None] - 0.5 * d2, 1)
        return out - self.logdet - 2.5 * np.log(2 * np.pi)
def mix_sample(n, kdes, wts):
    k = rng.choice(len(kdes) + 1, n, p=[alpha] + [(1 - alpha) * w for w in wts])
    X = [LO + (HI - LO) * rng.random(((k == 0).sum(), 5))] + [kd.sample((k == j + 1).sum()) for j, kd in enumerate(kdes)]
    return np.vstack(X)
def mix_logq(X, kdes, wts):
    lq = [np.log(alpha) + np.where(np.all((X >= LO) & (X <= HI), 1), logU, -np.inf)]
    lq += [np.log((1 - alpha) * w) + kd.logpdf(X) for kd, w in zip(kdes, wts)]
    return np.logaddexp.reduce(np.array(lq), 0)
def logq(X): return mix_logq(X, KDES, WTS)
# stage 1: KDE of E02 posterior + slower-shifted copy; quick joint evaluation to adapt
Eslow = E.copy(); Eslow[:, 2] -= 0.03
KDES = [KDE(E, 0.6), KDE(np.vstack([E, Eslow]), 0.9)]; WTS = [0.6, 0.4]
X1 = mix_sample(max(N // 4, 4000), KDES, WTS); X1 = X1[np.all((X1 >= LO) & (X1 <= HI), 1)]
ll1, o1, TT1 = loglike(X1, mi, wind, decl, USE2314)
f1 = fuel_like(o1['lat'], o1['lon'], TT1, X1[:, 2], X1[:, 3], wind, {}, K=16, seed=3)['L']
w1 = np.exp(ll1 - ll1.max() - logq(X1)) * f1
print(tag, 'stage1 n', len(X1), 'ESS joint', w1.sum() ** 2 / (w1 ** 2).sum(), flush=True)
top = rng.choice(len(X1), 3000, p=w1 / w1.sum())
KDES = [KDE(E, 0.6), KDE(X1[top], 0.7)]; WTS = [0.3, 0.7]
X = mix_sample(N, KDES, WTS); inb = np.all((X >= LO) & (X <= HI), 1); X = X[inb]
lq = logq(X); logprior = -np.sum(np.log(HI - LO))
VARIANTS = {'main': {}, 'b_low': dict(b=(0.99, 0.02)), 'b_high': dict(b=(1.03, 0.02)),
            'a1_boeing': dict(a1_lo=1.0, a1_hi=1.0, a1_sd=0.05), 'wide': dict(b=(1.01, 0.04), kT=(0.03, 0.02), a1_sd=0.06, man=(0, 1200)),
            'boot_atsb_only': dict(boot=(215, 225))}
res = {k: [] for k in ['ll', 'lat', 'lon', 'trk', 'gs'] + ['Lf_' + v for v in VARIANTS] + ['Lf_cruise', 'Lf_slow', 'Lf_noenv', 'texh', 'F1941', 'env', 'infeas']}
TIMES, _ = times(USE2314)
for s in range(0, len(X), 20000):
    Xc = X[s:s + 20000]
    ll, out, TT = loglike(Xc, mi, wind, decl, USE2314)
    res['ll'].append(ll); res['lat'].append(out['lat'][-2:].T); res['lon'].append(out['lon'][-2:].T)
    res['trk'].append(out['track'][-2]); res['gs'].append(out['gs'][-2])
    for v, pr in VARIANTS.items():
        f = fuel_like(out['lat'], out['lon'], TT, Xc[:, 2], Xc[:, 3], wind, pr, K=24, seed=s + 7)
        res['Lf_' + v].append(f['L'])
        if v == 'main':
            for a, b_ in [('Lf_cruise', 'L_cruise'), ('Lf_slow', 'L_slow'), ('Lf_noenv', 'L_noenv'), ('texh', 'texh_med'),
                          ('F1941', 'F1941_med'), ('env', 'frac_env_bad'), ('infeas', 'frac_infeasible')]:
                res[a].append(f[b_])
    print(tag, s, flush=True)
R = {k: np.concatenate(v) for k, v in res.items()}
lw_sat = R['ll'] + logprior - lq
summ = dict(mode=MODE, use2314=USE2314, n=int(len(X)))
lw0 = lw_sat.max()
w_sat = np.exp(lw_sat - lw0)
summ['logZ_sat'] = float(np.log(w_sat.mean()) + lw0); summ['ESS_sat'] = float(w_sat.sum() ** 2 / (w_sat ** 2).sum())
for k in [k for k in R if k.startswith('Lf_')]:
    w = w_sat * R[k]
    summ['logZ_' + k] = float(np.log(max(w.mean(), 1e-300)) + lw0)
    summ['ESS_' + k] = float(w.sum() ** 2 / max((w ** 2).sum(), 1e-300))
    if w.sum() > 0:
        summ['endlat_q_' + k] = list(map(float, np.percentile(np.repeat(R['lat'][:, 0], np.random.default_rng(0).multinomial(20000, w / w.sum())), [2.5, 16, 50, 84, 97.5])))
summ['endlat_q_sat'] = list(map(float, np.percentile(np.repeat(R['lat'][:, 0], np.random.default_rng(0).multinomial(20000, w_sat / w_sat.sum())), [2.5, 16, 50, 84, 97.5])))
os.makedirs('experiments/E10_search_posterior/out', exist_ok=True)
os.makedirs('data/cache/e10_is', exist_ok=True); np.savez_compressed(f'data/cache/e10_is/{tag}_is.npz', X=X, lw_sat=lw_sat, **R)
json.dump(summ, open(f'experiments/E10_search_posterior/out/{tag}_is.json', 'w'), indent=1)
print(json.dumps(summ, indent=1))
