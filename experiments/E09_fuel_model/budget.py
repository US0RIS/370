"""E09: uncertainty budget of the predicted exhaustion time for one representative path (the highest-weight joint
SATCOM x fuel LNAV sample of E10). Each nuisance parameter is varied alone (others at their central value)."""
import sys, json, numpy as np
sys.path[:0] = ['src', 'experiments/E09_fuel_model']
from flight import Wind
from fuellike import fuel_like, PRIOR_MAIN
wind = Wind()
d = np.load('data/cache/e10_is/LNAV_is.npz')
w = np.exp(d['lw_sat'] - d['lw_sat'].max()) * d['Lf_main']; i = int(np.argmax(w))
X = d['X'][i]
sys.path.insert(0, 'experiments/E10_search_posterior')
from satlike import loglike, times
from flight import Declination
ll, out, TT = loglike(X[None], 0, wind, Declination(), True)
FIX = dict(b=(1.01, 1e-9), kT=(0.03, 1e-9), edge_sd=0.0, p_packs_off=0.0, a1_lo=0.945, a1_hi=0.945, a1_sd=1e-9, dd1_sd=1e-9,
           zfw=(174300, 1e-9), lat28=(6.4, 6.4), p_cruise=1.0, man=(300, 300))
ONE = {'b ~ N(1.01,0.02)': dict(b=(1.01, 0.02)), 'kT ~ N(3,1) %/10C': dict(kT=(0.03, 0.01)), 'packs off p=0.15': dict(p_packs_off=0.15),
       'a1 ~ U(0.87,1.02)xN(1,0.03)': dict(a1_lo=0.87, a1_hi=1.02, a1_sd=0.03), 'dISA1 sd 1.5C': dict(dd1_sd=1.5), 'ZFW sd 100 kg': dict(zfw=(174300, 100)),
       '18:28-19:41 cruise vs slow (p=0.5)': dict(p_cruise=0.5), 'manoeuvre U(0,600) kg': dict(man=(0, 600)), 'ALL (main prior)': dict(PRIOR_MAIN)}
hh = lambda s: f"{int(s // 3600) % 24:02d}:{int(s % 3600 // 60):02d}"
res = dict(sample=dict(zip(['lat0', 'param', 'mach', 'fl', 'bto0'], map(float, X))))
for k, pr in ONE.items():
    P = dict(FIX); P.update(pr)
    f = fuel_like(out['lat'], out['lon'], TT, X[None, 2], X[None, 3], wind, P, K=4000, seed=1, return_draws=True)
    te = f['texh'][0] / 60
    res[k] = dict(sd_min=round(float(te.std()), 1), q05_95_min=[round(float(np.percentile(te, 5) - 1440), 1), round(float(np.percentile(te, 95) - 1440), 1)])
    print(k, res[k], flush=True)
json.dump(res, open('experiments/E09_fuel_model/out/budget.json', 'w'), indent=1)
