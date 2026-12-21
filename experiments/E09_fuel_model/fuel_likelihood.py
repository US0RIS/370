"""E09: apply the fuel-exhaustion likelihood (fuellike.py) to the E02 BTO/BFO posterior samples (reweighting
diagnostic; the full joint posterior is sampled in E10/sample.py). Prints, per mode, the predicted fuel at 18:28 and
19:41, the predicted exhaustion time of the E02 posterior, the mean fuel likelihood and the reweighting ESS.
Usage: python fuel_likelihood.py [K]"""
import sys, json, os, numpy as np
sys.path[:0] = ['src', 'experiments/E09_fuel_model']
from flight import Wind
from fuellike import fuel_like
K = int(sys.argv[1]) if len(sys.argv) > 1 else 48
wind = Wind(); hh = lambda s: f"{int(s // 3600) % 24:02d}:{int(s % 3600 // 60):02d}"
os.makedirs('experiments/E09_fuel_model/out', exist_ok=True); summ = []
for tag in [m + s for s in ['', '_no2314'] for m in ['LNAV', 'CTT', 'CTH', 'CMT', 'CMH']]:
    d = np.load(f'experiments/E02_path_ensemble/out/{tag}_samples.npz')
    X = d['X']; f = fuel_like(d['lat'], d['lon'], d['times'], X[:, 2], X[:, 3], wind, {}, K=K, seed=11, return_draws=True)
    L = f['L']; te = f['texh']
    r = dict(tag=tag, F1828_q=np.percentile(f['F1828'], [2.5, 50, 97.5]).round(0).tolist(), F1941_q=np.percentile(f['F1941'], [2.5, 50, 97.5]).round(0).tolist(),
             texh_q_hhmm=[hh(x) for x in np.percentile(te, [2.5, 16, 50, 84, 97.5])], frac_texh_after_0015=float(np.mean(te > 86400 + 900)),
             mean_L=float(L.mean()), ess=float(L.sum() ** 2 / max((L ** 2).sum(), 1e-300)), frac_infeasible=float(f['frac_infeasible'].mean()),
             frac_env_bad=float(f['frac_env_bad'].mean()))
    print(json.dumps(r), flush=True); summ.append(r)
    np.savez_compressed(f'experiments/E09_fuel_model/out/{tag}_fuel.npz', L=L, texh_med=f['texh_med'], F1941_med=f['F1941_med'],
                        mach=X[:, 2], fl=X[:, 3], end_lat=d['lat'][-2], end_lon=d['lon'][-2])
json.dump(summ, open('experiments/E09_fuel_model/out/e02_reweight_summary.json', 'w'), indent=1)
