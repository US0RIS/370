"""E10 add-on: fuel-endurance consistency of the Ulich & Bodin VIIRS-pixel trajectories reproduced in E05.
Propagates the E05 best-fit post-pixel solutions from the pixel (18:55:37, raw and parallax-corrected) to the
19:41-00:19 measurement times, then evaluates the E09 fuel likelihood (same priors; the 18:28-19:41 'slow' scenario
uses the actual 18:28->19:41 distance, which for the pixel route must include the pixel detour, so we report the
'cruise' scenario as the relevant one: the two-leg route of E05 flies at 400-500 kt GS)."""
import sys, json, numpy as np
sys.path[:0] = ['src', 'experiments/E09_fuel_model', 'experiments/E10_search_posterior']
from flight import Wind, Declination, propagate, MODES
from satlike import times, T0
from fuellike import fuel_like
wind = Wind(); decl = Declination(); TT, _ = times(True)
tpix = 18 * 3600 + 55 * 60 + 37
CASES = [('raw', 5.3686, 94.1292, 'CTT', 185.85, 0.775, 260), ('raw', 5.3686, 94.1292, 'LNAV', 185.45, 0.835, 410),
         ('parallax', 5.3572, 94.2083, 'CTT', 186.25, 0.775, 250), ('parallax', 5.3572, 94.2083, 'LNAV', 186.35, 0.785, 260)]
hh = lambda s: f"{int(s // 3600) % 24:02d}:{int(s % 3600 // 60):02d}"
res = []
for nm, la, lo, mode, prm, M, FL in CASES:
    out = propagate(np.array([la]), np.array([lo]), MODES.index(mode), prm, M, FL, tpix, TT, wind, decl, dt=60.0)
    r = {}
    for sc, pc in [('cruise', 1.0), ('slow', 0.0)]:
        f = fuel_like(out['lat'], out['lon'], np.array(TT), np.array([M]), np.array([FL]), wind, dict(p_cruise=pc), K=4000, seed=5, return_draws=True)
        te = f['texh'][0]
        r[sc] = dict(L=float(f['L'][0]), texh_q=[hh(x) for x in np.percentile(te, [5, 50, 95])], P_texh_after_0013=float(np.mean(te > 86400 + 13 * 60)))
    res.append(dict(case=nm, mode=mode, param=prm, mach=M, fl=FL, end=(round(float(out['lat'][-2][0]), 2), round(float(out['lon'][-2][0]), 2)), **r))
    print(json.dumps(res[-1]))
json.dump(res, open('experiments/E10_search_posterior/out/viirs_fuel_check.json', 'w'), indent=1)
