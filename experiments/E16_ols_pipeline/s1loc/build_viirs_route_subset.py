"""S1-loc subset registration (E16 FREEZE §S1-loc): the hypothesis "the E12 VIIRS candidate light is MH370".
Rule (fixed before any F16/F17 data exist):
  * start = E12 candidate pixel 5.36855N 94.12915E at 18:55:37.06 UTC, parallax-corrected for each draw's altitude
    (apparent position displaced away from the satellite: true = apparent + h*tan(37.4 deg) toward azimuth 98 deg);
  * single autopilot mode from 18:55:37 to 00:19:29: CTT or LNAV (50/50), track/bearing U(182, 194) deg
    (E05 track_continuity: chi2-acceptable range), Mach U(0.76, 0.84), FL U(250, 410), ERA5 winds (src/flight.py);
  * importance weight = SATCOM likelihood of 19:41-00:19 BTO (and BFO) exactly as in experiments/E02_path_ensemble/
    ensemble.py (ATSB biases, same sigmas, 23:14 BFO included);
  * keep draws with chi2 <= chi2_min + 11.07 (95 % for 5 effective dof) as the subset; weights w = normalised
    likelihood. N = 4000 draws, seed 370.
Output: viirs_route_ensemble.npz (t, lat, lon, w, fl, alt_km) for `mh370ols process --ensemble`, and
subset_all.npy (indices 0..n-1, since the npz contains only the subset). sha256 of both go into FREEZE.md.
"""
import sys, os, json, hashlib
sys.path.insert(0, 'src'); sys.path.insert(0, 'experiments/E02_path_ensemble')
import numpy as np
import types
_src = open('experiments/E02_path_ensemble/ensemble.py').read()
_src = _src[:_src.index('LO = np.array')]          # observation set + constants only (module body runs sampling)
E = types.SimpleNamespace(); _g = {'__name__': 'e02obs'}; sys.argv = ['x', 'CTT']
exec(compile(_src, 'ensemble.py', 'exec'), _g); E.__dict__.update(_g)
from satcom import *
from flight import propagate, MODES, gc_dest

rng = np.random.default_rng(370); N = 4000
hms = E.hms; T0v = hms(18, 55, 37.06); TEND = hms(0, 19, 29.416, 1)
fl = rng.uniform(250, 410, N); mach = rng.uniform(0.76, 0.84, N); trk = rng.uniform(182, 194, N)
mode = np.where(rng.random(N) < 0.5, MODES.index('CTT'), MODES.index('LNAV'))
h_km = fl * 100 * 0.3048 / 1000; d = h_km * np.tan(np.radians(37.4)) * 1000
lat0, lon0 = gc_dest(np.full(N, 5.36855), np.full(N, 94.12915), np.full(N, 98.0), d)
grid = np.arange(T0v, TEND + 61, 60.0)
TIMES = np.unique(np.concatenate([grid, E.TIMES]))
out = {k: np.empty((len(TIMES), N)) for k in ('lat', 'lon', 'track', 'gs')}
for m in np.unique(mode):
    s = mode == m
    o = propagate(lat0[s], lon0[s], int(m), trk[s], mach[s], fl[s], T0v, TIMES, E.wind, E.decl, dt=60.0)
    for k in out: out[k][:, s] = o[k]
idx = {t: i for i, t in enumerate(TIMES)}; alt = fl * 100 * 0.3048; ll = np.zeros(N)
for t, z, s_ in E.BTO_OBS:
    i = idx[t]; r = geodetic_to_ecef(out['lat'][i], out['lon'][i], alt)
    ll += -0.5 * ((bto_model(t, r, E.eph, E.BTO_BIAS) - z) / s_) ** 2
bto19 = bto_model(E.T0, geodetic_to_ecef(out['lat'][idx[E.T0]], out['lon'][idx[E.T0]], alt), E.eph, E.BTO_BIAS)
ll += -0.5 * ((bto19 - 11500) / 29.0) ** 2
for t, z, s_, afc in E.BFO_OBS:
    i = idx[t]; r, v, vh = aircraft_state(out['lat'][i], out['lon'][i], alt, out['track'][i], out['gs'][i], 0.0)
    pred = bfo_up_and_comp(t, r, v, vh, E.eph) - F_DOWN / C * range_rate_ges(t, E.eph) + afc + E.BFO_BIAS
    ll += -0.5 * ((pred - z) / s_) ** 2
ll = np.where(np.isfinite(ll), ll, -1e30); chi2 = -2 * ll
keep = chi2 <= chi2.min() + 11.07
w = np.exp(ll[keep] - ll[keep].max()); w /= w.sum()
gi = np.isin(TIMES, grid)
dst = 'experiments/E16_ols_pipeline/s1loc/'
np.savez_compressed(dst + 'viirs_route_ensemble.npz', t=TIMES[gi], lat=out['lat'][gi][:, keep], lon=out['lon'][gi][:, keep],
                    w=w, fl=fl[keep], alt_km=h_km[keep])
np.save(dst + 'subset_all.npy', np.arange(keep.sum()))
def at(t):
    i = np.argmin(abs(TIMES - t)); return out['lat'][i, keep], out['lon'][i, keep]
summ = dict(n_draws=N, n_kept=int(keep.sum()), chi2_min=float(chi2.min()), ess=float(1 / np.sum(w ** 2)),
            frac_CTT=float(np.average(mode[keep] == MODES.index('CTT'), weights=w)),
            fl_wmean=float(np.average(fl[keep], weights=w)))
for lab, t in [('F16_2226', hms(22, 26, 0)), ('F17_2324', hms(23, 24, 0)), ('end_0019', TEND)]:
    la, lo = at(t); summ[lab] = dict(lat_q=[float(np.quantile(la, q)) for q in (.025, .5, .975)],
                                     lon_q=[float(np.quantile(lo, q)) for q in (.025, .5, .975)])
for f in ('viirs_route_ensemble.npz', 'subset_all.npy'):
    summ['sha256_' + f] = hashlib.sha256(open(dst + f, 'rb').read()).hexdigest()
json.dump(summ, open(dst + 'summary.json', 'w'), indent=1); print(json.dumps(summ, indent=1))
