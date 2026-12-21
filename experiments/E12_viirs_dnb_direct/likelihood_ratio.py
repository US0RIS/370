"""Compare aircraft-position density at 18:55:37 (from the E05 route-family Monte Carlo, SATCOM-consistent samples)
with the density of chance point lights (E12 census, 7 March granule and dark nights 1-8 March) at the candidate.
LR = p_det * f_ac(x) / lambda_bg(x)  (p_det reported separately; f, lambda per km2). Prior-dependence is reported by
re-weighting the turn-time prior."""
import sys, json, numpy as np
sys.argv = ['x']; sys.path.insert(0, 'experiments/E05_viirs_pixel_consistency'); sys.path.insert(0, 'src')
import sensitivity as s
z = np.load('experiments/E05_viirs_pixel_consistency/out_sensitivity_mc.npz')
keys = list(s.NOMINAL.keys())
P = {k: z[k] for k in keys}
ok = z['c_satcom'] < 21.03
Pok = {k: v[ok] for k, v in P.items()}
lat = []; lon = []
n = ok.sum()
for i in range(0, n, 2000):
    sub = {k: v[i:i + 2000] for k, v in Pok.items()}
    T, LA, LO, TR, GS, alt = s.fly(sub)
    la, lo = s.at(s.T_PIX, T, LA, LO)
    # sea-level apparent position (what VIIRS would map): shift WEST by h*tan(vz) along az 279 deg
    d = alt * np.tan(np.radians(s.VIEW_ZEN))
    from flight import gc_dest
    a_la, a_lo = gc_dest(la[0], lo[0], 279.0, d)
    lat.append(a_la); lon.append(a_lo)
lat = np.concatenate(lat); lon = np.concatenate(lon)
np.savez_compressed('experiments/E12_viirs_dnb_direct/apparent_pos_185537.npz', lat=lat, lon=lon, t_turn=Pok['t_turn'])
C = json.load(open('experiments/E12_viirs_dnb_direct/census.json'))
LAT, LON = 5.36855, 94.12915
def km(a, b, c, d): return np.hypot((a - c) * 111.2, (b - d) * 111.2 * np.cos(np.radians(5.4)))
res = {'n_satcom_ok': int(n)}
for R in (2.0, 5.0, 10.0):
    res[f'f_ac_per_km2_R{R:g}'] = float((km(lat, lon, LAT, LON) < R).mean() / (np.pi * R * R))
zc = C['candidate']['det']['z']
dark = [k for k in C['all_detections'] if k[:9] <= 'd20140308']
for lab, nights in [('same_granule', [k for k in dark if k.startswith('d20140307')]), ('dark_nights_1_8_Mar', dark)]:
    for Rb in (50.0, 100.0, 200.0):
        cnt = 0; area = 0.0
        for k in nights:
            dets = C['all_detections'][k]
            cnt += sum(1 for d in dets if d['z'] >= zc and 2.0 < km(d['lat'], d['lon'], LAT, LON) < Rb)
            # approximate valid area in the disc: assume full validity (open sea fraction computed below)
            area += np.pi * Rb ** 2
        res[f'lambda_{lab}_R{Rb:g}_per_km2'] = cnt / area
        res[f'count_{lab}_R{Rb:g}'] = cnt
# apparent-position band: area containing 95% of samples on a 0.02 deg grid
H, xe, ye = np.histogram2d(lon, lat, bins=[np.arange(92, 97, 0.02), np.arange(3, 9, 0.02)])
v = np.sort(H.ravel())[::-1]; c = np.cumsum(v) / v.sum(); thr = v[np.searchsorted(c, 0.95)]
cell = (0.02 * 111.2) ** 2 * np.cos(np.radians(5.4))
res['hpd95_area_km2'] = float((H >= thr).sum() * cell)
in_band = []
for d in C['all_detections'][[k for k in dark if k.startswith('d20140307')][0]]:
    i = np.searchsorted(xe, d['lon']) - 1; j = np.searchsorted(ye, d['lat']) - 1
    if 0 <= i < H.shape[0] and 0 <= j < H.shape[1] and H[i, j] >= thr: in_band.append(d)
res['detections_0307_in_hpd95'] = [dict(lat=d['lat'], lon=d['lon'], z=round(d['z'], 1)) for d in in_band]
# turn-time prior sensitivity: f at R=5 km re-weighted to N(18:36:39, sd) priors
for sd in (60, 180, 360):
    w = np.exp(-0.5 * ((Pok['t_turn'] - s.hms(18, 36, 39)) / sd) ** 2); w /= w.sum()
    res[f'f_ac_R5_turnprior_sd{sd}s'] = float((w * (km(lat, lon, LAT, LON) < 5)).sum() / (np.pi * 25))
lam = res['lambda_dark_nights_1_8_Mar_R100_per_km2']
res['LR_over_pdet_R5_uniformprior'] = res['f_ac_per_km2_R5'] / lam if lam > 0 else None
json.dump(res, open('experiments/E12_viirs_dnb_direct/likelihood_ratio.json', 'w'), indent=1)
print(json.dumps(res, indent=1))
