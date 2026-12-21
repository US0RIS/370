"""Exact DMSP F16/F17/F18 passes over the MH370 corridors on 7-8 March 2014 from SSJ CDF ephemeris (NASA SPDF,
1-s geocentric lat/lon). Reports, for each satellite, the time intervals when the OLS swath (~3000 km wide, +/-1500 km
from nadir) covered (a) the 18:22-19:41 northern segment box 2-9N 90-97E and (b) the E10 post-search posterior
(points sampled from experiments/E02 path samples at their times)."""
import json, numpy as np, cdflib, datetime as dt
OUT = {}
def load(s):
    c = cdflib.CDF(f'data/cache/dmsp_eph/{s}.cdf')
    t = cdflib.cdfepoch.to_datetime(c.varget('Epoch'))
    t = (np.array(t, dtype='datetime64[ms]') - np.datetime64('2014-03-07T00:00')) / np.timedelta64(1, 's')
    return t, c.varget('SC_GEOCENTRIC_LAT'), ((c.varget('SC_GEOCENTRIC_LON') + 180) % 360) - 180
def gcd(a, b, c, d):
    a, b, c, d = map(np.radians, (a, b, c, d))
    return 6371 * np.arccos(np.clip(np.sin(a) * np.sin(c) + np.cos(a) * np.cos(c) * np.cos(b - d), -1, 1))
hhmm = lambda s: '%02d:%02d:%02d' % (s // 3600 % 24, s % 3600 // 60, s % 60)
# posterior path points (E02 combined, times 19:41 .. 00:19)
pts = []
for m in ('LNAV', 'CTT'):
    z = np.load(f'experiments/E02_path_ensemble/out/{m}_samples.npz')
    for k, tt in enumerate(z['times'][:-1]):
        pts.append((tt, z['lat'][k], z['lon'][k]))
for s in ('f16', 'f17', 'f18'):
    t, la, lo = load(s)
    res = {}
    # (a) northern box centre 5.5N 93.5E (box half-diagonal ~550 km)
    d = gcd(la, lo, 5.5, 93.5); w = (d < 1500 - 550) & (t > 17.5 * 3600) & (t < 20 * 3600)
    res['north_box_fully_in_swath'] = [hhmm(t[w].min()), hhmm(t[w].max())] if w.any() else None
    w2 = (d < 1500) & (t > 17.5 * 3600) & (t < 20 * 3600)
    res['north_box_centre_in_swath'] = [hhmm(t[w2].min()), hhmm(t[w2].max())] if w2.any() else None
    # (b) fraction of posterior sample points inside swath at the sample's time (+/- 0 s) -> use satellite position at that time
    hits = []
    for tt, pla, plo in pts:
        i = np.searchsorted(t, tt)
        if i <= 0 or i >= len(t): continue
        dd = gcd(la[i], lo[i], pla, plo)
        hits.append(float((dd < 1500).mean()))
    res['posterior_point_hit_frac_at_E02_times'] = round(float(np.mean(hits)), 3)
    # passes over the southern corridor box 15-40S 85-100E between 19:00 and 00:30
    d3 = gcd(la, lo, -27.5, 92.5); w3 = (d3 < 1500) & (t > 19 * 3600) & (t < 24.5 * 3600)
    segs = []
    if w3.any():
        tt = t[w3]; br = np.where(np.diff(tt) > 60)[0]
        for a, b in zip(np.r_[0, br + 1], np.r_[br, len(tt) - 1]): segs.append([hhmm(tt[a]), hhmm(tt[b])])
    res['south_corridor_centre_27.5S_92.5E_in_swath'] = segs
    OUT[s] = res; print(s, json.dumps(res))
json.dump(OUT, open('experiments/E13_dmsp_ols_thermal/passes.json', 'w'), indent=1)

# ---- where would the aircraft be when F16 / F17 scanned it? (E02 LNAV+CTT samples, weighted by mode weights) ----
W = json.load(open('experiments/E02_path_ensemble/out/combined_summary.json'))['with2314']['mode_weights']
det = {}
for s in ('f16', 'f17'):
    t, la, lo = load(s)
    rows = []
    for m in ('LNAV', 'CTT'):
        z = np.load(f'experiments/E02_path_ensemble/out/{m}_samples.npz'); T = z['times'][:-1]
        n = z['lat'].shape[1]; take = np.random.default_rng(0).choice(n, int(round(W[m] * 2000)), replace=False)
        for j in take:
            tg = np.arange(21.5 * 3600, 24.3 * 3600, 10.0)
            alat = np.interp(tg, T, z['lat'][:-1, j]); alon = np.interp(tg, T, z['lon'][:-1, j])
            i = np.searchsorted(t, tg).clip(1, len(t) - 1)
            d = gcd(la[i], lo[i], alat, alon)
            k = np.argmin(d)
            if d[k] < 1500: rows.append((tg[k], alat[k], alon[k], d[k]))
    rows = np.array(rows)
    frac = len(rows) / (2000.0)
    det[s] = dict(frac_posterior_in_swath=round(frac, 3),
                  scan_time_range=[hhmm(rows[:, 0].min()), hhmm(rows[:, 0].max())] if len(rows) else None,
                  aircraft_lat_range=[round(float(rows[:, 1].min()), 2), round(float(rows[:, 1].max()), 2)] if len(rows) else None,
                  aircraft_lon_range=[round(float(rows[:, 2].min()), 2), round(float(rows[:, 2].max()), 2)] if len(rows) else None,
                  offnadir_km_median=round(float(np.median(rows[:, 3])), 0) if len(rows) else None)
    np.save(f'experiments/E13_dmsp_ols_thermal/{s}_scan_positions.npy', rows)
    print(s, det[s])
json.dump(dict(passes=OUT, aircraft_in_swath=det), open('experiments/E13_dmsp_ols_thermal/passes.json', 'w'), indent=1)
