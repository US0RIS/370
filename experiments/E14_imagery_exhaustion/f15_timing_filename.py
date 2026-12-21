"""F15 OLS orbit timing, method 3: calibrate the EOG/'Light Every Night' filename time convention against
independent ephemeris (NASA SPDF SSJ CDFs, 1-s geocentric lat/lon) for satellites whose OLS orbits are in the same
bucket AND that have SPDF ephemeris on the same date (F18 2013-03-07, F16 2010-03-07, plus F16/F17/F18 2014-03-07 where
the bucket has orbits).  For each orbit file:
  * nadir track = cells whose 'samples' value (OLS cross-track sample index, 1..1465) is within +/-15 of 733;
  * for every nadir point, the ephemeris time of closest approach within [t_file - 1 h, t_file + 4 h] and its miss distance;
  * Delta_eq = time of the equator crossing on the nadir track minus the filename time;
  * Delta(lat) curve to check whether the file time is a fixed orbital phase.
If Delta_eq is the same (to ~1 min) for every validation orbit, the convention is established and transfers to F15
(same EOG processing chain, same OLS sampling), giving F15 nadir-track times.  Output: f15_timing_filename.json."""
import json, sys, numpy as np, rasterio, cdflib, datetime as dt
B = '/vsicurl/https://globalnightlight.s3.amazonaws.com/'
EPH = 'data/cache/dmsp_eph/'

def nadir_track(key, dec=4):
    with rasterio.open(B + key + '.night.OIS.samples.co.tif') as r:
        a = r.read(1, out_shape=(r.height // dec, r.width // dec))
        tr = r.transform * r.transform.scale(r.width / a.shape[1], r.height / a.shape[0])
    lat = tr.f + (np.arange(a.shape[0]) + .5) * tr.e; lon = tr.c + (np.arange(a.shape[1]) + .5) * tr.a
    pts = []
    for j in range(a.shape[0]):
        row = a[j].astype(int); m = (row > 0) & (abs(row - 733) < 15)
        if m.any():
            # longitudes may wrap; use circular mean
            L = np.radians(lon[m]); pts.append((lat[j], float(np.degrees(np.arctan2(np.sin(L).mean(), np.cos(L).mean())))))
    return np.array(pts)

def load_eph(fn, day0):
    c = cdflib.CDF(EPH + fn)
    t = np.array(cdflib.cdfepoch.to_datetime(c.varget('Epoch')), dtype='datetime64[ms]')
    t = (t - np.datetime64(day0)) / np.timedelta64(1, 's')
    return t, c.varget('SC_GEOCENTRIC_LAT'), ((c.varget('SC_GEOCENTRIC_LON') + 180) % 360) - 180

def gcd(a, b, c, d):
    a, b, c, d = map(np.radians, (a, b, c, d))
    return 6371 * np.arccos(np.clip(np.sin(a) * np.sin(c) + np.cos(a) * np.cos(c) * np.cos(b - d), -1, 1))

def analyse(key, eph, day0):
    t, la, lo = eph
    hh, mm = int(key[-4:-2]), int(key[-2:]); tf = hh * 3600 + mm * 60
    pts = nadir_track(key)
    w = (t > tf - 3600) & (t < tf + 4 * 3600)
    tw, law, low = t[w], la[w], lo[w]
    if len(tw) < 100: return None
    res = []
    for p_la, p_lo in pts[::3]:
        d = gcd(law, low, p_la, p_lo); i = int(np.argmin(d))
        res.append((p_la, p_lo, tw[i] - tf, d[i]))
    res = np.array(res)
    good = res[:, 3] < 30
    # equator crossing time: interpolate dt vs lat on the good points
    g = res[good]; o = np.argsort(g[:, 0])
    dt_eq = float(np.interp(0.0, g[o, 0], g[o, 2])) if g[:, 0].min() < 0 < g[:, 0].max() else None
    lo_eq = float(np.interp(0.0, g[o, 0], g[o, 1])) if dt_eq is not None else None
    # direction (descending if lat decreases with time)
    slope = np.polyfit(g[:, 2], g[:, 0], 1)[0]
    return dict(file=key, file_time_s=tf, n_nadir=int(len(res)), n_matched_lt30km=int(good.sum()),
                median_miss_km=float(np.median(res[:, 3])), p95_miss_km=float(np.percentile(res[:, 3], 95)),
                delta_eq_s=dt_eq, lon_eq=lo_eq, direction='descending' if slope < 0 else 'ascending',
                delta_first_s=float(g[np.argmin(g[:, 2]), 2]), lat_first=float(g[np.argmin(g[:, 2]), 0]),
                delta_last_s=float(g[np.argmax(g[:, 2]), 2]), lat_last=float(g[np.argmax(g[:, 2]), 0]),
                curve=[[round(float(a), 2), round(float(c), 1)] for a, _, c, _ in res[good][::4]])

def list_orbits(prefix):
    import re, urllib.request
    x = urllib.request.urlopen('https://globalnightlight.s3.amazonaws.com/?list-type=2&prefix=' + prefix).read().decode()
    return sorted(set(re.findall(r'(F\d{2}\d{4}/F\d{14})\.night\.OIS\.samples', x)))

if __name__ == '__main__':
    out = {'validation': []}
    sets = [('F182013/F1820130307', 'f18_20130307.cdf', '2013-03-07'),
            ('F162010/F1620100307', 'f16_20100307.cdf', '2010-03-07'),
            ('F152007/F1520070307', 'f15_20070307.cdf', '2007-03-07'),
            ('F152004/F1520040307', 'f15_20040307.cdf', '2004-03-07'),
            ('F142003/F1420030307', 'f14_20030307.cdf', '2003-03-07')]
    for pre, cdf, day0 in sets:
        eph = load_eph(cdf, day0)
        for key in list_orbits(pre)[::2]:
            r = analyse(key, eph, day0)
            if r:
                print(key, r['direction'], 'eq %.0f first %.0f (lat %.1f) last %.0f (lat %.1f) miss %.1f km n=%d' % (
                    r['delta_eq_s'] or -1, r['delta_first_s'], r['lat_first'], r['delta_last_s'], r['lat_last'], r['median_miss_km'], r['n_matched_lt30km']))
                out['validation'].append(r)
    json.dump(out, open('experiments/E14_imagery_exhaustion/f15_timing_filename_validation.json', 'w'), indent=1)
