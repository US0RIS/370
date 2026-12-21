"""F15 timing, method 5 (DIRECT EPHEMERIS): the CSU SSM/I FCDR V02 (NOAA CDR, s3://noaa-cdr-microwave-imager-brit-temp-csu-pds,
open) contains F15 SSM/I orbits for 2014 with per-scan time and spacecraft sub-point lat/lon/alt.  SSM/I and OLS fly on
the same spacecraft, so this IS an F15 ephemeris for 7 March 2014.
For each F15 OLS night orbit file of 7 March 2014 (globalnightlight bucket) the OLS nadir track (samples == 733) is
matched to the SSM/I spacecraft sub-point; the match distance tests consistency (expect ~5 km, as for F14/F15/F16/F18
against SPDF in f15_timing_filename.py).  Output: f15_ephemeris_ssmi.json, data/cache/e14/f15_eph_20140307.npz
(t [s since 2014-03-07 00:00], lat, lon, alt)."""
import glob, json, sys, numpy as np, netCDF4 as N
sys.path.insert(0, 'experiments/E14_imagery_exhaustion')
from f15_timing_filename import nadir_track, gcd, list_orbits

def load_ssmi():
    T, LA, LO, AL = [], [], [], []
    for f in sorted(glob.glob('data/cache/e14/ssmi/CSU_SSMI_FCDR_V02R00_F15_D2014030*.nc')):
        d = N.Dataset(f)
        t = d['scan_time_lores']; tt = N.num2date(t[:], t.units, only_use_cftime_datetimes=False)
        s = (np.array(tt, dtype='datetime64[ms]') - np.datetime64('2014-03-07T00:00')) / np.timedelta64(1, 's')
        T.append(s); LA.append(d['spacecraft_lat_lores'][:]); LO.append(d['spacecraft_lon_lores'][:]); AL.append(d['spacecraft_alt_lores'][:])
    t = np.concatenate(T); o = np.argsort(t); t, i = np.unique(t[o], return_index=True)
    la = np.concatenate(LA)[o][i]; lo = ((np.concatenate(LO)[o][i] + 180) % 360) - 180; al = np.concatenate(AL)[o][i]
    return t, np.asarray(la, float), np.asarray(lo, float), np.asarray(al, float)

if __name__ == '__main__':
    t, la, lo, al = load_ssmi()
    np.savez('data/cache/e14/f15_eph_20140307.npz', t=t, lat=la, lon=lo, alt=al)
    print('SSM/I F15 ephemeris: %d scans, %.0f..%.0f s, median dt %.2f s, alt %.0f..%.0f km' % (len(t), t.min(), t.max(), np.median(np.diff(t)), al.min(), al.max()))
    # nodes and period
    k = np.where((la[:-1] < 0) & (la[1:] >= 0))[0]; asc = t[k] + (t[k + 1] - t[k]) * (-la[k]) / (la[k + 1] - la[k])
    k = np.where((la[:-1] > 0) & (la[1:] <= 0))[0]; dsc = t[k] + (t[k + 1] - t[k]) * (la[k]) / (la[k] - la[k + 1])
    dlon = [float(np.interp(x, t, lo)) for x in dsc]
    out = {'source': 'CSU SSM/I FCDR V02R00 F15 (NOAA CDR, AWS NODD)', 'n_scans': int(len(t)),
           'period_s_from_desc_nodes': float(np.median(np.diff(dsc))), 'desc_nodes_utc_s': [float(x) for x in dsc],
           'desc_node_lon': dlon, 'orbits': []}
    for key in list_orbits('F152014/F1520140307'):
        tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
        w = (t > tf - 3600) & (t < tf + 4 * 3600)
        if w.sum() < 1000: continue
        tw, law, low = t[w], la[w], lo[w]
        pts = nadir_track(key)[::3]; res = []
        for a, b in pts:
            d = gcd(law, low, a, b); i = int(np.argmin(d)); res.append((a, b, tw[i], d[i]))
        res = np.array(res); g = res[res[:, 3] < 30]
        if len(g) < 50:
            print(key, 'no ephemeris match (median miss %.0f km) - SSM/I file gap?' % np.median(res[:, 3])); continue
        o = np.argsort(g[:, 0]); tn = float(np.interp(0, g[o, 0], g[o, 2]))
        r = dict(file=key, file_time_s=tf, n=int(len(res)), median_miss_km=float(np.median(res[:, 3])),
                 p95_miss_km=float(np.percentile(res[:, 3], 95)), nadir_equator_time_s=tn, node_minus_file_s=tn - tf,
                 t_lat75_s=float(np.interp(74.9, g[o, 0], g[o, 2])), t_latm65_s=float(np.interp(-64.9, g[o, 0], g[o, 2])),
                 direction='descending' if np.polyfit(g[:, 2], g[:, 0], 1)[0] < 0 else 'ascending')
        hh = lambda s: '%02d:%02d:%02d' % (s // 3600 % 24, s % 3600 // 60, s % 60)
        print(key, r['direction'], 'nadir miss median %.1f km p95 %.1f; equator %s (file %+.0f s); 75N %s, 65S %s' % (
            r['median_miss_km'], r['p95_miss_km'], hh(tn), tn - tf, hh(r['t_lat75_s']), hh(r['t_latm65_s'])))
        out['orbits'].append(r)
    json.dump(out, open('experiments/E14_imagery_exhaustion/f15_ephemeris_ssmi.json', 'w'), indent=1)
