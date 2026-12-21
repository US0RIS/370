"""Which E02 posterior aircraft positions did F15 OLS scan on 7 March 2014, and when?  Uses ONLY the F15 ephemeris
(f15_eph_20140307.npz from the SSM/I FCDR) and the OLS 'samples' layer (swath extent).  No image pixels are read.
For each E02 path sample (modes LNAV/CTT/CTH, mode weights from combined_summary.json; positions interpolated along the
great circle between handshake fixes) the scan time is the time of closest approach of the F15 sub-point to the
aircraft's simultaneous position; the position is in the swath if the cross-track distance is < the OLS half-swath
(1,480 km) AND the OLS samples layer at that place is non-zero for that orbit.
Output: f15_coverage.json, data/cache/e14/f15_scan_positions.npz (lat, lon, t_scan, weight, mode, heading)."""
import json, numpy as np, rasterio, sys
sys.path.insert(0, 'experiments/E14_imagery_exhaustion')
from f15_timing_filename import gcd
E = np.load('data/cache/e14/f15_eph_20140307.npz'); te, lae, loe = E['t'], E['lat'], E['lon']
W = json.load(open('experiments/E02_path_ensemble/out/combined_summary.json'))['with2314']['mode_weights']
B = '/vsicurl/https://globalnightlight.s3.amazonaws.com/F152014/'

def slerp(la1, lo1, la2, lo2, f):
    p1 = np.array([np.cos(np.radians(la1)) * np.cos(np.radians(lo1)), np.cos(np.radians(la1)) * np.sin(np.radians(lo1)), np.sin(np.radians(la1))])
    p2 = np.array([np.cos(np.radians(la2)) * np.cos(np.radians(lo2)), np.cos(np.radians(la2)) * np.sin(np.radians(lo2)), np.sin(np.radians(la2))])
    om = np.arccos(np.clip((p1 * p2).sum(0), -1, 1)); so = np.where(om < 1e-9, 1, np.sin(om))
    p = (np.sin((1 - f) * om) / so) * p1 + (np.sin(f * om) / so) * p2
    p = np.where(om < 1e-9, p1, p)
    return np.degrees(np.arcsin(p[2])), np.degrees(np.arctan2(p[1], p[0]))

def bearing(la1, lo1, la2, lo2):
    a, b, c, d = map(np.radians, (la1, lo1, la2, lo2))
    return np.degrees(np.arctan2(np.sin(d - b) * np.cos(c), np.cos(a) * np.sin(c) - np.sin(a) * np.cos(c) * np.cos(d - b))) % 360

def sample_ok(orbit, la, lo, dec=8):
    with rasterio.open(B + f'F1520140307{orbit}.night.OIS.samples.co.tif') as r:
        a = r.read(1, out_shape=(r.height // dec, r.width // dec))
        tr = r.transform * r.transform.scale(r.width / a.shape[1], r.height / a.shape[0])
    rows, cols = rasterio.transform.rowcol(tr, lo, la); rows, cols = np.array(rows), np.array(cols)
    ok = (rows >= 0) & (rows < a.shape[0]) & (cols >= 0) & (cols < a.shape[1])
    out = np.zeros(len(la), int); out[ok] = a[rows[ok], cols[ok]]
    return out

if __name__ == '__main__':
    res = {}
    allp = []
    for mode in ('LNAV', 'CTT', 'CTH'):
        z = np.load(f'experiments/E02_path_ensemble/out/{mode}_samples.npz'); T = z['times']
        n = z['lat'].shape[1]
        # dense time grid over the whole post-19:41 flight, 10 s
        tg = np.arange(T[0], T[-2], 10.0)
        k = np.clip(np.searchsorted(T, tg) - 1, 0, len(T) - 2); f = (tg - T[k]) / (T[k + 1] - T[k])
        sat_la = np.interp(tg, te, lae); sat_lo = np.degrees(np.unwrap(np.radians(loe)))
        sat_lo = ((np.interp(tg, te, sat_lo) + 180) % 360) - 180
        for s in range(n):
            la, lo = slerp(z['lat'][k, s], z['lon'][k, s], z['lat'][k + 1, s], z['lon'][k + 1, s], f)
            d = gcd(sat_la, sat_lo, la, lo)
            # local minima of distance = closest approaches (one per satellite pass)
            m = np.where((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:]) & (d[1:-1] < 1480))[0] + 1
            for i in m:
                hd = bearing(z['lat'][k[i], s], z['lon'][k[i], s], z['lat'][k[i] + 1, s], z['lon'][k[i] + 1, s])
                allp.append((la[i], lo[i], tg[i], d[i], W[mode] / n, ('LNAV', 'CTT', 'CTH').index(mode), hd))
    A = np.array(allp)
    # assign to OLS orbit file by scan time
    files = {'1825': (66300, 72400), '2006': (72360, 78500), '2148': (78480, 84600)}
    for orb, (a, b) in files.items():
        w = (A[:, 2] >= a) & (A[:, 2] < b)
        if not w.any(): continue
        ok = sample_ok(orb, A[w, 0], A[w, 1]) > 0
        sub = A[w][ok]
        hh = lambda s: '%02d:%02d:%02d' % (s // 3600 % 24, s % 3600 // 60, s % 60)
        res[orb] = dict(weight_imaged=float(sub[:, 4].sum()), n=int(len(sub)),
                        t_scan=[hh(sub[:, 2].min()), hh(np.median(sub[:, 2])), hh(sub[:, 2].max())],
                        lat=[float(sub[:, 0].min()), float(sub[:, 0].max())], lon=[float(sub[:, 1].min()), float(sub[:, 1].max())],
                        offnadir_km_median=float(np.median(sub[:, 3])), offnadir_km_max=float(sub[:, 3].max()))
        print(orb, res[orb])
        np.savez(f'data/cache/e14/f15_scan_positions_{orb}.npz', A=sub, cols='lat lon t_scan offnadir_km weight mode heading')
    json.dump(res, open('experiments/E14_imagery_exhaustion/f15_coverage.json', 'w'), indent=1)
