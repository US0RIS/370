"""F15 OLS orbit timing, method 4: the EOG 'li' layer is a deterministic LUNAR illuminance model evaluated at each
pixel's observation time (shown by li_explore.py: ln li tracks moon elevation, not sun elevation, which is why E13's
solar-elevation collapse failed).  Moon elevation at a fixed place changes by up to ~0.25 deg/min, and ln li changes by
~1 per degree below the horizon, so li is a clock.

Steps
 1. Calibration (true times from SPDF SSJ ephemeris): along the nadir track of validation orbits, compute moon
    elevation/phase/distance at the true time (PyEphem) and fit ln li = F(moon_el) + c(orbit) with F a cubic spline
    in moon elevation (c absorbs phase/distance; it is a free nuisance per orbit).
 2. Timing model for any orbit: circular orbit, i = 98.8 deg, P from file spacing; time along nadir track
    t = t_node + (u - u_node)/360 * P with sin(lat_gc) = sin(i) sin(u); each sampled swath pixel takes the time of the
    nearest nadir point.  Unknown: t_node (one scalar).
 3. Fit t_node by minimising the robust misfit of ln li - F(moon_el(t)) - c over t_node (grid 1 s) and c.
 4. Blind validation: apply step 3 to validation orbits NOT used in the calibration and compare with the ephemeris
    equator-crossing time; report bias and scatter.  Then apply to F15 2014-03-07 orbits (20:06, 21:48, 18:25).
Output: f15_timing_moon.json"""
import sys, json, numpy as np, rasterio, ephem, datetime as dt
from scipy.interpolate import UnivariateSpline
sys.path.insert(0, 'experiments/E14_imagery_exhaustion')
from f15_timing_filename import load_eph, gcd, B
I = np.radians(98.8)

def read_layers(key, dec=16):
    out = {}
    for lay in ('samples', 'li'):
        with rasterio.open(B + key + f'.night.OIS.{lay}.co.tif') as r:
            out[lay] = r.read(1, out_shape=(r.height // dec, r.width // dec)).astype(float)
            tr = r.transform * r.transform.scale(r.width / out[lay].shape[1], r.height / out[lay].shape[0])
    lat = tr.f + (np.arange(out['li'].shape[0]) + .5) * tr.e; lon = tr.c + (np.arange(out['li'].shape[1]) + .5) * tr.a
    return out['samples'], out['li'], lat, lon

def nadir(S, lat, lon):
    pts = []
    for j in range(len(lat)):
        m = (S[j] > 0) & (abs(S[j] - 733) < 25)
        if m.any():
            L = np.radians(lon[m]); pts.append((lat[j], np.degrees(np.arctan2(np.sin(L).mean(), np.cos(L).mean()))))
    return np.array(pts)

def moon_el(T, la, lo):
    """T: list of datetimes; returns moon apparent altitude (deg, no refraction) and phase."""
    o = ephem.Observer(); o.pressure = 0; o.elevation = 0; m = ephem.Moon()
    el = np.empty(len(T)); ph = np.empty(len(T))
    for k, (tt, a, b) in enumerate(zip(T, la, lo)):
        o.lat, o.lon, o.date = np.radians(a), np.radians(b), ephem.Date(tt)
        m.compute(o); el[k] = np.degrees(float(m.alt)); ph[k] = m.moon_phase
    return el, ph

def u_of_lat(lat, direction):
    gc = np.degrees(np.arctan(0.99330562 * np.tan(np.radians(lat))))  # geodetic -> geocentric
    u = np.degrees(np.arcsin(np.clip(np.sin(np.radians(gc)) / np.sin(I), -1, 1)))
    return u if direction == 'ascending' else 180 - u   # descending: u in (90, 270)

def sample_pixels(S, L, lat, lon, step=3):
    jj, ii = np.nonzero((S > 0) & (L > 0))
    sel = np.arange(0, len(jj), step)
    return lat[jj[sel]], lon[ii[sel]], L[jj[sel], ii[sel]]

def pixel_times(plat, plon, nad, direction, P):
    """seconds from the node for each pixel = time of nearest nadir point (equirectangular nearest, fine at 8 km)."""
    tn = u_of_lat(nad[:, 0], direction) / 360 * P
    if direction == 'descending': tn = (u_of_lat(nad[:, 0], direction) - 180) / 360 * P
    x = np.radians(nad[:, 1]); y = np.radians(nad[:, 0])
    out = np.empty(len(plat))
    for k in range(0, len(plat), 5000):
        a = np.radians(plat[k:k + 5000])[:, None]; b = np.radians(plon[k:k + 5000])[:, None]
        d = (np.cos(a) * np.cos(y) * np.cos(b - x) + np.sin(a) * np.sin(y))
        out[k:k + 5000] = tn[np.argmax(d, axis=1)]
    return out

def direction_of(nad):
    # nadir points are listed north->south (row order); direction from sample orientation is ambiguous,
    # so use the longitude drift: on an ascending pass (moving north) Earth rotates east underneath -> the track
    # drifts WEST going north; descending pass drifts west going south. Both drift west with time, so:
    # ascending: lon decreases with increasing lat; descending: lon increases with increasing lat.
    s = np.polyfit(nad[:, 0], np.unwrap(np.radians(nad[:, 1])), 1)[0]
    return 'ascending' if s < 0 else 'descending'

class Model:
    def __init__(self, el, lnli):
        o = np.argsort(el); e, y = el[o], lnli[o]
        bins = np.arange(np.floor(e.min()), np.ceil(e.max()) + 1, 1.0)
        c = np.digitize(e, bins); xs, ys = [], []
        for b in np.unique(c):
            m = c == b
            if m.sum() > 5: xs.append(np.median(e[m])); ys.append(np.median(y[m]))
        self.sp = UnivariateSpline(xs, ys, k=3, s=len(xs) * 0.01); self.lo, self.hi = min(xs), max(xs)
    def __call__(self, el):
        return self.sp(np.clip(el, self.lo, self.hi))

def misfit(tnode, plat, plon, pt, lnli, F, day0):
    T = [day0 + dt.timedelta(seconds=float(tnode + s)) for s in pt]
    el, _ = moon_el(T, plat, plon)
    ok = (el > F.lo) & (el < F.hi)
    if ok.sum() < 50: return np.inf, np.nan, 0
    r = lnli[ok] - F(el[ok]); c = np.median(r)
    return float(np.median(np.abs(r - c))), float(c), int(ok.sum())

def fit_orbit(key, F, day0, P, t_guess, span=3600, coarse=60):
    S, L, lat, lon = read_layers(key)
    nad = nadir(S, lat, lon); d = direction_of(nad)
    plat, plon, li = sample_pixels(S, L, lat, lon, step=7)
    rng = np.random.default_rng(0); sel = rng.choice(len(plat), min(1500, len(plat)), replace=False)
    plat, plon, li = plat[sel], plon[sel], li[sel]
    pt = pixel_times(plat, plon, nad, d, P); lnli = np.log(li)
    grid = np.arange(t_guess - span, t_guess + span + 1, coarse)
    m = [misfit(g, plat, plon, pt, lnli, F, day0)[0] for g in grid]
    g0 = grid[int(np.argmin(m))]
    fine = np.arange(g0 - 2 * coarse, g0 + 2 * coarse + 1, 2)
    mf = [misfit(g, plat, plon, pt, lnli, F, day0) for g in fine]
    k = int(np.argmin([x[0] for x in mf]))
    # 1-sigma-ish width: where misfit rises 10% above min
    mm = np.array([x[0] for x in mf]); w = fine[mm < mm[k] * 1.1]
    return dict(file=key, direction=d, t_node_s=float(fine[k]), misfit=mf[k][0], c=mf[k][1], n=mf[k][2],
                width_10pct_s=[float(w.min()), float(w.max())], coarse_curve=[[float(a), float(b)] for a, b in zip(grid, m)])

def calib_points(key, cdf, day0s):
    t, la, lo = load_eph(cdf, day0s)
    tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
    w = (t > tf - 3600) & (t < tf + 4 * 3600); t, la, lo = t[w], la[w], lo[w]
    S, L, lat, lon = read_layers(key)
    plat, plon, li = sample_pixels(S, L, lat, lon, step=11)
    rng = np.random.default_rng(1); sel = rng.choice(len(plat), min(1500, len(plat)), replace=False)
    plat, plon, li = plat[sel], plon[sel], li[sel]
    # true time of each pixel = ephemeris time of the sub-satellite point closest to the pixel (cross-track scan)
    D0 = dt.datetime.fromisoformat(day0s); T = []
    for a, b in zip(plat, plon):
        T.append(D0 + dt.timedelta(seconds=float(t[np.argmin(gcd(la, lo, a, b))])))
    el, ph = moon_el(T, plat, plon)
    # true node time (equator crossing of the sub-satellite point) for later validation
    s = np.sign(la); k = np.where(np.diff(s) != 0)[0]
    tn = [float(t[i] + (t[i + 1] - t[i]) * (-la[i]) / (la[i + 1] - la[i])) for i in k]
    return el, np.log(li), ph.mean(), tn

if __name__ == '__main__':
    P = 101.77 * 60
    VAL = [('F152007/F15200703071412', 'f15_20070307.cdf', '2007-03-07'),
           ('F152004/F15200403071053', 'f15_20040307.cdf', '2004-03-07'),
           ('F182013/F18201303071133', 'f18_20130307.cdf', '2013-03-07'),
           ('F162010/F16201003071122', 'f16_20100307.cdf', '2010-03-07'),
           ('F142003/F14200303071137', 'f14_20030307.cdf', '2003-03-07')]
    cal = {}
    for key, cdf, d in VAL:
        el, y, ph, tn = calib_points(key, cdf, d); cal[key] = (el, y, ph, tn, cdf, d)
        print('calib', key, 'phase %.2f' % ph, 'moon el %.1f..%.1f' % (el.min(), el.max()), 'nodes', [round(x) for x in tn])
    out = {'blind_validation': [], 'f15_2014': []}
    # leave-one-out: model from the other orbits (each with its own offset c via iterative centring)
    for key in cal:
        others = [k for k in cal if k != key]
        el = np.concatenate([cal[k][0] for k in others]); y = np.concatenate([cal[k][1] for k in others])
        # remove per-orbit offset relative to the first model fit
        F = Model(el, y)
        for _ in range(3):
            yy = np.concatenate([cal[k][1] - np.median(cal[k][1] - F(cal[k][0])) for k in others]); F = Model(el, yy)
        el0, y0, ph, tn, cdf, d = cal[key]
        tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
        tn_true = min(tn, key=lambda x: abs(x - (tf + 1550)))
        r = fit_orbit(key, F, dt.datetime.fromisoformat(d), P, t_guess=tf + 1550, span=2400)
        r['t_node_true_s'] = tn_true; r['error_s'] = r['t_node_s'] - tn_true
        r['model_resid_mad_true_time'] = float(np.median(np.abs(y0 - F(el0) - np.median(y0 - F(el0)))))
        print('BLIND', key, 'fit %.0f true %.0f error %+.0f s misfit %.3f width %s' % (r['t_node_s'], tn_true, r['error_s'], r['misfit'], r['width_10pct_s']))
        out['blind_validation'].append({k: v for k, v in r.items() if k != 'coarse_curve'})
    # final model from all calibration orbits
    el = np.concatenate([cal[k][0] for k in cal]); y = np.concatenate([cal[k][1] for k in cal]); F = Model(el, y)
    for _ in range(3):
        yy = np.concatenate([cal[k][1] - np.median(cal[k][1] - F(cal[k][0])) for k in cal]); F = Model(el, yy)
    D = dt.datetime(2014, 3, 7)
    for key in sys.argv[1:] or ['F152014/F15201403072006', 'F152014/F15201403072148', 'F152014/F15201403071825']:
        tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
        r = fit_orbit(key, F, D, P, t_guess=tf + 3000, span=5400, coarse=60)
        print('F15 2014', key, r['direction'], 'node %.0f s = %s UTC, misfit %.3f, width %s' % (
            r['t_node_s'], str(dt.timedelta(seconds=r['t_node_s'])), r['misfit'], r['width_10pct_s']))
        out['f15_2014'].append(r)
    json.dump(out, open('experiments/E14_imagery_exhaustion/f15_timing_moon.json', 'w'), indent=1)

# ---------------------------------------------------------------------------------------------------------------
# Method 4b (self-calibrating "collapse"): within one orbit the lunar phase/distance are constant, so ln li must be a
# single-valued function of topocentric moon elevation.  For a trial node time the per-pixel moon elevation is
# computed (vectorised: geocentric RA/Dec/HP from PyEphem on a 1-min grid, GMST formula, parallax correction);
# misfit = MAD of ln li about its binned-median curve vs elevation.  No cross-orbit calibration needed.
class MoonFast:
    def __init__(self, day0, hours=30):
        self.day0 = day0; m = ephem.Moon(); self.ts = np.arange(-6 * 3600, hours * 3600, 60.0)
        ra, de, hp = [], [], []
        for s in self.ts:
            m.compute(ephem.Date(day0 + dt.timedelta(seconds=float(s))), epoch=ephem.Date(day0 + dt.timedelta(seconds=float(s))))
            ra.append(float(m.g_ra)); de.append(float(m.g_dec))
            hp.append(np.arcsin(6378.137 / (float(m.earth_distance) * 149597870.7)))
        self.ra, self.de, self.hp = np.unwrap(ra), np.array(de), np.array(hp)
        self.jd0 = ephem.julian_date(ephem.Date(day0))
    def el(self, s, la, lo):
        ra = np.interp(s, self.ts, self.ra); de = np.interp(s, self.ts, self.de); hp = np.interp(s, self.ts, self.hp)
        jd = self.jd0 + s / 86400.0; T = (jd - 2451545.0) / 36525
        gmst = np.radians((280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T * T) % 360)
        H = gmst + np.radians(lo) - ra; p = np.radians(la)
        alt = np.arcsin(np.sin(p) * np.sin(de) + np.cos(p) * np.cos(de) * np.cos(H))
        return np.degrees(alt - hp * np.cos(alt))

def collapse_misfit(el, lnli, bw=0.5):
    o = np.argsort(el); e, y = el[o], lnli[o]
    nb = max(10, int((e[-1] - e[0]) / bw)); edges = np.linspace(e[0], e[-1] + 1e-9, nb + 1)
    k = np.digitize(e, edges) - 1; med = np.full(nb, np.nan)
    for b in range(nb):
        m = k == b
        if m.sum() >= 3: med[b] = np.median(y[m])
    c = 0.5 * (edges[1:] + edges[:-1]); ok = ~np.isnan(med)
    r = y - np.interp(e, c[ok], med[ok]); return float(np.median(np.abs(r)))

def fit_collapse(key, day0, P, t_guess, span=3600, npix=6000, dec=16, mf=None):
    S, L, lat, lon = read_layers(key, dec=dec)
    nad = nadir(S, lat, lon); d = direction_of(nad)
    plat, plon, li = sample_pixels(S, L, lat, lon, step=1)
    keep = li > 1e-35
    plat, plon, li = plat[keep], plon[keep], li[keep]
    rng = np.random.default_rng(0); sel = rng.choice(len(plat), min(npix, len(plat)), replace=False)
    plat, plon, li = plat[sel], plon[sel], li[sel]
    pt = pixel_times(plat, plon, nad, d, P); y = np.log(li)
    mf = mf or MoonFast(day0)
    grid = np.arange(t_guess - span, t_guess + span + 1, 10.0)
    m = np.array([collapse_misfit(mf.el(g + pt, plat, plon), y) for g in grid])
    k = int(np.argmin(m)); w = grid[m < m[k] * 1.1]
    # second-best separated minimum (> 10 min away) to flag ambiguity
    far = np.abs(grid - grid[k]) > 600
    return dict(file=key, direction=d, t_node_s=float(grid[k]), misfit=float(m[k]), n=int(len(y)),
                second_min_ratio=float(m[far].min() / m[k]) if far.any() else None,
                width_10pct_s=[float(w.min()), float(w.max())], curve=[[float(a), float(b)] for a, b in zip(grid[::6], m[::6])])

def main_collapse(extra_val=()):
    P = 101.77 * 60
    VAL = [('F152007/F1520070307', 'f15_20070307.cdf', '2007-03-07'),
           ('F152004/F1520040307', 'f15_20040307.cdf', '2004-03-07'),
           ('F182013/F1820130307', 'f18_20130307.cdf', '2013-03-07'),
           ('F162010/F1620100307', 'f16_20100307.cdf', '2010-03-07'),
           ('F142003/F1420030307', 'f14_20030307.cdf', '2003-03-07')] + list(extra_val)
    from f15_timing_filename import list_orbits
    out = {'method': 'moon-elevation collapse of EOG li layer', 'blind_validation': [], 'f15_2014': []}
    for pre, cdf, d in VAL:
        t, la, lo = load_eph(cdf, d); s = np.sign(la); k = np.where(np.diff(s) != 0)[0]
        tn = np.array([t[i] + (t[i + 1] - t[i]) * (-la[i]) / (la[i + 1] - la[i]) for i in k])
        D = dt.datetime.fromisoformat(d); mfast = MoonFast(D)
        for key in list_orbits(pre)[1::3]:
            tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
            if tf + 1550 > t.max(): continue
            true = float(tn[np.argmin(abs(tn - (tf + 1550)))])
            r = fit_collapse(key, D, P, t_guess=tf + 1550, span=2400, mf=mfast)
            r['t_node_true_s'] = true; r['error_s'] = r['t_node_s'] - true
            print('BLIND', key, 'err %+5.0f s misfit %.3f width %s 2nd-min ratio %s' % (r['error_s'], r['misfit'], r['width_10pct_s'], r['second_min_ratio']), flush=True)
            out['blind_validation'].append(r)
    D = dt.datetime(2014, 3, 7); mfast = MoonFast(D)
    for key in list_orbits('F152014/F1520140307'):
        tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
        r = fit_collapse(key, D, P, t_guess=tf + 1500, span=3000, mf=mfast)
        print('F15 2014', key, r['direction'], 'node %s UTC (node-file %+.0f s) misfit %.3f width %s 2nd %s' % (
            str(dt.timedelta(seconds=r['t_node_s'])), r['t_node_s'] - tf, r['misfit'], r['width_10pct_s'], r['second_min_ratio']), flush=True)
        out['f15_2014'].append(r)
    json.dump(out, open('experiments/E14_imagery_exhaustion/f15_timing_moon_collapse.json', 'w'), indent=1)
