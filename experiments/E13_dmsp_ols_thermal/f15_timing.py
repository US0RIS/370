"""Recover the UTC timing of DMSP F15 OLS night orbit files (EOG / World Bank 'Light Every Night', s3://globalnightlight)
without TLEs. Method: the night segment of an orbit begins and ends where the sun reaches the same elevation threshold
theta (EOG night-file definition). Along a circular sun-synchronous orbit (i = 98.8 deg; period measured from file
spacing = 102 min) latitude maps to time from the descending node: sin(lat) = sin(i) sin(u), t = t_node + (u-180)/360*P.
Two unknowns (t_node, theta), two equations (north end, south end of the nadir track).  Validation: repeat for the
next orbit (21:48 file) and check t_node difference = P, and the theta values agree."""
import json, numpy as np, rasterio
B = '/vsicurl/https://globalnightlight.s3.amazonaws.com/F152014/'
I = np.radians(98.8); P = 102.0 * 60
def nadir_track(o):
    with rasterio.open(B + f'F1520140307{o}.night.OIS.samples.co.tif') as r:
        a = r.read(1, out_shape=(r.height // 8, r.width // 8)); tr = r.transform * r.transform.scale(r.width / a.shape[1], r.height / a.shape[0])
    lat = tr.f + (np.arange(a.shape[0]) + .5) * tr.e; lon = tr.c + (np.arange(a.shape[1]) + .5) * tr.a
    pts = []
    for j in range(a.shape[0]):
        row = a[j].astype(int); m = (row > 0) & (abs(row - 733) < 15)
        if m.any(): pts.append((lat[j], float(np.mean(lon[m]))))
    return np.array(pts)
def sun_el(t_unix, la, lo):
    """Solar elevation (deg), NOAA/Meeus low-precision algorithm (~0.01 deg), no refraction."""
    jd = t_unix / 86400.0 + 2440587.5; T = (jd - 2451545.0) / 36525.0
    L0 = (280.46646 + T * (36000.76983 + 0.0003032 * T)) % 360; M = 357.52911 + T * (35999.05029 - 0.0001537 * T)
    e = 0.016708634 - T * (0.000042037 + 0.0000001267 * T); Mr = np.radians(M)
    C = np.sin(Mr) * (1.914602 - T * (0.004817 + 0.000014 * T)) + np.sin(2 * Mr) * (0.019993 - 0.000101 * T) + np.sin(3 * Mr) * 0.000289
    lam = L0 + C - 0.00569 - 0.00478 * np.sin(np.radians(125.04 - 1934.136 * T))
    eps = 23 + (26 + (21.448 - T * (46.815 + T * (0.00059 - T * 0.001813))) / 60) / 60 + 0.00256 * np.cos(np.radians(125.04 - 1934.136 * T))
    dec = np.arcsin(np.sin(np.radians(eps)) * np.sin(np.radians(lam)))
    y = np.tan(np.radians(eps) / 2) ** 2; L0r = np.radians(L0)
    eot = 4 * np.degrees(y * np.sin(2 * L0r) - 2 * e * np.sin(Mr) + 4 * e * y * np.sin(Mr) * np.cos(2 * L0r) - 0.5 * y * y * np.sin(4 * L0r) - 1.25 * e * e * np.sin(2 * Mr))
    utc_min = (t_unix % 86400) / 60.0
    ha = np.radians((utc_min + eot + 4 * lo) / 4 - 180)
    la_r = np.radians(la)
    return np.degrees(np.arcsin(np.sin(la_r) * np.sin(dec) + np.cos(la_r) * np.cos(dec) * np.cos(ha)))
def solve(o, t_file):
    tr = nadir_track(o)
    (la_n, lo_n), (la_s, lo_s) = tr[0], tr[-1]          # north end, south end of night segment
    u = lambda la: np.pi - np.arcsin(np.sin(np.radians(la)) / np.sin(I))   # descending branch, u in (90,270) deg
    dt_n = (u(la_n) - np.pi) / (2 * np.pi) * P; dt_s = (u(la_s) - np.pi) / (2 * np.pi) * P
    best = None
    for tn in np.arange(t_file - 3600, t_file + 3 * 3600, 20.0):
        en = sun_el(tn + dt_n, la_n, lo_n); es = sun_el(tn + dt_s, la_s, lo_s)
        if best is None or abs(en - es) < best[0]: best = (abs(en - es), tn, en, es)
    return dict(orbit=o, north_end=[float(la_n), float(lo_n)], south_end=[float(la_s), float(lo_s)],
                t_desc_node_utc_s=float(best[1]), theta_north=float(best[2]), theta_south=float(best[3]), track=tr.tolist())
T0 = 1394150400  # 2014-03-07T00:00Z
res = [solve(o, T0 + int(o[:2]) * 3600 + int(o[2:]) * 60) for o in ('2006', '2148')]
for r in res:
    t = r['t_desc_node_utc_s'] - T0
    print(r['orbit'], 'desc node %02d:%02d:%02d' % (t // 3600, t % 3600 // 60, t % 60), 'theta N %.1f S %.1f' % (r['theta_north'], r['theta_south']), r['north_end'], r['south_end'])
print('node spacing min', (res[1]['t_desc_node_utc_s'] - res[0]['t_desc_node_utc_s']) / 60)
json.dump(res, open('experiments/E13_dmsp_ols_thermal/f15_timing.json', 'w'))
