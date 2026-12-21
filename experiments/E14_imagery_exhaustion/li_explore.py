"""Explore the EOG 'li' (illuminance) layer against sun and moon elevation computed at the TRUE observation time
(SPDF ephemeris) for validation orbits.  Prints, along the nadir track: lat, t, sun_el, moon_el, li."""
import sys, numpy as np, rasterio, ephem, datetime as dt
sys.path.insert(0, 'experiments/E14_imagery_exhaustion')
from f15_timing_filename import load_eph, gcd, B

def sunmoon(t_utc, la, lo):
    o = ephem.Observer(); o.lat, o.lon = str(la), str(lo); o.elevation = 0; o.pressure = 0
    o.date = ephem.Date(t_utc)
    s = ephem.Sun(o); m = ephem.Moon(o)
    return np.degrees(float(s.alt)), np.degrees(float(m.alt)), m.moon_phase

def nadir_li(key, dec=8):
    out = {}
    for lay in ('samples', 'li'):
        with rasterio.open(B + key + f'.night.OIS.{lay}.co.tif') as r:
            out[lay] = r.read(1, out_shape=(r.height // dec, r.width // dec)).astype(float)
            tr = r.transform * r.transform.scale(r.width / out[lay].shape[1], r.height / out[lay].shape[0])
    lat = tr.f + (np.arange(out['li'].shape[0]) + .5) * tr.e; lon = tr.c + (np.arange(out['li'].shape[1]) + .5) * tr.a
    pts = []
    for j in range(len(lat)):
        m = (out['samples'][j] > 0) & (abs(out['samples'][j] - 733) < 15)
        if m.any():
            k = np.where(m)[0][len(np.where(m)[0]) // 2]
            pts.append((lat[j], lon[k], out['li'][j, k]))
    return np.array(pts)

if __name__ == '__main__':
    key, cdf, day0 = sys.argv[1], sys.argv[2], sys.argv[3]
    t, la, lo = load_eph(cdf, day0)
    tf = int(key[-4:-2]) * 3600 + int(key[-2:]) * 60
    w = (t > tf - 3600) & (t < tf + 4 * 3600); t, la, lo = t[w], la[w], lo[w]
    D0 = dt.datetime.fromisoformat(day0)
    for p in nadir_li(key)[::25]:
        i = np.argmin(gcd(la, lo, p[0], p[1])); T = D0 + dt.timedelta(seconds=float(t[i]))
        se, me, ph = sunmoon(T, p[0], p[1])
        print('%6.1f %7.1f %s sun %6.1f moon %6.1f phase %.2f li %.3e' % (p[0], p[1], T.strftime('%H:%M:%S'), se, me, ph, p[2]))
