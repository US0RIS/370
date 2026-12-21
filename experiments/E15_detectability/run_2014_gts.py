"""E15 Addendum A3: same-night 2014 positive controls. GTS aircraft reports (E17 M2) vs SNPP DNB EOG COGs of 7-8 Mar 2014,
with the E12 census detector. Pixel times from the E11 SNPP orbit fit, calibrated per granule against the data edges.
Usage: python experiments/E15_detectability/run_2014_gts.py [--timing-only]
Outputs: out/gts2014_timing.json, out/gts2014_trials.jsonl"""
import sys, re, json, calendar, datetime as dt
from pathlib import Path
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from rasterio.features import rasterize
from scipy import ndimage as ndi
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / 'experiments/E11_unconventional/spaceradar'))
sys.path.insert(0, str(REPO / 'experiments/E12_viirs_dnb_direct'))
from mh370detect import geo, fetch
from mh370detect.ols import Ephemeris
import orbitfit
import census

B = 'https://globalnightlight.s3.amazonaws.com/'
OUT = REPO / 'experiments/E15_detectability/out'
T0 = calendar.timegm(dt.datetime(2014, 3, 7).timetuple())
CAND = (5.36855, 94.12915, T0 + 18 * 3600 + 55 * 60 + 37)


# ---------------- SNPP orbit (E11 fit) ----------------
def snpp_ephem():
    x = np.load(REPO / 'experiments/E11_unconventional/spaceradar/snpp_fit.npy')
    tmpl = dict(inc=98.74, ecc=0.00012, argp=90.0, bstar=1e-4)
    s = orbitfit.make(tmpl, *x[:3])
    t = np.arange(10 * 3600, 34 * 3600, 1.0)
    la, lo, h, _ = orbitfit.subpoint(s, t)
    return Ephemeris(T0 + t, geo.lla2ecef(la, lo, h * 1000))


def gran_times(key):
    m = re.search(r'_d(\d{8})_t(\d{6})(\d)_e(\d{6})(\d)_', key)
    ts = calendar.timegm(dt.datetime.strptime(m.group(1) + m.group(2), '%Y%m%d%H%M%S').timetuple()) + int(m.group(3)) / 10
    te = calendar.timegm(dt.datetime.strptime(m.group(1) + m.group(4), '%Y%m%d%H%M%S').timetuple()) + int(m.group(5)) / 10
    return ts, te + (86400 if te < ts else 0)


class Gran:
    def __init__(self, key):
        self.key = key
        self.ds = rasterio.open('/vsicurl/' + B + key)
        self.tr = self.ds.transform
        self.ts, self.te = gran_times(key)
        f = 16
        self.ov = self.ds.read(1, out_shape=(self.ds.height // f, self.ds.width // f))
        self.ovf = f
        self.nod = self.ds.nodata

    def valid_ov(self, la, lo):
        if not (np.isfinite(la) and np.isfinite(lo)):
            return False
        r = int((la - self.tr.f) / (self.tr.e * self.ovf)); c = int((lo - self.tr.c) / (self.tr.a * self.ovf))
        if r < 0 or c < 0 or r >= self.ov.shape[0] or c >= self.ov.shape[1]:
            return False
        v = self.ov[r, c]
        return bool(np.isfinite(v) and v > -900)

    def valid_full(self, la, lo):
        if not (np.isfinite(la) and np.isfinite(lo)):
            return False
        from rasterio.windows import Window
        r = int((la - self.tr.f) / self.tr.e); c = int((lo - self.tr.c) / self.tr.a)
        if r < 0 or c < 0 or r >= self.ds.height or c >= self.ds.width:
            return False
        v = self.ds.read(1, window=Window(c, r, 1, 1))[0, 0]
        return bool(np.isfinite(v) and v > -900)

    def edge_dist(self, la, lo, az):
        """Distance (km) from (la, lo) to the last valid point along azimuth az: coarse (overview, 2 km steps) then fine (0.1 km)."""
        d = 0.0
        while d < 4000:
            a, b = geo.gc_dest(la, lo, az, d + 2.0)
            if not self.valid_ov(float(a), float(b)):
                break
            d += 2.0
        lo_d, hi_d = max(d - 8.0, 0.0), d + 8.0      # refine with full-resolution reads (bisection)
        if not self.valid_full(*map(float, geo.gc_dest(la, lo, az, lo_d))):
            lo_d = 0.0
        for _ in range(9):
            mid = (lo_d + hi_d) / 2
            if self.valid_full(*map(float, geo.gc_dest(la, lo, az, mid))):
                lo_d = mid
            else:
                hi_d = mid
        return lo_d

    def edge_time(self, eph, la, lo):
        """Pixel time from the granule's leading/trailing data edges along the ground-track azimuth."""
        t_orb = eph.scan_time(la, lo, (self.ts + self.te) / 2)
        s1 = eph.sub(t_orb); s2 = eph.sub(t_orb + 1)
        az = float(geo.gc_bearing(s1[0], s1[1], s2[0], s2[1]))
        a = self.edge_dist(la, lo, (az + 180) % 360)   # back to the leading (earliest) edge
        b = self.edge_dist(la, lo, az)
        if a + b <= 0:
            return np.nan, t_orb, a, b
        return self.ts + (self.te - self.ts) * a / (a + b), t_orb, a, b


def calibrate(g, eph):
    """Per-granule offset t_edge - t_orbit at three cross-track reference points at mid-granule."""
    tm = (g.ts + g.te) / 2
    s1 = eph.sub(tm); s2 = eph.sub(tm + 1)
    az = float(geo.gc_bearing(s1[0], s1[1], s2[0], s2[1]))
    offs = []
    for x in (-900.0, 0.0, 900.0):
        la, lo = map(float, geo.gc_dest(s1[0], s1[1], az + 90, x))
        if not g.valid_ov(la, lo):
            continue
        te_, to_, a, b = g.edge_time(eph, la, lo)
        offs.append(dict(x_km=x, t_edge=te_, t_orb=to_, off=te_ - to_, a=a, b=b))
    return offs


# ---------------- moon (low precision, ~0.3 deg) ----------------
def moon_alt(unix_t, lat, lon):
    jd = unix_t / 86400 + 2440587.5; T = (jd - 2451545.0) / 36525
    r = np.radians
    L = 218.32 + 481267.881 * T + 6.29 * np.sin(r(135.0 + 477198.87 * T)) - 1.27 * np.sin(r(259.3 - 413335.36 * T)) \
        + 0.66 * np.sin(r(235.7 + 890534.22 * T)) + 0.21 * np.sin(r(269.9 + 954397.74 * T)) - 0.19 * np.sin(r(357.5 + 35999.05 * T)) \
        - 0.11 * np.sin(r(186.5 + 966404.03 * T))
    Bm = 5.13 * np.sin(r(93.3 + 483202.02 * T)) + 0.28 * np.sin(r(228.2 + 960400.89 * T)) - 0.28 * np.sin(r(318.3 + 6003.15 * T)) \
        - 0.17 * np.sin(r(217.6 - 407332.21 * T))
    eps = r(23.44)
    lam, bet = r(L % 360), r(Bm)
    x = np.cos(bet) * np.cos(lam); y = np.cos(eps) * np.cos(bet) * np.sin(lam) - np.sin(eps) * np.sin(bet)
    z = np.sin(eps) * np.cos(bet) * np.sin(lam) + np.cos(eps) * np.sin(bet)
    ra = np.arctan2(y, x); dec = np.arcsin(z)
    gmst = r((280.46061837 + 360.98564736629 * (jd - 2451545.0)) % 360)
    ha = gmst + r(lon) - ra
    alt = np.degrees(np.arcsin(np.sin(r(lat)) * np.sin(dec) + np.cos(r(lat)) * np.cos(dec) * np.cos(ha)))
    return float(alt - 0.95 * np.cos(np.radians(alt)))  # rough topocentric parallax correction


def sun_zen(unix_t, lat, lon):
    sys.path.insert(0, str(REPO / 'experiments/E15_detectability'))
    from run_ols16 import sun_zenith
    return sun_zenith(unix_t, lat, lon)


# ---------------- census detector on a window ----------------
LAND = None


def census_window(g, la, lo, half=0.4):
    from shapely.geometry import shape, box
    bb = (lo - half, la - half, lo + half, la + half)
    w = from_bounds(*bb, g.tr)
    a = g.ds.read(1, window=w, boundless=True, fill_value=np.nan).astype(np.float32)
    a[a < -900] = np.nan    # EOG fill (-999.3) outside the swath
    tr = g.ds.window_transform(w)
    gs = [gm.intersection(box(*bb).buffer(0.3)) for gm in LAND.geoms if gm.intersects(box(*bb).buffer(0.3))]
    land = rasterize([(x, 1) for x in gs if not x.is_empty], out_shape=a.shape, transform=tr, fill=0).astype(bool) if gs else np.zeros(a.shape, bool)
    dist = ndi.distance_transform_edt(~land) * abs(tr.a) * 111.2
    sea = dist >= 10.0
    z, valid, keep, b, s = census.detect(a, sea)
    lat = tr.f + (np.arange(a.shape[0]) + 0.5) * tr.e; lon = tr.c + (np.arange(a.shape[1]) + 0.5) * tr.a
    dets = [dict(lat=float(lat[p[0]]), lon=float(lon[p[1]]), z=float(z[tuple(p)])) for p in keep]
    return z, lat, lon, dets


def evaluate(g, la, lo, R):
    z, lat, lon, dets = census_window(g, la, lo)
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    dd = geo.gc_dist_km(la, lo, LA, LO)
    zin = z[(dd <= R) & np.isfinite(z)]
    near = [d for d in dets if geo.gc_dist_km(la, lo, d['lat'], d['lon']) <= R]
    return dict(det=bool(near), z_max_in_R=float(zin.max()) if zin.size else None,
                det_z12=bool(any(d['z'] >= 12 for d in near)), dets=near)


# ---------------- tracks ----------------
def tracks():
    d = pd.read_csv(REPO / 'experiments/E17_overlooked/M2_gdas_witnesses/known_aircraft_tracks.csv')
    d['ut'] = T0 + (d.DAYS - 7) * 86400 + d.HOUR * 3600 + d.MINU * 60
    out = {}
    for f, g in d.groupby('flight'):
        g = g.sort_values('ut').drop_duplicates('ut')
        out[f] = g[['ut', 'lat', 'lon', 'alt_m']].to_numpy(float)
    return out


def interp(tr, t):
    i = np.searchsorted(tr[:, 0], t)
    if i == 0 or i >= len(tr):
        return None
    a, b = tr[i - 1], tr[i]
    w = (t - a[0]) / (b[0] - a[0]) if b[0] > a[0] else 0
    dlon = (b[2] - a[2] + 540) % 360 - 180
    alt = a[3] + w * (b[3] - a[3]) if np.isfinite(a[3]) and np.isfinite(b[3]) else (a[3] if np.isfinite(a[3]) else b[3])
    gap = max(t - a[0], b[0] - t) / 60
    trk = float(geo.gc_bearing(a[1], a[2], b[1], b[2]))
    return dict(lat=a[1] + w * (b[1] - a[1]), lon=(a[2] + w * dlon + 540) % 360 - 180, alt=alt, gap_min=gap,
                span_min=(b[0] - a[0]) / 60, track=trk)


def main():
    global LAND
    timing_only = '--timing-only' in sys.argv
    eph = snpp_ephem()
    keys = [k for k, s in fetch.s3_list('globalnightlight', '201403/SVDNB_npp_d2014030') if k.endswith('.rade9.co.tif')
            and ('d20140307' in k or 'd20140308' in k)]
    # timing positive control on the candidate granule
    ck = [k for k in keys if 't1854027' in k][0]
    g = Gran(ck)
    offs = calibrate(g, eph)
    off = float(np.median([o['off'] for o in offs]))
    te_c, to_c, a, b = g.edge_time(eph, CAND[0], CAND[1])
    res = dict(granule=ck, offsets=offs, offset_used=off, candidate_t_edge_minus_1855_37=te_c - CAND[2],
               candidate_t_orbit_plus_offset_minus_1855_37=to_c + off - CAND[2], pass_=bool(abs(te_c - CAND[2]) <= 3))
    OUT.mkdir(exist_ok=True)
    (OUT / 'gts2014_timing.json').write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))
    if timing_only or not res['pass_']:
        return
    LAND = geo.LandDistance()
    TR = tracks()
    tmin = min(v[0, 0] for v in TR.values()); tmax = max(v[-1, 0] for v in TR.values())
    keys = [k for k in keys if gran_times(k)[1] > tmin and gran_times(k)[0] < tmax]
    rng = np.random.default_rng(20140307)
    outf = open(OUT / 'gts2014_trials.jsonl', 'w')
    for k in keys:
        ts, te = gran_times(k)
        cand_flights = {f: tr for f, tr in TR.items() if tr[0, 0] < te and tr[-1, 0] > ts}
        if not cand_flights:
            continue
        g = Gran(k)
        tm = (ts + te) / 2; s1 = eph.sub(tm); s2 = eph.sub(tm + 1); azg = float(geo.gc_bearing(s1[0], s1[1], s2[0], s2[1]))
        if all(sun_zen(tm, *map(float, geo.gc_dest(s1[0], s1[1], azg + 90, x))) < 95 for x in (-1500.0, 0.0, 1500.0)):
            continue
        offs = calibrate(g, eph)
        if not offs:
            continue
        off = float(np.median([o['off'] for o in offs])); spread = float(np.ptp([o['off'] for o in offs]))
        print(k[7:60], 'flights', len(cand_flights), 'offset %.2f spread %.2f' % (off, spread), flush=True)
        for f, tr in cand_flights.items():
          try:
              t = (ts + te) / 2
              ok = False
              alt_assumed = not np.isfinite(tr[:, 3]).any()
              trk = tr.copy()
              if alt_assumed:      # exploratory: altitude field missing for the whole flight (e.g. E-AMDAR LH779)
                  trk[:, 3] = 10668.0
              tr = trk
              for _ in range(6):
                  st = interp(tr, t)
                  if st is None or not np.isfinite(st['alt']) or not g.valid_ov(*eph.apparent(t, st['lat'], st['lon'], st['alt'])):
                      break
                  if st is None or not np.isfinite(st['alt']):
                      break
                  la, lo = eph.apparent(t, st['lat'], st['lon'], st['alt'])
                  tn = g.edge_time(eph, la, lo)[0]
                  if abs(tn - t) < 0.1:
                      ok = True; t = tn; break
                  t = tn
              if not ok or not (ts < t < te):
                  continue
              if not g.valid_ov(*eph.apparent(t, *[interp(tr, t)[k] for k in ('lat', 'lon', 'alt')])):
                  continue
              st = interp(tr, t); la, lo = eph.apparent(t, st['lat'], st['lon'], st['alt'])
              row = dict(kind='aircraft', flight=f, gran=k, t=t, true_lat=st['lat'], true_lon=st['lon'], alt_m=st['alt'],
                         app_lat=la, app_lon=lo, gap_min=st['gap_min'], span_min=st['span_min'], track=st['track'],
                         vza=eph.view_zenith(t, la, lo), sza=sun_zen(t, la, lo), moon_alt=moon_alt(t, la, lo),
                         far20=bool(LAND.far_from_land(la, lo, 20.0)[0]), valid=g.valid_ov(la, lo), offset=off, offset_spread=spread)
              row['alt_assumed'] = bool(alt_assumed)
              row['tier'] = 'A' if row['gap_min'] <= 3 else 'B' if row['gap_min'] <= 10 else 'C'
              row['eligible'] = bool(row['alt_m'] >= 6100 and row['far20'] and row['sza'] >= 108 and row['moon_alt'] < 0 and row['valid'])
              # edge distance check (>= 30 km from the granule edges along track)
              if row['eligible']:
                  te_, to_, a, b = g.edge_time(eph, la, lo)
                  row['edge_km'] = min(a, b); row['t_edge_check'] = te_ - t
                  row['eligible'] = row['edge_km'] >= 30
              if row['eligible'] and row['tier'] in 'AB':
                  R = 2.0 if row['tier'] == 'A' else 5.0
                  row['R_km'] = R
                  row['res'] = evaluate(g, la, lo, R)
                  if alt_assumed:
                      row['kind'] = 'aircraft_exploratory'
                  outf.write(json.dumps(row, default=float) + '\n')
                  # N2
                  for sh in (-150.0, 150.0):
                      s2 = interp(tr, t + sh)
                      if s2 is None:
                          continue
                      t2 = t
                      for _ in range(4):
                          l2a, l2o = eph.apparent(t2, s2['lat'], s2['lon'], s2['alt'])
                          t2 = g.edge_time(eph, l2a, l2o)[0]
                          s2 = interp(tr, t2 + sh) or s2
                      l2a, l2o = eph.apparent(t2, s2['lat'], s2['lon'], s2['alt'])
                      if g.valid_ov(l2a, l2o) and LAND.far_from_land(l2a, l2o, 20.0)[0]:
                          outf.write(json.dumps(dict(kind='N2', shift_s=sh, flight=f, gran=k, tier=row['tier'], R_km=R,
                                                     app_lat=l2a, app_lon=l2o, res=evaluate(g, l2a, l2o, R)), default=float) + '\n')
                  # N1
                  got = 0
                  for _ in range(60):
                      dkm = rng.uniform(50, 300); az = rng.uniform(0, 360)
                      ca, co = map(float, geo.gc_dest(la, lo, az, dkm))
                      if not (g.valid_ov(ca, co) and LAND.far_from_land(ca, co, 20.0)[0]):
                          continue
                      tc = g.edge_time(eph, ca, co)[0]
                      if sun_zen(tc, ca, co) < 108 or moon_alt(tc, ca, co) >= 0:
                          continue
                      outf.write(json.dumps(dict(kind='N1', flight=f, gran=k, tier=row['tier'], R_km=R, app_lat=ca, app_lon=co,
                                                 res=evaluate(g, ca, co, R)), default=float) + '\n')
                      got += 1
                      if got == 5:
                          break
              else:
                  outf.write(json.dumps(dict(row, kind='aircraft_not_tested'), default=float) + '\n')
              outf.flush()
          except Exception as e:
            print('  ERR', f, repr(e), flush=True)
    outf.close()


if __name__ == '__main__':
    main()
