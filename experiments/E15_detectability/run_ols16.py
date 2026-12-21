"""E15 Addendum A1: direct test of DMSP F16 OLS (EOG 30" orbit files) against ADS-B Exchange aircraft,
2016-07-01 and 2016-08-01. F16 ephemeris from SPDF SSUSI SDR-disk files (1-s spacecraft lat/lon/alt).
Output: out/f16_<date>.jsonl (aircraft, N1, N2 rows) with D4c (contrail, TIR) and D4v (lights, VIS).
Usage: python experiments/E15_detectability/run_ols16.py 2016-08-01
"""
import sys, re, json, time, calendar, datetime as dt
from pathlib import Path
import numpy as np, h5py, rasterio
from rasterio.windows import Window
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from mh370detect import fetch, adsb, geo, detect

SSUSI = 'https://spdf.gsfc.nasa.gov/pub/data/dmsp/dmspf16/ssusi/data/sdr-disk/{y}/{doy:03d}/'
GNL = 'https://globalnightlight.s3.amazonaws.com/'
OUT = REPO / 'experiments/E15_detectability/out'
CELL = 1 / 120.0
MIN_ALT = 20000
HALF = 42           # half window (cells) read around each target (~35 km)


def dn2k(dn):
    return 190.0 + dn.astype(float) * 120.0 / 255.0


def sun_zenith(unix_t, lat, lon):
    d = dt.datetime.utcfromtimestamp(unix_t)
    n = d.timetuple().tm_yday
    g = 2 * np.pi / 365 * (n - 1 + (d.hour - 12) / 24)
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g) - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    decl = 0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g) \
        - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g)
    tst = d.hour * 60 + d.minute + d.second / 60 + eqt + 4 * lon
    ha = np.radians(tst / 4 - 180)
    la = np.radians(lat)
    return float(np.degrees(np.arccos(np.clip(np.sin(la) * np.sin(decl) + np.cos(la) * np.cos(decl) * np.cos(ha), -1, 1))))


class Ephem:
    def __init__(self, date):
        d0 = dt.date.fromisoformat(date)
        T, LA, LO, AL = [], [], [], []
        for dd in (d0 - dt.timedelta(days=1), d0, d0 + dt.timedelta(days=1)):
            doy = dd.timetuple().tm_yday
            url = SSUSI.format(y=dd.year, doy=doy)
            try:
                html = fetch._get(url).decode()
            except Exception:
                continue
            names = sorted(set(re.findall(r'(dmspf16_ssusi_sdr-disk_[^"]+?\.nc)', html)))
            if dd != d0:   # neighbours: only the files that touch the target day
                names = names[-1:] if dd < d0 else names[:1]
            for nm in names:
                p = fetch.download(url + nm, fetch.CACHE / 'ssusi' / nm)
                with h5py.File(p) as f:
                    t = f['DMSP_COORDS_TIME'][:].ravel()
                    base = calendar.timegm(dd.timetuple())
                    T.append(base + t); LA.append(f['DMSP_LATITUDE'][:].ravel()); LO.append(f['DMSP_LONGITUDE'][:].ravel())
                    AL.append(f['DMSP_ALTITUDE'][:].ravel())
        T = np.concatenate(T); o = np.argsort(T)
        T, idx = np.unique(T[o], return_index=True)
        self.t = T
        self.lat = np.concatenate(LA)[o][idx]; self.lon = np.concatenate(LO)[o][idx]; self.alt = np.concatenate(AL)[o][idx]
        self.xyz = geo.lla2ecef(self.lat, self.lon, self.alt * 1000)

    def pos(self, t):
        return np.array([np.interp(t, self.t, self.xyz[:, k]) for k in range(3)])

    def sub(self, t):
        la, lo, _ = geo.ecef2lla(self.pos(t)); return float(la), float(lo)

    def vel(self, t):
        return (self.pos(t + 0.5) - self.pos(t - 0.5))

    def scan_time(self, la, lo, t0):
        """Time at which ground point (la, lo) lies in the cross-track scan plane (perpendicular to velocity)."""
        P = geo.lla2ecef(la, lo)
        t = t0
        for _ in range(8):
            S = self.pos(t); v = self.vel(t)
            Sg = S / np.linalg.norm(S) * np.linalg.norm(P)     # sub-satellite direction at ground radius
            vg = np.linalg.norm(v) * np.linalg.norm(P) / np.linalg.norm(S)
            dtt = np.dot(P - Sg, v / np.linalg.norm(v)) / vg
            t += dtt
            if abs(dtt) < 0.02:
                break
        return float(t)

    def covered(self, t):
        return self.t[0] + 5 < t < self.t[-1] - 5


class OLSOrbit:
    def __init__(self, date, hhmm):
        y, m, d = date.split('-')
        self.stem = f'F16{y}/F16{y}{m}{d}{hhmm}.night.OIS'
        self.ds = {L: rasterio.open(f'/vsicurl/{GNL}{self.stem}.{L}.co.tif') for L in ('tir', 'vis', 'samples')}
        self.tr = self.ds['tir'].transform
        self.t_start = calendar.timegm(dt.datetime.strptime(y + m + d + hhmm, '%Y%m%d%H%M').timetuple())
        r = self.ds['samples']
        self.ov = r.read(1, out_shape=(r.height // 16, r.width // 16))
        self.ov_f = 16

    def window(self, la, lo, half=HALF):
        col = int((lo - self.tr.c) / self.tr.a); row = int((la - self.tr.f) / self.tr.e)
        if row - half < 0 or col - half < 0 or row + half + 1 > self.ds['tir'].height or col + half + 1 > self.ds['tir'].width:
            return None
        w = Window(col - half, row - half, 2 * half + 1, 2 * half + 1)
        out = {L: self.ds[L].read(1, window=w) for L in ('tir', 'vis', 'samples')}
        out['lat0'] = self.tr.f + (row - half + 0.5) * self.tr.e
        out['lon0'] = self.tr.c + (col - half + 0.5) * self.tr.a
        return out


def evaluate(W, la, lo, track, half=HALF):
    if W is None or W['samples'][half, half] == 0:
        return None
    tirK = np.where(W['samples'] > 0, dn2k(W['tir']), np.nan)
    vis = np.where(W['samples'] > 0, W['vis'].astype(float), np.nan)

    def sampler(lats, lons):
        r = np.round((W['lat0'] - np.atleast_1d(lats)) / CELL).astype(int)
        c = np.round((np.atleast_1d(lons) - W['lon0']) / CELL).astype(int)
        ok = (r >= 0) & (c >= 0) & (r < tirK.shape[0]) & (c < tirK.shape[1])
        v = np.full(r.shape, np.nan); v[ok] = tirK[r[ok], c[ok]]
        return v
    d4c = detect.contrail_test(sampler, la, lo, track, step_km=1.0)
    d4v = detect.point_source(vis, half, half, win=41, excl=9, box=2, zthr=6.0, max_area=12)
    return dict(samples=int(W['samples'][half, half]), tK=float(tirK[half, half]),
                p95K=float(np.nanpercentile(tirK[half - 20:half + 21, half - 20:half + 21], 95)),
                d4c=d4c, d4v=d4v and {k: d4v[k] for k in ('z_max', 'det', 'area', 'b', 's')})


def stratum(land, la, lo):
    from shapely.geometry import Point
    if land.far_from_land(la, lo, 20.0)[0]:
        return 'water20'
    p = Point(lo, la)
    for j in land.tree.query(p):
        if land.geoms[j].contains(p):
            return 'land'
    return 'coast'


def main():
    date = sys.argv[1]
    y, m, d = date.split('-')
    eph = Ephem(date)
    land = geo.LandDistance()
    keys = [k for k, s in fetch.s3_list('globalnightlight', f'F16{y}/F16{y}{m}{d}') if k.endswith('.tir.co.tif')]
    orbits = sorted(set(re.search(r'F16\d{8}(\d{4})', k).group(1) for k in keys))
    outf = OUT / f'f16_{date}.jsonl'
    done = set()
    if outf.exists():
        done = {json.loads(l)['orbit'] for l in open(outf)}
    print(date, 'orbits', orbits, 'ephem', eph.t[0], eph.t[-1], flush=True)
    rng = np.random.default_rng(int(y + m + d))
    for hh in orbits:
        if hh in done:
            continue
        orb = OLSOrbit(date, hh)
        t0 = time.time()
        # candidate aircraft from snapshots every 60 s over the 60 min after the file start time
        cand = {}
        for tt in np.arange(orb.t_start, orb.t_start + 3600, 60.0):
            if not eph.covered(tt) or calendar.timegm(dt.date.fromisoformat(date).timetuple()) > tt:
                continue
            if tt >= calendar.timegm(dt.date.fromisoformat(date).timetuple()) + 86400:
                continue
            try:
                snap = fetch.adsb_snapshot(date, tt % 86400)
            except Exception:
                continue
            S = eph.pos(tt); v = eph.vel(tt); vu = v / np.linalg.norm(v)
            for a in adsb.snapshot_aircraft(snap, MIN_ALT):
                P = geo.lla2ecef(a['lat'], a['lon'])
                Sg = S / np.linalg.norm(S) * geo.A
                along = np.dot(P - Sg, vu) / 1000
                if abs(along) > 260:
                    continue
                cross = geo.gc_dist_km(*eph.sub(tt), a['lat'], a['lon'])
                if cross > 1500 or a['hex'] in cand:
                    continue
                cand[a['hex']] = (a, tt)
        rows = []
        for hx, (a, tt) in cand.items():
            try:
                tr = adsb.Trace(fetch.adsb_trace(date, hx))
            except Exception:
                continue
            t = tt
            ok = True
            for _ in range(6):
                st = tr.at(t)
                if st is None or not np.isfinite(st['alt_baro']):
                    ok = False; break
                h = (st['alt_geom'] if np.isfinite(st['alt_geom']) else st['alt_baro']) * adsb.FT
                la, lo = geo.apparent_ground_point(eph.pos(t), st['lat'], st['lon'], h)
                tn = eph.scan_time(float(la), float(lo), t)
                if abs(tn - t) < 0.05:
                    t = tn; break
                t = tn
            if not ok or st['alt_baro'] < MIN_ALT:
                continue
            st = tr.at(t)
            if st is None:
                continue
            h = (st['alt_geom'] if np.isfinite(st['alt_geom']) else st['alt_baro']) * adsb.FT
            la, lo = map(float, geo.apparent_ground_point(eph.pos(t), st['lat'], st['lon'], h))
            sza = sun_zenith(t, la, lo)
            if sza < 90:
                continue
            W = orb.window(la, lo)
            ev = evaluate(W, la, lo, st['track'])
            if ev is None:
                continue
            if sza < 108:
                ev['d4v'] = None
            S = eph.pos(t)
            vza = float(np.degrees(np.arccos(np.clip(np.dot(geo.lla2ecef(la, lo) / np.linalg.norm(geo.lla2ecef(la, lo)),
                                                             (S - geo.lla2ecef(la, lo)) / np.linalg.norm(S - geo.lla2ecef(la, lo))), -1, 1))))
            base = dict(kind='aircraft', sat='f16', date=date, orbit=hh, hex=hx, t=t, t_type=tr.t_type or a['t'],
                        tclass=adsb.type_class(tr.t_type or a['t']), flight=a['flight'], true_lat=st['lat'], true_lon=st['lon'],
                        alt_baro=st['alt_baro'], h_m=h, gs=st['gs'], track=st['track'], gap=st['gap'], app_lat=la, app_lon=lo,
                        vza=vza, sza=sza, stratum=stratum(land, la, lo),
                        offnadir_km=float(geo.gc_dist_km(*eph.sub(t), la, lo)))
            base.update(ev)
            rows.append(base)
            # N2 time shifts
            for sh in (-120.0, 120.0):
                s2 = tr.at(t + sh)
                if s2 is None:
                    continue
                t2 = t
                for _ in range(4):
                    l2a, l2o = geo.apparent_ground_point(eph.pos(t2), s2['lat'], s2['lon'], h)
                    t2 = eph.scan_time(float(l2a), float(l2o), t2); s2 = tr.at(t2 + sh) or s2
                l2a, l2o = map(float, geo.apparent_ground_point(eph.pos(t2), s2['lat'], s2['lon'], h))
                e2 = evaluate(orb.window(l2a, l2o), l2a, l2o, s2['track'])
                if e2 is None:
                    continue
                if sza < 108:
                    e2['d4v'] = None
                if sh < 0:
                    e2['d4c'] = None     # an earlier position has the real (older) trail behind it: not a contrail control
                rows.append(dict(kind='N2', shift_s=sh, sat='f16', date=date, orbit=hh, hex=hx, tclass=base['tclass'],
                                 app_lat=l2a, app_lon=l2o, stratum=stratum(land, l2a, l2o), vza=vza, **e2))
            # N1 random controls with similar scan position
            ov = orb.ov; sv = ev['samples']
            rr, cc = np.nonzero((np.abs(ov.astype(int) - sv) <= 10) & (ov > 0))
            got = 0
            for k in rng.permutation(len(rr))[:200]:
                cla = orb.tr.f + (rr[k] * orb.ov_f + orb.ov_f / 2) * orb.tr.e
                clo = orb.tr.c + (cc[k] * orb.ov_f + orb.ov_f / 2) * orb.tr.a
                if geo.gc_dist_km(cla, clo, la, lo) < 100:
                    continue
                stc = stratum(land, cla, clo)
                if stc != base['stratum']:
                    continue
                tc = eph.scan_time(cla, clo, t)
                szc = sun_zenith(tc, cla, clo) if eph.covered(tc) else 0
                if szc < 90:
                    continue
                e1 = evaluate(orb.window(cla, clo), cla, clo, st['track'])
                if e1 is None:
                    continue
                if szc < 108:
                    e1['d4v'] = None
                rows.append(dict(kind='N1', sat='f16', date=date, orbit=hh, hex=hx, tclass=base['tclass'], app_lat=cla,
                                 app_lon=clo, stratum=stc, **e1))
                got += 1
                if got == 5:
                    break
        with open(outf, 'a') as f:
            for r in rows:
                f.write(json.dumps(r, default=float) + '\n')
            if not rows:
                f.write(json.dumps(dict(kind='empty', orbit=hh)) + '\n')
        na = sum(r['kind'] == 'aircraft' for r in rows)
        print(f'  orbit {hh}: candidates {len(cand)}, aircraft {na}, {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
