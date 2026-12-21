"""E15: match ADS-B aircraft to VIIRS DNB (+ I5) pixels and run the frozen detectors (FREEZE.md) on aircraft and
negative controls. One JSON line per evaluated target (aircraft, N1 random, N2 time-shifted) in out/<sat>_<date>.jsonl.

Usage: python experiments/E15_detectability/run_match.py 2024-11-01 npp [--no-i5] [--max-gran N]
"""
import sys, os, json, time, argparse, traceback
from pathlib import Path
import numpy as np
from shapely.geometry import Polygon, Point

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from mh370detect import fetch, adsb, viirs, match, detect, controls, geo

OUT = REPO / 'experiments/E15_detectability/out'
CHIPS = REPO / 'data/cache/e15/chips'
BOXES = [  # (lat0, lat1, lon0, lon1); lon0 > lon1 means the box crosses the dateline
    (0, 22, 78, 100), (0, 25, 52, 78), (0, 25, 105, 135), (25, 45, 125, 160), (15, 50, 160, -120),
    (10, 45, -100, -55), (35, 65, -55, -5), (-45, -10, 145, 180), (-45, -5, 55, 120), (30, 46, 0, 36)]
MIN_ALT = 20000
LAND_KM = 20.0
MARGIN = 25
SZA_MIN = 108.0
WIN = 41


def in_box(la, lo):
    for a, b, c, d in BOXES:
        if a <= la <= b and ((c <= lo <= d) if c <= d else (lo >= c or lo <= d)):
            return True
    return False


def gran_polygon(g):
    lo0 = g['glon'][0]
    pts = [((lo - lo0 + 540) % 360 - 180, la) for la, lo in zip(g['glat'], g['glon'])]
    return Polygon(pts).buffer(0), lo0


def in_gran(poly, lo0, la, lo):
    return poly.contains(Point(((lo - lo0 + 540) % 360 - 180), la))


LAND = None


def far(la, lo):
    return bool(LAND.far_from_land(la, lo, LAND_KM)[0])


def describe(gr, m, base):
    r, c = m['row'], m['col']
    d = dict(base)
    d.update(m)
    d.update(vza=float(gr.vza[r, c]), vaz=float(gr.vaz[r, c]), sza=float(gr.sza[r, c]), lza=float(gr.lza[r, c]),
             moon_illum=gr.moon_illum)
    return d


def eval_dnb(gr, r, c, app_lat=None, app_lon=None):
    out = {}
    ps = detect.point_source(gr.rad, r, c, win=WIN, excl=9, box=2, zthr=6.0, max_area=12)
    if ps is None:
        return None
    out['d1'] = ps
    if ps['det'] or ps['z_max'] >= 3:
        a, dx, dy = gr.pixel_area_km2(r + ps['dr'], c + ps['dc'])
        out['d1']['pix_km2'] = a
        # radiant intensity, W/sr: excess radiance (W cm-2 sr-1) * area (cm2)
        out['d1']['I_W_sr'] = ps['excess_sum'] * a * 1e10
        out['d1']['peak_lat'] = float(gr.lat[r + ps['dr'], c + ps['dc']]); out['d1']['peak_lon'] = float(gr.lon[r + ps['dr'], c + ps['dc']])
        # wide search for the parallax test (P3): brightest point-like pixel within +-20 px of the predicted pixel
        h2 = 20
        if r - h2 - 20 >= 0 and c - h2 - 20 >= 0 and r + h2 + 21 <= gr.rad.shape[0] and c + h2 + 21 <= gr.rad.shape[1]:
            wide = detect.point_source(gr.rad, r, c, win=81, excl=9, box=h2, zthr=6.0, max_area=12)
            if wide is not None:
                out['d1']['wide'] = dict(z=wide['z_max'], dr=wide['dr'], dc=wide['dc'], det=wide['det'],
                                         lat=float(gr.lat[r + wide['dr'], c + wide['dc']]), lon=float(gr.lon[r + wide['dr'], c + wide['dc']]))
    # D2 (E12 census detector on an EOG-like 15" regrid of a 81x81-px chip)
    h = 40
    if r - h >= 0 and c - h >= 0 and r + h + 1 <= gr.rad.shape[0] and c + h + 1 <= gr.rad.shape[1]:
        ch = gr.rad[r - h:r + h + 1, c - h:c + h + 1]
        la = gr.lat[r - h:r + h + 1, c - h:c + h + 1]; lo = gr.lon[r - h:r + h + 1, c - h:c + h + 1]
        if np.ptp(lo[np.isfinite(lo)]) < 10:     # skip dateline-straddling chips
            G, gl, go = detect.regrid_nn(ch, la, lo)
            if app_lat is None:
                app_lat, app_lon = float(gr.lat[r, c]), float(gr.lon[r, c])
            out['d2'] = detect.census_grid(G * 1e9, gl, go, app_lat, app_lon)
    return out


def eval_i5(gi, la, lo, track, rng):
    """D3 on I5 and on the OLS-degraded I5 at apparent point (la, lo)."""
    r, c, dkm = gi.nearest(la, lo)
    if dkm > 0.6 or r < 60 or c < 60 or r > gi.bt.shape[0] - 60 or c > gi.bt.shape[1] - 60:
        return None
    o = {}
    chip = gi.bt[r - 20:r + 21, c - 20:c + 21]
    o['bt'] = float(gi.bt[r, c]) if np.isfinite(gi.bt[r, c]) else None
    o['cloud'] = detect.cloud_flag(chip, gi.bt[r, c])
    o['p95'] = float(np.nanpercentile(chip, 95)) if np.isfinite(chip).any() else None
    cold = detect.point_source(gi.bt, r, c, win=41, excl=9, box=2, zthr=5.0, max_area=12, sign=-1)
    hot = detect.point_source(gi.bt, r, c, win=41, excl=9, box=2, zthr=5.0, max_area=12, sign=+1)
    o['d3a_cold'] = cold and dict(z=cold['z_max'], det=cold['det'])
    o['d3a_hot'] = hot and dict(z=hot['z_max'], det=hot['det'])

    # local full-resolution KD-tree (+-130 I-pixels, ~48 km) for vectorised line sampling
    from scipy.spatial import cKDTree
    W = 130
    r1, r2, c1, c2 = max(r - W, 0), min(r + W + 1, gi.bt.shape[0]), max(c - W, 0), min(c + W + 1, gi.bt.shape[1])
    LA = gi.lat[r1:r2, c1:c2]; LO = gi.lon[r1:r2, c1:c2]; okg = gi.valid_geo[r1:r2, c1:c2]
    tree = cKDTree(geo.lla2ecef(LA[okg], LO[okg]))
    idx_r, idx_c = np.nonzero(okg)

    def sampler(img):
        sub = img[r1:r2, c1:c2]
        def f(lats, lons):
            d, k = tree.query(geo.lla2ecef(np.atleast_1d(lats), np.atleast_1d(lons)))
            v = sub[idx_r[k], idx_c[k]].astype(float)
            v[d > 600] = np.nan
            return v
        return f
    o['d3b'] = detect.contrail_test(sampler(gi.bt), la, lo, track)
    o['d3ols'] = detect.contrail_test(sampler(gi.ols), la, lo, track, step_km=1.35)
    return o


def process_granule(sat, date, g, do_i5, log):
    t0, t1 = fetch.granule_time(g['key'])
    import calendar
    tmid = calendar.timegm(t0.timetuple()) + (t1 - t0).total_seconds() / 2 + t0.microsecond / 1e6
    snap = fetch.adsb_snapshot(date, tmid % 86400)
    poly, lo0 = gran_polygon(g)
    acs = [a for a in adsb.snapshot_aircraft(snap, MIN_ALT) if in_gran(poly, lo0, a['lat'], a['lon'])]
    acs = [a for a in acs if far(a['lat'], a['lon'])]
    if not acs:
        return []
    bucket = fetch.SAT_BUCKET[sat]
    geo_key = fetch.companion_key(sat, g['key'], 'VIIRS-DNB-GEO')
    if geo_key is None:
        log(f'  no GEO for {g["key"]}'); return []
    p_sdr = fetch.download(fetch.s3_url(bucket, g['key']))
    p_geo = fetch.download(fetch.s3_url(bucket, geo_key))
    gr = viirs.DNBGranule(p_sdr, p_geo)
    nr, nc = gr.lat.shape
    rows = []

    def ok_pix(r, c):
        return (MARGIN <= r < nr - MARGIN and MARGIN <= c < nc - MARGIN and gr.sza[r, c] >= SZA_MIN
                and far(float(gr.lat[r, c]), float(gr.lon[r, c])))
    targets = []
    for a in acs:
        try:
            tr = adsb.Trace(fetch.adsb_trace(date, a['hex']))
        except Exception as e:
            continue
        m = match.solve(gr, tr, tmid)
        if m is None or m['pix_dist_km'] > 1.0 or not ok_pix(m['row'], m['col']):
            continue
        if not m['converged'] or m['alt_baro'] < MIN_ALT:
            continue
        base = dict(kind='aircraft', sat=sat, date=date, gran=g['key'], hex=a['hex'], tisb=a['tisb'], flight=a['flight'],
                    t_type=tr.t_type or a['t'], desc=tr.desc, tclass=adsb.type_class(tr.t_type or a['t']))
        targets.append((describe(gr, m, base), tr))
    # de-duplicate (same aircraft listed twice)
    seen = set(); tg2 = []
    for d, tr in targets:
        if d['hex'] in seen:
            continue
        seen.add(d['hex']); tg2.append((d, tr))
    targets = tg2
    if not targets:
        return []
    gi = None
    if do_i5:
        try:
            ik = fetch.companion_key(sat, g['key'], 'VIIRS-I5-SDR'); gk = fetch.companion_key(sat, g['key'], 'VIIRS-IMG-GEO-TC')
            gi = viirs.I5Granule(fetch.download(fetch.s3_url(bucket, ik)), fetch.download(fetch.s3_url(bucket, gk)))
            gi.ols, _ = detect.ols_degrade(gi.bt)
        except Exception as e:
            log('  I5 failed: ' + repr(e)); gi = None
    rng = np.random.default_rng(abs(hash(g['key'])) % 2**32)
    for d, tr in targets:
        ev = eval_dnb(gr, d['row'], d['col'], d['app_lat'], d['app_lon'])
        if ev is None:
            continue
        d.update(ev)
        if gi is not None:
            d['i5'] = eval_i5(gi, d['app_lat'], d['app_lon'], d['track'], rng)
        rows.append(d)
        # save chip for audit
        r, c = d['row'], d['col']
        CHIPS.mkdir(parents=True, exist_ok=True)
        np.save(CHIPS / f"{sat}_{date}_{d['hex']}_{r}_{c}.npy", gr.rad[r - 20:r + 21, c - 20:c + 21])
        # N1 random same-column controls
        for (rc, cc) in controls.same_column_points(gr, r, c, n=5, ok=ok_pix, rng=rng):
            e = eval_dnb(gr, rc, cc)
            if e is None:
                continue
            cd = dict(kind='N1', sat=sat, date=date, gran=g['key'], hex=d['hex'], tclass=d['tclass'], row=rc, col=cc,
                      vza=float(gr.vza[rc, cc]), vaz=float(gr.vaz[rc, cc]), sza=float(gr.sza[rc, cc]),
                      lza=float(gr.lza[rc, cc]), moon_illum=gr.moon_illum, track=d['track'], h_m=d['h_m'])
            cd.update(e)
            if gi is not None:
                cd['i5'] = eval_i5(gi, float(gr.lat[rc, cc]), float(gr.lon[rc, cc]), d['track'], rng)
            rows.append(cd)
        # N2 time-shifted
        for sh in (-120.0, 120.0):
            m2 = match.solve(gr, tr, d['t'], dt_shift=sh)
            if m2 is None or m2['pix_dist_km'] > 1.0 or not ok_pix(m2['row'], m2['col']):
                continue
            e = eval_dnb(gr, m2['row'], m2['col'], m2['app_lat'], m2['app_lon'])
            if e is None:
                continue
            cd = describe(gr, m2, dict(kind='N2', shift_s=sh, sat=sat, date=date, gran=g['key'], hex=d['hex'],
                                       tclass=d['tclass'], t_type=d['t_type']))
            cd.update(e)
            if gi is not None and sh > 0:
                cd['i5'] = eval_i5(gi, m2['app_lat'], m2['app_lon'], m2['track'], rng)
            rows.append(cd)
    for p in (p_sdr, p_geo):
        os.remove(p)
    if gi is not None:
        for p in (fetch.CACHE / 'files' / ik.rsplit('/', 1)[1], fetch.CACHE / 'files' / gk.rsplit('/', 1)[1]):
            if p.exists():
                os.remove(p)
    return rows


def main():
    global LAND
    ap = argparse.ArgumentParser()
    ap.add_argument('date'); ap.add_argument('sat')
    ap.add_argument('--no-i5', action='store_true'); ap.add_argument('--max-gran', type=int, default=10**6)
    a = ap.parse_args()
    LAND = geo.LandDistance()
    OUT.mkdir(parents=True, exist_ok=True)
    outf = OUT / f'{a.sat}_{a.date}.jsonl'
    done = set()
    if outf.exists():
        for line in open(outf):
            done.add(json.loads(line).get('gran'))
    donef = OUT / f'{a.sat}_{a.date}.done'
    done |= set(donef.read_text().split()) if donef.exists() else set()
    logf = open(OUT / f'{a.sat}_{a.date}.log', 'a')
    log = lambda s: (print(s, flush=True), logf.write(s + '\n'), logf.flush())
    idx = fetch.granule_index(a.sat, a.date)
    night = [g for g in idx if g.get('daynight') == 'Night' and
             (any(in_box(la, lo) for la, lo in zip(g['glat'], g['glon'])))]
    log(f'{a.sat} {a.date}: {len(idx)} granules, {len(night)} night in boxes')
    n = 0
    for g in night:
        if g['key'] in done:
            continue
        if n >= a.max_gran:
            break
        n += 1
        t = time.time()
        try:
            rows = process_granule(a.sat, a.date, g, not a.no_i5, log)
        except Exception as e:
            log('ERR ' + g['key'] + ' ' + repr(e) + traceback.format_exc()[-400:]); rows = []
        with open(outf, 'a') as f:
            for r in rows:
                f.write(json.dumps(r, default=lambda o: o.item() if hasattr(o, 'item') else str(o)) + '\n')
        with open(donef, 'a') as f:
            f.write(g['key'] + '\n')
        na = sum(r['kind'] == 'aircraft' for r in rows)
        log(f'  {g["key"][-60:-30]} aircraft {na}  {time.time() - t:.0f}s')


if __name__ == '__main__':
    main()
