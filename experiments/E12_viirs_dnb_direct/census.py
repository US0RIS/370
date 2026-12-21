"""E12 false-positive census (PLAN.md step 4) on the EOG/World Bank gridded copy of NOAA operational VIIRS DNB SDRs.

Region: open sea, 2-9 N, 90-97 E (Andaman Sea / NW of Sumatra), >= 10 km from Natural Earth 10m land + minor islands.
Detector (identical for every pixel, every night, and the candidate):
  local background b = median over a 41x41-pixel (~19 km) window; local noise s = 1.4826*MAD over the same window
  (computed on a 4x-decimated grid and upsampled for speed); score z = (x - b) / s.
  Detections: 3x3 local maxima with z >= Z_MIN; connected component (z >= 3) area <= 12 px (point-like).
Outputs: candidate's own z, list of detections per night with z, density of detections with z >= z_cand per 1e4 km2 of
valid open-sea area, and persistence of each 7-March detection on other nights (any detection within 2 km).
Usage: python experiments/E12_viirs_dnb_direct/census.py
"""
import json, re, numpy as np, rasterio
from rasterio.windows import from_bounds
from rasterio.features import rasterize
from scipy import ndimage as ndi
from shapely.geometry import shape, box
import json as js

B = 'https://globalnightlight.s3.amazonaws.com/201403/'
LAT, LON = 5.36855, 94.12915
BOX = (90.0, 2.0, 97.0, 9.0)
Z_MIN = 6.0
GR = json.load(open('experiments/E12_viirs_dnb_direct/granules_covering.json'))
OUT = 'experiments/E12_viirs_dnb_direct/census.json'


def land_geoms():
    gs = []
    bb = box(*BOX).buffer(0.5)
    for f in ('data/cache/ne/ne_10m_land.geojson', 'data/cache/ne/ne_10m_minor_islands.geojson'):
        for ft in js.load(open(f))['features']:
            g = shape(ft['geometry'])
            if g.intersects(bb): gs.append(g.intersection(bb))
    return gs


def read(f):
    with rasterio.open('/vsicurl/' + B + f) as r:
        w = from_bounds(*BOX, r.transform)
        a = r.read(1, window=w, boundless=True, fill_value=np.nan).astype(np.float32)
        tr = r.window_transform(w)
    return a, tr


def detect(a, sea):
    valid = np.isfinite(a) & (a != 0) & sea
    x = np.where(valid, a, np.nan)
    d = 4
    xs = x[::d, ::d]
    med = ndi.generic_filter(xs, np.nanmedian, size=11, mode='nearest')
    mad = ndi.generic_filter(np.abs(xs - med), np.nanmedian, size=11, mode='nearest') * 1.4826
    up = lambda m: np.kron(m, np.ones((d, d), np.float32))[:a.shape[0], :a.shape[1]]
    b, s = up(med), up(mad)
    z = (x - b) / s
    z[~valid] = np.nan
    zf = np.nan_to_num(z, nan=-99)
    mx = (zf == ndi.maximum_filter(zf, size=3)) & (zf >= Z_MIN)
    lab, n = ndi.label(zf >= 3)
    sizes = ndi.sum(np.ones_like(zf), lab, index=np.arange(1, n + 1))
    pts = np.argwhere(mx)
    keep = [p for p in pts if lab[tuple(p)] > 0 and sizes[lab[tuple(p)] - 1] <= 12]
    return z, valid, keep, b, s


def main():
    gs = land_geoms()
    res = {'detector': dict(window_px=41, z_min=Z_MIN, max_area_px=12, coast_buffer_km=10, box=BOX), 'nights': {}}
    det_all = {}
    for f in GR:
        a, tr = read(f)
        if not hasattr(main, 'sea'):
            land = rasterize([(g, 1) for g in gs], out_shape=a.shape, transform=tr, fill=0).astype(bool)
            dist = ndi.distance_transform_edt(~land) * abs(tr.a) * 111.2   # km (approx at 5N)
            main.sea = dist >= 10.0
            px_km2 = (abs(tr.a) * 111.2) * (abs(tr.e) * 111.2 * np.cos(np.radians(5.5)))
            ny, nx = a.shape
            main.lat = tr.f + (np.arange(ny) + 0.5) * tr.e; main.lon = tr.c + (np.arange(nx) + 0.5) * tr.a
            main.px_km2 = px_km2
        z, valid, keep, b, s = detect(a, main.sea)
        night = re.search(r'd(\d{8})_t(\d{4})', f).group(0)
        dets = [dict(lat=float(main.lat[p[0]]), lon=float(main.lon[p[1]]), z=float(z[tuple(p)]), rad=float(a[tuple(p)]),
                     bg=float(b[tuple(p)]), sig=float(s[tuple(p)])) for p in keep]
        area = float(valid.sum() * main.px_km2)
        res['nights'][night] = dict(file=f, valid_open_sea_km2=area, n_det=len(dets),
                                    median_sigma=float(np.nanmedian(s[valid])) if valid.any() else None)
        det_all[night] = dets
        print(night, 'valid km2 %.0f' % area, 'dets', len(dets), flush=True)
    # candidate
    k7 = [k for k in det_all if k.startswith('d20140307')][0]
    dd = det_all[k7]
    dist = lambda d: np.hypot((d['lat'] - LAT) * 111.2, (d['lon'] - LON) * 111.2 * np.cos(np.radians(LAT)))
    cand = min(dd, key=dist) if dd else None
    res['candidate'] = dict(det=cand, dist_km=float(dist(cand)) if cand else None)
    zc = cand['z'] if cand and dist(cand) < 2 else None
    # densities of detections at least as strong as the candidate
    tot_n, tot_a = 0, 0.0
    for k, dets in det_all.items():
        n_ge = sum(1 for d in dets if zc is not None and d['z'] >= zc and not (k == k7 and dist(d) < 2))
        res['nights'][k]['n_ge_cand'] = n_ge
        tot_n += n_ge; tot_a += res['nights'][k]['valid_open_sea_km2']
    res['density_ge_cand_per_1e4km2'] = dict(all_nights=tot_n / tot_a * 1e4 if tot_a else None,
                                             same_granule=res['nights'][k7]['n_ge_cand'] / res['nights'][k7]['valid_open_sea_km2'] * 1e4)
    # persistence of 7-March detections
    pers = []
    for d in dd:
        hits = []
        for k, dets in det_all.items():
            if k == k7: continue
            if any(np.hypot((e['lat'] - d['lat']) * 111.2, (e['lon'] - d['lon']) * 111.2 * np.cos(np.radians(5))) < 2 for e in dets):
                hits.append(k)
        pers.append(dict(**d, other_nights_within_2km=hits))
    res['detections_0307'] = pers
    res['all_detections'] = det_all
    json.dump(res, open(OUT, 'w'), indent=1)
    print(json.dumps({k: res[k] for k in ('candidate', 'density_ge_cand_per_1e4km2')}, indent=1))
    print('7 Mar detections:', len(dd), ' ge cand:', res['nights'][k7]['n_ge_cand'])


if __name__ == '__main__':
    main()
