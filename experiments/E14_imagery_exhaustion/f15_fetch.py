"""Fetch windows of F15 OLS night orbits (tir, vis, flag, samples) from the globalnightlight bucket (COG range reads).
Target orbit: 2014-03-07 20:06. Controls: the F15 orbit on 5, 6, 8, 9 March 2014 whose nadir passes closest to
0N 92E (selected from 'samples' only).  Window 22S-10N, 82-102E at full 30-arcsec resolution.
Output: data/cache/e14/f15_<orbit>_<layer>.npy and f15_window.json (transform)."""
import json, re, urllib.request, numpy as np, rasterio
from rasterio.windows import from_bounds
B = 'https://globalnightlight.s3.amazonaws.com/'
BOX = (82.0, -22.0, 102.0, 10.0)
OUT = 'data/cache/e14/'

def orbits(day):
    x = urllib.request.urlopen(B + f'?list-type=2&prefix=F152014/F15201403{day:02d}').read().decode()
    return sorted(set(re.findall(r'F152014/(F15\d{12})\.night\.OIS\.samples', x)))

def nadir_dist(o):
    with rasterio.open('/vsicurl/' + B + f'F152014/{o}.night.OIS.samples.co.tif') as r:
        try:
            w = from_bounds(91.5, -0.5, 92.5, 0.5, r.transform)
            a = r.read(1, window=w, boundless=True, fill_value=0)
        except Exception:
            return 9999
    v = a[a > 0]
    return abs(np.median(v) - 733) if v.size > 0.5 * a.size else 9999

def fetch(o):
    meta = {}
    for lay in ('samples', 'flag', 'tir', 'vis'):
        with rasterio.open('/vsicurl/' + B + f'F152014/{o}.night.OIS.{lay}.co.tif') as r:
            w = from_bounds(*BOX, r.transform).round_offsets().round_lengths()
            a = r.read(1, window=w, boundless=True, fill_value=0)
            meta = dict(transform=list(r.window_transform(w))[:6], dtype=str(a.dtype), shape=a.shape)
        np.save(OUT + f'f15_{o}_{lay}.npy', a)
    return meta

if __name__ == '__main__':
    sel = {'target': 'F15201403072006'}
    for day in (5, 6, 8, 9):
        c = [(nadir_dist(o), o) for o in orbits(day)]
        c = [x for x in c if x[0] < 9999]; c.sort()
        print(day, c[:3]); sel[f'control_{day}'] = c[0][1] if c else None
    meta = {}
    for k, o in sel.items():
        if o: meta[o] = fetch(o); print(k, o, meta[o])
    json.dump(dict(selection=sel, meta=meta, box=BOX), open('experiments/E14_imagery_exhaustion/f15_window.json', 'w'), indent=1)
