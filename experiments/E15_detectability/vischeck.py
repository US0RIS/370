"""Visual sanity check of the contrail detector: I5 BT chips (+-45 km) around aircraft where ERA5 says contrails form
(clear sky, highest RHi). Draws the apparent aircraft position (red +) and the 1-15 km 'behind' line (cyan) and the two
+-4 km side lines (white dotted). Also the same aircraft's DNB chip. Output: figures/vischeck_contrails.png"""
import sys, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from mh370detect import fetch, viirs, geo

cases = json.load(open(sys.argv[1]))
fig, axs = plt.subplots(3, 4, figsize=(16, 12.5))
cache = {}
for ax, c in zip(axs.ravel(), cases):
    sat = c['sat']; b = fetch.SAT_BUCKET[sat]
    if c['gran'] not in cache:
        ik = fetch.companion_key(sat, c['gran'], 'VIIRS-I5-SDR'); gk = fetch.companion_key(sat, c['gran'], 'VIIRS-IMG-GEO-TC')
        cache = {c['gran']: viirs.I5Granule(fetch.download(fetch.s3_url(b, ik)), fetch.download(fetch.s3_url(b, gk)))}
    gi = cache[c['gran']]
    r, cc, d = gi.nearest(c['app_lat'], c['app_lon'])
    H = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    chip = gi.bt[max(r - H, 0):r + H + 1, max(cc - H, 0):cc + H + 1]
    la = gi.lat[max(r - H, 0):r + H + 1, max(cc - H, 0):cc + H + 1]; lo = gi.lon[max(r - H, 0):r + H + 1, max(cc - H, 0):cc + H + 1]
    vmin, vmax = np.nanpercentile(chip, [1, 99])
    ax.imshow(chip, cmap='gray', vmin=vmin, vmax=vmax)
    def topix(lats, lons):
        out = []
        for a, bb in zip(np.atleast_1d(lats), np.atleast_1d(lons)):
            rr, c2, _ = gi.nearest(a, bb); out.append((rr - max(r - H, 0), c2 - max(cc - H, 0)))
        return np.array(out)
    dd = np.arange(1, 15.1, 1.0)
    back = (c['track'] + 180) % 360
    L = topix(*geo.gc_dest(c['app_lat'], c['app_lon'], back, dd))
    ax.plot(L[:, 1], L[:, 0], 'c-', lw=1)
    for s in (90, -90):
        la2, lo2 = geo.gc_dest(*geo.gc_dest(c['app_lat'], c['app_lon'], back, dd), back + s, 4.0)
        S = topix(la2, lo2); ax.plot(S[:, 1], S[:, 0], 'w:', lw=0.8)
    ax.plot(cc - max(cc - H, 0), r - max(r - H, 0), 'r+', ms=10)
    ax.set_title(f"{sat} {c['date']} {c['t_type']} FL{int(c['alt'] / 100)}\nRHi {c['rhi']:.0f}% pers={c['persist']} dBT={c['dBT']:.2f} K", fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
plt.suptitle('E15 visual check: VIIRS I5 BT (375 m) around ADS-B aircraft where ERA5 SAC predicts contrail formation, clear sky\n'
             'red + = parallax-corrected aircraft position; cyan = 1-15 km behind; dotted = +-4 km side lines; chip ±45 km; grey stretch 2-99.5 %')
plt.tight_layout()
(REPO / 'experiments/E15_detectability/figures').mkdir(exist_ok=True)
plt.savefig(str(REPO / 'experiments/E15_detectability/figures/vischeck_contrails') + ('_zoom' if len(sys.argv) > 2 else '') + '.png', dpi=80)
for p in (REPO / 'data/cache/e15/files').glob('*'):
    if p.name.startswith(('SVI05', 'GITCO')) and not any(k in p.name for k in []):
        pass
print('ok')
