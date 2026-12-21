"""P4: radiant intensity of the E12 candidate light (7 Mar 2014 18:55:37) measured the same way as for ADS-B aircraft:
excess radiance over the 8-connected z>=3 component around the peak, times cell area. On the EOG 15" grid each cell
has area (15")^2 cos(lat); a nearest-neighbour regrid repeats each swath pixel over ~2.6 cells, so the sum over cells
x cell area approximates the sum over swath pixels x pixel area (same quantity as the swath measurement).
Also evaluates D1-on-grid (41x41 cell chip, centre-excluded MAD) for comparability."""
import json, sys
from pathlib import Path
import numpy as np, rasterio
from rasterio.windows import from_bounds
from scipy import ndimage as ndi
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from mh370detect import detect

F = 'https://globalnightlight.s3.amazonaws.com/201403/SVDNB_npp_d20140307_t1854027_e1859431_b12221_c20140308005943375376_noaa_ops.rade9.co.tif'
LAT, LON = 5.36855, 94.12915
with rasterio.open('/vsicurl/' + F) as r:
    w = from_bounds(LON - 0.15, LAT - 0.15, LON + 0.15, LAT + 0.15, r.transform)
    a = r.read(1, window=w).astype(float)   # nW cm-2 sr-1
    tr = r.window_transform(w)
lat = tr.f + (np.arange(a.shape[0]) + 0.5) * tr.e
lon = tr.c + (np.arange(a.shape[1]) + 0.5) * tr.a
i = int(np.argmin(np.abs(lat - LAT))); j = int(np.argmin(np.abs(lon - LON)))
ps = detect.point_source(a, i, j, win=41, excl=9, box=4, zthr=6.0, max_area=12)
cell_km2 = (abs(tr.a) * 111.32 * np.cos(np.radians(LAT))) * (abs(tr.e) * 110.57)
I = ps['excess_sum'] * 1e-9 * cell_km2 * 1e10
# alternative: peak excess x one swath pixel area (742 m x 742 m nominal DNB)
I_pix = (a[i + ps['dr'], j + ps['dc']] - ps['b']) * 1e-9 * 0.742 ** 2 * 1e10
out = dict(file=F.rsplit('/', 1)[1], d1_on_grid=ps, cell_km2=cell_km2, I_W_sr_component=I, I_W_sr_peak_x_pixel=I_pix)
json.dump(out, open(REPO / 'experiments/E15_detectability/candidate_intensity.json', 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
