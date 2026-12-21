"""E12 step 1-2 on the World Bank / EOG 'Light Every Night' copy of NOAA operational VIIRS DNB SDR (SVDNB ... noaa_ops),
resampled by EOG to a 15 arc-second grid (rade9 = radiance x 1e9, W cm-2 sr-1 -> nW cm-2 sr-1).
Deviation from PLAN.md: this is a gridded (resampled) product, not the L1B swath; noted in README."""
import json, sys, numpy as np, rasterio
from rasterio.windows import from_bounds
B = 'https://globalnightlight.s3.amazonaws.com/201403/'
G = {'0307_1854': 'SVDNB_npp_d20140307_t1854027_e1859431_b12221_c20140308005943375376_noaa_ops.rade9.co.tif',
     '0306_1854': 'SVDNB_npp_d20140306_t1854281_e1900085_b12207_c20140307010009335110_noaa_ops.rade9.co.tif',
     '0306_1848': 'SVDNB_npp_d20140306_t1848465_e1854269_b12207_c20140307005428273410_noaa_ops.rade9.co.tif',
     '0308_1847': 'SVDNB_npp_d20140308_t1847557_e1853361_b12235_c20140309005336413533_noaa_ops.rade9.co.tif',
     '0308_1853': 'SVDNB_npp_d20140308_t1853373_e1859177_b12235_c20140309005917476123_noaa_ops.rade9.co.tif'}
LAT, LON = 5.36855, 94.12915
out = {}
for k, f in G.items():
    with rasterio.open('/vsicurl/' + B + f) as r:
        if k == '0307_1854': print('grid', r.res, r.nodata, r.dtypes, r.bounds)
        b = r.bounds
        if not (b.left < LON < b.right and b.bottom < LAT < b.top): out[k] = 'outside'; continue
        w = from_bounds(LON - 0.5, LAT - 0.5, LON + 0.5, LAT + 0.5, r.transform)
        a = r.read(1, window=w).astype(float); tr = r.window_transform(w)
    if r.nodata is not None: a[a == r.nodata] = np.nan
    ny, nx = a.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    lon = tr.c + (xx + 0.5) * tr.a; lat = tr.f + (yy + 0.5) * tr.e
    d = np.hypot((lat - LAT) * 111.2, (lon - LON) * 111.2 * np.cos(np.radians(LAT)))
    near = d < 3.0; ann = (d > 5) & (d < 40) & np.isfinite(a)
    med = np.nanmedian(a[ann]); mad = 1.4826 * np.nanmedian(np.abs(a[ann] - med))
    pk = np.nanmax(a[near]) if np.isfinite(a[near]).any() else np.nan
    i = np.nanargmax(np.where(near, a, -np.inf))
    # brightest pixels within 50 km
    w50 = (d < 50) & np.isfinite(a)
    order = np.argsort(-np.where(w50, a, -np.inf).ravel())[:8]
    top = [(round(float(a.ravel()[j]), 3), round(float(lat.ravel()[j]), 4), round(float(lon.ravel()[j]), 4), round(float(d.ravel()[j]), 1)) for j in order]
    out[k] = dict(valid_frac=float(np.isfinite(a).mean()), bg_median=float(med), bg_mad_sigma=float(mad),
                  peak_within_3km=float(pk), peak_lat=float(lat.ravel()[i]), peak_lon=float(lon.ravel()[i]),
                  snr=float((pk - med) / mad) if mad > 0 else None, top8_within_50km=top)
    np.save(f'data/cache/e12_{k}.npy', a)
print(json.dumps(out, indent=1))
json.dump(out, open('experiments/E12_viirs_dnb_direct/quicklook.json', 'w'), indent=1)
