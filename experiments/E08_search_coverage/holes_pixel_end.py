"""Coverage holes at ~20 m (overview 4) around the VIIRS-pixel end point 37.36S 89.53E."""
import numpy as np, rasterio
from rasterio.windows import from_bounds
from rasterio.enums import Resampling
a, b = -37.36, 89.53; R_out = 30 * 1.852
dlat = R_out / 111.195; dlon = R_out / (111.195 * np.cos(np.radians(a)))
bounds = (b - dlon, a - dlat, b + dlon, a + dlat)
f = 4; cov = None
for n in ['DHJ_SAS_5m', 'Fugro_AUV_5m', 'Fugro_DT_5m', 'GoPhoenix_SAS_5m']:
    with rasterio.open(f'/vsicurl/https://ausseabed-public-bathymetry.s3.amazonaws.com/L3/{n}/{n}_WGS84.tif') as s:
        w = from_bounds(*bounds, s.transform)
        H = int(round(2 * dlat / (s.res[1] * f))); W = int(round(2 * dlon / (s.res[0] * f)))
        arr = s.read(1, window=w, out_shape=(H, W), resampling=Resampling.nearest, boundless=True, fill_value=0)
        nod = s.nodata if s.nodata is not None else 0
        v = (arr != nod) & (arr != 0)
        if cov is None: cov = np.zeros((600, 600), bool)
        # resample v onto common 600x600 grid
        yi = (np.arange(600) * v.shape[0] / 600).astype(int); xi = (np.arange(600) * v.shape[1] / 600).astype(int)
        cov |= v[np.ix_(yi, xi)]
        print(n, v.shape, v.mean().round(3), flush=True)
yy, xx = np.meshgrid(np.linspace(a + dlat, a - dlat, 600), np.linspace(b - dlon, b + dlon, 600), indexing='ij')
r = np.hypot((yy - a) * 111.195, (xx - b) * 111.195 * np.cos(np.radians(a))) / 1.852
for R in [5, 10, 20, 30]:
    m = r <= R; print(f'R<= {R} NM: covered fraction at ~{2*R_out/600*1000:.0f} m sampling = {cov[m].mean():.4f}')
np.savez_compressed('experiments/E08_search_coverage/pixel_end_highres.npz', cov=cov, bounds=bounds)
