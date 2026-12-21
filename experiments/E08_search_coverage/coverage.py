"""E08: union coverage mask of the public 2014-17 Phase-2 sonar mosaics (AusSeabed L3, 5 m), read at the 64x overview."""
import numpy as np, rasterio, rasterio.warp
from rasterio.enums import Resampling
G = 0.005; lon = np.arange(84.0, 98.0, G) + G/2; lat = np.arange(-41.0, -32.0, G) + G/2
mask = np.zeros((lat.size, lon.size), np.uint8); per = {}
for n in ['DHJ_SAS_5m', 'Fugro_AUV_5m', 'Fugro_DT_5m', 'GoPhoenix_SAS_5m']:
    with rasterio.open(f'/vsicurl/https://ausseabed-public-bathymetry.s3.amazonaws.com/L3/{n}/{n}_WGS84.tif') as s:
        f = 64; a = s.read(1, out_shape=(s.height // f, s.width // f), resampling=Resampling.nearest)
        nod = s.nodata if s.nodata is not None else 0
        valid = (a != nod) & (a != 0)
        b = s.bounds; ys = np.linspace(b.top, b.bottom, a.shape[0], endpoint=False) - (b.top - b.bottom) / a.shape[0] / 2
        xs = np.linspace(b.left, b.right, a.shape[1], endpoint=False) + (b.right - b.left) / a.shape[1] / 2
        iy = ((ys - lat[0] + G/2) / G).astype(int); ix = ((xs - lon[0] + G/2) / G).astype(int)
        ok_y = (iy >= 0) & (iy < lat.size); ok_x = (ix >= 0) & (ix < lon.size)
        sub = valid[np.ix_(ok_y, ok_x)]; YY, XX = np.meshgrid(iy[ok_y], ix[ok_x], indexing='ij')
        m = np.zeros_like(mask); np.maximum.at(m, (YY[sub], XX[sub]), 1)
        per[n] = int(m.sum()); mask |= m
        print(n, a.shape, 'valid frac', valid.mean().round(3), 'cells', per[n], flush=True)
area = (G * 111.195) ** 2 * np.cos(np.radians(lat))[:, None]
print('union covered area km2: %.0f' % (area * mask).sum())
np.savez_compressed('experiments/E08_search_coverage/coverage_mask_0p005.npz', mask=mask, lat=lat, lon=lon)
