"""E10: fetch the AusSeabed MH370 150 m bathymetry (EPSG:3857) at overview factor 4 (~600 m Mercator px, ~490 m ground
at 35S) over 84-106E, 42-22S and compute slope. Output: data/cache/bathy/bathy_ov4.npz (gitignored)."""
import numpy as np, rasterio
from rasterio.windows import from_bounds
from rasterio.enums import Resampling
from pyproj import Transformer
URL = '/vsicurl/https://ausseabed-public-bathymetry.s3.amazonaws.com/L3/4421-30_mh370_2017_eCat100315/bathymetry_150m_all_3857.tif'
tr = Transformer.from_crs('EPSG:4326', 'EPSG:3857', always_xy=True)
x0, y0 = tr.transform(84.0, -42.0); x1, y1 = tr.transform(106.0, -22.0)
F = 4
with rasterio.open(URL) as s:
    win = from_bounds(x0, y0, x1, y1, s.transform).round_offsets().round_lengths()
    shp = (int(win.height // F), int(win.width // F))
    z = s.read(1, window=win, out_shape=shp, resampling=Resampling.nearest)
    wt = s.window_transform(win)
    nod = s.nodata
z = np.where((z < -1e30) | (z == nod) | ~np.isfinite(z), np.nan, z).astype(np.float32)
px = wt.a * F; py = -wt.e * F
xs = wt.c + px * (np.arange(shp[1]) + 0.5); ys = wt.f - py * (np.arange(shp[0]) + 0.5)
inv = Transformer.from_crs('EPSG:3857', 'EPSG:4326', always_xy=True)
lon, _ = inv.transform(xs, np.full_like(xs, y0)); _, lat = inv.transform(np.full_like(ys, x0), ys)
# slope: Mercator px -> ground metres via cos(lat)
k = np.cos(np.radians(lat))[:, None]
gy, gx = np.gradient(z, py, px)            # per mercator metre
slope = np.degrees(np.arctan(np.hypot(gx, gy) / k))
np.savez_compressed('data/cache/bathy/bathy_ov4.npz', z=z.astype(np.float32), slope=slope.astype(np.float32), lat=lat, lon=lon)
print('shape', z.shape, 'valid frac %.3f' % np.isfinite(z).mean(), 'lat', lat.min(), lat.max(), 'lon', lon.min(), lon.max(),
      'slope pct50/90/99', np.nanpercentile(slope, [50, 90, 99]))
