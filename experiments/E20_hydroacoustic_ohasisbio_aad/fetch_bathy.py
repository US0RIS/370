"""E20: coarse global bathymetry for SOFAR-path blockage, 10-70 S, 40-125 E.
Source: Mapzen/Tilezen 'terrarium' elevation tiles on AWS Open Data (s3://elevation-tiles-prod, anonymous HTTPS). At zoom <= 7
the ocean part is derived from ETOPO1 (1 arc-min) / GEBCO-derived grids (Tilezen docs); we use zoom 5 (~4.9 km px at the equator,
~3.5 km at 45 S), i.e. ETOPO1-class resolution. GEBCO itself is blocked here. Elevation = R*256 + G + B/256 - 32768 (m).
Output: data/cache/e20/bathy_z5.npz (lat, lon 1-D regular grid after Mercator->latlon resampling; z in m, negative = below sea level)."""
import numpy as np, io, os, math, urllib.request
from PIL import Image
ROOT = os.path.abspath(os.path.dirname(__file__) + "/../.."); OUT = f"{ROOT}/data/cache/e20"; os.makedirs(f"{OUT}/tiles", exist_ok=True)
Z = 5; N = 2**Z
def tx(lon): return int((lon + 180) / 360 * N)
def ty(lat): return int((1 - math.log(math.tan(math.radians(lat)) + 1/math.cos(math.radians(lat))) / math.pi) / 2 * N)
LAT0, LAT1, LON0, LON1 = -70.0, -10.0, 40.0, 125.0
xs = range(tx(LON0), tx(LON1) + 1); ys = range(ty(LAT1), ty(LAT0) + 1)
mos = np.zeros((len(ys)*256, len(xs)*256), np.float32)
for j, y in enumerate(ys):
    for i, x in enumerate(xs):
        fn = f"{OUT}/tiles/{Z}_{x}_{y}.png"
        if not os.path.exists(fn):
            urllib.request.urlretrieve(f"https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{Z}/{x}/{y}.png", fn)
        a = np.asarray(Image.open(fn).convert("RGB")).astype(np.float64)
        mos[j*256:(j+1)*256, i*256:(i+1)*256] = a[..., 0]*256 + a[..., 1] + a[..., 2]/256 - 32768
# pixel centres -> lon/lat
px = (np.arange(mos.shape[1]) + 0.5)/256 + xs[0]; py = (np.arange(mos.shape[0]) + 0.5)/256 + ys[0]
lon_m = px/N*360 - 180; lat_m = np.degrees(np.arctan(np.sinh(np.pi*(1 - 2*py/N))))
lat = np.arange(LAT1, LAT0 - 1e-9, -0.04); lon = np.arange(LON0, LON1 + 1e-9, 0.04)
iy = np.clip(np.searchsorted(-lat_m, -lat), 0, len(lat_m)-1); ix = np.clip(np.searchsorted(lon_m, lon), 0, len(lon_m)-1)
z = mos[np.ix_(iy, ix)]
np.savez_compressed(f"{OUT}/bathy_z5.npz", lat=lat, lon=lon, z=z.astype(np.float32))
print("tiles", len(xs)*len(ys), "grid", z.shape, "z range", z.min(), z.max())
# sanity checks against known depths/heights
for name, la, lo in [("Kerguelen Is. (land)", -49.3, 69.5), ("Heard I. (land)", -53.1, 73.5), ("Broken Ridge crest", -30.8, 95.0),
                     ("Wharton Basin", -20.0, 100.0), ("Perth Abyssal Plain", -30.0, 108.0), ("Amsterdam I. (land)", -37.83, 77.55)]:
    print(f"{name:24s} {z[np.argmin(abs(lat-la)), np.argmin(abs(lon-lo))]:8.0f} m")
