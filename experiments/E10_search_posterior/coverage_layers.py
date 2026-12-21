"""E10: rasterise every seabed-search layer onto one 0.01 deg grid (lat -45..-18, lon 78..110) and attach slope.
Layers (uint8 masks):
  p2      2014-17 Phase-2 sonar union (E08 mask from AusSeabed L3 5 m mosaics, 0.005 deg -> 0.01 deg, any)
  bf14    Bluefin-21 2014 (ATSB-published area; geojson from gmkf7vfyfb-web repo, grade B/C)
  oi18    Ocean Infinity 2018 'covered' polygons traced from the Malaysian MOT weekly updates #10/#18
          (lilani-dk/mh370-open-search-map, commit 140d63d; traced area 104,100 km2 vs 106,200 reported) [grade C]
  oi18u   the Site-4 'reported-unmapped' feature of the same layer
  oi18c   CAPTION KML outline of the 2018 search (community tracing, grade C; outer envelope, not swaths)
  oi25    2025-26 Armada AIS-derived 'probably searched' footprint (lilani-dk; approximate)
Writes experiments/E10_search_posterior/out/coverage_grid.npz and prints areas (km2)."""
import json, numpy as np, rasterio.features as rf
from affine import Affine
G = 0.01; LAT0, LAT1, LON0, LON1 = -45.0, -18.0, 78.0, 110.0
lat = np.arange(LAT1, LAT0, -G) - G / 2; lon = np.arange(LON0, LON1, G) + G / 2        # rows north->south
tr = Affine(G, 0, LON0, 0, -G, LAT1); shp = (lat.size, lon.size)
area = (G * 111.195) ** 2 * np.cos(np.radians(lat))[:, None] * np.ones(shp)
def rast(path, filt=lambda p: True):
    d = json.load(open(path)); geoms = [f['geometry'] for f in d['features'] if f['geometry']['type'] in ('Polygon', 'MultiPolygon') and filt(f['properties'])]
    return rf.rasterize([(g, 1) for g in geoms], out_shape=shp, transform=tr, dtype='uint8', all_touched=False)
L = {}
cv = np.load('experiments/E08_search_coverage/coverage_mask_0p005.npz')
m, la, lo = cv['mask'], cv['lat'], cv['lon']
p2 = np.zeros(shp, np.uint8)
iy = np.floor((LAT1 - la) / G).astype(int); ix = np.floor((lo - LON0) / G).astype(int)
YY, XX = np.meshgrid(iy, ix, indexing='ij'); k = m > 0
p2[YY[k], XX[k]] = 1
L['p2'] = p2
R = 'data/raw/search_coverage/'
L['bf14'] = rast(R + 'bluefin-21-2014.geojson')
L['oi18'] = rast(R + 'oi-2018-coverage-traced.geojson', lambda p: p.get('kind') == 'covered')
L['oi18u'] = rast(R + 'oi-2018-coverage-traced.geojson', lambda p: p.get('kind') != 'covered')
L['oi18c'] = rast(R + 'caption_oi-2018-outline.geojson')
L['oi25'] = rast(R + 'oi-2025-ship.geojson', lambda p: p.get('kind') == 'ship-footprint')
L['oi26'] = rast(R + 'oi-2026-ship.geojson', lambda p: p.get('kind') == 'ship-footprint')
for k_, v in L.items(): print(f'{k_:6s} area {np.sum(area * v):10.0f} km2')
print('oi18 & p2 overlap', round(np.sum(area * (L['oi18'] & L['p2']))), ' oi18c minus p2', round(np.sum(area * (L['oi18c'] & ~L['p2'].astype(bool)))),
      ' oi18c & oi18', round(np.sum(area * (L['oi18c'] & L['oi18']))), ' oi18 outside oi18c', round(np.sum(area * (L['oi18'] & (1 - L['oi18c'])))))
print('oi25 & p2', round(np.sum(area * (L['oi25'] & L['p2']))), ' oi25 & oi18', round(np.sum(area * (L['oi25'] & L['oi18']))))
# slope (deg) from AusSeabed 150 m bathymetry (overview 4), nearest-neighbour onto the grid; NaN where no data
b = np.load('data/cache/bathy/bathy_ov4.npz')
iy = np.clip(np.searchsorted(-b['lat'], -lat), 0, b['lat'].size - 1); ix = np.clip(np.searchsorted(b['lon'], lon), 0, b['lon'].size - 1)
# block maximum-ish: use the 90th percentile of slope within each 0.01 deg cell (~2x2 native px) -> take nearest px
slope = b['slope'][np.ix_(iy, ix)]; slope[(lat[:, None] < b['lat'].min()) | (lat[:, None] > b['lat'].max()) | (lon[None] < b['lon'].min()) | (lon[None] > b['lon'].max())] = np.nan
depth = b['z'][np.ix_(iy, ix)]
for k_ in ['p2', 'oi18', 'oi18c', 'oi25']:
    s = slope[L[k_] > 0]; print(k_, 'slope coverage %.2f' % np.isfinite(s).mean(), 'pct>10deg %.3f >20deg %.3f' % (np.nanmean(s > 10), np.nanmean(s > 20)))
np.savez_compressed('experiments/E10_search_posterior/out/coverage_grid.npz', lat=lat, lon=lon, area=area.astype(np.float32),
                    slope=slope.astype(np.float32), depth=depth.astype(np.float32), **L)
