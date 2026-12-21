"""Build deliverables/mh370_overview.geojson: known positions, VIIRS pixel, searched areas, modelled paths.
Every feature carries `category`, `status` (established / candidate / model) and `source` properties.
Usage: python tools/make_geojson.py
"""
import sys, json, os
sys.path.insert(0, 'src')
import numpy as np, pandas as pd
from shapely.geometry import shape, mapping, Polygon, MultiPolygon
from shapely.ops import unary_union
from rasterio import features
from rasterio.transform import from_origin
from satcom import bto_model, geodetic_to_ecef
from data_io import load_atsb_ephemeris
from flight import Wind, Declination, propagate, MODES

OUT = 'deliverables/mh370_overview.geojson'
F = []
def feat(geom, **p):
    F.append(dict(type='Feature', geometry=geom, properties=p))
def r5(x): return round(float(x), 5)
hms = lambda h, m, s: h * 3600 + m * 60 + s

# 1) ADS-B / Mode-S track (FR24 via sladen compilation) ---------------------------------------
a = pd.read_csv('data/raw/adsb/sladen_all-combined.csv').dropna(subset=['lat', 'lon']).sort_values('time')
a = a.drop_duplicates('time')
coords = [[r5(x), r5(y)] for x, y in zip(a.lon, a.lat)]
feat(dict(type='LineString', coordinates=coords), name='ADS-B track (KL to IGARI)', category='known_position',
     status='established', time_utc=f"{pd.to_datetime(a.time.iloc[0], unit='s')} to {pd.to_datetime(a.time.iloc[-1], unit='s')}",
     source='Flightradar24 ADS-B via sladen compilation (data/raw/adsb/sladen_all-combined.csv)')
la = a.iloc[-1]
feat(dict(type='Point', coordinates=[r5(la.lon), r5(la.lat)]), name='Last ADS-B position', category='known_position',
     status='established', time_utc=str(pd.to_datetime(la.time, unit='s')), altitude_ft=float(la.alt), source='FR24 via sladen')

# 2) Published radar positions -------------------------------------------------------------------
pts = [
    ('IGARI waypoint (last SSR ~17:21:13 UTC, ~3.2 NM after IGARI)', 103.5833, 6.9333, '2014-03-07T17:21:13Z',
     'MOT Malaysia Factual Information 2015 s1.1.3; waypoint 06 56 N 103 35 E', 'established (approximate: waypoint, not radar fix)'),
    ('Pulau Perak (military PSR, 18:02:59 UTC)', 98.94, 5.68, '2014-03-07T18:02:59Z',
     'Factual Information 2015 s1.1.3(a); island location, not a tabulated fix', 'established (approximate: island location)'),
    ('Last military radar, ~10 NM beyond MEKAR (18:22:12 UTC)', 96.5, 6.5, '2014-03-07T18:22:12Z',
     'Ashton et al. 2015 J. Navigation s6.1 (06 30 N 096 30 E, whole arc-minutes)', 'established (+-1-2 NM)'),
]
for n, lo, la_, t, s, st in pts:
    feat(dict(type='Point', coordinates=[lo, la_]), name=n, category='known_position', status=st, time_utc=t, source=s)
feat(dict(type='LineString', coordinates=[[103.5833, 6.9333], [98.94, 5.68], [96.5, 6.5]]),
     name='Military radar track 17:21-18:22 (approximate: straight lines between published points)',
     category='known_position', status='established in outline; exact path not public (radar data under NDA)',
     source='Factual Information 2015 Fig 1.1B; Ashton et al. 2015')
feat(dict(type='Point', coordinates=[101.7099, 2.7456]), name='Kuala Lumpur International Airport (departure 16:42 UTC)',
     category='known_position', status='established', time_utc='2014-03-07T16:42Z', source='Factual Information 2015')

# 3) Inmarsat arcs at 18:28 and 00:19 (geometry from the validated model, E01) ----------------------
eph = load_atsb_ephemeris(); BIAS = -495679.0
def arc(t, bto, alt_m, lats, lon_rng):
    out = []
    for lat in lats:
        lo = np.linspace(*lon_rng, 40001)
        b = bto_model(t, geodetic_to_ecef(np.full_like(lo, lat), lo, alt_m), eph, BIAS)
        i = np.argmin(abs(b - bto))
        if abs(b[i] - bto) < 5: out.append([r5(lo[i]), r5(lat)])
    return out
feat(dict(type='LineString', coordinates=arc(hms(24, 19, 29.416), 18400, 0.0, np.arange(-42, -19.9, 0.25), (80, 115))),
     name='7th arc (00:19:29 UTC, BTO 18400 us, sea level)', category='satellite_constraint', status='established',
     note='Aircraft was on or near this line at fuel exhaustion; +-~10 km for BTO noise and altitude',
     source='Inmarsat SU log (BigDataMalaysia 358bdd5), ATSB ephemeris, model in src/satcom.py (E01)')
feat(dict(type='LineString', coordinates=arc(hms(18, 28, 5.904), 12500, 10668.0, np.arange(3, 9.01, 0.1), (88, 104))),
     name='18:28 arc (BTO 12500 us, FL350)', category='satellite_constraint', status='established',
     source='Inmarsat SU log; src/satcom.py (E01)')

# 4) VIIRS DNB candidate pixel --------------------------------------------------------------------
feat(dict(type='Point', coordinates=[94.1292, 5.3686]), name='VIIRS DNB candidate light (as imaged)',
     category='candidate_observation', status='candidate (unverified; imagery not re-examined here)',
     time_utc='2014-03-07T18:55:37Z', source='Ulich & Bodin 2026 via mh370map.com/mh370-satellite-light (12 Dec 2026)')
feat(dict(type='Point', coordinates=[94.2124, 5.3539]), name='VIIRS candidate, parallax-corrected for 38,000 ft',
     category='candidate_observation', status='candidate', time_utc='2014-03-07T18:55:37Z',
     note='Aircraft position if the light is at 38,000 ft (view zenith 37.4 deg, satellite to the east)',
     source='mh370map.com; consistent with our own parallax calculation (E05)')

# 5) Searched areas: 2014-17 ATSB-led sonar coverage (E08 mask from AusSeabed L3 grids) ---------------
z = np.load('experiments/E08_search_coverage/coverage_mask_0p005.npz')
m = z['mask'].astype(np.uint8); lat = z['lat']; lon = z['lon']
dl = float(abs(lat[1] - lat[0])); dlo = float(abs(lon[1] - lon[0]))
if lat[0] < lat[-1]: m = m[::-1]; lat = lat[::-1]
tr = from_origin(lon[0] - dlo / 2, lat[0] + dl / 2, dlo, dl)
polys = [shape(g) for g, v in features.shapes(m, mask=m == 1, transform=tr) if v == 1]
u = unary_union(polys).simplify(0.01, preserve_topology=True)
u = MultiPolygon([p for p in (u.geoms if hasattr(u, 'geoms') else [u]) if p.area > 0.002])
area_km2 = sum(p.area for p in u.geoms) * 111.2 ** 2 * np.cos(np.radians(-36))
g = mapping(u); g = json.loads(json.dumps(g), parse_float=lambda x: round(float(x), 4))
feat(g, name='2014-2017 ATSB-led underwater search: sonar/bathymetry coverage', category='searched_area',
     status='established (geographic coverage; not probability of detection)', approx_area_km2=round(area_km2, -3),
     note='Derived from AusSeabed L3 survey grids at 0.005 deg; small gaps below ~0.5 km not resolved. '
          'Coverage is not the same as detection: the ATSB estimated high but <1 POD; see E08.',
     source='Geoscience Australia AusSeabed MH370 L3 products; experiments/E08_search_coverage')
SC = 'data/raw/search_coverage/'
LAYERS = [('oi-2018-coverage-traced.geojson', 'Ocean Infinity 2018 search (third-party trace)',
           'candidate (geographic coverage traced from published maps by lilani-dk; see PROVENANCE)'),
          ('bluefin-21-2014.geojson', 'Bluefin-21 AUV search, April-May 2014', 'established (approximate outline)'),
          ('oi-2025-zone.geojson', 'Ocean Infinity 2025-26 planned search zone', 'planned zone, not coverage')]
for fn, nm, st in LAYERS:
    if not os.path.exists(SC + fn): continue
    for f in json.load(open(SC + fn))['features']:
        if f['geometry'] is None or f['geometry']['type'] not in ('Polygon', 'MultiPolygon'): continue
        f['properties'] = dict(name=nm + (f" - {f['properties'].get('site')}" if f['properties'].get('site') else ''),
                               category='searched_area', status=st, source=SC + fn,
                               note='Coverage is not detection probability; see E10 for per-layer POD assumptions.')
        F.append(f)

# 6) Modelled paths ---------------------------------------------------------------------------------
wind = Wind(); decl = Declination()
cs = json.load(open('experiments/E02_path_ensemble/out/combined_summary.json'))['with2314']
W = cs['mode_weights']; rng = np.random.default_rng(1)
LAT, LON = [], []
for mode, w in W.items():
    k = int(round(w * 4000))
    if k == 0: continue
    zz = np.load(f'experiments/E02_path_ensemble/out/{mode}_samples.npz')
    idx = rng.choice(zz['lat'].shape[1], k)
    LAT.append(zz['lat'][:, idx]); LON.append(zz['lon'][:, idx]); times = zz['times']
LAT = np.concatenate(LAT, 1); LON = np.concatenate(LON, 1)
med = [[r5(np.median(LON[i])), r5(np.median(LAT[i]))] for i in range(len(times) - 1)]
feat(dict(type='LineString', coordinates=[[96.5, 6.5]] + med[:1]), name='E02: unmodelled segment 18:22 -> 19:41',
     category='model_path', status='speculative (not constrained by E02; turn south assumed between)',
     source='this project')
feat(dict(type='LineString', coordinates=med), name='E02 ensemble pointwise-median path 19:41 -> 00:19 (LNAV/CTT/CTH mixture)',
     category='model_path', status='model (assumption-dependent; no fuel constraint)',
     times_utc=[f"{int(t//3600)%24:02d}:{int(t%3600//60):02d}:{int(t%60):02d}" for t in times[:-1]],
     source='experiments/E02_path_ensemble (combined_summary.json)')
lo95 = cs['end_lat_pct']
endpts = [[r5(x), r5(y)] for x, y in zip(LON[-2], LAT[-2])]
sel = [p for p in sorted(endpts, key=lambda p: p[1]) if lo95['2.5'] <= p[1] <= lo95['97.5']]
feat(dict(type='LineString', coordinates=sel[::max(1, len(sel) // 200)]), name='E02 95% end-point interval on 7th arc',
     category='model_path', status='model', end_lat_median=lo95['50'], source='E02')
feat(dict(type='Point', coordinates=[cs['end_lon_pct']['50'], lo95['50']]), name='E02 median end point (00:19:29)',
     category='model_path', status='model', source='E02')
# route through the VIIRS candidate (best CTT fit from the pixel, E05)
t0 = hms(18, 55, 37); tt = np.arange(t0, hms(24, 19, 30), 300.0)
o = propagate(np.array([5.3686]), np.array([94.1292]), np.array([1]), np.array([185.85]), np.array([0.775]), np.array([260.]),
              t0, tt, wind, decl)
pre = json.load(open('experiments/E05_viirs_pixel_consistency/route_pre_pixel.json')) if os.path.exists(
    'experiments/E05_viirs_pixel_consistency/route_pre_pixel.json') else None
coords = ([[r5(x), r5(y)] for x, y in pre['coords']] if pre else [[96.5, 6.5]]) + \
         [[r5(x), r5(y)] for x, y in zip(o['lon'][:, 0], o['lat'][:, 0])]
feat(dict(type='LineString', coordinates=coords),
     name='Route through VIIRS candidate: offset NW, turn south ~18:37, constant true track 185.85 deg',
     category='model_path', status='candidate-conditional (valid only if the light is MH370)',
     end_00_19=[-37.33, 89.45],
     note='Pre-pixel leg: our fit of the Ulich-Bodin route family to the 18:25-18:40 BTO/BFO (E05 sensitivity.py)' if pre
          else 'Pre-pixel leg not drawn (straight line placeholder)',
     source='experiments/E05_viirs_pixel_consistency')

os.makedirs('deliverables', exist_ok=True)
json.dump(dict(type='FeatureCollection', name='MH370 overview (us0ris/370)', features=F), open(OUT, 'w'))
print(OUT, len(F), 'features', os.path.getsize(OUT) // 1024, 'KiB')
