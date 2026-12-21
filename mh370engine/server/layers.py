"""Static evidence layers for the map (GeoJSON), assembled from repository data and the core satcom model.

Every feature carries:
  evidence   'observed' | 'inferred' | 'modelled' | 'speculative'   (styling convention, docs/engine/UI.md)
  source     provenance string (file / document)
  name       human-readable label
Layers produced by the engine (candidates, resting locations, density, particles) are NOT built here; they come from
the runtime through the bridge (mh370engine/server/bridge.py).

No science is done here beyond geometry for display: BTO arcs are iso-BTO loci of the project's validated forward
model (src/satcom.py, E01; or mh370engine.obs when it exposes the same functions), drawn at a stated display altitude.
"""
from __future__ import annotations

import csv
import functools
import json
import math
import os
import sys
import threading

import numpy as np

from .geo import buffer_segment, circle, fc, feature

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
P = lambda *a: os.path.join(ROOT, *a)  # noqa: E731
_lock = threading.Lock()

EVIDENCE_CLASSES = {
    'observed': 'Observed evidence: measured or documented directly (positions, measurement loci, finds, sonar).',
    'inferred': 'Inferred: derived from observations through a stated model or tracing, with uncertainty.',
    'modelled': 'Modelled: trajectory-model output (engine runs or earlier project experiments).',
    'speculative': 'Speculative: conditional on unverified evidence or assumed geometry; a hypothesis, not a finding.',
}


def hms(h, m, s):
    return h * 3600 + m * 60 + s


# ------------------------------------------------------------------------------------------------ satcom model
def _satcom():
    """Return (bto_model, geodetic_to_ecef, ecef_to_geodetic, ephemeris, source_label)."""
    try:  # the engine's observation package, once it exposes the same primitives
        from mh370engine.obs import satcom as S  # type: ignore
        eph = S.load_ephemeris() if hasattr(S, 'load_ephemeris') else None
        if eph is not None and all(hasattr(S, k) for k in ('bto_model', 'geodetic_to_ecef', 'ecef_to_geodetic')):
            return S.bto_model, S.geodetic_to_ecef, S.ecef_to_geodetic, eph, 'mh370engine.obs.satcom'
    except Exception:
        pass
    src = P('src')
    if src not in sys.path:
        sys.path.insert(0, src)
    import satcom as S  # noqa: E402  (src/satcom.py, E01-validated)
    import pandas as pd
    a = pd.read_csv(P('data/raw/inmarsat3f1/atsb_jun2014_table4_satellite_ecef_sladen.csv'))
    a.columns = ['t', 'x', 'y', 'z', 'vx', 'vy', 'vz']
    secs = []
    for s in a.t:
        hh, mm, ss = map(int, s.split(':'))
        secs.append(hh * 3600 + mm * 60 + ss + (86400 if hh < 12 else 0))
    eph = S.Ephemeris(secs, a[['x', 'y', 'z']].values * 1e3, a[['vx', 'vy', 'vz']].values * 1e3)
    return S.bto_model, S.geodetic_to_ecef, S.ecef_to_geodetic, eph, 'src/satcom.py (E01) + ATSB Jun-2014 Table 4 ephemeris'


BTO_BIAS_US = -495679.0  # ATSB value adopted in E01
# Handshake BTOs after the 18:22 radar loss. Values from the Inmarsat SU log (data/raw/inmarsat_posttakeoff_*.csv);
# log-on corrections per DSTG 2016 s5.2 / Table 10.1 as recorded in experiments/E01_satcom_model/README.md.
BTO_ARCS = [
    # id, t, bto_us (corrected), sigma_us, display altitude ft, label, note
    ('BTO-182527', hms(18, 25, 27.421), 12520, 62, 35000, '18:25:27 log-on request (R600)', 'raw 17120 us, -4600 us R600 log-on offset'),
    ('BTO-182805', hms(18, 28, 5.904), 12500, 29, 35000, '18:28:05 R-channel', ''),
    ('BTO-194102', hms(19, 41, 2.906), 11500, 29, 35000, 'Arc 1  19:41:03', ''),
    ('BTO-204104', hms(20, 41, 4.904), 11740, 29, 35000, 'Arc 2  20:41:05', ''),
    ('BTO-214126', hms(21, 41, 26.905), 12780, 29, 35000, 'Arc 3  21:41:27', ''),
    ('BTO-224121', hms(22, 41, 21.906), 14540, 29, 35000, 'Arc 4  22:41:22', ''),
    ('BTO-001059', hms(24, 10, 59.928), 18040, 29, 35000, 'Arc 6  00:10:59', ''),
    ('BTO-001929', hms(24, 19, 29.416), 18400, 62, 0, 'Arc 7  00:19:29 log-on (R600)', 'raw 23000 us, -4600 us R600 log-on offset; drawn at sea level'),
]
# 23:14 (Arc 5) was an unanswered C-channel call: BFO only, no BTO -> no arc.


def _iso_bto_ring(bto_model, g2e, e2g, eph, t, bto, alt_m, nb=721):
    """Closed ring of points (lon, lat) where the modelled BTO equals `bto` at altitude alt_m (bisection in range
    from the sub-satellite point along nb bearings). Returns (lon[nb], lat[nb])."""
    slat, slon, _ = e2g(np.asarray(eph.pos(float(t)))[None, :])
    slat, slon = math.radians(float(slat[0])), math.radians(float(slon[0]))
    brg = np.radians(np.linspace(0, 360, nb))
    lo_r = np.full(nb, math.radians(0.2))
    hi_r = np.full(nb, math.radians(80.0))

    def at(rho):
        p2 = np.arcsin(np.sin(slat) * np.cos(rho) + np.cos(slat) * np.sin(rho) * np.cos(brg))
        l2 = slon + np.arctan2(np.sin(brg) * np.sin(rho) * np.cos(slat), np.cos(rho) - np.sin(slat) * np.sin(p2))
        return np.degrees(p2), (np.degrees(l2) + 540) % 360 - 180

    for _ in range(48):
        mid = 0.5 * (lo_r + hi_r)
        la, lo = at(mid)
        b = bto_model(float(t), g2e(la, lo, alt_m), eph, BTO_BIAS_US)
        up = b > bto
        hi_r = np.where(up, mid, hi_r)
        lo_r = np.where(up, lo_r, mid)
    la, lo = at(0.5 * (lo_r + hi_r))
    return lo, la


def _ring_coords(lo, la, window=(60.0, 130.0, -55.0, 30.0)):
    """Split a ring into line pieces that lie within the display window (lon0, lon1, lat0, lat1)."""
    w0, w1, s0, s1 = window
    keep = (lo >= w0) & (lo <= w1) & (la >= s0) & (la <= s1)
    pieces, cur = [], []
    for k, x, y in zip(keep, lo, la):
        if k:
            cur.append([round(float(x), 4), round(float(y), 4)])
        elif cur:
            pieces.append(cur)
            cur = []
    if cur:
        pieces.append(cur)
    if len(pieces) > 1 and keep[0] and keep[-1]:  # ring wraps through bearing 0
        pieces[0] = pieces.pop() + pieces[0]
    return [p for p in pieces if len(p) > 1]


@functools.lru_cache(maxsize=8)
def bto_arcs(alt_ft: float | None = None, nsig: float = 2.0) -> dict:
    """All handshake BTO arcs (lines) and +-nsig BTO bands (polygons, annuli clipped by the client view)."""
    with _lock:
        bto_model, g2e, e2g, eph, label = _satcom()
    feats = []
    for oid, t, bto, sig, alt_def, name, note in BTO_ARCS:
        alt = (alt_def if alt_ft is None else alt_ft) * 0.3048
        lo, la = _iso_bto_ring(bto_model, g2e, e2g, eph, t, bto, alt)
        lines = _ring_coords(lo, la)
        props = dict(obs_id=oid, name=name, t=t, bto_us=bto, sigma_us=sig, display_alt_ft=round(alt / 0.3048),
                     evidence='observed', note=note, layer_part='arc',
                     source=f'Inmarsat SU log (BigDataMalaysia CSV); iso-BTO locus from {label}; bias {BTO_BIAS_US:.0f} us')
        feats.append(feature({'type': 'MultiLineString', 'coordinates': lines}, **props))
        lo1, la1 = _iso_bto_ring(bto_model, g2e, e2g, eph, t, bto - nsig * sig, alt)
        lo2, la2 = _iso_bto_ring(bto_model, g2e, e2g, eph, t, bto + nsig * sig, alt)
        outer = [[round(float(x), 4), round(float(y), 4)] for x, y in zip(lo2, la2)]
        inner = [[round(float(x), 4), round(float(y), 4)] for x, y in zip(lo1[::-1], la1[::-1])]
        feats.append(feature({'type': 'Polygon', 'coordinates': [outer, inner]},
                             **{**props, 'layer_part': 'band', 'evidence': 'inferred',
                                'name': f'{name}: +-{nsig:g} sigma BTO band ({nsig * sig:.0f} us)'}))
    return fc(feats, model=label)


# ------------------------------------------------------------------------------------------------ positions
def _overview():
    p = P('deliverables/mh370_overview.geojson')
    return json.load(open(p))['features'] if os.path.exists(p) else []


@functools.lru_cache(maxsize=1)
def flight_track() -> dict:
    """Documented flight track: ADS-B (observed) and published radar points (observed, approximate)."""
    import pandas as pd
    feats = []
    a = pd.read_csv(P('data/raw/adsb/sladen_all-combined.csv')).dropna(subset=['lat', 'lon']).sort_values('time')
    a = a.drop_duplicates('time')
    feats.append(feature({'type': 'LineString', 'coordinates': [[round(x, 5), round(y, 5)] for x, y in zip(a.lon, a.lat)]},
                         name='ADS-B / Mode-S track, KLIA to IGARI (16:42-17:20 UTC)', evidence='observed', kind='adsb',
                         source='Flightradar24 ADS-B via sladen compilation (data/raw/adsb/sladen_all-combined.csv)'))
    la = a.iloc[-1]
    feats.append(feature({'type': 'Point', 'coordinates': [round(float(la.lon), 5), round(float(la.lat), 5)]},
                         name='Last ADS-B position', evidence='observed', kind='adsb_point',
                         time_utc=str(pd.to_datetime(la.time, unit='s')), source='FR24 via sladen'))
    for name, lon, lat, t, src in RADAR_POINTS:
        feats.append(feature({'type': 'Point', 'coordinates': [lon, lat]}, name=name, evidence='observed',
                             kind='radar_point', time_utc=t, source=src))
    feats.append(feature({'type': 'Point', 'coordinates': [101.7099, 2.7456]}, name='KLIA (departure 16:42 UTC)',
                         evidence='observed', kind='airport', source='Factual Information 2015'))
    feats.append(feature({'type': 'LineString', 'coordinates': [[103.5833, 6.9333], [98.94, 5.68], [96.5, 6.5]]},
                         name='Military radar track 17:21-18:22, straight lines between published points (exact path not public)',
                         evidence='inferred', kind='radar_track',
                         source='Factual Information 2015 Fig 1.1B; Ashton et al. 2015; data/raw/radar/published_radar_fixes.csv'))
    return fc(feats)


RADAR_POINTS = [
    ('IGARI (last SSR ~17:21:13, ~3.2 NM after IGARI)', 103.5833, 6.9333, '2014-03-07T17:21:13Z',
     'Factual Information 2015 s1.1.3; waypoint 06 56 N 103 35 E'),
    ('Pulau Perak (military PSR, 18:02:59)', 98.94, 5.68, '2014-03-07T18:02:59Z',
     'Factual Information 2015 s1.1.3(a); island location, not a tabulated fix'),
    ('Last military radar ~10 NM beyond MEKAR (18:22:12)', 96.5, 6.5, '2014-03-07T18:22:12Z',
     'Ashton et al. 2015 J. Navigation s6.1 (06 30 N 096 30 E, whole arc-minutes)'),
]
NM = 1852.0


@functools.lru_cache(maxsize=1)
def radar_regions() -> dict:
    regs = [
        (6.9333, 103.5833, 4.2 * NM, 'IGARI / last SSR 17:21:13', '~3.2 NM after IGARI (direction not published) + 1 NM; radius is a display choice from the caption'),
        (5.68, 98.94, 5.0 * NM, 'Pulau Perak 18:02:59', 'ASSUMED display radius 5 NM: only "over Pulau Perak" is published; radar fix values are not public'),
        (6.5, 96.5, 2.0 * NM, 'Last radar 18:22:12', '+-1-2 NM stated (position given to whole arc-minutes, Ashton et al. 2015); radius 2 NM'),
    ]
    return fc([feature(circle(la, lo, r), name=f'{n}: uncertainty region (r = {r / NM:.1f} NM)', evidence='inferred',
                       radius_m=round(r), basis=b, source='data/raw/radar/published_radar_fixes.csv')
               for la, lo, r, n, b in regs])


# ------------------------------------------------------------------------------------------------ VIIRS
VIIRS_PIXEL = (94.1292, 5.3686)          # as imaged (Ulich & Bodin 2026 via mh370map.com), E05
VIIRS_38K = (94.2124, 5.3539)            # parallax-corrected for 38,000 ft (E05)
VIIRS_SIGMA_M = math.hypot(750.0, 400.0)  # pixel footprint (+) geolocation (ADR-10)


@functools.lru_cache(maxsize=1)
def viirs() -> dict:
    dlon = (VIIRS_38K[0] - VIIRS_PIXEL[0]) / 38000.0
    dlat = (VIIRS_38K[1] - VIIRS_PIXEL[1]) / 38000.0
    at = lambda ft: (round(VIIRS_PIXEL[0] + dlon * ft, 5), round(VIIRS_PIXEL[1] + dlat * ft, 5))  # noqa: E731
    src = 'Ulich & Bodin 2026 via mh370map.com; parallax per experiments/E05_viirs_pixel_consistency'
    feats = [
        feature({'type': 'Point', 'coordinates': list(VIIRS_PIXEL)}, name='VIIRS DNB candidate light, as imaged (18:55:37 UTC)',
                evidence='observed', kind='pixel', status='candidate: unverified identification with MH370', source=src),
        feature({'type': 'LineString', 'coordinates': [list(at(0)), list(at(45000))]},
                name='Line-of-sight parallax: aircraft position vs altitude 0-45,000 ft', evidence='inferred', kind='parallax',
                note='Linear in altitude from the E05 38,000 ft correction (view zenith 37.4 deg); engine model: ADR-10', source=src),
        feature(buffer_segment(at(25000), at(45000), 2 * VIIRS_SIGMA_M),
                name='Altitude-corrected observation region, FL250-FL450, +-2 sigma (1.7 km)', evidence='inferred',
                kind='region', sigma_m=round(VIIRS_SIGMA_M), source=src),
    ]
    for ft in (0, 10000, 20000, 30000, 38000, 45000):
        feats.append(feature({'type': 'Point', 'coordinates': list(at(ft))}, name=f'Parallax-corrected position at {ft:,} ft',
                             evidence='inferred', kind='alt_tick', alt_ft=ft, source=src))
    return fc(feats)


# ------------------------------------------------------------------------------------------------ coverage
COV = 'data/raw/search_coverage/'


def _load(fn):
    return json.load(open(P(COV + fn)))['features']


def _tag(f, **p):
    f = {'type': 'Feature', 'geometry': f['geometry'], 'properties': {**f.get('properties', {}), **p}}
    return f


@functools.lru_cache(maxsize=1)
def coverage() -> dict:
    """Seabed search coverage, every feature tagged with prov_class (ADR-9):
    confirmed | traced_derived | nominal | estimated | known_gap."""
    feats = []
    for f in _overview():
        if f['properties'].get('category') == 'searched_area' and f['geometry']['type'] == 'MultiPolygon':
            feats.append(_tag(f, prov_class='confirmed', evidence='observed', search='ATSB-led 2014-17 (Phase 2)',
                              name='2014-17 sonar/bathymetry coverage (AusSeabed L3 grids, E08 mask)'))
    for f in _load('oi-2018-coverage-traced.geojson'):
        k = f['properties'].get('kind')
        if k == 'covered':
            feats.append(_tag(f, prov_class='traced_derived', evidence='inferred', search='Ocean Infinity 2018',
                              name=f['properties'].get('what')))
        else:
            feats.append(_tag(f, prov_class='known_gap', evidence='inferred', search='Ocean Infinity 2018',
                              name=f['properties'].get('what')))
    for f in _load('bluefin-21-2014.geojson'):
        feats.append(_tag(f, prov_class='nominal', evidence='inferred', search='Bluefin-21 2014 (ATSB-published area)',
                          name='Bluefin-21 2014 search area', source='ATSB-published area; geojson from gmkf7vfyfb-web (grade B/C)'))
    for f in _load('oi-2018-sites.geojson'):
        feats.append(_tag(f, prov_class='nominal', evidence='inferred', search='Ocean Infinity 2018', name=f['properties'].get('what')))
    for f in _load('caption_oi-2018-outline.geojson'):
        feats.append(_tag(f, prov_class='nominal', evidence='inferred', search='Ocean Infinity 2018'))
    for fn, s in (('oi-2025-ship.geojson', 'Ocean Infinity 2025-26'), ('oi-2026-ship.geojson', 'Ocean Infinity 2026-27')):
        for f in _load(fn):
            if f['properties'].get('kind') == 'ship-footprint':
                feats.append(_tag(f, prov_class='estimated', evidence='speculative', search=s, name=f['properties'].get('what')))
    return fc(feats)


def coverage_class(cls: str) -> dict:
    return fc([f for f in coverage()['features'] if f['properties']['prov_class'] == cls])


@functools.lru_cache(maxsize=1)
def search_current() -> dict:
    feats = [_tag(f, evidence='inferred', name=f['properties'].get('what')) for f in _load('oi-2025-zone.geojson')]
    feats += [_tag(f, evidence='speculative', name=f['properties'].get('what'))
              for f in _load('oi-2026-ship.geojson') if f['properties'].get('kind') == 'ship-footprint']
    return fc(feats)


@functools.lru_cache(maxsize=1)
def search_gaps(min_km2: float = 20.0) -> dict:
    """Geometric gaps: holes inside the union of confirmed + traced coverage, plus the known Site-4 north gap.
    This is geometry only (not a probability-of-detection statement). Engine-computed gaps (convolved coverage,
    ADR-9) replace this layer per experiment when the runtime provides them."""
    from shapely.geometry import shape, mapping, Polygon
    from shapely.ops import unary_union
    cov = [shape(f['geometry']).buffer(0) for f in coverage()['features']
           if f['properties']['prov_class'] in ('confirmed', 'traced_derived')]
    feats = []
    if cov:
        u = unary_union(cov)
        geoms = getattr(u, 'geoms', [u])
        for g in geoms:
            for ring in g.interiors:
                h = Polygon(ring)
                km2 = h.area * 111.2 ** 2 * math.cos(math.radians(h.centroid.y))
                if km2 >= min_km2:
                    feats.append(feature(mapping(h), name=f'Hole in mapped coverage (~{km2:,.0f} km2)', evidence='inferred',
                                         area_km2=round(km2), gap_kind='hole_in_union',
                                         source='derived: interior rings of union(confirmed, traced) coverage layers'))
    for f in coverage_class('known_gap')['features']:
        feats.append(_tag(f, gap_kind='reported_unmapped'))
    return json.loads(json.dumps(fc(feats)))


# ------------------------------------------------------------------------------------------------ debris
@functools.lru_cache(maxsize=1)
def debris() -> dict:
    feats = []
    p = P('data/raw/docs/debris_finds_gmkf.csv')
    if not os.path.exists(p):
        return fc([])
    for r in csv.DictReader(open(p, newline='')):
        try:
            lat, lon = float(r['latitude_deg']), float(r['longitude_deg'])
        except (TypeError, ValueError):
            continue
        cls = (r.get('official_classification') or '').strip() or 'unclassified'
        feats.append(feature({'type': 'Point', 'coordinates': [lon, lat]}, name=r['description'], evidence='observed',
                             official_classification=cls, official_reference=r.get('official_reference', ''),
                             found=r['discovery_start'] or 'date not given in source', location=f"{r['location']}, {r['country']}",
                             confirmed=cls in ('confirmed', 'almost certain', 'highly likely'),
                             source='data/raw/docs/debris_finds_gmkf.csv (registry D040: secondary compilation, '
                                    'https://raw.githubusercontent.com/gmkf7vfyfb-web/MH370-Revisited/HEAD/data/debris_finds.csv; '
                                    'cites Malaysia/ATSB item numbers)'))
    return fc(feats)


# ------------------------------------------------------------------------------------------------ project paths
@functools.lru_cache(maxsize=1)
def project_paths() -> dict:
    """Pre-engine model paths from deliverables/mh370_overview.geojson (E02 ensemble median, E05 VIIRS route)."""
    feats = []
    for f in _overview():
        p = f['properties']
        if p.get('category') != 'model_path':
            continue
        st = str(p.get('status', ''))
        ev = 'speculative' if ('speculative' in st or 'conditional' in st) else 'modelled'
        feats.append(_tag(f, evidence=ev, origin='pre-engine experiment (not an engine result)'))
    return fc(feats)


# ------------------------------------------------------------------------------------------------ catalogue
def _st(kind, color, **kw):
    return {'kind': kind, 'color': color, **kw}


LAYERS = {
    # id: (title, group, evidence, builder, default visible, style)
    'flight_track': ('Documented flight track (ADS-B + radar points)', 'Evidence', 'observed', flight_track, True,
                     _st('line+circle', '#1d1d1d', width=2.2)),
    'radar_regions': ('Radar position uncertainty', 'Evidence', 'inferred', radar_regions, True, _st('fill', '#b5651d', opacity=0.25)),
    'bto_arcs': ('BTO arcs (all handshakes) + 2 sigma bands', 'Evidence', 'observed', bto_arcs, True, _st('arcs', '#2b6cb0', width=1.4)),
    'viirs': ('VIIRS DNB pixel + altitude-corrected region', 'Evidence', 'observed', viirs, True, _st('viirs', '#d69e00')),
    'debris': ('Debris recovery locations', 'Evidence', 'observed', debris, False, _st('debris', '#6b46c1', radius=4)),
    'cov_confirmed': ('Sonar coverage: confirmed (2014-17 AusSeabed)', 'Search coverage', 'observed',
                      lambda: coverage_class('confirmed'), True, _st('fill', '#2f855a', opacity=0.45)),
    'cov_traced': ('Sonar coverage: traced-derived (OI 2018)', 'Search coverage', 'inferred',
                   lambda: coverage_class('traced_derived'), True, _st('fill', '#38a169', opacity=0.35, pattern='hatch')),
    'cov_nominal': ('Search areas: nominal boundaries', 'Search coverage', 'inferred',
                    lambda: coverage_class('nominal'), False, _st('outline', '#276749', dash=[3, 2])),
    'cov_estimated': ('Coverage: estimated (OI 2025-27 ship AIS)', 'Search coverage', 'speculative',
                      lambda: coverage_class('estimated'), True, _st('fill', '#81e6d9', opacity=0.35, dash=[1, 1.5])),
    'search_gaps': ('Search gaps (geometric)', 'Search coverage', 'inferred', search_gaps, False, _st('fill', '#e53e3e', opacity=0.35)),
    'search_current': ('Current search region (OI 2025-27)', 'Search coverage', 'inferred', search_current, True,
                       _st('outline', '#c05621', dash=[4, 2], width=1.8)),
    'project_paths': ('Pre-engine experiment paths (E02, E05)', 'Models', 'modelled', project_paths, False,
                      _st('line', '#805ad5', width=1.6, dash=[2, 2])),
}


LEGENDS = {
    'radar_regions': 'disc around published point (radius in popup)',
    'cov_confirmed': 'AusSeabed L3 sonar/bathymetry grids',
    'cov_traced': 'traced from MOT weekly maps (1-2 km edges)',
    'cov_nominal': 'site boxes / outlines, not swaths',
    'cov_estimated': 'ship loiter footprint from AIS',
    'search_gaps': 'holes in mapped coverage; reported-unmapped',
    'search_current': 'OI 2025-27 zone; latest ship footprint',
    'project_paths': 'E02 median (modelled), E05 VIIRS route (speculative)',
}


def catalogue() -> list[dict]:
    return [dict(id=k, title=v[0], group=v[1], evidence=v[2], visible=v[4], style=v[5], scope='static',
                 legend=LEGENDS.get(k, ''), url=f'/api/layers/{k}') for k, v in LAYERS.items()]


def build(layer_id: str, **kw) -> dict:
    if layer_id not in LAYERS:
        raise KeyError(layer_id)
    if layer_id == 'bto_arcs' and kw.get('alt_ft') is not None:
        return bto_arcs(float(kw['alt_ft']))
    return LAYERS[layer_id][3]()
