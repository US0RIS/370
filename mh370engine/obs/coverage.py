"""Seabed-search coverage observation model ('coverage'), ADR-9.

Layers (rasterised on one 0.01 deg grid, lat -45..-18, lon 78..110, as experiments/E10_search_posterior):
  key    file / source                                          class            POD default
  p2     E08 mask (AusSeabed L3 5 m mosaics of the 2014-17       confirmed_sonar  0.925 (range 0.90-0.95)
         Phase-2 search, 0.005 deg)
  bf14   bluefin-21-2014.geojson (ATSB-published area)          nominal_boundary 0.90
  oi18   oi-2018-coverage-traced.geojson kind=covered           traced_derived   0.80 (lilani-dk PROVENANCE)
  oi18u  same file, kind=reported-unmapped (Site 4 north)       known_gap        0.0 (not searched by 27 May;
                                                                                  reported later, not mapped)
  oi18c  caption_oi-2018-outline.geojson (outer envelope)       estimated        0.80 (duplicate of oi18: off)
  oi25   oi-2025-ship.geojson kind=ship-footprint (AIS-derived)  estimated        0.5
  oi26   oi-2026-ship.geojson kind=ship-footprint (AIS-derived)  low_pod          0.5
PODs: p2 from the ATSB 'very high/high' detection ratings (Operational Search 2017) -> 0.90-0.95, assumption 0.925;
the others are assumptions documented in docs/engine/CONSTRAINTS.md. They are NOT measured.

Processing per layer:
  1. raster at native resolution (E08 mask 0.005 deg; polygons rasterised at 0.005 deg),
  2. morphological closing of gaps narrower than `min_gap_m` (default 200 m; with 0.005 deg cells (~0.45 km) this
     closes only isolated single-cell holes: holes with all 8 neighbours covered are filled),
  3. block mean to 0.01 deg -> covered fraction C in [0, 1],
  4. convolution with the impact->seabed offset kernel: Gaussian with sigma = sqrt(offset_sigma^2 + r_field^2),
     defaults offset_sigma 2 km, field radius 0.3 km (0.1-0.5 km), anisotropic in lon (cos(lat), per 1-deg band).
The convolved field is cached (data/cache/coverage_engine_<hash>.npz).

Likelihood for the impact point x (StateHistory at t_impact, else the last state; diag['impacted'] says which):
  probabilistic: logL = log(1 - POD * C_conv(x))          strict: logL = log(1 - C_conv(x)) (POD = 1)
  HARD: accept if POD * C_conv(x) <= hard_threshold (default 0.5); z = POD*C/threshold * tol_sigma outside the
  excluded region and z = tol_sigma + 0.1 + d_edge/edge_km inside it (d_edge = km to the nearest non-excluded cell,
  meta['edge_km'] default 1 km per unit of z), so the feasibility search sees a slope toward the edge instead of a
  plateau. The accepted set is unchanged. diag['edge_km'] holds d_edge (0 outside).
  Outside the grid: C = 0 (not searched).
Layers are independent observations (group 'coverage'); the product over layers is P(miss).
"""
from __future__ import annotations
import hashlib, json, os
import numpy as np

from ..api import Observation, StateHistory
from .common import finish, mode_of, n_of, off_result, OFF

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
RAW = os.path.join(ROOT, 'data/raw/search_coverage')
E08_MASK = os.path.join(ROOT, 'experiments/E08_search_coverage/coverage_mask_0p005.npz')
G = 0.01; LAT0, LAT1, LON0, LON1 = -45.0, -18.0, 78.0, 110.0
LAYERS = {
    'p2': dict(src='e08', cls='confirmed_sonar', pod=0.925, pod_range=(0.90, 0.95)),
    'bf14': dict(src='bluefin-21-2014.geojson', filt=None, cls='nominal_boundary', pod=0.90),
    'oi18': dict(src='oi-2018-coverage-traced.geojson', filt=('kind', 'covered'), cls='traced_derived', pod=0.80),
    'oi18u': dict(src='oi-2018-coverage-traced.geojson', filt=('kind', 'reported-unmapped'), cls='known_gap', pod=0.0),
    'oi18c': dict(src='caption_oi-2018-outline.geojson', filt=None, cls='estimated', pod=0.80),
    'oi25': dict(src='oi-2025-ship.geojson', filt=('kind', 'ship-footprint'), cls='estimated', pod=0.5),
    'oi26': dict(src='oi-2026-ship.geojson', filt=('kind', 'ship-footprint'), cls='low_pod', pod=0.5),
}


def _native(key, g2=0.005):
    """Native-resolution (0.005 deg) uint8 raster of a layer, rows north->south."""
    shp = (int(round((LAT1 - LAT0) / g2)), int(round((LON1 - LON0) / g2)))
    spec = LAYERS[key]
    if spec['src'] == 'e08':
        cv = np.load(E08_MASK)
        m, la, lo = cv['mask'], cv['lat'], cv['lon']
        out = np.zeros(shp, np.uint8)
        iy = np.floor((LAT1 - la) / g2).astype(int); ix = np.floor((lo - LON0) / g2).astype(int)
        oky = (iy >= 0) & (iy < shp[0]); okx = (ix >= 0) & (ix < shp[1])
        sub = m[np.ix_(oky, okx)] > 0
        YY, XX = np.meshgrid(iy[oky], ix[okx], indexing='ij')
        out[YY[sub], XX[sub]] = 1
        return out
    import rasterio.features as rf
    from affine import Affine
    tr = Affine(g2, 0, LON0, 0, -g2, LAT1)
    d = json.load(open(os.path.join(RAW, spec['src'])))
    f = spec.get('filt')
    geoms = [x['geometry'] for x in d['features'] if x['geometry']['type'] in ('Polygon', 'MultiPolygon')
             and (f is None or x['properties'].get(f[0]) == f[1])]
    if not geoms:
        return np.zeros(shp, np.uint8)
    return rf.rasterize([(gg, 1) for gg in geoms], out_shape=shp, transform=tr, dtype='uint8', all_touched=False)


def _close(mask, min_gap_m, cell_m=450.0):
    from scipy import ndimage as ndi
    m = mask.astype(bool)
    r = int(np.floor(min_gap_m / cell_m / 2.0))
    if r >= 1:
        st = ndi.generate_binary_structure(2, 1)
        m = ndi.binary_closing(m, structure=st, iterations=r)
    # isolated single-cell holes (all 8 neighbours covered)
    nb = ndi.convolve(m.astype(np.uint8), np.ones((3, 3), np.uint8), mode='constant') - m
    m = m | (nb == 8)
    return m


def _convolve(frac, lat, sigma_km):
    from scipy import ndimage as ndi
    out = np.empty_like(frac)
    sy = sigma_km / (G * 111.195)
    # per 1-degree latitude band with its own lon scale (pad 3 sigma rows)
    band = int(round(1.0 / G)); pad = int(np.ceil(4 * sy)) + 1
    for i0 in range(0, frac.shape[0], band):
        i1 = min(i0 + band, frac.shape[0])
        a0, a1 = max(i0 - pad, 0), min(i1 + pad, frac.shape[0])
        c = np.cos(np.radians(lat[(i0 + i1) // 2]))
        sx = sigma_km / (G * 111.195 * c)
        blk = ndi.gaussian_filter(frac[a0:a1], sigma=(sy, sx), mode='constant', truncate=4.0)
        out[i0:i1] = blk[i0 - a0:i0 - a0 + (i1 - i0)]
    return out


class CoverageGrid:
    def __init__(self, fields, lat, lon, info):
        self.fields = fields; self.lat = lat; self.lon = lon; self.info = info

    @classmethod
    def build(cls, layers=None, min_gap_m=200.0, offset_sigma_km=2.0, field_radius_km=0.3, cache=True):
        layers = list(layers or LAYERS)
        key = json.dumps([sorted(layers), min_gap_m, offset_sigma_km, field_radius_km, 1], sort_keys=True)
        h = hashlib.sha1(key.encode()).hexdigest()[:10]
        path = os.path.join(ROOT, 'data/cache', f'coverage_engine_{h}.npz')
        lat = np.arange(LAT1, LAT0, -G) - G / 2; lon = np.arange(LON0, LON1, G) + G / 2
        if cache and os.path.exists(path):
            z = np.load(path)
            return cls({k: z[k] for k in layers}, lat, lon, json.loads(str(z['info'])))
        sig = float(np.hypot(offset_sigma_km, field_radius_km))
        fields = {}
        for k in layers:
            nat = _close(_native(k), min_gap_m)
            frac = nat.reshape(nat.shape[0] // 2, 2, nat.shape[1] // 2, 2).mean((1, 3)).astype(np.float32)
            fields[k] = np.clip(_convolve(frac, lat, sig), 0, 1).astype(np.float32) if sig > 0 else frac
        info = dict(layers=layers, min_gap_m=min_gap_m, offset_sigma_km=offset_sigma_km,
                    field_radius_km=field_radius_km, kernel_sigma_km=sig, grid=[LAT0, LAT1, LON0, LON1, G])
        if cache:
            os.makedirs(os.path.dirname(path), exist_ok=True)
            np.savez_compressed(path + '.tmp.npz', info=json.dumps(info), **fields)
            os.replace(path + '.tmp.npz', path)
        return cls(fields, lat, lon, info)

    def value(self, key, lat, lon):
        f = self.fields[key]
        lat = np.asarray(lat, float); lon = np.asarray(lon, float)
        iy = np.floor((LAT1 - lat) / G).astype(np.int64); ix = np.floor((lon - LON0) / G).astype(np.int64)
        ok = np.isfinite(lat) & np.isfinite(lon) & (iy >= 0) & (iy < f.shape[0]) & (ix >= 0) & (ix < f.shape[1])
        out = np.zeros(lat.shape, np.float32)
        out[ok] = f[iy[ok], ix[ok]]
        return out


_GRIDS = {}


def get_grid(**kw) -> CoverageGrid:
    k = json.dumps(kw, sort_keys=True)
    if k not in _GRIDS:
        _GRIDS[k] = CoverageGrid.build(**kw)
    return _GRIDS[k]


def impact_point(hist: StateHistory):
    """(lat, lon, impacted) of the end point: state at t_impact if any, else the last grid state."""
    n = n_of(hist)
    lat = np.asarray(hist.lat)[-1].copy(); lon = np.asarray(hist.lon)[-1].copy()
    timp = getattr(hist, 't_impact', None)
    imp = np.zeros(n, bool) if timp is None else np.isfinite(np.asarray(timp, float))
    if timp is not None and np.any(imp):
        t = np.asarray(hist.t, float)
        ti = np.asarray(timp, float)
        # the propagator freezes the state after impact, so the last row is the impact point when t[-1] >= t_impact
        late = imp & (ti > t[-1])
        imp = imp & ~late
    return lat, lon, imp


_EDGE = {}


def edge_distance_km(grid: CoverageGrid, key, pod, thr, lat, lon):
    """km from (lat, lon) to the nearest grid cell where the layer does not exclude (POD*C_conv <= thr): exact
    Euclidean distance transform on the 0.01 deg grid, with the lon spacing at the mean latitude of the excluded
    cells (adequate for distances of tens of km; the search layers span ~-40..-25 deg). Moved from E21 e21lib."""
    from scipy import ndimage as ndi
    k = (id(grid), key, round(float(pod), 6), round(float(thr), 6))
    if k not in _EDGE:
        excl = (pod * grid.fields[key]) > thr
        lat0 = float(np.mean(grid.lat[np.any(excl, axis=1)])) if excl.any() else -35.0
        _EDGE[k] = ndi.distance_transform_edt(excl, sampling=(G * 111.195, G * 111.195 * np.cos(np.radians(lat0)))).astype(np.float32)
    d = _EDGE[k]
    lat = np.asarray(lat, float); lon = np.asarray(lon, float)
    iy = np.floor((LAT1 - lat) / G).astype(np.int64); ix = np.floor((lon - LON0) / G).astype(np.int64)
    ok = np.isfinite(lat) & np.isfinite(lon) & (iy >= 0) & (iy < d.shape[0]) & (ix >= 0) & (ix < d.shape[1])
    out = np.zeros(lat.shape)
    out[ok] = d[iy[ok], ix[ok]]
    return out


class CoverageModel:
    name = 'coverage'

    def __init__(self, **grid_kw):
        self.grid_kw = grid_kw

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        m = obs.meta or {}
        key = obs.value['layer'] if isinstance(obs.value, dict) else str(obs.value)
        kw = dict(self.grid_kw)
        for k in ('min_gap_m', 'offset_sigma_km', 'field_radius_km'):
            if k in m:
                kw[k] = m[k]
        grid = get_grid(layers=[key], **kw)
        lat, lon, imp = impact_point(hist)
        C = grid.value(key, lat, lon).astype(float)
        strict = m.get('coverage_mode', 'probabilistic') == 'strict' or bool(m.get('strict', False))
        pod = 1.0 if strict else float(m.get('pod', LAYERS[key]['pod']))
        pc = pod * C
        ll = np.log(np.maximum(1.0 - pc, 1e-12))
        thr = float(m.get('hard_threshold', 0.5))
        z = pc / thr * obs.tol_sigma          # HARD accepts z <= tol_sigma  <=>  POD*C <= threshold
        excl = pc > thr
        dkm = np.zeros(n)
        if np.any(excl):
            dkm[excl] = edge_distance_km(grid, key, pod, thr, lat[excl], lon[excl])
            z = np.where(excl, np.maximum(z, obs.tol_sigma + 0.1 + dkm / float(m.get('edge_km', 1.0))), z)
        return finish(obs, ll, z, {'residual': pc, 'predicted': C, 'impacted': imp, 'lat': lat, 'lon': lon, 'edge_km': dkm})


    def coverage_gaps_geojson(self, obs: Observation, threshold: float = 0.5, max_features: int = 5000):
        """ADR-9 UI layer: cells inside the layer's raw footprint (covered fraction > 0 before convolution is not kept,
        so we use the convolved field) where POD * C_conv < threshold although C_conv > 0.05, i.e. the edges and holes
        that the convolution leaves only weakly covered. Returned as a FeatureCollection of 0.01-deg cell polygons
        (coarsened to 0.05 deg blocks to keep the layer small)."""
        m = obs.meta or {}
        key = obs.value['layer'] if isinstance(obs.value, dict) else str(obs.value)
        kw = dict(self.grid_kw)
        for k in ('min_gap_m', 'offset_sigma_km', 'field_radius_km'):
            if k in m:
                kw[k] = m[k]
        grid = get_grid(layers=[key], **kw)
        f = grid.fields[key]
        pod = float(m.get('pod', LAYERS[key]['pod']))
        if pod <= 0:
            return {'type': 'FeatureCollection', 'features': [], 'properties': {'layer': key, 'note': 'POD 0'}}
        b = 5
        ny, nx = (f.shape[0] // b) * b, (f.shape[1] // b) * b
        blk = f[:ny, :nx].reshape(ny // b, b, nx // b, b)
        mx = blk.max((1, 3)); mn = blk.min((1, 3))
        sel = np.argwhere((mx > 0.5) & (pod * mn < threshold) & (mn > 0.05))
        feats = []
        for iy, ix in sel[:max_features]:
            la1 = LAT1 - iy * b * G; la0 = la1 - b * G; lo0 = LON0 + ix * b * G; lo1 = lo0 + b * G
            feats.append({'type': 'Feature', 'properties': {'layer': key, 'min_cov': round(float(mn[iy, ix]), 3),
                                                            'max_cov': round(float(mx[iy, ix]), 3)},
                          'geometry': {'type': 'Polygon', 'coordinates': [[[lo0, la0], [lo1, la0], [lo1, la1], [lo0, la1], [lo0, la0]]]}})
        return {'type': 'FeatureCollection', 'features': feats,
                'properties': {'layer': key, 'pod': pod, 'threshold': threshold, 'truncated': len(sel) > max_features,
                               'kernel_sigma_km': grid.info.get('kernel_sigma_km')}}

    gaps_geojson = coverage_gaps_geojson


class DebrisModel:
    """Placeholder for debris drift likelihoods. NOT MODELLED: no drift probabilities are computed or invented.
    Any mode other than OFF raises NotImplementedError (the registry sets debris observations to 'off')."""
    name = 'debris_drift'

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        if mode_of(obs) != OFF:
            raise NotImplementedError(f'{obs.id}: debris drift likelihood is not implemented (no validated drift model '
                                      'in this engine); set its mode to off')
        return off_result(n_of(hist))
