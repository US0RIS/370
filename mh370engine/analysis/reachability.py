"""Analytic (conservative) reachability bounds (ADR-11 'proved_infeasible' level).

Assumption stated with every result: ground speed never exceeds `vmax` (m/s). Default 330 m/s = an upper bound on
TAS at Mmo 0.89 in the cruise band (~265 m/s ISA FL350) plus a 65 m/s tailwind allowance; configurable.

Observations are turned into position *shapes* only when their geometry is explicit:
  * obs.geo = {'type': 'point', 'lat', 'lon', 'radius_km'}  or a position-kind observation whose value has lat/lon
    (radius = tol_sigma * sigma (sigma in metres per api.py) + obs.meta['reach_margin_km'] (default 0; 15 km for
    'viirs_light', a conservative parallax/geolocation allowance));
  * obs.geo = {'type': 'ring', 'center': [lat, lon], 'radius_km', 'halfwidth_km'}  (e.g. a BTO arc at the stated
    tolerance, centre = sub-satellite point at that time, as supplied by the evidence registry).
Other observations are ignored here (they can only make the problem harder, so ignoring them keeps the bound
conservative).

Reachable-set propagation over a time-ordered list of shapes uses sampled outer approximations: every shape is
sampled so that each of its points lies within delta of a sample; a sample on shape k is kept if some kept sample on
shape k-1 is within vmax * dt + delta_{k-1} + delta_k. By induction every truly reachable point has a kept sample
within delta_k, so an empty kept set is a proof of infeasibility (given vmax and the shapes).
"""
from __future__ import annotations
import math
import numpy as np

R_KM = 6371.0


def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def dest_km(lat, lon, brg, d_km):
    la, lo, b, d = np.radians(lat), np.radians(lon), np.radians(brg), np.asarray(d_km) / R_KM
    la2 = np.arcsin(np.sin(la) * np.cos(d) + np.cos(la) * np.sin(d) * np.cos(b))
    lo2 = lo + np.arctan2(np.sin(b) * np.sin(d) * np.cos(la), np.cos(d) - np.sin(la) * np.sin(la2))
    return np.degrees(la2), (np.degrees(lo2) + 540) % 360 - 180


def _latlon(v):
    if isinstance(v, dict) and 'lat' in v and 'lon' in v: return float(v['lat']), float(v['lon'])
    if isinstance(v, (list, tuple)) and len(v) == 2 and all(isinstance(x, (int, float)) for x in v): return float(v[0]), float(v[1])
    return None


POSITION_KINDS = ('radar_position', 'position', 'viirs_light')


def shape_of(obs, margin_km_viirs=15.0):
    g = obs.geo if isinstance(obs.geo, dict) else None
    if g and g.get('type') == 'ring':
        return {'type': 'ring', 'center': tuple(map(float, g['center'])), 'radius_km': float(g['radius_km']),
                'halfwidth_km': float(g.get('halfwidth_km', 0.0)), 'id': obs.id}
    if g and g.get('type') == 'point' and 'radius_km' in g:
        return {'type': 'point', 'lat': float(g['lat']), 'lon': float(g['lon']), 'radius_km': float(g['radius_km']), 'id': obs.id}
    if obs.kind in POSITION_KINDS or (g and g.get('type') == 'point'):
        ll = _latlon(g) if g else None
        ll = ll or _latlon(obs.value)
        if ll is None: return None
        try: sig_km = float(obs.sigma) / 1000.0
        except (TypeError, ValueError): return None
        margin = float(obs.meta.get('reach_margin_km', margin_km_viirs if obs.kind == 'viirs_light' else 0.0)) if obs.meta else (
            margin_km_viirs if obs.kind == 'viirs_light' else 0.0)
        return {'type': 'point', 'lat': ll[0], 'lon': ll[1], 'radius_km': obs.tol_sigma * sig_km + margin, 'id': obs.id}
    return None


def sample_shape(s, spacing_km=5.0):
    """Returns (lat (M,), lon (M,), delta_km) such that every point of the shape is within delta of a sample."""
    if s['type'] == 'point':
        r = s['radius_km']
        if r <= spacing_km:
            return np.array([s['lat']]), np.array([s['lon']]), r
        rr = np.arange(0.0, r + 1e-9, spacing_km); lat, lon = [s['lat']], [s['lon']]
        for x in rr[1:]:
            nb = max(6, int(math.ceil(2 * math.pi * x / spacing_km)))
            la, lo = dest_km(s['lat'], s['lon'], np.linspace(0, 360, nb, endpoint=False), x)
            lat += list(la); lon += list(lo)
        return np.array(lat), np.array(lon), spacing_km * math.sqrt(2)
    R, hw = s['radius_km'], s['halfwidth_km']
    radii = np.arange(R - hw, R + hw + 1e-9, spacing_km) if hw > spacing_km / 2 else np.array([R])
    nb = max(36, int(math.ceil(2 * math.pi * (R + hw) / spacing_km)))
    brg = np.linspace(0, 360, nb, endpoint=False)
    la, lo = dest_km(s['center'][0], s['center'][1], brg[None, :], radii[:, None])
    dr = spacing_km / 2 if len(radii) > 1 else hw
    da = math.pi * (R + hw) / nb
    out = (la.ravel(), lo.ravel(), math.hypot(dr, da))
    return out


def min_shape_distance_km(a, b):
    """Conservative lower bound of the distance between two shapes."""
    if a['type'] == 'point' and b['type'] == 'point':
        return max(0.0, float(gc_km(a['lat'], a['lon'], b['lat'], b['lon'])) - a['radius_km'] - b['radius_km'])
    if a['type'] == 'ring' and b['type'] == 'ring':
        dc = float(gc_km(*a['center'], *b['center']))
        # distance between annuli with centres dc apart: >= |Ra - Rb| - dc - hwa - hwb (triangle inequality)
        return max(0.0, abs(a['radius_km'] - b['radius_km']) - dc - a['halfwidth_km'] - b['halfwidth_km'])
    p, r = (a, b) if a['type'] == 'point' else (b, a)
    dc = float(gc_km(p['lat'], p['lon'], *r['center']))
    return max(0.0, abs(dc - r['radius_km']) - r['halfwidth_km'] - p['radius_km'])


def check(observations, vmax=330.0, spacing_km=5.0, max_samples=20000):
    """Pairwise and chained reachability over all observations with explicit geometry.
    Returns dict(feasible: bool|None, proved_infeasible: bool, violations: [...], bands: {...}, assumption)."""
    items = []
    for o in observations:
        if o.t is None: continue
        s = shape_of(o)
        if s is not None: items.append((float(o.t), s))
    items.sort(key=lambda x: x[0])
    res = {'assumption': f'ground speed <= {vmax} m/s; shapes from explicit observation geometry only',
           'vmax_mps': vmax, 'n_shapes': len(items), 'violations': [], 'bands': {}, 'proved_infeasible': False}
    if len(items) < 2: return res
    # pairwise (all pairs, not only consecutive: a bound between any two times must hold)
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            (ti, a), (tj, b) = items[i], items[j]
            dmin = min_shape_distance_km(a, b); reach = vmax * (tj - ti) / 1000.0
            if dmin > reach + 1e-9:
                res['violations'].append({'a': a['id'], 'b': b['id'], 'min_dist_km': dmin, 'max_reach_km': reach})
    if res['violations']:
        res['proved_infeasible'] = True; return res
    # chained outer approximation
    lat, lon, dl = sample_shape(items[0][1], spacing_km); tprev = items[0][0]
    res['bands'][items[0][1]['id']] = _band(items[0][1], lat, lon)
    for t, s in items[1:]:
        la, lo, dk = sample_shape(s, spacing_km)
        thr = vmax * (t - tprev) / 1000.0 + dl + dk
        keep = np.zeros(len(la), bool)
        for c in range(0, len(lat), 500):
            d = gc_km(lat[c:c + 500, None], lon[c:c + 500, None], la[None, :], lo[None, :])
            keep |= np.any(d <= thr, axis=0)
        if not keep.any():
            res['proved_infeasible'] = True
            res['violations'].append({'chain_empty_at': s['id'], 'max_reach_km': vmax * (t - tprev) / 1000.0})
            return res
        lat, lon, dl, tprev = la[keep], lo[keep], dk, t
        if len(lat) > max_samples:
            sel = np.linspace(0, len(lat) - 1, max_samples).astype(int); lat, lon = lat[sel], lon[sel]
            dl = dl + spacing_km   # thinning widens the guaranteed covering radius (kept conservative)
        res['bands'][s['id']] = _band(s, lat, lon)
    return res


def _band(s, lat, lon):
    if s['type'] != 'ring':
        return {'n': int(len(lat)), 'lat_range': [float(lat.min()), float(lat.max())], 'lon_range': [float(lon.min()), float(lon.max())]}
    return {'n': int(len(lat)), 'lat_range': [float(lat.min()), float(lat.max())], 'lon_range': [float(lon.min()), float(lon.max())],
            'note': 'outer approximation of the reachable part of the arc band'}
