"""TEST DOUBLES ONLY — never imported by production code paths.

A tiny spherical-earth kinematic propagator (no wind, ISA-free constant speed of sound) and Gaussian
position / ring observation models on SYNTHETIC data. They implement the api.py Propagator and ObservationModel
protocols so the solver/runtime can be tested before (and independently of) the real core modules in
mh370engine/traj and mh370engine/obs. Nothing here represents MH370 data or physics fidelity.
"""
from __future__ import annotations
import numpy as np
from mh370engine.api import StateHistory, ConstraintMode, Observation, TrajectoryParams

R_E = 6371000.0
A_SOUND = 295.0          # m/s, fixed (test double)
BURN = 1.9               # kg/s, fixed (test double)


def dest(lat, lon, brg, d):
    la, lo, b, dd = np.radians(lat), np.radians(lon), np.radians(brg), np.asarray(d) / R_E
    la2 = np.arcsin(np.sin(la) * np.cos(dd) + np.cos(la) * np.sin(dd) * np.cos(b))
    lo2 = lo + np.arctan2(np.sin(b) * np.sin(dd) * np.cos(la), np.cos(dd) - np.sin(la) * np.sin(la2))
    return np.degrees(la2), (np.degrees(lo2) + 540) % 360 - 180


def dist(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(np.asarray(lon2) - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_E * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def bearing(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(np.asarray(lon2) - lon1)
    return np.degrees(np.arctan2(np.sin(dl) * np.cos(p2), np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl))) % 360


class KinematicPropagator:
    """TEST DOUBLE. Constant TAS per speed mode, GS = TAS (no wind), bank-limited turns, linear climb."""
    supports_backward = True

    def __init__(self, substep: float = 20.0, fail_below_fuel: bool = True):
        self.substep = substep; self.fail_below_fuel = fail_below_fuel; self.calls = 0

    def propagate(self, params: TrajectoryParams, t_grid, tier: int = 1) -> StateHistory:
        self.calls += 1
        d = int(getattr(params, 'direction', 1))
        t_grid = np.asarray(t_grid, float)
        N = len(params.lat0); T = len(t_grid)
        L = len(params.legs)
        tend = np.stack([np.broadcast_to(np.asarray(l.t_end, float), (N,)) for l in params.legs])     # (L, N)
        get = lambda name: np.stack([np.broadcast_to(np.asarray(getattr(l, name), float), (N,)) for l in params.legs])
        lat_p, spd_m, spd_p, alt_t, vsr, bank = (get(k) for k in ('lat_param', 'speed_mode', 'speed_param', 'alt_target', 'vs', 'bank'))
        lat, lon, alt, trk = (params.lat0.astype(float).copy(), params.lon0.astype(float).copy(),
                              params.alt0.astype(float).copy(), params.trk0.astype(float).copy())
        fuel = params.fuel0.astype(float).copy(); mass = params.mass0.astype(float).copy()
        out = {k: np.zeros((T, N)) for k in ('lat', 'lon', 'alt', 'tas', 'gs', 'hdg', 'trk', 'vs', 'bank', 'mass', 'fuel')}
        legi = np.zeros((T, N), int); eng = np.full((T, N), 2)
        valid = np.ones(N, bool); why = np.array([''] * N, dtype=object)
        t = float(t_grid[0]); cols = np.arange(N)

        def active(tt):
            if d == 1: passed = tt >= tend
            else: passed = tt <= tend
            # first leg not yet passed
            idx = np.argmax(~passed, axis=0)
            return idx

        for k in range(T):
            tk = float(t_grid[k])
            while (tk - t) * d > 1e-9:
                h = min(self.substep, abs(tk - t)) * d
                j = active(t + 0.5 * h)
                sm = spd_m[j, cols]; sp = spd_p[j, cols]
                tas = np.where(sm == 0, sp * A_SOUND, np.where(sm == 1, sp * 1.6, 0.84 * A_SOUND * sp))
                target = lat_p[j, cols]
                dlt = (target - trk + 540) % 360 - 180
                rate = np.degrees(9.80665 * np.tan(np.radians(bank[j, cols])) / np.maximum(tas, 50))
                trk = (trk + np.clip(dlt, -rate * abs(h), rate * abs(h))) % 360
                lat, lon = dest(lat, lon, (trk + (0 if d == 1 else 180)) % 360, tas * abs(h))
                dz = np.clip(alt_t[j, cols] - alt, -vsr[j, cols] * abs(h), vsr[j, cols] * abs(h))
                alt = alt + dz      # test double: altitude relaxes toward the leg target in both directions
                fuel = fuel - BURN * h; mass = mass - BURN * h
                t += h
            j = active(t)
            sm = spd_m[j, cols]; sp = spd_p[j, cols]
            tas = np.where(sm == 0, sp * A_SOUND, np.where(sm == 1, sp * 1.6, 0.84 * A_SOUND * sp))
            for name, v in (('lat', lat), ('lon', lon), ('alt', alt), ('tas', tas), ('gs', tas), ('hdg', trk), ('trk', trk),
                            ('bank', bank[j, cols]), ('mass', mass), ('fuel', fuel)):
                out[name][k] = v
            legi[k] = j
        if self.fail_below_fuel:
            bad = np.any(out['fuel'] < 0, axis=0)
            valid &= ~bad; why[bad] = 'fuel exhausted'
        return StateHistory(t=t_grid, engines=eng, leg_index=legi, valid=valid, why=why,
                            t_exhaust=np.full(N, np.nan), **out)


def _mode(o):
    return o.mode if isinstance(o.mode, ConstraintMode) else ConstraintMode(o.mode)


class GaussianPositionModel:
    """TEST DOUBLE. obs.value = (lat, lon), obs.sigma = metres (isotropic). Residual = miss distance."""
    name = 'fake_position'

    def predicted_miss(self, hist, obs):
        s = hist.at(obs.t)
        return dist(s['lat'][0], s['lon'][0], obs.value[0], obs.value[1]), s

    def loglik(self, hist, obs, params):
        miss, s = self.predicted_miss(hist, obs)
        z = miss / obs.sigma
        diag = {'residual': miss, 'z': z, 'predicted': np.stack([s['lat'][0], s['lon'][0]], -1)}
        m = _mode(obs)
        if m == ConstraintMode.HARD: return np.where(z <= obs.tol_sigma, 0.0, -np.inf), diag
        if m in (ConstraintMode.DIAG, ConstraintMode.OFF): return np.zeros_like(z), diag
        return -0.5 * z ** 2 - np.log(2 * np.pi * obs.sigma ** 2), diag


class RingModel:
    """TEST DOUBLE ('BTO-like' arc). obs.value = {'center': (lat, lon), 'radius_m': R}; sigma metres on range."""
    name = 'fake_ring'

    def loglik(self, hist, obs, params):
        s = hist.at(obs.t)
        r = dist(s['lat'][0], s['lon'][0], *obs.value['center']) - obs.value['radius_m']
        z = r / obs.sigma
        diag = {'residual': r, 'z': z, 'predicted': r + obs.value['radius_m']}
        m = _mode(obs)
        if m == ConstraintMode.HARD: return np.where(np.abs(z) <= obs.tol_sigma, 0.0, -np.inf), diag
        if m in (ConstraintMode.DIAG, ConstraintMode.OFF): return np.zeros_like(z), diag
        return -0.5 * z ** 2 - 0.5 * np.log(2 * np.pi * obs.sigma ** 2), diag


class CircleExclusionModel:
    """TEST DOUBLE ('searched area'). Time-free: end point must be outside a circle (value: center, radius_m)."""
    name = 'fake_exclusion'

    def loglik(self, hist, obs, params):
        d = dist(hist.lat[-1], hist.lon[-1], *obs.value['center'])
        inside = d < obs.value['radius_m']
        diag = {'residual': np.maximum(obs.value['radius_m'] - d, 0.0), 'predicted': d,
                'z': np.maximum(obs.value['radius_m'] - d, 0.0) / obs.sigma}
        m = _mode(obs)
        if m == ConstraintMode.HARD: return np.where(inside, -np.inf, 0.0), diag
        if m in (ConstraintMode.DIAG, ConstraintMode.OFF): return np.zeros(len(d)), diag
        return np.where(inside, np.log(1 - obs.meta.get('pod', 0.9)), 0.0), diag


MODELS = {'fake_position': GaussianPositionModel(), 'fake_ring': RingModel(), 'fake_exclusion': CircleExclusionModel()}


def make_models():
    return dict(MODELS)


def make_propagator(**kw):
    return KinematicPropagator(**kw)


def pos_obs(oid, t, lat, lon, sigma, mode='prob', group=None, tol=3.0):
    return Observation(id=oid, kind='position', t=float(t), t_sigma=0.0, value=(float(lat), float(lon)), sigma=float(sigma),
                       model='fake_position', source='SYNTHETIC test double', confidence='speculative',
                       mode=ConstraintMode(mode), tol_sigma=tol, group=group or oid,
                       geo={'type': 'point', 'lat': float(lat), 'lon': float(lon)})


def ring_obs(oid, t, center, radius_m, sigma, mode='prob', group=None, tol=3.0):
    return Observation(id=oid, kind='ring', t=float(t), t_sigma=0.0, value={'center': tuple(center), 'radius_m': float(radius_m)},
                       sigma=float(sigma), model='fake_ring', source='SYNTHETIC test double', confidence='speculative',
                       mode=ConstraintMode(mode), tol_sigma=tol, group=group or oid,
                       geo={'type': 'ring', 'center': list(center), 'radius_km': radius_m / 1000.0, 'halfwidth_km': tol * sigma / 1000.0})


def observations_from_config(items: list[dict]) -> list[Observation]:
    """Build synthetic observations from an inline YAML list (test configs only)."""
    out = []
    for it in items:
        if it['kind'] == 'position':
            out.append(pos_obs(it['id'], it['t'], it['lat'], it['lon'], it['sigma'], it.get('mode', 'prob'), it.get('group')))
        elif it['kind'] == 'ring':
            out.append(ring_obs(it['id'], it['t'], it['center'], it['radius_m'], it['sigma'], it.get('mode', 'prob'), it.get('group')))
        elif it['kind'] == 'exclusion':
            out.append(Observation(id=it['id'], kind='coverage', t=None, t_sigma=0, value={'center': it['center'], 'radius_m': it['radius_m']},
                                   sigma=it.get('sigma', 1000.0), model='fake_exclusion', source='SYNTHETIC', confidence='speculative',
                                   mode=ConstraintMode(it.get('mode', 'hard')), group=it.get('group', it['id']), meta={'pod': it.get('pod', 0.9)}))
    return out
