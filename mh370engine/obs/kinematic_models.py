"""Position, log-on, fuel-exhaustion and physics-limit observation models.

RadarModel ('radar_position')
  value {'lat','lon'} (deg); sigma either a number (m, isotropic) or {'along_m','cross_m','axis_deg'} (an ellipse
  with sigma along the bearing axis_deg); obs.t_sigma (s) adds (gs * t_sigma)^2 along the aircraft track.
  logL = bivariate normal in local east/north km; z = Mahalanobis distance.

LogonModel ('logon')
  meta['type'] == 'eof_logon' (00:19:29): the SDU log-on request implies the SDU was powered by the APU after both
  engines flamed out. Constraint: t_logon - t_MEFE in [lo, hi] (default 100-240 s: APU start ~1 min + SDU
  boot/log-on ~1-2 min 40 s; SIR 2018 and ATSB 2015/2017), with soft Gaussian edges (edge_sigma, default 10 s),
  and (HARD only) the aircraft still airborne at t_logon. If no MEFE occurred by t_logon, the delay is estimated as
  -(fuel left)/(burn rate over the last 10 min), so PROB gives a graded (log-space Gaussian tail) penalty instead of
  -inf; an impact before the log-on implies an early MEFE and is penalised through the delay.
  meta['type'] == 'power_restore' (18:25:27): documents the SDU power-up; it carries no trajectory information by
  itself (the BTO/BFO values of the log-on are separate observations) -> logL = 0.
  Needs a fuel model (tier >= 1); for tier 0 the model returns zeros and diag['evaluable'] = False.

FuelModelObs ('fuel_mefe')
  Derived constraint (depends_on the 00:19 log-on): MEFE time ~ Normal(value, sigma). No MEFE inside the window:
  MEFE extrapolated from the fuel left and the last-10-min burn rate. Same tier-0 handling as LogonModel.

LimitsModel ('limits')
  Uses StateHistory.flags (propagator FLAG_*) with meta['mask'] (default: the propagator's invalid mask).
  HARD: -inf if any masked flag was raised. PROB: log(p_violation) per violated flag (meta['p_violation'],
  default 1e-3).
"""
from __future__ import annotations
import numpy as np

from ..api import Observation, StateHistory
from .common import (finish, gauss_ll, mode_of, n_of, off_result, state_at, local_en_km, maha2, cov_axes, OFF,
                     LOG2PI)


class RadarModel:
    name = 'radar_position'

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        s = state_at(hist, obs.t)
        v = obs.value
        de, dn = local_en_km(s['lat'], s['lon'], float(v['lat']), float(v['lon']))
        sg = obs.sigma
        if isinstance(sg, dict):
            cov = cov_axes(sg['along_m'] / 1e3, sg['cross_m'] / 1e3, sg.get('axis_deg', 0.0))
        else:
            cov = cov_axes(float(sg) / 1e3, float(sg) / 1e3, 0.0)
        cov = np.broadcast_to(cov, (n, 2, 2)).copy()
        if obs.t_sigma and obs.t_sigma > 0:
            st = np.nan_to_num(s['gs']) * obs.t_sigma / 1e3
            cov += cov_axes(st, 0.0 * st, np.nan_to_num(s['trk']))
        d2, det = maha2(de, dn, cov)
        ll = -0.5 * d2 - 0.5 * np.log(det) - LOG2PI
        return finish(obs, ll, np.sqrt(d2), {'residual': np.stack([de, dn], -1), 'predicted': np.stack([s['lat'], s['lon']], -1),
                                             'miss_km': np.hypot(de, dn)})


def _tier0(hist):
    from ..traj.propagator import FLAG_NO_FUEL_MODEL
    f = getattr(hist, 'flags', None)
    if f is None:
        return np.zeros(n_of(hist), bool)
    return (np.asarray(f) & FLAG_NO_FUEL_MODEL) != 0


class LogonModel:
    name = 'logon'

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        m = obs.meta or {}
        if mode_of(obs) == OFF:
            return off_result(n)
        if m.get('type', 'eof_logon') != 'eof_logon':
            z = np.zeros(n)
            return finish(obs, np.zeros(n), z, {'residual': np.full(n, np.nan), 'predicted': np.full(n, np.nan),
                                                 'note': 'no trajectory information'})
        lo, hi = m.get('delay_range_s', (100.0, 240.0))
        es = float(m.get('edge_sigma_s', 10.0))
        texh = getattr(hist, 't_exhaust', None)
        texh = np.full(n, np.nan) if texh is None else np.asarray(texh, float)
        d = float(obs.t) - texh
        # No MEFE by the log-on: estimate how far in the future it would have been from the fuel remaining and the
        # burn rate over the preceding 10 min (a graded, finite discrepancy instead of a cliff for samplers).
        nome = ~np.isfinite(d)
        if np.any(nome):
            s1 = state_at(hist, obs.t); s0 = state_at(hist, float(obs.t) - 600.0)
            rate = np.maximum((s0['fuel'] - s1['fuel']) / 600.0, 0.5)          # kg/s (>= 1.8 t/h floor)
            d = np.where(nome, -s1['fuel'] / rate, d)
        out = np.where(d < lo, (lo - d) / es, np.where(d > hi, (d - hi) / es, 0.0))
        timp = getattr(hist, 't_impact', None)
        airborne = np.ones(n, bool) if timp is None else ~(np.asarray(timp, float) <= float(obs.t))
        z = np.where(np.isfinite(d) & airborne, out, np.inf)      # HARD: must also be airborne at the log-on
        # uniform delay with Gaussian edges: the box U(lo, hi) convolved with N(0, es); log-space tails
        from scipy.special import ndtr, log_ndtr
        p = (ndtr((d - lo) / es) - ndtr((d - hi) / es)) / (hi - lo)
        tail = np.where(d < lo, log_ndtr((d - lo) / es), log_ndtr((hi - d) / es)) - np.log(hi - lo)
        ll = np.where(p > 1e-300, np.log(np.maximum(p, 1e-300)), tail)
        ll = np.where(np.isfinite(d), ll, -np.inf)
        # impacted before the log-on: implied by an early MEFE, so already penalised through d (no extra cliff)
        t0 = _tier0(hist)
        diag = {'residual': d, 'predicted': texh, 'airborne': airborne, 'evaluable': ~t0, 'mefe_after_logon': nome}
        ll = np.where(t0, 0.0, ll); z = np.where(t0, 0.0, z)
        return finish(obs, ll, z, diag)


class FuelModelObs:
    name = 'fuel_mefe'

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        texh = getattr(hist, 't_exhaust', None)
        texh = np.full(n, np.nan) if texh is None else np.asarray(texh, float).copy()
        nome = ~np.isfinite(texh)
        if np.any(nome):     # no MEFE in the window: extrapolate from fuel left and the last-10-min burn rate
            t1 = float(np.asarray(hist.t)[-1])
            s1 = state_at(hist, t1); s0 = state_at(hist, max(t1 - 600.0, float(np.asarray(hist.t)[0])))
            rate = np.maximum((s0['fuel'] - s1['fuel']) / 600.0, 0.5)
            texh = np.where(nome, t1 + s1['fuel'] / rate, texh)
        r = texh - float(obs.value)
        sig = float(obs.sigma)
        ll = np.where(np.isfinite(r), gauss_ll(r, sig), -np.inf)
        z = np.where(np.isfinite(r), np.abs(r) / sig, np.inf)
        t0 = _tier0(hist)
        ll = np.where(t0, 0.0, ll); z = np.where(t0, 0.0, z)
        return finish(obs, ll, z, {'residual': r, 'predicted': texh, 'evaluable': ~t0})


class LimitsModel:
    name = 'limits'

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        from ..traj.propagator import DEFAULT_INVALID_MASK, describe_flags
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        m = obs.meta or {}
        mask = int(m.get('mask', DEFAULT_INVALID_MASK))
        f = getattr(hist, 'flags', None)
        if f is None:
            bad = ~np.asarray(hist.valid, bool)
            nviol = bad.astype(float)
        else:
            fm = np.asarray(f, np.int64) & mask
            nviol = np.array([bin(int(x)).count('1') for x in fm], float)
        ll = nviol * np.log(float(m.get('p_violation', 1e-3)))
        z = np.where(nviol > 0, np.inf, 0.0)
        why = np.array([describe_flags(int(x) & mask) for x in (f if f is not None else np.zeros(n, np.int64))], object)
        return finish(obs, ll, z, {'residual': nviol, 'predicted': nviol, 'why': why})
