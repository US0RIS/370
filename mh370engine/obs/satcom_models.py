"""BTO, BFO and log-on-BFO observation models (equations in obs/satcom.py; E01-validated).

BtoModel ('bto')
  value: BTO in us AFTER log-on corrections (registry meta holds the raw value and the correction applied);
  sigma: us (ATSB: 29 us normal R1200 bursts, 43 us for corrected anomalous R1200 log-on bursts, 62 us for R600).
  meta: bias (default -495,679 us, ATSB), alt_model ('era5' | 'pressure').
  logL = Normal(value - predicted; sigma).

BfoModel ('bfo')
  value: Hz (scalar) or list (a series; meta['times'] gives the time of each element);
  sigma: Hz per element (7 Hz, ATSB model-error budget); meta: bias (150 Hz), n_eff (effective number of
  independent observations in a series, default = len), afc_sigma (Hz, a COMMON error for the whole series, e.g.
  the interpolation of df_sat + df_AFC between table epochs; default 0), afc (optional override of df_sat+df_AFC).
  A series is reduced to its mean residual with variance sigma^2 / n_eff + afc_sigma^2: consecutive BFOs over one
  minute share the oscillator state, the AFC/df_sat error and the aircraft state (they are not independent
  measurements); n_eff is therefore an explicit registry choice (documented per observation).
  Nuisance 'bfo_bias' (Hz, per flight; params.nuisance) is added to the prediction; prior declared in
  `nuisance_priors` (Normal(0, 2 Hz): assumption, same as E05).

BfoLogonModel ('bfo_logon')
  The 00:19:29 and 00:19:37 BFOs follow the final log-on request; the AES oscillator was presumably still warming
  up after a power interruption. Following Holland (2017, 'MH370 Burst Frequency Offset Analysis and Implications on
  Descent Rate at End-of-Flight', IEEE AESM) an unknown positive frequency offset delta ~ U(lo, hi) is added per
  value (defaults: 00:19:29 [17, 136] Hz, 00:19:37 [17, 130] Hz) plus Gaussian noise (4.3 Hz, ATSB 2016). Then
  p(r) = [Phi((r - lo)/s) - Phi((r - hi)/s)] / (hi - lo), r = observed - predicted (predicted uses the trajectory's
  vertical speed; about -1.7 Hz per 100 ft/min at 00:19, Holland 2017 Sec. IV-B). meta['offset_bounds'] = [[0, 0],
  [0, 0]] gives Holland's Hypothesis 2 (momentary outage, no warm-up drift). Default mode diag (registry).
"""
from __future__ import annotations
import numpy as np
from scipy.special import ndtr

from ..api import Observation, StateHistory
from . import satcom as S
from .common import (finish, gauss_ll, mode_of, n_of, off_result, state_at, nuisance, geometric_height, OFF)


def _times_values(obs):
    v = obs.value
    if isinstance(v, (list, tuple, np.ndarray)):
        vals = np.asarray(v, float)
        ts = np.asarray((obs.meta or {}).get('times', [obs.t] * len(vals)), float)
    else:
        vals = np.array([float(v)]); ts = np.array([float(obs.t)])
    return ts, vals


class BtoModel:
    name = 'bto'

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        m = obs.meta or {}
        s = state_at(hist, obs.t)
        h = geometric_height(obs.t, s['alt'], s['lat'], s['lon'], m.get('alt_model', 'era5'))
        pred = S.predict_bto(obs.t, s['lat'], s['lon'], h, bias=float(m.get('bias_us', m.get('bias', S.BTO_BIAS_ATSB))))
        r = float(obs.value) - pred
        sig = float(obs.sigma)
        return finish(obs, gauss_ll(r, sig), np.abs(r) / sig, {'residual': r, 'predicted': pred})


class BfoModel:
    name = 'bfo'
    nuisance_priors = {'bfo_bias': {'dist': 'normal', 'mu': 0.0, 'sd': 2.0}}

    def predict(self, hist, obs, params=None):
        m = obs.meta or {}
        ts, vals = _times_values(obs)
        n = n_of(hist)
        bias = float(m.get('bias_hz', m.get('bias', S.BFO_BIAS_ATSB))) + nuisance(params, 'bfo_bias', n)
        preds = []
        for t in ts:
            s = state_at(hist, t)
            h = geometric_height(t, s['alt'], s['lat'], s['lon'], m.get('alt_model', 'era5'))
            a = m.get('afc')
            preds.append(S.predict_bfo(t, s['lat'], s['lon'], h, s['trk'], s['gs'], s['vs'], bias=bias,
                                       afc_value=None if a is None else float(a)))
        return ts, vals, np.stack(preds, -1)            # (N, k)

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        m = obs.meta or {}
        ts, vals, pred = self.predict(hist, obs, params)
        r = vals[None, :] - pred
        k = len(vals)
        n_eff = float(m.get('n_eff', k))
        sig = float(np.mean(np.asarray(obs.sigma, float)))
        s_tot = np.sqrt(sig ** 2 / n_eff + float(m.get('afc_sigma', 0.0)) ** 2)
        rbar = r.mean(1)
        ll = gauss_ll(rbar, s_tot)
        diag = {'residual': rbar, 'predicted': pred.mean(1), 'residual_series': r, 'sigma_eff': s_tot}
        return finish(obs, ll, np.abs(rbar) / s_tot, diag)


class BfoLogonModel:
    name = 'bfo_logon'
    DEFAULT_BOUNDS = [(17.0, 136.0), (17.0, 130.0)]

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        m = obs.meta or {}
        ts, vals = _times_values(obs)
        bounds = m.get('offset_bounds', self.DEFAULT_BOUNDS[:len(vals)])
        sig = float(np.mean(np.asarray(obs.sigma, float)))
        bias = float(m.get('bias_hz', m.get('bias', S.BFO_BIAS_ATSB))) + nuisance(params, 'bfo_bias', n)
        ll = np.zeros(n); z = np.zeros(n); res, preds = [], []
        for (t, v, (lo, hi)) in zip(ts, vals, bounds):
            s = state_at(hist, t)
            h = geometric_height(t, s['alt'], s['lat'], s['lon'], m.get('alt_model', 'era5'))
            p = S.predict_bfo(t, s['lat'], s['lon'], h, s['trk'], s['gs'], s['vs'], bias=bias)
            r = v - p
            if hi - lo > 1e-9:
                pr = (ndtr((r - lo) / sig) - ndtr((r - hi) / sig)) / (hi - lo)
                ll = ll + np.log(np.maximum(pr, 1e-300))
            else:                                   # Holland Hypothesis 2: no warm-up offset
                ll = ll + gauss_ll(r - lo, sig)
            z = np.maximum(z, np.where(r < lo, (lo - r) / sig, np.where(r > hi, (r - hi) / sig, 0.0)))
            res.append(r); preds.append(p)
        diag = {'residual': np.stack(res, -1), 'predicted': np.stack(preds, -1)}
        return finish(obs, ll, z, diag)
