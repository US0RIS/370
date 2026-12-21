"""VIIRS day/night-band light observation model ('viirs_light'), ADR-10.

Geometry. The aircraft's 3-D position A (geodetic lat/lon, geometric height from ERA5 geopotential) is projected
along the line of sight from the Suomi NPP position S onto the WGS-84 ellipsoid (h = 0): P = S + s (A - S) with s
solving (Px^2 + Py^2)/a^2 + Pz^2/b^2 = 1. P is where an elevated light appears in the (sea-level geolocated) image;
the parallax is therefore exact for any altitude, with no fixed shift.

Satellite position. A 2014-03-07 TLE for Suomi NPP (NORAD 37849) could not be obtained from this environment
(celestrak.org not reachable; space-track.org needs an account; the Hugging Face Space-Track mirror is now gated;
scripts/fetch_snpp_tle.py documents the attempt and computes S from a TLE when one is supplied). The default S
uses the published viewing geometry at the pixel (mh370map.com, 12 Dec 2026, summarising Ulich & Bodin): view
zenith 37.4 deg, satellite to the east (azimuth ~98 deg from the pixel; ~99 deg implied by the published 9.3 km E /
1.6 km S shift), slant range ~1049 km (task brief). Only the direction of the line of sight matters to first order:
moving S along it changes the projection of an 11 km-high light by ~h/range (< 1 %).
Known inconsistency (documented, not resolved): the published geometry implies a satellite height of ~861 km
(nominal Suomi NPP ~830 km at this latitude), and the published shift at 38,000 ft (9.3 km) is larger than the
exact projection with zenith 37.4 deg (8.83 km; h tan 37.4 deg = 8.88 km). A 9.3 km shift would need ~38.7 deg.
The difference (0.5 km at FL380) is below the 0.93 km sigma.

Likelihood (ADR-10):  L = (1 - p0) L_hit + p0 L_bg
  L_hit = p_det N2(x_pix - P; Sigma)           [km^-2]
  L_bg  = (1 - p_det) rho_bg                   [km^-2]  (aircraft not detected; the speck is unrelated)
  Sigma = sigma_pix^2 I + (gs * t_sigma)^2 along the apparent track; sigma_pix = 0.75 (footprint) (+) 0.4
          (geolocation) (+) 0.375 (half of the two-pixel split) = 0.93 km per axis (ADR-10 literal; conservative:
          a uniform 0.75 km pixel alone has sigma 0.22 km).
  Defaults: p0 = 0.5 (ADR-10 prior on 'not MH370'), p_det = 0.75 (9M-MRO was detected on both checked earlier
          passes, 2 and 6 March 2014 [mh370map.com]; Laplace (2+1)/(2+2); assumption), rho_bg = 1.1e-4 km^-2
          ('about 1 in 6 patches of open sea [within ~22 km] nearby has a speck as bright': (1/6)/(pi 22^2);
          secondary source, independent check quoted by mh370map.com).
  HARD: z = Mahalanobis distance of the hit component (accept z <= tol_sigma).
"""
from __future__ import annotations
import numpy as np

from ..api import Observation, StateHistory
from . import satcom as S
from .common import (finish, mode_of, n_of, off_result, state_at, geometric_height, local_en_km, maha2, cov_axes,
                     OFF, LOG2PI)

PIX_LAT, PIX_LON = 5.36855, 94.12915
GEOM_DEFAULT = dict(view_zenith_deg=37.4, sat_azimuth_deg=98.0, slant_range_km=1049.0)


def satellite_from_geometry(lat=PIX_LAT, lon=PIX_LON, view_zenith_deg=37.4, sat_azimuth_deg=98.0,
                            slant_range_km=1049.0):
    """ECEF satellite position from the viewing geometry at a sea-level pixel."""
    r = S.geodetic_to_ecef(lat, lon, 0.0)
    e, n, u = S.enu_basis(np.asarray(lat, float), np.asarray(lon, float))
    z, a = np.radians(view_zenith_deg), np.radians(sat_azimuth_deg)
    los = np.sin(z) * (np.sin(a) * e + np.cos(a) * n) + np.cos(z) * u
    return r + slant_range_km * 1e3 * los


def project_to_ellipsoid(sat, r_a):
    """Intersection with h = 0 of the line from sat (3,) through r_a (N,3) (the point beyond/at r_a)."""
    a2 = S.WGS_A ** 2; b2 = (S.WGS_A * (1 - S.WGS_F)) ** 2
    d = r_a - sat
    w = np.array([1 / a2, 1 / a2, 1 / b2])
    A = np.sum(d * d * w, -1); B = 2 * np.sum(sat * d * w, -1); C = np.sum(sat * sat * w) - 1.0
    disc = B * B - 4 * A * C
    s = (-B - np.sqrt(np.maximum(disc, 0.0))) / (2 * A)       # first intersection seen from the satellite
    P = sat + s[..., None] * d
    lat, lon, _ = S.ecef_to_geodetic(P)
    return lat, lon


def apparent_position(lat, lon, h, sat=None):
    sat = satellite_from_geometry(**GEOM_DEFAULT) if sat is None else np.asarray(sat, float)
    return project_to_ellipsoid(sat, S.geodetic_to_ecef(lat, lon, h))


class ViirsModel:
    name = 'viirs_light'

    def __init__(self, sat_ecef=None):
        self.sat = sat_ecef

    def loglik(self, hist: StateHistory, obs: Observation, params=None):
        n = n_of(hist)
        if mode_of(obs) == OFF:
            return off_result(n)
        m = obs.meta or {}
        v = obs.value
        plat, plon = float(v['lat']), float(v['lon'])
        sat = self.sat
        if sat is None:
            sat = m.get('sat_ecef')
        if sat is None:
            g = dict(GEOM_DEFAULT); g.update(m.get('geometry', {}))
            sat = satellite_from_geometry(plat, plon, **g)
        sat = np.asarray(sat, float)
        s = state_at(hist, obs.t)
        h = geometric_height(obs.t, s['alt'], s['lat'], s['lon'], m.get('alt_model', 'era5'))
        alat, alon = project_to_ellipsoid(sat, S.geodetic_to_ecef(s['lat'], s['lon'], h))
        de, dn = local_en_km(plat, plon, alat, alon)                 # pixel minus apparent aircraft position
        sp = float(m.get('sigma_km', obs.sigma if np.isscalar(obs.sigma) else 0.93))
        cov = np.broadcast_to(cov_axes(sp, sp, 0.0), (n, 2, 2)).copy()
        if obs.t_sigma and obs.t_sigma > 0:
            st = np.nan_to_num(s['gs']) * obs.t_sigma / 1e3
            cov += cov_axes(st, 0.0 * st, np.nan_to_num(s['trk']))
        d2, det = maha2(de, dn, cov)
        p0 = float(m.get('p0', 0.5)); pdet = float(m.get('p_det', 0.75)); rho = float(m.get('rho_bg_km2', 1.1e-4))
        log_hit = np.log(pdet) - 0.5 * d2 - 0.5 * np.log(det) - LOG2PI
        log_bg = np.log((1 - pdet) * rho) if pdet < 1 and rho > 0 else -np.inf
        if p0 <= 0:
            ll = log_hit
        else:
            ll = np.logaddexp(np.log(1 - p0) + log_hit if p0 < 1 else -np.inf, np.log(p0) + log_bg)
        diag = {'residual': np.stack([de, dn], -1), 'predicted': np.stack([alat, alon], -1),
                'miss_km': np.hypot(de, dn), 'height_m': h, 'log_hit': log_hit, 'log_bg': np.full(n, log_bg)}
        return finish(obs, ll, np.sqrt(d2), diag)
