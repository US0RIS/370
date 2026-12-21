"""Trajectory ensembles and their projection into an OLS scene.

Inputs:
  * E02 path samples (default; FREEZE §3): experiments/E02_path_ensemble/out/{MODE}_samples.npz with
    lat/lon (T, N) at handshake times `times` (s after 2014-03-07 00:00 UTC) and X[:, 3] = FL. Mixed by the
    with2314 mode weights. 2000 draws, seed 0.
  * Generic ensemble npz (for the mh370engine or any other workstream): arrays
        t (T,) POSIX s  |  lat, lon (T, N) deg  |  optional: w (N,), fl (N,) or alt_km (T, N)
    loaded with `Ensemble.from_npz`.
Positions between nodes: linear interpolation in lat/lon (as in E13 passes.py).
"""
from __future__ import annotations

import json
import os

import numpy as np

from . import geometry as g

T0_2014 = (np.datetime64("2014-03-07T00:00:00") - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")
FT_KM = 0.0003048


class Ensemble:
    def __init__(self, t, lat, lon, w=None, fl=None, alt_km=None, label="", mode=None):
        self.t = np.asarray(t, float)
        self.lat = np.asarray(lat, float); self.lon = np.asarray(lon, float)
        N = self.lat.shape[1]
        self.w = np.ones(N) / N if w is None else np.asarray(w, float) / np.sum(w)
        if alt_km is not None:
            self.alt = np.asarray(alt_km, float)
        elif fl is not None:
            self.alt = np.broadcast_to(np.asarray(fl, float)[None, :] * 100 * FT_KM, self.lat.shape)
        else:
            self.alt = np.full(self.lat.shape, 35000 * FT_KM)
        self.fl = (self.alt.mean(0) / FT_KM / 100)
        self.label = label
        self.mode = mode if mode is not None else np.array([""] * N)

    @property
    def n(self):
        return self.lat.shape[1]

    @classmethod
    def from_e02(cls, root=".", modes=None, n=2000, seed=0, variant="", weights_key="with2314"):
        d = os.path.join(root, "experiments/E02_path_ensemble/out")
        W = json.load(open(os.path.join(d, "combined_summary.json")))[weights_key]["mode_weights"]
        modes = modes or ["LNAV", "CTT", "CTH"]
        rng = np.random.default_rng(seed)
        wsum = sum(W[m] for m in modes)
        lats, lons, fls, labs, T = [], [], [], [], None
        for m in modes:
            z = np.load(os.path.join(d, f"{m}{variant}_samples.npz"))
            T = z["times"][:-1] if T is None else T
            k = int(round(W[m] / wsum * n))
            if k == 0:
                continue
            take = rng.choice(z["lat"].shape[1], k, replace=k > z["lat"].shape[1])
            lats.append(z["lat"][:-1, take]); lons.append(z["lon"][:-1, take]); fls.append(z["X"][take, 3])
            labs += [m] * k
        lat = np.concatenate(lats, 1); lon = np.concatenate(lons, 1); fl = np.concatenate(fls)
        return cls(T0_2014 + np.asarray(T, float), lat, lon, None, fl=fl, label=f"E02 {'+'.join(modes)} n={lat.shape[1]} seed={seed}",
                   mode=np.array(labs))

    @classmethod
    def from_npz(cls, path):
        z = np.load(path, allow_pickle=False)
        return cls(z["t"], z["lat"], z["lon"], z["w"] if "w" in z else None, z["fl"] if "fl" in z else None,
                   z["alt_km"] if "alt_km" in z else None, label=os.path.basename(path))

    def position(self, t, j=None):
        """lat, lon, alt_km at time(s) t for draws j (default all). t scalar or array (N,) per draw."""
        j = np.arange(self.n) if j is None else np.asarray(j)
        t = np.broadcast_to(np.asarray(t, float), j.shape)
        k = np.clip(np.searchsorted(self.t, t) - 1, 0, len(self.t) - 2)
        f = np.clip((t - self.t[k]) / (self.t[k + 1] - self.t[k]), -0.2, 1.2)
        la = self.lat[k, j] + f * (self.lat[k + 1, j] - self.lat[k, j])
        dlon = (self.lon[k + 1, j] - self.lon[k, j] + 180) % 360 - 180
        lo = self.lon[k, j] + f * dlon
        al = self.alt[k, j] + f * (self.alt[k + 1, j] - self.alt[k, j])
        inside = (t >= self.t[0]) & (t <= self.t[-1])
        return np.where(inside, la, np.nan), np.where(inside, lo, np.nan), al


def project(ens: Ensemble, eph: g.Ephemeris, t_window, ages=None, native_km=2.7, seg_age_s=60.0):
    """For every draw: the scan time t_s (when the satellite scanned the aircraft, at its altitude), the apparent
    (parallax-projected) ground position of the aircraft, and the apparent ground positions of the contrail
    points laid down at t_s - a, a in [0, seg_age_s]. Returns dict with arrays."""
    if ages is None:
        step = 0.5 * native_km / 0.24        # ~0.5 native px spacing at 240 m/s
        ages = np.arange(0.0, seg_age_s + 1e-9, max(1.0, min(step, 6.0)))
    N = ens.n
    t = np.full(N, 0.5 * (t_window[0] + t_window[1]))
    for _ in range(6):
        la, lo, al = ens.position(t)
        P = g.geodetic_to_ecef(la, lo, al)
        ok = np.isfinite(P).all(1)
        tn = np.full(N, np.nan)
        if ok.any():
            tt, _, _ = g.scan_time_of_points(eph, P[ok], t_guess=np.clip(t[ok], eph.t[0], eph.t[-1]))
            tn[ok] = tt
        t = np.where(np.isfinite(tn), np.clip(tn, t_window[0] - 600, t_window[1] + 600), t)
    ts = np.where((t >= t_window[0]) & (t <= t_window[1]), t, np.nan)
    la, lo, al = ens.position(ts)
    P = g.geodetic_to_ecef(la, lo, al)
    okp = np.isfinite(P).all(1)
    ang = np.full(N, np.nan); app_lat = np.full(N, np.nan); app_lon = np.full(N, np.nan); vz = np.full(N, np.nan)
    if okp.any():
        tt, aa, Ps = g.scan_time_of_points(eph, P[okp], t_guess=ts[okp])
        ang[okp] = aa
        alat, alon = g.apparent_ground_point(Ps, P[okp])
        app_lat[okp] = alat; app_lon[okp] = alon
        vz[okp] = g.view_zenith_deg(Ps, alat, alon)
    # contrail points
    K = len(ages)
    seg_lat = np.full((N, K), np.nan); seg_lon = np.full((N, K), np.nan)
    for k, a in enumerate(ages):
        la_k, lo_k, al_k = ens.position(ts - a)
        Pk = g.geodetic_to_ecef(la_k, lo_k, al_k)
        okk = np.isfinite(Pk).all(1)
        if okk.any():
            _, _, Ps = g.scan_time_of_points(eph, Pk[okk], t_guess=ts[okk])
            alat, alon = g.apparent_ground_point(Ps, Pk[okk])
            seg_lat[okk, k] = alat; seg_lon[okk, k] = alon
    swath_ok = np.abs(ang) < np.radians(56.0)
    return dict(t_scan=ts, true_lat=la, true_lon=lo, alt_km=al, scan_angle_rad=ang, inside_swath=swath_ok & np.isfinite(ts),
                app_lat=app_lat, app_lon=app_lon, view_zenith_deg=vz, seg_lat=seg_lat, seg_lon=seg_lon, ages_s=ages,
                w=ens.w, fl=ens.fl, mode=ens.mode)
