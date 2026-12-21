"""Pre-registered statistics (FREEZE.md): S1 young-contrail matched filter with look-elsewhere-corrected null,
injection-recovery, S2 joint F16+F17 coincidence, S3 visible point source at the apparent aircraft position.

All of it works in image space on a Scene plus an `ensemble.project` result.
"""
from __future__ import annotations

import time as _time

import numpy as np
from scipy.spatial import cKDTree

from . import cloud, detect, geometry as g, inject

COVER_MIN = 0.6
FLANK_STD_MAX = 1.0      # K; segments with noisier flanks are "observed with insufficient sensitivity" (FREEZE v2)
MAD_FLOOR = 0.1          # K; floor on the per-bin robust scale (8-bit quantisation makes MAD ~0 on uniform decks)
NBINS = 5
TAUS = (0.1, 0.2, 0.3, 0.5, 1.0)
WIDTHS_KM = (0.1, 0.3, 1.0)


def trough(res):
    """Trough filter: max(centre - left flank, centre - right flank). Negative only if the line is
    colder than both flanks, which suppresses cloud-edge steps (FREEZE v2)."""
    return res["f"] + np.abs(res["asym"]) / 2


# ------------------------------------------------------------------------------------------- scene helpers
def pixel_scales(scene):
    """(row_km, col_km) at the scene centre."""
    if scene.kind == "grid":
        lat0 = np.nanmean(scene.lat)
        return abs(scene.transform.e) * 111.32, abs(scene.transform.a) * 111.32 * np.cos(np.radians(lat0))
    H, W = scene.shape
    r, c = H // 2, W // 2
    rk = g.gcd_km(scene.lat[r - 1, c], scene.lon[r - 1, c], scene.lat[r + 1, c], scene.lon[r + 1, c]) / 2
    ck = g.gcd_km(scene.lat[r, c - 1], scene.lon[r, c - 1], scene.lat[r, c + 1], scene.lon[r, c + 1]) / 2
    return float(rk), float(ck)


def along_track_unit(scene):
    """Unit vector (in km space, components along rows/cols) of the satellite's along-track direction."""
    if scene.kind == "swath":
        return np.array([1.0, 0.0])
    if scene.ephem is None:
        raise ValueError("grid scene without ephemeris: along-track direction unknown")
    lat0, lon0 = np.nanmean(scene.lat), np.nanmean(scene.lon)
    P = g.geodetic_to_ecef(lat0, lon0, 0)[None]
    t, _, _ = g.scan_time_of_points(scene.ephem, P)
    h = np.radians(scene.ephem.heading_west_of_north(t)[0])
    north, west = np.cos(h), np.sin(h)
    return np.array([-north, -west])  # rows increase southwards, cols increase eastwards


def segments_rc(scene, proj):
    r, c = scene.latlon_to_rc(proj["seg_lat"], proj["seg_lon"])
    return np.asarray(r, float), np.asarray(c, float)


class S1:
    """Holds everything for one scene: observability, filter outputs, nulls, injections, decision."""

    def __init__(self, scene, proj, seed=0, n_random=10000, n_null=1000, log=print):
        self.sc, self.pr = scene, proj
        self.rng = np.random.default_rng(seed)
        self.n_random, self.n_null = n_random, n_null
        self.log = log
        self.obs = cloud.observable(scene)
        self.img_f, self.w = detect.prepare(scene.tb, self.obs)
        self.row_km, self.col_km = pixel_scales(scene)
        self.native_px = scene.native_km / np.sqrt(self.row_km * self.col_km)
        self.R, self.C = segments_rc(scene, proj)
        self.events = []

    def _ev(self, msg):
        self.events.append((_time.strftime("%Y-%m-%dT%H:%M:%SZ", _time.gmtime()), msg))
        self.log(msg)

    def filt(self, R, C, img_f=None, w=None):
        return detect.segment_filter(self.img_f if img_f is None else img_f, self.w if w is None else w, R, C,
                                     native_px=self.native_px)

    @staticmethod
    def _valid(res):
        return ((res["cover"] >= COVER_MIN) & (res["flank_cover"] >= COVER_MIN) & np.isfinite(res["f"])
                & (res["flank_std"] <= FLANK_STD_MAX))

    @staticmethod
    def _observed(res):
        """Observed at all (coverage), regardless of sensitivity."""
        return (res["cover"] >= COVER_MIN) & (res["flank_cover"] >= COVER_MIN) & np.isfinite(res["f"])

    # ------------------------------------------------------------------ random-segment null (per-segment normalisation)
    def build_random_null(self):
        sc, pr = self.sc, self.pr
        fin = np.isfinite(self.R).all(1) & np.isfinite(self.C).all(1)
        if fin.sum() == 0:
            raise ValueError("no posterior segment maps into this scene")
        tr = self.R[fin] - self.R[fin, :1]; tc = self.C[fin] - self.C[fin, :1]
        la = pr["seg_lat"][fin]; lo = pr["seg_lon"][fin]
        lat_lo, lat_hi = np.nanmin(la) - 5, np.nanmax(la) + 5
        cand = self.obs & (sc.lat >= lat_lo) & (sc.lat <= lat_hi)
        rr, cc = np.nonzero(cand)
        if rr.size == 0:
            raise ValueError("no observable pixels in the posterior latitude band")
        # exclude within 50 km of any posterior segment point
        tree = cKDTree(g.geodetic_to_ecef(la[:, ::4].ravel(), lo[:, ::4].ravel(), 0))
        sel = self.rng.choice(rr.size, min(rr.size, self.n_random * 4), replace=rr.size < self.n_random * 4)
        d, _ = tree.query(g.geodetic_to_ecef(sc.lat[rr[sel], cc[sel]], sc.lon[rr[sel], cc[sel]], 0))
        sel = sel[d > 50.0][: self.n_random]
        k = self.rng.integers(0, len(tr), len(sel))
        Rn = rr[sel, None] + tr[k]; Cn = cc[sel, None] + tc[k]
        res = self.filt(Rn, Cn)
        v = self._valid(res)
        fs = trough(res)[v]; sd = res["flank_std"][v]
        if v.sum() < 50 * NBINS:
            raise ValueError(f"only {v.sum()} sensitive random segments: scene too cloudy/heterogeneous for S1")
        self.bin_edges = np.nanpercentile(sd, np.linspace(0, 100, NBINS + 1)[1:-1])
        b = np.digitize(sd, self.bin_edges)
        self.bin_med = np.array([np.median(fs[b == i]) for i in range(NBINS)])
        self.bin_mad = np.array([max(MAD_FLOOR, 1.4826 * np.median(np.abs(fs[b == i] - self.bin_med[i]))) for i in range(NBINS)])
        self.null_random = dict(n=int(v.sum()), f=fs, flank_std=sd)
        self._ev(f"random-segment null: {v.sum()} valid of {len(sel)}; bin MAD {np.round(self.bin_mad, 3)} K")
        return self

    def zscore(self, res):
        b = np.clip(np.digitize(np.nan_to_num(res["flank_std"], nan=99), self.bin_edges), 0, NBINS - 1)
        z = (trough(res) - self.bin_med[b]) / self.bin_mad[b]
        return np.where(self._valid(res), z, np.nan), b

    # ------------------------------------------------------------------ translation null for G
    def _shift(self):
        at = along_track_unit(self.sc)
        ct = np.array([-at[1], at[0]])
        s_al = self.rng.uniform(300, 1500) * self.rng.choice([-1, 1])
        s_ct = self.rng.uniform(-600, 600)
        v = s_al * at + s_ct * ct
        return v[0] / self.row_km, v[1] / self.col_km

    def build_translation_null(self, max_tries=None):
        max_tries = max_tries or self.n_null * 6
        N = self.R.shape[0]
        G, Z, shifts = [], [], []
        tries = 0
        while len(G) < self.n_null and tries < max_tries:
            tries += 1
            dr, dc = self._shift()
            res = self.filt(self.R + dr, self.C + dc)
            v = self._observed(res)          # coverage criterion (FREEZE v2): sensitivity varies naturally
            if v.sum() < 0.5 * N:
                continue
            z, _ = self.zscore(res)
            G.append(np.nanmax(-z) if np.isfinite(z).any() else -np.inf)   # no sensitive segment: no detection possible
            Z.append(z.astype(np.float32)); shifts.append((dr, dc))
        self.G_null = np.array(G); self.Z_null = np.array(Z); self.shifts = shifts
        self.z_star = float(np.quantile(self.G_null, 0.995)) if len(G) else np.nan
        self._ev(f"translation null: {len(G)} accepted of {tries} tries; {int(np.sum(~np.isfinite(self.G_null)))} with no "
                 f"sensitive segment; G_null median {np.median(G) if G else np.nan:.2f}, "
                 f"99.5% quantile z* = {self.z_star:.2f}")
        return self

    # ------------------------------------------------------------------ injection-recovery (before target statistic)
    def injection_recovery(self, taus=TAUS, n_inj=200, widths=WIDTHS_KM, T_c=220.0):
        out = {}
        for w in widths:
            out[w] = self._inj_one_width(taus, n_inj, w, T_c)
        self.inj_all = out
        self.inj = out[widths[0]] if 0.1 not in out else out[0.1]
        return out

    def _inj_one_width(self, taus, n_inj, width_km, T_c):
        out = {}
        tb = self.sc.tb
        for tau in taus:
            rec = []
            for i in range(n_inj):
                if not self.shifts:
                    break
                dr, dc = self.shifts[i % len(self.shifts)]
                vj = np.nonzero(np.isfinite(self.Z_null[i % len(self.shifts)]))[0]
                if vj.size == 0:
                    continue
                j = self.rng.choice(vj)
                r = self.R[j] + dr; c = self.C[j] + dc
                pad = int(8 * self.native_px) + 4
                r0 = int(max(np.nanmin(r) - pad, 0)); r1 = int(min(np.nanmax(r) + pad, tb.shape[0]))
                c0 = int(max(np.nanmin(c) - pad, 0)); c1 = int(min(np.nanmax(c) + pad, tb.shape[1]))
                loc = tb[r0:r1, c0:c1]
                base = self.filt((r - r0)[None], (c - c0)[None], *detect.prepare(loc, self.obs[r0:r1, c0:c1]))
                z0, b0 = self.zscore(base)
                inj = inject.inject_contrail(loc, r - r0, c - c0, np.sqrt(self.row_km * self.col_km), self.sc.native_km,
                                             tau, width_km, T_c, row_km=self.row_km, col_km=self.col_km)
                obs_i = self.obs[r0:r1, c0:c1] & (inj >= cloud.OPAQUE_HIGH_K)
                res = self.filt((r - r0)[None], (c - c0)[None], *detect.prepare(inj, obs_i))
                z, b = self.zscore(res)
                if not np.isfinite(z[0]):
                    continue
                rec.append((float(z[0]), int(b[0]), float(z0[0]) if np.isfinite(z0[0]) else np.nan,
                            float(res["center"][0] - base["center"][0]) if np.isfinite(base["center"][0]) else np.nan))
            rec = np.array(rec) if rec else np.zeros((0, 4))
            det = (-rec[:, 0] >= self.z_star) if len(rec) else np.array([], bool)
            out[tau] = dict(n=int(len(rec)), p_detect=float(det.mean()) if len(rec) else np.nan,
                            p_detect_bin=[float(det[rec[:, 1] == k].mean()) if (rec[:, 1] == k).any() else np.nan for k in range(NBINS)],
                            z_median=float(np.median(rec[:, 0])) if len(rec) else np.nan,
                            z_shift_median=float(np.nanmedian(rec[:, 0] - rec[:, 2])) if len(rec) else np.nan,
                            line_dT_median_K=float(np.nanmedian(rec[:, 3])) if len(rec) else np.nan)
            self._ev(f"injection w={width_km} km tau={tau}: n={out[tau]['n']} P(detect at z*)={out[tau]['p_detect']:.3f} "
                     f"median z={out[tau]['z_median']:.2f} line dT={out[tau]['line_dT_median_K']:.2f} K")
        return out

    # ------------------------------------------------------------------ the target statistic (last)
    def target(self):
        self._ev("computing S1 target statistic on the posterior segments")
        res = self.filt(self.R, self.C)
        z, b = self.zscore(res)
        inside = np.asarray(self.pr["inside_swath"], bool)
        z = np.where(inside, z, np.nan)
        G = float(np.nanmax(-z)) if np.isfinite(z).any() else np.nan
        p = (1 + int(np.sum(self.G_null >= G))) / (1 + len(self.G_null)) if np.isfinite(G) else np.nan
        self.res, self.z, self.bin = res, z, b
        self.G, self.p = G, p
        frac_valid = float(np.isfinite(z).mean())
        frac_obs = float((self._observed(res) & inside).mean())
        self._ev(f"S1: G={G:.3f} p={p:.4f} sensitive fraction={frac_valid:.3f} observed fraction={frac_obs:.3f}")
        return dict(G=G, p=p, frac_valid=frac_valid, frac_observed=frac_obs, z_star=self.z_star,
                    n_null=int(len(self.G_null)))

    def soft_update(self, tau=0.3):
        """Per-draw weight factor (1 - P_form d_j) for a null (FREEZE §6). P_form proxy: FL >= 380 (E11)."""
        d_bin = np.array(self.inj[tau]["p_detect_bin"], float)
        d_bin = np.where(np.isfinite(d_bin), d_bin, self.inj[tau]["p_detect"])
        valid = np.isfinite(self.z)
        d = np.where(valid, d_bin[np.clip(self.bin, 0, NBINS - 1)], 0.0)
        pform = (np.asarray(self.pr["fl"]) >= 380).astype(float)
        return 1 - pform * d, d


def detection_map(s1: S1, tau=0.3, width_km=0.1, stride=4):
    """Per-pixel detection probability for an engine-side soft likelihood (any trajectory, not only E02 draws):
    d(pixel) = injection P(detect) of the heterogeneity bin of the pixel's local flank-scale std (approximation of
    the per-segment flank std), 0 where unobservable or flank std > FLANK_STD_MAX. Returned on a strided grid with
    the pixel lat/lon and scan time, so a trajectory at FL >= 380 can be looked up at its (parallax-corrected)
    apparent position at scan time."""
    sc = s1.sc
    inj = s1.inj_all.get(width_km, s1.inj)[tau]
    d_bin = np.array(inj["p_detect_bin"], float)
    d_bin = np.where(np.isfinite(d_bin), d_bin, inj["p_detect"])
    win = int(max(3, round(9 * s1.native_px))) | 1
    sd = cloud.local_std(np.where(s1.obs, sc.tb, np.nan), win)
    b = np.clip(np.digitize(np.nan_to_num(sd, nan=99), s1.bin_edges), 0, NBINS - 1)
    d = np.where(s1.obs & (sd <= FLANK_STD_MAX), d_bin[b], 0.0)
    sl = (slice(None, None, stride), slice(None, None, stride))
    return dict(lat=sc.lat[sl].astype(np.float32), lon=sc.lon[sl].astype(np.float32),
                t=(sc.time[sl] if sc.time is not None else np.full(sc.lat[sl].shape, np.nan)),
                d=d[sl].astype(np.float32), tau=tau, width_km=width_km,
                note="apply only to trajectories with contrail formation (FL >= 380 per E11) at their scan time")


def s2_joint(a: S1, b: S1, n_pairs=1000, seed=1):
    J = float(np.nanmax(np.fmin(-a.z, -b.z))) if (np.isfinite(a.z) & np.isfinite(b.z)).any() else np.nan
    rng = np.random.default_rng(seed)
    n = min(len(a.Z_null), len(b.Z_null))
    ia = rng.integers(0, len(a.Z_null), n_pairs); ib = rng.integers(0, len(b.Z_null), n_pairs)
    Jn = np.array([np.nanmax(np.fmin(-a.Z_null[i], -b.Z_null[k])) for i, k in zip(ia, ib)]) if n else np.array([])
    p = (1 + int(np.sum(Jn >= J))) / (1 + len(Jn)) if np.isfinite(J) and len(Jn) else np.nan
    return dict(J=J, p=p, n_null=int(len(Jn)))


def s3_point(scene, proj, s1: S1 = None, z_thr=6.0, seed=2):
    """Visible point source at the apparent aircraft positions; look-elsewhere via the S1 translation shifts."""
    if scene.vis is None:
        return dict(status="no visible channel")
    native_px = scene.native_km / np.sqrt(np.prod(pixel_scales(scene)))
    zmap, _ = detect.point_census(scene.vis, scene.valid, native_px, z_thr=z_thr)
    r, c = scene.latlon_to_rc(proj["app_lat"], proj["app_lon"])
    rad = max(1, int(round(native_px)))

    def zat(rr, cc):
        out = np.full(rr.shape, np.nan)
        for k in range(len(rr)):
            if not (np.isfinite(rr[k]) and np.isfinite(cc[k])):
                continue
            i, j = int(round(rr[k])), int(round(cc[k]))
            win = zmap[max(i - rad, 0): i + rad + 1, max(j - rad, 0): j + rad + 1]
            if win.size and np.isfinite(win).any():
                out[k] = np.nanmax(win)
        return out
    z = zat(r, c)
    Gv = float(np.nanmax(z)) if np.isfinite(z).any() else np.nan
    Gn = []
    if s1 is not None:
        for dr, dc in s1.shifts[:300]:
            zz = zat(r + dr, c + dc)
            if np.isfinite(zz).any():
                Gn.append(np.nanmax(zz))
    Gn = np.array(Gn)
    p = (1 + int(np.sum(Gn >= Gv))) / (1 + len(Gn)) if len(Gn) and np.isfinite(Gv) else np.nan
    return dict(G=Gv, p=p, n_null=int(len(Gn)), z=z, hit=bool(np.isfinite(Gv) and Gv >= z_thr and np.isfinite(p) and p < 0.01))
