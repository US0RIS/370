"""E16 pipeline TESTS on open stand-in orbits and synthetic injections. Nothing here is a result about MH370
(FREEZE §7). Outputs go to experiments/E16_ols_pipeline/tests_out/ (all files are labelled TEST).

  python experiments/E16_ols_pipeline/run_tests.py [T1 T2 ...]     (default: all)

T1  scan-geometry / ephemeris validation: EOG `samples` layer vs the sample predicted from the SSJ orbit
    (F16 2010-03-07 21:33, F18 2013-03-07 13:15)
T2  native OIS writer/decoder round trip (synthetic file resampled from F18 2013)
T3  full S1 chain (random null, translation null, injection-recovery, target statistic) on stand-ins:
    F18 2013-03-07 13:15 and F16 2010-03-07 13:04 grids, with the E02 ensemble moved rigidly under the pass;
    these are negative controls (no MH370 in those years), so p should be ~U(0,1)
T4  generic contrail injection-recovery (random 15 km segments, no ephemeris needed) in the F15 2014-03-07 20:06
    corridor window and F16 2016/2017 orbits: per-segment z distribution of injected vs null segments
T5  visible point-source injection-recovery (F15 2014-03-07 corridor window)
T6  negative-control census rates (linear cold features, visible points per 1e4 km2) on F15 2014 orbits of
    5-9 March over the corridor box
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, ROOT)
os.chdir(ROOT)
from mh370ols import cloud, detect, ensemble as E, geometry as g, inject, stats as S, synth, testing  # noqa: E402
from mh370ols.formats import eog, native  # noqa: E402

OUT = "experiments/E16_ols_pipeline/tests_out"
CACHE = "data/cache/ols_eog"
os.makedirs(OUT, exist_ok=True)
T0 = E.T0_2014
CORRIDOR = (84.0, -36.0, 104.0, -6.0)
RES = {}


def save():
    """Merge this process's keys into the shared results file (several test processes may run in parallel)."""
    p = os.path.join(OUT, "TEST_results.json")
    cur = json.load(open(p)) if os.path.exists(p) else {}
    cur.update(json.loads(json.dumps(RES, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))))
    tmp = p + f".{os.getpid()}.tmp"
    json.dump(cur, open(tmp, "w"), indent=1)
    os.replace(tmp, p)


def t1():
    out = {}
    for pre, cdf in (("F162010/F16201003072133", "data/cache/dmsp_eph/f16_20100307.cdf"),
                     ("F182013/F18201303071315", "data/cache/dmsp_eph/f18_20130307.cdf")):
        sat, ts = eog.stamp_time(pre.split("/")[1])
        eph = g.Ephemeris.from_ssj_cdf(cdf, ts - 900, ts + 75 * 60)
        sc = eog.read(eog.BUCKET.join(["/vsicurl/", ""]) + pre, bbox=None, layers=("tir", "samples"), decim=8)
        eog.attach_times(sc, eph, stride=4)
        out[pre] = dict(sample_residual_pct_5_50_95=sc.meta.get("sample_residual_pct_5_50_95"),
                        n=sc.meta.get("sample_residual_n"), grid_decimation=8)
        print("T1", pre, out[pre])
    RES["T1_geometry"] = out; save()


def t2():
    pre = eog.remote_prefix(18, "201303071315"); sat, ts = eog.stamp_time(pre)
    eph = g.Ephemeris.from_ssj_cdf("data/cache/dmsp_eph/f18_20130307.cdf", ts - 900, ts + 75 * 60)
    sc = eog.read(pre, bbox=(84., -36., 113., -2.), ephem=eph, cache_dir=CACHE)
    t, _, _ = g.scan_time_of_points(eph, g.geodetic_to_ecef(np.array([-34., -4.]), np.array([98., 98.]), 0))
    os.makedirs("data/cache/ols_synth", exist_ok=True)
    info = synth.ois_from_grid(sc, eph, t.min(), t.max(), 18, "data/cache/ols_synth/SYNTH_F18_20130307_from_EOG.OIS")
    d = native.decode(info["path"])
    r, c = sc.latlon_to_rc(d.lat[::7, ::7], d.lon[::7, ::7])
    ok = np.isfinite(r) & (r >= 0) & (r < sc.shape[0] - 1) & (c >= 0) & (c < sc.shape[1] - 1)
    gt = sc.tb[np.round(r[ok]).astype(int), np.round(c[ok]).astype(int)]; dt = d.tb[::7, ::7][ok]
    m = np.isfinite(gt) & np.isfinite(dt)
    RES["T2_roundtrip"] = dict(n=int(m.sum()), frac_abs_dT_le_0p5K=float(np.mean(np.abs(gt[m] - dt[m]) <= 0.5)),
                               endian=d.meta["endian"], nscan=d.meta["nscan"], test_label=d.test_label)
    # synthetic F16 2014 target-geometry file (background from F18 2013; TEST)
    eph16 = g.Ephemeris.from_ssj_cdf("data/cache/dmsp_eph/f16.cdf", T0 + 21 * 3600, T0 + 24 * 3600)
    RES["T2_synth_f16"] = synth.ois_from_grid(sc, eph16, T0 + 22 * 3600 + 15 * 60, T0 + 22 * 3600 + 35 * 60, 16,
                                              "data/cache/ols_synth/SYNTH_F16_20140307_2215_bgF18_2013.OIS")
    print("T2", RES["T2_roundtrip"]); save()


def run_s1(sc, pr, label, n_null=1000, n_inj=150):
    s1 = S.S1(sc, pr, seed=0, n_random=10000, n_null=n_null)
    t0 = time.time()
    s1.build_random_null(); s1.build_translation_null()
    inj = s1.injection_recovery(n_inj=n_inj)
    res = s1.target()
    fac, d = s1.soft_update(0.3)
    res["posterior_mean_d_tau0.3_w0.1"] = float(np.mean(d))
    res["injection"] = {str(w): {str(t): v for t, v in vv.items()} for w, vv in inj.items()}
    res["bin_mad_K"] = s1.bin_mad.tolist(); res["G_null_pct_50_95_99.5"] = np.percentile(s1.G_null, [50, 95, 99.5]).tolist()
    res["runtime_s"] = time.time() - t0
    res["cloud_classes"] = cloud.summary(cloud.classify(sc)[0])
    print("T3", label, {k: res[k] for k in ("G", "p", "z_star", "frac_valid", "frac_observed", "runtime_s")})
    return res


def t3(n_null=1000):
    ens = E.Ensemble.from_e02(".")
    eph16 = g.Ephemeris.from_ssj_cdf("data/cache/dmsp_eph/f16.cdf", T0 + 21 * 3600, T0 + 24 * 3600)
    out = {}
    for sat, stamp, cdf in ((18, "201303071315", "data/cache/dmsp_eph/f18_20130307.cdf"),
                            (16, "201003071304", "data/cache/dmsp_eph/f16_20100307.cdf")):
        pre = eog.remote_prefix(sat, stamp); _, ts = eog.stamp_time(pre)
        eph = g.Ephemeris.from_ssj_cdf(cdf, ts - 900, ts + 75 * 60)
        e2, sh = testing.standin_ensemble(ens, eph16, (T0 + 21.5 * 3600, T0 + 23 * 3600), eph, (ts, ts + 75 * 60))
        pr = E.project(e2, eph, (ts, ts + 75 * 60))
        lo0, lo1 = np.nanmin(pr["seg_lon"]), np.nanmax(pr["seg_lon"]); la0, la1 = np.nanmin(pr["seg_lat"]), np.nanmax(pr["seg_lat"])
        bbox = tuple(np.round([lo0 - 7, max(la0 - 7, -64), lo1 + 7, la1 + 7], 0))
        sc = eog.read(pre, bbox=bbox, ephem=eph, cache_dir=CACHE)
        sc.test_label = True
        r = run_s1(sc, pr, f"F{sat} {stamp}", n_null=n_null)
        r["standin_shift"] = sh; r["sample_residual"] = sc.meta.get("sample_residual_pct_5_50_95")
        out[f"F{sat}_{stamp}_grid"] = r
        RES["T3_s1_standins"] = out; save()
    # synthetic native F16 2014 file (swath; E02 ensemble directly, true 2014 geometry; background F18 2013)
    d = native.decode("data/cache/ols_synth/SYNTH_F16_20140307_2215_bgF18_2013.OIS")
    pr = E.project(ens, d.ephem, (np.nanmin(d.time), np.nanmax(d.time)), native_km=d.native_km)
    out["SYNTH_F16_2014_swath"] = run_s1(d, pr, "SYNTH F16 2014 swath", n_null=n_null)
    RES["T3_s1_standins"] = out; save()


def generic_injection(sc, label, n=3000, taus=(0.1, 0.3, 1.0), widths=(0.1, 0.3, 1.0), length_km=15.0, seed=0):
    """Random straight segments; per-segment z against random null (no look-elsewhere): detection probability at
    per-segment thresholds |z| >= 3, 5 and at the G-thresholds z* found in T3 (reported separately)."""
    rng = np.random.default_rng(seed)
    obs = cloud.observable(sc)
    img_f, w = detect.prepare(sc.tb, obs)
    rk, ck = S.pixel_scales(sc)
    npx = sc.native_km / np.sqrt(rk * ck)
    K = int(length_km / (0.5 * sc.native_km)) + 1
    rr, cc = np.nonzero(obs)
    pad = int(30 / min(rk, ck))
    keep = (rr > pad) & (rr < sc.shape[0] - pad) & (cc > pad) & (cc < sc.shape[1] - pad)
    rr, cc = rr[keep], cc[keep]

    def segs(m):
        i = rng.integers(0, rr.size, m); a = rng.uniform(0, np.pi, m)
        s = np.linspace(0, length_km, K)
        R = rr[i, None] + np.outer(np.sin(a), s) / rk; C = cc[i, None] + np.outer(np.cos(a), s) / ck
        return R, C
    R, C = segs(10000)
    res = detect.segment_filter(img_f, w, R, C, native_px=npx)
    v = S.S1._valid(res)
    t = S.trough(res)[v]; sd = res["flank_std"][v]
    edges = np.percentile(sd, np.linspace(0, 100, S.NBINS + 1)[1:-1])
    b = np.digitize(sd, edges)
    med = np.array([np.median(t[b == k]) for k in range(S.NBINS)])
    mad = np.array([max(S.MAD_FLOOR, 1.4826 * np.median(np.abs(t[b == k] - med[k]))) for k in range(S.NBINS)])
    znull = (t - med[b]) / mad[b]
    out = dict(label=label, sensitive_fraction=float(v.mean()), null_z_pct_0p1_1_5=np.percentile(znull, [0.1, 1, 5]).tolist(),
               cloud_classes=cloud.summary(cloud.classify(sc)[0]), curves={})
    Ri, Ci = segs(n)
    for wk in widths:
        for tau in taus:
            zs = []
            for k in range(n):
                r, c = Ri[k], Ci[k]
                r0 = int(np.min(r)) - pad // 2; c0 = int(np.min(c)) - pad // 2; r1 = int(np.max(r)) + pad // 2; c1 = int(np.max(c)) + pad // 2
                if r0 < 0 or c0 < 0 or r1 > sc.shape[0] or c1 > sc.shape[1]:
                    continue
                loc = sc.tb[r0:r1, c0:c1]
                inj = inject.inject_contrail(loc, r - r0, c - c0, np.sqrt(rk * ck), sc.native_km, tau, wk, row_km=rk, col_km=ck)
                o = obs[r0:r1, c0:c1] & (inj >= cloud.OPAQUE_HIGH_K)
                rs = detect.segment_filter(*detect.prepare(inj, o), (r - r0)[None], (c - c0)[None], native_px=npx)
                if not S.S1._valid(rs)[0]:
                    continue
                bb = min(int(np.digitize(rs["flank_std"][0], edges)), S.NBINS - 1)
                zs.append((S.trough(rs)[0] - med[bb]) / mad[bb])
            zs = np.array(zs)
            out["curves"][f"w{wk}_tau{tau}"] = dict(n=int(len(zs)), z_median=float(np.median(zs)) if len(zs) else None,
                                                    p_z_le_m3=float(np.mean(zs <= -3)) if len(zs) else None,
                                                    p_z_le_m5=float(np.mean(zs <= -5)) if len(zs) else None,
                                                    p_z_le_m10=float(np.mean(zs <= -10)) if len(zs) else None,
                                                    p_z_le_m20=float(np.mean(zs <= -20)) if len(zs) else None,
                                                    peak_dT_analytic_K_at_290K=float(inject.contrail_peak_dT(290.0, tau, wk, sc.native_km)))
            print("T4", label, wk, tau, out["curves"][f"w{wk}_tau{tau}"])
    out["null_fp_rates"] = {f"z<=-{k}": float(np.mean(znull <= -k)) for k in (3, 5, 10, 20)}
    return out


def t4():
    out = {}
    sc = eog.read(eog.remote_prefix(15, "201403072006"), bbox=CORRIDOR, cache_dir=CACHE); sc.test_label = True
    out["F15_201403072006_corridor"] = generic_injection(sc, "F15 2014-03-07 20:06 corridor window (TEST)", n=600)
    RES["T4_generic_injection"] = out; save()


def best_orbit(sat, ymd, box=CORRIDOR, hours=("0000", "2359")):
    import urllib.request, re
    xml = urllib.request.urlopen(f"https://globalnightlight.s3.amazonaws.com/?prefix=F{sat}{ymd[:4]}/F{sat}{ymd}&max-keys=200").read().decode()
    stamps = sorted(set(re.findall(r"F%d(%s\d{4})\.night\.OIS\.tir" % (sat, ymd), xml)))
    best = None
    for st in stamps:
        if not (hours[0] <= st[8:12] <= hours[1]):
            continue
        try:
            sc = eog.read(eog.remote_prefix(sat, st), bbox=box, decim=8, layers=("tir", "samples"))
        except Exception:
            continue
        cov = float(sc.valid.mean())
        if best is None or cov > best[1]:
            best = (st, cov)
    return best


def t4b():
    """F16 2016 and 2017 orbits over the corridor box on 7 March (the best-covering orbit of the night)."""
    out = RES.get("T4_generic_injection", {})
    for ymd in ("20160307", "20170307"):
        b = best_orbit(16, ymd)
        if b is None or b[1] < 0.3:
            print("T4b", ymd, "no orbit covering the corridor box", b); continue
        sc = eog.read(eog.remote_prefix(16, b[0]), bbox=CORRIDOR, cache_dir=CACHE); sc.test_label = True
        out[f"F16{b[0]}_corridor"] = generic_injection(sc, f"F16 {b[0]} corridor window, coverage {b[1]:.2f} (TEST)", n=400)
        RES["T4_generic_injection"] = out; save()


def t5(n=600, amps=(1, 2, 3, 5, 8, 12)):
    sc = eog.read(eog.remote_prefix(15, "201403072006"), bbox=CORRIDOR, cache_dir=CACHE)
    rk, ck = S.pixel_scales(sc); npx = sc.native_km / np.sqrt(rk * ck)
    rng = np.random.default_rng(3)
    z0, c0 = detect.point_census(sc.vis, sc.valid, npx)
    rr, cc = np.nonzero(sc.valid & np.isfinite(sc.vis))
    out = dict(vis_dn_pct_50_99=np.nanpercentile(sc.vis, [50, 99]).tolist(), census_points=len(c0),
               valid_area_km2=float(sc.valid.sum() * rk * ck), curves={})
    for a in amps:
        hit = 0; tot = 0
        for k in range(n // 6):
            i = rng.integers(0, rr.size, 6)
            v = sc.vis.copy()
            for j in i:
                v = inject.inject_point(v, rr[j], cc[j], a, npx)
            z, _ = detect.point_census(v[:, :], sc.valid, npx) if k < 3 else (None, None)
            if z is None:
                # local evaluation for speed: recompute on a small window around each injection
                for j in i:
                    r0, c0_ = max(rr[j] - 40, 0), max(cc[j] - 40, 0)
                    zz, _ = detect.point_census(v[r0:rr[j] + 40, c0_:cc[j] + 40], sc.valid[r0:rr[j] + 40, c0_:cc[j] + 40], npx)
                    rad = int(round(npx))
                    w_ = zz[rr[j] - r0 - rad: rr[j] - r0 + rad + 1, cc[j] - c0_ - rad: cc[j] - c0_ + rad + 1]
                    tot += 1; hit += int(np.nanmax(w_) >= 6) if np.isfinite(w_).any() else 0
            else:
                rad = int(round(npx))
                for j in i:
                    w_ = z[rr[j] - rad: rr[j] + rad + 1, cc[j] - rad: cc[j] + rad + 1]
                    tot += 1; hit += int(np.nanmax(w_) >= 6) if np.isfinite(w_).any() else 0
        out["curves"][f"amp{a}DN"] = dict(n=tot, p_detect_z6=hit / max(tot, 1))
        print("T5", a, out["curves"][f"amp{a}DN"])
    RES["T5_point_injection"] = out; save()


def t6():
    """Census rates on F15 orbits of 5-9 March 2014 covering the corridor box (the orbit with the largest coverage)."""
    out = {}
    for day in ("05", "06", "07", "08", "09"):
        best = best_orbit(15, "201403" + day, hours=("1800", "2300"))
        if best is None:
            continue
        sc = eog.read(eog.remote_prefix(15, best[0]), bbox=CORRIDOR, cache_dir=CACHE)
        rk, ck = S.pixel_scales(sc); npx = sc.native_km / np.sqrt(rk * ck)
        obs = cloud.observable(sc)
        zl, A, lin = detect.linear_census(sc.tb, obs, npx, pixel_km=float(np.sqrt(rk * ck)))
        zp, pts = detect.point_census(sc.vis, sc.valid, npx)
        area = float(obs.sum() * rk * ck); varea = float(sc.valid.sum() * rk * ck)
        out[best[0]] = dict(coverage=best[1], linear_n=len(lin), point_n=len(pts), observable_km2=area,
                            linear_per_1e4km2=len(lin) / max(area, 1) * 1e4, point_per_1e4km2=len(pts) / max(varea, 1) * 1e4,
                            cloud=cloud.summary(cloud.classify(sc)[0]),
                            note="2014-03-07 orbit used as background/negative control only; its timing is unknown")
        print("T6", best[0], out[best[0]])
        RES["T6_census"] = out; save()


if __name__ == "__main__":
    todo = sys.argv[1:] or ["T1", "T2", "T3", "T4", "T4b", "T5", "T6"]
    for k in todo:
        print("=====", k, time.strftime("%H:%M:%S"))
        globals()[k.lower()]()
