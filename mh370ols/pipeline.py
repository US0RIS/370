"""End-to-end processing of delivered OLS files (FREEZE.md order of operations).

  python -m mh370ols process <files...> --out <dir> [--ephem f16.cdf] [--ensemble e02|path.npz]
                                                   [--bbox lon0 lat0 lon1 lat1] [--n-null 1000] [--test]

Order per scene: decode -> QC (coastline, sample-layer residual) -> cloud classes -> S4 census -> projection of the
ensemble -> random-segment null -> translation null -> injection-recovery -> (only then) S1 target statistic ->
soft update -> S3 -> exports. With two target scenes (F16 + F17): S2. Every step is time-stamped in run_log.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import time

import numpy as np

from . import cloud, coast, detect, ensemble as E, export, geometry as g, stats as S
from .formats import load

TARGETS = {16: (E.T0_2014 + 22 * 3600 + 15 * 60, E.T0_2014 + 22 * 3600 + 35 * 60),
           17: (E.T0_2014 + 23 * 3600 + 15 * 60, E.T0_2014 + 23 * 3600 + 35 * 60)}
DEFAULT_BBOX = (70.0, -45.0, 115.0, 5.0)


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def find_ephem(scene, root="."):
    """SSJ CDF for the scene's satellite and day, if cached in data/cache/dmsp_eph."""
    d = os.path.join(root, "data/cache/dmsp_eph")
    t_ref = scene.meta.get("t_start")
    if t_ref is None and "file_stamp_utc" in scene.meta:
        t_ref = (np.datetime64(scene.meta["file_stamp_utc"]) - np.datetime64("1970-01-01")) / np.timedelta64(1, "s")
    if t_ref is None:
        return None
    day = str(np.datetime64(int(t_ref), "s"))[:10].replace("-", "")
    for name in (f"f{scene.sat}_{day}.cdf", f"f{scene.sat}.cdf"):
        p = os.path.join(d, name)
        if os.path.exists(p):
            e = g.Ephemeris.from_ssj_cdf(p, t_ref - 1800, t_ref + 2 * 3600)
            if len(e.t) > 100:
                return e
    # second source: E14's SSM/I-FCDR-derived ephemeris (2014-03-07 only; covers F15)
    p = os.path.join(root, f"data/cache/e14/f{scene.sat}_eph_{day}.npz")
    if os.path.exists(p) and day == "20140307":
        e = g.Ephemeris.from_npz_2014(p)
        m = (e.t > t_ref - 1800) & (e.t < t_ref + 2 * 3600)
        if m.sum() > 100:
            return g.Ephemeris(e.t[m], e.lat[m], e.lon[m], e.alt[m], e.source)
    return None


def is_target(scene):
    if scene.sat not in TARGETS or scene.test_label:
        return False
    t = scene.time if scene.time is not None else None
    if t is None:
        return False
    a, b = TARGETS[scene.sat]
    tt = t[np.isfinite(t)]
    return bool(tt.size and (tt.min() < b) and (tt.max() > a))


def process(paths, out, ensemble="e02", ephem=None, bbox=None, n_null=1000, n_random=10000, n_inj=200,
            test=False, root=".", seed=0, standin=None, subset=None, log=print):
    os.makedirs(out, exist_ok=True)
    runlog = dict(started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), inputs=[], scenes=[], errors=[],
                  freeze_sha256=_sha(os.path.join(root, "experiments/E16_ols_pipeline/FREEZE.md"))
                  if os.path.exists(os.path.join(root, "experiments/E16_ols_pipeline/FREEZE.md")) else None)
    for p in paths:
        runlog["inputs"].append(dict(path=p, sha256=_sha(p) if os.path.exists(p) else "remote"))
    eph_arg = g.Ephemeris.from_ssj_cdf(ephem) if isinstance(ephem, str) and ephem.endswith(".cdf") else ephem
    scenes, errors = load(paths, bbox=bbox or DEFAULT_BBOX, ephem=None)
    runlog["errors"] = [dict(file=a, error=b) for a, b in errors]
    for e in errors:
        log(f"ERROR {e[0]}: {e[1]}")
    if ensemble == "e02":
        ens = E.Ensemble.from_e02(root, seed=seed)
    elif ensemble:
        ens = E.Ensemble.from_npz(ensemble)
    else:
        ens = None
    s1s = {}
    for sc in scenes:
        sc.test_label = sc.test_label or test
        tag = ("TEST_" if sc.test_label else "") + sc.name.replace(".", "_")
        rec = dict(name=sc.name, tag=tag, kind=sc.kind, sat=sc.sat, resolution=sc.resolution, shape=list(sc.shape),
                   meta={k: v for k, v in sc.meta.items() if k not in ("header",)}, steps=[])
        step = lambda m: (rec["steps"].append((time.strftime("%H:%M:%S", time.gmtime()), m)), log(f"[{tag}] {m}"))
        # ephemeris / times
        eph = sc.ephem or eph_arg or find_ephem(sc, root)
        if sc.kind == "grid" and eph is not None:
            from .formats import eog
            eog.attach_times(sc, eph)
            step(f"pixel times from {eph.source}; sample residual {sc.meta.get('sample_residual_pct_5_50_95')}")
        sc.ephem = eph
        tgt = is_target(sc)
        rec["is_target"] = tgt
        if not tgt:
            sc.test_label = True
            tag = "TEST_" + sc.name.replace(".", "_") if not tag.startswith("TEST_") else tag
            rec["tag"] = tag
        # QC
        st_px = sc.native_km / np.sqrt(np.prod(S.pixel_scales(sc)))
        rec["coast_check"] = coast.check(sc, native_px=st_px, root=root)
        step(f"coastline check {rec['coast_check']}")
        cls, Tc, sd = cloud.classify(sc)
        rec["cloud_classes"] = cloud.summary(cls)
        # S4 census
        obs = cloud.observable(sc)
        zl, A, lin = detect.linear_census(sc.tb, obs, st_px, pixel_km=float(np.sqrt(np.prod(S.pixel_scales(sc)))))
        pts = []
        if sc.vis is not None:
            zp, pts = detect.point_census(sc.vis, sc.valid, st_px)
        area_km2 = float(obs.sum() * np.prod(S.pixel_scales(sc)))
        rec["census"] = dict(linear_n=len(lin), point_n=len(pts), observable_area_km2=area_km2,
                             linear_per_1e4km2=len(lin) / area_km2 * 1e4 if area_km2 else None,
                             point_per_1e4km2=len(pts) / max(float(sc.valid.sum() * np.prod(S.pixel_scales(sc))), 1) * 1e4)
        export.write_geojson(os.path.join(out, f"{tag}_census.geojson"),
                             export.census_features(sc, lin, "linear_cold") + export.census_features(sc, pts, "point_vis"),
                             dict(test=sc.test_label, scene=sc.name))
        step(f"census: {len(lin)} linear (z<=-5), {len(pts)} point (z>=6) over {area_km2:.0f} km2 observable")
        export.write_geotiff(os.path.join(out, f"{tag}_tb.tif"), sc, sc.tb)
        export.write_geotiff(os.path.join(out, f"{tag}_linear_z.tif"), sc, zl)
        # ensemble projection + S1
        if ens is not None and eph is not None:
            e_use = ens
            if standin is not None:
                e_use = standin(ens, sc)
            tw = (np.nanmin(sc.time), np.nanmax(sc.time)) if sc.time is not None else None
            if tw is None or not np.isfinite(tw[0]):
                step("no pixel times: S1 skipped")
            else:
                pr = E.project(e_use, eph, tw, native_km=sc.native_km)
                if subset is not None:   # S1-loc (FREEZE): pre-registered subset of draws only
                    idx = np.load(subset) if isinstance(subset, str) else np.asarray(subset)
                    pr = {k: (v[idx] if isinstance(v, np.ndarray) and v.shape[:1] == (e_use.n,) else v) for k, v in pr.items()}
                    rec["subset"] = dict(file=str(subset), n=int(len(idx)))
                frac_in = float(np.mean(pr["inside_swath"]))
                rec["posterior_in_scene"] = frac_in
                step(f"projection: {frac_in:.3f} of draws scanned inside the swath during the scene")
                if frac_in > 0.05:
                    s1 = S.S1(sc, pr, seed=seed, n_random=n_random, n_null=n_null, log=lambda m: step(m))
                    try:
                        s1.build_random_null(); s1.build_translation_null(); inj = s1.injection_recovery(n_inj=n_inj)
                        res = s1.target()
                        fac, d = s1.soft_update(0.3)
                        w = np.asarray(pr["w"]); dmean = float(np.sum(w * d) / np.sum(w))
                        res["posterior_mean_d_tau0.3_w0.1"] = dmean
                        res["uninformative"] = bool(dmean < 0.2)
                        res["decision"] = ("CANDIDATE (p<0.005; run FREEZE §5 checks)" if res["p"] < 0.005
                                           else ("UNINFORMATIVE" if dmean < 0.2 else "NULL"))
                        res["injection"] = {str(wk): {str(tk): v for tk, v in vv.items()} for wk, vv in inj.items()}
                        rec["S1"] = res
                        order = np.argsort(np.nan_to_num(s1.z, nan=99))
                        top = [int(j) for j in order[:50] if np.isfinite(s1.z[j])]
                        export.write_geojson(os.path.join(out, f"{tag}_S1_ranked_segments.geojson"),
                                             export.segment_features(pr, s1.z, top, dict(bin=s1.bin)),
                                             dict(test=sc.test_label, G=res["G"], p=res["p"], z_star=res["z_star"]))
                        export.write_geojson(os.path.join(out, f"{tag}_posterior_segments.geojson"),
                                             export.segment_features(pr, s1.z, range(0, pr["seg_lat"].shape[0], 10)),
                                             dict(test=sc.test_label, note="every 10th draw"))
                        np.savez_compressed(os.path.join(out, f"{tag}_S1_arrays.npz"), z=s1.z, bin=s1.bin, G_null=s1.G_null,
                                            weight_factor=fac, d=d, t_scan=pr["t_scan"], app_lat=pr["app_lat"],
                                            app_lon=pr["app_lon"], fl=pr["fl"])
                        export.quicklook(os.path.join(out, f"{tag}_quicklook.png"), sc, pr, s1.z, top,
                                         title=f"{sc.name}  S1 G={res['G']:.2f} p={res['p']:.3f} ({res['decision']})",
                                         census=lin, label_test=sc.test_label)
                        np.savez_compressed(os.path.join(out, f"{tag}_detection_map_tau0.3_w0.1.npz"), **S.detection_map(s1))
                        s3 = S.s3_point(sc, pr, s1)
                        rec["S3"] = {k: v for k, v in s3.items() if k != "z"}
                        s1s[sc.sat] = s1
                    except ValueError as ex:
                        step(f"S1 not computed: {ex}")
                        rec["S1"] = dict(status=f"not computed: {ex}")
        if "S1" not in rec:
            export.quicklook(os.path.join(out, f"{tag}_quicklook.png"), sc, None, title=sc.name, census=lin,
                             label_test=sc.test_label)
        runlog["scenes"].append(rec)
    if 16 in s1s and 17 in s1s:
        runlog["S2"] = S.s2_joint(s1s[16], s1s[17])
        log(f"S2 joint: {runlog['S2']}")
    runlog["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(os.path.join(out, "run_log.json"), "w") as f:
        json.dump(runlog, f, indent=1, default=export._js)
    return runlog
