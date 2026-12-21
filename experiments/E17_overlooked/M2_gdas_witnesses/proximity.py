"""Potential witnesses in the original GTS report stream (GDAS dumps, 7 Mar 09Z - 8 Mar 09Z):
ships (NC001001 manned ship SYNOP, NC001013 BUFR ship), aircraft (NC004001 AIREP, 004002 PIREP, 004003 AMDAR,
004004 MDCRS/ACARS, 004006 other aircraft). For an E02 mixture posterior (LNAV .56, CTT .39, CTH .05) the aircraft
position is interpolated at each report time; 18:22:12-19:41 is a straight line from the last radar fix (6.58N 96.34E,
10 NM beyond MEKAR) to each path's 19:41 point (assumption: no turns; the E05 two-turn routes stay within ~150 km of it).
Outputs witness_candidates.csv and proximity.json."""
import numpy as np, pandas as pd, glob, json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/../../..")
rng = np.random.default_rng(17)
def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    a = np.sin((la2-la1)/2)**2 + np.cos(la1)*np.cos(la2)*np.sin((lo2-lo1)/2)**2
    return 2*6371*np.arcsin(np.sqrt(np.clip(a, 0, 1)))
# ---- posterior paths (seconds after 2014-03-07 00:00 UTC)
LA, LO = [], []
for mode, w in [("LNAV", .56), ("CTT", .39), ("CTH", .05)]:
    d = np.load(f"{ROOT}/experiments/E02_path_ensemble/out/{mode}_samples.npz")
    k = rng.choice(d["lat"].shape[1], int(2000*w), replace=False)
    LA.append(d["lat"][:7, k]); LO.append(d["lon"][:7, k]); tt = d["times"][:7]
LA = np.hstack(LA); LO = np.hstack(LO)
T0 = 18*3600 + 22*60 + 12; R0 = (6.58, 96.34)
tk = np.concatenate([[T0], tt]); LAk = np.vstack([np.full(LA.shape[1], R0[0]), LA]); LOk = np.vstack([np.full(LA.shape[1], R0[1]), LO])
def pos(t):
    i = np.clip(np.searchsorted(tk, t) - 1, 0, len(tk)-2); f = (t - tk[i])/(tk[i+1]-tk[i])
    return LAk[i] + f*(LAk[i+1]-LAk[i]), LOk[i] + f*(LOk[i+1]-LOk[i])
END_LA, END_LO = LA[6], LO[6]
# ---- reports
rows = []
for f in sorted(glob.glob(f"{ROOT}/data/cache/gdas/csv/*.csv")):
    typ = f.split(".")[-2]
    if typ == "adpsfc": continue
    d = pd.read_csv(f, dtype=str); d["src"] = os.path.basename(f); rows.append(d)
d = pd.concat(rows)
for c in ["CLAT", "CLON", "CLATH", "CLONH", "DAYS", "HOUR", "MINU", "FLVL", "IALT", "PSAL", "HOVI"]: d[c] = pd.to_numeric(d[c], errors="coerce")
d["lat"] = d.CLATH.fillna(d.CLAT); d["lon"] = d.CLONH.fillna(d.CLON)
d["t"] = (d.DAYS - 7)*86400 + d.HOUR*3600 + d.MINU.fillna(0)*60
d["alt_m"] = d.FLVL.fillna(d.IALT).fillna(d.PSAL)
d["kind"] = d.mtype.map({"NC001001": "ship", "NC001013": "ship", "NC001002": "drifting_buoy", "NC001003": "moored_buoy",
                         "NC004001": "AIREP", "NC004002": "PIREP", "NC004003": "AMDAR", "NC004004": "ACARS", "NC004006": "aircraft_other"})
d = d[d.kind.notna() & d.lat.between(-50, 20) & d.lon.between(55, 125)]
d["id"] = d.RPID.fillna("") + "|" + d.ACID.fillna("") + "|" + d.ACRN.fillna("")
d = d.drop_duplicates(["kind", "id", "t", "lat", "lon"])
out = []
win = (T0, tt[6])
for _, r in d[d.t.between(*win)].iterrows():
    la, lo = pos(r.t); dist = hav(la, lo, r.lat, r.lon)
    out.append(dict(kind=r.kind, id=r["id"], t_utc=f"{int(r.t//3600)%24:02d}:{int(r.t%3600//60):02d}", t=r.t, lat=r.lat, lon=r.lon,
                    alt_m=r.alt_m, dmin_km=float(dist.min()), dmed_km=float(np.median(dist)),
                    f50=float((dist < 50).mean()), f100=float((dist < 100).mean()), f200=float((dist < 200).mean())))
o = pd.DataFrame(out)
# ship / buoy proximity to end point, reports 21:00-03:00 (ships move <= ~40 km in +-2 h)
e = []
for _, r in d[d.kind.isin(["ship", "drifting_buoy", "moored_buoy"]) & d.t.between(21*3600, 27*3600)].iterrows():
    dist = hav(END_LA, END_LO, r.lat, r.lon)
    e.append(dict(kind=r.kind, id=r["id"], t=r.t, lat=r.lat, lon=r.lon, dmin_end_km=float(dist.min()),
                  dmed_end_km=float(np.median(dist)), f_end50=float((dist < 50).mean()), f_end100=float((dist < 100).mean())))
e = pd.DataFrame(e)
o.sort_values("dmin_km").to_csv(f"{HERE}/witness_candidates_track.csv", index=False)
e.sort_values("dmin_end_km").to_csv(f"{HERE}/witness_candidates_endpoint.csv", index=False)
summ = {"n_reports_in_region_window": {k: int(v) for k, v in d[d.t.between(*win)].kind.value_counts().items()},
        "n_track_reports_within_200km_of_any_path": {k: int(v) for k, v in o[o.dmin_km < 200].kind.value_counts().items()},
        "max_f100_any_report": float(o.f100.max()) if len(o) else 0.0,
        "posterior_frac_paths_within_100km_of_some_report": None}
# fraction of posterior paths that came within 100 km of ANY report (simultaneous)
hit = np.zeros(LA.shape[1], bool)
for _, r in d[d.t.between(*win)].iterrows():
    la, lo = pos(r.t); hit |= hav(la, lo, r.lat, r.lon) < 100
summ["posterior_frac_paths_within_100km_of_some_report"] = float(hit.mean())
hitk = {}
for k in ["ship", "AMDAR", "AIREP", "ACARS", "aircraft_other", "drifting_buoy"]:
    h = np.zeros(LA.shape[1], bool)
    for _, r in d[d.t.between(*win) & (d.kind == k)].iterrows():
        la, lo = pos(r.t); h |= hav(la, lo, r.lat, r.lon) < 100
    hitk[k] = float(h.mean())
summ["posterior_frac_within_100km_by_kind"] = hitk
summ["endpoint_nearest_ship_km_median_over_reports"] = float(e[e.kind == "ship"].dmin_end_km.min()) if len(e) else None
summ["endpoint_frac_paths_with_ship_within_100km"] = None
if len(e):
    hs = np.zeros(LA.shape[1], bool)
    for _, r in d[(d.kind == "ship") & d.t.between(21*3600, 27*3600)].iterrows(): hs |= hav(END_LA, END_LO, r.lat, r.lon) < 100
    summ["endpoint_frac_paths_with_ship_within_100km"] = float(hs.mean())
json.dump(summ, open(f"{HERE}/proximity.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
print(o.sort_values("dmin_km").head(25).to_string())
print(e.sort_values("dmin_end_km").head(10).to_string())
