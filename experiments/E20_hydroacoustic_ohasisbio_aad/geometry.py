"""E20 task 2: SOFAR paths from the 7th arc (southern end ~43.8 S to 20 S) to each receiver: range, azimuth, bathymetric blockage
(coarse ETOPO1-class grid, fetch_bathy.py), arrival-time windows for an impact (t0 00:19:37-00:40:00) and a sinking/implosion
train (00:20-02:30), and the inter-receiver time-difference signature of a 7th-arc source.
Blockage classes (along-path, excluding 30 km at each end): 'land' if any seafloor >= 0 m; 'blocked' if >= 20 km of path has seafloor
shallower than the local SOFAR axis; 'partial' if seafloor shallower than axis+800 m over >= 20 km (ridge crest reaching the lower
half of the channel); else 'open'. Coarse: 4 km grid, axis climatology, no propagation code. Loss assigned (estimate): open 0-3 dB,
partial 5-15 dB, blocked >= 20 dB (treated as untestable), land: untestable."""
import numpy as np, json, pandas as pd
from common20 import *
from arc45 import arc
A = arc()
def path_class(a, b):
    la, lo, r = gc_path(a, b, 4.0); z = depth_along(la, lo); keep = (r > 30) & (r < r[-1] - 30)
    la, lo, r, z = la[keep], lo[keep], r[keep], z[keep]; ax = sofar_axis(la); dr = 4.0
    land_km = float((z >= 0).sum()*dr); blk_km = float((-z < ax).sum()*dr); par_km = float((-z < ax + 800).sum()*dr)
    zmin = float(-z.max()) if len(z) else np.nan; kmin = int(np.argmax(z)) if len(z) else 0
    cls = "land" if land_km > 0 else ("blocked" if blk_km >= 20 else ("partial" if par_km >= 20 else "open"))
    return cls, dict(land_km=land_km, blocked_km=blk_km, partial_km=par_km, shallowest_m=(round(zmin) if np.isfinite(zmin) else None), shallowest_at=(round(float(la[kmin]), 2), round(float(lo[kmin]), 2)) if len(z) else None)
if __name__ == "__main__":
    rows = []
    for la, lo in A:
        for k, s in REC.items():
            b = (s["lat"], s["lon"]); r = gc_km((la, lo), b); cls, info = path_class((la, lo), b)
            rows.append(dict(arc_lat=la, arc_lon=lo, rec=k, range_km=round(r, 1), az_from_rec=round(azimuth(b, (la, lo)), 1), cls=cls, **{k2: v for k2, v in info.items() if k2 != "shallowest_at"},
                             shallowest_at=str(info["shallowest_at"]),
                             tt_s=round(r/C_MID, 1), impact_first=hms(T("00:19:37") + r/C_HI), impact_last=hms(T("00:40:00") + r/C_LO),
                             implo_first=hms(T("00:20:00") + r/C_HI), implo_last=hms(T("02:30:00") + r/C_LO)))
    df = pd.DataFrame(rows); df.to_csv(f"{HERE}/geometry_paths.csv", index=False)
    # summary per receiver: arc latitudes with open / partial / blocked / land paths
    summ = {}
    for k in REC:
        d = df[df.rec == k]
        summ[k] = {c: [float(d.arc_lat[d.cls == c].min()), float(d.arc_lat[d.cls == c].max()), int((d.cls == c).sum())] if (d.cls == c).any() else None for c in ("open", "partial", "blocked", "land")}
        summ[k]["range_km"] = [float(d.range_km.min()), float(d.range_km.max())]
    # TDOA signature: for each pair of 2014-recording receivers, t_i - t_j along the arc (c=1.482) and the spread due to c in [1.475,1.490]
    pairs = [("SSEIR", "MAD"), ("SWAMS", "SSEIR"), ("SSEIR", "WKER"), ("SWAMS", "MAD"), ("KER14", "SWAMS"), ("CAS14", "KER14"), ("PC3315", "SSEIR"), ("SSEIR", "KIM3250"), ("PC3315", "KIM3250")]
    tdoa = []
    for la, lo in A[::4]:
        row = {"arc_lat": la, "arc_lon": lo}
        for a_, b_ in pairs:
            ra = gc_km((la, lo), (REC[a_]["lat"], REC[a_]["lon"])); rb = gc_km((la, lo), (REC[b_]["lat"], REC[b_]["lon"]))
            row[f"{a_}-{b_}"] = round((ra - rb)/C_MID, 0)
        tdoa.append(row)
    tdf = pd.DataFrame(tdoa); tdf.to_csv(f"{HERE}/tdoa_arc.csv", index=False)
    json.dump(summ, open(f"{HERE}/geometry_summary.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    for k, v in summ.items(): print(f"{k:8s}", v)
    print(tdf.to_string(index=False))
    sel = df[df.arc_lat.isin([-43.75, -40.0, -37.0, -35.0, -33.0, -30.0, -27.0, -24.0, -21.0])]
    print(sel[["arc_lat", "rec", "range_km", "cls", "blocked_km", "partial_km", "shallowest_m", "shallowest_at", "impact_first", "impact_last", "implo_last"]].to_string(index=False))
