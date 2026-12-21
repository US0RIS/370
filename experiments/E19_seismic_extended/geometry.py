"""E19 geometry: every vertical-channel station that EarthScope lists for 7-9 Mar 2014 in 80S-12N, 30-160E
(stations_query.txt) is screened against the 7th arc (E06 arc_7th.csv, BTO 18,400 us at 00:19:37, 20-42 S).

Per station: distance to the nearest coast (Natural Earth 50 m land), great-circle range to every arc point,
fraction of each great-circle path over land excluding the final `END_KM` km at the station end (the T-to-P/S
conversion segment), and the land segment length at the station end (used for the travel-time land leg).
Output: geometry_stations.csv (one row per station), geometry_paths.npz (per station x arc point).
Selection rule (pre-registered in FREEZE.md): see `select()`."""
import os, numpy as np, pandas as pd
import cartopy.io.shapereader as shpreader
from shapely.geometry import Point, LineString
from shapely.ops import unary_union
from shapely import prepared
import shapely
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
END_KM = 150.0
ARC = np.loadtxt(f"{ROOT}/experiments/E06_imos_hydroacoustics/arc_7th.csv", delimiter=",", skiprows=1)
ARC = ARC[(ARC[:, 0] >= -42) & (ARC[:, 0] <= -20)]
R = 6371.0

def gc_points(a, b, n=600):
    la1, lo1, la2, lo2 = map(np.radians, (*a, *b))
    p1 = np.array([np.cos(la1) * np.cos(lo1), np.cos(la1) * np.sin(lo1), np.sin(la1)])
    p2 = np.array([np.cos(la2) * np.cos(lo2), np.cos(la2) * np.sin(lo2), np.sin(la2)])
    w = np.arccos(np.clip(p1 @ p2, -1, 1)); f = np.linspace(0, 1, n)[:, None]
    p = (np.sin((1 - f) * w) * p1 + np.sin(f * w) * p2) / np.sin(w)
    return np.degrees(np.arctan2(p[:, 2], np.hypot(p[:, 0], p[:, 1]))), np.degrees(np.arctan2(p[:, 1], p[:, 0])), R * w

def gcd(la1, lo1, la2, lo2):
    p1, p2 = np.radians(la1), np.radians(la2); dl = np.radians(np.asarray(lo2) - lo1)
    return R * np.arccos(np.clip(np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(dl), -1, 1))

_land = None
def land():
    global _land
    if _land is None:
        geoms = list(shpreader.Reader(shpreader.natural_earth(resolution="50m", category="physical", name="land")).geometries())
        u = unary_union(geoms); _land = (u, prepared.prep(u))
    return _land

def stations():
    df = pd.read_csv(f"{HERE}/stations_query.txt", sep="|", comment=None)
    df.columns = [c.strip().lstrip("#").strip() for c in df.columns]
    df = df.rename(columns={"Network": "net", "Station": "sta", "Location": "loc", "Channel": "cha", "Latitude": "lat", "Longitude": "lon", "SampleRate": "sps"})
    df["loc"] = df["loc"].fillna("").astype(str).str.replace("nan", "")
    return df

def path_props(sla, slo):
    u, pu = land(); shapely.prepare(u)
    rng = np.empty(len(ARC)); lf = np.empty(len(ARC)); leg = np.empty(len(ARC))
    for i, (la, lo) in enumerate(ARC):
        pla, plo, r = gc_points((la, lo), (sla, slo)); s = np.linspace(0, r, len(pla))
        inside = shapely.contains_xy(u, plo, pla)
        keep = s < r - END_KM
        lf[i] = inside[keep].mean() if keep.any() else 0.0
        # land leg at the station end: from the last water sample to the station
        wet = np.where(~inside)[0]
        leg[i] = (r - s[wet[-1]]) if len(wet) else r
        rng[i] = r
    return rng, lf, leg

if __name__ == "__main__":
    df = stations()
    g = df.groupby(["net", "sta"]).agg(lat=("lat", "first"), lon=("lon", "first"),
                                     chans=("cha", lambda x: ",".join(sorted(set(x)))),
                                     locs=("loc", lambda x: ",".join(sorted(set(map(str, x)))))).reset_index()
    u, pu = land()
    coast = u.boundary
    rows, P = [], {}
    for _, r in g.iterrows():
        d_coast_deg = coast.distance(Point(r.lon, r.lat)); dkm = d_coast_deg * 111.2 * max(np.cos(np.radians(r.lat)), 0.2)
        dmin = gcd(r.lat, r.lon, ARC[:, 0], ARC[:, 1]).min()
        row = dict(net=r.net, sta=r.sta, lat=r.lat, lon=r.lon, chans=r.chans, locs=r.locs, coast_km_approx=round(dkm, 1), arc_min_km=round(dmin))
        if dmin <= 6500:
            rng, lf, leg = path_props(r.lat, r.lon)
            P[f"{r.net}.{r.sta}"] = dict(rng=rng, lf=lf, leg=leg)
            ok = lf < 0.02
            row.update(arc_max_km=round(rng.max()), n_open=int(ok.sum()), n_arc=len(ARC),
                       open_lat_min=float(ARC[ok, 0].min()) if ok.any() else np.nan, open_lat_max=float(ARC[ok, 0].max()) if ok.any() else np.nan,
                       land_leg_km_median=round(float(np.median(leg)), 1), landfrac_max=round(float(lf.max()), 3))
        rows.append(row)
    out = pd.DataFrame(rows).sort_values("arc_min_km"); out.to_csv(f"{HERE}/geometry_stations.csv", index=False)
    np.savez(f"{HERE}/geometry_paths.npz", arc=ARC, **{k + "__" + kk: vv for k, v in P.items() for kk, vv in v.items()})
    pd.set_option("display.width", 250); print(out[out.arc_min_km <= 6500].to_string(index=False))
