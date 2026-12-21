"""Known-position airliners (AMDAR/ACARS/AIREP in the GDAS dumps) over 50S-25N 55-125E on 7-8 Mar 2014:
per-flight tracks, and the flights airborne during the satellite windows that imaged the MH370 corridor
(VIIRS 18:49-19:10, Aqua MODIS 19:01-19:08, DMSP OLS 22:22-22:27; E11). These are positive controls for
aircraft/contrail detectability tests (B6/B11/B12, workstream 2). Output known_aircraft_tracks.csv, sat_window_flights.csv"""
import pandas as pd, numpy as np, glob, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/../../..")
L = []
for f in sorted(glob.glob(f"{ROOT}/data/cache/gdas/csv/*.air*.csv")):
    d = pd.read_csv(f, dtype=str); L.append(d)
d = pd.concat(L)
for c in ["CLAT", "CLON", "CLATH", "CLONH", "DAYS", "HOUR", "MINU", "SECO", "FLVL", "IALT", "PSAL", "TMDB", "WDIR", "WSPD"]:
    d[c] = pd.to_numeric(d[c], errors="coerce")
d["lat"] = d.CLATH.fillna(d.CLAT); d["lon"] = d.CLONH.fillna(d.CLON)
d["t"] = (d.DAYS - 7)*86400 + d.HOUR*3600 + d.MINU.fillna(0)*60 + d.SECO.fillna(0)
d["alt_m"] = d.FLVL.fillna(d.IALT).fillna(d.PSAL)
d["flight"] = d.ACID.where(d.ACID.notna() & (d.ACID != "MISSING"), d.RPID)
d = d[d.lat.between(-50, 25) & d.lon.between(55, 125)].drop_duplicates(["flight", "t", "lat", "lon"])
d = d.sort_values(["flight", "t"])
d[["mtype", "flight", "RPID", "ACRN", "t", "DAYS", "HOUR", "MINU", "lat", "lon", "alt_m", "TMDB", "WDIR", "WSPD", "BORG"]].to_csv(f"{HERE}/known_aircraft_tracks.csv", index=False)
W = {"VIIRS_1849_1910": (18*3600+49*60, 19*3600+10*60), "MODIS_1901_1908": (19*3600+1*60, 19*3600+8*60), "DMSP_2222_2227": (22*3600+22*60, 22*3600+27*60)}
rows = []
for name, (a, b) in W.items():
    for fl, g in d.groupby("flight"):
        g = g.sort_values("t")
        if g.t.min() <= b + 1800 and g.t.max() >= a - 1800 and len(g) >= 2:
            tm = (a + b)/2
            if g.t.min() <= tm <= g.t.max():
                la = np.interp(tm, g.t, g.lat); lo = np.interp(tm, g.t, g.lon); mode = "interp"
            else:
                k = g.iloc[[0, 1]] if tm < g.t.min() else g.iloc[[-2, -1]]; mode = "extrap"
                dt = k.t.iloc[1]-k.t.iloc[0]
                if dt <= 0: continue
                la = k.lat.iloc[0] + (k.lat.iloc[1]-k.lat.iloc[0])*(tm-k.t.iloc[0])/dt; lo = k.lon.iloc[0] + (k.lon.iloc[1]-k.lon.iloc[0])*(tm-k.t.iloc[0])/dt
            gap = float(np.min(np.abs(g.t - tm))/60)
            rows.append(dict(window=name, flight=fl, n=len(g), t_first=g.t.min()/3600, t_last=g.t.max()/3600, lat_mid=round(la, 3), lon_mid=round(lo, 3),
                             mode=mode, nearest_report_min=round(gap, 1), alt_m_median=g.alt_m.median()))
s = pd.DataFrame(rows); s.to_csv(f"{HERE}/sat_window_flights.csv", index=False)
print(d.flight.nunique(), "flights;", len(d), "reports"); print(s.to_string())
