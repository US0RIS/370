"""Ranges and great-circle path geometry from the 7th arc (20-41 S, E06 arc.py) and from candidate sources of the
01:33 event to Portland 3274, Perth Canyon 3315/3376 and Kimberley 3250. Land crossing tested against a crude
Australian coastline polygon (vertices from memory, +-50 km; sufficient for a blocked/open decision with margin)."""
import numpy as np, json, os, sys
from p_common import *
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
from arc import arc
from matplotlib.path import Path
AUS = Path(np.array([(113.2, -22.0), (114.0, -21.8), (116.7, -20.6), (121.0, -19.5), (122.2, -17.0), (125.0, -14.5), (129.0, -14.9),
    (130.5, -12.3), (136.8, -12.2), (135.9, -15.0), (139.5, -17.4), (141.5, -12.6), (142.5, -10.7), (145.3, -15.0), (146.3, -19.0),
    (149.5, -22.5), (153.2, -25.0), (153.6, -28.2), (152.5, -32.5), (150.2, -36.5), (149.9, -37.6), (146.3, -39.1), (143.5, -38.8),
    (141.0, -38.4), (139.7, -37.2), (138.0, -35.7), (135.9, -34.9), (134.0, -32.9), (131.2, -31.5), (126.0, -32.3), (123.6, -33.9),
    (118.0, -35.1), (115.0, -34.4), (115.7, -31.6), (114.9, -29.0), (113.4, -26.0), (113.2, -22.0)]))
def gc_points(a, b, n=400):
    la1, lo1, la2, lo2 = map(np.radians, (*a, *b))
    p1 = np.array([np.cos(la1)*np.cos(lo1), np.cos(la1)*np.sin(lo1), np.sin(la1)]); p2 = np.array([np.cos(la2)*np.cos(lo2), np.cos(la2)*np.sin(lo2), np.sin(la2)])
    w = np.arccos(np.clip(p1 @ p2, -1, 1)); f = np.linspace(0, 1, n)[:, None]
    p = (np.sin((1-f)*w)*p1 + np.sin(f*w)*p2)/np.sin(w)
    return np.degrees(np.arctan2(p[:, 2], np.hypot(p[:, 0], p[:, 1]))), np.degrees(np.arctan2(p[:, 1], p[:, 0])), 6371*w
STA = {"3274": (-38.53697, 141.24756), "3315": (-31.86722, 115.00113), "3376": (-31.84217, 115.01373), "3250": (-15.48337, 121.251)}
def land_frac(a, b):
    la, lo, r = gc_points(a, b); inside = AUS.contains_points(np.c_[lo, la])
    # ignore the final 60 km at the receiver end (shelf/coast)
    keep = np.linspace(0, r, len(la)) < r - 60
    return float(inside[keep].mean()), float(la.min()), r
A = arc(); A = A[(A[:, 0] >= -41) & (A[:, 0] <= -20)]
out = {"arc": []}
for la, lo in A[::4]:
    row = {"lat": float(la), "lon": float(lo)}
    for s, p in STA.items():
        lf, lmin, r = land_frac((la, lo), p); row[s] = dict(r_km=round(r, 1), land_frac=round(lf, 3), min_lat=round(lmin, 2))
    out["arc"].append(row)
for r in out["arc"]: print(r["lat"], {s: (v["r_km"], v["land_frac"], v["min_lat"]) for s, v in r.items() if s not in ("lat", "lon")})
json.dump(out, open(f"{HERE}/geometry.json", "w"), indent=1)
