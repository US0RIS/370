"""Positive-control prediction for the long-range transient of 8 Mar 05:03 UTC (Curtin: HA01 bearing 210 deg;
E06: detected at Perth Canyon 3315 05:03:02.4, SNR 15.3 dB, SEL 121 dB). For a source at distance D along the 210-deg
bearing from HA01, the Portland arrival is t_PC + (d(S,POR) - d(S,PC))/c, c = 1.475-1.490 km/s, +-30 s clock.
Also computed for the 05:14:28 (HA01) / 05:18:16 (3315) weak transient (no bearing given; same bearing assumed: exploratory)."""
import numpy as np, json, math
from p_common import *
from common import T, hms, gc_km
HA01 = (-34.89, 114.15); PC = (-31.8672, 115.0011)
def dest(p, brg, d):
    la1, lo1, b, dd = math.radians(p[0]), math.radians(p[1]), math.radians(brg), d/6371
    la2 = math.asin(math.sin(la1)*math.cos(dd) + math.cos(la1)*math.sin(dd)*math.cos(b))
    lo2 = lo1 + math.atan2(math.sin(b)*math.sin(dd)*math.cos(la1), math.cos(dd) - math.sin(la1)*math.sin(la2))
    return math.degrees(la2), math.degrees(lo2)
tpc = T("2014-03-08 05:03:02") + 0.4
out = []
for D in [100, 250, 500, 750, 1000, 1500, 2000, 2500, 3000, 3500]:
    S = dest(HA01, 210, D); dp, dpc, dha = gc_km(S, STA), gc_km(S, PC), gc_km(S, HA01)
    lo, hi = tpc + (dp - dpc)/1.490 - CLOCK_UNC_S, tpc + (dp - dpc)/1.475 + CLOCK_UNC_S
    out.append(dict(D_km=D, src=[round(S[0], 2), round(S[1], 2)], d_POR=round(dp), d_PC=round(dpc), t_HA01_minus_PC_s=round((dha - dpc)/1.48, 1),
                    POR_window=[hms(min(lo, hi)), hms(max(lo, hi))], POR_t_mid=(lo+hi)/2))
for o in out: print(o)
json.dump(out, open(f"{HERE}/control_0503_prediction.json", "w"), indent=1)
