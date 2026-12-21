"""E20: arrival-time location of the ~01:33 UTC event (E06) and predicted arrivals at the OHASISBIO / AAD receivers.
Inputs (from E06, not re-measured here): onset 3315 (Perth Canyon) 01:33:39.7, onset 3250 (Kimberley) 01:32:48.0 (E06 own picks,
+-1 s pick, clocks < 1 s); Curtin (2014, secondary) HA01 - PC = +66 +- 4 s and HA01 bearing 301.6 deg (HA01 data restricted).
Grid search (0.1 deg) over 10 N-45 S, 40-125 E with c in {1.475,1.482,1.490} km/s; misfit = sum of squared TDOA residuals / sigma^2
(sigma 3 s for PC-KIM, 4 s for HA01-PC), optional bearing term (sigma 1.5 deg). No OHASISBIO/AAD waveform was available, so these
receivers are used only to PREDICT arrival times for a future check (output event0133_predictions.csv)."""
import numpy as np, pandas as pd, json
from common20 import *
from geometry import path_class
tPC, tKIM = T("01:33:39.7"), T("01:32:48.0")
lat = np.arange(10, -45.01, -0.1); lon = np.arange(40, 125.01, 0.1); LA, LO = np.meshgrid(lat, lon, indexing="ij")
def dist(p):
    la1, lo1 = np.radians(LA), np.radians(LO); la2, lo2 = np.radians(p[0]), np.radians(p[1])
    return 6371*np.arccos(np.clip(np.sin(la1)*np.sin(la2) + np.cos(la1)*np.cos(la2)*np.cos(lo1-lo2), -1, 1))
dPC = dist((REC["PC3315"]["lat"], REC["PC3315"]["lon"])); dK = dist((REC["KIM3250"]["lat"], REC["KIM3250"]["lon"])); dH = dist((REC["HA01"]["lat"], REC["HA01"]["lon"]))
# bearing from HA01 to each grid point
la1, lo1 = np.radians(REC["HA01"]["lat"]), np.radians(REC["HA01"]["lon"]); la2, lo2 = np.radians(LA), np.radians(LO)
az = (np.degrees(np.arctan2(np.sin(lo2-lo1)*np.cos(la2), np.cos(la1)*np.sin(la2) - np.sin(la1)*np.cos(la2)*np.cos(lo2-lo1))) + 360) % 360
out = {}
for c in (C_LO, C_MID, C_HI):
    r1 = (dPC - dK)/c - (tPC - tKIM); r2 = (dH - dPC)/c - 66.0
    for lab, J in (("tdoa_only", (r1/3)**2 + (r2/4)**2), ("tdoa+bearing", (r1/3)**2 + (r2/4)**2 + ((az - 301.6 + 180) % 360 - 180)**2/1.5**2)):
        k = np.unravel_index(np.argmin(J), J.shape); ok = J < J[k] + 2.3
        out[f"{lab}_c{c}"] = dict(lat=round(float(LA[k]), 2), lon=round(float(LO[k]), 2), chi2=round(float(J[k]), 2),
                                  lat_range=[round(float(LA[ok].min()), 1), round(float(LA[ok].max()), 1)], lon_range=[round(float(LO[ok].min()), 1), round(float(LO[ok].max()), 1)],
                                  az_from_HA01=round(float(az[k]), 1), origin=hms(tPC - dPC[k]/c))
# uniqueness: connected regions with chi2 < 2.3 for TDOA-only at c = 1.482
from scipy import ndimage
r1 = (dPC - dK)/C_MID - (tPC - tKIM); r2 = (dH - dPC)/C_MID - 66.0; J = (r1/3)**2 + (r2/4)**2
lab_, n_ = ndimage.label(J < 2.3); regions = []
for i in range(1, n_ + 1):
    m = lab_ == i; k = np.unravel_index(np.argmin(np.where(m, J, np.inf)), J.shape)
    regions.append(dict(lat=round(float(LA[k]), 1), lon=round(float(LO[k]), 1), chi2=round(float(J[k]), 2), npix=int(m.sum()), az_from_HA01=round(float(az[k]), 1)))
out["tdoa_only_regions_c1.482"] = regions
for k, v in out.items(): print(k, v)
best = out["tdoa+bearing_c1.482"]; src = (best["lat"], best["lon"]); t0 = T(best["origin"])
rows = []
for k, s in REC.items():
    r = gc_km(src, (s["lat"], s["lon"])); cls, info = path_class(src, (s["lat"], s["lon"]))
    rows.append(dict(rec=k, range_km=round(r), path=cls, shallowest_m=info["shallowest_m"], pred_arrival=hms(t0 + r/C_MID), pred_lo=hms(t0 + r/C_HI), pred_hi=hms(t0 + r/C_LO)))
# alternative hypothesis: arc point where the HA01 bearing crosses the arc (E06: 26.7 S), emission timed from the PC onset
from arc45 import arc
A = arc(); arcpt = min(A, key=lambda p: abs(p[0] + 26.7))
t0a = tPC - gc_km(tuple(arcpt), (REC["PC3315"]["lat"], REC["PC3315"]["lon"]))/C_MID
for k, s in REC.items():
    r = gc_km(tuple(arcpt), (s["lat"], s["lon"])); cls, _ = path_class(tuple(arcpt), (s["lat"], s["lon"]))
    rows.append(dict(rec=k + "@arc26.7S", range_km=round(r), path=cls, pred_arrival=hms(t0a + r/C_MID)))
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/event0133_predictions.csv", index=False); print(df.to_string(index=False))
json.dump(dict(fits=out, arc_hypothesis=dict(lat=float(arcpt[0]), lon=float(arcpt[1]), origin=hms(t0a))), open(f"{HERE}/event0133_locate.json", "w"), indent=1)
