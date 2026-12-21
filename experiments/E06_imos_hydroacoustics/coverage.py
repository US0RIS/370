"""Fraction of impact origin times (00:19:37-00:40:00, 10-s grid) whose arrival (c=1.482 km/s) falls inside a recording."""
import numpy as np, pandas as pd
from common import *
from arc import arc
R = pd.read_csv(f"{HERE}/recordings.csv"); R["t0"] = [T(s[:19]) + float("0." + s[20:]) for s in R.utc_start]; R["t1"] = R.t0 + R.dur_s
def inrec(sids, t): g = R[R.sid.isin(sids)]; return ((g.t0.values <= t) & (g.t1.values >= t + 10)).any()
t0s = np.arange(T("2014-03-08 00:19:37"), T("2014-03-08 00:40:00"), 10)
print("lat   PC(3315+3376)  KIM   both")
for la, lo in arc()[::4]:
    rp = gc_km((la, lo), STA["3376"]); rk = gc_km((la, lo), STA["3250"])
    pc = np.array([inrec([3315, 3376], t + rp/1.482) for t in t0s]); k = np.array([inrec([3250], t + rk/1.482) for t in t0s])
    print(f"{la:6.2f} {pc.mean():6.2f} {k.mean():6.2f} {(pc & k).mean():6.2f}")
