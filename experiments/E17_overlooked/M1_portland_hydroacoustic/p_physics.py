"""Expected received SEL at Portland 3274 from 7th-arc impact / implosion scenarios, using the E06 source models
(physics.scenario_sel, tl) unchanged. Receiver-site loss for the 159 m shelf site: 10-30 dB (estimate, same as the E06
Kimberley shelf value). Path loss beyond TL for 31-41 S (deep-water paths south of Australia, crossing the SE Indian
Ridge whose crest lies below the SOFAR axis): 0-5 dB (estimate). Arc points <= 29 S: path crosses SW Australia (blocked)."""
import numpy as np, pandas as pd, json
from p_common import *
import physics as P
from arc import arc
from common import gc_km, T, hms
SITE = (10, 30); PATH = (0, 5)
sc = P.scenario_sel()
A = arc(); A = A[(A[:, 0] >= -41) & (A[:, 0] <= -20)]
rows = []
for la, lo in A[::2]:
    r = gc_km((la, lo), STA); TL = P.tl(r); blocked = la > -30.5
    row = dict(lat=la, lon=lo, range_km=round(r), blocked=blocked, imp_first=hms(T("2014-03-08 00:19:37") + r/1.490), imp_last=hms(T("2014-03-08 00:40:00") + r/1.475),
               implo_last=hms(T("2014-03-08 01:40:00") + r/1.475), TL=round(TL, 1))
    for (kind, lab), (s, _) in sc.items():
        row[f"{kind}_{lab}"] = round(s - TL - np.mean(PATH) - np.mean(SITE), 1) if not blocked else np.nan
        if lab == "central": row[f"{kind}_central_best"] = round(s - TL - PATH[0] - SITE[0], 1) if not blocked else np.nan
    rows.append(row)
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/physics_table.csv", index=False)
print(df.to_string(index=False))
