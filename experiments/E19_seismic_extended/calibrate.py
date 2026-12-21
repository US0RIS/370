"""Station transfer D_k (dB): received 3-8 Hz excess energy (counts^2 s) at station k per unit T-phase energy source level
in the water (dB re 1 uPa^2 s m^2, E06 scale), after E06 transmission loss and estimated bathymetric blockage:
    D_k,e = S_k,e - [ESL_eq(Mw_e) - TL(r_k,e) - block_k,e]
ESL_eq(Mw) = ESL_anchor + 15 (Mw - Mw_anchor)  (T-phase energy ~ seismic moment; ESTIMATE, +-10 dB event-to-event scatter)
ESL_anchor from imos_anchor.csv (the one clean IMOS Perth Canyon recording of a control T-phase).
D_k = median over that station's detected control events (detected_q99 and z >= 3, open path).  Stations with no
detection get an UPPER LIMIT (median over open-path events of the measured S, which is then noise-dominated): using it
makes the station look MORE sensitive than it is, which is the conservative direction for any exclusion claim.
Output: station_transfer.csv"""
import sys, numpy as np, pandas as pd
from e19lib import *
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import physics as PH
anc = pd.read_csv(f"{HERE}/imos_anchor.csv"); a = anc[anc.quality.fillna("").str.contains("anchor")].iloc[0]
ESL_A, MW_A = float(a.ESL_est), float(a.mw)
def esl_eq(mw): return ESL_A + 15.0 * (mw - MW_A)
c = pd.read_csv(f"{HERE}/controls_results.csv"); c = c[(c.status == "ok") & (c.landfrac < 0.02) & np.isfinite(c.S_db) & (c.range_km >= 500)].copy()
c["TL"] = [PH.tl(r) for r in c.range_km]
c["D"] = c.S_db - (esl_eq(c.mw) - c.TL - c.block_mid)
# exclude local events (r < 500 km: the T window overlaps direct P/S coda) and saturated windows (max STA/LTA at the
# LTA/STA = 15 ceiling, i.e. a local event dominating the LTA): both seen at PAF during the 15 Mar Kerguelen swarm
c["det"] = c.detected_q99 & (c.z >= 3) & (c.range_km >= 500) & (c.max_logSTALTA < np.log(LTA_S / STA_S) - 0.05)
rows = []
for k in available():
    g = c[c.station == k]
    if g.det.any():
        rows.append(dict(station=k, D_db=round(g[g.det].D.median(), 1), kind="measured", n_det=int(g.det.sum()), n_open=len(g),
                         events=";".join(g[g.det].event)))
    elif len(g):
        rows.append(dict(station=k, D_db=round(g.D.median(), 1), kind="upper_limit", n_det=0, n_open=len(g), events=""))
    else:
        rows.append(dict(station=k, D_db=np.nan, kind="no_control", n_det=0, n_open=0, events=""))
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/station_transfer.csv", index=False)
print(f"anchor ESL {ESL_A} dB (Mw {MW_A}, event {a.event})"); print(df.to_string(index=False))
c[["station", "event", "mw", "range_km", "max_logSTALTA", "z", "detected_q99", "S_db", "bg_db", "TL", "block_mid", "D", "det"]].to_csv(f"{HERE}/controls_transfer_detail.csv", index=False)
