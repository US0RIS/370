"""fig_sensitivity.png: measured ESL50/ESL90 (injection) vs 7th-arc latitude for both tests, with the E06/E17 MH370
source scenarios and the positive-control anchor earthquake level."""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from e19lib import HERE, ROOT
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import physics as PH
th = pd.read_csv(f"{HERE}/thresholds_by_lat.csv"); sc = PH.scenario_sel(); anc = pd.read_csv(f"{HERE}/imos_anchor.csv")
esl_a = float(anc[anc.quality.fillna("").str.contains("anchor")].ESL_est.iloc[0])
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, test, kind in zip(axs, ("IMPACT", "SINKING"), ("impact", "implosion")):
    g = th[th.test == test].sort_values("lat")
    ax.plot(g.lat, g.ESL50, "o-", color="k", label="measured ESL50 (injection, frozen stack, p<0.005)")
    ax.plot(g.lat, g.ESL90, "s--", color="k", label="measured ESL90")
    lo, ce, hi = sc[(kind, "low")][0], sc[(kind, "central")][0], sc[(kind, "high")][0]
    ax.axhspan(lo, hi, color="C3" if kind == "impact" else "C0", alpha=0.15, label=f"MH370 {kind} scenarios (E06; low-high)")
    ax.axhline(ce, color="C3" if kind == "impact" else "C0", label=f"MH370 {kind} central {ce:.0f}")
    ax.axhline(esl_a, color="C2", ls=":", label=f"Mw 4.9 ridge earthquake T-phase (IMOS anchor) {esl_a:.0f}")
    ax.set_title(f"{test}: detection threshold vs 7th-arc latitude", fontsize=9); ax.set_xlabel("7th-arc latitude (deg)"); ax.grid(alpha=0.3)
axs[0].set_ylabel("energy source level (dB re 1 uPa^2 s m^2, E06 scale)"); axs[0].legend(fontsize=6.5, loc="lower left")
fig.tight_layout(); fig.savefig(f"{HERE}/fig_sensitivity.png", dpi=110)
