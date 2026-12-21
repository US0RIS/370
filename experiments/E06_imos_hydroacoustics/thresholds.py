"""Detection probability vs injected SEL (5-200 Hz) -> SEL50/SEL90 per site (candidate class, SNR>=6 dB), fig_injection.png"""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from common import HERE
d = pd.read_csv(f"{HERE}/injection_results.csv"); d["site"] = d.sid.map({3376: "PC", 3250: "KIM"})
d["det6"] = d.cand & (d.cand_snr >= 6); d["det9"] = d.cand & (d.cand_snr >= 9)
g = d.groupby(["site", "kind", "level"])[["det_any", "det6", "det9"]].mean().reset_index()
print(g.pivot_table(index=["level"], columns=["site", "kind"], values="det6").round(2))
print("any-class detection:"); print(g.pivot_table(index=["level"], columns=["site", "kind"], values="det_any").round(2))
rows = []
for (site, kind), h in g.groupby(["site", "kind"]):
    lv, p = h.level.values, h.det6.values
    def cross(q):
        i = np.where(p >= q)[0]
        if not len(i): return np.nan
        i = i[0]; return lv[i] if i == 0 else lv[i-1] + (q - p[i-1])/(p[i]-p[i-1])*(lv[i]-lv[i-1])
    rows.append(dict(site=site, kind=kind, SEL50=cross(0.5), SEL90=cross(0.9), pmax=p.max(),
                     bg_rms_med=d[(d.site == site)].bg_rms.median()))
t = pd.DataFrame(rows); print(t.round(1))
# site thresholds used by physics.py: the T-phase-like (dispersed) waveform
t[t.kind == "tphase"][["site", "SEL50", "SEL90", "bg_rms_med"]].to_csv(f"{HERE}/thresholds.csv", index=False, float_format="%.1f")
t.to_csv(f"{HERE}/thresholds_all.csv", index=False, float_format="%.1f")
fig, ax = plt.subplots(figsize=(6, 4))
for (site, kind), h in g.groupby(["site", "kind"]):
    ax.plot(h.level, h.det6, marker="o", ls="-" if kind == "tphase" else "--", color="C0" if site == "PC" else "C3", label=f"{site} {kind}")
ax.set_xlabel("injected SEL 5-200 Hz (dB re 1 uPa^2 s)"); ax.set_ylabel("P(detect as candidate, SNR>=6 dB)"); ax.grid(alpha=.3); ax.legend()
fig.tight_layout(); fig.savefig(f"{HERE}/fig_injection.png", dpi=120)
