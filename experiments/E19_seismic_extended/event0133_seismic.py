"""Post-unblinding, descriptive: the E06 ~01:33 UTC hydroacoustic arrival (Scott Reef 3250 peak 01:32:49, Perth Canyon 3315
01:33:43; E06 README) seen in the E19 seismometer envelopes?  3-8 Hz, 1-s power, 01:20-01:50 UTC on 8 Mar, plus the same
clock window on 7 and 9 Mar as a reference.  Output: event0133_seismic.csv, fig_0133_seismic.png"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from e19lib import *
keys = ["AU.GIRL..BHZ", "AU.MTKN.00.SHZ", "AU.CARL.00.SHZ", "S1.AUMAZ..HHZ", "AU.MUN..BHZ", "IU.NWAO.00.BHZ", "S1.AUBUS..HHZ", "AU.RKGY..SHZ",
        "S1.AUALB..HHZ", "AU.XMIS..BHZ", "II.COCO.10.BHZ", "G.AIS.00.BHZ"]
t_a, t_b = 1 * 3600 + 20 * 60, 1 * 3600 + 50 * 60
rows = []; fig, axs = plt.subplots(len(keys), 1, figsize=(9, 1.0 * len(keys) + 1), sharex=True)
for ax, k in zip(axs, keys):
    p = power_series(k); lr = np.log(stalta(p))
    i0, i1 = int(idx(t_a)), int(idx(t_b)); seg = 10 * np.log10(p[i0:i1]); tt = (T_GRID0 + np.arange(i0, i1) + 0.5) / 60
    for d, c in ((-86400, "0.75"), (86400, "0.55")): ax.plot(tt, 10 * np.log10(p[i0 + d:i1 + d]), color=c, lw=0.4)
    ax.plot(tt, seg, "k", lw=0.6)
    m = i0 + int(np.nanargmax(lr[i0:i1])); ax.axvline((T_GRID0 + m) / 60, color="C1", lw=0.8)
    ax.axvline((3600 + 32 * 60 + 49) / 60, color="C0", ls=":", lw=0.8); ax.axvline((3600 + 33 * 60 + 43) / 60, color="C2", ls=":", lw=0.8)
    ax.text(0.01, 0.72, f"{k}  max STA/LTA {np.exp(lr[m]):.1f} at {str(DAY0 + T_GRID0 + m)[11:19]}", transform=ax.transAxes, fontsize=7); ax.tick_params(labelsize=6)
    q = [np.nanmax(lr[int(idx(t_a + d)):int(idx(t_b + d))]) for d in (-86400, 86400)]
    rows.append(dict(station=k, max_stalta_8Mar_0120_0150=round(float(np.exp(lr[m])), 2), t_max=str(DAY0 + T_GRID0 + m)[11:19],
                     max_stalta_7Mar_same=round(float(np.exp(q[0])), 2), max_stalta_9Mar_same=round(float(np.exp(q[1])), 2)))
axs[-1].set_xlabel("minutes after 00:00 UTC (black 8 Mar; grey 7/9 Mar same clock time). Dotted: E06 hydrophone peaks 3250 (blue) / 3315 (green); orange: max STA/LTA")
axs[0].set_title("3-8 Hz band power (dB counts^2) around the E06 01:33 event", fontsize=8); fig.tight_layout(); fig.savefig(f"{HERE}/fig_0133_seismic.png", dpi=100)
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/event0133_seismic.csv", index=False); print(df.to_string(index=False))
