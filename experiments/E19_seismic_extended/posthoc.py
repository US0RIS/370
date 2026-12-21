"""Post-unblinding, descriptive only: target stack map, per-station contributions at the best grid point, and each
station's own largest standardised value in the target search (vs. its own null).  Output: posthoc.log, fig_target.png"""
import json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from stack import *
z = np.load(f"{HERE}/target_stack_PRIMARY.npz"); S = z["S"]; U = json.load(open(f"{HERE}/blind_unblind.json"))["PRIMARY"]
t = U["target"]; j = int(np.argmin(abs(A[:, 0] - t["lat_impact"]))); k = int(np.argmin(abs(T0_ALL - t["t0_impact_s"])))
print("best grid point: lat %.2f  t0 %s UTC  S=%.2f" % (A[j, 0], str(DAY0 + T0_ALL[k])[11:19], S[j, k]))
OFF = null_offsets(1000)
for key in PRIMARY:
    st = Station(key); c = stack([st], [0.0])[0]; cn = stack([st], OFF[:300]).max(axis=(1, 2))
    i = KEYS.index(key)
    print(f"{key:16s} contrib@best {c[j, k]:5.2f}  station max over grid {c.max():5.2f} (own null q50 {np.median(cn):5.2f}, q95 {np.quantile(cn, .95):5.2f}, p {(np.sum(cn >= c.max()) + 1) / (len(cn) + 1):.2f})"
          f"  arrival@best {str(DAY0 + T0_ALL[k] + TT[i, j])[11:19] if OPEN[i, j] else 'closed'}")
fig, ax = plt.subplots(figsize=(9, 4))
m = ax.pcolormesh((T0_ALL - 0) / 60, A[:, 0], S, shading="auto", cmap="viridis", vmax=max(S.max(), U["sinking_null_q"]["99.5"]))
ax.contour(T0_ALL / 60, A[:, 0], S, levels=[U["impact_null_q"]["99.5"]], colors="r")
ax.axvline(40, color="w", ls="--", lw=0.8); ax.set_xlabel("origin time, minutes after 00:00 UTC 8 Mar 2014 (impact test <= 40; sinking test 20-100)")
ax.set_ylabel("7th-arc latitude"); fig.colorbar(m, label="S (sum of clipped z), PRIMARY, 3-8 Hz; null q99.5 = %.1f" % U["impact_null_q"]["99.5"])
ax.set_title("E19 target stack (no cell reaches the null 99.5 % level; red contour would mark it)", fontsize=9)
fig.tight_layout(); fig.savefig(f"{HERE}/fig_target.png", dpi=110)
