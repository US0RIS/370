"""Control/target summaries: class rates per night, airgun-train and whale-call positive controls, figures."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from classify2 import classify2
from common import *
d = classify2(pd.concat([pd.read_csv(f"{HERE}/detections_open.csv"), pd.read_csv(f"{HERE}/SEALED_detections_blind_0800-0300.csv")]))
r = pd.read_csv(f"{HERE}/recordings.csv"); r["h"] = r.dur_s/3600
hrs = r.groupby(["sid", "period"]).h.sum()
tab = d[d.snr >= 6].groupby(["sid", "period", "cls2"]).size().unstack(fill_value=0)
tab = tab.div(hrs.reindex(tab.index), axis=0).round(2)
print("Rates per recorded hour (SNR>=6 dB) by class:"); print(tab.to_string())
tab.to_csv(f"{HERE}/rates_by_class.csv")
# airgun trains: shot interval and received level per night
ag = d[d.cls2 == "airgun"].sort_values("utc_pk")
for sid, g in ag.groupby("sid"):
    iei = []
    for f, gg in g.groupby("file"): iei += list(np.diff(gg.utc_pk.values))
    iei = np.array(iei); iei = iei[iei < 30]
    print(f"airgun {sid}: {len(g)} shots, nights {sorted(g.period.unique())}, median shot interval {np.median(iei):.2f} s, "
          f"median SNR {g.snr.median():.1f} dB, median 1-s RL {g.rl_rms1.median():.1f} dB re uPa, SEL {g.sel.median():.1f} dB re uPa^2 s")
# whale-call-like tonal detections 15-30 Hz (pygmy blue / fin) and 30-60 Hz (Bryde's) rates
for sid in (3376, 3315, 3250):
    g = d[(d.sid == sid) & d.cls2.isin(["tonal", "harmonic"])]
    lo = g[(g.fpk >= 15) & (g.fpk < 30)]; hi = g[(g.fpk >= 30) & (g.fpk < 60)]
    h = r[r.sid == sid].h.sum()
    print(f"tonal/harmonic {sid}: 15-30 Hz peak {len(lo)/h:.1f}/h, 30-60 Hz peak {len(hi)/h:.1f}/h")
# figure: hourly candidate rate over time
fig, axs = plt.subplots(3, 1, figsize=(12, 7), sharex=True)
t0 = T("2014-03-04 12:00:00")
for ax, sid in zip(axs, (3376, 3315, 3250)):
    g = d[(d.sid == sid) & (d.snr >= 6)]; rr = r[r.sid == sid]
    bins = np.arange(t0, T("2014-03-11 12:00:00"), 3600)
    rec = np.histogram([T(s[:19]) for s in rr.utc_start], bins, weights=rr.h)[0]
    for cls, col in (("candidate", "C3"), ("airgun", "C1"), ("tonal", "C2")):
        n = np.histogram(g[g.cls2 == cls].utc_pk, bins)[0]
        with np.errstate(invalid="ignore", divide="ignore"): ax.step((bins[:-1]-t0)/86400, np.where(rec > 0, n/rec, np.nan), where="post", color=col, label=cls, lw=0.8)
    ax.axvspan((T("2014-03-08 00:00:00")-t0)/86400, (T("2014-03-08 03:00:00")-t0)/86400, color="k", alpha=.12)
    ax.set_ylabel(f"{sid}\nper rec. hour"); ax.set_yscale("symlog", linthresh=1); ax.grid(alpha=.3)
axs[0].legend(fontsize=7, ncol=3); axs[-1].set_xlabel("days after 2014-03-04 12:00 UTC (grey = blind interval 8 Mar 00-03)")
fig.tight_layout(); fig.savefig(f"{HERE}/fig_rates.png", dpi=110)
# figure: LF spectrograms of the blind interval from features
fig, axs = plt.subplots(3, 1, figsize=(13, 7.5), sharex=True)
for ax, sid in zip(axs, ("3315", "3376", "3250")):
    rows = [x for x in load_index() if x["sid"] == sid and T("2014-03-07 23:58:00") <= x["utc_start"] < T("2014-03-08 02:40:00")]
    for x in rows:
        z = np.load(x["path"]); S = z["spec_lf"].astype(float); f = z["f_lf"]; tt = x["utc_start"] + 0.5*np.arange(S.shape[1])
        m = f <= 120
        ax.pcolormesh((tt - T("2014-03-08 00:00:00"))/60, f[m], S[m], vmin=55, vmax=100, shading="auto", cmap="viridis")
    ax.set_ylabel(f"{sid} Hz")
    for lab, tm in (("Curtin 01:33 event", 93.7),): ax.axvline(tm, color="w", ls=":", lw=0.8)
axs[-1].set_xlabel("minutes after 2014-03-08 00:00 UTC (white dotted: 01:33:44)")
fig.tight_layout(); fig.savefig(f"{HERE}/fig_blind_spectrograms.png", dpi=110)
