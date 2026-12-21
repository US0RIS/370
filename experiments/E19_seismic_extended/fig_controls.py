"""Figure: envelope (3-8 Hz, 1-s power, dB) around each positive-control event for every station, predicted T window shaded,
predicted P (r / 8 km/s, crude) marked.  One PNG per event: fig_control_<id>.png"""
import sys, os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from obspy import read, UTCDateTime
from e19lib import *
from controls import EVENTS
xy = sta_coords(); ids = sys.argv[1:] or [e["id"] for e in EVENTS]
for ev in EVENTS:
    if ev["id"] not in ids: continue
    ks = [k for k in available() if os.path.exists(f"{CACHE}/ctl/{k}.{ev['id']}.mseed")]
    fig, axs = plt.subplots(len(ks), 1, figsize=(10, 1.1 * len(ks) + 1), sharex=True)
    T0 = UTCDateTime(ev["origin"])
    rr = []
    for k in ks:
        p = xy[".".join(k.split(".")[:2])]; r, lf, leg = path((ev["lat"], ev["lon"]), p); rr.append(r)
    for ax, k, r in zip(axs, [ks[i] for i in np.argsort(rr)], sorted(rr)):
        st = read(f"{CACHE}/ctl/{k}.{ev['id']}.mseed"); fix_sr(st); st.merge(method=1, fill_value=None)
        t, e = envelope(st); tt0 = t + (DAY0 - T0)
        p = xy[".".join(k.split(".")[:2])]; r, lf, leg = path((ev["lat"], ev["lon"]), p); tt = travel_time(r, leg); tol = TOL(tt)
        ax.plot(tt0 / 60, 10 * np.log10(e), lw=0.4, color="k")
        ax.axvspan((tt - tol) / 60, (tt + tol + DUR) / 60, color="C1" if lf < 0.02 else "0.7", alpha=0.4)
        ax.axvline(r / 8.0 / 60, color="C0", lw=0.8)
        ax.text(0.01, 0.75, f"{k}  {r:.0f} km  land {lf:.2f}", transform=ax.transAxes, fontsize=7)
        lo, hi = np.nanpercentile(10 * np.log10(e), [1, 99.9]); ax.set_ylim(lo - 3, hi + 3); ax.tick_params(labelsize=6)
    axs[-1].set_xlabel("minutes after origin"); axs[0].set_title(f"{ev['id']} {ev['region']} Mw {ev['mw']} ({ev['lat']}, {ev['lon']}); orange = predicted T window, blue = P (r/8 km/s)", fontsize=8)
    fig.tight_layout(); fig.savefig(f"{HERE}/fig_control_{ev['id']}.png", dpi=90); plt.close(fig)
