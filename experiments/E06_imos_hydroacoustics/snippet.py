"""Plot calibrated waveform + spectrogram around a UTC time for a station (reads raw .DAT)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import signal
import imos_reader as R
from common import *
_idx = None
def find(sid, t):
    global _idx
    if _idx is None: _idx = load_index()
    for r in _idx:
        if r["sid"] == sid and r["utc_start"] <= t < r["utc_end"]: return r
def raw_path(r):
    d = np.load(r["path"]); return ROOT + str(d["src"])
def load_p(r):
    rr = R.read_dat(raw_path(r)); p = R.to_pressure(rr["volts"], rr["fs"], r["sid"], f"{ROOT}/mh370/MH370/Calibration")
    return p, rr["fs"]
def panel(ax_w, ax_s, sid, t, pre=20, post=40, fmax=500, band=(5, 200), title=""):
    r = find(sid, t)
    if r is None: ax_w.set_title(f"{sid}: not recording at {hms(t)}"); return None
    p, fs = load_p(r); i0 = int(max(0, (t - pre - r["utc_start"]) * fs)); i1 = int(min(len(p), (t + post - r["utc_start"]) * fs))
    x = p[i0:i1]; tt = r["utc_start"] + np.arange(i0, i1) / fs - t
    sos = signal.butter(4, band, btype="band", fs=fs, output="sos"); xb = signal.sosfiltfilt(sos, p)[i0:i1]
    ax_w.plot(tt, xb / 1e6, lw=0.4, color="k"); ax_w.set_ylabel(f"Pa ({band[0]}-{band[1]} Hz)")
    ax_w.set_title(f"{sid} {title} t0={iso(t)}", fontsize=8)
    f, ts, S = signal.spectrogram(x, fs=fs, nperseg=2048, noverlap=1792)
    m = f <= fmax
    ax_s.pcolormesh(ts + tt[0], f[m], 10*np.log10(S[m] + 1e-3), shading="auto", cmap="viridis", vmin=np.percentile(10*np.log10(S[m]+1e-3), 5), vmax=np.percentile(10*np.log10(S[m]+1e-3), 99.7))
    ax_s.set_ylabel("Hz"); ax_s.set_xlabel("s re t0")
    return r
def figure(items, fn, **kw):
    n = len(items); fig, axs = plt.subplots(2, n, figsize=(4.2*n, 5.5), squeeze=False, gridspec_kw=dict(height_ratios=[1, 2]))
    for j, it in enumerate(items):
        sid, t = it[:2]; title = it[2] if len(it) > 2 else ""
        panel(axs[0, j], axs[1, j], sid, t, title=title, **kw)
    fig.tight_layout(); fig.savefig(fn, dpi=110); plt.close(fig)
