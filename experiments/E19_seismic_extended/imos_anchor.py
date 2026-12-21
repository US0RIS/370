"""Acoustic anchor for the positive controls: did the IMOS Perth Canyon logger 3376 (E06; calibrated with the E06 reader)
record the T-phase of any control earthquake?  If so, its received SEL (5-200 Hz, dB re 1 uPa^2 s, excess over the in-file
background) and the E06 transmission-loss model give the earthquake's T-phase energy source level (ESL) on the same
scale as the E06/E17 MH370 scenario source levels.  That converts seismometer SNRs of the control events into the
SNR an MH370 source would produce (calibrate.py).
Selection: 3376 recordings (307 s every 900 s) whose span contains the predicted T onset (path/1.48 km/s) - 30 s.
Output: imos_anchor.csv, fig_imos_anchor.png"""
import os, sys, re, subprocess, numpy as np, pandas as pd, datetime as dt
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from e19lib import *
from controls import EVENTS
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import imos_reader as IR
import physics as PH
CAL = f"{ROOT}/data/cache/imos/mh370/MH370/Calibration"
OUT = f"{ROOT}/data/cache/imos/raw/3376_e19"; os.makedirs(OUT, exist_ok=True)
PC = (IR.DEPLOY["3376"]["lat"], IR.DEPLOY["3376"]["lon"])
BASE = "https://imos-data.s3.amazonaws.com/"
# Quality, assigned by eye from fig_imos_anchor.png BEFORE calibrate.py used any number (documented in README):
QUAL = {"20140315T2322": "clean emergent T-phase, onset captured (anchor)",
        "20140220T2311": "T-phase coda only (onset 27 s before recording start): SEL is a lower bound",
        "20140223T2121": "contaminated (blocky tonal signals, ship/whale); path 47 % over land: not usable",
        "20140315T1420": "no T-phase at the predicted time (bump 35 s early, within background): not usable",
        "20140325T1036": "contaminated (repetitive 30-s calls, whales): not usable",
        "20140410T0403": "contaminated (10-s periodic pulses, airgun survey): not usable",
        "20140428T0520": "no clear T-phase; path over land/Exmouth Plateau: not usable"}
rows = []; figs = []
for ev in EVENTS:
    r, lf, leg = path((ev["lat"], ev["lon"]), PC); tt = travel_time(r, leg)
    T0 = UTCDateTime(ev["origin"]); ta = (T0 + tt).timestamp
    keys = []
    for day in {UTCDateTime(ta - 600).strftime("%Y%m%d"), UTCDateTime(ta + 600).strftime("%Y%m%d")}:
        x = subprocess.run(["curl", "-s", f"{BASE}?list-type=2&prefix=IMOS/ANMN/Acoustic/PAPCA/3376/{day}/raw/"], capture_output=True, text=True).stdout
        keys += re.findall(r"<Key>([^<]*\.DAT)</Key>", x)
    # file names are hex instrument-clock open times; clock offset (instrument - UTC) is < 6 s in 2014
    cand = [k for k in keys if ta - 307 + 30 <= int(os.path.basename(k)[:8], 16) <= ta + 120]
    if not cand: rows.append(dict(event=ev["id"], range_km=round(r), landfrac=lf, arrival_pred=str(UTCDateTime(ta)), status="no recording spans the predicted onset")); continue
    k = cand[0]; fn = f"{OUT}/{os.path.basename(k)}"
    if not os.path.exists(fn): subprocess.run(["curl", "-s", "-f", "-o", fn, BASE + k], check=True)
    d = IR.read_dat(fn); t_utc0 = IR.utc_from_clock("3376", d["clock_start"])
    p = IR.to_pressure(d["volts"], d["fs"], "3376", CAL, fmin=5.0)
    from scipy import signal
    sos = signal.butter(4, [5, 200], btype="band", fs=d["fs"], output="sos"); pb = signal.sosfiltfilt(sos, p)
    hop = int(d["fs"]); m = len(pb) // hop; e = (pb[: m * hop] ** 2).reshape(m, hop).mean(1)   # 1-s mean square, uPa^2
    tt_rel = t_utc0 + np.arange(m) + 0.5 - ta                     # seconds after predicted onset
    bg = np.percentile(e, 20)
    from scipy.ndimage import median_filter
    em = median_filter(e, size=5, mode="nearest")                 # suppresses isolated impulsive spikes (< 3 s)
    win = (tt_rel >= -TOL(tt)) & (tt_rel <= TOL(tt) + 120)
    exc = np.clip(em[win] - bg, 0, None).sum()                     # uPa^2 s
    pk = np.argmax(np.where(win, e, 0)); snr = 10 * np.log10(e[pk] / bg)
    sel = 10 * np.log10(exc) if exc > 0 else np.nan
    TL = PH.tl(r); hit, blo, bhi = PH.blockage((ev["lat"], ev["lon"]), PC); site = PH.SITE_LOSS["PC"]
    esl = sel + TL + (blo + bhi) / 2 + np.mean(site)
    rows.append(dict(event=ev["id"], mw=ev["mw"], range_km=round(r), landfrac=round(lf, 3), arrival_pred=str(UTCDateTime(ta)), file=os.path.basename(k),
                     file_start_utc=str(UTCDateTime(t_utc0)), covered_from_s=round(float(tt_rel[0]), 1), covered_to_s=round(float(tt_rel[-1]), 1),
                     peak_t_rel_s=round(float(tt_rel[pk]), 1), peak_snr_db=round(float(snr), 1), SEL_5_200=round(float(sel), 1), TL=round(TL, 1),
                     block=";".join(hit), block_mid=(blo + bhi) / 2, site_mid=np.mean(site), ESL_est=round(float(esl), 1), status="ok", quality=QUAL.get(ev["id"], "")))
    figs.append((ev, tt_rel, e, bg))
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/imos_anchor.csv", index=False)
pd.set_option("display.width", 250); print(df.to_string(index=False))
if figs:
    fig, axs = plt.subplots(len(figs), 1, figsize=(8, 1.8 * len(figs)), squeeze=False)
    for ax, (ev, t, e, bg) in zip(axs[:, 0], figs):
        ax.plot(t, 10 * np.log10(e), lw=0.6); ax.axhline(10 * np.log10(bg), color="k", ls=":"); ax.axvline(0, color="C1")
        ax.set_title(f"3376 Perth Canyon, {ev['id']} {ev['region']} Mw {ev['mw']}: 5-200 Hz 1-s MS (dB re uPa^2); orange = predicted T onset", fontsize=7)
        ax.tick_params(labelsize=6)
    axs[-1, 0].set_xlabel("s after predicted onset"); fig.tight_layout(); fig.savefig(f"{HERE}/fig_imos_anchor.png", dpi=100)
