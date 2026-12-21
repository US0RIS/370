"""Positive controls: T-phases of GCMT earthquakes (controls.py) at every E19 station with control data, same band,
same STA/LTA and window rule as the frozen detector.  Measures (a) detection (z, and exceedance of the station's
99th-percentile window max on 7+9 Mar), (b) timing residual of the envelope peak vs predicted onset, and (c) SNR in dB.
Output: controls_results.csv"""
import os, sys, numpy as np, pandas as pd
from obspy import read, UTCDateTime
from e19lib import *
from controls import EVENTS
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import physics as PH
xy = sta_coords(); rows = []
for k in available():
    logr_k = np.log(stalta(power_series(k)))
    for ev in EVENTS:
        fn = f"{CACHE}/ctl/{k}.{ev['id']}.mseed"
        if not os.path.exists(fn): continue
        st = read(fn); fix_sr(st); st.merge(method=1, fill_value=None)
        T0 = UTCDateTime(ev["origin"]); t, e = envelope(st)
        tt0 = t + (DAY0 - T0)                               # seconds after origin
        g = np.full(int(110 * 60) + 900, np.nan); kk = np.floor(tt0 + 900).astype(int); ok = (kk >= 0) & (kk < len(g)); g[kk[ok]] = e[ok]
        lr = np.log(stalta(g))                               # bin i covers origin-900+i
        p = xy[".".join(k.split(".")[:2])]; r, lf, leg = path((ev["lat"], ev["lon"]), p); tt = travel_time(r, leg)
        tol = TOL(tt); w = 2 * tol + DUR
        a = int(np.floor(tt - tol + 900)); b = int(np.floor(tt + tol + DUR + 900))
        if b >= len(lr) or np.all(~np.isfinite(lr[a:b])):
            rows.append(dict(station=k, event=ev["id"], mw=ev["mw"], range_km=round(r), landfrac=round(lf, 3), tt_pred_s=round(tt, 1), status="no data in window")); continue
        seg = lr[a:b]; j = np.nanargmax(seg); x = seg[j]
        bgw = g[max(0, a - 300):a]; bg = np.nanmedian(bgw) if np.isfinite(bgw).sum() > 100 else np.nan
        S = np.nansum(np.clip(g[a:b] - bg, 0, None))           # excess band energy, counts^2 s
        hit, blo, bhi = PH.blockage((ev["lat"], ev["lon"]), p)
        med, sig, q99, n = norm_stats(k, w, logr=logr_k)
        # pre-event noise check: the same statistic in a window ending 60 s before the predicted P arrival (~r/8 km/s)
        rows.append(dict(station=k, event=ev["id"], region=ev["region"], mw=ev["mw"], range_km=round(r), landfrac=round(lf, 3), tt_pred_s=round(tt, 1),
                         t_peak_minus_pred_s=round(j - tol, 1), max_logSTALTA=round(float(x), 3), snr_db=round(10 * np.log10(np.exp(x)), 2),
                         z=round(float((x - med) / sig), 2), q99=round(float(q99), 3), detected_q99=bool(x > q99),
                         S_db=round(10 * np.log10(S), 2) if S > 0 else np.nan, bg_db=round(10 * np.log10(bg), 2), block=";".join(hit), block_mid=(blo + bhi) / 2, status="ok"))
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/controls_results.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print(df[df.status == "ok"].pivot_table(index="station", columns="event", values="z").round(1).to_string())
d = df[(df.status == "ok") & (df.landfrac < 0.02)]
print("open-path pairs:", len(d), " detected (q99):", int(d.detected_q99.sum()))
print("timing residual of detected (s): median %.1f, IQR %s" % (d[d.detected_q99].t_peak_minus_pred_s.median(), d[d.detected_q99].t_peak_minus_pred_s.quantile([.25, .75]).values))
