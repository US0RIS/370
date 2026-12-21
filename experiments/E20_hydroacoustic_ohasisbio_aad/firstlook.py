"""E20 task 4: cheap first look at the open OHASISBIO derived products for 7-8 March 2014 (no waveforms are open).
(a) Recorder status: daily-noise availability (SEANOE 10.17882/51007, 10-13/30-33 Hz daily means; 10.17882/46124, 40-60 Hz) and
    Z-call detection timestamps (46124) per station around 8 Mar 2014 (julian day 67, day 1 = 1 Jan).
(b) Z-call detections 8 Mar 00:00-03:00 vs the same hours on control days 1-14 and 15-28 Mar (descriptive; a whale-call detector is
    not a transient detector).
(c) Daily-noise anomaly on 8 Mar vs +-10 days, and the transient SEL a daily mean could reveal at all (sensitivity of this product).
Raw inputs in data/cache/seanoe/ (not committed)."""
import numpy as np, pandas as pd, glob, json, os
HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.abspath(HERE + "/../../data/cache/seanoe")
num = lambda x: float(str(x).replace(",", ".")) if str(x) not in ("NaN", "nan", "") else np.nan
out = {}
# (a)+(c) daily noise, 51007
bands = {"10-13Hz": "daily_average_ambient_noise_10to13Hz.csv", "30-33Hz": "daily_average_ambient_noise_30to33Hz.csv"}
noise = {}
for b, fn in bands.items():
    d = pd.read_csv(f"{S}/51007/x/{fn}", sep=";", dtype=str); d = d[d.year == "2014"]
    d["jd"] = d.julian_day.astype(int); d = d.set_index("jd")
    for col in [c for c in d.columns if c.endswith("Hz")]:
        sta = col.split("_")[0]; v = d[col].map(num)
        win = v.loc[57:77].drop(index=67, errors="ignore")
        noise.setdefault(sta, {})[b] = dict(d66=v.get(66), d67=v.get(67), d68=v.get(68), ctrl_med=float(np.nanmedian(win)), ctrl_sd=float(np.nanstd(win)),
                                            z67=float((v.get(67) - np.nanmedian(win))/np.nanstd(win)) if np.isfinite(v.get(67)) else None)
out["daily_noise_2014_d67"] = noise
# minimum transient SEL that would raise the daily mean of a 3-Hz band by 3 dB (if the daily mean is an energy mean of PSDs):
# E_noise(day, band) = PSD * BW * 86400 s; a transient adds E_t; +3 dB needs E_t = E_noise. Lower bound if daily means are dB-averaged.
thr = {}
for sta, v in noise.items():
    for b, x in v.items():
        if x["d67"] is not None and np.isfinite(x["d67"]): thr.setdefault(sta, {})[b] = round(x["ctrl_med"] + 10*np.log10(3*86400), 1)
out["SEL_in_band_needed_for_+3dB_daily_anomaly"] = thr
# (a)+(b) Z-call detections
z = {}
for f in sorted(glob.glob(f"{S}/46124/x/detections_*_2014.csv")):
    sta = f.split("_")[-2]; d = pd.read_csv(f, dtype=str).dropna(subset=["julian_day"])
    d["jd"] = d.julian_day.astype(int); d["h"] = d.hours.astype(int); d["snr"] = d.SNR.map(num)
    first, last = int(d.jd.min()), int(d.jd.max())
    tgt = d[(d.jd == 67) & (d.h < 3)]
    ctrl = d[(d.jd.between(60, 74)) & (d.jd != 67) & (d.h < 3)]
    per_day = ctrl.groupby("jd").size().reindex([j for j in range(60, 75) if j != 67], fill_value=0)
    z[sta] = dict(first_jd=first, last_jd=last, n_00_03_on_8Mar=int(len(tgt)), ctrl_mean_00_03=round(float(per_day.mean()), 1), ctrl_range=[int(per_day.min()), int(per_day.max())],
                  first_det_8Mar=(tgt.iloc[0][["hours", "minutes"]].tolist() if len(tgt) else None), last_det_before_03=(tgt.iloc[-1][["hours", "minutes"]].tolist() if len(tgt) else None),
                  hours_with_det_8Mar=sorted(set(d[d.jd == 67].h.tolist())))
out["zcall_46124"] = z
json.dump(out, open(f"{HERE}/firstlook.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
