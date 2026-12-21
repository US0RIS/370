"""Data availability and quality per station (pre-freeze; looks only at sample coverage on 8 Mar and at noise on
7 and 9 Mar 00:00-03:00, never at 8 Mar waveform amplitudes).  Output: station_availability.csv."""
import os, csv, numpy as np, pandas as pd
from obspy import read, read_inventory, UTCDateTime
from e19lib import *
log = pd.concat([pd.read_csv(f"{HERE}/download_log_pass1.csv"), pd.read_csv(f"{HERE}/download_log.csv")]).drop_duplicates("file", keep="last")
rows = []
geo = pd.read_csv(f"{HERE}/geometry_stations.csv").set_index(["net", "sta"])
for s in STATIONS:
    k = sid(s); n, st_, lo, ch, tier, note = s
    wf = log[log.file.str.contains(f"/wf/{k}.")]; ctl = log[log.file.str.contains(f"/ctl/{k}.")]
    row = dict(station=k, tier=tier, note=note, arc_min_km=geo.loc[(n, st_), "arc_min_km"],
               days_requested=len(wf), days_returned=int((wf.http.astype(str).isin(["200", "cached"]) & (wf.bytes > 0)).sum()),
               ctl_requested=len(ctl), ctl_returned=int((ctl.http.astype(str).isin(["200", "cached"]) & (ctl.bytes > 0)).sum()))
    files = [f for f in day_files(k) if os.path.exists(f)]
    if files:
        st = read(files[0]) + read(files[1]) if len(files) > 1 else read(files[0])
        st = sum((read(f) for f in files[2:]), st); fix_sr(st); st.merge(method=1, fill_value=None)
        row["sps"] = st[0].stats.sampling_rate
        for d, lab in ((0, "7Mar"), (1, "8Mar"), (2, "9Mar")):
            a = DAY0 + (d - 1) * 86400; b = a + 86400 - 1e-3
            row[f"cov_{lab}"] = round(sum(tr.stats.npts / tr.stats.sampling_rate for tr in st.slice(a, b).split()) / 86400, 4)
        a, b = DAY0 + 0, DAY0 + 3 * 3600
        tw = st.slice(a, b).split(); row["cov_8Mar_0000_0300"] = round(sum(tr.stats.npts / tr.stats.sampling_rate for tr in tw) / 10800, 4)
        row["n_segments_3d"] = len(st.split())
        try:
            inv = read_inventory(f"{CACHE}/resp/{k}.xml"); sens = inv[0][0][0].response.instrument_sensitivity.value
            row["sensitivity_counts_per_m_s"] = sens
            noise = []
            for d0 in (DAY0 - 86400, DAY0 + 86400):
                x = st.slice(d0, d0 + 3 * 3600).split()
                for tr in x:
                    tr = tr.copy(); tr.detrend("demean"); tr.filter("bandpass", freqmin=BAND[0], freqmax=BAND[1], corners=4, zerophase=True)
                    v = tr.data / sens * 1e9; m = int(tr.stats.sampling_rate * 60)
                    noise += list(np.sqrt(np.mean(v[: len(v) // m * m].reshape(-1, m) ** 2, 1)))
            row["noise_rms_3_8Hz_nm_s_median_ctl"] = round(float(np.median(noise)), 3) if noise else np.nan
            row["dead_or_flat"] = bool(noise and np.median(noise) < 1e-4)
        except Exception as ex:
            row["resp_error"] = str(ex)[:80]
    rows.append(row)
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/station_availability.csv", index=False)
pd.set_option("display.width", 250); print(df.drop(columns=["note"]).to_string(index=False))
