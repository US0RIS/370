"""Check that power-domain injection (inject.py) matches waveform injection.  A 3-8 Hz Gaussian-noise burst with the
inject.py envelope and energy E is added to the raw counts of G.AIS and AU.XMIS at 9 Mar 2014 06:00 + 1,200 s; the full chain
(filter, 1-s power, STA/LTA) is re-run on a 2-h slice and the window-max log STA/LTA is compared with the power-domain result.
Output: inject_check.csv"""
import numpy as np, pandas as pd
from obspy import read
from scipy import signal
from e19lib import *
from inject import shape
rows = []
for key in ("G.AIS.00.BHZ", "AU.XMIS..BHZ"):
    st0 = read(f"{CACHE}/wf/{key}.20140309.mseed"); fix_sr(st0); st0.merge(method=1, fill_value=None)
    t_a = DAY0 + 86400 + 6 * 3600; st0 = st0.slice(t_a, t_a + 7200); tr0 = st0[0]; sr = tr0.stats.sampling_rate
    t_on = 1200.0; r = 1500.0; f = shape(r)
    t_ab, e0 = envelope(st0); base = np.median(e0[np.isfinite(e0)])
    for snr_db in (-10, -5, 0, 5, 10, 15):
        E = base * 10 ** (snr_db / 10) * len(f) / 4            # energy relative to background
        rng = np.random.default_rng(int(snr_db + 100))
        n = int(len(f) * sr); w = rng.standard_normal(n + int(20 * sr))
        sos = signal.butter(4, BAND, btype="band", fs=sr, output="sos"); w = signal.sosfiltfilt(sos, w)[int(10 * sr): int(10 * sr) + n]
        env = np.repeat(f, int(sr))[:n]; w = w / np.sqrt(np.mean(w ** 2)) * np.sqrt(E * env)   # per-sample power = E*f(t) per 1-s bin
        tr = tr0.copy(); i0 = int(t_on * sr); tr.data = tr.data.astype(float); tr.data[i0:i0 + n] += w
        st = st0.copy(); st[0] = tr
        _, e1 = envelope(st); lr1 = np.log(stalta(e1))
        e2 = e0.copy(); k = int(t_on); e2[k:k + len(f)] += E * f[: len(e2) - k]; lr2 = np.log(stalta(e2))
        a, b = int(t_on - 50), int(t_on + 150)
        rows.append(dict(station=key, snr_db=snr_db, waveform_max_logr=round(float(np.nanmax(lr1[a:b])), 3), power_max_logr=round(float(np.nanmax(lr2[a:b])), 3)))
df = pd.DataFrame(rows); df["diff"] = df.waveform_max_logr - df.power_max_logr; df.to_csv(f"{HERE}/inject_check.csv", index=False); print(df.to_string(index=False))
