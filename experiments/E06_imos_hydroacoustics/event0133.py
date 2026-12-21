"""Independent re-examination of the ~01:33 UTC 8 Mar low-frequency arrival (Curtin: RCS/3315 01:33:44, Scott Reef/3250
01:32:49, HA01 01:34:50 bearing 301.6 deg). Our picks: 3-20 Hz envelope (0.5-s smoothing) onset = first crossing of
background + 6 dB before the envelope maximum; peak = envelope maximum. Then: is the KIM-PC arrival-time difference
consistent with any 7th-arc source (20-41 S)?"""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import signal, ndimage
import snippet as S
from common import *
from arc import arc
picks = {}
fig, axs = plt.subplots(3, 1, figsize=(9, 7.5))
for ax, (sid, tc) in zip(axs, (("3250", T("2014-03-08 01:32:50")), ("3315", T("2014-03-08 01:33:44")))):
    r = S.find(sid, tc); p, fs = S.load_p(r)
    sos = signal.butter(4, [3, 20], btype="band", fs=fs, output="sos"); x = signal.sosfiltfilt(sos, p)
    env = ndimage.uniform_filter1d(x**2, int(0.5*fs)); tt = r["utc_start"] + np.arange(len(p))/fs
    bg = np.median(env); w = (tt > tc - 60) & (tt < tc + 60); k = np.where(w)[0]
    ipk = k[np.argmax(env[k])]; j = ipk
    while j > k[0] and env[j] > bg*10**0.6: j -= 1
    picks[sid] = dict(onset=tt[j], peak=tt[ipk], peak_snr_db=10*np.log10(env[ipk]/bg), rms_peak_db=10*np.log10(env[ipk]) )
    ax.plot(tt - tc, 10*np.log10(env + 1e-9), lw=0.6); ax.axvline(tt[j]-tc, color="r", ls="--"); ax.axvline(tt[ipk]-tc, color="k", ls=":")
    ax.set_xlim(-120, 140); ax.set_ylabel("3-20 Hz MS (dB re uPa^2)"); ax.set_title(f"{sid} re {hms(tc)}  onset {hms(tt[j])}.{int((tt[j]%1)*10)} peak {hms(tt[ipk])}.{int((tt[ipk]%1)*10)}", fontsize=8)
    ax.grid(alpha=.3)
for s, v in picks.items(): print(s, {k: (iso(x) if k in ("onset", "peak") else round(x, 1)) for k, x in v.items()})
dobs_on = picks["3315"]["onset"] - picks["3250"]["onset"]; dobs_pk = picks["3315"]["peak"] - picks["3250"]["peak"]
print(f"observed t(PC 3315) - t(KIM 3250): onset {dobs_on:.1f} s, peak {dobs_pk:.1f} s  (Curtin picks: {T('2014-03-08 01:33:44')-T('2014-03-08 01:32:49'):.0f} s)")
A = arc(); A = A[(A[:, 0] >= -41) & (A[:, 0] <= -20)]
pred = []
for la, lo in A:
    rp = gc_km((la, lo), STA["3315"]); rk = gc_km((la, lo), STA["3250"]); rh = gc_km((la, lo), STA["HA01"])
    pred.append((la, lo, rp, rk, (rp - rk)/1.490, (rp - rk)/1.475, azimuth(STA["HA01"], (la, lo)), (rh - rp)/1.482,
                 picks["3315"]["onset"] - rp/1.475, picks["3315"]["onset"] - rp/1.490))
pred = np.array(pred)
print("arc: predicted t(PC)-t(KIM) range %.0f to %.0f s; nearest to observed: %.0f s at %.2f S" %
      (pred[:, 4:6].min(), pred[:, 4:6].max(), pred[np.argmax(pred[:, 5]), 5], -pred[np.argmax(pred[:, 5]), 0]))
print("HA01 azimuth to arc: %.1f (41S) .. %.1f (20S) deg; Curtin bearing 301.6 deg crosses arc at lat %.2f" %
      (pred[0, 6], pred[-1, 6], np.interp(301.6, pred[:, 6], pred[:, 0])))
i = np.argmin(abs(pred[:, 6] - 301.6))
print("at that arc point: predicted t(HA01)-t(PC) = %.0f s (Curtin observed +66 s); t(PC)-t(KIM) = %.0f s (observed %.0f s); implied emission %s-%s UTC" %
      (pred[i, 7], pred[i, 4], dobs_on, hms(pred[i, 8]), hms(pred[i, 9])))
ax = axs[2]
ax.plot(pred[:, 0], pred[:, 4], label="predicted t(PC)-t(KIM), 7th arc (1.475-1.490 km/s)"); ax.plot(pred[:, 0], pred[:, 5], color="C0")
ax.axhline(dobs_on, color="r", label=f"observed (3-20 Hz onsets) {dobs_on:.0f} s"); ax.axhspan(dobs_on - 20, dobs_on + 20, color="r", alpha=.1)
ax.set_xlabel("7th-arc latitude"); ax.set_ylabel("s"); ax.legend(fontsize=7); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(f"{HERE}/fig_0133_tdoa.png", dpi=120)
np.savetxt(f"{HERE}/event0133_arc_predictions.csv", pred, delimiter=",", fmt="%.2f",
           header="lat,lon,r_PC_km,r_KIM_km,dt_PC_KIM_c1490,dt_PC_KIM_c1475,az_from_HA01,dt_HA01_PC_s,emit_if_c1475,emit_if_c1490", comments="")
