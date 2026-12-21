"""Broadband-transient energy detector on calibrated band powers (features.py output).
Per file: per-band background = 60-s running median of 0.1-s band mean-square pressure; STA = 1-s running mean;
SNR = 10log10(STA/background). Composite band = 5-200 Hz (B1+B2+B3). Events = contiguous runs of composite SNR >= 3 dB
(merged across gaps < 2 s) whose peak >= 4 dB. Spectral shape at the peak from the 0.5-s LF spectrogram
(excess over the file-median spectrum) gives bandwidth and tonality to separate tonal whale calls from broadband transients."""
import numpy as np, csv, sys
from scipy import ndimage
from common import *
BLIND = (T("2014-03-08 00:00:00"), T("2014-03-08 03:00:00"))
EDGE = 2.0
def run_file(d, inject=None):
    bm = d["band_ms"].astype(np.float64).copy(); t = d["t"].astype(np.float64)
    if inject is not None: bm += inject  # (5,n) mean-square to add (used by injection tests)
    bg = ndimage.median_filter(bm, size=(1, 601), mode="nearest")
    sta = ndimage.uniform_filter1d(bm, 10, axis=1, mode="nearest")
    comp = bm[:3].sum(0); comp_bg = ndimage.median_filter(comp, 601, mode="nearest"); comp_sta = ndimage.uniform_filter1d(comp, 10, mode="nearest")
    snr = 10*np.log10(comp_sta/comp_bg); bsnr = 10*np.log10(sta/bg)
    ok = (t > EDGE) & (t < t[-1] - EDGE)
    on = (snr >= 3.0) & ok
    lab, n = ndimage.label(ndimage.binary_closing(on, structure=np.ones(21)) & ok)
    spec = d["spec_lf"].astype(np.float64); f = d["f_lf"]; sbg = np.median(spec, axis=1)
    fm = (f >= 5) & (f < 200)
    ev = []
    for k in range(1, n+1):
        idx = np.where(lab == k)[0]
        if len(idx) == 0: continue
        pk = idx[np.argmax(snr[idx])]
        if snr[pk] < 4.0: continue
        js = min(spec.shape[1]-1, int(t[pk] / 0.5))
        exc = spec[:, js] - sbg
        e = exc[fm]; ff = f[fm]
        bw = float((e >= 6).sum() * (f[1]-f[0]))
        lin = np.clip(10**(e/10) - 1, 0, None)
        if lin.sum() > 0:
            cs = np.convolve(lin, np.ones(4), "same"); tonal = float(cs.max()/lin.sum()); fpk = float(ff[np.argmax(cs)])
            fcen = float((lin*ff).sum()/lin.sum())
            peaky = float(np.sort(lin)[-8:].sum()/lin.sum())   # fraction of excess energy in the 8 strongest 1.95-Hz bins
        else: tonal, fpk, fcen, peaky = 1.0, 0.0, 0.0, 1.0
        exc_e = np.clip(comp[idx] - comp_bg[idx], 0, None).sum()*0.1
        sel = 10*np.log10(exc_e) if exc_e > 0 else 0.0
        rms1 = 10*np.log10(comp_sta[pk])
        i0 = idx[0]; dur = len(idx)*0.1; rise = t[pk]-t[i0]
        kl = d["kurt_lf"]; kh = d["kurt_hf"]
        ks = slice(max(0, int(t[i0])), min(len(kl), int(t[idx[-1]])+1))
        ev.append(dict(t_on=float(t[i0]), t_pk=float(t[pk]), snr=float(snr[pk]), b1=float(bsnr[0, pk]), b2=float(bsnr[1, pk]), b3=float(bsnr[2, pk]),
                       b4=float(bsnr[3, pk]), b5=float(bsnr[4, pk]), dur=dur, rise=float(rise), bw=bw, tonal=tonal, peaky=peaky, fpk=fpk, fcen=fcen,
                       sel=sel, rl_rms1=rms1, bg_rms=float(10*np.log10(comp_bg[pk])),
                       kurt_lf=float(kl[ks].max()) if ks.stop > ks.start else 0.0, kurt_hf=float(kh[ks].max()) if ks.stop > ks.start else 0.0))
    return ev
def classify(e):
    nb = sum(x >= 3 for x in (e["b1"], e["b2"], e["b3"]))
    if e["tonal"] > 0.6 or e["bw"] < 12: c = "tonal"
    elif nb >= 2 and e["bw"] >= 20 and e["dur"] <= 60: c = "broadband"
    elif e["b1"] >= 3 and e["b2"] < 3 and e["b3"] < 3: c = "lf_only"
    else: c = "other"
    return c
FIELDS = ["sid", "site", "file", "period", "utc_on", "utc_pk", "iso_pk", "cls"]
if __name__ == "__main__":
    rows = load_index(); out_open, out_blind = [], []
    for r in rows:
        d = np.load(r["path"])
        for e in run_file(d):
            rec = dict(sid=r["sid"], site=r["site"], file=r["file"], period=r["period"], utc_on=r["utc_start"]+e["t_on"], utc_pk=r["utc_start"]+e["t_pk"],
                       iso_pk=iso(r["utc_start"]+e["t_pk"]), cls=classify(e), **e)
            (out_blind if BLIND[0] <= rec["utc_pk"] < BLIND[1] else out_open).append(rec)
    keys = FIELDS + [k for k in out_open[0] if k not in FIELDS]
    for name, L in (("detections_open.csv", out_open), ("SEALED_detections_blind_0800-0300.csv", out_blind)):
        with open(f"{HERE}/{name}", "w", newline="") as f:
            w = csv.DictWriter(f, keys); w.writeheader()
            for x in L: w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in x.items()})
    print("open", len(out_open), "sealed (not inspected)", len(out_blind))
