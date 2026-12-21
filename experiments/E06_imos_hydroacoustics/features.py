"""Per-file calibrated features for all downloaded IMOS files.
Band mean-square pressure (uPa^2) every 0.1 s in 5 bands, a 0.5-s LF spectrogram (0-250 Hz, dB re uPa^2/Hz),
1-s kurtosis, and a whole-file Welch PSD. Output: data/cache/imos/features/<sid>/<file>.npz"""
import os, glob, sys, numpy as np
from scipy import signal, stats
from multiprocessing import Pool
import imos_reader as R

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../data/cache/imos"))
CALDIR = f"{ROOT}/mh370/MH370/Calibration"
OUT = f"{ROOT}/features"
BANDS = [(5, 20), (20, 60), (60, 200), (200, 700), (700, 2500)]
HOP = 0.1

def file_list():
    L = []
    for sid, sub in [("3376", "3376_PerthCanyon"), ("3315", "3315_PerthCanyon"), ("3250", "3250_ScottReef")]:
        L += [(sid, p) for p in glob.glob(f"{ROOT}/mh370/MH370/{sub}/*.DAT")]
    for sid in ["3376", "3250"]:
        L += [(sid, p) for p in glob.glob(f"{ROOT}/raw/{sid}/*.DAT")]
    return sorted(L)

def stft_ms(x, fs, nper, hop):
    w = signal.windows.hann(nper)
    f, t, Z = signal.stft(x, fs=fs, window=w, nperseg=nper, noverlap=nper - hop, boundary=None, padded=False)
    psd = (np.abs(Z) ** 2) * 2.0 / (fs * (w ** 2).sum()) * (w.sum() ** 2)  # scipy scales Z by 1/sum(w)
    return f, t, psd  # one-sided PSD (uPa^2/Hz)

def features_from_pressure(p, fs):
    out = {}
    lf = signal.decimate(p, 12, ftype="fir", zero_phase=True)  # 500 Hz
    fsl = fs / 12
    f1, t1, P1 = stft_ms(lf, fsl, 256, int(round(HOP * fsl)))
    f2, t2, P2 = stft_ms(p, fs, 1024, int(round(HOP * fs)))
    n = min(len(t1), len(t2))
    bp = []
    for lo, hi in BANDS:
        if hi <= 200:
            m = (f1 >= lo) & (f1 < hi); bp.append(P1[m, :n].sum(0) * (f1[1] - f1[0]))
        else:
            m = (f2 >= lo) & (f2 < hi); bp.append(P2[m, :n].sum(0) * (f2[1] - f2[0]))
    out["band_ms"] = np.array(bp, dtype=np.float32)          # (5, n) mean-square pressure in band, uPa^2
    out["t"] = (t1[:n]).astype(np.float32)                   # s after first sample (frame centre)
    k = 5; m5 = (P1.shape[1] // k) * k
    out["spec_lf"] = (10 * np.log10(P1[:, :m5].reshape(len(f1), -1, k).mean(2) + 1e-3)).astype(np.float16)
    out["f_lf"] = f1.astype(np.float32)
    # kurtosis per 1 s, LF band 5-200 Hz and HF band 200-2500 Hz
    b, a = signal.butter(4, [5, 200], btype="band", fs=fsl, output="ba")
    xl = signal.filtfilt(b, a, lf); nl = int(fsl)
    out["kurt_lf"] = stats.kurtosis(xl[: len(xl) // nl * nl].reshape(-1, nl), axis=1).astype(np.float32)
    sos = signal.butter(4, [200, 2500], btype="band", fs=fs, output="sos")
    xh = signal.sosfiltfilt(sos, p); nh = int(fs)
    out["kurt_hf"] = stats.kurtosis(xh[: len(xh) // nh * nh].reshape(-1, nh), axis=1).astype(np.float32)
    fw, pw = signal.welch(p, fs=fs, nperseg=6000, noverlap=3000)
    out["psd_f"] = fw.astype(np.float32); out["psd"] = (10 * np.log10(pw + 1e-6)).astype(np.float32)
    return out

def process(job):
    sid, path = job
    name = os.path.basename(path)[:-4]
    o = f"{OUT}/{sid}/{name}.npz"
    if os.path.exists(o): return o
    r = R.read_dat(path)
    p = R.to_pressure(r["volts"], r["fs"], sid, CALDIR)
    feat = features_from_pressure(p, r["fs"])
    utc = R.utc_from_clock(sid, r["clock_start"])
    np.savez_compressed(o, utc_start=utc, fs=r["fs"], nsamp=r["nsamp"], overload=r["overload"],
                        src=path.replace(ROOT, ""), counts_min=0, **feat)
    return o

if __name__ == "__main__":
    for s in ["3376", "3315", "3250"]: os.makedirs(f"{OUT}/{s}", exist_ok=True)
    jobs = file_list(); print(len(jobs), "files")
    with Pool(4) as pool:
        for i, o in enumerate(pool.imap_unordered(process, jobs, chunksize=4)):
            if i % 100 == 0: print(i, o, flush=True)
