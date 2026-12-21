"""Injection tests: synthetic long-range transients added to calibrated pressure of CONTROL files, full feature +
detector + classification chain re-run, detection probability vs received level.
Waveforms: (a) 'tphase': Gaussian noise band-passed 8-100 Hz, envelope 1-s linear rise + exp decay tau=3 s (SOFAR-spread
arrival); (b) 'impulse': same band, rise 0.05 s, tau=0.3 s (weakly dispersed). Level = SEL in 5-200 Hz, dB re 1 uPa^2 s."""
import numpy as np, pandas as pd, sys, os
from scipy import signal
from multiprocessing import Pool
import imos_reader as R, features as F, detect as D
from classify2 import classify2
from common import *
LEVELS = np.arange(100, 134, 3)
def synth(kind, fs, rng):
    n = int(25 * fs); t = np.arange(n) / fs
    x = rng.standard_normal(n); sos = signal.butter(4, [8, 100], btype="band", fs=fs, output="sos"); x = signal.sosfiltfilt(sos, x)
    rise, tau = (1.0, 3.0) if kind == "tphase" else (0.05, 0.3)
    env = np.where(t < rise, t / rise, np.exp(-(t - rise) / tau)); x *= env
    return x / np.sqrt((x**2).sum() / fs)  # unit SEL (1 uPa^2 s)
def job(args):
    sid, path, kind, seed = args
    rng = np.random.default_rng(seed)
    d0 = np.load(path); src = ROOT + str(d0["src"]); rr = R.read_dat(src)
    p = R.to_pressure(rr["volts"], rr["fs"], sid, f"{ROOT}/mh370/MH370/Calibration"); fs = rr["fs"]
    out = []
    for L in LEVELS:
        s = synth(kind, fs, rng) * 10**(L/20)
        tinj = rng.uniform(20, len(p)/fs - 45); i0 = int(tinj * fs)
        q = p.copy(); q[i0:i0+len(s)] += s
        feat = F.features_from_pressure(q, fs)
        ev = D.run_file(feat)
        if ev:
            df = pd.DataFrame(ev); df["cls"] = [D.classify(e) for e in ev]; df["sid"] = sid; df["file"] = "x"; df["utc_pk"] = df.t_pk
            df = classify2(df)
            pk_expect = tinj + (1.0 if kind == "tphase" else 0.05)
            m = df[(df.t_pk > tinj - 3) & (df.t_pk < tinj + 10)]
        else: m = pd.DataFrame()
        best = m.sort_values("snr").iloc[-1] if len(m) else None
        out.append(dict(sid=sid, kind=kind, level=L, file=os.path.basename(path), bg_rms=float(10*np.log10(np.median(feat["band_ms"][:3].sum(0)))),
                        det_any=best is not None, snr=float(best.snr) if best is not None else 0.0, cls2=best.cls2 if best is not None else "",
                        cand=bool((m.cls2 == "candidate").any()) if len(m) else False,
                        cand_snr=float(m[m.cls2 == "candidate"].snr.max()) if len(m) and (m.cls2 == "candidate").any() else 0.0))
    return out
if __name__ == "__main__":
    rows = [r for r in load_index() if r["period"].startswith("C") and r["sid"] in ("3376", "3250")]
    rng = np.random.default_rng(42); jobs = []
    for sid in ("3376", "3250"):
        rs = [r for r in rows if r["sid"] == sid]; pick = rng.choice(len(rs), 50, replace=False)
        for kind in ("tphase", "impulse"):
            jobs += [(sid, rs[i]["path"], kind, int(rng.integers(1e9))) for i in pick]
    res = []
    with Pool(4) as pool:
        for o in pool.imap_unordered(job, jobs): res += o
    pd.DataFrame(res).to_csv(f"{HERE}/injection_results.csv", index=False); print("done", len(res))
