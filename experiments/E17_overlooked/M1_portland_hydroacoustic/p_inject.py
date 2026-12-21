"""Injection sensitivity at Portland: E06 inject.synth waveforms added to 50 random control files (both waveforms,
12 levels), full chain re-run. Output injection_results.csv, thresholds.csv (SEL50/SEL90, candidate class, SNR>=6 dB)."""
import numpy as np, pandas as pd, os, glob
from multiprocessing import Pool
from p_common import *
import features as F, detect as D, inject as I
from classify2 import classify2
LEVELS = np.arange(100, 145, 3)
def job(args):
    path, kind, seed = args; rng = np.random.default_rng(seed)
    d0 = np.load(path); rr = R.read_dat(CACHE + str(d0["src"])); p = R.to_pressure(rr["volts"], rr["fs"], "3274", CALDIR); fs = rr["fs"]
    out = []
    for L in LEVELS:
        s = I.synth(kind, fs, rng)*10**(L/20); tinj = rng.uniform(20, len(p)/fs - 45); i0 = int(tinj*fs)
        q = p.copy(); q[i0:i0+len(s)] += s
        feat = F.features_from_pressure(q, fs); ev = D.run_file(feat); m = pd.DataFrame()
        if ev:
            df = pd.DataFrame(ev); df["cls"] = [D.classify(e) for e in ev]; df["sid"] = 3274; df["file"] = "x"; df["utc_pk"] = df.t_pk
            df = classify2(df); m = df[(df.t_pk > tinj - 3) & (df.t_pk < tinj + 10)]
        c = m[m.cls2 == "candidate"] if len(m) else m
        out.append(dict(kind=kind, level=L, file=os.path.basename(path), bg_rms=float(10*np.log10(np.median(feat["band_ms"][:3].sum(0)))),
                        det_any=len(m) > 0, cand=len(c) > 0, cand_snr=float(c.snr.max()) if len(c) else 0.0))
    return out
if __name__ == "__main__":
    rec = pd.read_csv(f"{HERE}/recordings.csv"); rec = rec[rec.period.str.startswith("C")]
    rng = np.random.default_rng(4242); pick = rng.choice(len(rec), 50, replace=False)
    jobs = [(f"{FEAT}/{rec.iloc[i].file[:-4]}.npz", k, int(rng.integers(1e9))) for i in pick for k in ("tphase", "impulse")]
    res = []
    with Pool(6) as pool:
        for o in pool.imap_unordered(job, jobs): res += o
    d = pd.DataFrame(res); d.to_csv(f"{HERE}/injection_results.csv", index=False)
    d["det6"] = d.cand & (d.cand_snr >= 6); g = d.groupby(["kind", "level"]).det6.mean().unstack(0); print(g.round(2))
    rows = []
    for kind in g.columns:
        lv, p = g.index.values, g[kind].values
        def cross(q):
            i = np.where(p >= q)[0]
            if not len(i): return np.nan
            i = i[0]; return lv[i] if i == 0 else lv[i-1] + (q-p[i-1])/(p[i]-p[i-1])*(lv[i]-lv[i-1])
        rows.append(dict(site="POR", kind=kind, SEL50=cross(.5), SEL90=cross(.9), pmax=p.max(), bg_rms_med=d.bg_rms.median()))
    t = pd.DataFrame(rows); print(t.round(1)); t.to_csv(f"{HERE}/thresholds.csv", index=False, float_format="%.1f")
