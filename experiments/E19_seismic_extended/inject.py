"""Sensitivity of the frozen PRIMARY stack by injection, in physical source units.
A synthetic T-phase from arc point j with energy source level ESL (dB re 1 uPa^2 s m^2, the E06/E17 scale) is added to
the 1-s band-power series of every PRIMARY station with an open path:
    received energy E_k = 10^((ESL - TL_E06(r) - blockage_E06 + D_k)/10)  counts^2 s     (D_k: station_transfer.csv)
    shape: (t/tau) exp(1 - t/tau), tau = 5 s + r/200 km s^-1 (emergent T-phase; ESTIMATE), unit integral, onset at
    t0 + TT_kj + N(0, 10 s) (timing scatter of the positive controls).
Power-domain injection = incoherent addition of signal and noise energy (checked against waveform injection in
inject_check.py).  Injections are placed at random null offsets (never on 8 Mar 00:00-03:00).  Detection: the test
statistic (max over the whole grid) exceeds the null 99.5 % quantile (each of the two tests at 0.005, Bonferroni).
Output: injection_results.csv, thresholds_by_lat.csv"""
import sys, json, numpy as np, pandas as pd, concurrent.futures as cf
from stack import *
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import physics as PH
NULL = json.load(open(f"{HERE}/blind_null.json"))["PRIMARY"]
THR = {"IMPACT": NULL["impact_null_q"]["99.5"], "SINKING": NULL["sinking_null_q"]["99.5"]}
TR = pd.read_csv(f"{HERE}/station_transfer.csv").set_index("station").D_db
LATS = np.arange(-42.0, -19.9, 2.0); ESLS = np.arange(190.0, 320.1, 10.0); REPS = 12
STS = None; XY = sta_coords()
def init():
    global STS; STS = [Station(k) for k in PRIMARY if np.isfinite(TR.get(k, np.nan))]
def shape(r):
    tau = 5.0 + r / 200.0; t = np.arange(0, int(8 * tau)) + 0.5; f = (t / tau) * np.exp(1 - t / tau); return f / f.sum()
def one(args):
    test, lat, esl, rep = args
    rng = np.random.default_rng(int(1e6 + 1e4 * rep + 100 * (lat + 50) + esl + (0 if test == "IMPACT" else 7)))
    off = null_offsets(1, seed=int(rng.integers(1e9)))[0]
    t0 = rng.uniform(1170, 2400) if test == "IMPACT" else rng.uniform(1200, 6000)
    j = int(np.argmin(abs(A[:, 0] - lat)))
    lo = int(idx(off + 1170 - LTA_S - 100)); hi = int(idx(off + 6000 + 4200 + 300))
    over = {}
    for st in STS:
        if not OPEN[st.i, j]: continue
        r = R[st.i, j]; hit, blo, bhi = PH.blockage(tuple(A[j]), XY[".".join(st.key.split(".")[:2])])
        E = 10 ** ((esl - PH.tl(r) - (blo + bhi) / 2 + TR[st.key]) / 10)
        f = shape(r); on = int(idx(t0 + off + TT[st.i, j] + rng.normal(0, 10)))
        p = st.power.copy(); seg = p[on:on + len(f)]; p[on:on + len(f)] = np.where(np.isfinite(seg), seg + E * f[:len(seg)], seg)
        x = st.logr.copy(); x[lo:hi] = np.log(stalta(p[lo:hi]))
        over[st.key] = x
    S = stack(STS, [off], logr_over=over, lo=lo, hi=hi)
    a, b = summarize(S); stat, la, tt = (a if test == "IMPACT" else b)
    return dict(test=test, lat=lat, esl=esl, rep=rep, offset=off, t0=t0, stat=float(stat[0]), lat_hat=float(la[0]), t0_hat=float(tt[0]),
                detected=bool(stat[0] > THR[test]), loc_ok=bool(abs(la[0] - lat) <= 1.0))
if __name__ == "__main__":
    jobs = [(t, la, e, r) for t in ("IMPACT", "SINKING") for la in LATS for e in ESLS for r in range(REPS)]
    print(len(jobs), "injections; thresholds", THR, flush=True)
    with cf.ProcessPoolExecutor(3, initializer=init) as ex:
        rows = list(ex.map(one, jobs, chunksize=8))
    df = pd.DataFrame(rows); df.to_csv(f"{HERE}/injection_results.csv", index=False)
    sc = PH.scenario_sel(); out = []
    for (t, la), g in df.groupby(["test", "lat"]):
        p = g.groupby("esl").detected.mean()
        def cross(q):
            above = p[p >= q]; return float(above.index.min()) if len(above) else np.nan
        out.append(dict(test=t, lat=la, ESL50=cross(0.5), ESL90=cross(0.9), p_at_max=float(p.iloc[-1])))
    th = pd.DataFrame(out); th.to_csv(f"{HERE}/thresholds_by_lat.csv", index=False)
    print(th.to_string(index=False))
    print({f"{k[0]}_{k[1]}": round(v[0], 1) for k, v in sc.items()})
