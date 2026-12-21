"""Pre-registered blind search (see FREEZE.md). Usage: python3 blind.py null   (null distribution only, blind file untouched)
                                                      python3 blind.py unblind (adds the real-origin statistic)"""
import sys, json, numpy as np, pandas as pd
from scipy import stats
from common import *
from arc import arc
from classify2 import classify2
SNR_MIN = {"primary": 6.0, "secondary": 9.0}
T0A, T0B = T("2014-03-08 00:19:37"), T("2014-03-08 00:40:00")
BLIND = (T("2014-03-08 00:00:00"), T("2014-03-08 03:00:00"))
CMIN, CMAX = 1.475, 1.490
A = arc(); A = A[(A[:, 0] >= -41) & (A[:, 0] <= -20)]
def load(unblind):
    d = pd.read_csv(f"{HERE}/detections_open.csv")
    if unblind: d = pd.concat([d, pd.read_csv(f"{HERE}/SEALED_detections_blind_0800-0300.csv")], ignore_index=True)
    return classify2(d)
REC = pd.read_csv(f"{HERE}/recordings.csv")
REC["t0"] = [T(s[:19]) + float("0." + s[20:]) for s in REC.utc_start]; REC["t1"] = REC.t0 + REC.dur_s
def rec_overlap(sid, a, b):
    r = REC[REC.sid == int(sid)]; return float(np.clip(np.minimum(r.t1, b) - np.maximum(r.t0, a), 0, None).sum())
def rates(d, sids, snr):
    out = {}
    for s in sids:
        c = d[(d.sid == int(s)) & d.period.str.startswith("C") & d.cand & (d.snr >= snr)]
        h = REC[(REC.sid == int(s)) & REC.period.str.startswith("C")].dur_s.sum()
        out[s] = len(c) / h
    return out  # per second
def ranges(sids): return {s: np.array([gc_km(tuple(p), STA[s]) for p in A]) for s in sids}
def statistic(d, shift, sids, snr, lam, R):
    """returns S_I, S_I2, S_M, argmax lats, and recorded-coverage seconds"""
    det = {s: d[(d.sid == int(s)) & d.cand & (d.snr >= snr)][["utc_pk", "snr"]].values for s in sids}
    a0, b0 = T0A + shift, T0B + shift
    SI = np.zeros(len(A)); SM = np.zeros(len(A)); cov = np.zeros(len(A)); SI2 = np.zeros(len(A))
    for s in sids:
        x = det[s]; r = R[s]
        for i, rr in enumerate(r):
            wa, wb = a0 + rr/CMAX - 20, b0 + rr/CMIN + 30
            m = (x[:, 0] >= wa) & (x[:, 0] <= wb) if len(x) else np.zeros(0, bool)
            SI[i] += x[m, 1].max() if m.any() else 0.0
            ma, mb = a0 + 300 + rr/CMAX, b0 + 3600 + rr/CMIN
            m2 = (x[:, 0] >= ma) & (x[:, 0] <= mb) if len(x) else np.zeros(0, bool)
            rec = rec_overlap(s, ma, mb); mu = lam[s]*rec; n = int(m2.sum())
            SM[i] += (n*np.log(n/mu) - (n - mu)) if (n > mu and mu > 0) else 0.0
            cov[i] += rec
    # S_I2: coherent single-origin impact statistic: max over lat & origin time (10-s grid) of sum over stations of max SNR in
    # [t0 + r/1.490 - 20 s, t0 + r/1.475 + 30 s]
    best2 = 0.0; arg2 = None
    for i in range(len(A)):
        for t0 in np.arange(a0, b0 + 1, 10.0):
            tot = 0.0
            for s in sids:
                x = det[s]; rr = R[s][i]
                if len(x):
                    m = (x[:, 0] >= t0 + rr/CMAX - 20) & (x[:, 0] <= t0 + rr/CMIN + 30)
                    if m.any(): tot += x[m, 1].max()
            if tot > best2: best2, arg2 = tot, (A[i, 0], t0 - shift)
    return dict(S_I=SI.max(), lat_I=A[SI.argmax(), 0], S_M=SM.max(), lat_M=A[SM.argmax(), 0], S_I2=best2, arg_I2=arg2, cov_min=cov.min())
def valid_shift(shift, sids, cov_ref):
    a, b = T0A + shift - 60, T0B + shift + 3600 + 4800/CMIN + 60
    if not (b < BLIND[0] or a > BLIND[1]): return False
    for s in sids:  # require >=80% of the reference recorded coverage of the widest (implosion) window at the farthest station
        rr = max(gc_km(tuple(p), STA[s]) for p in A)
        if rec_overlap(s, T0A + shift + 300, T0B + shift + 3600 + rr/CMIN) < 0.8*cov_ref[s]: return False
    return True
def run(mode):
    d = load(mode == "unblind"); res = {}
    for label, sids in (("A_3376+3250", ["3376", "3250"]), ("B_3315+3376+3250", ["3315", "3376", "3250"]), ("C_3376", ["3376"]), ("D_3315+3376", ["3315", "3376"])):
        R = ranges(sids)
        cov_ref = {s: rec_overlap(s, T0A + 300, T0B + 3600 + max(R[s])/CMIN) for s in sids}
        for snrlab, snr in SNR_MIN.items():
            lam = rates(d, sids, snr)
            if "3315" in sids: lam["3315"] = lam.get("3315") if np.isfinite(lam.get("3315", np.nan)) and lam["3315"] > 0 else lam["3376"]
            shifts = [k*900.0 for k in range(-400, 400) if k != 0 and valid_shift(k*900.0, sids, cov_ref)]
            null = [statistic(d, sh, sids, snr, lam, R) for sh in shifts]
            key = f"{label}|{snrlab}"
            res[key] = dict(n_null=len(null), lam_per_h={s: lam[s]*3600 for s in sids},
                            null_S_I=[n["S_I"] for n in null], null_S_M=[n["S_M"] for n in null], null_S_I2=[n["S_I2"] for n in null],
                            null_shifts_h=[s/3600 for s in shifts])
            if mode == "unblind":
                o = statistic(d, 0.0, sids, snr, lam, R); res[key]["obs"] = {k: (v if not isinstance(v, (np.floating,)) else float(v)) for k, v in o.items()}
                for st in ("S_I", "S_M", "S_I2"):
                    nv = np.array(res[key][f"null_{st}"]); res[key][f"p_{st}"] = float((1 + (nv >= o[st]).sum())/(1 + len(nv)))
            nv = res[key]
            print(key, "n_null", nv["n_null"], "lam/h", {k: round(v, 2) for k, v in nv["lam_per_h"].items()},
                  "null S_I q50/q95 %.1f/%.1f" % tuple(np.percentile(nv["null_S_I"], [50, 95])),
                  "S_M q50/q95 %.2f/%.2f" % tuple(np.percentile(nv["null_S_M"], [50, 95])),
                  "S_I2 q50/q95 %.1f/%.1f" % tuple(np.percentile(nv["null_S_I2"], [50, 95])))
            if mode == "unblind":
                print("   OBS", nv["obs"], " p:", {k: round(nv[f"p_{k}"], 3) for k in ("S_I", "S_M", "S_I2")})
    json.dump(res, open(f"{HERE}/blind_{mode}.json", "w"), default=float, indent=1)
if __name__ == "__main__": run(sys.argv[1])
