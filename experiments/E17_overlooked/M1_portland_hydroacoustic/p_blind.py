"""Pre-registered blind search at Portland 3274 (see ../FREEZE.md, section M1). Single logger.
Usage: python3 p_blind.py null | unblind"""
import sys, json, numpy as np, pandas as pd
from p_common import *
from common import T, gc_km
from arc import arc
from classify2 import classify2
SNR_MIN = {"primary": 6.0, "secondary": 9.0}
T0A, T0B = T("2014-03-08 00:19:37"), T("2014-03-08 00:40:00")
BLIND = (T("2014-03-08 00:00:00"), T("2014-03-08 03:00:00"))
CMIN, CMAX = 1.475, 1.490; CU = CLOCK_UNC_S
A = arc(); A = A[(A[:, 0] >= -41) & (A[:, 0] <= -31)]          # paths to Portland clear of Australia (geometry.py)
R = np.array([gc_km(tuple(p), STA) for p in A])
REC = pd.read_csv(f"{HERE}/recordings.csv")
REC["t0"] = [T(s[:19]) + float("0." + s[20:]) for s in REC.utc_start]; REC["t1"] = REC.t0 + REC.dur_s
def rec_overlap(a, b): return float(np.clip(np.minimum(REC.t1, b) - np.maximum(REC.t0, a), 0, None).sum())
def load(unblind):
    d = pd.read_csv(f"{HERE}/detections_open.csv")
    if unblind: d = pd.concat([d, pd.read_csv(f"{HERE}/SEALED_detections_blind_0800-0300.csv")], ignore_index=True)
    return classify2(d)
def statistic(det, shift, lam):
    a0, b0 = T0A + shift, T0B + shift
    SI = np.zeros(len(A)); SM = np.zeros(len(A)); cov = np.zeros(len(A))
    for i, rr in enumerate(R):
        wa, wb = a0 + rr/CMAX - 20 - CU, b0 + rr/CMIN + 30 + CU
        m = (det[:, 0] >= wa) & (det[:, 0] <= wb) if len(det) else np.zeros(0, bool)
        SI[i] = det[m, 1].max() if m.any() else 0.0
        ma, mb = a0 + 300 + rr/CMAX - CU, b0 + 3600 + rr/CMIN + CU
        m2 = (det[:, 0] >= ma) & (det[:, 0] <= mb) if len(det) else np.zeros(0, bool)
        rec = rec_overlap(ma, mb); mu = lam*rec; n = int(m2.sum())
        SM[i] = (n*np.log(n/mu) - (n - mu)) if (n > mu and mu > 0) else 0.0; cov[i] = rec
    return dict(S_I=float(SI.max()), lat_I=float(A[SI.argmax(), 0]), S_M=float(SM.max()), lat_M=float(A[SM.argmax(), 0]),
                cov_impact_frac=None, cov_min_s=float(cov.min()))
def valid_shift(shift, cov_ref):
    a, b = T0A + shift - 60, T0B + shift + 3600 + R.max()/CMIN + 60
    if not (b < BLIND[0] or a > BLIND[1]): return False
    return rec_overlap(T0A + shift + 300, T0B + shift + 3600 + R.max()/CMIN) >= 0.8*cov_ref
def run(mode):
    d = load(mode == "unblind"); res = {}
    cov_ref = rec_overlap(T0A + 300, T0B + 3600 + R.max()/CMIN)
    # impact-window recorded fraction per arc point (target night)
    covI = [rec_overlap(T0A + r/CMAX - 20 - CU, T0B + r/CMIN + 30 + CU)/((T0B + r/CMIN + 30 + CU) - (T0A + r/CMAX - 20 - CU)) for r in R]
    for lab, snr in SNR_MIN.items():
        c = d[d.period.str.startswith("C") & d.cand & (d.snr >= snr)]
        lam = len(c)/REC[REC.period.str.startswith("C")].dur_s.sum()
        det = d[d.cand & (d.snr >= snr)][["utc_pk", "snr"]].values
        shifts = [k*900.0 for k in range(-400, 400) if k != 0 and valid_shift(k*900.0, cov_ref)]
        null = [statistic(det, s, lam) for s in shifts]
        r = dict(n_null=len(null), lam_per_h=lam*3600, null_S_I=[n["S_I"] for n in null], null_S_M=[n["S_M"] for n in null],
                 impact_window_recorded_fraction=dict(zip([float(x) for x in A[:, 0]], [round(x, 3) for x in covI])))
        if mode == "unblind":
            o = statistic(det, 0.0, lam); r["obs"] = o
            for st in ("S_I", "S_M"):
                nv = np.array(r[f"null_{st}"]); r[f"p_{st}"] = float((1 + (nv >= o[st]).sum())/(1 + len(nv)))
        res[lab] = r
        print(lab, "n_null", len(null), "lam/h %.2f" % (lam*3600), "null S_I q50/q95 %.1f/%.1f" % tuple(np.percentile(r["null_S_I"], [50, 95])),
              "S_M q50/q95 %.2f/%.2f" % tuple(np.percentile(r["null_S_M"], [50, 95])))
        if mode == "unblind": print("   OBS", r["obs"], "p_S_I %.3f p_S_M %.3f" % (r["p_S_I"], r["p_S_M"]))
    print("impact-window recorded fraction (target):", {float(a): round(x, 2) for a, x in zip(A[::4, 0], covI[::4])})
    json.dump(res, open(f"{HERE}/blind_{mode}.json", "w"), indent=1, default=float)
if __name__ == "__main__": run(sys.argv[1])
