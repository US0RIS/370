"""Null distribution (time-shifted whole-grid copies on 7 Mar, 9 Mar and 8 Mar after 03:00) and, only with --unblind,
the target statistic (offset 0).  Writes blind_null.json; with --unblind also blind_unblind.json and target_stack.npz.
Station sets: PRIMARY (frozen test) and SECONDARY (exploratory).  Band 3-8 Hz (primary); 1.5-4.5 Hz exploratory."""
import sys, json, numpy as np
from stack import *
UNBLIND = "--unblind" in sys.argv
OFF = null_offsets(1000)
res = {}
for setname, keys, band in (("PRIMARY", PRIMARY, BAND), ("SECONDARY", SECONDARY, BAND), ("PRIMARY_1.5-4.5Hz", PRIMARY, BAND_ALT)):
    sts = [Station(k, band) for k in keys]
    S = stack(sts, OFF); a, b = summarize(S); imp, sink = a[0], b[0]; del S; print(setname, "null done", flush=True)
    # min-p across the two tests, calibrated on the null itself
    def pval(x, null): return (np.sum(null >= x) + 1) / (len(null) + 1)
    pi = np.array([pval(x, np.delete(imp, i)) for i, x in enumerate(imp)]); ps = np.array([pval(x, np.delete(sink, i)) for i, x in enumerate(sink)])
    minp_null = np.minimum(pi, ps)
    r = dict(n=len(OFF), impact_null_q=dict(zip(["50", "90", "95", "99", "99.5"], np.quantile(imp, [.5, .9, .95, .99, .995]).round(3).tolist())),
             sinking_null_q=dict(zip(["50", "90", "95", "99", "99.5"], np.quantile(sink, [.5, .9, .95, .99, .995]).round(3).tolist())),
             impact_null=imp.round(4).tolist(), sinking_null=sink.round(4).tolist(), minp_null=minp_null.round(5).tolist())
    if UNBLIND:
        S0 = stack(sts, [0.0]); (a, la, t0), (b, lb, tb) = summarize(S0)
        p_imp, p_sink = pval(a[0], imp), pval(b[0], sink); pm = min(p_imp, p_sink)
        r["target"] = dict(S_IMPACT=float(a[0]), lat_impact=float(la[0]), t0_impact_s=float(t0[0]), p_impact=float(p_imp),
                           S_SINKING=float(b[0]), lat_sinking=float(lb[0]), t0_sinking_s=float(tb[0]), p_sinking=float(p_sink),
                           p_primary_minp_corrected=float((np.sum(minp_null <= pm) + 1) / (len(minp_null) + 1)))
        np.savez_compressed(f"{HERE}/target_stack_{setname}.npz", S=S0[0], lat=A[:, 0], t0=T0_ALL)
        print(setname, r["target"], flush=True)
    res[setname] = r
json.dump({k: {kk: vv for kk, vv in v.items()} for k, v in res.items()}, open(f"{HERE}/{'blind_unblind' if UNBLIND else 'blind_null'}.json", "w"))
for k, v in res.items(): print(k, "impact null q:", v["impact_null_q"], "sinking null q:", v["sinking_null_q"])
