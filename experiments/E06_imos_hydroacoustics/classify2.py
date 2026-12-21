"""Second-stage classes (defined on control data only, before the blind analysis):
 airgun   : broadband event that is part of a periodic train in the same file (>=3 consecutive inter-event
            intervals within +-1.5 s of their median, median 6-30 s)
 local    : high-frequency content at the event peak comparable to the low-frequency excess (700-2500 Hz SNR >= 3 dB
            and >= half the 5-200 Hz SNR in dB); long-range (>1000 km) SOFAR arrivals lose this band, so these are
            local/biological sources. (v1 also used 1-s HF kurtosis >= 10 over the event span; dropped because the
            ubiquitous local clicks at Kimberley then vetoed ~50 % of injected long-range transients.)
 harmonic : broadband-flagged but >55 % of excess energy in the 8 strongest 1.95-Hz bins (harmonic whale calls;
            threshold = 90th percentile of airgun-train events at Perth Canyon)
 candidate: remaining 'broadband' events (5-200 Hz, >=2 sub-bands >=3 dB, bandwidth >= 20 Hz, tonality <= 0.6, dur <= 60 s)"""
import numpy as np, pandas as pd
def periodic_mask(times):
    t = np.sort(times); m = np.zeros(len(t), bool)
    if len(t) < 4: return m
    iei = np.diff(t)
    for i in range(len(iei) - 2):
        w = iei[i:i+3]; med = np.median(w)
        if 6 <= med <= 30 and np.all(np.abs(w - med) <= 1.5): m[i:i+4] = True
    return m
def classify2(d):
    d = d.copy(); d["cls2"] = d["cls"]
    bb = d.cls == "broadband"
    loc = bb & (d.b5 >= 3) & (d.b5 >= 0.5*d.snr); d.loc[loc, "cls2"] = "local"
    d.loc[bb & ~loc & (d.peaky > 0.55), "cls2"] = "harmonic"
    for f, g in d[bb].groupby(["sid", "file"]):
        g = g.sort_values("utc_pk"); m = periodic_mask(g.utc_pk.values)
        d.loc[g.index[m], "cls2"] = "airgun"
    d.loc[bb & (d.cls2 == "broadband"), "cls2"] = "candidate"
    d["cand"] = d.cls2 == "candidate"
    return d
if __name__ == "__main__":
    d = classify2(pd.read_csv("detections_open.csv")); r = pd.read_csv("recordings.csv"); r["h"] = r.dur_s / 3600
    c = d[d.period.str.startswith("C")]; hh = r[r.period.str.startswith("C")].groupby("sid").h.sum()
    print(c.groupby(["sid", "cls2"]).size().unstack(fill_value=0))
    for th in [4, 6, 9, 12, 15]:
        x = c[(c.cls2 == "candidate") & (c.snr >= th)].groupby("sid").size()
        print("candidate snr>=", th, "rate per recorded hour", (x / hh).round(2).to_dict())
