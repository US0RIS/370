"""Closest approach of E02 posterior paths (19:41-00:19) to island instrument sites.
Paths interpolated linearly in lat/lon at 60 s between handshake positions (error << 10 km)."""
import numpy as np, json, sys
SITES = {"Cocos (II.COCO / IM.I06)": (-12.19, 96.83), "Christmas I. (AU.XMIS)": (-10.45, 105.69),
         "Diego Garcia (II.DGAR / IM.I52)": (-7.41, 72.45), "Cape Leeuwin H01": (-34.89, 114.15),
         "Shannon IS04": (-34.60, 116.36)}
def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    a = np.sin((la2-la1)/2)**2 + np.cos(la1)*np.cos(la2)*np.sin((lo2-lo1)/2)**2
    return 2*6371*np.arcsin(np.sqrt(a))
out = {}
for mode, w in [("LNAV", .56), ("CTT", .39), ("CTH", .05)]:
    d = np.load(f"experiments/E02_path_ensemble/out/{mode}_samples.npz")
    t, la, lo = d["times"][:6], d["lat"][:6], d["lon"][:6]   # 19:41..00:11
    tt = np.arange(t[0], t[-1], 60.0)
    LA = np.array([np.interp(tt, t, la[:, i]) for i in range(la.shape[1])])
    LO = np.array([np.interp(tt, t, lo[:, i]) for i in range(lo.shape[1])])
    out[mode] = {}
    for s, (sla, slo) in SITES.items():
        dist = hav(LA, LO, sla, slo); k = dist.argmin(1)
        dmin = dist[np.arange(len(k)), k]; tmin = tt[k]
        out[mode][s] = {"min_km_q05": float(np.quantile(dmin, .05)), "min_km_median": float(np.median(dmin)),
                        "min_km_q95": float(np.quantile(dmin, .95)), "frac_within_100km": float((dmin < 100).mean()),
                        "frac_within_300km": float((dmin < 300).mean()),
                        "time_utc_median_h": float(np.median(tmin)/3600 - 24*(np.median(tmin) > 86400))}
json.dump(out, open("experiments/E17_overlooked/proximity/island_proximity.json", "w"), indent=1)
for m in out:
    for s, v in out[m].items(): print(m, s, {k: round(x, 2) for k, x in v.items()})
