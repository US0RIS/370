"""Expected received levels and arrival windows at the IMOS loggers for (a) surface impact and (b) sinking implosions
from points on the 7th arc (20-41 S). All source parameters are ESTIMATES (ranges stated); transmission loss is a
simple model, not a propagation code. Output: physics_table.csv, fig_physics.png.

Energy source level (half-space / full-space): ESL = 10log10(E_ac * f_band * rho c / (k pi) / 1e-12)  [dB re 1 uPa^2 s m^2],
k = 2 (half-space, surface source), 4 (full-space, deep implosion).
TL = 20log10(1000 m) + 10log10(r / 1000 m) + alpha(f) r  (spherical to 1 km, cylindrical beyond), alpha = Thorp at 50 Hz.
Received SEL = ESL - TL - CL(coupling) - B(bathymetric blockage, estimated) - S(slope/shelf loss at receiver).
Implosion bubble period (Rayleigh-Willis energy form): T = 1.14 rho^0.5 P^(-5/6) E^(1/3)  (SI: rho kg/m3, P Pa
absolute hydrostatic, E = P V joules); checks against Willis TNT form T = 2.11 W^(1/3)/(d+10)^(5/6) within 5 %."""
import numpy as np, math, pandas as pd, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from common import STA, gc_km, HERE, T, hms
from arc import arc
RHO, C = 1025.0, 1500.0
def thorp(fk):  # dB/km, f in kHz
    f2 = fk**2; return 0.11*f2/(1+f2) + 44*f2/(4100+f2) + 2.75e-4*f2 + 0.003
def esl(E_ac, k): return 10*np.log10(E_ac*RHO*C/(k*math.pi)/1e-12)
def tl(r_km, f_hz=50): return 20*math.log10(1000) + 10*math.log10(r_km*1000/1000) + thorp(f_hz/1000)*r_km
def bubble_T(E, depth_m):
    P = 101325 + RHO*9.81*depth_m; return 1.14*RHO**0.5*P**(-5/6)*E**(1/3)
# Estimated bathymetric obstacles (approximate outlines from published bathymetric charts; crest depth vs SOFAR axis ~1000-1200 m)
OBST = {"Broken Ridge": dict(lat=(-32.0, -29.5), lon=(88.0, 100.5), loss=(10, 25)),
        "Naturaliste Plateau": dict(lat=(-35.5, -33.0), lon=(110.0, 114.0), loss=(2, 8)),
        "Exmouth Plateau": dict(lat=(-23.0, -17.0), lon=(111.5, 115.5), loss=(8, 20)),
        "Wallaby/Zenith Plateaus": dict(lat=(-23.5, -20.5), lon=(99.0, 106.0), loss=(2, 8))}
SITE_LOSS = {"PC": (5, 15), "KIM": (10, 30)}   # upslope/canyon (Perth Canyon, 390-436 m) and NW shelf (216 m) - estimates
def gc_path(a, b, n=400):
    la1, lo1, la2, lo2 = map(math.radians, (*a, *b))
    p1 = np.array([math.cos(la1)*math.cos(lo1), math.cos(la1)*math.sin(lo1), math.sin(la1)])
    p2 = np.array([math.cos(la2)*math.cos(lo2), math.cos(la2)*math.sin(lo2), math.sin(la2)])
    w = math.acos(np.clip(p1 @ p2, -1, 1)); s = np.linspace(0, 1, n)
    P = (np.sin((1-s)[:, None]*w)*p1 + np.sin(s[:, None]*w)*p2)/math.sin(w)
    return np.degrees(np.arcsin(P[:, 2])), np.degrees(np.arctan2(P[:, 1], P[:, 0]))
def blockage(a, b):
    la, lo = gc_path(a, b); hit = []; lo_l, hi_l = 0, 0
    for k, o in OBST.items():
        m = (la >= o["lat"][0]) & (la <= o["lat"][1]) & (lo >= o["lon"][0]) & (lo <= o["lon"][1])
        if m.any(): hit.append(k); lo_l += o["loss"][0]; hi_l += o["loss"][1]
    return hit, lo_l, hi_l
# Source scenarios (central, low, high)
M = 1.74e5
IMPACT = dict(v=(200, 120, 250), eta=(1e-4, 1e-5, 1e-3), fband=0.3, CL=(20, 30, 10), k=2)
IMPLO = dict(V=(0.3, 0.02, 3.0), depth=(1000, 300, 4000), eta=(0.05, 0.01, 0.2), fband=0.3, k=4)
def implosion_CL(depth):  # coupling into the SOFAR channel (estimate): near axis 0-3 dB, shallow 5-10 dB, deep 3-10 dB
    return 2 if 600 <= depth <= 1800 else (8 if depth < 600 else 6)
def scenario_sel():
    out = {}
    for lab, j in (("central", 0), ("low", 1), ("high", 2)):
        KE = 0.5*M*IMPACT["v"][j]**2; E = KE*IMPACT["eta"][j]*IMPACT["fband"]
        out[("impact", lab)] = (esl(E, 2) - IMPACT["CL"][j], KE)
        d = IMPLO["depth"][0] if lab != "high" else 1000
        P = 101325 + RHO*9.81*IMPLO["depth"][0]; Ei = P*IMPLO["V"][j]; Ea = Ei*IMPLO["eta"][j]*IMPLO["fband"]
        out[("implosion", lab)] = (esl(Ea, 4) - implosion_CL(IMPLO["depth"][0]), Ei)
    return out
if __name__ == "__main__":
    A = arc(); A = A[(A[:, 0] >= -41) & (A[:, 0] <= -20)]
    sc = scenario_sel()
    for k, v in sc.items(): print(k, "ESL-CL %.1f dB re uPa^2 s m^2, energy %.2e J" % v)
    for V in (0.02, 0.3, 3.0):
        for dpt in (300, 1000, 4000):
            P = 101325 + RHO*9.81*dpt; print(f"implosion V={V} m3 depth {dpt} m: E={P*V:.2e} J  bubble T={1000*bubble_T(P*V, dpt):.1f} ms")
    print("Willis check 1 kg TNT at 1000 m (bubble energy ~1.7e6 J):", 1000*bubble_T(1.7e6, 1000), "ms vs", 1000*2.11/(1010)**(5/6))
    thr = None
    if os.path.exists(f"{HERE}/thresholds.csv"): thr = pd.read_csv(f"{HERE}/thresholds.csv").set_index("site")
    rows = []
    t0a, t0b = T("2014-03-08 00:19:37"), T("2014-03-08 00:40:00")
    for la, lo in A:
        for site, sid in (("PC", "3376"), ("KIM", "3250")):
            r = gc_km((la, lo), STA[sid]); hit, bl, bh = blockage((la, lo), STA[sid])
            TL = tl(r); sl = SITE_LOSS[site]
            row = dict(lat=la, lon=lo, site=site, range_km=round(r), tt_min_lo=r/1.490/60, tt_min_hi=r/1.475/60,
                       imp_arr_first=hms(t0a + r/1.490), imp_arr_last=hms(t0b + r/1.475), TL=TL, block=";".join(hit), block_lo=bl, block_hi=bh)
            for (kind, lab), (s, _) in sc.items():
                mid = s - TL - (bl+bh)/2 - sum(sl)/2
                best = s - TL - bl - sl[0]; worst = s - TL - bh - sl[1]
                row[f"SEL_{kind}_{lab}"] = mid
                if lab == "central": row[f"SEL_{kind}_central_bestpath"] = best; row[f"SEL_{kind}_central_worstpath"] = worst
            rows.append(row)
    df = pd.DataFrame(rows); df.to_csv(f"{HERE}/physics_table.csv", index=False, float_format="%.1f")
    print(df[df.lat.isin([-41, -38, -37, -35, -33, -31, -29, -27, -25, -23, -21])][["lat", "lon", "site", "range_km", "imp_arr_first", "imp_arr_last", "block",
          "SEL_impact_central", "SEL_impact_low", "SEL_impact_high", "SEL_implosion_central", "SEL_implosion_low", "SEL_implosion_high"]].to_string(index=False))
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, site in zip(axs, ("PC", "KIM")):
        g = df[df.site == site]
        for kind, col in (("impact", "C3"), ("implosion", "C0")):
            ax.fill_between(g.lat, g[f"SEL_{kind}_low"], g[f"SEL_{kind}_high"], color=col, alpha=0.15)
            ax.plot(g.lat, g[f"SEL_{kind}_central"], color=col, label=f"{kind} (central; band = low-high scenario)")
        if thr is not None and site in thr.index:
            for c, ls in (("SEL50", "--"), ("SEL90", ":")):
                ax.axhline(thr.loc[site, c], color="k", ls=ls, lw=1, label=f"measured {c[3:]} % detection (injection)")
        ax.set_title({"PC": "Perth Canyon (3376/3315)", "KIM": "Kimberley/Scott Reef (3250)"}[site]); ax.set_xlabel("7th-arc latitude (deg)")
        ax.grid(alpha=0.3)
    axs[0].set_ylabel("received SEL 5-200 Hz (dB re 1 uPa^2 s)"); axs[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{HERE}/fig_physics.png", dpi=120)
