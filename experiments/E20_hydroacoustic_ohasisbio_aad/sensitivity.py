"""E20: PROJECTED (not measured) sensitivity of the 2014 OHASISBIO and AAD recorders to a 7th-arc impact / implosion, by arc
latitude. No waveform was obtainable, so no injection test could be run; these numbers say what a search WOULD reach if the data
were released, and which arc latitudes each receiver could test.
Predicted received SEL: E06 source models and TL unchanged (E06 physics.scenario_sel, physics.tl), minus a path loss from the
geometry class (open 0-3 dB, partial 5-15 dB, blocked/land: untestable) and a receiver loss (OHASISBIO SOFAR-axis moorings 0 dB;
AAD near-bottom MARs at 62-64 S, polar surface duct / slope transition: 10-30 dB, ESTIMATE).
Projected detection threshold: E06 found SEL50 ~ (1-s background RL in band) + 7-9 dB at Perth Canyon. Applied here with the
8 Mar 2014 daily noise PSD from SEANOE 10.17882/51007 (mean of 10-13 and 30-33 Hz, energy-averaged) over a 5-100 Hz band
(OHASISBIO samples at 240 Hz per the literature; not verified from data here): SEL50_proj = PSD + 10log10(95 Hz) + 8 dB. For AAD
(12 kHz, no open noise product) the E06 Perth Canyon SEL50 (110 dB) is used as a placeholder."""
import numpy as np, pandas as pd, json, sys, os
from common20 import *
sys.path.insert(0, f"{ROOT}/experiments/E06_imos_hydroacoustics")
import physics as P
sc = P.scenario_sel()
geo = pd.read_csv(f"{HERE}/geometry_paths.csv"); fl = json.load(open(f"{HERE}/firstlook.json"))["daily_noise_2014_d67"]
PATH = {"open": (0, 3), "partial": (5, 15)}; RX = {"OHASISBIO": (0, 0), "AAD-SORP": (10, 30)}
sel50 = {}
for k in ("MAD", "SSEIR", "SWAMS", "WKER", "NCRO"):
    v = [fl[k][b]["d67"] for b in ("10-13Hz", "30-33Hz")]; psd = 10*np.log10(np.mean(10**(np.array(v)/10)))
    sel50[k] = round(psd + 10*np.log10(95) + 8, 1)
sel50["KER14"] = sel50["CAS14"] = 110.0
rows = []
for _, g in geo[geo.rec.isin(list(sel50))].iterrows():
    net = REC[g.rec]["net"]; row = dict(arc_lat=g.arc_lat, rec=g.rec, cls=g.cls, range_km=g.range_km, SEL50_proj=sel50[g.rec])
    for (kind, lab), (s, _) in sc.items():
        if g.cls in PATH:
            pl = np.mean(PATH[g.cls]); rl = np.mean(RX[net]); row[f"{kind}_{lab}"] = round(s - P.tl(g.range_km) - pl - rl, 1)
        else: row[f"{kind}_{lab}"] = np.nan
    rows.append(row)
df = pd.DataFrame(rows); df.to_csv(f"{HERE}/sensitivity_projected.csv", index=False)
print("projected SEL50 (dB re 1 uPa^2 s):", sel50)
pv = df[df.arc_lat.isin([-43.75, -42.0, -40.0, -38.0, -36.0, -34.0, -32.0, -30.0, -28.0, -26.0, -24.0, -22.0, -20.0])]
for kind in ("impact", "implosion"):
    t = pv.pivot(index="arc_lat", columns="rec", values=f"{kind}_high") - pv.pivot(index="arc_lat", columns="rec", values="SEL50_proj")
    print(f"\n{kind} HIGH scenario: predicted SEL minus projected SEL50 (dB; NaN = blocked/land path)"); print(t.round(0).to_string())
    t = pv.pivot(index="arc_lat", columns="rec", values=f"{kind}_central") - pv.pivot(index="arc_lat", columns="rec", values="SEL50_proj")
    print(f"\n{kind} CENTRAL scenario: predicted SEL minus projected SEL50 (dB)"); print(t.round(0).to_string())
json.dump(sel50, open(f"{HERE}/sel50_projected.json", "w"), indent=1)
