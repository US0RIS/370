"""Line-based update of status / status_note in catalog/hypotheses.yaml (the file is generated, but earlier rounds
annotated it in place; this keeps that convention). Validates YAML after writing."""
import re, yaml, sys, os
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
FN = f"{ROOT}/catalog/hypotheses.yaml"
U = {  # id: (new status or None to keep, note)
 "H081": (None, "E06 negative (Perth Canyon blind search). E17: third IMOS receiver Portland 3274 added (31-41 S paths); pre-registered blind S_I/S_M null, p = 1.0; no candidate in any window"),
 "H082": ("negative", "E06: Kimberley 3250 blind search negative; paths from the southern arc blocked/30-60 dB short"),
 "H095": (None, "E06/E17: no qualifying impact-window detection at Perth Canyon or Portland, so no doublet analysis possible"),
 "H097": ("negative", "E06 (Perth Canyon, Kimberley) and E17 (Portland 3274, 31-41 S) pre-registered implosion-train searches: null (p = 1.0). Sensitivity-limited: central-case levels 10-40 dB below measured SEL50"),
 "H105": ("negative", "E06/E17: no implosion detections to analyse"),
 "H079": (None, "E17: EarthScope lists IM/AU H01W1-3 metadata but dataselect returns HTTP 204 (no data) for 2014-03-08 (and 2005/2020 test dates). Inaccessible here; needs CTBTO vDEC"),
 "H080": (None, "E17: EarthScope lists IM H08N1-3/S1-3 metadata; dataselect HTTP 204 for Mar 2014. Inaccessible here"),
 "H083": (None, "E17: OHASISBIO not on any reachable host (seanoe.org connect_rejected)"),
 "H086": (None, "E17: IS04 and IS06 waveforms HTTP 204 at EarthScope for Mar 2014; IS52 served only from early Apr 2014. Physics rule-out stands"),
 "H070": (None, "E17: Cocos IS06 data not served (HTTP 204); posterior closest approach to Cocos median 415-460 km (1-2 % within 100 km) at ~21:10-21:20"),
 "H088": (None, "E17 M3: bottom-pressure attenuation exp(-kh) ~ 1e-25 for 500 m waves at 4.5 km depth; naive energy-scaled long-wave bound <= 0.3 mm vs ~1 mm noise; www.ndbc.noaa.gov blocked"),
 "H092": (None, "E17 M3: acoustic energy to atmosphere ~3e7 J (1 % of KE) = 8e-6 x Beirut 2020; scaled TEC <= 1e-3 TECU vs ~0.02 noise; GNSS hosts (gnss.ga.gov.au, gage-data.earthscope.org, cddis.nasa.gov) blocked"),
 "H164": ("negative", "E11 XBT + E17 GDAS sfcshp (all GTS ship reports 7 Mar 09Z-8 Mar 09Z): 69 ship reports in region during 18:22-00:19; none within 100 km of any posterior track position (closest 198 km); nearest ship to any end point >= 1,222 km"),
 "H018": (None, "E17 M2 (GDAS AMDAR/AIREP): known airliners near the route: LH779 (E-AMDAR) ~25-35 min ahead over Penang-VAMPI-MEKAR area 17:13-17:55; AFZA02 (ZA AMDAR) through the 18:22-19:41 corridor ~1 h behind; after 19:41 2.6 % of posterior paths pass within 100 km of an AMDAR report. No sighting reports are known; candidate witnesses only"),
 "H185": (None, "E17 M2: decoded GDAS aircft/aircar dumps; 153 AMDAR/ACARS flights in 50S-25N 55-125E; flights airborne in the VIIRS/MODIS/DMSP windows listed as known-position positive controls (sat_window_flights.csv)"),
 "H060": (None, "E17: WSPR spot archives unreachable (wsprnet.org, db1.wspr.live, wspr.live blocked); not independently testable here. External pre-registered test exists (third-party, not adopted as evidence)"),
 "H207": (None, "E17: no 2014 lightning data on any reachable host (wwlln.net blocked; no open 2014 bucket)"),
 "H027": (None, "E17: www.bom.gov.au and thredds.nci.org.au blocked; BMKG/TMD/IMD archives not public"),
 "H028": (None, "E17: not publicly archived; agency request only"),
 "H069": (None, "E17: nearest open seismometers to the post-18:22 route (GE.LHMI ~160 km from the 18:22 fix; COCO >= 190 km for 95 % of posterior) are far beyond jet-noise coupling range"),
 "H100": (None, "E17: recommended next (cheap): extend the E04b island-station stack to 00:20-02:00 with additional open stations G.PAF, G.CRZF, AU.MAW, G.DRV, II.PALK, GE.HMDM/KAAM (EarthScope inventory)"),
 "H199": (None, "E17: Movebank blocked (www.movebank.org)"),
 "H203": (None, "E17: only seismometers (GE.HMDM, GE.KAAM, IN.MNC) are on EarthScope; no open hydrophones"),
 "H168": (None, "E17: superdarn.ca blocked; physics rule-out stands"),
}
L = open(FN).read().split("\n")
idx = {}
for i, l in enumerate(L):
    m = re.match(r"^- id: (H\d{3})$", l)
    if m: idx[m.group(1)] = i
order = sorted(idx.values()) + [len(L)]
nxt = {i: order[k+1] for k, i in enumerate(order[:-1])}
for hid in sorted(U, key=lambda h: -idx[h]):
    s, note = U[hid]; a = idx[hid]; b = nxt[a]
    block = L[a:b]
    js = [j for j, l in enumerate(block) if l.startswith("  status: ")][0]
    if s: block[js] = f"  status: {s}"
    jn = [j for j, l in enumerate(block) if l.startswith("  status_note: ")]
    q = note.replace('"', "'")
    if jn:
        old = block[jn[0]].split(": ", 1)[1].strip().strip('"')
        if "E17" not in old: block[jn[0]] = f'  status_note: "{old}; {q}"'
    else:
        block.insert(js + 1, f'  status_note: "{q}"')
    L[a:b] = block
open(FN, "w").write("\n".join(L))
d = yaml.safe_load(open(FN)); print("valid YAML,", len(d["hypotheses"]), "entries")
for h in d["hypotheses"]:
    if h["id"] in U: print(h["id"], h["status"], "|", h.get("status_note", "")[:90])
