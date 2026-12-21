"""Descent, impact, sinking and seabed-residence mechanisms (IDs continue after entries_b)."""
from common import A, HYDRO, INFRA, SEIS, POLAR_IR, GEO_IOR

E = []
def add(**k): E.append(k)

CURTIN = "Curtin University CMST (A. Duncan, A. Gavrilov et al.) hydroacoustic analysis reports 2014 (and later updates): candidate event ~01:30 UTC 8 Mar on HA01 and IMOS Perth Canyon logger, judged unlikely to be MH370"

# ------------------------------------------------------------------ descent / impact
add(n="End-of-flight mode: uncontrolled spiral vs piloted glide/ditching", ph="descent",
    phy="Final BFOs suggest a steep uncontrolled descent; a piloted glide could carry the aircraft >100 nm beyond the 7th arc. Debris damage (flaperon/flap trailing edges) bears on flap position and break-up mode.",
    mag="Glide ratio ~17-20 from ~35,000 ft -> up to ~120 nm (estimate).", ins=["Debris examination", "Inmarsat BFO"], op="n/a", arc=A["ATSB"], bg="n/a",
    dis="Fracture patterns; flap position.", exp="Bayesian mixture of end modes vs search coverage.", pc="Simulator sessions (ATSB/Boeing).", ip="Search width.", ineg="n/a",
    f=0.8, p=1.0, i=0.5, c="low", st="previously_studied", ref="ATSB debris examination reports (2016-2017); ATSB Operational Search report (2017); SIR 2018", no="")

add(key="ha01", n="Impact hydroacoustic pulse at IMS HA01 Cape Leeuwin", ph="impact",
    phy="A ~150-250 m/s water entry of a ~1.7e5 kg airframe radiates a broadband acoustic pulse; part of it couples into the SOFAR channel (via steep slopes or downslope conversion) and propagates to HA01.",
    mag="KE 2-5e9 J (calc). With acoustic efficiency 1e-4-1e-2, SL 229-259 dB; after ~20-40 dB coupling loss and cylindrical spreading over ~1900 km, RL ~80-100+ dB re 1 uPa vs ambient ~95-110 dB broadband -> marginal to detectable (calc); arrival ~20-25 min after impact.",
    ins=HYDRO[:1], op="HA01 operating (verify triplet status 2014)", arc=A["CTBTO"], bg="Earthquake T-phases, whale calls (pygmy blue whales off WA), seismic airguns, ice noise.",
    dis="Impulsive broadband onset at ~00:40-00:45 UTC, back-azimuth intersecting 7th arc, absence of seismic source.", exp="Re-run array beamforming for 00:20-01:30 UTC with the 2018+ refined arc priors.",
    pc="Known small earthquakes / airgun shots in range.", ip="Bearing x arc gives a point.", ineg="Constrains impact energy or location outside coverage.",
    f=0.15, p=0.25, i=0.95, c="med", st="previously_studied", ref=CURTIN, no="Re-analysis access needs vDEC.")

add(n="Impact hydroacoustic pulse at IMS HA08 Diego Garcia", ph="impact",
    phy="As H@ha01 for HA08 (north and south triplets), range ~3000-4000 km; bathymetric blockage by the Ninety East Ridge and Broken Ridge is possible for some paths.",
    mag="RL ~80-100 dB (calc) minus possible ridge blockage 10-20 dB (estimate).", ins=HYDRO[1:2], op="yes", arc=A["CTBTO"], bg="T-phases from Sunda/Carlsberg seismicity.",
    dis="Back-azimuth & timing consistent with HA01.", exp="Joint HA01/HA08 location with 3D bathymetric blockage model.", pc="ARA San Juan (2017) detections at HA10/HA04 show long-range detectability of implosions.",
    ip="Second bearing.", ineg="Weak.", f=0.15, p=0.15, i=0.95, c="med", st="previously_studied", ref=CURTIN + "; Kadri et al. (2017) Sci. Rep. on acoustic-gravity waves (verify)", no="")

add(key="imos_pc", n="Impact pulse in IMOS Perth Canyon passive acoustic logger (open data)", ph="impact",
    phy="The IMOS logger in Perth Canyon (31.84S 115.01E, seabed 390 m, 6 kHz) recorded on a duty cycle (~300 s of every 900 s, estimated from file size) during 7-9 Mar 2014; impact energy arriving via SOFAR/canyon would appear as a low-frequency transient.",
    mag="Range ~1540 km (arc~25S) to ~2500 km (arc~38S) -> RL ~80-100 dB (calc). Raw-file header confirms 6 kHz sampling, 300 s recordings every 900 s, band 8-2800 Hz, 8 Mar windows 00:20-00:25, 00:35-00:40, 00:50-00:55 ... UTC. calc/imos_window.py: impact arrival falls INSIDE a window only for end points north of ~31S (arrival 00:36-00:40); for 33-38S it arrives 00:40-00:49, in the recording gap.",
    ins=["IMOS PAPCA deployment 3376"], op="Verified operating (deployment 2013-11-28 to 2014-11-04)", arc=A["IMOS_PA"],
    bg="Pygmy blue whale calls (Perth Canyon is a feeding area, Mar is peak), fin whales, shipping, earthquake T-phases.",
    dis="Broadband impulsive arrival with dispersion consistent with SOFAR propagation; matched timing with HA01 (if accessible) and Kimberley logger.",
    exp="Download 7-9 Mar raw .DAT (~3.7 MB each, ~1 GB/day); decode format (Curtin CMST logger format; docs in s3 prefix 'code/'); compute calibrated spectrograms; run energy/kurtosis detectors 00:20-02:00 UTC; compare with background days 1-6 and 9-14 Mar.",
    pc="Earthquake T-phases from Sunda arc events in catalogs for the same week; the ~01:34 UTC event reported by Curtin should be reproduced as a pipeline check.",
    ip="Timing constraint on impact (and with a second station, a location).", ineg="Tighter energy/coupling bounds.", f=0.85, p=0.2, i=0.6, c="low", st="previously_studied",
    ref=CURTIN, no="Data REACHABLE (verified; one file downloaded and header parsed; Curtin MATLAB reader NL_load_logger_data_new.m is in the same bucket). A null result is informative only for northern (<~31S) end points because of the duty cycle; sinking implosions (H@imos_implo) extend over several windows.")

add(n="Impact pulse in IMOS Kimberley passive acoustic logger (open data)", ph="impact",
    phy="Second IMOS logger (Kimberley, 15.48S 121.25E) operating Oct 2013-Jun 2014 provides a second, widely separated receiver for timing differences.",
    mag="Range ~2400-4100 km (calc/imos_window.py); shelf location severely attenuates SOFAR arrivals (shallow-water loss 10-30 dB, estimate). Header: 6 kHz, 300 s every 900 s, windows offset 5 min from Perth Canyon (00:30:01 start) - so the two loggers together cover 2/3 of each 15-min cycle; impact arrival in-window for ~25S and ~35-38S end points.", ins=["IMOS PAKIM deployment 3250"],
    op="Verified files for 2014-03-08", arc=A["IMOS_PA"], bg="Shipping, humpback whales (season starts ~Jun), tidal flow noise.",
    dis="Coincident detection with Perth Canyon at a consistent time difference.", exp="Same pipeline as H@imos_pc; cross-correlate detections between stations with predicted TDOA along the 7th arc.",
    pc="Large Sunda-arc earthquakes recorded on both.", ip="TDOA hyperbola crossing the 7th arc - a location estimate.", ineg="Weak.", f=0.8, p=0.05, i=0.7, c="low", st="untested",
    no="Not mentioned in Curtin public reports to my knowledge. Water depth metadata field reads '1' (likely missing) - check.")

add(key="ohas", n="Impact pulse in OHASISBIO autonomous hydrophones (southern Indian Ocean)", ph="impact",
    phy="French moored hydrophone network (Univ. Brest/IUEM) near the SOFAR axis at sites such as Amsterdam-St Paul, SW/SE Indian Ridges; sited specifically for long-range T-phase/whale monitoring.",
    mag="Ranges ~1300-2500 km to 7th-arc candidates (estimate); SOFAR-axis moorings avoid the shelf coupling loss -> RL ~85-105 dB (calc).", ins=HYDRO[3:4],
    op="Network deployed annually since ~2010; exact 2014 sites to verify", arc=A["UNKNOWN"] + " (IUEM/Univ. Brest; data on request; possibly SEANOE)",
    bg="Antarctic blue/fin/minke whale calls, ridge seismicity T-phases, iceberg noise.", dis="Bearing-free but timing consistent with HA01/IMOS.",
    exp="Request Mar 2014 data; run same detector; multilateration with IMOS + HA01.", pc="Ridge earthquakes listed in OHASISBIO catalogs.", ip="Third receiver -> location.",
    ineg="Bounds.", f=0.2, p=0.25, i=0.9, c="med", st="untested", no="Novel to my knowledge; high value per cost if data obtainable.")

add(key="tphase", n="Impact T-phase on island/coastal seismometers", ph="impact",
    phy="SOFAR acoustic energy converts to seismic waves at island slopes (Cocos, Christmas, Diego Garcia, WA coast) and is recorded as T-phases.",
    mag="T-phase conversion efficiency low; RL at slope ~80-100 dB -> ground velocity ~1e-8-1e-7 m/s (estimate) vs station noise 1e-8-1e-7 m/s at 2-10 Hz: marginal.",
    ins=SEIS, op="yes", arc=A["IRIS"], bg="Microseism, regional seismicity.", dis="T-phase arrival times across stations.", exp="Stack COCO/DGAR/NWAO in 00:30-01:30 UTC window.",
    pc="T-phases from small Indian Ocean ridge earthquakes.", ip="Timing/location.", ineg="Bounds.", f=0.3, p=0.1, i=0.8, c="low", st="untested", no="IRIS blocked here; would need another host.")

add(n="Acoustic-gravity waves from impact (compressible-ocean modes)", ph="impact",
    phy="Sudden surface impacts generate acoustic-gravity modes that travel at near sound speed and could be recorded at distant hydrophones; inversion of mode dispersion constrains source location.",
    mag="Theory papers suggest detectability for large impacts; for 1e9-1e10 J energy detection is uncertain.", ins=HYDRO[:2], op="yes", arc=A["CTBTO"], bg="as H@ha01",
    dis="Mode dispersion.", exp="Apply mode-dispersion inversion to candidate events.", pc="Earthquake-generated AGWs.", ip="Location.", ineg="n/a",
    f=0.15, p=0.1, i=0.8, c="med", st="previously_studied", ref="U. Kadri and co-authors (2017-2019) acoustic-gravity wave papers referencing MH370 (verify exact citation)", no="")

add(key="infra_impact", n="Impact infrasound at IMS arrays", ph="impact", phy="Air-coupled fraction of a surface water impact radiates infrasound.",
    mag="Treating full KE as a 1.3 t TNT airburst: P ~2e-2 Pa at 1000 km, 9e-3 Pa at 2000 km; realistic air-coupled fraction <=1% -> <1e-3 Pa vs noise 1e-2-1e-1 Pa (calc).",
    ins=INFRA, op="yes", arc=A["CTBTO"], bg="Microbaroms, wind.", dis="n/a", exp="None.", pc="Bolide infrasound at IS stations.", ip="n/a", ineg="n/a",
    f=0.3, p=0.01, i=0.8, c="low", st="ruled_out_quantitatively", no="Nearest IS06 Cocos is ~1500+ km from most candidates.")

add(n="Impact seismic body/surface waves", ph="impact", phy="Seismic radiation from the impact through the water column into the seabed.",
    mag="Seismic efficiency 1e-4-1e-2 -> equivalent M ~0.5-1.8 (calc); detection threshold at >1000 km ~M3.5-4.", ins=SEIS, op="yes", arc=A["IRIS"], bg="n/a",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Impact-generated surface waves at DART buoys / tide gauges", ph="impact",
    phy="Impact displacement of water produces short-period gravity waves that decay quickly with range.", mag="Source wave energy <1e9 J; amplitude at 100 km << 1 mm (estimate); DART BPR resolution ~1 mm and sampling 15 s-15 min.",
    ins=["BoM DART buoys (verify IDs)", "Cocos/Christmas Island tide gauges"], op="yes", arc="NOAA NDBC (not on allowed hosts)", bg="Swell, tides.",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Impact splash/spray plume in imagery", ph="impact", phy="Water spray lofted by impact visible for tens of seconds.",
    mag="Impact ~00:19-00:20 UTC near local dawn; no polar imager overhead within minutes; geostationary 30-min slots miss a <1 min event.", ins=GEO_IOR, op="yes",
    arc=A["EUM"], bg="Whitecaps.", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Impact fireball / fuel fire", ph="impact", phy="Fuel exhaustion preceded impact, so only residual fuel (est. <300 L) remained; no significant fire expected.",
    mag="Even 300 kg kerosene burning in ~10 s -> ~1e9 W, visible in 3.9 um geostationary only if coincident with scan (sub-second dwell per pixel) - probability ~1e-2 (estimate).",
    ins=GEO_IOR + ["DSP/SBIRS (classified)"], op="yes", arc=A["MIL"], bg="n/a", dis="n/a", exp="Check INSAT-3D MIR slot covering 00:19-00:21 if any.", pc="n/a", ip="Point", ineg="none",
    f=0.2, p=0.01, i=0.95, c="low", st="ruled_out_quantitatively", no="")

add(n="Li-ion battery cargo thermal runaway at the surface", ph="impact",
    phy="221 kg of Li-ion batteries (per public cargo manifest reports) damaged on impact could vent and burn briefly if floating in packaging; most would sink with the wreck.",
    mag="Energy content ~221 kg x 0.5 MJ/kg ~1e8 J (estimate) released over minutes -> ~1e6 W; 4 km INSAT-3D MIR pixel dTb ~0.1 K (estimate) - undetectable.",
    ins=GEO_IOR, op="INSAT-3D MIR", arc="MOSDAC (not reachable)", bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.01, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Ionospheric TEC disturbance from impact", ph="impact", phy="Acoustic waves from surface explosions >~1 kt can perturb TEC; this impact is ~1 t equivalent with poor air coupling.",
    mag="Orders of magnitude below detectability (TEC detections require ~kt-class or tsunami-scale sources).", ins=["regional GNSS TEC"], op="yes", arc=A["UNKNOWN"], bg="EPBs",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="High-speed dive aerodynamic noise / in-air break-up acoustic", ph="descent", phy="A near-transonic dive and possible in-air break-up radiate sound/infrasound.",
    mag="Far below IMS detection at >1000 km (cf. H@infra_impact estimate).", ins=INFRA, op="yes", arc=A["CTBTO"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.3, p=0.0, i=0.7, c="low", st="ruled_out_quantitatively", no="")

add(n="Fracture/damage forensics of recovered debris (impact attitude and speed)", ph="impact",
    phy="Compression failures, honeycomb crushing and interior-panel fragmentation indicate a high-energy impact; trailing-edge damage of flaperon/outboard flap indicates retracted flaps.",
    mag="n/a", ins=["recovered debris (ATSB/Malaysia)"], op="n/a", arc=A["ATSB"], bg="n/a", dis="n/a", exp="Independent FE modelling of failure loads.", pc="Crash investigations with known impact parameters.",
    ip="End mode.", ineg="n/a", f=0.3, p=1.0, i=0.3, c="med", st="previously_studied", ref="ATSB debris examination reports; SIR 2018 appendices", no="")

add(n="Water-entry cavity collapse as secondary acoustic pulse", ph="impact",
    phy="A high-speed water entry opens an air cavity that pinches off and collapses 0.1-1 s later, producing a second impulse; the pulse pair spacing scales with entry speed.",
    mag="Cavity volume ~1e3-1e4 m3 near surface; collapse energy rho g h V with h ~10-30 m -> ~1e8-3e9 J (estimate) - comparable to the impact itself.",
    ins=HYDRO[:3], op="yes", arc=A["IMOS_PA"] + "; " + A["CTBTO"], bg="Bubble-pulse of explosions mimics this.",
    dis="Doublet with spacing 0.1-1 s; spectra peaked at low frequency.", exp="Add doublet template to the IMOS/HA01 detector (H@ha01/H@imos_pc).", pc="Projectile water-entry experiments (scaled).",
    ip="Entry speed estimate.", ineg="n/a", f=0.7, p=0.15, i=0.4, c="low", st="untested", no="Discriminant feature rather than a separate detection.")

# ------------------------------------------------------------------ sinking
add(key="trapped_air", n="Implosion of trapped-air volumes in fuselage/cargo during sinking (HA01/HA08)", ph="sinking",
    phy="Air trapped in partly intact structures (cargo ULDs, galley compartments, wing box, fuselage sections) collapses abruptly at depths of tens to hundreds of metres. Implosions convert a large fraction of P*V into an acoustic pulse and occur near or above the SOFAR axis.",
    mag="E = rho g h V: 1 m3 at 500 m -> 5e6 J; 10 m3 at 1000 m -> 1e8 J (calc). Comparable to or exceeding impact acoustic energy; arrive minutes after the impact pulse; detection at ~2000 km plausible for the larger events (cf. ARA San Juan long-range detection).",
    ins=HYDRO[:2], op="yes", arc=A["CTBTO"], bg="Whales, earthquakes, airguns.", dis="Sequence of impulsive events over 5-40 min after impact with decreasing energy and characteristic bubble-pulse periods T ~ depth-dependent (Rayleigh-Willis).",
    exp="Search HA01/HA08 00:25-01:30 UTC for clustered impulses; fit bubble-pulse period to infer implosion depth; sequence timing gives sinking speed.",
    pc="ARA San Juan implosion (15 Nov 2017) detected by HA10 and HA04 at thousands of km; known submarine/float implosions.", ip="Cluster origin location by TDOA; strong evidence of sinking near the arc.",
    ineg="If larger volumes ruled out, supports high-energy break-up (no trapped air).", f=0.15, p=0.3, i=0.95, c="med", st="untested",
    no="Partly overlaps Curtin's search window; implosion-sequence physics apparently not exploited publicly (to my knowledge).")

add(key="imos_implo", n="Sinking implosions in IMOS Perth Canyon/Kimberley open data", ph="sinking",
    phy="Same as H@trapped_air but using the IMOS open data (S3). Multiple implosions over ~5-40 min give multiple chances to land inside the logger's recording duty cycle.",
    mag="RL for a 1e7 J implosion at 1900 km with SOFAR-axis source ~90-110 dB re 1uPa (calc with smaller coupling loss than surface impact).", ins=["IMOS PAPCA 3376", "IMOS PAKIM 3250"],
    op="verified", arc=A["IMOS_PA"], bg="Whale calls (pygmy blue whale units ~20-30 Hz tonal - distinguishable from broadband implosions).",
    dis="Broadband (10-500 Hz) impulses with bubble-pulse structure; cluster 00:40-01:20 UTC arrival window; absent on control days.",
    exp="Port the Curtin reader to Python; download 8 Mar 00:00-03:00 UTC (12 files ~45 MB per station) + control days; kurtosis/energy detector; bubble-pulse cepstral analysis; compare event rate vs control days (Poisson test).",
    pc="Curtin's ~01:34 event (pipeline check); T-phases of catalogued earthquakes.", ip="Strong evidence + timing; location if paired with a second receiver.",
    ineg="Upper bound on trapped-air volume -> supports high-energy fragmentation.", f=0.85, p=0.2, i=0.65, c="low", st="untested",
    no="TOP candidate: novel, cheap, data verified reachable.")

add(n="Deep implosions of high-pressure gas bottles (crew O2, raft/slide inflation, hydraulic accumulators)", ph="sinking",
    phy="Gas bottles internally pressurized to 3-20 MPa experience net external load once ambient exceeds internal pressure (300-2000 m); thin-walled cylinders/composite-wrapped bottles can collapse abruptly at 1-4 km, giving deep impulses.",
    mag="Crew O2 bottle ~0.02 m3 water volume (est.) at 3000 m (30 MPa ambient vs 12.8 MPa internal): stored+collapse energy ~1e5-1e6 J (estimate); deep source near/below SOFAR axis couples well.",
    ins=HYDRO[:3], op="yes", arc=A["IMOS_PA"] + "; " + A["CTBTO"], bg="as H@trapped_air",
    dis="Late impulses (10-40 min after impact) with short bubble periods (deep).", exp="Extend H@imos_implo detector to later times; depth from bubble-pulse period.",
    pc="Deep-sea float/instrument implosions recorded acoustically.", ip="Depth-time history pins sinking location timing.", ineg="Weak.", f=0.7, p=0.1, i=0.6, c="low", st="untested", no="Novel.")

add(n="Composite honeycomb and sealed-cell crackle during descent", ph="sinking",
    phy="Sealed honeycomb cells in flaperons, floor panels and fairings collapse progressively as pressure rises, producing many small impulses (crackle).", mag="Individual cells ~1e-6 m3 -> ~1-10 J each (calc scale); undetectable at range.",
    ins=["near-field hydrophones only"], op="none", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.3, c="low", st="ruled_out_quantitatively",
    no="Explains why floating debris lost buoyancy gradually.")

add(n="Sinking implosions recorded as T-phases on island seismometers", ph="sinking", phy="As H@tphase but for implosion sequences.", mag="As H@tphase; marginal.",
    ins=SEIS, op="yes", arc=A["IRIS"], bg="microseism", dis="Clustered sequence", exp="Stack island stations 00:30-01:30 UTC.", pc="n/a", ip="Timing", ineg="Weak",
    f=0.3, p=0.05, i=0.6, c="low", st="untested", no="")

add(n="Sinking implosions on OHASISBIO moorings", ph="sinking", phy="As H@ohas for implosion sequences; SOFAR-axis receivers are ideal for mid-depth implosions.",
    mag="RL ~90-110 dB (calc).", ins=HYDRO[3:4], op="verify", arc=A["UNKNOWN"], bg="whales, ridge seismicity", dis="sequence", exp="As H@ohas.", pc="ridge earthquakes",
    ip="Location by multilateration.", ineg="Bounds.", f=0.2, p=0.2, i=0.9, c="med", st="untested", no="")

add(n="Wreck striking the seabed (acoustic thud)", ph="sinking", phy="Dense wreck pieces reach terminal velocity (~3-10 m/s) and impact the seabed at ~4 km depth.",
    mag="KE ~0.5 x 1e5 kg x (5 m/s)^2 ~1e6 J spread over many pieces/seconds; poor coupling into SOFAR from the bottom (estimate RL <70 dB at 2000 km).", ins=HYDRO[:3], op="yes",
    arc=A["IMOS_PA"], bg="n/a", dis="n/a", exp="Covered by H@imos_implo detector window.", pc="n/a", ip="n/a", ineg="n/a", f=0.6, p=0.02, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Air release and bubble-plume noise during sinking", ph="sinking", phy="Escaping air forms bubbles whose oscillation radiates sound at Minnaert frequencies.",
    mag="Total air ~1e2-1e3 m3; radiated acoustic power ~W-kW over minutes -> local only (estimate).", ins=["near-field hydrophones"], op="none", arc=A["UNKNOWN"], bg="n/a", dis="n/a",
    exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.3, c="low", st="ruled_out_quantitatively", no="")

add(n="Surface boil / slick of upwelling air and fluids after sinking", ph="sinking", phy="Air and fluids escape the sinking wreck for minutes to hours creating a local boil and sheen.",
    mag="Boil lasts minutes; sheen covered under H@sar_slick/H@glint_slick.", ins=["optical satellites"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="See surface entries.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.3, p=0.02, i=0.9, c="low", st="ruled_out_quantitatively", no="Duration too short for any satellite overpass.")

add(n="Implosion sequence statistics as depth-time sinking gauge", ph="sinking",
    phy="If several implosions are detected, the inferred implosion depths (from bubble-pulse period) vs arrival times give sinking speed, testing the sinking-object hypothesis against biological/seismic sources.",
    mag="Bubble period T = 1.14 rho^0.5 E^(1/3) / P^(5/6) (Rayleigh-Willis form) -> T ~10-100 ms for 1e5-1e7 J at 0.5-10 MPa (estimate).", ins=HYDRO[:3], op="yes", arc=A["IMOS_PA"],
    bg="Airgun bubble pulses (fixed period, regular intervals).", dis="Monotonic depth increase with time at plausible sinking speeds (2-10 m/s).", exp="Post-processing of H@imos_implo detections.",
    pc="Airgun surveys (fixed-depth bubble period) as negative control.", ip="Confirms wreck sinking; uniquely discriminating.", ineg="n/a", f=0.7, p=0.15, i=0.6, c="low", st="untested", no="Novel discriminant.")

# ------------------------------------------------------------------ seabed
add(n="Underwater locator beacons (37.5 kHz) on FDR/CVR", ph="seabed",
    phy="Dukane-type ULBs emit 37.5 kHz pings for ~30 days; source level ~160 dB re 1uPa @1m; absorption ~10 dB/km limits detection to ~1-2 km.",
    mag="Detection range 1-2 km at 4 km depth (needs towed pinger locator near the seabed).", ins=["TPL-25 towed pinger locator (Ocean Shield, Apr 2014)"], op="Search began ~4 Apr; detections near 21S judged not MH370",
    arc=A["ATSB"], bg="Vessel noise, instrumentation.", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="Area around Ocean Shield detections later sonar-surveyed - negative.",
    f=0.5, p=0.0, i=0.9, c="low", st="previously_studied", ref="ATSB Operational Search report (2017)", no="ULB battery expired ~early April 2014.")

add(n="ULB pings on any 2014 long-term recorder", ph="seabed",
    phy="Long-term passive recorders could have caught 37.5 kHz pings if within ~2 km and sampled >75 kHz.", mag="IMOS loggers sample 6 kHz (Nyquist 3 kHz) and are >1500 km away.",
    ins=["IMOS/HA loggers"], op="n/a", arc=A["IMOS_PA"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Side-scan / synthetic-aperture sonar detection of the debris field", ph="seabed",
    phy="Towed/AUV sonars image debris fields at ~50-200 m swath per side with sub-metre resolution.", mag="Ocean Infinity 2018 ~112,000 km2; 2014-2017 ~120,000 km2 (published).",
    ins=["Fugro/Phoenix towed SSS", "Ocean Infinity HUGIN AUVs"], op="post-2014", arc=A["ATSB"], bg="Seabed geology", dis="n/a", exp="Treat as negative information in Bayesian map.",
    pc="Found wrecks (e.g., 19th-century ships discovered during the search).", ip="n/a", ineg="Large negative-information mass near arc between ~33-39S.",
    f=0.8, p=1.0, i=0.6, c="low", st="previously_studied", ref="ATSB 2017; Ocean Infinity 2018 statements; 2025 search reports (status as of my knowledge uncertain)", no="")

add(n="Wreck in hull-mounted multibeam backscatter from transit cruises", ph="seabed",
    phy="Research/survey vessels crossing the 7th arc after 2014 record multibeam bathymetry and backscatter; a 60 m wreck field might appear as a backscatter anomaly.",
    mag="At 4 km depth a 1 deg beam footprint ~70 m: a dispersed debris field (<1 m pieces) gives weak anomaly; a large intact section could exceed background by ~10 dB (estimate).",
    ins=["hull multibeam (e.g., Fugro Equator bathymetry 2014)"], op="2014 bathymetry survey started mid-2014", arc="GMRT / AusSeabed (not on allowed hosts)", bg="Seabed heterogeneity",
    dis="Isolated anomaly not geological", exp="Review public backscatter mosaics near arc.", pc="Known wrecks in multibeam.", ip="Candidate site.", ineg="Weak.",
    f=0.2, p=0.05, i=0.9, c="med", st="untested", no="")

add(n="Wreck magnetic anomaly", ph="seabed", phy="Ferromagnetic components (landing gear steel, engine parts) form a dipole.",
    mag="m~1e4 A m2 (est.) -> 8 nT at 50 m, 1.6e-5 nT at 4 km (calc): undetectable from surface/ship; only near-bottom AUV magnetometers.", ins=["towed/AUV magnetometers"], op="not in 2014",
    arc=A["UNKNOWN"], bg="Geological anomalies hundreds of nT", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Wreck magnetic signature in satellite magnetometry (Swarm, launched Nov 2013)", ph="seabed", phy="Satellite magnetometers at ~450 km.", mag="~1e-12 nT (calc scaling).",
    ins=["Swarm"], op="commissioning", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Wreck gravity anomaly (GRACE)", ph="seabed", phy="Mass anomaly of the wreck.", mag="~7e-8 mGal at surface (calc) vs GRACE ~1 cm EWH at 300 km scale: ~1e10x too small.",
    ins=["GRACE"], op="operating", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Galvanic corrosion electric field (underwater electric potential)", ph="seabed",
    phy="Dissimilar metals (Al alloy, Ti, steel, Ni alloys) in seawater form galvanic couples producing a static electric field and ELF magnetic field detectable by towed electrodes within ~100 m.",
    mag="Field ~uV/m-mV/m at tens of metres (estimate based on ship UEP scaling) decaying as r^-3.", ins=["towed electric-field sensors (navy/academic CSEM)"], op="none near the site in 2014",
    arc=A["UNKNOWN"], bg="Natural self-potential anomalies.", dis="n/a", exp="Search-tool idea only.", pc="Shipwreck UEP surveys.", ip="Detection tool.", ineg="n/a",
    f=0.1, p=0.0, i=0.5, c="high", st="untested", no="No 2014 instrument; listed as future search tool.")

add(n="Chemical leaching plume (metals, hydrocarbons, Li) near wreck", ph="seabed",
    phy="Corrosion and fluid leakage release dissolved metals/hydrocarbons; diluted by bottom currents (~cm/s).", mag="Detectable only within ~10-100 m by in-situ sensors (estimate).",
    ins=["in-situ chemical sensors"], op="none", arc=A["UNKNOWN"], bg="Natural seeps (rare here).", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.2, p=0.0, i=0.5, c="high", st="ruled_out_quantitatively", no="")

add(n="Deep-sea scavenger / fauna aggregation at wreck", ph="seabed", phy="Organic cargo (4.5 t mangosteens per manifest reports) and human remains attract abyssal scavengers for weeks-months.",
    mag="Local only (<100 m).", ins=["baited cameras/AUV photography"], op="none in 2014", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.2, p=0.0, i=0.5, c="high", st="ruled_out_quantitatively", no="Not detectable remotely.")

add(n="Sediment resuspension plume from wreck landing", ph="seabed", phy="Wreck impact on soft sediment resuspends fines that settle over hours-days.",
    mag="Plume extent ~100 m-1 km, near bottom only (estimate); no 2014 bottom sensors nearby.", ins=["benthic turbidity sensors"], op="none", arc=A["UNKNOWN"], bg="n/a", dis="n/a",
    exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.2, p=0.0, i=0.5, c="high", st="ruled_out_quantitatively", no="")

add(n="Ocean Infinity 2025 search coverage (negative information update)", ph="seabed",
    phy="Additional AUV sonar coverage after 2018 adds negative information to the probability map.", mag="Area covered per 2025 public statements (verify current status).",
    ins=["Ocean Infinity AUVs"], op="post-2014", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="Incorporate published coverage polygons.", pc="n/a", ip="n/a", ineg="Removes probability mass.",
    f=0.5, p=1.0, i=0.4, c="low", st="previously_studied", ref="Malaysian government/Ocean Infinity announcements (Dec 2024 agreement; 2025 search) - verify", no="")
