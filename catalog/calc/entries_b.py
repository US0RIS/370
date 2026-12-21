"""RF / communications and flight-phase geophysical mechanisms (IDs continue after entries_a)."""
from common import A, SEIS, INFRA

E = []
def add(**k): E.append(k)

INM = ["Inmarsat-3F1 (64.5E) + Perth GES (logs)"]
REF_INM = "Ashton, Shuster Bruce, Colledge & Dickinson (2015) 'The Search for MH370', J. Navigation 68(1); ATSB 'MH370 Flight Path Analysis Update' (Oct 2014); DSTG Davey et al. (2016)"

add(n="Burst Timing Offset (BTO) range rings", ph="RF",
    phy="Round-trip timing of SATCOM handshakes gives satellite-aircraft range (arcs 1-7).", mag="~10 km (1-sigma ~29 us) ring accuracy; 7 arcs 18:25-00:19 UTC.",
    ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Timing noise, bias calibration.", dis="n/a", exp="Re-fit with local CSV; reproduce published arcs.",
    pc="Pre-takeoff BTO at KLIA (local CSV).", ip="Core constraint.", ineg="n/a", f=1.0, p=1.0, i=0.6, c="low", st="previously_studied", ref=REF_INM, no="Baseline for every other test.")

add(key="bfo", n="Burst Frequency Offset (BFO) Doppler", ph="RF",
    phy="Residual uplink Doppler after AES pre-compensation plus satellite motion and GES AFC terms constrains velocity (direction ambiguity resolved to south).",
    mag="Noise ~4-7 Hz 1-sigma; drift with SDU oscillator.", ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Oscillator drift, AFC, ionosphere.",
    dis="n/a", exp="Reproduce Ashton et al. BFO model with local CSV.", pc="Pre-flight BFOs at gate; other aircraft (Ashton et al. used 9M-MRO earlier flights).",
    ip="Core.", ineg="n/a", f=1.0, p=1.0, i=0.6, c="low", st="previously_studied", ref=REF_INM, no="")

add(n="BFO of unanswered ground-to-air telephone calls (18:39, 23:14 UTC)", ph="RF",
    phy="SATCOM call-setup bursts at 18:39 and 23:14 give extra BFO (no BTO for 18:39 in the redacted set; BTO for 23:14 absent) epochs.",
    mag="BFO ~88 Hz at 18:40 interpreted as southward or descending; noise as H@bfo.", ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Channel-specific offsets.",
    dis="n/a", exp="Joint BFO fit including call BFOs with channel-offset priors.", pc="Calls during previous flights.", ip="Timing of the turn south.", ineg="n/a",
    f=1.0, p=1.0, i=0.5, c="low", st="previously_studied", ref=REF_INM + "; Holland (2017/2018) DSTG analysis of 18:25-18:28 BFO and BTO anomalies", no="")

add(n="18:25 log-on transient (SDU power-up and oscillator warm-up)", ph="RF",
    phy="The 18:25:27 log-on followed a power interruption; anomalous BTO/BFO in the first minutes reflect SDU warm-up and possibly a lateral offset manoeuvre.",
    mag="BFO excursion ~+140 Hz decaying; BTO anomalies ~+4600 us in early bursts.", ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Warm-up drift.",
    dis="Compare with cold-start log-ons of other aircraft.", exp="Model OCXO warm-up from historical log-ons (Holland 2017 approach).", pc="Other SDUs' cold starts (not public).",
    ip="Whether a manoeuvre occurred ~18:25-18:28.", ineg="n/a", f=0.8, p=1.0, i=0.3, c="low", st="previously_studied", ref="Holland, I. (2017) 'MH370 Burst Frequency Offset Analysis and Implications on Descent Rate at End-of-Flight', DSTG; ATSB 2017", no="")

add(n="00:19 log-on after fuel exhaustion (APU-powered SDU reboot)", ph="descent",
    phy="Fuel exhaustion -> loss of main AC buses -> APU auto-start (~1 min) -> SDU reboot -> log-on request at 00:19:29 and final burst 00:19:37; defines the 7th arc.",
    mag="7th arc; APU runs on residual fuel for est. minutes.", ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="n/a", dis="n/a", exp="n/a", pc="Boeing simulator sessions (ATSB).",
    ip="End-of-flight timing.", ineg="n/a", f=1.0, p=1.0, i=0.6, c="low", st="previously_studied", ref="ATSB Operational Search report (Oct 2017)", no="")

add(n="Final BFOs imply high descent rate (00:19:29-00:19:37)", ph="descent",
    phy="Final two BFOs (182 Hz, -2 Hz) interpreted as descent accelerating from ~3,800-7,600 fpm to ~14,800-25,000 fpm in 8 s, after oscillator warm-up corrections.",
    mag="Vertical speed up to ~125 m/s (estimate from published range).", ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Warm-up drift uncertainty.",
    dis="n/a", exp="Re-derive with alternative warm-up models.", pc="n/a", ip="Uncontrolled end -> impact within ~15-25 nm of the 7th arc.", ineg="n/a",
    f=1.0, p=1.0, i=0.5, c="low", st="previously_studied", ref="Holland (2017/2018) DSTG; ATSB 2017", no="")

add(n="SDU OCXO frequency drift as a cabin/equipment-bay thermometer", ph="RF",
    phy="BFO contains a slowly varying oscillator offset that depends on the temperature of the SDU's OCXO. If the E/E bay temperature changed (e.g., depressurisation, pack shutdown, power loss) the oscillator drift would show as a systematic residual trend.",
    mag="OCXO tempco ~1e-9/K at 1.6 GHz -> ~1.6 Hz/K (estimate); a 10-30 K bay temperature change would produce ~15-50 Hz residual drift - above BFO noise (~5 Hz).",
    ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Track/speed model uncertainty is degenerate with slow drift.",
    dis="Drift shape correlated with known thermal time constants (tens of minutes) rather than kinematics; check with pre-takeoff and early-flight BFO stability.",
    exp="Fit kinematic track families jointly with a first-order thermal drift model; use Bayesian evidence to test whether drift terms are required; examine 9M-MRO's previous flight BFO residuals (Ashton et al. reference flight) as control.",
    pc="Previous 9M-MRO flight BFO residuals (if obtainable) and pre-takeoff CSV.", ip="Would reveal cabin environmental events (e.g., depressurisation) and reduce BFO-based track bias.",
    ineg="Validates the constant-bias assumption used in published fits.", f=0.9, p=0.3, i=0.35, c="low", st="untested",
    no="Novel framing; testable entirely with local data. Note degeneracy - need strong priors.")

add(n="BFO short-term scatter as turbulence/manoeuvre indicator", ph="RF",
    phy="Within a handshake sequence, burst-to-burst BFO scatter reflects antenna-steering errors and aircraft attitude changes; manoeuvres/turbulence increase scatter.",
    mag="Bursts within seconds; scatter 1-3 Hz in steady flight vs >5 Hz in manoeuvres (estimate).", ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="Quantization (1 Hz), GES AFC.",
    dis="Compare scatter across handshakes.", exp="Compute within-sequence BFO variance per handshake; compare to pre-takeoff and climb phases.", pc="Climb/turn phases on 7 Mar before 17:07.",
    ip="Detects manoeuvres (e.g., 18:40 turn).", ineg="Supports steady autopilot flight after 19:41.", f=0.9, p=0.3, i=0.2, c="low", st="untested", no="Cheap; local data.")

add(n="Rx Power and C/No fields of the unredacted GES log as antenna-gain/attitude indicator", ph="RF",
    phy="The full GES log contains Rx Power (dBm) and C/No per burst (one example in the public notes: -57.29 dBm, 40.09 dB-Hz). The 777 HGA is a pair of side-mounted phased arrays whose gain toward the satellite depends on the aircraft heading/bank relative to the satellite azimuth; C/No therefore encodes heading.",
    mag="HGA gain varies by several dB across azimuth/elevation (estimate 3-6 dB); C/No precision ~0.5 dB.", ins=INM, op="yes",
    arc="Held by Inmarsat/ATSB/Malaysia; redacted in public tables (" + A["INMARSAT_LOCAL"] + ")", bg="Rain fade (negligible at L-band), GES gain changes.",
    dis="C/No step changes consistent with heading changes; elevation-angle dependence along arcs.",
    exp="Obtain full log; model C/No vs predicted satellite azimuth/elevation in aircraft body frame for candidate tracks; likelihood test of headings.",
    pc="Earlier 9M-MRO flights with known tracks (ACARS positions) and their C/No.", ip="An independent heading constraint at each handshake - could break the speed/heading degeneracy of BTO/BFO fits.",
    ineg="If C/No flat, little info.", f=0.25, p=0.6, i=0.7, c="med", st="untested", no="Novel and potentially strong; requires data request.")

add(n="Ionospheric scintillation imprint on SATCOM bursts", ph="RF",
    phy="March equinox evenings are peak season for equatorial plasma bubbles; L-band ray paths crossing bubbles suffer amplitude/phase scintillation, affecting C/No and BFO jitter. The pierce point of the aircraft-satellite ray moves with the aircraft.",
    mag="S4 up to 0.3-1 at L-band in the equatorial anomaly crests (~+-15 deg magnetic latitude) 19-24 LT (typical climatology).",
    ins=INM + ["IGS/regional GNSS scintillation monitors (Cocos, Kototabang, Singapore)"], op="GNSS stations operating; scintillation receivers at some sites",
    arc="GNSS RINEX at CDDIS (blocked); other mirrors unknown", bg="Instrumental jitter.", dis="Scintillation in C/No/BFO at times when candidate pierce points cross bubbles mapped by GNSS.",
    exp="Map bubbles 18:00-23:00 UTC from GNSS ROTI; compute pierce points for candidate tracks; compare with BFO residual variance per handshake (and C/No if obtained).",
    pc="Other aircraft SATCOM logs on scintillation nights.", ip="Weak route constraint (which track crossed bubbles).", ineg="Little.", f=0.3, p=0.3, i=0.25, c="med", st="untested", no="Novel.")

add(n="ACARS over VHF: last message 17:07 UTC", ph="RF",
    phy="Last ACARS report at 17:07 (engine/fuel data). Subsequent scheduled reports absent.", mag="n/a", ins=["SITA/ARINC VHF ground stations"], op="yes", arc=A["ATSB"],
    bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Initial fuel state.", ineg="n/a", f=1.0, p=1.0, i=0.1, c="low", st="previously_studied", ref="Malaysian SIR 2018; ATSB 2014-2017", no="")

add(n="Absence of SATCOM ACARS after 17:07 and failed ground-to-air uplinks", ph="RF",
    phy="ACARS was disabled or failed while the SDU remained logged on (until power interruption ~18:03-18:25); uplink attempts unacknowledged.", mag="n/a",
    ins=INM, op="yes", arc=A["INMARSAT_LOCAL"], bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Deliberate deactivation sequence.", ineg="n/a",
    f=1.0, p=1.0, i=0.1, c="low", st="previously_studied", ref="Malaysian SIR 2018", no="")

add(n="VHF voice contact attempt by another aircraft (~17:30 UTC)", ph="RF",
    phy="At HCM ATC request another 777 called MH370 on VHF and reported hearing mumbling/static.", mag="VHF line of sight ~400 km at FL350.", ins=["VHF radios"],
    op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Crew state", ineg="n/a", f=0.2, p=0.5, i=0.05, c="low", st="previously_studied", ref="media reports 2014; SIR 2018", no="")

add(n="ADS-B ground receivers (last at 17:21 UTC)", ph="RF",
    phy="Mode-S/ADS-B (ICAO 75008F, from memory - verify) received by networks until transponder loss at 17:21.", mag="n/a", ins=["Flightradar24/other ground networks"],
    op="yes", arc="FR24 historical (commercial); ADS-B Exchange did not cover then", bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Last position", ineg="n/a",
    f=0.8, p=1.0, i=0.1, c="low", st="previously_studied", ref="SIR 2018", no="")

add(n="Experimental space-based ADS-B receivers (PROBA-V, GOMX-1)", ph="RF",
    phy="PROBA-V (launched May 2013) carried a DLR ADS-B receiver experiment; GOMX-1 cubesat (Nov 2013) carried an ADS-B receiver. If the transponder was briefly re-enabled after 17:21, squitters might have been captured over the Indian Ocean.",
    mag="1090ES squitter ~125-250 W; detected from LEO at ~1000 km in published demos.", ins=["PROBA-V ADS-B payload (DLR)", "GOMX-1 (GomSpace)"],
    op="Both in orbit; duty cycles and recording windows for 7-8 Mar unknown", arc=A["UNKNOWN"] + " (DLR / GomSpace / ESA)",
    bg="Thousands of other aircraft squitters (garbling)", dis="ICAO address of 9M-MRO after 17:21.", exp="Ask DLR/GomSpace whether recorded data exist for the window; search for the ICAO address.",
    pc="Other flights in same passes.", ip="Would be decisive if any squitter after 17:21 exists.", ineg="Confirms transponder stayed off (already assumed).",
    f=0.1, p=0.03, i=0.95, c="low", st="untested", no="Cheap email-level inquiry; very low probability.")

add(n="Mode S / IFF replies to interrogations after 17:21", ph="RF",
    phy="If the transponder was cycled to standby but not off, it would not reply; if briefly on, ground SSR/military IFF interrogators would log replies.", mag="n/a",
    ins=["SSR/MSSR/military IFF"], op="yes", arc=A["MIL"], bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="decisive", ineg="n/a", f=0.05, p=0.03, i=0.6, c="high", st="previously_studied",
    ref="SIR 2018 (no secondary returns after 17:21)", no="")

add(key="elt406", n="406 MHz ELT detection by COSPAS-SARSAT", ph="impact",
    phy="Fixed ELT (G-switch) should activate on impact, but needs its external antenna above water. Seawater skin depth at 406 MHz ~1.2 cm, so any submersion blocks the signal.",
    mag="5 W EIRP; ~700 dB/m attenuation in seawater (calc).", ins=["COSPAS-SARSAT LEOSAR (NOAA/MetOp SARP/SARR)", "GEOSAR (MSG, GOES, INSAT-3A)", "MEOSAR DASS (test phase 2014)"],
    op="yes", arc="COSPAS-SARSAT MCC logs (AMSA)", bg="False alerts.", dis="Beacon ID", exp="None; no alert received.", pc="Ditching/crash events where ELT detected.",
    ip="n/a", ineg="Consistent with high-speed impact destroying antenna/cable or rapid sinking.", f=0.9, p=0.0, i=0.3, c="low", st="previously_studied",
    ref="ATSB (2014-2017): no ELT signal detected", no="")

add(n="121.5 MHz homing signal heard by overflying aircraft", ph="impact",
    phy="Same submersion physics as H@elt406 at lower frequency (skin depth ~2.3 cm).", mag="Blocked.", ins=["aircraft guard receivers"], op="yes", arc=A["UNKNOWN"],
    bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.9, p=0.0, i=0.3, c="low", st="ruled_out_quantitatively", no="")

add(n="Crew mobile phone registration near Penang (~17:52 UTC)", ph="RF",
    phy="A handset aboard registered with a ground cell when within range during low/medium altitude flight near Penang.", mag="GSM range ~35 km (timing advance) at low altitude.",
    ins=["Malaysian GSM network"], op="yes", arc="Royal Malaysia Police report (leaked 2016)", bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Altitude/route near Penang.", ineg="n/a",
    f=0.3, p=1.0, i=0.15, c="low", st="previously_studied", ref="media reports of Royal Malaysia Police report; SIR 2018", no="")

add(n="Handset registration attempts on Indonesian (Aceh) or Thai cell towers", ph="RF",
    phy="Handsets left on emit location-update bursts when they detect a network; at FL350 detection up to ~100+ km is possible but GSM timing advance limits access to ~35 km (120 km extended cells). Network-side probe/failed-attach logs could record IMSIs.",
    mag="Handset 1-2 W; tower at 50-100 km slant range -> received ~-100 dBm (estimate) - near sensitivity.", ins=["Telkomsel/Indosat/XL BTS in Aceh", "Thai operators (Phuket)"],
    op="yes", arc=A["UNKNOWN"] + " (operators; retention of 2014 CDR/HLR logs unlikely)", bg="Ship-borne phones.", dis="IMSIs of passengers.",
    exp="Formal request to operators (historical); low likelihood data survive.", pc="n/a", ip="Route around Sumatra at a precise time.", ineg="Weak.",
    f=0.05, p=0.1, i=0.8, c="high", st="untested", no="")

add(n="Passenger device cloud/app last-seen records", ph="RF",
    phy="Devices that obtained any connectivity would sync location; without connectivity nothing is recorded. Onboard GPS logs remain on devices (lost).",
    mag="n/a", ins=["Apple/Google/WeChat servers"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="Law-enforcement request (done in 2014 presumably).", pc="n/a",
    ip="Location", ineg="n/a", f=0.05, p=0.05, i=0.8, c="high", st="previously_studied", ref="Malaysian police investigation (reported)", no="")

add(n="WSPR amateur HF link anomalies (aircraft forward scatter)", ph="RF",
    phy="Proposed method: an aircraft crossing a WSPR HF skywave path perturbs SNR/drift of the received spots via forward scatter.",
    mag="HF forward-scatter enhancement from a 60 m aircraft at 1000s km ranges is many tens of dB below the ionospheric skywave signal; WSPR reports 2-min averaged SNR quantized to 1 dB with natural fading of 5-20 dB (estimate).",
    ins=["WSPRnet reporters"], op="yes", arc="wsprnet.org / wspr.live (wspr.live blocked from this workspace)", bg="Ionospheric fading, multipath.",
    dis="Anomalies concentrated on paths crossing the hypothesized track vs control paths.", exp="Blind test: randomize track hypotheses and compare anomaly statistics; use known ADS-B flights as positive control.",
    pc="Known airliner tracks over Europe/US with dense WSPR coverage.", ip="Godfrey track ~33S.", ineg="Physics budget implies no detectable signature.",
    f=0.4, p=0.02, i=0.7, c="low", st="previously_studied", ref="R. Godfrey 'GDTAAA' WSPR analyses (2021-2022, self-published); critiques on independent blogs; no peer-reviewed validation known to me",
    no="I rate this as effectively ruled out by the link budget; the positive control has not been demonstrated in a blind test.")

add(n="Passive HF/VHF bistatic radar by amateur or research receivers", ph="RF",
    phy="Broadcast transmitters reflecting off aircraft produce Doppler-shifted echoes; passive radar works within line of sight (~400 km).",
    mag="Requires receivers within ~400 km of track; southern track over open ocean.", ins=["SDR hobbyist recordings", "KiwiSDR (not widespread in 2014)"],
    op="few", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.1, p=0.01, i=0.5, c="med", st="ruled_out_quantitatively",
    no="Only possible near Malaysia/Thailand.")

add(n="Radio telescope passive radar / RFI logs (MWA, ASKAP)", ph="RF",
    phy="MWA detects aircraft by reflected FM radio; ASKAP band includes the 1.6 GHz aero SATCOM uplink. Both are in Western Australia.",
    mag="Murchison (26.7S 116.7E) to nearest 7th-arc candidates (~25-35S, 95-105E) ~1300-2100 km >> 430 km radio horizon (calc).", ins=["MWA", "ASKAP"],
    op="operating", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="Tingay et al. (2013) MWA FM reflection of aircraft/ISS (from memory).", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Other L-band geostationary satellites receiving the SDU uplink (Thuraya-3, Inmarsat-4F1)", ph="RF",
    phy="The SDU transmits at 1626.5-1660.5 MHz, overlapping mobile uplink bands of Thuraya (98.5E) and Inmarsat-4F1 (143.5E). Their large reflectors receive side-lobe energy from the HGA; operators' interference-monitoring systems can geolocate emitters by TDOA/FDOA between two satellites.",
    mag="SDU EIRP toward I-3F1 ~25 dBW; toward a satellite ~35-80 deg off-boresight perhaps 0-10 dBW; Thuraya G/T ~+15 dB/K (spot beams) -> C/No ~40-50 dB-Hz (estimate) - detectable if recorded.",
    ins=["Thuraya-3", "Inmarsat-4F1/F2 spectrum monitoring"], op="yes", arc=A["UNKNOWN"] + " (operators; retention doubtful)", bg="Thousands of legitimate carriers.",
    dis="Burst times identical to the 7 handshakes.", exp="Inquiry to Inmarsat (I-4) and Thuraya about spectrum monitor captures at handshake times; if any, TDOA/FDOA with I-3F1.",
    pc="Interference geolocation (satID-type) routinely done by operators.", ip="Second-satellite TDOA would collapse each arc to a point - decisive.",
    ineg="None (absence of records expected).", f=0.05, p=0.2, i=1.0, c="med", st="untested", no="Highest-upside RF idea; low probability that captures were retained.")

add(n="HF data link / HF voice emissions", ph="RF",
    phy="If HF radios were used (not normally on this route), sky-wave emissions could be heard across the Indian Ocean.", mag="HF 400 W PEP; global reach.",
    ins=["HFDL ground stations", "HF monitoring stations"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="Check whether 9M-MRO was HFDL-equipped and any logs.", pc="n/a",
    ip="Direction finding", ineg="n/a", f=0.1, p=0.02, i=0.6, c="low", st="untested", no="")

add(n="Precipitation-static (p-static) discharges detected by lightning networks", ph="RF",
    phy="Static wicks discharge corona producing broadband HF/VHF noise; WWLLN/GLD360 operate at VLF and need kA-class strokes.", mag="P-static currents ~uA-mA vs lightning kA: ~1e6x too small.",
    ins=["WWLLN", "GLD360"], op="yes", arc=A["UNKNOWN"], bg="lightning", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="VHF atmospheric radar (Kototabang EAR, 47 MHz) aircraft echo", ph="RF",
    phy="Equatorial Atmosphere Radar (0.2S, 100.3E) sees aircraft passing through its near-zenith beams.", mag="Beams within ~30 deg of zenith -> only aircraft within ~6 km horizontal at FL350; southern tracks pass ~300-700 km west (estimate).",
    ins=["EAR Kototabang"], op="operating (verify)", arc="RISH Kyoto University (not on allowed hosts)", bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.3, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="L-band radiometer RFI (SMOS / Aquarius) from SATCOM uplink", ph="RF",
    phy="SMOS (1400-1427 MHz) and Aquarius (1.413 GHz) map RFI; the aero uplink at 1.63-1.66 GHz is >200 MHz out of band and transmits only during bursts.",
    mag="Out-of-band rejection >50 dB and burst duty <1e-3 -> undetectable (estimate).", ins=["SMOS", "Aquarius"], op="operating", arc=A["UNKNOWN"], bg="Ground RFI",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.0, i=0.6, c="low", st="ruled_out_quantitatively", no="")

add(n="Airborne weather-radar interference spokes on ground X-band radars", ph="RF",
    phy="An aircraft WXR within line of sight of a ground X-band radar on an overlapping frequency produces radial interference spokes pointing at the emitter.",
    mag="Main-beam EIRP 3e5 W -> strong interference at up to ~400 km line-of-sight (estimate).", ins=["ground X-band weather/marine radars around Malacca Strait"], op="some",
    arc=A["UNKNOWN"], bg="Other aircraft WXRs (common).", dis="Spoke bearing tracks the non-transponding target.", exp="If any ground X-band radar archive exists, triangulate spokes.",
    pc="Spokes from other aircraft.", ip="Bearings during turnback.", ineg="n/a", f=0.05, p=0.1, i=0.3, c="med", st="untested", no="Unconventional.")

# ------------------------------------------------------------------ atmospheric acoustics / geophysics in flight
add(n="Jet engine noise on regional seismometers during overflight", ph="cruise",
    phy="Aircraft acoustic waves couple into the ground and are recorded by seismometers as Doppler-shifted tonal/broadband signals; routinely seen for low-flying aircraft, weaker at cruise altitude.",
    mag="777 cruise source ~150 dB re 20 uPa at 1 m in low bands (estimate); at 10.7 km slant: ~150-81-absorption ~60 dB SPL (~0.02 Pa); acoustic-to-seismic coupling ~1e-6 (m/s)/Pa -> ~2e-8 m/s vs quiet-site noise 1e-8-1e-7 m/s at 10-50 Hz: SNR ~0.2-2.",
    ins=SEIS[1:] + ["MetMalaysia MY network stations (e.g., Ipoh, Penang area - verify)", "Thai TMD seismic network"], op="Networks operating; sampling >=40-100 Hz needed",
    arc=A["IRIS"], bg="Cultural noise, wind, ocean microseism.", dis="Doppler 'chirp' with time of closest approach and moveout across stations consistent with ~250 m/s source.",
    exp="Compute closest-approach times from radar track; spectrogram search at stations within 30 km of track; positive control on scheduled overflights with ADS-B tracks.",
    pc="Known airliner overflights at FL350 above the same stations (ADS-B).", ip="Altitude/speed checks of military radar track (low-altitude claims).", ineg="If positive controls work and no signal: higher altitude.",
    f=0.3, p=0.2, i=0.2, c="med", st="untested", no="Novel; only the Malaysian peninsula segment.")

add(n="Engine noise on IMS infrasound arrays", ph="cruise",
    phy="Aircraft are routinely detected by microbarometer arrays within tens of km.", mag="Nearest IMS infrasound stations (IS06 Cocos, IS07, IS52) are >200 km from any track segment except possibly IS06 for some candidates; at 200 km jet noise <1e-3 Pa (estimate) vs noise ~1e-2 Pa.",
    ins=INFRA, op="yes", arc=A["CTBTO"], bg="Wind noise, microbaroms.", dis="n/a", exp="Compute closest approach of track families to IS06.", pc="Aircraft over IS stations.",
    ip="Route constraint if a track passed within ~30 km of Cocos.", ineg="weak", f=0.3, p=0.02, i=0.7, c="low", st="ruled_out_quantitatively", no="Unless a track passed directly over Cocos.")

add(n="Sonic boom", ph="cruise", phy="Requires supersonic flight.", mag="777 Mmo 0.89; no boom.", ins=INFRA, op="yes", arc=A["CTBTO"], bg="n/a", dis="n/a", exp="None.",
    pc="n/a", ip="n/a", ineg="n/a", f=1.0, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Ground witness reports of loud low aircraft (Kota Bharu, Marang)", ph="cruise",
    phy="Villagers/fishermen reported unusual aircraft noise/lights during the turnback.", mag="n/a", ins=["human observers"], op="n/a", arc=A["UNKNOWN"],
    bg="Misattribution", dis="Timing vs radar", exp="n/a", pc="n/a", ip="Low altitude", ineg="n/a", f=0.2, p=0.1, i=0.1, c="low", st="previously_studied", ref="media reports 2014", no="")

add(n="Atmospheric gravity waves / TIDs from aircraft wake", ph="cruise",
    phy="An aircraft's wake injects momentum ~weight x path; far below sources (convection, earthquakes) known to produce detectable TIDs.", mag="Energy ~1e9 J/h dissipated locally vs ~1e15 J for detectable TIDs (estimate).",
    ins=["GNSS TEC"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Aircraft magnetic field at ground magnetometers", ph="cruise", phy="Induced+permanent moment ~1e3-1e4 A m2.", mag="B ~1e-6 nT at 10 km (calc) vs observatory noise ~0.1 nT.",
    ins=["INTERMAGNET (e.g., Learmonth, Gnangara - not near track)"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Aircraft noise entering the ocean (Snell's window) at hydrophones", ph="cruise",
    phy="Airborne sound enters water only within ~13 deg of vertical; detectable by hydrophones directly beneath low-flying aircraft.", mag="At FL350 underwater level <80 dB re 1 uPa directly beneath (estimate) and no hydrophones on track.",
    ins=["hydrophones"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(sup=True, n="Fuel-burn / performance consistency with BTO (endurance limit)", ph="other",
    phy="Fuel at 17:07 (ACARS) and engine-performance models bound the range/speed families consistent with fuel exhaustion at ~00:17.", mag="~43.8 t at 17:07 (reported); burn ~6-7 t/h.",
    ins=["ACARS fuel report", "Boeing performance data"], op="yes", arc=A["ATSB"], bg="Unknown altitude/speed schedule.", dis="n/a", exp="Reproduce with ERA5 temperature/winds.",
    pc="Previous flights' fuel data.", ip="Constrains latitude along arc.", ineg="n/a", f=0.8, p=1.0, i=0.4, c="low", st="previously_studied", ref="ATSB 2014-2017; Boeing analyses cited therein", no="")

add(sup=True, n="ERA5 winds/temperatures along track (meteorological consistency)", ph="other",
    phy="Ground speeds inferred from BTO depend on winds aloft; temperature affects TAS-Mach conversions and fuel flow.", mag="Winds 10-40 kt at FL350 on southern track (estimate).",
    ins=["ERA5 reanalysis", "GDAS"], op="yes", arc=A["ERA5"], bg="n/a", dis="n/a", exp="Use for all track fits (supporting resource).", pc="n/a", ip="Refines tracks.", ineg="n/a",
    f=1.0, p=1.0, i=0.2, c="low", st="previously_studied", ref="Used in DSTG 2016 and independent analyses", no="Reachable; supports contrail pre-screen (H@contrail_polar).")
