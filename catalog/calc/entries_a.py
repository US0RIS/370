"""Cruise-phase optical / thermal / atmospheric-trace and radar mechanisms."""
from common import A, POLAR_IR, GEO_IOR, SAR, VHR, NIGHT_VIS, PMW

E = []
def add(**k): E.append(k)

# ------------------------------------------------------------------ optics / thermal
add(key="dnb_lights", n="Navigation, beacon and strobe lights in VIIRS Day/Night Band", ph="cruise",
    phy="Incandescent nav/beacon lights radiate mostly in the 500-900 nm DNB passband; strobes flash ~ms at ~1 Hz. A point source of intensity I (W/sr) averaged over a 742 m pixel gives L = I/A_pix.",
    mag="Strobe 400 cd -> 0.59 W/sr -> 0.11 nW cm-2 sr-1 pixel-average; total incandescent lighting est. 10-20 W in the 500-900 nm band over ~2pi sr -> ~0.3-0.6 nW cm-2 sr-1; DNB noise ~0.3 nW cm-2 sr-1 (spec Lmin 3 nW at SNR 10). SNR ~0.3 (strobe alone) to ~2 (all lighting) (estimate; magnitudes.py).",
    ins=["Suomi NPP VIIRS DNB"], op="Suomi NPP VIIRS DNB operational; a night pass over the Andaman Sea/Malacca region near ~18:20-20:00 UTC on 7 Mar is plausible (01:30 LT node) - exact pass time must be computed from historical TLEs",
    arc=A["CLASS"] + "; " + A["LAADS"] + " (s3://noaa-nesdis-snpp-pds only holds 2023+)",
    bg="Airglow, lightning, fishing-boat lights (Andaman Sea squid fleets), city lights, detector striping, SAA-like hits.",
    dis="A point (or short streak for multi-scan strobes) along the BTO-consistent track at the computed pass time; colour-free, but position must match aircraft speed/heading across the 16 detector rows; absence in adjacent orbits.",
    exp="Compute SNPP pass times from historical TLEs; propagate candidate tracks (18:22-19:41 UTC) to the scan time of each DNB pixel; matched-filter search for sub-threshold point sources; calibrate detection probability by injecting known lights.",
    pc="Other airliners on N571/P628/L510 airways with ADS-B tracks during the same DNB granule (FR24/ADS-B Exchange history) - determine whether ANY airliner is detectable.",
    ip="Direct position fix at one epoch for the post-radar leg, pinning the turn south timing.",
    ineg="If airliners in the same granule are detectable but MH370 is not, constrains route/time (or lights off).",
    f=0.4, p=0.15, i=0.7, c="med", st="untested", no="Lights may have been switched off (transponder was). Positive control is decisive: if no airliner is visible, rule out.")

add(n="Aircraft lights in DMSP OLS low-light imagery", ph="cruise",
    phy="OLS photomultiplier channel images nocturnal light at 2.7 km smoothed resolution; dilution of a point source is ~13x worse than DNB.",
    mag="Pixel-average radiance ~0.02-0.06 nW cm-2 sr-1 for est. 10-20 W in-band lighting vs OLS threshold ~0.1-1 nW cm-2 sr-1 (estimate) -> SNR << 1.",
    ins=NIGHT_VIS[1:], op="DMSP F15-F18 operating; F17 dawn-dusk (~05:30 LT descending), F16/F18 ~19-20 LT evening passes (before departure at 95E)",
    arc=A["NCEI"], bg="Airglow, moonlight scatter, fishing lights.", dis="Point along track at pass time.",
    exp="None required beyond radiometric budget; optional: check F17 pre-dawn pass (~23:00 UTC) for the southern track.",
    pc="Known large gas flares at similar latitudes.", ip="Position fix.", ineg="None (below threshold).",
    f=0.2, p=0.02, i=0.7, c="med", st="ruled_out_quantitatively", no="Budget in calc/magnitudes.py; OLS ~10x less sensitive per unit point flux than DNB.")

add(n="Landing / wing-inspection lights during low-altitude leg", ph="cruise",
    phy="If landing lights (~600 W halogen, ~3e5 cd beam) were on during a low-altitude segment, scattered light from the sea surface or cloud below could be seen from orbit or by shipping.",
    mag="Upward-escaping fraction ~1% gives ~0.8 nW cm-2 sr-1 pixel-average in DNB (SNR ~2-3, est.).",
    ins=NIGHT_VIS + ["ship lookouts"], op="as H@dnb_lights", arc=A["CLASS"], bg="Fishing vessels with kW lamps (dominant at 5-8N).",
    dis="Moving at ~120-250 m/s between scans; not stationary like boats.", exp="Same pipeline as H@dnb_lights restricted to low-altitude hypotheses.",
    pc="Low-flying aircraft near airports in DNB granules.", ip="Supports low-altitude evasive flight.", ineg="Weak.",
    f=0.4, p=0.05, i=0.5, c="med", st="untested", no="Low-altitude flight after 18:22 is not supported by the 18:25+ BFO/BTO but not excluded for brief periods.")

add(n="Cabin window light escaping upward", ph="cruise",
    phy="Cabin lighting (~1-2 kW electrical) mostly absorbed; windows face sideways so little light escapes upward.",
    mag="Est. <=0.01 nW cm-2 sr-1 pixel-average (magnitudes.py) - 30x below DNB noise.",
    ins=NIGHT_VIS, op="as H@dnb_lights", arc=A["CLASS"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.3, p=0.01, i=0.6, c="med", st="ruled_out_quantitatively", no="Subsumed in H@dnb_lights budget.")

add(key="contrail_polar", n="Linear contrail in polar-orbiter split-window IR (BTD 11-12 um)", ph="cruise",
    phy="If ambient T at cruise level was below the Schmidt-Appleman threshold (~-42 C at 238 hPa) and the air ice-supersaturated, a persistent contrail forms and spreads to 1-5 km width within 30-60 min; it is detected as a linear brightness-temperature-difference feature (Mannstein-type algorithm).",
    mag="T_crit ~ -41 to -44 C at 200-250 hPa (calc); tropical/subtropical FL350 T often -40 to -50 C (estimate). Persistent contrails give BTD ~1-3 K, length 50-500 km, width 1-5 km; detectable at 1 km pixels.",
    ins=POLAR_IR, op="Terra (~10:30/22:30 LT), Aqua (~13:30/01:30 LT), SNPP (~01:30 LT), NOAA-15/18/19, MetOp-A/B all operating. Night passes over the track ~18:30-23:30 UTC exist but timing per orbit must be computed",
    arc=A["LAADS"] + "; " + A["CLASS"] + "; " + A["PATMOSX"] + " (too coarse for contrails but useful cloud context)",
    bg="Natural cirrus streaks, cloud edges, other flights' contrails, cloud-street artefacts.",
    dis="Feature collinear with a BTO-consistent track segment, age-consistent width (wind shear advection by ERA5), absent in earlier imagery, no ADS-B flight explains it.",
    exp="(1) ERA5 T/RHi along candidate tracks to map contrail-formation/persistence probability; (2) acquire all overlapping AVHRR/MODIS/VIIRS night granules 18:30-00:30 UTC; (3) run linear-contrail detector; (4) advect detections back with ERA5 winds to emission time and test against arc geometry.",
    pc="Contrails of known flights (ADS-B) crossing the Bay of Bengal / Indian Ocean the same night; Mannstein et al. method validated over Europe.",
    ip="Would give a timed track segment - potentially the most powerful location constraint after BTO.",
    ineg="If ERA5 shows ice supersaturation on the track and other flights' contrails ARE detected but none along candidates, it discriminates between candidate tracks.",
    f=0.5, p=0.2, i=0.95, c="med", st="untested", no="To my knowledge not systematically published; discussed informally. ERA5 pre-screen is cheap and reachable (nsf-ncar-era5).")

add(n="Contrail in geostationary split-window imagery (INSAT-3D, FY-2, MTSAT-2)", ph="cruise",
    phy="Same contrail physics as H@contrail_polar but 4-5 km pixels and 30-min cadence: only spreading, aged contrails (>1-2 h) wider than ~3 km are visible; the time series gives growth/advection history.",
    mag="BTD of a 3 km-wide contrail in a 4 km pixel ~0.5-2 K (estimate) vs noise ~0.2-0.5 K.",
    ins=GEO_IOR, op="INSAT-3D (82E) and FY-2D/E have split window over the whole track; Meteosat-7 lacks split window; MTSAT-2 too oblique for the southern track",
    arc="IMD/MOSDAC (INSAT-3D, mosdac.gov.in), NSMC China (FY-2) - not on allowed hosts; " + A["GRIDSAT"] + " (single IR channel, 3-hourly; insufficient for BTD)",
    bg="Cirrus, viewing-angle artefacts, navigation errors of 1-2 pixels.",
    dis="Linear feature appearing between consecutive slots, spreading and advecting with ERA5 winds, collinear with candidate track.",
    exp="Request INSAT-3D L1B half-hourly 7-8 Mar; run BTD + Hough-transform line detection; joint fit with polar-orbiter detections.",
    pc="Long-lived contrail outbreaks over India visible in INSAT-3D on other dates.", ip="Timed track segment.", ineg="Weak (sensitivity limited).",
    f=0.35, p=0.1, i=0.9, c="med", st="untested", no="Unconventional; INSAT-3D was only ~8 months into service.")

add(key="calipso_contrail", n="Contrail or aircraft intersected by CALIPSO CALIOP night curtain", ph="cruise",
    phy="CALIOP 532/1064 nm lidar profiles a 70 m footprint along track; a young contrail crossing the CALIPSO track shows as a thin, strongly depolarizing ice layer.",
    mag="Contrail optical depth 0.05-0.5 easily detectable; probability of spatial-temporal intersection with one track segment ~1e-3-1e-2 (estimate: contrail length ~200 km crossing ~2 orbit tracks in the region).",
    ins=["CALIPSO CALIOP"], op="CALIPSO operating (A-Train ~01:30 LT night node)", arc="NASA ASDC (asdc.larc.nasa.gov) - Earthdata; not on allowed hosts",
    bg="Natural thin cirrus.", dis="Isolated thin ice layer at 10-12 km at the precise crossing point of a candidate track.",
    exp="Compute CALIPSO tracks 7/8 Mar; intersect with candidate track families; inspect L1B curtains at intersections.", pc="Published contrail detections by CALIOP (Iwabuchi et al. type studies).",
    ip="Precise point+time.", ineg="Negligible.", f=0.5, p=0.02, i=0.9, c="low", st="untested", no="Cheap geometric pre-check.")

add(n="Contrail shadow on lower cloud at dawn", ph="cruise",
    phy="Contrails cast shadows on underlying cloud/sea when sun elevation is low; only possible after local sunrise.",
    mag="Sunrise along the 7th arc near ~00:00-00:30 UTC; fuel exhaustion ~00:17 UTC -> <=~20 min of sunlit flight, no satellite VIS imaging at that moment except geostationary at 4-5 km.",
    ins=GEO_IOR, op="Meteosat-7/INSAT-3D/FY-2 VIS at 30-min cadence", arc="EUMETSAT/MOSDAC - not on allowed hosts",
    bg="Cloud texture.", dis="Linear dark feature parallel to a bright one.", exp="Check geostationary VIS slots 00:00-01:00 UTC for linear features near arc.",
    pc="Contrail shadows in MODIS (Minnis case studies).", ip="End-point constraint.", ineg="None.",
    f=0.3, p=0.02, i=0.9, c="low", st="untested", no="Low-sun geometry makes shadows long (km) but pixels coarse.")

add(n="Contrail-induced cirrus visible in morning daytime imagery", ph="cruise",
    phy="A persistent spreading contrail laid down at 22:00-00:17 UTC could survive several hours and appear as an anomalous cirrus band in Terra MODIS (~03:30-04:30 UTC) or geostationary daytime VIS/IR.",
    mag="Width 5-20 km after 3-4 h, optical depth 0.1-0.3 (estimate typical for spreading contrails).",
    ins=POLAR_IR + GEO_IOR, op="Terra MODIS day pass over 90-100E ~03:30-04:30 UTC 8 Mar", arc=A["LAADS"],
    bg="Natural cirrus bands.", dis="Band ending abruptly (fuel exhaustion point), back-trajectory alignment with track.",
    exp="Back-advect cirrus bands with ERA5 winds to 00:17 UTC; test if any terminates on the 7th arc.", pc="Aged contrails in mid-latitude MODIS imagery.",
    ip="Would mark the end point of the flight - extremely valuable.", ineg="Weak.", f=0.45, p=0.08, i=0.95, c="med", st="untested", no="Termination of a contrail is a unique discriminant.")

add(n="Contrail illuminated by airglow/moonlight in VIIRS DNB", ph="cruise",
    phy="DNB images clouds by moonlight and, faintly, airglow. First-quarter moon on 8 Mar 2014 had set by local ~midnight, so only airglow illumination (~0.1-1 nW cm-2 sr-1 scene) existed for 01:30 LT passes.",
    mag="Contrail contrast in airglow-only DNB ~ tens of % of 0.1-1 nW -> near noise (estimate).", ins=NIGHT_VIS[:1], op="SNPP operating",
    arc=A["CLASS"], bg="Airglow waves (gravity-wave bands) - easily confused with linear features.", dis="Co-located with IR BTD contrail.",
    exp="Use as confirmatory channel for H@contrail_polar candidates only.", pc="DNB airglow-lit cloud studies (Miller et al.).", ip="Confirmation.", ineg="None.",
    f=0.4, p=0.03, i=0.6, c="low", st="untested", no="Moon phase should be recomputed precisely (first quarter ~8 Mar 2014 per memory).")

add(key="engine_ir", n="Engine hot-section emission in 3.7-4 um channels", ph="cruise",
    phy="Exhaust nozzle/plume at ~600-800 K seen from above within a 1 km pixel raises the 3.9 um brightness temperature through the steep Planck function.",
    mag="~6 m2 at 700 K in a 1 km2 pixel -> dTb ~ +0.2 K at 3.9 um (magnitudes.py) vs NEdT 0.05-0.1 K (MODIS b22/VIIRS M12): SNR ~2-4 if the nozzle is visible from above (partly shielded by wing/nacelle).",
    ins=POLAR_IR + ["INSAT-3D MIR (4 km, dilution x16 -> SNR<0.3)"], op="MODIS, AVHRR ch3B (night), VIIRS M12/M13/I4", arc=A["LAADS"] + "; " + A["CLASS"],
    bg="Noise, cloud-edge artefacts, fire/flare false alarms, HRPT stripe noise.",
    dis="Single-pixel warm anomaly at 3.9 um with no 11 um counterpart, located on a BTO-consistent track at pass time; ghosting along scan direction checked.",
    exp="Same track-propagation framework as H@dnb_lights; search at 3.9 um for 1-pixel anomalies; inject synthetic signals to estimate false alarm rate.",
    pc="Airliners on busy oceanic routes with ADS-B (e.g., over the Bay of Bengal) in night MODIS/VIIRS granules - test whether ANY aircraft is visible at 3.9 um.",
    ip="Position fix at pass epoch.", ineg="Only if positive control shows detectability.", f=0.4, p=0.08, i=0.8, c="med", st="untested",
    no="Unconventional; marginal SNR. VIIRS I4 (375 m, 3.74 um) has ~7x smaller pixel area than 1 km -> dTb ~+1 K (estimate) - worth checking first.")

add(n="Cold airframe occultation in 11 um imagery", ph="cruise",
    phy="The ~230 K airframe (~1500 m2 including wings) blocks warmer sea-surface emission within a pixel.",
    mag="dTb ~ -0.03 to -0.07 K per 1 km pixel (calc) vs NEdT ~0.05-0.1 K: SNR <1.", ins=POLAR_IR, op="as H@contrail_polar", arc=A["LAADS"],
    bg="noise", dis="n/a", exp="None beyond budget; could stack with H@engine_ir.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.4, p=0.02, i=0.8, c="med", st="ruled_out_quantitatively", no="VIIRS I5 375 m pixel gives ~-0.5 K (estimate) - marginal; folded into H@engine_ir search.")

add(n="Exhaust water vapour in 6.7 um water-vapour channel", ph="cruise",
    phy="Engine emits ~1.23 kg H2O per kg fuel (~8 t/h); diluted in a plume spreading to km scales at 10-11 km altitude.",
    mag="~8 t/h H2O = 2.2 kg/s; at 250 m/s -> 9e-3 kg per m of track; spread over 1 km -> ~9e-6 kg m-2 vs upper-tropospheric column above 300 hPa ~0.1 kg m-2: relative perturbation ~1e-4 (estimate).",
    ins=GEO_IOR + POLAR_IR, op="Meteosat-7/INSAT-3D WV channels", arc=A["EUM"], bg="Natural UT humidity variability (10-30%).",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.01, i=0.8, c="low", st="ruled_out_quantitatively",
    no="Detectable only as contrail ice (H@contrail_polar), not as vapour.")

add(n="Engine NOx plume in OMI tropospheric NO2", ph="cruise",
    phy="NOx emission index ~15 g/kg fuel; plume column after spreading compared with OMI detection limit.",
    mag="~100 kg/h NOx -> ~1e13 molec cm-2 for a 10 km wide plume (calc) vs OMI precision ~1e15: 100x below.", ins=["Aura OMI", "MetOp GOME-2"],
    op="Aura OMI (13:45 LT day only) operating; GOME-2A/B", arc=A["UNKNOWN"], bg="Lightning NOx, stratospheric NO2.",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Also OMI is day-only; flight was at night.")

add(n="Soot/sulfate aerosol of exhaust in CALIOP or MODIS AOD", ph="cruise",
    phy="Black carbon EI ~0.01-0.1 g/kg fuel; plume optical depth negligible except in contrail ice.", mag="Aerosol optical depth increment <1e-5 (estimate).",
    ins=["CALIPSO CALIOP", "MODIS AOD"], op="operating", arc=A["LAADS"], bg="Marine aerosol AOD ~0.05-0.1.", dis="n/a", exp="None.",
    pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Specular sun glint from aircraft skin at dawn (geostationary VIS)", ph="cruise",
    phy="Polished aluminium can produce a specular solar glint visible from geostationary orbit when geometry aligns; only after sunrise at the aircraft altitude (~00:00 UTC near the arc).",
    mag="Glint intensity ~ R*E_sun*A_eff/(4pi) with A_eff ~10 m2, R~0.5 -> ~500 W/sr... spread over a 2.5 km VIS pixel -> radiance ~8e-5 W m-2 sr-1 (estimate) vs sunrise ocean radiance ~1-10 W m-2 sr-1 um-1: undetectable.",
    ins=GEO_IOR, op="Meteosat-7 VIS 2.5 km", arc=A["EUM"], bg="Ocean/cloud reflectance.", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.3, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Aircraft lights crossing all-sky meteor/airglow cameras (Malaysia-Thailand segment)", ph="cruise",
    phy="All-sky cameras record aircraft as light trails within ~200-400 km line-of-sight at low elevation; strobes produce dashed trails.",
    mag="Nav light ~100 cd at 100 km -> illuminance ~1e-8 lux ~ magnitude +5 to +7 (estimate) - detectable by sensitive video meteor cameras near zenith ranges; strobes 400 cd brighter.",
    ins=["all-sky airglow imagers (e.g., Chumphon, Kototabang - verify)", "amateur meteor/astronomy cameras in Malaysia/Thailand/Sumatra"],
    op="Kototabang (0.2S 100.3E) airglow imager operational (verify); Chumphon imager >500 km from track (out of line of sight)", arc=A["UNKNOWN"],
    bg="Other aircraft, satellites, meteors.", dis="Trajectory matching 17:20-18:30 UTC military-radar track; no transponder-associated flight.",
    exp="Inventory all-sky cameras within 300 km of the 17:21-18:22 radar track; request frames; triangulate.",
    pc="Scheduled flights over the same cameras.", ip="Independent validation of radar track and altitude (strong check on radar data quality).",
    ineg="Little.", f=0.15, p=0.1, i=0.4, c="med", st="untested", no="Southern track passes no populated land: only useful for the turnback segment.")

add(n="Visual sighting by crews of other aircraft (Andaman Sea / Bay of Bengal)", ph="cruise",
    phy="Crews of aircraft on crossing airways could see nav/strobe lights of an unidentified non-transponding aircraft at ranges up to ~50-100 km at night.",
    mag="Strobe 400 cd at 50 km -> 1.6e-7 lux (~mag +2-3, estimate) - readily visible.", ins=["human observers on other flights", "ATC voice recordings"],
    op="Dense traffic on N571/P628 that night", arc=A["UNKNOWN"], bg="Other traffic.", dis="Unexplained traffic without TCAS return (transponder off).",
    exp="Compile ADS-B tracks of all flights within 100 km of candidate positions 18:22-19:41 UTC; request crew reports via airlines (historical).",
    pc="n/a", ip="Position/time fix.", ineg="Weak.", f=0.1, p=0.1, i=0.5, c="high", st="untested", no="Memory of crews after 12 years unreliable; ATC logs may record queries.")

add(n="Yacht sighting of burning aircraft (Kate Tee report)", ph="cruise",
    phy="Human observation of an aircraft with unusual lights from a yacht in the Andaman Sea on the night of 7-8 Mar.",
    mag="n/a (qualitative)", ins=["human observers"], op="n/a", arc=A["UNKNOWN"], bg="Misidentification, timing uncertainty.",
    dis="Requires consistency with BTO at 19:41 and later.", exp="Reconcile the yacht position/time (from GPS logs if available) with BTO arc 1-2 and the 18:22 position.",
    pc="n/a", ip="Supports a route over the Andaman Sea.", ineg="Already discounted by most analysts.", f=0.2, p=0.05, i=0.3, c="low",
    st="previously_studied", ref="widely reported in media 2014; considered by independent analysts; not used by ATSB", no="")

add(n="Maldives (Kuda Huvadhoo) low-flying aircraft sighting", ph="cruise",
    phy="Villagers reported a low-flying large aircraft ~06:15 local (~01:15 UTC) on 8 Mar.",
    mag="Inconsistent: 01:15 UTC is ~1 h after the final SATCOM transmission at 00:19 and the 6th/7th arcs do not pass near the Maldives at those times.",
    ins=["human observers"], op="n/a", arc=A["UNKNOWN"], bg="Other flights.", dis="BTO arcs.", exp="None - BTO excludes.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.2, c="low", st="ruled_out_quantitatively", ref="media reports Mar 2014; BTO arc geometry (ATSB 2014-2017)", no="")

add(n="Oil-rig worker sighting of burning object (Songa Mercur, off Vietnam)", ph="cruise",
    phy="Reported burning object in the sky SE of Vung Tau.", mag="Inconsistent with Malaysian military radar track westward after 17:21 and BTO at 18:25.",
    ins=["human observer"], op="n/a", arc=A["UNKNOWN"], bg="Flares, other aircraft, meteors.", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.2, c="low", st="ruled_out_quantitatively", ref="widely reported 2014", no="Possibly a bolide or rig flare; outside scope.")

add(n="In-flight cargo/battery fire thermal signature", ph="cruise",
    phy="A fire in the cargo hold (221 kg Li-ion batteries per public manifest reports) would be largely contained inside the fuselage; external IR signature only if burn-through.",
    mag="Contained fire: negligible external radiance. Burn-through of ~1 m2 at 1000 K in a 1 km pixel -> dTb(3.9um) ~ +3 K (estimate), detectable.",
    ins=POLAR_IR + GEO_IOR, op="as H@engine_ir", arc=A["LAADS"], bg="Fires/flares.",
    dis="Hot pixel along track; but BTO/BFO show ~7 h of controlled flight inconsistent with burn-through.",
    exp="Covered by H@engine_ir search.", pc="n/a", ip="Fire scenario.", ineg="Weak.", f=0.4, p=0.01, i=0.4, c="low", st="untested",
    no="Fire scenario implausible given long controlled flight; included for completeness.")

# ------------------------------------------------------------------ radar
add(n="Malaysian military primary radar track (17:30-18:22 UTC)", ph="cruise",
    phy="Primary returns from the 777 (RCS ~10-100 m2) tracked by military air-defence radars across the peninsula and up the Malacca Strait.",
    mag="Detected out to ~18:22 at ~200+ nm from radar heads.", ins=["RMAF air-defence radars", "DCA Kota Bharu/Butterworth PSR"], op="yes",
    arc=A["MIL"] + "; partial plots published in Malaysian SIR (2018)", bg="Clutter, other traffic.", dis="Track continuity.",
    exp="Re-fit published radar plots with ERA5 winds to extract speed/altitude constraints consistent with BFO.", pc="Other flights in same data (not public).",
    ip="Already used as initial condition.", ineg="n/a", f=0.5, p=1.0, i=0.3, c="low", st="previously_studied",
    ref="Malaysian ICAO Annex 13 Safety Investigation Report (Jul 2018); ATSB Operational Search report (Oct 2017); DSTG 'Bayesian Methods in the Search for MH370' (Davey et al. 2016)",
    no="Altitude data from military radar considered unreliable.")

add(n="Thai military radar (Surat Thani area)", ph="cruise",
    phy="Thai air-defence radar reportedly logged an unidentified primary target consistent with MH370.", mag="Reported, detail not public.",
    ins=["RTAF radar"], op="yes", arc=A["MIL"], bg="clutter", dis="timing", exp="n/a", pc="n/a", ip="corroboration", ineg="n/a",
    f=0.1, p=0.8, i=0.2, c="high", st="previously_studied", ref="media reports Mar 2014; referenced in SIR 2018", no="")

add(n="Indonesian air-defence radars (Sabang, Lhokseumawe, Medan)", ph="cruise",
    phy="Northern Sumatra radars cover the Malacca Strait exit and Andaman Sea; a flight around the northern tip of Sumatra would be within ~200-400 km.",
    mag="Radar horizon for FL350 ~430 km (calc); a 10-100 m2 target is well within detection at <300 km for long-range air-defence radars.",
    ins=["TNI-AU radars"], op="Indonesia stated no detection (operational status/recording that night unknown)", arc=A["MIL"], bg="clutter",
    dis="Absence of detection constrains route if radars were confirmed operating.", exp="Obtain official coverage diagrams and operational logs.",
    pc="Routine traffic.", ip="Route around Sumatra.", ineg="If operating and no detection: route stayed beyond ~400 km.", f=0.05, p=0.3, i=0.5, c="high", st="previously_studied",
    ref="Indonesian statements 2014 (media); discussed in ATSB/DSTG route modelling", no="")

add(n="Indian Andaman & Nicobar radars", ph="cruise",
    phy="Indian radars at Car Nicobar/Port Blair could detect a flight crossing the Andaman Sea or passing west of the Nicobars.", mag="Range ~300-400 km (estimate).",
    ins=["Indian military radars"], op="Reportedly not continuously operating at night (media)", arc=A["MIL"], bg="clutter", dis="n/a", exp="n/a", pc="n/a",
    ip="route", ineg="weak", f=0.05, p=0.1, i=0.5, c="high", st="previously_studied", ref="media reports Mar 2014", no="")

add(key="wx_radar", n="Ground weather radars painting MH370 as a hard-target echo (Malaysia/Thailand)", ph="cruise",
    phy="C/S-band weather radars routinely record aircraft as isolated point echoes in reflectivity and Doppler velocity volumes; the low-elevation scans intersect FL350 at 150-400 km range.",
    mag="C-band, 250 kW, 45 dBi, sigma 20 m2: SNR ~27 dB at 200 km, ~20 dB at 300 km (calc) - easily detectable if the beam intersects the aircraft altitude.",
    ins=["MetMalaysia weather radars (sites verify: e.g., Butterworth/Alor Setar/Kota Bharu)", "Thai Meteorological Department radars (Songkhla/Phuket - verify)"],
    op="National weather radar networks operating; archival retention for 2014 unknown", arc=A["UNKNOWN"] + " (national met services)",
    bg="Precipitation, sea clutter, anomalous propagation, other aircraft.", dis="Point echo with Doppler velocity matching 450-500 kt ground speed component; track continuity over successive volume scans (5-10 min).",
    exp="Request raw volume scans 17:00-18:40 UTC; detect point targets with high radial velocity; associate with military radar track; derive altitude from beam elevation.",
    pc="Scheduled flights with ADS-B tracks in the same volumes.", ip="Independent altitude & speed for the turnback - helps resolve BFO/performance models.", ineg="Weak (beam gaps).",
    f=0.15, p=0.5, i=0.35, c="med", st="untested", no="Unconventional; weather radar archives in SE Asia are often retained. Altitude from elevation angle is the unique contribution.")

add(n="Indonesian BMKG weather radar (Banda Aceh / Sabang) hard-target echo", ph="cruise",
    phy="As H@wx_radar for the NW leg passing the northern tip of Sumatra / Andaman Sea (18:22-19:00 UTC).", mag="SNR ~20 dB at 300 km if within beam (calc).",
    ins=["BMKG C-band weather radar(s) in Aceh (existence/site verify)"], op="uncertain", arc=A["UNKNOWN"], bg="as H@wx_radar", dis="as H@wx_radar",
    exp="Locate radar sites/ranges; request archive; same detector as H@wx_radar.", pc="Scheduled flights on Andaman airways.",
    ip="Would directly constrain the post-18:22 leg and timing of the turn south.", ineg="Weak.", f=0.1, p=0.3, i=0.7, c="med", st="untested", no="High value if a radar existed within ~400 km of the 18:22-19:41 track.")

add(n="Penang/KL civil approach primary radars", ph="cruise",
    phy="Civil PSR heads near Penang and KL (if recorded) cover the crossing of the peninsula.", mag="Range ~60-100 nm for PSR (typical).",
    ins=["DCA Malaysia PSR/SSR"], op="yes", arc="Malaysian SIR 2018 (partially)", bg="clutter", dis="n/a", exp="Compare with military plots.", pc="n/a",
    ip="cross-validation", ineg="n/a", f=0.2, p=0.8, i=0.2, c="med", st="previously_studied", ref="Malaysian SIR 2018", no="")

add(n="Jindalee Operational Radar Network (JORN) OTH radar", ph="cruise",
    phy="HF skywave OTH radar with ~1000-3000 km range from Laverton/Longreach/Alice Springs; aircraft detectable when tasked to the relevant sector.",
    mag="Airliner RCS at HF ~10-30 dBsm; detection routine when dwells are allocated.", ins=["JORN"], op="Operating; Australian statements indicated it was not tasked toward the track that night",
    arc=A["MIL"], bg="Sea clutter, ionospheric variability.", dis="Track in sector during 20:00-00:19 UTC.", exp="n/a (classified).", pc="n/a", ip="Major", ineg="n/a",
    f=0.02, p=0.05, i=0.9, c="high", st="previously_studied", ref="Australian Government/media statements 2014", no="Most southern-track candidates lie at the edge or outside JORN coverage (geometry estimate).")

add(n="Diego Garcia / naval radars", ph="cruise",
    phy="Air-surveillance radar at Diego Garcia (7.3S 72.4E).", mag="Southern track candidates lie >2000 km east -> far beyond radar horizon (~430 km for FL350).",
    ins=["military radars"], op="n/a", arc=A["MIL"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", ref="BTO arcs geometry", no="")

add(n="Cocos (Keeling) / Christmas Island wind-finding or ATC radars", ph="cruise",
    phy="Island radars (upper-air wind-finding radar at Cocos tracks radiosondes; airport radars if any) could detect an aircraft passing within ~200-400 km.",
    mag="Wind-finding radars track only the balloon (narrow beam) - incidental aircraft detection unlikely; some candidate tracks pass within ~200-500 km of Cocos around 20:30-21:30 UTC (estimate).",
    ins=["BoM Cocos Island upper-air radar (verify)", "Cocos/Christmas Island airport radar (existence verify)"], op="uncertain", arc=A["UNKNOWN"],
    bg="n/a", dis="Unexplained return", exp="Verify radar existence/archives; compute closest approach per track family.", pc="n/a", ip="Strong route constraint.", ineg="Weak.",
    f=0.1, p=0.03, i=0.8, c="med", st="untested", no="")

add(n="Ship X/S-band marine radar recorded in VDR", ph="cruise",
    phy="Ship navigation radars detect aircraft at low altitude (<~3 km) within ~20-40 km; at FL350 the aircraft is above the vertical beamwidth except at long range.",
    mag="Vertical beamwidth ~20-25 deg: FL350 target inside beam only beyond ~25 km; detection of 20 m2 at 30-40 km plausible (estimate).",
    ins=["merchant ship radars", "VDR"], op="Many vessels on shipping lanes", arc=A["UNKNOWN"] + " (VDRs overwrite after 12-48 h)", bg="sea clutter",
    dis="n/a", exp="n/a", pc="n/a", ip="Position fix", ineg="none", f=0.02, p=0.05, i=0.7, c="high", st="untested", no="Data almost certainly overwritten.")

add(n="Airborne weather radar (X-band) emissions intercepted by ESM/ELINT", ph="RF",
    phy="If the WXR was operating, its ~125 W peak X-band (9.3 GHz) pulses are detectable by electronic support measures on ships/aircraft/satellites at line-of-sight ranges.",
    mag="Main-beam EIRP ~3e5 W peak; at 400 km flux ~1.5e-7 W/m2 -> far above ESM sensitivity (~-60 to -80 dBm).", ins=["naval ESM", "SIGINT satellites"],
    op="unknown", arc=A["MIL"], bg="Other aircraft radars, ship radars at nearby X-band.", dis="Emitter ID of WXR model + no transponder.",
    exp="n/a", pc="n/a", ip="Track", ineg="n/a", f=0.02, p=0.2, i=0.8, c="high", st="untested", no="")

add(n="Radio-altimeter (4.2-4.4 GHz) emissions", ph="RF",
    phy="FMCW radio altimeters radiate ~0.5-1 W downward continuously in flight; leakage could be logged by C-band spectrum monitors, by C-band satellite downlink earth stations as interference, or by radiometers near 6.9 GHz (out of band).",
    mag="1 W, 10 dBi downward at 10.7 km -> sea-level flux ~7e-9 W/m2 directly beneath; satellites see only backlobes (<-20 dB). AMSR2 6.9 GHz rejection >40 dB -> negligible (estimate).",
    ins=["C-band earth stations", "AMSR2 6.9/7.3 GHz (out of band)"], op="yes", arc=A["UNKNOWN"], bg="5G/C-band interference (not in 2014), radar.",
    dis="Swept FMCW signature 4.2-4.4 GHz", exp="None feasible.", pc="n/a", ip="n/a", ineg="n/a", f=0.05, p=0.02, i=0.5, c="high", st="ruled_out_quantitatively",
    no="Only plausible receiver would be an earth station directly beneath (none at sea).")

add(n="Spaceborne SAR incidental image of the aircraft in flight", ph="cruise",
    phy="A SAR acquisition coinciding with the aircraft would image it as a displaced, smeared moving target.",
    mag="SAR acquisitions over open ocean at night are rare (task-driven); probability of a coincident acquisition < 1e-3 (estimate).", ins=SAR, op="operating",
    arc=A["COMMERCIAL"], bg="n/a", dis="Azimuth-displaced bright target", exp="Query catalogs (EOLi/MDA) for any 7 Mar 17:00-8 Mar 00:30 UTC acquisitions along tracks.",
    pc="Aircraft seen in SAR images near airports.", ip="Position fix.", ineg="n/a", f=0.2, p=0.003, i=0.9, c="low", st="untested", no="Catalog check is cheap.")

add(n="Spaceborne cloud radar (CloudSat / TRMM PR / GPM DPR) hard-target return", ph="cruise",
    phy="Profiling radars could register an aircraft in the beam as a point echo.",
    mag="Equivalent Ze for 30 m2: TRMM PR ~7 dBZ vs 17 dBZ threshold; GPM Ku ~7 vs 13 dBZ; CloudSat ~-17 dBZ vs -30 dBZ (detectable) but CloudSat operated daylight-only since 2011 and the flight was at night (calc).",
    ins=PMW[1:3] + ["CloudSat CPR"], op="TRMM, GPM (checkout), CloudSat (day only)", arc=A["UNKNOWN"], bg="Precipitation", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="Plus intersection probability ~1e-5.")

add(n="Lidar (CALIOP) direct hit on the aircraft", ph="cruise",
    phy="A 70 m lidar footprint intersecting the airframe would give a saturating hard-target return.", mag="Intersection probability ~(60 m x 250 m/s x ~1 s)/(region area swept) ~1e-6 (estimate).",
    ins=["CALIPSO CALIOP"], op="operating", arc="NASA ASDC (not reachable)", bg="n/a", dis="n/a", exp="Covered by H@calipso_contrail geometric check.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")
