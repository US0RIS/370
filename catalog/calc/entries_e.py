"""Crowd / unconventional instruments, supporting datasets and miscellaneous mechanisms."""
from common import A, GEO_IOR, POLAR_IR, HYDRO, SEIS

E = []
def add(**k): E.append(k)

add(n="Ship positions near the 7th arc from VOS/ICOADS and WOD XBT casts (unwitting witnesses)", ph="other",
    phy="Ships reporting weather (VOS) or dropping XBTs record position/time; any vessel within ~50-100 km of the end point at 00:19 could have seen lights/descent at dawn or later debris.",
    mag="Shipping density along 30-40S, 90-105E is low (a few vessels per 1e5 km2, estimate).", ins=["VOS weather reports", "SOOP XBT lines", "satellite AIS"],
    op="yes", arc=A["WOD"] + "; ICOADS (NCAR RDA/NCEI - not on allowed hosts)", bg="n/a", dis="Ship within line of sight at 00:15-00:25 UTC.",
    exp="Query WOD 2014-03-07..10 casts within 500 km of the arc (reachable); identify ships; check public statements/logs.", pc="n/a",
    ip="Witness interviews/logs could pin the end point.", ineg="Minor.", f=0.7, p=0.03, i=0.6, c="low", st="untested", no="Cheap first-pass with reachable WOD.")

add(sup=True, n="Search-deployed drift buoys (SLDMB) as drift-model controls", ph="debris", phy="AMSA/RAAF deployed self-locating datum marker buoys during the 2014 surface search; their tracks validate leeway/current models in the exact region and season.",
    mag="Dozens of buoys (estimate).", ins=["SLDMB"], op="Mar-Apr 2014", arc=A["UNKNOWN"] + " (AMSA)", bg="n/a", dis="n/a", exp="Request tracks; score drift products.", pc="n/a",
    ip="Drift-model calibration.", ineg="n/a", f=0.3, p=1.0, i=0.15, c="low", st="untested", no="May already have been used internally by CSIRO; not seen in public reports.")

add(n="Desert Fireball Network / meteor cameras", ph="cruise", phy="All-sky cameras in Western/South Australia record lights to ~300 km.", mag="Nearest candidate track >1000 km from WA cameras (geometry).",
    ins=["DFN (operating 2014, expanding)"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low",
    st="ruled_out_quantitatively", no="")

add(n="Amateur astrophotography, webcams and dashcams (Malaysia/Thailand/Sumatra)", ph="cruise", phy="Long-exposure sky images capture aircraft trails; strobes give dashed trails with known flash cadence.",
    mag="Strobe ~mag +2 at 50 km (estimate) - easily recorded.", ins=["amateur cameras"], op="yes", arc=A["UNKNOWN"], bg="Other aircraft", dis="Trail geometry vs radar track & time.",
    exp="Public appeal / social-media archive search for 7 Mar 17:20-18:30 UTC images with EXIF time.", pc="Scheduled flights in same frames.", ip="Altitude/track validation for the turnback.",
    ineg="n/a", f=0.1, p=0.05, i=0.3, c="med", st="untested", no="")

add(n="SuperDARN Kerguelen HF radar", ph="cruise", phy="HF coherent-scatter radar looking poleward from Kerguelen.", mag="Field of view south of ~50S; aircraft never there.",
    ins=["SuperDARN KER"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Ionosondes (Cocos, Learmonth)", ph="cruise", phy="Vertical-incidence HF sounders see the ionosphere above the station only.", mag="Aircraft echoes only if overhead within ~1-2 km (estimate).",
    ins=["ionosondes"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Meteor radars (e.g., Kototabang) aircraft echoes", ph="cruise", phy="All-sky VHF meteor radars record aircraft as contaminating echoes within ~300 km.",
    mag="Southern tracks pass ~600-800 km west of Kototabang (estimate) -> out of range.", ins=["meteor radars"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a",
    ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Check geometry per track family to confirm.")

add(n="Satellite-laser-ranging station aircraft-avoidance radar (Yarragadee)", ph="cruise", phy="SLR stations run aircraft-detection radars to blank lasers.", mag="Range tens of km; Yarragadee (WA) >1000 km from tracks.",
    ins=["SLR radar"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Space-surveillance radars/telescopes", ph="cruise", phy="Ground space-surveillance sensors occasionally record aircraft passing through their beams.", mag="No such sensor within line of sight of the southern track in 2014 (to my knowledge).",
    ins=["space surveillance sensors"], op="n/a", arc=A["MIL"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Missile early-warning IR satellites (DSP/SBIRS)", ph="impact", phy="Scanning/staring IR sensors detect bright transient heat sources (explosions, bolides).",
    mag="No fuel fire at impact -> no detectable IR transient; cruising engine plume far below thresholds (estimate).", ins=["DSP", "SBIRS GEO"], op="yes", arc=A["MIL"], bg="n/a", dis="n/a",
    exp="None (classified).", pc="Bolide detections released in CNEOS fireball database.", ip="n/a", ineg="n/a", f=0.02, p=0.01, i=0.9, c="high", st="previously_studied",
    ref="US agencies reportedly reviewed classified sensors in 2014 (media); no detection announced", no="")

add(n="GNSS reflectometry (TechDemoSat-1)", ph="debris", phy="GNSS-R senses sea-surface roughness; could see slicks at km scale.", mag="TDS-1 launched Jul 2014; CYGNSS 2016 -> not operating in Mar 2014.",
    ins=["TDS-1"], op="no", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.0, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Excluded by date.")

add(n="ISS crew handheld photography / ISS-mounted cameras", ph="cruise", phy="ISS (51.6 deg inclination) crews photograph night lights; ISERV Pathfinder camera operated 2013-2014 (verify).",
    mag="Aircraft lights below detectability in typical handheld night photos at 400 km except with long exposures (estimate).", ins=["ISS crew cameras", "ISERV"], op="yes",
    arc="NASA Gateway to Astronaut Photography (eol.jsc.nasa.gov) - not on allowed hosts", bg="n/a", dis="n/a", exp="Check ISS ground track vs flight path at 17:00-00:20 UTC.",
    pc="City lights.", ip="n/a", ineg="n/a", f=0.4, p=0.005, i=0.7, c="low", st="untested", no="Cheap geometric check.")

add(n="TRMM Lightning Imaging Sensor catching strobe flashes", ph="cruise", phy="LIS detects transient optical pulses at 777.4 nm (1 nm filter, 2 ms frames, ~4 km pixels).",
    mag="Xenon strobe ~3 J optical per flash, ~0.1%/nm at 777 nm -> ~0.03 uJ m-2 sr-1 um-1 per LIS pixel vs threshold ~4-5 uJ m-2 sr-1 um-1: ~100x below (estimate).",
    ins=["TRMM LIS"], op="TRMM to ~38S; LIS operating", arc="NASA GHRC (not on allowed hosts)", bg="Lightning", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Marine seismic survey streamers in the eastern Indian Ocean", ph="impact", phy="Active seismic vessels tow km-long hydrophone streamers recording continuously during surveys.",
    mag="Any vessel within ~1000 km of the arc on 8 Mar would record impact/implosions at high SNR (estimate).", ins=["industry seismic vessels"], op="Survey locations Mar 2014 unknown (most off NW/W Australia)",
    arc=A["COMMERCIAL"], bg="Own airgun shots.", dis="n/a", exp="Check survey permits/NOPSEMA records for Mar 2014 active surveys.", pc="n/a", ip="Timing/bearing.", ineg="n/a",
    f=0.1, p=0.05, i=0.8, c="med", st="untested", no="")

add(n="Naval undersea surveillance / sonobuoys", ph="impact", phy="Military passive acoustic systems may monitor the Indian Ocean.", mag="Unknown.", ins=["classified"], op="unknown",
    arc=A["MIL"], bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Location", ineg="n/a", f=0.01, p=0.2, i=0.95, c="high", st="untested", no="")

add(n="Southern Ocean whale-research acoustic recorders (AAD / IWC-SORP)", ph="impact", phy="Autonomous recorders deployed for Antarctic blue/fin whale monitoring (e.g., Kerguelen Plateau, off Antarctica) record low-frequency sound continuously.",
    mag="Ranges ~2000-4000 km; SOFAR shoals to surface south of the polar front, increasing losses (estimate RL ~70-95 dB).", ins=["AAD recorders (2014 sites to verify)"], op="verify",
    arc=A["UNKNOWN"] + " (Australian Antarctic Data Centre)", bg="Whales, ice noise.", dis="Timing consistent with other receivers.", exp="Inventory 2014 deployments; request data.",
    pc="Ice-quake / earthquake T-phases.", ip="Additional receiver geometry (southern bearing).", ineg="Weak.", f=0.15, p=0.1, i=0.8, c="med", st="untested", no="Unconventional.")

add(n="Other acoustic loggers off NW Australia (AIMS/industry: Scott Reef, Browse, Exmouth)", ph="impact", phy="Environmental-monitoring hydrophones for whales near offshore gas fields.",
    mag="Shelf-edge sites; ranges 1500-2500 km (estimate).", ins=["industry/AIMS loggers"], op="unknown", arc=A["UNKNOWN"], bg="Industrial noise.", dis="n/a",
    exp="Inventory via Curtin CMST / NOPSEMA environmental plans.", pc="n/a", ip="TDOA.", ineg="n/a", f=0.1, p=0.1, i=0.7, c="med", st="untested", no="")

add(n="RHUM-RUM ocean-bottom seismometers", ph="impact", phy="Large OBS array around La Reunion.", mag="Deployed Oct 2012 - recovered ~Nov 2013 (from memory) -> not recording in Mar 2014.",
    ins=["RHUM-RUM OBS"], op="no", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.0, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Excluded by date (verify).")

add(n="IMOS ocean gliders", ph="impact", phy="Gliders carry CTD/optics, rarely hydrophones; operate on the WA shelf.", mag="Out of range/no acoustic sensors.", ins=["IMOS ANFOG"], op="yes",
    arc="s3://imos-data/IMOS/ANFOG/ - REACHABLE", bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.3, c="low", st="ruled_out_quantitatively", no="")

add(sup=True, n="Radiosonde humidity for contrail persistence (Cocos, Learmonth, Perth)", ph="other", phy="Supporting data: upper-tropospheric RHi from soundings near the track at 00Z/12Z.",
    mag="RHi accuracy ~10-20% in UT.", ins=["radiosondes (Cocos 96996 - verify)"], op="yes", arc="IGRA (NCEI - not reachable); ERA5 assimilates them (" + A["ERA5"] + ")",
    bg="Dry bias.", dis="n/a", exp="Use in contrail pre-screen.", pc="n/a", ip="Prioritizes H@contrail_polar.", ineg="If dry everywhere, contrail search deprioritized.", f=0.6, p=1.0, i=0.2, c="low",
    st="untested", no="Supporting.")

add(sup=True, n="GNSS radio-occultation humidity profiles (COSMIC, GRAS)", ph="other", phy="Supporting: RO refractivity constrains UT humidity/temperature near the track.", mag="~1000+ profiles/day globally.",
    ins=["COSMIC", "MetOp GRAS"], op="yes", arc="CDAAC/UCAR (not on allowed hosts); assimilated in ERA5", bg="n/a", dis="n/a", exp="Supporting for contrail pre-screen.", pc="n/a",
    ip="n/a", ineg="n/a", f=0.5, p=1.0, i=0.1, c="low", st="untested", no="Supporting.")

add(sup=True, n="Meteorological reports from other aircraft (AMDAR)", ph="other", phy="Other flights report temperature/wind at cruise levels.", mag="Sparse over southern IO at night.",
    ins=["AMDAR"], op="yes", arc="WMO/NOAA MADIS (not reachable); assimilated in ERA5", bg="n/a", dis="n/a", exp="Supporting.", pc="n/a", ip="n/a", ineg="n/a", f=0.4, p=1.0, i=0.1, c="low",
    st="untested", no="Supporting.")

add(n="Hyperspectral IR sounders (IASI, AIRS, CrIS) detecting young contrail ice", ph="cruise", phy="Thin ice clouds have a distinctive 8-12 um spectral signature; sounder footprints are 12-14 km.",
    mag="1-3 km-wide contrail fills 8-25% of a footprint; detectable ice optical depth ~0.02-0.05 -> marginal (estimate).", ins=["IASI MetOp-A/B", "AIRS Aqua", "CrIS SNPP"],
    op="operating", arc=A["EUM"] + "; NASA GES DISC (not reachable)", bg="Thin cirrus.", dis="Linear sequence of ice-flagged footprints along candidate track.", exp="Add-on to H@contrail_polar.",
    pc="Contrails over Europe in IASI.", ip="Confirmation channel.", ineg="n/a", f=0.3, p=0.05, i=0.7, c="med", st="untested", no="")

add(n="Dissipation trail (distrail) cut through thin cirrus", ph="cruise", phy="Aircraft flying within/just above thin cirrus can evaporate ice via exhaust heat/wake mixing, leaving a linear clear channel.",
    mag="Channel width 0.5-2 km, lifetime tens of minutes (estimate); detectable in 375-1000 m IR imagery as a warm linear feature.", ins=POLAR_IR, op="operating", arc=A["LAADS"],
    bg="Cloud gaps", dis="Linear clear lane collinear with candidate track.", exp="Same line detector as H@contrail_polar but for warm anomalies inside cirrus decks.", pc="Documented distrails in MODIS case studies.",
    ip="Track segment.", ineg="n/a", f=0.4, p=0.03, i=0.9, c="med", st="untested", no="Unconventional complement to contrail search.")

add(key="fallstreak", n="Fallstreak hole / canal cloud from final descent through supercooled cloud", ph="descent",
    phy="Aircraft passing through supercooled (-10 to -20 C) altocumulus induce ice nucleation by adiabatic cooling over wings/props (aircraft-produced ice particles). Ice grows at the expense of droplets, opening a hole or canal that expands for ~1 h and is visible in satellite imagery. A steep spiral at dawn through such a layer near the 7th arc would leave a uniquely located hole/canal.",
    mag="Holes grow to ~10-50 km within ~1 h (published cases); INSAT-3D VIS (1 km) and Meteosat-7 VIS (2.5 km) half-hourly from ~00:30 UTC after sunrise resolve this (estimate).",
    ins=GEO_IOR[:4] + POLAR_IR[:1], op="Geostationary VIS after sunrise (~00:00-00:30 UTC on the arc); Terra ~04 UTC", arc="MOSDAC/EUMETSAT/NSMC (not reachable); " + A["GRIDSAT"] + " (IR only, 3-hourly - too coarse)",
    bg="Natural fallstreak holes from other aircraft (commercial routes rare there), convective holes.", dis="A hole/canal appearing in the first post-dawn slot, centred within ~20-40 km of the 7th arc, with no other traffic; growth rate consistent with APIP physics.",
    exp="ERA5: map supercooled mid-level cloud (T -10..-25 C, cloud liquid) along the arc at 00:20 UTC; if present, request INSAT-3D/Meteosat-7 VIS 00:00-02:00 UTC and inspect for holes; trajectory check vs ERA5 winds.",
    pc="Documented aircraft-induced holes (Heymsfield et al. 2010-2011 BAMS/Science) in MODIS/GOES imagery.", ip="Would pinpoint the end of flight to ~10-20 km - decisive.",
    ineg="If supercooled cloud was present along the whole arc and no hole appeared, constrains end mode (e.g., glide below cloud?) - weak.", f=0.35, p=0.04, i=1.0, c="low", st="untested",
    no="Novel to my knowledge; cheap ERA5 pre-screen from reachable hosts decides whether worth pursuing.")

add(n="Mechanical hole punched in stratocumulus by the final dive", ph="descent", phy="A high-speed plunge through warm stratocumulus mixes dry air into the deck, leaving a small clear patch.",
    mag="Patch ~0.1-1 km closing within ~10-30 min (estimate) - below 1-2.5 km geostationary VIS resolution by the first post-dawn slot.", ins=GEO_IOR, op="yes", arc=A["EUM"],
    bg="Cellular cloud gaps", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.4, p=0.01, i=0.9, c="low", st="ruled_out_quantitatively", no="Contrast with the ice-nucleation mechanism above, which self-amplifies.")

add(n="Contrail radiative signature in CERES broadband fluxes", ph="cruise", phy="Contrail changes OLR within 20 km footprints.", mag="<1 W m-2 footprint-mean change vs natural variability ~10 W m-2 (estimate).",
    ins=["CERES Terra/Aqua/SNPP"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Inmarsat-3F1 spacecraft receive AGC/telemetry", ph="RF", phy="Satellite telemetry sums total received power across a beam.", mag="A single burst changes total beam power by <<0.1 dB (estimate).",
    ins=["I-3F1 telemetry"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.1, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="End-of-flight Rx power / C/No trend (00:19:29-00:19:37) as attitude indicator", ph="descent",
    phy="During a steep descent and possible bank, HGA steering errors and body-masking change received power at the GES; the two final bursts' Rx Power/C/No (redacted publicly) could indicate attitude extremes (high bank/pitch).",
    mag="HGA gain loss of 3-10 dB at extreme attitudes (estimate).", ins=["Inmarsat GES logs (unredacted)"], op="yes", arc="Inmarsat/ATSB (not public)", bg="Warm-up effects on SDU.",
    dis="Power drop vs earlier steady handshakes.", exp="Obtain fields; model HGA gain vs attitude.", pc="Final bursts of other aircraft in manoeuvres (unlikely available).",
    ip="Supports spiral vs glide.", ineg="n/a", f=0.2, p=0.5, i=0.3, c="low", st="untested", no="")

add(n="Internal waves generated by sinking wreck", ph="sinking", phy="A sinking body in stratified water radiates internal gravity waves.", mag="Energy ~1e5-1e6 J into ~km-scale waves; no moorings nearby (estimate).",
    ins=["moorings"], op="none", arc=A["UNKNOWN"], bg="Internal tides ~1e15 J", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="HJ-1A/B wide-swath 30 m optical imagery (slick/debris)", ph="debris", phy="Chinese HJ-1A/B CCD cameras (30 m, ~700 km swath, 2-day revisit) could image slicks/large debris if acquisitions were made over the open Indian Ocean.",
    mag="30 m pixels resolve slicks of 0.2-3 km2 easily (estimate).", ins=["HJ-1A/B CCD"], op="operating (ocean acquisitions uncertain)", arc=A["COMMERCIAL"] + " (CRESDA)", bg="Clouds",
    dis="Drift-consistent slick/debris.", exp="Query CRESDA catalog 8-15 Mar along arc.", pc="n/a", ip="Impact location.", ineg="n/a", f=0.1, p=0.02, i=0.9, c="med", st="untested", no="Unconventional.")

add(n="HF ocean radar (IMOS ACORN)", ph="impact", phy="Coastal HF radars measure surface currents to ~100-200 km.", mag="Arc >1000 km from WA radars.", ins=["ACORN"], op="yes",
    arc="s3://imos-data/IMOS/ACORN/ - REACHABLE", bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Wave buoys and deep-water wave moorings off WA", ph="impact", phy="Measure ocean surface waves.", mag="Impact waves negligible at >1000 km (see DART entry).", ins=["IMOS wave buoys"], op="yes",
    arc="s3://imos-data/IMOS/ANMN/Wave_Buoys/ - REACHABLE", bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="GNSS signal occultation/diffraction by the aircraft at ground CORS stations", ph="cruise",
    phy="An aircraft crossing the line of sight between a GNSS satellite and a ground receiver produces a diffraction dip in C/No (Fresnel zone ~45 m at 10.7 km); dense CORS networks log 1 Hz SNR.",
    mag="Expected number of LOS crossings during the ~300 km peninsula crossing with ~80 stations x ~10 satellites ~0.05-0.1 (estimate); dip several dB for ~0.2 s (sampled at 1 Hz -> often missed).",
    ins=["Malaysian MyRTKnet CORS (JUPEM)", "Thai/Singapore CORS", "IGS stations (e.g., NTUS)"], op="yes", arc=A["UNKNOWN"] + " (national geodetic agencies; IGS via CDDIS blocked)",
    bg="Multipath, vegetation.", dis="Dip timing matches predicted crossing epochs from radar track.", exp="Predict crossing epochs for candidate altitudes; request 1 Hz RINEX SNR for those stations.",
    pc="Aircraft near airports producing SNR dips in published GNSS studies.", ip="Precise 3D position of the aircraft at that instant (altitude!).", ineg="n/a",
    f=0.1, p=0.03, i=0.5, c="med", st="untested", no="Novel; low probability, but altitude validation would be unique.")

add(n="Satellite phones carried by passengers (Iridium/Thuraya)", ph="RF", phy="Handsets attempting registration from the cabin through windows could reach satellites; network logs record registration attempts with location.",
    mag="Iridium handset ~0.6 W; cabin attenuation ~20-30 dB -> marginal (estimate).", ins=["Iridium", "Thuraya"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="IMEI/IMSI of a passenger device.",
    exp="Law-enforcement inquiry (probably done).", pc="n/a", ip="Location.", ineg="n/a", f=0.05, p=0.02, i=0.9, c="high", st="untested", no="")

add(n="Albatross / seabird GPS-tracking studies as accidental debris detectors", ph="debris", phy="Wandering/Amsterdam albatrosses from Amsterdam/Crozet forage over thousands of km of the SE Indian Ocean and investigate floating organic material and vessels; GPS loggers record tortuous search behaviour at food patches.",
    mag="A handful of tracked birds over ~1e7 km2 (estimate) -> encounter probability per bird ~1e-3-1e-2.", ins=["seabird GPS loggers (CNRS Chize programmes)"], op="likely some deployments in Mar 2014 (verify)",
    arc=A["UNKNOWN"] + " (Seabird Tracking Database / BirdLife)", bg="Natural food patches, fishing vessels.", dis="Area-restricted search events near drift-corrected debris positions.",
    exp="Query Seabird Tracking Database for Mar-Apr 2014 tracks crossing 25-40S, 85-105E; compare search events to drift-corrected debris fields.", pc="Birds attending fishing vessels (VMS-matched).",
    ip="Weak location hint.", ineg="n/a", f=0.15, p=0.01, i=0.4, c="med", st="untested", no="Highly unconventional; very low expected value.")

add(n="Submarine telecom cables as distributed sensors", ph="impact", phy="Polarization (SOP) and DAS sensing on telecom cables detect earthquakes/ocean waves.", mag="No such recording in 2014; nearest cables far from the arc.",
    ins=["telecom cables"], op="no", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.0, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Excluded by date/technology.")

add(n="Consumer/amateur weather-station barometers under the flight path", ph="cruise", phy="Pressure fluctuations from overflight.", mag="Jet noise/pressure at ground ~0.02 Pa vs consumer barometer resolution ~1-10 Pa.",
    ins=["amateur weather stations"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.3, c="low", st="ruled_out_quantitatively", no="")

add(n="Ground lidar networks (MPLNET) seeing contrail", ph="cruise", phy="Zenith micro-pulse lidars detect contrails directly overhead.", mag="No MPLNET site under the post-17:21 track (geometry).",
    ins=["MPLNET"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Maldives/Sri Lanka coastal hydrophones and island recorders", ph="impact", phy="Whale-research recorders near the Maldives/Sri Lanka could detect a SOFAR arrival from the south.",
    mag="Range >3500 km plus shelf losses -> RL <80 dB (estimate).", ins=["research recorders"], op="unknown", arc=A["UNKNOWN"], bg="whales, shipping", dis="n/a", exp="Inventory only.",
    pc="n/a", ip="n/a", ineg="n/a", f=0.05, p=0.02, i=0.6, c="med", st="untested", no="")

add(n="Ship hull-mounted echo sounders/ADCPs ensonifying the sinking wreck", ph="sinking", phy="A vessel directly above would see the sinking wreck in its echogram.", mag="Requires a ship within ~1 km at the time (probability ~1e-5, estimate).",
    ins=["ship echosounders"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.1, p=0.0, i=0.9, c="high", st="ruled_out_quantitatively", no="")

add(n="Argo float profile perturbed by impact/sinking", ph="sinking", phy="A float within ~1 km during impact/sinking could record anomalous mixing or hit debris.", mag="Float density ~1 per 3x3 deg -> probability ~1e-6 (estimate).",
    ins=["Argo"], op="yes", arc=A["IMOS_ARGO"], bg="n/a", dis="n/a", exp="None beyond proximity check.", pc="n/a", ip="n/a", ineg="n/a", f=0.9, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively",
    no="Proximity check is trivial with reachable data.")

add(n="GOCE gravity gradiometry", ph="seabed", phy="Satellite gravity gradients.", mag="GOCE re-entered Nov 2013 -> not operating; signal negligible anyway (see GRACE entry).", ins=["GOCE"], op="no",
    arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.0, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Aircraft-triggered lightning strike located by lightning networks", ph="cruise",
    phy="Airliners trigger most of the lightning strikes they receive when flying through electrified cloud; a triggered flash is located by VLF/LF networks to a few km and timestamped to microseconds. The southern track crossed the ITCZ/equatorial convection ~20:00-21:30 UTC.",
    mag="Airliner strike rate ~1 per 1000-3000 flight hours overall (commonly cited), much higher when penetrating active convection; WWLLN detection efficiency ~10-30% for strong strokes (estimate) -> prior probability ~0.1-1%.",
    ins=["WWLLN", "Vaisala GLD360", "TRMM LIS (optical, to 38S)"], op="WWLLN and GLD360 operating; TRMM LIS operating", arc="WWLLN (University of Washington, licensed), GLD360 (commercial) - not reachable",
    bg="Natural lightning in the same storms (dominant).", dis="Isolated stroke at the edge of/outside the main cell, lying on a BTO-consistent track at the BTO-consistent time; positive-polarity bipolar signatures typical of aircraft-initiated flashes (literature).",
    exp="Map lightning 19:00-22:00 UTC along candidate track families; compute, per family, the likelihood of a stroke within +-5 km/+-1 min; compare with random-track control families.",
    pc="Documented aircraft strikes in Japan/Europe matched to lightning-location data (published studies).", ip="A timed fix on the southern leg - strong.", ineg="Weak (low prior).",
    f=0.2, p=0.01, i=0.9, c="med", st="untested", no="Novel to my knowledge.")

add(n="Absence of debris on Sumatra/Java coasts (northern-origin test)", ph="debris", phy="Origins on the northern part of the arc (<~25S) would put some debris onto Indonesian coasts within months under the South Equatorial/Java currents.",
    mag="Stranding probabilities per origin from drift ensembles (to compute).", ins=["beachcombers", "fishers"], op="n/a", arc=A["UNKNOWN"], bg="Massive marine litter background; low awareness.",
    dis="Part numbers.", exp="Drift-ensemble stranding probabilities vs public awareness proxies.", pc="n/a", ip="n/a", ineg="Weakly disfavors northern origins.",
    f=0.3, p=0.3, i=0.2, c="low", st="untested", no="")

add(n="Young-contrail ice via night-time 3.7-11 um brightness-temperature difference", ph="cruise",
    phy="Fresh contrails consist of small ice crystals that make the night-time BTD(3.7-11 um) strongly negative/positive relative to natural cirrus; this detects contrails minutes old and only ~0.2-1 km wide, extending sensitivity to non-persistent contrails.",
    mag="BTD(3.7-11) of a 0.5 km-wide young contrail in a 375 m VIIRS I4/I5 pixel pair ~1-4 K (estimate) vs noise ~0.3-0.5 K.", ins=["Suomi NPP VIIRS I4/I5 (375 m)", "MODIS b20/b31", "AVHRR ch3B/ch4"],
    op="All operating at night", arc=A["LAADS"] + "; " + A["CLASS"], bg="Cloud edges, noise in cold scenes (3.7 um noisy below ~220 K).",
    dis="Thin linear feature terminating at the aircraft position at scan time (young contrail tail).", exp="Add BTD(3.7-11) channel to the H@contrail_polar detector; prioritize SNPP passes ~18:30-20:00 UTC.",
    pc="Young contrails of ADS-B-tracked flights in VIIRS night imagery.", ip="Position+heading at pass time.", ineg="If positive controls are detectable and ERA5 says formation was possible, absence constrains track.",
    f=0.45, p=0.12, i=0.9, c="med", st="untested", no="Contrail FORMATION (not persistence) only needs T below ~-42 C at FL350, much more common than ice supersaturation.")
