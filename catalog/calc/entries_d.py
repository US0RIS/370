"""Ocean-surface, chemistry, debris-drift and biology mechanisms."""
from common import A, SAR, VHR, POLAR_IR, ALT, SCAT, PMW, GEO_IOR

E = []
def add(**k): E.append(k)

add(key="sar_slick", n="Residual fluid slick (hydraulic fluid, oil, residual fuel) in SAR", ph="impact",
    phy="Films damp capillary/short gravity waves, reducing Bragg backscatter by 3-10 dB; detectable in C/X-band SAR at winds ~2-10 m/s. Residual fluids est. 200 L hydraulic + 70 L oil + <300 L fuel.",
    mag="Spread to 0.1-1 um -> 0.2-3 km2 per fluid (calc); thinner (monolayer-scale) sheens could cover tens of km2 but kerosene evaporates within hours and Southern Ocean winds (often >8 m/s) break films.",
    ins=SAR, op="RADARSAT-2, TerraSAR-X, COSMO-SkyMed, RISAT-1 operating; acquisitions over the arc on 8-10 Mar only if pre-tasked/background mission",
    arc=A["COMMERCIAL"] + " (MDA, Airbus, e-GEOS, ISRO catalogues)", bg="Biogenic slicks, low-wind areas, rain cells, internal waves, ship discharges.",
    dis="Compact dark patch near the arc in the first ~48 h, shape consistent with point release advected by currents/winds; absent later.",
    exp="Query catalogs for any SAR acquisitions 8-12 Mar within 200 km of the 7th arc 20-40S; if any, run slick detection and drift-correct with ERA5 winds + altimetry currents.",
    pc="Ship oil discharges and the Montara (2009) slick off WA in SAR.", ip="Impact location within a few km.", ineg="Weak (coverage).",
    f=0.3, p=0.04, i=1.0, c="med", st="untested", no="Catalog query is cheap; acquisitions in the first days probably sparse (search focus was South China Sea until ~15 Mar).")

add(key="glint_slick", n="Slick in MODIS/VIIRS sunglint imagery (8-10 Mar)", ph="impact",
    phy="Thin films smooth the surface and change sunglint brightness (bright or dark contrast depending on geometry); MODIS 250 m bands 1-2 detect slicks of ~1 km2 within the glint zone.",
    mag="0.2-3 km2 slick = 3-50 MODIS 250 m pixels (calc); glint zone ~500-1000 km wide; probability that the impact site fell in Terra/Aqua/VIIRS glint on 8 Mar ~0.1-0.3 per sensor-pass, times cloud-free fraction (~0.3-0.5 at 30-40S, estimate).",
    ins=POLAR_IR[:1] + ["Suomi NPP VIIRS I1/I2 (375 m)"], op="Terra ~04 UTC, Aqua ~07 UTC, SNPP ~07 UTC passes over 90-105E on 8 Mar", arc=A["LAADS"],
    bg="Biogenic slicks, internal waves, cloud shadows, wind lulls.", dis="Isolated compact slick near the arc on 8 Mar, absent on 7 Mar, consistent drift on 9 Mar.",
    exp="Compute glint geometry for Terra/Aqua/SNPP passes 8-9 Mar along the arc; obtain L1B 250 m tiles; run slick detection; drift-consistency test.",
    pc="Natural seep and ship slicks in MODIS glint (Hu et al. methods).", ip="Impact location.", ineg="Weak.", f=0.35, p=0.06, i=1.0, c="med", st="untested",
    no="Unconventional; LAADS blocked from here.")

add(key="landsat", n="Landsat-8/7 acquisitions over the arc (slick/debris)", ph="debris",
    phy="Landsat-8 OLI (30 m) would resolve slicks and larger debris clusters; but WRS-2 acquisitions over open ocean are normally not scheduled.",
    mag="30 m pixels resolve ~10 m objects at low contrast; acquisition probability over open ocean ~0 unless special request.", ins=["Landsat-8 OLI/TIRS", "Landsat-7 ETM+"], op="operating",
    arc=A["LANDSAT"], bg="n/a", dis="n/a", exp="Query gs://gcp-public-data-landsat/index.csv.gz for scenes 2014-03-08..04-30 with footprints within 300 km of the 7th arc (cheap).",
    pc="Island scenes (Cocos, Christmas).", ip="Imagery of debris.", ineg="Expected null; confirms no archive.", f=0.95, p=0.01, i=0.8, c="low", st="untested", no="Trivial to run from allowed hosts.")

add(key="alt_bloom", n="Slick-induced sigma0 bloom in radar altimeter waveforms", ph="impact",
    phy="Surface films and calm patches cause anomalously high nadir backscatter ('sigma0 blooms') and peaky waveforms in Ku/Ka altimetry.",
    mag="Bloom of 5-15 dB over a few km; per-cycle probability that a ground track crosses a ~10 km patch ~0.04 (Jason-2) to ~0.15 (SARAL) (calc) within the slick lifetime of ~1-2 days -> ~0.01-0.02 total (estimate).",
    ins=ALT, op="Jason-2, SARAL/AltiKa, CryoSat-2 operating", arc=A["PODAAC"], bg="Natural low-wind blooms (common in tropics, rarer at 30-40S with strong winds).",
    dis="Bloom located on the arc on 8-9 Mar; absent on repeat passes.", exp="Extract 20/40 Hz sigma0 for all passes crossing the 7th arc 8-10 Mar; flag blooms; compare with ASCAT wind.",
    pc="Blooms over known slicks (e.g., Deepwater Horizon in Jason-1/2 data).", ip="Impact point to within track resolution.", ineg="Weak.", f=0.3, p=0.01, i=0.9, c="low", st="untested", no="Unconventional; cheap if altimeter data reachable.")

add(n="Slick damping in ASCAT scatterometer", ph="impact", phy="Damped capillary waves lower sigma0, mimicking low wind.",
    mag="Slick area 0.2-3 km2 vs 12.5-25 km cell (156-625 km2): fractional coverage <2% -> sigma0 change <0.1 dB vs noise ~0.3 dB (calc).", ins=SCAT, op="ASCAT MetOp-A/B",
    arc=A["EUM"], bg="wind variability", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Slick emissivity change in passive microwave", ph="impact", phy="Thick oil (>0.1 mm) raises microwave emissivity; thin sheens do not.",
    mag="Sheen thickness <1 um vs detectability >~100 um; area << footprint (~10-50 km).", ins=PMW, op="operating", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.",
    pc="Deepwater Horizon thick oil.", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Slick thermal-IR emissivity/temperature contrast", ph="impact", phy="Thick oil appears warmer by day/cooler at night in TIR; thin films negligible.",
    mag="<1 um films: <0.05 K contrast (estimate) over 1-3 km2 in a 1 km pixel.", ins=POLAR_IR, op="operating", arc=A["LAADS"], bg="SST fronts", dis="n/a", exp="None.",
    pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Impact foam / whitewater patch", ph="impact", phy="Air entrainment produces a whitewater patch visible in optical imagery.",
    mag="Foam decays in minutes; first daylight polar pass ~04 UTC (hours later).", ins=POLAR_IR, op="yes", arc=A["LAADS"], bg="whitecaps", dis="n/a", exp="None.", pc="n/a",
    ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Impact mixing perturbing SST or ocean colour", ph="impact", phy="Water entry mixes the upper ~10-50 m locally.",
    mag="Affected area <~0.1 km2; restratifies within hours (estimate).", ins=POLAR_IR + ["MODIS ocean colour"], op="yes", arc=A["IMOS_SRS"], bg="Mesoscale variability",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.8, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Purple hydraulic fluid (Skydrol) colour anomaly", ph="impact", phy="Phosphate-ester hydraulic fluid is dyed purple; a dense patch could alter water-leaving radiance.",
    mag="200 L diluted over >0.2 km2 -> optical depth of dye << 1e-3 (estimate).", ins=["MODIS/VIIRS ocean colour"], op="yes", arc=A["IMOS_SRS"], bg="n/a", dis="n/a",
    exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.8, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Bioluminescence stimulated by impact/sinking", ph="impact", phy="Mechanical stimulation of dinoflagellates emits light; DNB has detected large milky-sea events.",
    mag="Area <1 km2, duration minutes; no DNB pass at 00:20 UTC (SNPP night node ~19 UTC at 95E); dawn twilight.", ins=["SNPP VIIRS DNB"], op="yes", arc=A["CLASS"], bg="n/a",
    dis="n/a", exp="None.", pc="Milky seas (Miller et al. 2005, OLS).", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.9, c="low", st="ruled_out_quantitatively", no="")

add(n="Fish kill and seabird aggregation after impact", ph="impact", phy="The impact shock wave kills fish within tens of metres; floating fish attract seabirds.",
    mag="Local, short-lived (hours).", ins=["ships/aircraft observers"], op="Aerial search arrived ~10+ days later", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a",
    ip="n/a", ineg="n/a", f=0.2, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(key="vhr_debris", n="Floating debris in very-high-resolution optical imagery (Mar 2014)", ph="debris",
    phy="Panels, seats, insulation and composite parts float for days-weeks; 0.3-2 m pixels detect objects >1-2 m in calm, cloud-free conditions.",
    mag="Debris field area grows from ~1 km2 to >1000 km2 in weeks; individual items 0.5-5 m.", ins=VHR, op="All listed operating; many tasked for the search after ~16 Mar",
    arc=A["COMMERCIAL"], bg="Whitecaps, marine litter, kelp, cloud fragments.", dis="Clusters drift-consistent with a common origin near the arc.",
    exp="Re-run drift back-tracking of all published candidate objects with modern ensembles; quantify probability of origin per arc segment.",
    pc="Marine litter detection studies with WorldView.", ip="Origin region.", ineg="n/a", f=0.4, p=0.5, i=0.6, c="med", st="previously_studied",
    ref="AMSA/ATSB releases of WorldView-2 (16 Mar), Gaofen-1 (18 Mar), Pleiades (23 Mar), Thaichote (24 Mar) candidates 2014; none confirmed", no="")

add(n="Pleiades 23 March 2014 objects (DST Group reanalysis, 2017)", ph="debris",
    phy="Re-analysis identified several 'probably man-made' objects in Pleiades imagery; CSIRO drift modelling traced them back to near ~35.6S 92.8E (from memory - verify).",
    mag="Objects ~2-12 m (reported).", ins=["Pleiades 1A/1B"], op="yes", arc=A["ATSB"], bg="Marine litter", dis="n/a", exp="Independent drift back-tracking ensemble.", pc="n/a",
    ip="Candidate location.", ineg="n/a", f=0.5, p=0.3, i=0.6, c="low", st="previously_studied", ref="Geoscience Australia / DST Group imagery report and CSIRO drift report (Aug 2017)", no="")

add(n="Floating debris in SAR imagery", ph="debris", phy="Metallic/composite debris returns strong point echoes in X/C-band SAR; small items lost in sea clutter at high winds.",
    mag="RCS of 1-5 m metal panels ~0-20 dBsm vs sea clutter at 3 m pixels ~-10 to 0 dB (estimate).", ins=SAR, op="operating", arc=A["COMMERCIAL"], bg="Sea clutter, ships.",
    dis="Clusters drift-consistent.", exp="Catalog query (as H@sar_slick) for 8-31 Mar.", pc="Container-loss debris in SAR.", ip="Origin.", ineg="Weak.", f=0.3, p=0.1, i=0.7, c="med", st="untested", no="")

add(n="Sub-pixel debris in MODIS/VIIRS", ph="debris", phy="Debris raises pixel reflectance proportionally to areal fraction.",
    mag="Debris areal fraction in a 250 m pixel ~1e-3 -> reflectance change ~1e-4 vs noise ~1e-3 (estimate).", ins=POLAR_IR, op="yes", arc=A["LAADS"], bg="n/a", dis="n/a",
    exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Aerial and surface search sightings (Mar-Apr 2014)", ph="debris", phy="P-3/P-8/aircraft observers and ships searched surface areas drifted from early candidate positions.",
    mag="Search areas ~4.5 million km2 cumulatively (reported).", ins=["aircraft observers", "ship lookouts"], op="yes", arc=A["ATSB"], bg="Marine litter", dis="n/a",
    exp="Use as negative information with POD in drift-corrected Bayesian map.", pc="n/a", ip="n/a", ineg="Negative info for southern search areas.", f=0.6, p=0.5, i=0.4, c="low",
    st="previously_studied", ref="AMSA/ATSB 2014; DSTG 2016", no="Surface search areas mostly based on early (incorrect) arc models.")

add(n="Crowdsourced imagery review (Tomnod)", ph="debris", phy="Volunteers tagged objects in DigitalGlobe imagery.", mag="Millions of tags; no confirmed debris.",
    ins=["WorldView/GeoEye"], op="yes", arc=A["COMMERCIAL"], bg="false positives", dis="n/a", exp="n/a", pc="n/a", ip="n/a", ineg="n/a", f=0.2, p=0.1, i=0.4, c="med",
    st="previously_studied", ref="DigitalGlobe Tomnod campaign 2014 (media)", no="Imagery mostly early search areas (South China Sea, Malacca).")

add(n="Planet Flock-1 Dove / SkySat-1 incidental imagery", ph="debris", phy="Early Planet Doves (deployed from ISS Feb 2014, 51.6 deg inclination) and SkySat-1 imaged opportunistically at 3-5 m and ~1 m.",
    mag="Few % coverage of ocean (estimate); 3-5 m pixels detect only largest debris.", ins=VHR[-2:], op="in orbit; ocean coverage sparse", arc=A["COMMERCIAL"] + " (Planet archive; 2014 depth uncertain)",
    bg="whitecaps", dis="drift-consistent clusters", exp="Archive query 8-31 Mar along drift-corrected arc.", pc="n/a", ip="Origin.", ineg="n/a", f=0.2, p=0.03, i=0.7, c="low", st="untested", no="Unconventional.")

add(n="Debris glints in MODIS 250 m sunglint", ph="debris", phy="Flat debris surfaces may produce specular glints off-glint-axis.", mag="Sub-pixel fraction ~1e-3; specular enhancement up to 1e2 -> marginal (estimate).",
    ins=POLAR_IR[:1], op="yes", arc=A["LAADS"], bg="Wave glints", dis="Persistent bright point clusters", exp="Low priority add-on to glint-slick search.", pc="n/a", ip="Origin", ineg="n/a",
    f=0.3, p=0.01, i=0.7, c="med", st="untested", no="")

add(key="beaching", n="Beached debris (flaperon at Reunion Jul 2015; >30 items in E. Africa/Mascarenes)", ph="debris",
    phy="Floating debris drifted ~16 months to the western Indian Ocean; arrival times/locations constrain origin latitude via drift models.",
    mag="Confirmed/likely items ~20-30+ (reported).", ins=["beachcombers", "ATSB/Malaysia examinations"], op="n/a", arc=A["ATSB"], bg="Unrelated aircraft parts.",
    dis="Part numbers, stencils.", exp="Re-fit origin with modern drift ensembles including windage classes.", pc="Drifters (GDP).", ip="Origin ~ 30-38S along arc (published ranges).", ineg="n/a",
    f=0.7, p=1.0, i=0.5, c="low", st="previously_studied", ref="ATSB debris reports 2015-2017; CSIRO (Griffin et al.) drift reports 2016-2017; Trinanes et al. (2016) NOAA drifter analysis", no="")

add(n="Reverse drift modelling of debris (multiple groups)", ph="debris", phy="Ensembles of virtual drifters with windage advected backward/forward with ocean reanalysis currents.",
    mag="Origin probability distributions ~ hundreds of km wide.", ins=["HYCOM/BRAN/OSCAR currents", "drifters"], op="n/a", arc=A["UNKNOWN"], bg="Model error", dis="n/a",
    exp="Reproduce with BRAN2020/GLORYS + leeway classes.", pc="GDP drifters released in 2014.", ip="Origin", ineg="n/a", f=0.6, p=1.0, i=0.5, c="med", st="previously_studied",
    ref="CSIRO (Griffin, Oke) 2016-2017; GEOMAR (Durgadoo et al. 2016/2021); Pattiaratchi & Wijeratne (2016, UWA); Trinanes et al. (2016)", no="")

add(n="Flaperon leeway from replica drift trials", ph="debris", phy="Real and replica flaperons drift at specific downwind/crosswind leeway that depends on floating attitude.",
    mag="Leeway several % of wind speed with ~20 deg left-of-wind bias (reported by CSIRO).", ins=["replica drift trials (CSIRO 2016-17)"], op="n/a", arc=A["ATSB"], bg="n/a",
    dis="n/a", exp="Incorporate.", pc="n/a", ip="Origin refinement ~35S (CSIRO).", ineg="n/a", f=0.6, p=1.0, i=0.4, c="low", st="previously_studied", ref="CSIRO drift reports 2017", no="")

add(n="Absence of debris on Western Australian beaches", ph="debris", phy="Drift models predict some debris reaching WA for origins north of ~30S within ~1-2 years; none found despite public awareness.",
    mag="Probability-of-detection on WA beaches uncertain.", ins=["beachcombers"], op="n/a", arc=A["ATSB"], bg="n/a", dis="n/a", exp="Quantify POD.", pc="n/a",
    ip="n/a", ineg="Disfavors northern origins.", f=0.6, p=1.0, i=0.3, c="low", st="previously_studied", ref="CSIRO 2016-2017", no="")

add(n="Lepas barnacle shell geochemistry (temperature history)", ph="debris", phy="Oxygen isotopes/Mg-Ca in barnacle shell growth increments record water temperature along the drift path; matching with SST along candidate drift trajectories constrains origin.",
    mag="Temperature resolution ~0.5-1 C (estimate).", ins=["flaperon barnacles (lab)"], op="n/a", arc=A["UNKNOWN"], bg="Vital effects", dis="n/a",
    exp="Reproduce with modern drift ensembles; analyse additional specimens.", pc="Barnacles from known-drift objects.", ip="Origin latitude.", ineg="n/a", f=0.3, p=1.0, i=0.5, c="med",
    st="previously_studied", ref="Al-Qattan, Herbert et al. (2023) AGU Advances barnacle-geochemistry study (verify citation)", no="")

add(n="Barnacle species and size (Lepas anatifera vs L. australis) as temperature/age clock", ph="debris", phy="Species temperature preferences and growth rates indicate water masses and colonisation time.",
    mag="Size ~ weeks-months of growth.", ins=["debris biota"], op="n/a", arc=A["ATSB"], bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Warm-water drift history", ineg="n/a",
    f=0.5, p=1.0, i=0.3, c="low", st="previously_studied", ref="ATSB debris reports (biofouling examinations, P. De Deckker)", no="")

add(n="Biofilm eDNA / metabarcoding of archived debris", ph="debris",
    phy="Residual biofilms and fouling remnants on archived debris contain DNA of planktonic and fouling taxa with known biogeographic ranges; community composition fingerprints water masses traversed.",
    mag="Detectable DNA persists in dried residues for years (estimate; degradation dependent).", ins=["archived debris (ATSB/Malaysia)"], op="n/a", arc=A["UNKNOWN"],
    bg="Contamination after beaching.", dis="Taxa endemic to subtropical vs subantarctic waters.", exp="Swab archived items; metabarcoding (18S/COI); compare to OBIS ranges.",
    pc="Debris of known drift paths (e.g., tsunami debris).", ip="Origin-latitude constraint independent of drift models.", ineg="Weak.", f=0.15, p=0.4, i=0.4, c="med", st="untested", no="Novel.")

add(n="UV photodegradation/bleaching asymmetry of debris", ph="debris", phy="Floating orientation (which face up) and duration of sun exposure leave measurable paint/resin degradation differences; constrains time afloat vs time beached.",
    mag="Paint chalking measurable after weeks-months of UV (estimate).", ins=["archived debris"], op="n/a", arc=A["UNKNOWN"], bg="Beach exposure.", dis="Upper/lower face contrast.",
    exp="Spectro-colorimetry & FTIR of both faces.", pc="Debris of known drift duration.", ip="Leeway attitude (feeds drift models).", ineg="n/a", f=0.2, p=0.6, i=0.2, c="med", st="untested", no="Novel.")

add(n="Sediment, foraminifera and sand trapped in honeycomb cavities", ph="debris", phy="Grains/microfossils lodged in debris reflect beaching location history and possible earlier strandings.",
    mag="n/a", ins=["archived debris"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="Micropalaeontological analysis.", pc="n/a", ip="Intermediate strandings.", ineg="n/a",
    f=0.2, p=0.4, i=0.15, c="med", st="untested", no="")

add(n="Floating mangosteen cargo (~4.5 t per manifest reports)", ph="debris", phy="Fruit with buoyant rind and cartons could float briefly; decay within ~1-3 weeks.",
    mag="Thousands of fruits; visible only at close range (cm-size).", ins=["ship/aircraft observers"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a",
    ip="n/a", ineg="n/a", f=0.2, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Too small for imagery; decay before beaching.")

add(n="Personal effects and cabin interior items beached", ph="debris", phy="Bags, seat parts, interior panels drift with higher windage than flaperon.",
    mag="Several interior items reported (some found by private searchers).", ins=["beachcombers"], op="n/a", arc=A["ATSB"], bg="Unrelated litter", dis="n/a", exp="Windage-class drift fits.",
    pc="n/a", ip="Origin", ineg="n/a", f=0.5, p=0.8, i=0.3, c="low", st="previously_studied", ref="ATSB/Malaysian debris examination reports 2016-2018", no="")

add(n="Remote-island beaches (Amsterdam/St Paul, Kerguelen, Crozet, Rodrigues, Cocos)", ph="debris", phy="Drift models predict some debris strands on remote islands seldom searched.",
    mag="Strand probability per island ~0.1-5% of items (estimate from model ensembles).", ins=["island staff (TAAF bases)"], op="n/a", arc=A["UNKNOWN"], bg="Marine litter", dis="Part numbers",
    exp="Compute stranding probabilities per origin; ask TAAF staff for beach-litter logs 2014-2018.", pc="n/a", ip="Origin discrimination (islands are sensitive to origin latitude).", ineg="Weak.",
    f=0.2, p=0.2, i=0.4, c="med", st="untested", no="")

add(sup=True, key="argo_drift", n="Argo float surface drift as drift-model positive control", ph="debris", phy="Argo floats drift at the surface for hours during each 10-day cycle; their surface displacements validate surface-current products used in drift modelling.",
    mag="~50-100 active floats within 1000 km of the arc in Mar 2014 (estimate).", ins=["Argo floats"], op="Argo operating", arc=A["IMOS_ARGO"], bg="n/a", dis="n/a",
    exp="Extract surface displacements Mar 2014-Dec 2015 in the region; score current products.", pc="n/a", ip="Improves drift origin estimates.", ineg="n/a",
    f=0.9, p=1.0, i=0.15, c="low", st="untested", no="Supporting dataset; reachable.")

add(sup=True, n="Global Drifter Program drifters as drift analogues", ph="debris", phy="SVP drifters trace surface currents from arc latitudes to Africa.",
    mag="Transit times ~1-2 years (published).", ins=["GDP drifters"], op="yes", arc="NOAA AOML (not on allowed hosts)", bg="n/a", dis="n/a", exp="n/a", pc="n/a", ip="Origin", ineg="n/a",
    f=0.4, p=1.0, i=0.3, c="low", st="previously_studied", ref="Trinanes et al. (2016) GRL", no="")

add(n="Debris snagged by longline/purse-seine fishing gear", ph="debris", phy="Fishing gear can entangle floating debris; tuna/albacore longliners work 25-40S in the Indian Ocean.",
    mag="Low encounter rates (estimate).", ins=["fisher reports", "observer programmes (IOTC)"], op="n/a", arc=A["UNKNOWN"], bg="Marine litter", dis="Part numbers",
    exp="Inquiry via IOTC observer programmes.", pc="n/a", ip="Location+date", ineg="n/a", f=0.1, p=0.05, i=0.5, c="med", st="untested", no="")

add(n="Fishing vessel positions (VMS/AIS) as unreported witnesses", ph="debris", phy="Vessels near the arc on 8-20 Mar could have encountered debris or slick.",
    mag="n/a", ins=["VMS (flag states)", "satellite AIS (exactEarth/ORBCOMM)"], op="yes", arc=A["COMMERCIAL"], bg="n/a", dis="n/a", exp="Identify vessels within 100 km of arc; interview/logbooks.",
    pc="n/a", ip="Sightings.", ineg="n/a", f=0.1, p=0.05, i=0.6, c="high", st="untested", no="")

add(n="Seabird aggregations over floating debris (FAD effect)", ph="debris", phy="Floating objects aggregate fish and attract seabirds within days.", mag="Bird flocks of tens-hundreds; visible from vessels at km range.",
    ins=["vessel observers", "bird radar on fishing vessels"], op="n/a", arc=A["UNKNOWN"], bg="Natural FADs (logs, kelp).", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a",
    f=0.1, p=0.05, i=0.5, c="high", st="untested", no="")

add(n="Drifting FAD echosounder buoys detecting debris", ph="debris", phy="Satellite-linked echosounder buoys report fish biomass beneath their own FADs only.",
    mag="Not co-located with debris; tuna purse-seine fleets operate mostly 0-20S, W Indian Ocean.", ins=["Satlink/Marine Instruments/Zunibal buoys"], op="yes", arc=A["COMMERCIAL"], bg="n/a",
    dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.2, p=0.0, i=0.3, c="med", st="ruled_out_quantitatively", no="")

add(n="Debris accumulation in Indian Ocean subtropical garbage patch", ph="debris", phy="Long-lived floating debris converges in the subtropical gyre accumulation zone.",
    mag="Items remain >1-2 years; surveys of the patch are rare.", ins=["research cruise litter surveys"], op="post-2014", arc=A["UNKNOWN"], bg="Massive plastic background.", dis="Part numbers",
    exp="None practical.", pc="n/a", ip="n/a", ineg="n/a", f=0.05, p=0.1, i=0.2, c="high", st="untested", no="")

# ------------------------------------------------------------------ chemistry
add(n="Dissolved hydrocarbons from residual fuel/oil", ph="sinking", phy="Water-soluble aromatics dissolve and dilute.", mag="300 L diluted into 1 km2 x 50 m -> ~6 ppb (estimate), dispersing to sub-ppt in days.",
    ins=["Argo/BGC floats (no hydrocarbon sensors)"], op="n/a", arc=A["IMOS_ARGO"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.8, c="low", st="ruled_out_quantitatively", no="")

add(n="Lithium/cobalt/nickel release from batteries", ph="seabed", phy="Battery metals leach slowly.", mag="221 kg cells -> <20 kg Li+Co+Ni (estimate); vs ocean Li 0.18 mg/L background -> undetectable.",
    ins=["none"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Halon 1301 / fire-suppressant release to atmosphere", ph="impact", phy="Ruptured fire-suppression bottles release CF3Br measured by AGAGE/NOAA networks.",
    mag="<=200 kg -> +7.5e-6 ppt global (calc) vs ~3.3 ppt background.", ins=["AGAGE Cape Grim", "NOAA flasks"], op="yes", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.",
    pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Atmospheric kerosene VOC / CO2 from fuel burn", ph="cruise", phy="Exhaust CO2 and unburnt hydrocarbons along track.", mag="~20 t CO2/h spread over a 1 km x 1 km x 800 km/h plume -> ~0.01 ppm (estimate) vs OCO-2 (Jul 2014; not operating) / GOSAT ~1 ppm precision.",
    ins=["GOSAT"], op="GOSAT yes (sparse soundings, day only)", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")

add(n="Tritium (self-luminous exit signs, if fitted)", ph="seabed", phy="Some aircraft carry tritium exit signs (~10-25 Ci each); tritium dissolves as HTO.",
    mag="Total <~500 Ci (estimate, fitting uncertain) diluted into 1 km3 -> ~1e-2 TU-equivalent above ~0.1-0.5 TU background (estimate) - undetectable beyond near field.",
    ins=["none"], op="n/a", arc=A["UNKNOWN"], bg="Bomb tritium", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.3, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="Whether 9M-MRO carried tritium signs is unknown to me.")

add(n="Radioactive components (depleted-uranium counterweights)", ph="seabed", phy="Some older wide-bodies (747/DC-10) used DU counterweights; 777 uses tungsten (to my knowledge).", mag="None expected.",
    ins=["none"], op="n/a", arc=A["UNKNOWN"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.3, c="low", st="ruled_out_quantitatively", no="")

add(n="Organic cargo/remains nutrient pulse triggering plankton growth", ph="seabed", phy="Nutrient release from 4.5 t fruit and other organics.", mag="~50 kg N (estimate) vs mesoscale nitrate inventories ~1e6+ kg: negligible.",
    ins=["MODIS ocean colour"], op="yes", arc=A["IMOS_SRS"], bg="n/a", dis="n/a", exp="None.", pc="n/a", ip="n/a", ineg="n/a", f=0.5, p=0.0, i=0.5, c="low", st="ruled_out_quantitatively", no="")
