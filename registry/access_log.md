# Data-access probe log (2026-12-21, data-acquisition agent)

Network: allowlist proxy. "blocked" = proxy `connect_rejected` (HTTP 403 from proxy, curl code 000).
Do not re-probe blocked hosts; ask the user to allowlist them instead.

## Hosts: reachable

| Host / endpoint | Result | Notes |
|---|---|---|
| github.com (git clone, anonymous) | OK | `GIT_LFS_SKIP_SMUDGE=1 git clone --depth 1 [--filter=blob:none --no-checkout]` works for any public repo |
| raw.githubusercontent.com | OK | used for all file downloads (URL-encode spaces) |
| api.github.com `/search/code`, `/search/repositories` | OK | works even though GH_TOKEN is invalid |
| api.github.com `/repos/{owner}/{repo}/...` | 403 | "GitHub access to this repository is not enabled for this session" - use git clone / raw instead |
| huggingface.co `/api/datasets?search=`, `/api/datasets/{id}/tree/main` | OK | |
| huggingface.co gated dataset `juliensimon/space-track-tle-history` | 403-like | "Access ... restricted. You must have access to it and be authenticated" (needs HF token) |
| arxiv.org `/abs/`, `/pdf/` | OK | `/pdf/1702.02432` 200, 1.98 MB |
| doi.org | 302 | redirects to publisher (cambridge.org blocked) |
| pypi.org | OK | installed obspy, pyarrow |
| *.s3.amazonaws.com (public buckets) | OK | see bucket table |
| storage.googleapis.com (public GCS) | OK | JSON API `storage/v1/b/{bucket}/o?prefix=` works |

## Hosts: blocked (proxy connect_rejected)

space-track.org, celestrak.org, ladsweb.modaps.eosdis.nasa.gov, urs.earthdata.nasa.gov, gibs.earthdata.nasa.gov,
www.atsb.gov.au, mh370.gov.my, www.mot.gov.my, zenodo.org, ds.iris.edu, service.iris.edu, geofon.gfz-potsdam.de,
www.orfeus-eu.org, ws.ipgp.fr, earthquake.usgs.gov, www.ncei.noaa.gov, www.ncdc.noaa.gov, www.ngdc.noaa.gov,
www.star.nesdis.noaa.gov (RADS altimetry), www.avl.class.noaa.gov, coastwatch.pfeg.noaa.gov, coastwatch.noaa.gov,
upwell.pfeg.noaa.gov, erddap.aoml.noaa.gov, archive.org, www.dropbox.com, drive.google.com, export.arxiv.org,
www.cambridge.org, link.springer.com, data.marine.copernicus.eu, www.aviso.altimetry.fr, ncss.hycom.org, tds.hycom.org,
thredds.nci.org.au (BRAN2020), opensky-network.org, registry.opendata.aws, cmst.curtin.edu.au, marine.ga.gov.au,
ecat.ga.gov.au, data.gov.au, www.marine.csiro.au, www.wsprnet.org, db1.wspr.live, wwlln.net, www.eumetsat.int,
data.eumetsat.int, www.jma.go.jp, www.wikipedia.org, en.wikipedia.org, www.ctbto.org, rda.ucar.edu,
data.rda.ucar.edu, thredds.rda.ucar.edu, osdf-director.osg-htc.org

## S3 buckets (https://BUCKET.s3.amazonaws.com/?list-type=2&prefix=...)

| Bucket | Result | What was verified |
|---|---|---|
| nsf-ncar-era5 | OK | prefixes e5.oper.an.pl/sfc/vinteg, fc.sfc.*, invariant (no wave stream) |
| noaa-cdr-gridsat-b1-pds | OK | data/2014/GRIDSAT-B1.2014.03.07.{00..21}.v02r01.nc (30-55 MB); HDF5 header |
| noaa-cdr-cloud-properties-isccp-pds | OK | data/isccp/{hxg,hgg,hgh,hgm}/201403/, data/isccp-basic/ |
| noaa-cdr-patmosx-radiances-and-clouds-pds | OK | 2014-03-07 files for NOAA-18/19, METOP-A/B asc+des (482-575 MB); none for NOAA-15/16, AQUA, TERRA, SNPP |
| noaa-cdr-sea-surface-temp-optimum-interpolation-pds | OK | downloaded 20140307/08 |
| noaa-cdr-sea-surface-temp-whoi-pds | OK | data/2014/SEAFLUX-OSB-CDR_*.nc |
| noaa-cdr-precip-cmorph-pds | OK | data/30min/8km/2014/03/07/ |
| noaa-cdr-precip-persiann-pds, noaa-cdr-precip-gpcp-daily-pds, noaa-cdr-outgoing-longwave-radiation-daily-pds, noaa-cdr-leaf-area-index-fapar-pds, noaa-cdr-aerosol-optical-thickness-pds | OK | top level only |
| argo-gdac-sandbox | OK | pub/geo/indian_ocean/2014/03/ daily files; downloaded 07, 08 |
| noaa-oar-hourly-gdp-pds | OK | latest/ (nc/parquet/zarr), ncei/, README |
| noaa-wod-pds | OK | 2014/wod_*_2014.nc |
| noaa-isd-pds, noaa-ghcn-pds, noaa-gsod-pds | OK | ISD 2014 Cocos 969960, Christmas 969950 |
| ausseabed-public-bathymetry | OK | L3/4421-30_mh370_2017_eCat100315, L3/Fugro_AUV_5m, L3/Fugro_DT_5m, L3/GoPhoenix_SAS_5m, L2/GA-4421_MH370Search_Equator, L2/20140006S..., 20140019S..., 20150001S...; range-read GeoTIFF header |
| ausseabed-public-warehouse-bathymetry | OK | UUID folders only, nothing MH370-named found |
| mur-sst | OK | zarr-v1/ store (2014 coverage not verified) |
| nasa-power | OK | not relevant |
| noaa-reanalyses-pds | OK | 20CRv3, analyses/, observations/ (not explored) |
| noaa-cfs-pds | OK | only 2023+ |
| noaa-nws-rtofs-pds | OK | only 2024+ |
| noaa-hrrr-bdp-pds | OK | CONUS only |
| noaa-wcsd-pds | OK | water-column sonar (not explored) |
| ecco-data | OK | unrelated personal files (not ECCO) |
| modis-pds, noaa-goes13, podaac-ops-cumulus-protected, hycom, usgs-landsat | AccessDenied | usgs-landsat is requester-pays |
| noaa-gridsat-b1-pds | 404 | |
| ga-ausseabed, noaa-isccp-pds, noaa-cdr-isccp-h-pds, noaa-cdr-isccp-pds, noaa-isccp-h-pds, hycom-gofs-3pt1, hycom-data, noaa-hycom, noaa-ghrsst-pds, noaa-ncei-ghrsst, noaa-cdr-avhrr-aot-pds, noaa-nws-wwlln, noaa-cdr-ocean-heat-fluxes-pds, ga-mh370, geoscience-australia, gebco, noaa-ncei-wod-pds, noaa-oar-wod-pds, noaa-nodc-wod-pds, noaa-gmao-merra2, nasa-merra2, noaa-ghcn-ais, noaa-cdr-ssmi-pds, noaa-cdr-hirs-pds, noaa-cdr-avhrr-surface-reflectance-pds, noaa-cdr-snow-cover-extent-pds, noaa-cdr-avhrr-polar-pathfinder-pds, noaa-oscar, oscar-currents, noaa-cdr-sea-level-pds, noaa-sla, noaa-gdp-pds, noaa-oar-gdp-pds, osn-pangeo, copernicus-marine, noaa-goes-r, noaa-coastwatch, noaa-ocean-color, nasa-gibs | NoSuchBucket | |
| (earlier, by coordinator) noaa-nesdis-snpp-pds | OK | no 2014 VIIRS |

## GCS buckets (https://storage.googleapis.com/storage/v1/b/BUCKET/o?...)

| Bucket | Result | Notes |
|---|---|---|
| gcp-public-data-landsat | OK | index.csv.gz (767 MB) streamed & filtered -> data/derived/landsat_scenes_20140306-15_mh370_regions.csv |
| gcp-public-data-arco-era5 | OK | ar/full_37-1h-0p25deg-chunk-1.zarr-v3 has 277 vars incl. waves, Stokes drift, SST; .zattrs valid 1940-2026-09 |
| earthengine-public | OK | landsat/, s1/, srtm (no MODIS) |
| pangeo-data | OK | ECCO.zarr (only 1 var dir listed), gpm_imerg/late (not explored) |
| cmip6 | OK | not relevant |
| pangeo-cmems-duacs, pangeo-ecco-eccov4r3, pangeo-ecco-llc4320 | requester-pays | needs a GCP billing project |
| pangeo-cmip6 | 403 anonymous | |
| pangeo-forge | NoSuchBucket | |

## GitHub sources mined (all via clone/raw)

- sladen/inmarsat-9m-mro: Inmarsat-3F1 TLE (sat23839.txt), ATSB Table 2/4/5/6 CSVs, radar notes, ADS-B compilation, acoustics notes.
- pktrigg/mh370: DSTG book (978-981-10-0379-0.pdf), ATSB Operational Search 2017, ATSB debris update Nov 2016, ATSB BTO factsheet, ATSB considerations factsheet, Ashton J.Nav, Holland arXiv, IORSatellitePositions.csv.
- cnbeining/MH370-Factual-Information-Reading-Instruction and huming0618/mh370-data: Factual Information 2015.
- mkmyhre/mh370-analysis-tool: ATSB 30 Jul 2015 search-areas update; PAR5 3F1 ephemeris JSON.
- gmkf7vfyfb-web/flight-mh370-revisited (22,957 files): March-2014 TLE CSVs (from gated HF Space-Track mirror), seismic miniSEED (II.DGAR, G.AIS, II.COCO, 3E net), CSIRO drift Part III, DSTG 3-Dec-2015 report.
- gmkf7vfyfb-web/MH370-Revisited: full SITA SU log parquet, 1-s 3F1 ephemeris parquet, debris_finds.csv, mh370_radar.csv (unsourced coordinates, not adopted), hydroacoustic derived tables.
- lilani-dk/mh370-contrail-test: list of the LAADS VIIRS/MODIS night granules (data not included; needs Earthdata).
- Repos searched with no new primary data: vincentclee, cfinch, BigDataMalaysia (already used), rpinho/* (many 2026 AI-generated studies), catshift (RADS URLs, blocked), grp06/mh370-atlas (IMOS wav snippets), ABE1617/atlas370.
- GitHub code search for March-2014 TLEs of SNPP/Aqua/NOAA/MetOp/DMSP/CALIPSO/CloudSat/Jason-2/SARAL/CryoSat-2/GPM/FY-3 (40 queries, 75 candidate files fetched): no element sets with epochs 2014 day 065-068 for those objects. richardklima/Space_debris_removal_model has only Oct-2015 epochs.
- GitHub code/repo search for the 2018 Safety Investigation Report PDF and ATSB June/Aug 2014 search-area reports: not found.

## HuggingFace

- juliensimon/space-track-tle-history: gated (auto) -> needs HF token. Highest-value unlock for TLEs.
- peteabiome/flight-mh370-revisited-data (0.57 GB: SITA xlsx with C/N0) and peteabiome/mh370-dissertation-spreadsheets (1.9 GB): public, listed only.
- rpinho1/open-science-mh370-physics-audits-2026, ilyass31/MH370_Malaysian_Airlines_Satellite_Data: small, secondary.
- No WSPR, AIS (SIO 2014), lightning, or seismic datasets relevant to March 2014.

## Round-2 probes (2026-12-21, unconventional-evidence agent, E11)

| Host / endpoint | Result | Notes |
|---|---|---|
| celestrak.org `gp.php?CATNR=` | OK (200) | now reachable; current elements only (no 2014 history); some CATNR queries return "No GP data found" |
| zenodo.org `/api/records?q=` | OK (200) | now reachable; searched for TLE-history datasets: none for 2014 |
| gpm1.gesdisc.eosdis.nasa.gov | blocked (connect_rejected) | GPM/TRMM L2 listings |
| arthurhou.pps.eosdis.nasa.gov | blocked (connect_rejected) | NASA PPS (TRMM/GPM orbit products) |
| www.eorc.jaxa.jp, gpm.nasa.gov (WebFetch) | DNS not allowed | JAXA DPR release notes / GPM news; DPR start date taken from web-search snippet of the JAXA DPR L1 caveats note |
| ladsweb.modaps.eosdis.nasa.gov `/archive/geoMeta/61/AQUA/2014/MYD03_2014-03-07.txt` | 303 (login redirect) | granule footprint metadata also needs an Earthdata token; `.json` directory listings work |
| storage.googleapis.com `pangeo-data/gpm_imerg/late/chunk_time` | OK | IMERG V06 Late incl. HQprecipSource and HQobservationTime, 2000-2020 (D052) |
| storage.googleapis.com `gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3` | OK | cloud liquid/ice water, cloud fraction (D053); the store is zarr v2 (`.zmetadata`), not v3 |
| raw.githubusercontent `AleksanderLidtke/ConjunctionDetection` `Covariance 3LEs/25063.txt` | OK | TRMM 3LEs, Oct 2013 only (used as orbit-shape template) |
| noaa-icoads-pds, noaa-cdr-icoads-pds (S3) | NoSuchBucket | |
| noaa-wod-pds `2014/wod_xbt_2014.nc` | OK (444 MB) | D054 |

## Round 2 — reconstruction investigator (E09/E10), 2026-12-21

| probe | result | notes |
|---|---|---|
| www.atsb.gov.au (curl, HTTP/2 and HTTP/1.1) | blocked (stream reset / empty reply); WebFetch: DNS not resolvable | already listed as blocked; one probe only. ATSB Oct-2014 *Flight Path Analysis Update* obtained instead as a text transcription (below) |
| atsb.gov.au (no www) | blocked (proxy 403) | |
| git clone --filter=blob:none gmkf7vfyfb-web/flight-mh370-revisited | OK | NOTE: `git ls-tree -l` on a blobless clone fetches every blob — use `ls-tree --name-only` |
| raw: gmkf7vfyfb-web/flight-mh370-revisited (commit ea0d1ae) | OK | **SIR 2018 main volume** (court-filing copy, 495 pp.) `ISO Sept 28 Status/inputs/papers/aero/sir.pdf`; **Appendix 1.6E Boeing performance analysis (text)** and ATSB 8-Oct-2014 update (text) in `ISO Sept 28 Status/inputs/end-of-flight/report-text/`; Ulich *9M-MRO Fuel Model* V5.6 workbook (`Archive Sep 29 loose files/downloads/MH370/9M-MRO Fuel Model V5.X.xlsm`, Boeing-derived, kept in data/cache only); MH371 ACARS xlsx (`library_full_audit/MH370/`, provenance unverified); OI 2018 CAPTION outline and Bluefin-21 geojson (`ISO Sept 28 Status/inputs/search-coverage/`) |
| git clone lilani-dk/mh370-open-search-map (commit 140d63d) | OK | OI 2018 coverage traced from Malaysian MOT weekly update maps (source PDFs on web.archive.org, not re-fetchable here), 2025-26 and 2026 AIS footprints |
| git clone rpinho/mh370-armada-residual-map-2026 | OK | no primary coverage data beyond the CAPTION KML outline; not used |
| s3 ausseabed-public-bathymetry `L3/4421-30_mh370_2017_eCat100315/bathymetry_150m_all_3857.tif` | OK | 280 MB COG; read overview ×4 for 84–106°E, 42–22°S |
| GitHub code search: "Appendix 1.6E", Trent 892 fuel tables, MH370 fuel flow | OK | leads listed above; mkmyhre/mh370-analysis-tool fuel doc cites an mh370report.com PDF of App. 1.6E (host not probed) |

## Round 3, workstream C: overlooked evidence (E17), 2026-12-21

| probe | result | notes |
|---|---|---|
| service.earthscope.org `fdsnws/station` (Indian Ocean, 2014-03-07/09, hydrophone/infrasound/barometer channels) | OK | lists IM/AU H01W1-3, IM H08N/S, IM/AU I04H*, I06H*, IM I52H*, II.COCO/II.DGAR/G.RER LDI |
| service.earthscope.org `fdsnws/dataselect` IM/AU H01W1, IM H08S1, IM/AU I04H1, I06H1, I52H1, 2014-03-08 | **HTTP 204 (no data)** | also 204 for H01W1 2005-01-01 and 2020-01-01, I06H1 2020-01-01: not openly served at all |
| service.earthscope.org dataselect IM I52H1 BDF | 204 on 2014-03-01, -03-07, -03-08, -03-09, -03-20, -03-25, -04-01; 200 on 2014-04-10, -05-01, 2015, 2016 | the IS52 open archive starts in early April 2014 |
| service.earthscope.org dataselect II.COCO LDI | 200 | 1-Hz barometer, open |
| service.iris.edu | HTTP 301 (redirect to earthscope) | use service.earthscope.org |
| service.earthscope.org `fdsnws/availability` | 404 "This service has been retired" | |
| imos-data S3 `IMOS/ANMN/Acoustic/metadata/update.*.csv` | OK | deployments active 7-8 Mar 2014: 3250 (Kimberley), 3274 and 3275 (Portland), 3315 and 3376 (Perth Canyon) |
| imos-data S3 `PAPOR/3274/2014030x/raw/` | OK | 96 files/day; 336 downloaded (E17 M1) |
| imos-data S3 `PAPOR/3275/` | **no objects** | the second Portland logger is not in the bucket |
| noaa-reanalyses-pds S3 `observations/reanalysis/conv/{convbufr,prepbufr}/2014/03/` | OK | **GDAS GTS dumps for March 2014** (sfcshp, aircft, aircar, adpsfc, adpupa, satwnd, ...): 16 files downloaded |
| github.com/NOAA-EMC/NCEPLIBS-bufr (clone, build with gfortran from apt) | OK | `debufr` decodes the dumps |
| apt (gfortran) | OK | package mirror reachable |
| zenodo.org `/api/records?q=wspr spots` | OK | no March-2014 spot archive |
| github lilani-dk/wspr-aircraft-blind-test (clone) | OK | third-party pre-registered WSPR test; contains code/results only, no 2014 spots; not used as evidence |
| data.aad.gov.au, www.seanoe.org, www.ndbc.noaa.gov, gnss.ga.gov.au, data.gnss.ga.gov.au, gage-data.earthscope.org, data.unavco.org, cddis.nasa.gov, www.movebank.org, oceandata.sci.gsfc.nasa.gov, auspass.edu.au (443 and :8080), ws.resif.fr, superdarn.ca, www.wsprnet.org, wspr.live, www.ioc-sealevelmonitoring.org, www.nsmc.org.cn, www.mosdac.gov.in, weather.is.kochi-u.ac.jp, www.bom.gov.au, www.ncei.noaa.gov, psl.noaa.gov, downloads.psl.noaa.gov, www.ngdc.noaa.gov | **blocked (proxy connect_rejected, HTTP 403)** | one probe each; do not re-probe. AAD (IWC-SORP acoustic library: Kerguelen/Casey 2014 recorders), SEANOE (OHASISBIO), NDBC (DART), GA/EarthScope GNSS (TEC), Movebank and BoM radar remain unreachable |

## Round 3 — E14 imagery-exhaustion agent (2026-12-21)

| Host / endpoint | Result | Notes |
|---|---|---|
| noaa-cdr-microwave-imager-brit-temp-csu-pds (S3) | OK | `data/FCDR/2014/CSU_SSMI_FCDR_V02R00_F15_*` — **F15 SSM/I 2014 with per-scan spacecraft lat/lon/alt = F15 ephemeris** (D140); also SSMIS F16/F17/F18, AMSR2 |
| noaa-cdr-microwave-imager-brit-temp-rss-pds (S3) | OK | RSS SSMIS FCDR V07, 2014 = F17 only under data/2014/ (D141) |
| dmspssj (S3, DMSP SSJ raw + ml-ready) | OK | only 2000-2006: no F15 2014 ephemeris |
| spdf.gsfc.nasa.gov SSJ CDFs | OK | downloaded F14 2003-03-07, F15 2004/2007-03-07, F16 2010-03-07, F18 2013-03-07 (validation ephemerides) |
| globalnightlight.s3.amazonaws.com | OK | F14 2003, F15 2004/2007/2014, F16 2010, F18 2013 orbits (samples/li/tir/vis/flag); STAC json carries only the filename time |
| thredds.nci.org.au | **OK now** (was blocked in round 1) | catalogs u39 (IMOS MODIS L1B 5-min, Aqua day 2014; VIIRS L1A only Jan 2014), qm43 (BoM GHRSST AVHRR L3U per pass, NOAA-18/19/MetOp-A 2014, D143), gc63/ra22 (Himawari only), MTSAT-1R SST only 2006-2010 |
| gesdisc-cumulus-prod-protected.s3.amazonaws.com | 403 | GPM_MERGIR (half-hourly 4 km merged geo IR, includes Meteosat-7/MTSAT) needs Earthdata login |
| eogdata.mines.edu | 200 (front page) | EOG data downloads need a free account (not created) |
| weather.is.kochi-u.ac.jp, www.cr.chiba-u.jp, sc-web.nict.go.jp, satellite.nsmc.org.cn, www.mosdac.gov.in, data.remss.com, dataspace.copernicus.eu, www.sat.dundee.ac.uk, www.ncei.noaa.gov | blocked (proxy connect_rejected) | MTSAT-2 hourly archives (Kochi, Chiba CEReS), FY-2 (NSMC), Kalpana/INSAT-3D (MOSDAC), RSS SSM/I, Copernicus, Dundee HRPT, NCEI |
| github.com awslabs/open-data-registry (clone) | OK | used to enumerate NODD buckets (dmspssj, CSU/RSS FCDRs, GMGSI) |

## Round 3, workstream G: non-IMOS hydroacoustics (E20), 2026-12-21

| probe | result | notes |
|---|---|---|
| www.seanoe.org (front, `/api/criteria-list`, `/api/full-search-response`, `/api/find-by-id/<id>`) | **OK now** (was blocked in E17) | search body: `{"criteriaList":[{"field":"fullText","values":[{"name":Q,"code":Q}],"types":["QUERY_STRING"]}],"pagination":{"page":1,"size":100,"isPaginated":true},"languageEnum":"en","defaultCriteriaValues":{}}`. Searched OHASISBIO, hydroacoustic, hydrophone(s), T-wave/T-phase, Royer, Leroy, Samaran, Bazin, Kerguelen, MH370, ...: **no OHASISBIO raw waveform dataset**; only derived 46124, 51007, catalogues 101039 (2016-18), 100655/107572 (Mayotte), 115632 (2024), 118701 (IMS 2020-23) |
| seanoe 10.17882/46124, 51007, 101039 files | OK | downloaded to data/cache/seanoe/ (D146-D148) |
| data.aad.gov.au `/metadata/api/records?full_text=...` (needs `Accept: application/json`), `/metadata/api/records/<id>?format=json` | **OK now** (was blocked in E17) | AAS_4102_longTermAcousticRecordings (doi:10.26179/fhsv-ft93), AcousticTrends_BlueFinLibrary, ASAC_2683_PAR_* |
| data.aad.gov.au `/eds/api/dataset/<eds_id>`, `/eds/api/dataset/<uuid>/objects?recursive=true` | OK | full file listings of Kerguelen2014 (4502) and Casey2014 (4501), BlueFinLibrary (5091) |
| data.aad.gov.au `/eds/api/dataset/<id>/download` | **needs e-mail submission** (`showEmailForm: true`; POST with email_address returns pre-signed link) | not done (no requests / personal data submitted) |
| public.services.aad.gov.au (AAD S3 front end) | **blocked (proxy connect_rejected 403)** | |
| aadc-datasets.s3.amazonaws.com | 403 AccessDenied (private bucket) | |
| s3.amazonaws.com/elevation-tiles-prod (terrarium z5) | OK | 81 tiles, coarse bathymetry (D151) |
| api.datacite.org, campagnes.flotteoceanographique.fr (doi.org targets of OHA-SIS-BIO cruise/observatory DOIs), journals.plos.org, www.nature.com | **blocked (proxy connect_rejected 403)** | one probe each; do not re-probe |

## Round 3, workstream F: extended seismic search (E19), 2026-12-21

| probe | result | notes |
|---|---|---|
| service.earthscope.org `fdsnws/station` (80 S-12 N, 30-160 E, BHZ/HHZ/SHZ, 7-9 Mar 2014, level=channel) | OK | 603 channels; `experiments/E19_seismic_extended/stations_query.txt` |
| service.earthscope.org `fdsnws/dataselect` 24 stations x 3 days + control windows | OK (HTTP 200) | II.COCO.10, AU.XMIS, G.AIS, G.PAF, G.CRZF.10, G.RODM, AU.GIRL, AU.MTKN, AU.CARL, S1.AUMAZ, AU.MUN, S1.AUBUS, AU.RKGY, S1.AUALB, GE.UGM, II.KAPI, II.DGAR, G.RER, AU.MAW, IU.CASY, II.PALK.10, II.MSEY, IN.MNC, IU.NWAO (D152); per-request log in `E19/download_log*.csv` |
| service.earthscope.org `fdsnws/dataselect` G.ROCAM, G.DRV, MR.MRIV, PS.KSI, S1.AUCAR (Mar 2014), G.CRZF loc 00, II.PALK loc 00 (8 Mar), GE.CISI/SMRI/JAGI/MNAI/MMRI/SOEI/LHMI/GSI/KAAM/HMDM | **HTTP 204 (no data)** | metadata/responses are listed, waveforms are not held; GE data live at GEOFON, G at IPGP/RESIF |
| service.earthscope.org `fdsnws/event/1/query` | HTTP 404 | retired |
| geofon.gfz-potsdam.de, earthquake.usgs.gov, www.isc.ac.uk, www.seismicportal.eu | **blocked (proxy connect_rejected, HTTP 403)** | one probe each; ws.resif.fr, ws.ipgp.fr, auspass.edu.au already listed as blocked, not re-probed |
| raw.githubusercontent.com `kasra-hosseini/obspyDMT/.../gcmt_catalog/NEW_MONTHLY/{feb14,mar14,apr14}.ndk` | OK | GCMT catalog mirror used for positive controls (D153) |
| naturalearth.s3.amazonaws.com `50m_physical/ne_50m_land.zip` (cartopy) | OK | land mask for path screening |
| imos-data S3 `PAPCA/3376/{20140220,0223,0315,0316,0325,0410,0428}/raw/` | OK | 7 files at control-event T times (D154) |
