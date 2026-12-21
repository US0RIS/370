"""Shared constants for the hypothesis catalog builder (archive notes, instrument groups)."""

# Archive access notes. "REACHABLE" = verified listing from this workspace on 2026-12-21.
A = dict(
    IMOS_PA="s3://imos-data/IMOS/ANMN/Acoustic/ (https://imos-data.s3-ap-southeast-2.amazonaws.com) - REACHABLE; verified raw .DAT files for "
            "Perth Canyon deployment 3376 (31.84S 115.01E, 390 m, 6 kHz, 2013-11-28..2014-11-04) and Kimberley deployment 3250 "
            "(15.48S 121.25E, 2013-10-01..2014-06-02) exist for 2014-03-07/08/09 (289 objects/day)",
    IMOS_SRS="s3://imos-data/IMOS/SRS/ (SST L3 from AVHRR/HRPT, ocean colour gridded MODIS-Aqua/SNPP) - REACHABLE (listing verified)",
    IMOS_ARGO="s3://imos-data/IMOS/Argo/ and s3://argo-gdac-sandbox (amazonaws.com) - REACHABLE (listing verified)",
    CTBTO="CTBTO IDC via vDEC (restricted, application required); not reachable",
    LAADS="NASA LAADS DAAC / Earthdata (ladsweb.modaps.eosdis.nasa.gov) - BLOCKED from this workspace",
    CLASS="NOAA CLASS (avl.class.noaa.gov) - not on allowed hosts",
    NCEI="NOAA NCEI (ngdc/ncei.noaa.gov) - not on allowed hosts",
    EUM="EUMETSAT Data Store / Data Centre - not on allowed hosts",
    GRIDSAT="s3://noaa-cdr-gridsat-b1-pds (3-hourly, 0.07 deg geostationary IR CDR) - REACHABLE (2014 files verified)",
    PATMOSX="s3://noaa-cdr-patmosx-radiances-and-clouds-pds (AVHRR/HIRS 0.1 deg CDR) - REACHABLE (bucket verified; 2014 coverage not yet checked)",
    ERA5="s3://nsf-ncar-era5 (amazonaws.com) and gs://gcp-public-data-arco-era5 (googleapis.com) - REACHABLE (listing verified)",
    WOD="s3://noaa-wod-pds (World Ocean Database, XBT/CTD/Argo profiles) - REACHABLE (listing verified)",
    LANDSAT="gs://gcp-public-data-landsat (index.csv.gz + scenes) - REACHABLE (listing verified)",
    COMMERCIAL="commercial archive (Maxar/Airbus/MDA/e-GEOS/ISRO/CRESDA); purchase or agency request; not reachable",
    MIL="military/government; not public",
    INMARSAT_LOCAL="local: data/raw/inmarsat_*_BigDataMalaysia.csv and data/raw/flight.370.data.logs.pdf (redacted public logs; BTO/BFO only)",
    ATSB="ATSB / Malaysian SIR public reports (atsb.gov.au, mot.gov.my) - not on allowed hosts; mirrors may exist on github.com",
    UNKNOWN="unknown",
    IRIS="IRIS DMC / FDSN (blocked); GEOSCOPE/GEOFON/AusPass FDSN not on allowed hosts",
    PODAAC="NASA PO.DAAC / AVISO / RADS (Earthdata; not on allowed hosts)",
)

POLAR_IR = ["MODIS Terra/Aqua (1 km TIR, 31/32 split window)", "AVHRR/3 NOAA-15/18/19, MetOp-A/B (1.1 km; NOAA-16 possibly still active, verify)",
            "Suomi NPP VIIRS M15/M16 (750 m), I5 (375 m)"]
GEO_IOR = ["Meteosat-7 IODC 57.5E (VIS/WV/IR only, no split window, 30 min)", "INSAT-3D 82E (4 km TIR1/TIR2 split window + 3.9 um MIR, launched Jul 2013)",
           "Kalpana-1 74E (VIS/WV/TIR)", "FY-2D 86.5E / FY-2E ~105E / FY-2F 112E (VISSR split window, 5 km; slot assignments verify)",
           "MTSAT-2 145E (split window 4 km; very oblique west of ~100E)", "Elektro-L N1 76E (degraded, verify)"]
SAR = ["RADARSAT-2 (C)", "TerraSAR-X / TanDEM-X (X)", "COSMO-SkyMed 1-4 (X)", "RISAT-1 (C)", "KOMPSAT-5 (X; launched Aug 2013, operational status Mar 2014 uncertain)",
       "NOT: Sentinel-1A (launched 3 Apr 2014), ALOS-2 (May 2014), Envisat (dead 2012)"]
VHR = ["WorldView-1/2", "GeoEye-1", "QuickBird-2 (to Jan 2015)", "Pleiades 1A/1B", "SPOT-5/6 (SPOT-7 only from Jun 2014)", "Gaofen-1",
       "KOMPSAT-2/3", "Thaichote", "Landsat-7 ETM+ (SLC-off) / Landsat-8 OLI/TIRS", "SkySat-1 (Nov 2013)", "Planet Flock-1 Doves (deployed from ISS Feb 2014, sparse)"]
HYDRO = ["IMS HA01 Cape Leeuwin (WA)", "IMS HA08 Diego Garcia (north & south triplets)", "IMOS passive acoustic loggers Perth Canyon (PAPCA 3376) and Kimberley (PAKIM 3250)",
         "OHASISBIO autonomous hydrophones, southern Indian Ocean (Univ. Brest; 2014 deployment geometry to verify)",
         "NOT: IMS HA04 Crozet (believed not certified/operational until ~2016-17; verify)"]
INFRA = ["IMS IS06 Cocos Islands", "IMS IS07 Warramunga", "IMS IS52 Diego Garcia", "IMS IS04 Shannon WA (verify)", "IMS IS05 Hobart", "IMS IS23 Kerguelen"]
SEIS = ["IMS/GSN seismic: COCO (Cocos), DGAR (Diego Garcia), NWAO (Narrogin WA), XMIS (Christmas I.) (codes from memory - verify)", "Indonesian BMKG/GEOFON stations in Sumatra/Aceh"]
ALT = ["Jason-2 (Ku/C)", "SARAL/AltiKa (Ka, launched Feb 2013)", "CryoSat-2 (SIRAL Ku, LRM/SAR)", "HY-2A altimeter", "NOT: Jason-1 (ended Jul 2013), Envisat"]
SCAT = ["ASCAT MetOp-A/B", "HY-2A scatterometer", "NOT: OSCAT (failed 20 Feb 2014), RapidScat (Sep 2014), QuikSCAT (non-spinning since 2009)"]
PMW = ["AMSR2 (GCOM-W1)", "GPM GMI (core launched 27 Feb 2014; early checkout in March - verify data availability)", "TRMM TMI/PR (to ~36S)",
       "WindSat (Coriolis)", "SSMIS F16/F17/F18 (F19 launched 3 Apr 2014)", "ATMS (SNPP)", "AMSU/MHS (NOAA/MetOp)", "SMOS (L-band)", "Aquarius (L-band)"]
NIGHT_VIS = ["Suomi NPP VIIRS Day/Night Band (742 m, ~01:30 LT descending)", "DMSP F15/F16/F17/F18 OLS (2.7 km smooth; F19 launched 3 Apr 2014)"]
