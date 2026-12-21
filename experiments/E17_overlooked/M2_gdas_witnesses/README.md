# E17 M2: the original GTS report stream of 7–8 March 2014 (GDAS BUFR dumps): ship witnesses and known-position airliners

**Status:** the witness screen is **negative**. Its by-product, a table of **known-position airliners during the satellite
windows**, is an **established new resource**: positive controls for the VIIRS/MODIS/DMSP aircraft-detectability work (backlog
B6/B11/B12, workstream 2, and the NOAA F16/F17 pipeline). This analysis is descriptive, not blind. It was run before E17/FREEZE.md.

## Data (registry D056)
NCEP's operational dumps of everything received over the GTS, re-hosted at
`s3://noaa-reanalyses-pds/observations/reanalysis/conv/convbufr/{sfcshp,aircft,aircar,adpsfc}/2014/03/`. Sixteen files were used,
7 Mar 12z to 8 Mar 06z, covering 7 Mar 09Z to 8 Mar 09Z; hashes are in `data/cache/gdas/SHA256SUMS`. They were decoded with NCEPLIBS-bufr `debufr`
(built from github NOAA-EMC/NCEPLIBS-bufr @ a48a6fb with gfortran from apt) by `decode.py`, which writes one CSV row per subset.
These are primary 2014 observations. The repository had not used them before: E11 had only WOD XBT casts for ships, and ICOADS is not on a reachable bucket.

## Witness screen (`proximity.py` → `proximity.json`, `witness_candidates_*.csv`)
The aircraft position comes from the E02 mixture posterior (LNAV .56 / CTT .39 / CTH .05, 2,000 paths), interpolated at each report time.
From 18:22:12 to 19:41 the route is approximated by a straight line from the last radar fix (6.58 N 96.34 E) to each path's 19:41 point.
Region: 50 S – 20 N, 55 – 125 E. Reports between 18:22 and 00:19: 69 ship, 634 AMDAR, 304 ACARS, 14 other aircraft, 3 AIREP/PIREP and 1,179 drifting buoy.
* **Ships:** none came within 100 km of any posterior position at the report time. The closest ship SYNOP was 198 km away (20:00, 2.9 N 91.9 E;
  median over paths 594 km). No ship report between 21:00 and 03:00 lies within 1,222 km of any posterior 00:19 end point.
  Together with E11 (XBT), the GTS ship stream contains **no unwitting witness**. Caveat: VOS report only every 3–6 h, and fishing vessels
  and most merchant ships do not report at all. This is therefore not evidence that no ship was there.
* **Aircraft:** 2.6 % of posterior paths pass within 100 km of a simultaneous AMDAR report. All of these involve **AFZA02** (a South African AMDAR
  airliner, FL360, Hong Kong → Johannesburg-type track), which crossed 6.8 N 96.1 E at 19:26 and 5.3 N 93.7 E at 19:47.
  It flew the same corridor as MH370's 18:22–19:41 segment, about one hour behind. No sighting report from any crew is known, so this
  gives no constraint. It does identify which crews could, in principle, have been asked (speculation, not evidence).
* **Drifting buoys:** 14 % of paths pass within 100 km of a buoy report. Buoys are not witnesses; they are listed only for completeness.

## Known-position airliners for detectability tests (`known_aircraft.py` → `known_aircraft_tracks.csv`, `sat_window_flights.csv`)
There are 153 AMDAR/ACARS/AIREP flight IDs in the region (8,091 reports). The flights airborne during the windows that imaged the MH370 corridor (E11),
with a report within 5 minutes of the window centre, are:

| window | flight (programme ID) | position at window centre | FL / notes |
|---|---|---|---|
| VIIRS 18:49–19:10 | AFZA02 | 9.0 N 98.8 E (Andaman Sea, inside the MH370 corridor region) | FL360, T −47 °C |
| VIIRS | LH779 (E-AMDAR, Lufthansa SIN–FRA) | 15.0 N 89.0 E (Bay of Bengal) | cruise (altitude field missing) |
| VIIRS | SG0017, SG0013, AU1053 | 8.8 N 110.6 E; 2.7 N 106.5 E; 9.0 S 124.6 E | FL350; 4 km; 6 km |
| MODIS 19:01–19:08 | AFZA02 | 8.5 N 98.4 E | FL360 |
| MODIS | AFZA03 (Perth → Johannesburg-type) | 35.0 S 93.5 E (southern Indian Ocean, near the posterior latitudes) | FL345 |
| DMSP 22:22–22:27 | **AU0033** | **44.8 S 94.2 E** (southern Indian Ocean) | FL350 |
| DMSP | AFZA03, AFZA02, AFZA07, AFZA60, AU0165, AU0173, EU0970 | 33.6 S 62.7 E; 5.9 S 75.7 E; 4.2 N 73.6 E; 10.7 N 66.5 E; 26.3 S 116.2 E; 33.0 S 120.8 E; 21.2 N 68.0 E | FL300–390 |

Each of these comes with measured static temperature and wind at flight level. That allows a Schmidt–Appleman check with *observed* T
(humidity is not reported). Uses:
1. **B6/B11 (VIIRS DNB / I5, MODIS):** AFZA02 is in the 18:54 SNPP granule area and the Aqua 19:05 area within minutes. It is a known airliner at
   cruise altitude, which is the positive control the VIIRS-pixel claim lacks. Whether its pixel is inside the swath must be checked with E12's tools once
   LAADS access exists.
2. **F16/F17 OLS pipeline (workstream 6):** AU0033 (44.8 S 94.2 E) and AFZA03, plus the Indian-Ocean ZA/AU flights, are airliners with known
   positions inside or near the 22:22–22:27 DMSP passes. They are the empirical detection and false-negative controls to run first when NOAA supplies
   the files. Pre-register them before the MH370 corridor pixels are examined.
3. **E05/E09 winds:** AFZA02 measured winds at FL360 along 6.8 N 96 E → 4 N 92 E at 19:26–20:01, the same corridor and hour as MH370's
   pre-19:41 segment. AFZA03 and AU0033 did the same at 35 S and 45 S. These are ERA5 checks, but not independent ones, since ERA5 assimilated these reports.
4. **LH779** flew over 5.4 N 100.1 E (17:13), 6.6 N 98.6 E (17:27) and 8.0 N 97.3 E (17:41), about 25–35 min ahead of MH370 on nearly the
   same Penang–VAMPI–MEKAR corridor. At 18:22 it was about 600 km from the last radar fix, so it cannot be the aircraft in that radar return.
   This is noted only because the identity of radar tracks is sometimes questioned.

9M-MRO itself does not appear in the AMDAR/ACARS stream. No report matches the 16:42–17:21 KUL–IGARI track.

## Observed upper-air humidity (`radiosondes.py` → `radiosondes_uppertrop.json`)
TEMP significant levels from the same dumps (adpupa, 7 Mar 12Z and 8 Mar 00Z). RHi is computed from the WMO dew point (over water, Murphy–Koop).
The Schmidt–Appleman threshold uses η = 0.32.
| station | time | RHi at 300–190 hPa | T at ~235–200 hPa vs SAC threshold |
|---|---|---|---|
| Cocos 96996 (12 S, ~400 km from the posterior track at ~21:15) | 8 Mar 00Z | **9–21 %** | −43.5 vs −42.1 °C (235 hPa, marginal formation); −52.9 vs −43.8 (200 hPa) |
| Learmonth 94302 | 7 Mar 12Z / 8 Mar 00Z | 8–17 % | forms above ~250 hPa |
| Perth 94610 | 7 Mar 12Z | **99–115 %** (300–191 hPa, ice-supersaturated) | forms |
| Perth 94610 | 8 Mar 00Z | 39–92 % | forms |

This observationally confirms the ERA5-based E03/E11 picture. The tropical and subtropical part of the route had a very dry upper troposphere, so no
persistent contrail was possible there and only short-lived ones could form, and only at FL ≥ ~350–380. Ice supersaturation existed only far south (Perth, ~32 S).
RS92-era sondes are dry-biased at < −40 °C by perhaps 10–20 % RH. That cannot lift 9–21 % to 100 %.

## Limitations
AMDAR IDs are programme codes, and one ID can cover several flights, so check the time gaps (`nearest_report_min`). Positions between
reports are linearly interpolated. Ship call signs are masked. Identifying the airlines from route and timing is inference, not data.
