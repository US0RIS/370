# E18 FREEZE: pre-registered metrics and null distributions (written before any MH370 value was computed)

Frozen 2026-12-21, before running any coverage computation on the MH370 trajectories. Anything changed after
this point is listed under "Deviations" at the end, with the reason.

## Question
"Was the lack of observations of MH370's position, at that place and time, unusual?" The answer may be
"ordinary" or "unlucky". Both are acceptable outcomes. Neither is assumed.

## Window and trajectories
* Window W: 7 Mar 2014 18:22:12 to 8 Mar 2014 00:19:29 UTC (357 min). Evaluated on a 1-min grid. Event
  detection runs on a 20-s grid.
* **T_post** (posterior ensemble): E02 samples (`experiments/E02_path_ensemble/out/{LNAV,CTT,CTH}_samples.npz`,
  mode weights 0.5641/0.3883/0.0475), linearly interpolated in lat/lon between the hourly handshake nodes,
  19:41–00:19. The 18:22–19:41 segment is the straight connector from the 18:22:12 radar fix (6.5N 96.5E) to each
  path's 19:41 point (E11 `envelope.env_B` 'direct'). 600 weighted draws (seed 0).
* **T_viirs** (VIIRS-route family): the E05 best route to the pixel (`route_pre_pixel.json`, 18:22–18:55:37). From
  the pixel (5.3686N 94.1292E, 18:55:37) it follows a rhumb line to each of the four E05 end points
  (raw/parallax × LNAV/CTT, `results.json`), at uniform speed, ending at 00:19:29. Equal weights.

## Information classes ("observation" definitions)
1. **Class 1 – imagers that could in principle detect the aircraft, its lights or a young contrail.** An event occurs
   when the scan line of a platform's imager crosses the aircraft's position (the along-track coordinate changes
   sign) and the cross-track distance is ≤ the half-swath. Platforms and half-swaths: SNPP VIIRS 1520 km;
   Aqua and Terra MODIS 1165 km; NOAA-18, NOAA-19, MetOp-A, MetOp-B AVHRR 1450 km; DMSP F16, F17, F18 OLS
   1500 km; TRMM VIRS 360 km. Thermal channels count at any time of day.
   * **1L (night-light capable):** VIIRS DNB and OLS-VIS events with the solar elevation at the aircraft < −6°.
   * Not modelled: NOAA-15/16 AVHRR (no open 2014 orbit data here), F15 OLS (timing unknown, E13), FY-3A/B/C,
     tasked high-resolution optical/SAR (no open acquisition catalogue), Landsat 7/8 (daytime, 185 km).
     CALIPSO lidar (70 m footprint) is treated as negligible. Class-1 coverage is therefore a **lower bound**.
     The same omission applies equally to MH370 and to all null tracks.
2. **Class 2 – geostationary imagers.** A minute is covered if any GEO imager views the aircraft at view zenith
   angle (VZA) ≤ 60° (and separately ≤ 70°). Positions: Meteosat-7 57.5E, INSAT-3D 82E, Kalpana-1 74E,
   FY-2D 86.5E, FY-2E 105E, MTSAT-2 145E. Also reported: the best available nadir-equivalent IR pixel size.
3. **Class 3 – surveillance radar / ADS-B.** A minute is covered if the aircraft is within the notional radar
   horizon of 250 NM (463 km) of (a) a published surveillance radar site in the region, or (b, used for the
   null comparisons) any land including minor islands (Natural Earth 10 m). (b) is a generous upper bound.
   JORN is reported separately (notional fan) because it reportedly was not operating.
4. **Class 4 – other.** Inmarsat handshake times (fixed by protocol). No null, reported as forced.

## Metrics (per trajectory, then probability-weighted over the ensemble)
* **M1 (primary) F10:** fraction of W's minutes within ±10 min of a class-1 event.
* **M2 (primary) Gmax:** the longest sub-interval of W with no class-1 event (window edges count as boundaries), in minutes.
* M3: N, the number of class-1 events in W.
* Time-since-last and time-until-next class-1 event for every minute (look-back and look-ahead to ±12 h).
* Classes 1L, 2, 3: the same F10/Gmax (class 1L), or the covered fraction of minutes (classes 2, 3).

## Null distributions
* **N1 time shift:** the T_post geometry (100-draw subsample) and T_viirs, with all times shifted so that the
  18:22:12 start falls at every 30 min from 1 Mar 00:00 to 14 Mar 23:30 UTC (672 shifts). Also reported: the
  night-only subset (sun < −6° along the whole track) and the ±1 h / ±3 h shifts on 7 Mar.
* **N2 random tracks, same UTC window on 7/8 Mar:** 1,500 tracks each in the Indian Ocean (50S–25N, 20E–120E),
  South Pacific (50S–0, 150E–70W) and South Atlantic (50S–0, 60W–20E). Each is a 357-min great circle at a
  constant 480 kt ground speed with a random start point and heading, keeping only tracks with ≥ 95 % of their
  minute samples over water. **N2b:** the same tracks, but with the UTC start shifted so that the local solar time
  at the start equals MH370's (18:22 UTC at 96.5E, i.e. 00:48 local).
* **N3 real 2014 long-haul overwater routes:** great circles between airport pairs flown in 2014 (list in code:
  Perth–Johannesburg, Kuala Lumpur–Mauritius, Perth–Mauritius, Singapore–Johannesburg, Sydney–Johannesburg,
  Sydney–Santiago, Auckland–Santiago, Auckland–Buenos Aires, Perth–Dubai, Johannesburg–São Paulo, Singapore–Perth,
  Kuala Lumpur–Perth, Jakarta–Jeddah). We take the 357-min segment centred on the route midpoint at 480 kt, with the
  departure varied every 30 min over 1–14 Mar. Actual 2014 schedule times were not obtained, so this null uses
  real route geometry only.
* **Percentiles:** for F10 and N, p = P(null ≤ MH370); for Gmax, p = P(null ≥ MH370). **"Unusually unlucky" if
  p < 0.05; "ordinary" if 0.05 ≤ p ≤ 0.95; "unusually well observed" if p > 0.95.** These thresholds are
  pre-registered.

## Forced vs chance decomposition
* Forced: night-time (affects only 1L); sun-synchronous node times; the 2014 constellation (list above); no
  radar/ADS-B over the open ocean; Inmarsat handshake protocol.
* Chance: the orbit phase relative to the departure time. Quantified by the spread of M1/M2 over N1 (all days,
  same time of day → day-to-day orbit phase; same day ±1/±3 h → time-of-day), and over N2 vs N2b (geography vs
  local time).

## Positive controls (must pass before results are interpreted)
* SNPP: the 18:55:37 Ulich–Bodin pixel must lie inside the VIIRS swath at ~18:55 (E11).
* DMSP: F16 must scan the T_post positions at 22:22–22:28 and F17 at 23:20–23:26 (E13).
* Orbit fits must reproduce held-out days (SSJ ephemeris for DMSP; IMERG swath times for the others) to ≤ 2 min
  timing / ≤ 50 km cross-track.

## Deviations
(none yet)
* **D1 (after the first MH370 run, before any null result was read; on coordinator input from E14):** DMSP **F15 OLS**
  added to class 1 (half-swath 1500 km, night-light capable). Its orbit comes from the CSU SSM/I FCDR V02 spacecraft
  sub-points (s3://noaa-cdr-microwave-imager-brit-temp-csu-pds, 1/7/15 Mar fit, 10 Mar held out). It was listed as
  "not modelled" above only because its timing was then unknown. All MH370 values and nulls were recomputed with F15.
  E14's independent checks are used as positive controls: F15 scanned the posterior at 20:29–20:36, and NOAA-18 HRPT at 20:45–20:50.
  E11's ~0.0002 NOAA/MetOp figure (an IMERG MHS artefact) is not used.
* **D2:** N3 routes shorter than the 357-min segment (SIN–PER, KUL–PER, both directions) were dropped. This was
  automatic in code, because a centred 5,294-km segment does not exist on them.
* **D3:** For class 2, percentiles are degenerate: most Indian Ocean tracks are at 100 % coverage, so MH370 ties at the
  maximum. We report the fraction of null tracks at full coverage instead.
* Sensitivity (not pre-registered): usable half-swath 0.8 × nominal, and a leave-one-platform-out analysis.
