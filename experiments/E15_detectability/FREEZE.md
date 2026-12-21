# E15 pre-registration (frozen 2026-12-21 07:56 UTC, before any ADS-B-matched pixel was examined)

Purpose: measure, with known aircraft positions (ADS-B Exchange), how often airliners are detectable in
VIIRS DNB (lights) and VIIRS I5 thermal (aircraft / young contrail), and how often the same detectors fire at
places with no aircraft (false positives). Then apply the measured rates to MH370 (E12 candidate, E13 DMSP passes).

Before freezing, only these were inspected: file listings, HDF5 metadata/attribute layout of one SDR/GEO granule
(no radiance values viewed), and the JSON layout of ADS-B snapshots/traces. No satellite pixel at any aircraft
position was viewed.

## Data
* Ground truth: ADS-B Exchange free samples (`https://samples.adsbexchange.com/`), `readsb-hist/YYYY/MM/DD/HHMMSSZ.json.gz`
  (global snapshot every 5 s) to find aircraft in a granule, and `traces/YYYY/MM/DD/<last2hex>/trace_full_<hex>.json`
  for the position history of each matched aircraft. Type from the `t` field (ICAO type designator).
* Imagery: NOAA operational IDPS SDRs, `noaa-nesdis-snpp-pds` and `noaa-nesdis-n20-pds`: `VIIRS-DNB-SDR` (SVDNB) +
  `VIIRS-DNB-GEO` (GDNBO, non-terrain-corrected Latitude/Longitude; ellipsoid geolocation = what a sea-level mapping does),
  `VIIRS-I5-SDR` (SVI05) + `VIIRS-IMG-GEO-TC` (GITCO).
* Dates (the 1st of the month is the only ADS-B sample day): primary dark set 2024-08-01, 2024-09-01, 2024-10-01,
  2024-11-01, 2024-12-01, 2025-01-01, 2025-02-01, 2025-03-01, 2025-04-01, 2025-05-01 (moon age 24–6 d, moon mostly
  below the horizon at the ~01:30 local overpass). Processing order: 2024-11-01 first, then the rest in the listed order,
  as far as time allows. Moon state is taken per pixel from GDNBO `LunarZenithAngle`.

## Granule and aircraft selection (fixed before looking)
1. Granules: SVDNB granules with `N_Day_Night_Flag == Night` whose G-ring bounding box intersects one of these ocean boxes:
   Bay of Bengal/Andaman 0–22°N 78–100°E; Arabian Sea 0–25°N 52–78°E; South China Sea/Philippine Sea 0–25°N 105–135°E;
   NW Pacific 25–45°N 125–160°E; Central/NE Pacific 15–50°N 160°E–120°W; Gulf of Mexico/Caribbean/W Atlantic 10–45°N
   100–55°W; N Atlantic 35–65°N 55–5°W; Tasman/Coral Sea 45–10°S 145–180°E; S Indian Ocean 45–5°S 55–120°E;
   Mediterranean 30–46°N 0–36°E.
2. Aircraft: ADS-B position (not MLAT/TIS-B only is *not* required; any source) with a trace point within 60 s of the
   pixel scan time; baro altitude ≥ 20,000 ft; ≥ 20 km from Natural Earth 10 m land + minor islands at the
   predicted apparent position; inside the granule with ≥ 25 DNB pixels margin to every granule edge;
   solar zenith angle ≥ 108° (astronomical night, from GDNBO) at the pixel.
3. Pixel time: scan `MidTime` of the scan containing the pixel + across-track offset (column − 2032)/4064 × 0.56 s.
   Position: linear interpolation between bracketing trace points (or dead-reckoning from the nearest point with its
   gs/track if only one side exists within 60 s). Iterate pixel↔time 3 times.
4. Apparent position: true position displaced by h·tan(VZA) (h = geometric altitude, alt_geom if present else baro)
   **away from** the satellite (azimuth SatelliteAzimuthAngle + 180°). This is the model to be tested (P3 below).

## Detectors (identical for aircraft, controls and MH370)
**D1 — DNB swath point source.** On the SDR radiance array, 41×41-pixel chip centred on the predicted apparent pixel;
background b = median and noise s = 1.4826·MAD of the chip excluding its central 9×9; z = (L − b)/s. Statistic
z_max = max z in the central 5×5 (±2 px ≈ ±1.5 km search box). Point-like test: the 8-connected z ≥ 3 component
containing the maximum has ≤ 12 pixels. **Detection: z_max ≥ 6 and point-like.** Secondary threshold z_max ≥ 12
(the E12 candidate's z). Excess radiance ΔL summed over the z ≥ 3 component × pixel area (from GDNBO geometry) gives the
source radiant intensity I (W sr⁻¹, DNB band) for detected sources.
**D2 — E12 census detector transferred.** The same 41×41-pixel chip resampled (nearest neighbour) to the 15″ grid,
then census.py's statistics (41×41-cell median/MAD, 3×3 local max, z ≥ 6, component ≤ 12 cells) and a 2 km match radius.
(Approximates EOG's 15″ product, which is not available after 2017; documented as an approximation.)
**D3 — I5 thermal.** BT from SVI05 (BrightnessTemperature, scale/offset factors). (a) point: min/max BT anomaly in a
5×5 I-pixel box at the predicted apparent position vs 41×41 median/MAD, |z| ≥ 5; (b) contrail: mean BT along the
apparent track from 1 to 15 km behind the aircraft (track shifted by h·tan VZA as above) minus the mean of two
parallel lines offset ±4 km; contrail detected if ΔBT ≤ −1.0 K **and** ≤ −3σ of the same statistic computed on 36
rotated control lines (10° steps) through the same point.
**D3-OLS — degraded.** I5 BT smoothed to 2.7 km (Gaussian, FWHM 2.7 km), resampled at 2.7 km, quantised to 8 bits over
190–310 K (0.47 K/count), + 0.5 K Gaussian noise; same contrail statistic with ΔBT ≤ −1.0 K and −3σ.
**Cloud flag:** I5 BT at the apparent position < 270 K, or < (95th percentile of the 41×41 chip − 6 K) → "cloudy".

## Negative controls (same detectors, same thresholds, same granules)
* N1 random: for each matched aircraft, 5 control points in the same granule and same scan column ±10 (same VZA),
  ≥ 40 px away in the along-track direction, satisfying the same land-distance and night criteria.
* N2 time shift: the same aircraft's apparent position at t ± 120 s (≈ 30 km along its own track), evaluated with the
  pixel at that position.
* False-positive rate = fraction of controls detected. Detection probability reported both raw and as
  P_det,corr = (p_ac − p_fp)/(1 − p_fp).

## Pre-registered questions / analyses
P1. P(D1 detect) overall and stratified by: type class (widebody twin B77x/B78x/A33x/A35x; quad B74x/A38x; narrowbody),
    VZA bins (0–20, 20–40, 40–55, 55–70°), altitude bins, lunar zenith (< 90° moonlit vs ≥ 90° dark), cloud flag,
    heading relative to the satellite azimuth (|Δ| folded to 0–90°). 95% Wilson intervals.
P2. Same for D2 and for z ≥ 12.
P3. Parallax: among D1 detections, the offset between detected peak and the true sub-aircraft position, regressed on
    h·tan(VZA) along the away-from-satellite direction; slope expected 1.0 ± 0.1 if the model is right.
P4. Radiant intensity distribution of detected airliners vs the E12 candidate (computed the same way from the EOG grid).
P5. Thermal: P(D3 contrail) vs Schmidt–Appleman formation (ERA5 if reachable, else not stratified), and under D3-OLS.
P6. MH370: P(detect) for the 18:55:37 geometry (B777, VZA 37.4°, satellite azimuth ~98°, heading ~186–190°, moon down)
    = the measured rate in the matching strata (widebody twin, VZA 20–40°, dark). Plugged into E12: LR = P_det × (0.3–4).
    For the F16/F17 OLS passes: expected P(detect) from D3-OLS conditional on contrail formation, and the posterior
    factor a null result would give, 1 − P_det, for the imaged region.
Decision rules: a stratum with < 10 aircraft is reported but not used. No threshold, window or stratum boundary is
changed after viewing; any deviation will be listed in README under "Deviations".

## Addendum A1 (frozen 2026-12-21 08:25 UTC, before any ADS-B-matched OLS pixel was examined): direct DMSP F16 OLS test
Only whole-orbit DN histograms of one file (F16201608010058) were viewed: DN rises with temperature
(tropical sea ≈ 208–238, deep convection ≈ 30). Calibration assumed: T = 190 K + DN × 120/255 (OLS 8-bit TIR spec).
* Data: `s3://globalnightlight/F162016/F1620160{7,8}01hhmm.night.OIS.{tir,vis,samples}.co.tif` (EOG 30″ grid), all
  night orbits of 2016-07-01 and 2016-08-01 (the only ADS-B sample days with an F16 ephemeris: SPDF F16 SSUSI SDR-disk
  files, `DMSP_LATITUDE/LONGITUDE/ALTITUDE` + `DMSP_COORDS_TIME`; SSJ ephemeris ends in 2014).
* Pixel time: the time at which the ground point lies on the line through the sub-satellite point perpendicular to the
  ground track (OLS cross-track scan). Apparent position: exact line of sight from the ephemeris position.
* Aircraft: as FREEZE §2, except solar zenith ≥ 108° is computed from a solar ephemeris and the land criterion is
  applied as two strata: **primary = over water ≥ 20 km from land**; secondary = over land (reported separately).
* D4c (contrail, OLS TIR): the D3(b) statistic on the OLS grid (nearest-cell sampling, 1 km steps, 1–15 km behind,
  ±4 km side lines, 36 rotated controls, ±15° excluded): detection ΔT ≤ −1.0 K and z ≤ −3.
* D4v (lights, OLS VIS): D1 on the VIS grid (41×41 cells, centre 9×9 excluded, 5×5 search box, z ≥ 6, area ≤ 12).
* Controls: N1 (5 points per aircraft with `samples` within ±10 of the aircraft's, ≥ 100 km away, same water/land
  stratum) and N2 (+120 s for D4c; ±120 s for D4v).
* ERA5 SAC formation (η = 0.32) at the aircraft is the stratifier for D4c. Same reporting rules as P1/P5.

## Addendum A2 (2026-12-21 08:45 UTC; before any matched OLS pixel value was examined)
First F16 run: all 110 candidate aircraft in orbit 0240 of 2016-08-01 failed SZA ≥ 108° (F16's descending node was in
northern-summer evening twilight). Thermal-IR contrail detection does not depend on darkness, so for **D4c** the night
criterion is relaxed to SZA ≥ 90° (sun below the horizon); **D4v** (lights) keeps SZA ≥ 108° and is set to "not evaluated"
otherwise. The same relaxation is NOT applied to the VIIRS DNB analysis. Seen at this point: only rejection counts.

## Addendum A3 (frozen 2026-12-21, before any 2014 DNB pixel at a reported aircraft position was examined): same-night 2014 positive controls
Requested by the coordinator. Ground truth: GTS aircraft reports (AMDAR/ACARS/AIREP) decoded by E17 M2
(`experiments/E17_overlooked/M2_gdas_witnesses/known_aircraft_tracks.csv`; region 50°S–20°N 55–125°E, 7 Mar 08:45 – 8 Mar 09:15 UTC).
Only report cadence statistics were viewed (median gap 1 min, 75th pct 4 min, 90th pct 7 min).
* Imagery: every SNPP DNB EOG COG `s3://globalnightlight/201403/SVDNB_npp_d2014030{7,8}_*.rade9.co.tif` whose time span overlaps a
  report track (same product and grid as E12).
* Pixel time (the COGs carry none): t = t_start + (t_end − t_start)·a/(a+b), where a, b are the distances from the point to the
  leading and trailing edges of valid data measured along the SNPP ground-track azimuth (E11 SGP4 fit `snpp_fit.npy`).
  **Timing positive control, checked first:** the E12 candidate pixel must come out within ±3 s of 18:55:37 (Ulich–Bodin L1B time).
  If it fails, the test is reported as not performed.
* Position: linear interpolation (lat, lon, altitude) between the bracketing reports of the same flight ID; no extrapolation.
  Apparent position: exact line of sight from the E11 SNPP position (same model verified in P3, slope 0.996). Iterated 4×.
* Tiers by interpolation span: **A** both bracketing reports within 3 min of the scan time (match radius R = 2 km, as E12);
  **B** within 10 min (R = 5 km); **C** longer spans: listed, not tested.
* Eligibility: altitude ≥ 6,100 m; ≥ 20 km from land (Natural Earth 10 m + minor islands); solar zenith ≥ 108°; moon below the
  horizon (low-precision lunar ephemeris); inside valid data ≥ 30 km from the granule edges.
* Detector: census.py `detect()` unchanged (41×41-cell median/MAD on the 4×-decimated grid, 3×3 local max z ≥ 6, component ≤ 12 cells),
  run on a 0.8° × 0.8° window centred on the predicted apparent position; detection = a census detection within R.
  Also reported: the maximum z within R, and z ≥ 12.
* Controls (same R, same detector): N2 = the same track at t ± 150 s; N1 = 5 random eligible points per target 50–300 km away
  in the same granule.
* Report detections/trials per tier with Wilson intervals and the controls' rate; list every trial with nearest-report gap.
