# E15 — Empirical aircraft detectability (VIIRS DNB / I5, DMSP-OLS F16)

**Question.** How often can a satellite actually see a commercial airliner, given its known
ADS-B position? How often does the detector fire on empty sky? Does a *missing* signature
tell us anything about where MH370 went?

**Pre-registration.** `FREEZE.md` (main protocol plus addenda A1–A3). It was written before any
matched pixel was examined. Full generated tables are in `tables.md`, machine-readable results in
`results.json`, `results_2014.json` and `mh370_implications.json`, and the summary plot in
`figures/E15_summary.png`.

Observations and inferences are kept separate below. Sections 1–4 are **measurements**.
Section 5 is **inference** built on them.

---

## 1. VIIRS Day/Night Band lights (observation)

**Sample.**
- 2,611 airliners at or above 20,000 ft and at least 20 km from land, over 10 dark-ocean boxes.
- 462 SNPP + NOAA-20 night granules on 2024-10-01, 2024-11-01, 2024-12-01 and 2025-01-01. All dates are moon-down.
- Ground truth is ADS-B Exchange sample-day traces, interpolated to the scan time of each pixel, with exact parallax applied.
- Controls:
  - N1: 5 random ocean points per aircraft, in the same scan column (same VZA).
  - N2: the same track shifted ±120 s in time.

**Detectors.**
- D1: local median/MAD z ≥ 6, point-like source, within ±2 px of the predicted apparent position.
- D2: the unchanged E12 `census.py` detector, run on a 15″ regrid.

| set | aircraft detected | N1 random FP | N2 time-shift FP | P_corr |
|---|---|---|---|---|
| D1 all | 244/2611 = **9.3 %** [8.3, 10.5] | 0.6 % | 1.1 % | 8.7 % |
| D1 at z ≥ 12 (candidate's z) | 3.5 % | 0.4 % | 0.6 % | 3.1 % |
| D2 (E12 census) | 8.6 % | 0.4 % | 0.7 % | 8.1 % |

P_corr is the control-corrected rate, (p − p_fp)/(1 − p_fp). Brackets are 95 % Wilson intervals.

**By aircraft type (D1).**

| class | rate | n |
|---|---|---|
| B777 family (all) | **29.1 %** | 120/413 |
| B777 on SNPP | 23.7 % | 66/279 |
| B777 on NOAA-20 | 40.3 % | – |
| B772 | 26.5 % | 22/83 |
| B77W | 31.5 % | – |
| widebody twins | 13.4 % | 192/1428 |
| B789 | 9.8 % | 25/256 |
| A359 | 9.6 % | 20/209 |
| A33x | ~1.3 % | 2/149 |
| narrowbody | 4.3 % | – |
| quads | 4.8 % | – |

The B777 excess is not an operator artifact: non-777 widebodies from the same operators detect at 8.6 % (43/498).

**By geometry and conditions (D1, all types).**
- **View zenith (VZA):** 0–20° 10.2 %; 20–40° 13.7 %; 40–55° 10.2 %; 55–70° 6.1 %.
- **Heading relative to satellite azimuth (folded):** 0–30° 10.6 %; 30–60° 10.7 %; 60–90° (side view) **4.6 %**.
  - B777 in side view: 8/52 = 15.4 %.
- **Satellite:** NOAA-20 14.7 %; SNPP 6.8 %. SNPP noise is roughly 1.5–2× higher in 2024.
- **Cloud (I5 flag):** clear 10.0 %; cloudy 9.2 %. No significant effect.
- **Altitude:** at or above 40,000 ft 5.6 %; other bins 9–11 %.

**Logistic model** (n = 2611):
- logit P = −1.43 + 0.45·widebody + 1.79·B777 − 0.85·(VZA/50) − 0.84·(relaz/90) − 1.03·SNPP
- At the 18:55:37 candidate geometry (B777, SNPP, VZA 37.4°, relative azimuth ~88°) it gives **15.5 % [10.3, 22.4]**, at 2024 SNPP noise.

**Noise-independent physical threshold.** This is P(peak excess ≥ 0.707 nW cm⁻² sr⁻¹), the candidate's own excess, corrected with the controls.

| stratum | P_corr | 95 % CI |
|---|---|---|
| all | 7.7 % | [6.4, 9.1] |
| widebody | 11.8 % | – |
| B777 | 29.2 % | [24.6, 33.9] |
| **B777, SNPP** (central value used below) | **26.5 %** | [20.6, 32.3] |
| B777, side view | 17.6 % | [6, 30], n = 52 |

**Intensity.**
- Detected airliners: median 5.8 W/sr (p10 2.9, p90 23.6).
- The 2014 candidate is 3.6–3.9 W/sr (`candidate_intensity.json`), which is typical: 79 % of detected aircraft are brighter.

**Parallax (P3).**
- The apparent position is displaced by h·tan(VZA) **away from** the satellite. The prediction does **not** shift it toward the satellite.
- Fitted slope 1.005 [0.995, 1.014], n = 244, shifts up to 28 km.
- Residual rms: 0.73 km along the shift direction, 0.52 km across it.
- The "toward the satellite" model is rejected.

## 2. Thermal: contrails and hot spots (observation)

**Inputs.**
- I5 (375 m) brightness temperature was sampled along each aircraft's past ground track (detector D3).
- The OLS proxy, D3-OLS, degrades the same data to 2.7 km FWHM, 8-bit quantisation over 190–310 K, and 0.5 K noise.
- ERA5 Schmidt–Appleman (`era5_sac.py`) was evaluated at each aircraft position. Contrails can form for 40 % of aircraft; 3.9 % are in persistent (ice-supersaturated) conditions.

| test | aircraft | controls | P_corr |
|---|---|---|---|
| D3b I5 contrail, all | 2.2 % | 2.1 % / 2.5 % | **0.0 %** |
| D3b, SAC forms | 2.3 % | 2.1 % | 0.2 % |
| D3b, SAC forms & clear | 0.8 % | – | ~0 |
| D3b, persistent | 1/94 | – | – |
| D3-OLS proxy, all | – | – | −0.2 % |
| D3-OLS, SAC forms & clear | – | – | 1.1 % |
| D3a hot point (engine/aircraft) | – | – | ~0 |

**Visual check** (`figures/vischeck_contrails*.png`, 12 high-RHi clear cases):
- No young trail was attached to any aircraft.
- Older, persistent contrails *are* visible in I5 at night.
- The pre-registered line test (along the ground track, 1–15 km behind the aircraft) detects nothing above the control rate.

## 3. DMSP-OLS F16 direct test, 2016 (observation, Addenda A1–A2)

**Data.**
- EOG OLS orbits from 2016-07-01 and 2016-08-01: 438 aircraft.
- Ephemeris from SPDF SSUSI SDR netCDF. The `samples` layer = 733 at the computed nadir, which validates the ephemeris.

| test | aircraft | controls | P_corr |
|---|---|---|---|
| D4c TIR contrail, water ≥ 20 km | 2/122 = 1.6 % | 1.7 % / 2.0 % | ~0 |
| D4c, all strata | 9/438 = 2.1 % | 1.8 % / 2.8 % | 0.1 % |
| D4c, SAC forms | 3/71 | – | – |
| D4v VIS lights (SZA ≥ 108°) | **0/79** | 0/1223 | 0 (95 % upper bound 4.6 %) |

## 4. 2014 same-night positive controls (observation, Addendum A3)

**Method.**
- Aircraft: GTS/AMDAR reports from 7 Mar 2014 (E17 M2), placed in the globalnightlight SNPP DNB COGs.
- Pixel time comes from the data-edge method. Timing control: the candidate edge time is 18:55:37 + 0.74 s, which **passes** (±3 s).
- Same E12 census detector. Positions interpolated to the scan time and parallax-corrected.

**Result: tier B (report ≤ 10 min from scan, search radius 5 km): 0/7 detected [0, 35.4 %]; 0/7 at z ≥ 12.**
- Controls: N1 2/40, N2 0/15.
- No tier-A cases (≤ 3 min): AMDAR cruise reports come about every 7 min.

| flight | scan time (UTC) | lat, lon | VZA | z_max in R |
|---|---|---|---|---|
| AU1038 | 12:24:40 | −31.85, 118.89 | 70.7 | 2.5 |
| AU1053 | 17:16:52 | −3.57, 113.31 | 59.2 | 3.4 |
| AFZA03 | 17:25:26 | −33.66, 107.30 | 47.9 | 3.2 |
| SG0013 | 18:55:56 (candidate's pass) | 2.36, 106.22 | 50.4 | 2.4 |
| AFZA07 | 20:39:32 | −2.05, 60.87 | 65.3 | 4.1 |
| AFZA03 | 20:48:02 | −35.02, 77.77 | 63.2 | 2.6 |
| AU0033 | 20:51:22 | −46.60, 73.15 | 55.9 | 3.2 |

**Exploratory.** LH779 at 18:53:16, 14.42 N 89.67 E, VZA 65.3°, has no altitude field; FL350 was assumed. Not detected (z_max 1.96).

**Not tested: 60 reports.** The main reasons were an interpolation span over 10 min, altitude below 6,100 m, or a position within 20 km of land. AFZA02 at 18:54 (9.54 N 99.29 E) was within 20 km of land.

**Interpretation.** At these VZAs about 0.4–0.7 detections are expected, so 0/7 is consistent with Section 1 and does not constrain detectability.

---

## 5. Implications for MH370 (inference; `apply_mh370.py` → `mh370_implications.json`)

**E12 Ulich–Bodin candidate (18:55:37).**
- Central P_det = 26.5 % (B777, SNPP, physical threshold). Envelope 6.0–33.9 %: the low end assumes side-view/high-VZA penalties, the high end is the B777 upper CI.
- With E12's f (route density) and λ (chance-light density):
  - odds that the light is MH370 rather than chance = P_det·f/λ = **0.019–1.41**;
  - central cases 0.085–1.10, i.e. P(light is MH370) ≈ 8–53 %.
- E12's "LR = P_det·f/λ" is actually these odds. The Bayes factor for "MH370's route passes through this pixel" is **1 + P_det·f/λ = 1.02–2.41**.
- The candidate is therefore **weak-to-modest evidence**. It is not an observation of MH370.

**Null over the VIIRS segment.** If no light is seen anywhere along a route segment covered in 18:22–19:41 UTC, the posterior factor on that route is only **0.66–0.94**. A missing light barely excludes anything: a B777 is missed about 70–75 % of the time even under ideal geometry.

**DMSP F16/F17 thermal (E13/E16).**
- P(contrail forms) ≈ 0.29.
- P(detected | forms) has a 95 % upper bound of 4.1 % (measured; F16 2016 and the OLS proxy).
- So P_det for an MH370 contrail is **≤ 1.2 %**, and a null leaves a posterior factor **≥ 0.988**. **A null from the requested OLS imagery cannot constrain MH370's location.**
- False-alarm burden: about 92 contrail-like false detections per pass over the search corridor (4,750 cells × 1.9 % control rate).
  - Any OLS "anomaly" must be judged against that background.
  - The measured control rates in `results.json` are the false-positive priors E16 should use.

**OLS visible channel.** 0/79 aircraft lights detected (95 % upper bound 4.6 %). An aircraft light is not a realistic OLS target.

## 6. Limitations

- **Era.** Ground truth is from 2024–25, because ADS-B samples start in 2016-07 and NOAA VIIRS SDR on AWS covers only 2023+.
  - SNPP noise in 2024 is higher than on the 2014 candidate grid (σ 0.059 nW). The physical-threshold estimate mitigates this but assumes the same light-intensity distribution.
  - The 2014 test (n = 7) is too small to check this directly.
- **Moon.** Only moon-down dates were sampled. This matches the candidate's conditions, but moonlit rates are unmeasured.
- **Small strata.** B777 side view (n = 52) and B777 on SNPP at VZA 20–55 in side view (1/8) are small. Light-pattern anisotropy is the largest uncertainty in the candidate's P_det.
- **Contrail geometry.** D3 tests along the ground track, not the air-relative heading. Wind drift could move a trail off the test line. This was pre-registered, but it biases D3 low.
  - The visual check found no missed young trails. Persistent contrails are visible, but they are old and not attributable to a specific aircraft.
- **OLS geolocation.** EOG OLS geolocation accuracy was not independently verified beyond the nadir/`samples` check. Only 2 F16 days were usable, because SSUSI ephemeris coverage ends at 2016 DOY 236.
- **No 9M-MRO positive control.** MH370 never broadcast ADS-B in a way that is archived at pixel level.
- **Deviations from FREEZE.md.**
  - A2: the D4c night criterion was relaxed to SZA ≥ 90°, because F16 was in twilight. Only rejection counts had been seen at that point.
  - Contrail controls exclude angles within ±15° of the track.
  - Pixel time omits the sub-scan sweep offset (< 1.8 s).
  - The 2014 time guard was corrected from ts+20 < t < te−20 to ts < t < te.
  - LH779 was evaluated as exploratory only.
  - Matching runs were stopped on time grounds after 4 dates. No result-dependent stopping.

## 7. Reusable tools (`mh370detect/`) and E16 interface

| module | contents |
|---|---|
| `fetch.py` | anonymous S3 listing and download (NOAA JPSS, globalnightlight), granule index, ADS-B Exchange sample snapshots and traces |
| `geo.py` | ECEF/LLA conversion, great-circle helpers, ray–ellipsoid apparent point, land-distance mask |
| `viirs.py` | `DNBGranule` (radiance, geometry, per-scan time, satellite position), `I5Granule`, IET→UNIX |
| `adsb.py` | trace interpolation (2016+ formats), type classes |
| `match.py` | iterative pixel/time/parallax solver |
| `detect.py` | `point_source` (D1), `census_grid` (D2), `contrail_test` (D3), `ols_degrade`, `cloud_flag` |
| `controls.py` | same-column random controls |
| `stats.py` | Wilson intervals, control correction, null-posterior factor |
| `ols.py` | `Ephemeris.from_ssj_cdf` (2014 E13 SSJ files) / `from_ssusi`, `scan_time`, `apparent`, `view_zenith`, DN→K, EOG orbit reader |

Example for E16:

```python
from mh370detect import detect, ols, stats
eph = ols.Ephemeris.from_ssj_cdf('data/cache/dmsp_eph/f16.cdf')
t = eph.scan_time(lat, lon)
alat, alon = eph.apparent(t, lat, lon, 10668.0)
detect.contrail_test(...)
detect.point_source(...)
# Judge hits against the control FP rates in results.json.
```

## 8. Provenance and reproduction

**Data sources.**
- ADS-B Exchange samples: `samples.adsbexchange.com/readsb-hist/...` and `/traces/...`.
- NOAA: `noaa-nesdis-snpp-pds`, `noaa-nesdis-n20-pds` (SVDNB/GDNBO, SVI05/GITCO).
- ERA5: `nsf-ncar-era5`.
- World Bank: `globalnightlight` (2014 SNPP DNB rade9 COGs, fill value −999.3; F16 2016 OLS).
- SPDF SSUSI SDR (F16 ephemeris).
- E13 SSJ CDF (2014 F16).
- E11 SNPP SGP4 fit.

**Pipeline order.**
1. `run_match.py <sat> <date>`
2. `era5_sac.py`
3. `run_ols16.py`
4. `run_2014_gts.py`
5. `analyze.py`, `analyze_2014.py`
6. `apply_mh370.py`
7. `figures.py`, `vischeck.py`

**Storage.** Per-aircraft records are in `out/*.jsonl` (26 MB). Raw granules are in `data/cache/e15/` (git-ignored, about 19 GB; may be deleted).
