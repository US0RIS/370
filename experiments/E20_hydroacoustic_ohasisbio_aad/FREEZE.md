# E20 FREEZE: conditional pre-registration (frozen 2026-12-21, before any 2014 waveform from these archives was seen)

**Status: no 2014 waveform from OHASISBIO or AAD/IWC-SORP could be obtained** (see README). The blind search therefore
**was not run**. This file freezes the analysis now, so that if the data are released later the search stays blind and is not
tuned to the target window.

## What was looked at before freezing (declared)
- The open OHASISBIO **derived** products for 2014 (SEANOE 10.17882/46124 Z-call detections, 10.17882/51007 daily noise).
  These include 8 Mar 00:00–03:00. They come from a whale-call (Z-call) detector and from daily-mean noise. Neither responds to a
  broadband transient of the expected size (`firstlook.py`). Seen: Z-call counts in 00–03 (MAD 13, SSEIR 4, SWAMS 3, NCRO 1,
  WKER 81; WKER is part of a whale episode that started on 7 Mar) and daily-noise z-scores on 8 Mar between −1.1 and +0.9.
- AAD file listings (names and sizes only) for Kerguelen2014 and Casey2014.
- E06 picks of the 01:33 event (already public in this repository).

## Data to be used if released
OHASISBIO 2014: MAD, S-SEIR, SW-AMS, WKER, NCRO (NEAMS and RAMA did not record in March 2014). AAD MARs Kerguelen2014 (201)
and Casey2014 (200), 12 kHz WAV. Window: 7 Mar 18:00 – 8 Mar 06:00 UTC. Controls: 1–6 and 9–14 Mar, same hours.

## Detector, bands and classes (frozen)
- The E06 chain (`E06/features.py`, `detect.py`, `classify2.py`) unchanged, except for the bands. OHASISBIO (240 Hz) composite band 5–100 Hz,
  sub-bands 5–20 / 20–60 / 60–100 Hz. AAD: decimate to 500 Hz, then the same bands as E06 (5–200 Hz composite).
- STA 1 s / LTA 60-s running median. Event = run ≥ 3 dB with peak ≥ 4 dB. Qualifying = class `candidate` with SNR ≥ 6 dB
  (secondary: ≥ 9 dB).
- Known weakness from E06: the harmonic veto removed real arrivals that overlapped whale tones. Secondary analysis, frozen now:
  subtract a 30-s median-filtered tonal spectrum (whale-tone subtraction) before the peakiness test.

## Statistics (frozen)
- Origins: 7th-arc points 43.75–20 S every 0.25° (`arc_7th_45.csv`). For each receiver, use only the arc latitudes whose path class
  is `open` or `partial` in `geometry_paths.csv`.
- S_I (impact): t0 ∈ [00:19:37, 00:40:00]. Arrival window per receiver = t0 + r/c with c ∈ [1.475, 1.490] km/s. Statistic = max over arc
  points of the summed max SNR of qualifying events across receivers.
- S_I2: single-origin coherent version. Require arrival times consistent with one (lat, t0) to within ±20 s plus the c spread.
  The TDOA signature is in `tdoa_arc.csv`. Example: a 7th-arc source reaches S-SEIR 615–997 s before MAD at every arc latitude;
  a NW (Carlsberg Ridge) source reaches MAD first.
- S_M (implosion train): source window 00:20–02:30. Poisson excess of qualifying events per receiver, summed over receivers.
- Null: the whole origin grid is shifted by k × 3600 s over the control days (both archives record continuously). Empirical p with
  a look-elsewhere correction across arc points and receivers.
- Decision: p < 0.01 (primary S_I2 or S_M) **and** consistent TDOAs at ≥ 2 receivers → candidate. Then run the adversarial review
  (geometry, local sources, T-phase catalogue cross-check). Otherwise report a null with measured sensitivity.

## Controls (frozen)
- Injection: the E06 dispersed (1-s rise, 3-s decay) and impulsive (0.3 s) 8–100 Hz waveforms. 12 levels × 50 random control
  files × each receiver. Report SEL50 and SEL90.
- Positive controls: (i) ridge T-phases in 1–14 Mar 2014 (OHASISBIO catalogues if released; ISC is blocked here);
  (ii) **the 01:33 event**. Its arrival-time location is frozen here (`event0133_locate.py`): source ≈ 3.0° N, 67.6° E
  (Carlsberg Ridge), origin ≈ 00:22:32 UTC (c = 1.482). Predicted arrivals (±15–20 s from c): **MAD 01:00:39, S-SEIR 01:08:21,
  SW-AMS 01:20:37, WKER 01:25:02, NCRO 01:17:12 (proxy position)**. All OHASISBIO paths from this source are open or partial.
  The alternative hypothesis (arc point 26.75 S, emitted ~01:16:48) predicts S-SEIR and SW-AMS at ~01:50 and MAD at ~02:04.
  This one test separates the two hypotheses.

## Not allowed after unfreezing
Changing bands, thresholds, windows, arc range or null shifts; dropping receivers after seeing results (except for documented
instrument failure in control data).

## SHA-256 of frozen inputs/code
```
241d46678284c21b2f84fca15d4464a5c13f700033a78511b7f26cd72243a9f3  arc45.py
76063ba50924a2623fd127999eabf10470c5b35c9646fae050f2bbcb07537f52  arc_7th_45.csv
3e6c1df72b53ab65ce9fe5196de844d85e9f5183d4860f0b7d64f6af4cda4f55  common20.py
04dd00bfc38daa292c041d7987b11b186b1098e8a2725176b2fc6aa3deba2f72  geometry.py
f6131bc998504157fe6de36750bef391522cb90a5e97265aa72f1c3e005bf441  geometry_paths.csv
67e076795d291f68e1dbaab236a12e6429ae55a29ae28bf5372fe1b238f83768  tdoa_arc.csv
46dc506ee419784b430945f84485ed36dfda4553818ac519d868861687770b9d  event0133_locate.py
6dbda8f437b2ef5ad4beba28c340f2f828b8b4f406570de94310d204d6416ca1  event0133_locate.json
ef329d361edd4eda46b7be0cb19e365f3f6027acc7389d8f39731d40bb36a92a  firstlook.py
```
