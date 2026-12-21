# E14 — Exhausting accessible satellite imagery of 7–8 March 2014 (Round 3, workstream A)

**Question.** Which publicly reachable satellite observations imaged MH370's possible positions after 18:22 UTC,
exactly when, and do their pixels show anything? The rule: an instrument counts as investigated only if its pixels
were examined. Pre-registration: `FREEZE.md` (G1–G4 frozen before any F15 `tir`/`vis` pixel was opened; G5 added
before any NOAA-18 L3U pixel image was displayed).

## 1. F15 OLS timing: resolved (new)
Two independent methods agree; both were validated against independent ephemeris.

| method | script | validation | F15 20:06 orbit, descending equator crossing |
|---|---|---|---|
| **Direct ephemeris:** CSU SSM/I FCDR V02 (NOAA CDR on AWS) carries F15 SSM/I 2014 orbits with per-scan spacecraft lat/lon. SSM/I and OLS fly on the same spacecraft | `f15_ephemeris_ssmi.py` → `f15_ephemeris_ssmi.json` | OLS nadir track (`samples` = 733) matches the SSM/I sub-point to a median of 6.4 km (p95 12 km) on all 13 orbits of 7 March. Validation orbits against SPDF ephemeris: 4.0–5.3 km | **20:30:34 UTC at 98.2°E** (75°N 20:08:44, 65°S 20:49:18) |
| **Lunar clock:** the EOG `li` layer is modelled *lunar* illuminance at each pixel's observation time. E13's solar-elevation method failed for this reason (`li_explore.py`). A one-parameter fit of the node time makes ln li a single-valued function of topocentric moon elevation | `f15_timing_moon.py` (`main_collapse`) → `f15_timing_moon_collapse.json` | blind test on 25 orbits with SPDF ephemeris (F14 2003, F15 2004/2007, F16 2010, F18 2013): errors −108…+37 s, mean −37 s | 20:29:20 (−74 s vs SSM/I). The 18:25 and 21:48 orbits give −81 s and −68 s |

* Filename convention (`f15_timing_filename.py`): the EOG filename time is the start of the night segment, near the
  orbit apex. In the validation orbits the node falls 24.3–28.4 min after it. On F15 2014 it falls 23.7–24.6 min after.
  The F15 2014 night segments are **descending**, while every validation orbit was ascending.
* F15 2014 orbits relevant to the aircraft: only **F15201403072006**. The 18:25 orbit (node 123.6°E) and the 21:48 orbit
  (72.8°E) contain no posterior position. The 23:30 orbit (≈47°E) is far west. No F15 orbit covered the 18:22–19:41
  northern box.

## 2. New observation epoch 1: F15 OLS scanned the whole posterior at 20:29–20:36 UTC
`f15_coverage.py` → `f15_coverage.json`. E02 LNAV/CTT/CTH samples were weighted by mode, and each was placed at its own
scan time. **Imaged posterior weight 0.9999.** Scan times 20:29:12–20:35:42 (median 20:33:02). Positions 16.6°S–5.8°N,
88.3–94.3°E. Off-nadir distance median 397 km, max 635 km. This epoch falls inside the 19:41–20:41 handshake gap,
about 10 min before the 20:41 arc, which E11 had marked as unobserved.

**Pixels examined** (`f15_fetch.py`, `f15_g1g2.py`, `f15_20140307_2006_overview.png`; window 22°S–10°N 82–102°E
at 30″, plus control orbits for 5, 6, 8 and 9 March):
* **G3 cloud context:** posterior positions at scan time have TIR DN 195/226/231 (5/50/95 %). Only **0.7 %** of the
  posterior weight is under cloud colder than 260 K, and 3.6 % is colder than 280 K. The aircraft's possible
  positions were almost all in clear sky or under low cloud.
* **G1 (pre-registered TIR young-contrail matched filter):** Zmin = −7.77 at 10.55°S 91.80°E (20:33:52, heading 192°).
  The flank gradient there is 33.6 DN, above the null's 95th percentile of 28.6, so it is a cloud edge (fails criterion c).
  **Shift-null p = 0.42: no detection.** **Injection power = 0** for contrails of ΔT 0.5–3 K at the 2.7 km pixel scale.
  The posterior-wide look-elsewhere null is dominated by cloud texture, so its p = 0.01 threshold sits near z ≈ −17.
* *Exploratory, not pre-registered* (`f15_g1_exploratory.py`): clear-segment-only null, sd 0.54 DN ≈ 0.25 K, covering
  56 % of the posterior weight. Zmin = −9.0 at 1.40°S 94.14°E, p = 0.31. Injection power is still 0 up to 3 K. The p = 0.01
  threshold corresponds to ≈ 4.5 K, while E11 expects 0.5–1.5 K. Without a precise position hypothesis, the gridded OLS
  TIR **cannot test the young-contrail hypothesis**. With a position known to ±10 km, the single-location threshold
  (z ≈ −4) would be about 1 K.
* **G2 (VIS point source, aircraft lights):** max z within 30 km of the posterior = 2.7, p = 1.0. No detection. The
  E11 expected SNR is ≲ 0.01.
* Incidental: short horizontal bright streaks in VIS near 0–2°N 88–93°E. These are probably lightning or scan
  artefacts. They are not at posterior positions and were not analysed further.

## 3. New observation epoch 2: NOAA-18 AVHRR (HRPT, 1.1 km) at 20:45–20:50 UTC
The BoM/IMOS GHRSST L3U per-pass archive on NCI THREDDS (`qm43`, reachable now) holds Australian-received HRPT passes.
Its per-pixel `sst_dtime` gives exact scan times (`avhrr_l3u_coverage.py`, `avhrr_g5.py`).
* **NOAA-18 descending pass 20:43–21:00 UTC: 36 % of the E02 posterior weight was inside the received swath at its
  scan time (20:44:56–20:49:59 UTC; 16.4°S–1.4°N, 89.2–94.6°E).** The positions lie near the west edge of the swath,
  so pixels there are degraded to roughly 3–6 km. E11 had NOAA/MetOp coverage at 0.0002, from MHS in IMERG; that
  figure is superseded for NOAA-18 AVHRR.
* **G5 (pre-registered):** the BoM cloud mask flags **no pixel** on any of the 3,491 15-km segments behind the imaged
  positions or in their flanks. D = 0, p = 1, so there is no detection. All imaged positions were clear sky. Caveat
  stated in advance: a young contrail narrower than about 1 km may not trip the mask. Only SST and the mask are
  public; there are no radiances.
* NOAA-19 19:15 UTC and NOAA-18 18:52 UTC passes: no posterior position and no part of the 2–9°N 88–97°E box inside
  the received swath. The 19:15 pass is received only south of 8°S. NOAA-19 17:26: no.
* This is the **best remaining imagery test of the 19:41–20:41 gap**. The raw HRPT/LAC L1B of this NOAA-18 orbit
  (channels 4/5 split window at 1.1 km) could support the same matched filter with about 4× finer pixels and a
  split-window contrail signature. See the escalations below.

## 4. Geostationary context (GridSat-B1, `gridsat_context.py`, G4 descriptive)
The frames at 18 and 21 UTC on 7 March and 00 UTC on 8 March have valid pixels over the whole box. Sources: Meteosat-7
(57°E) and MTSAT-1R (145°E). At 21 UTC, 13 % of the posterior was under cloud colder than 260 K (median 294 K). At 00 UTC
the posterior end region read 281–283 K (warm low cloud / Sc deck, consistent with E11), with no cold cloud. At 8 km
and 3-hourly sampling, nothing about the aircraft can be resolved. *Bug note:* GridSat's `valid_range` is stored in
physical units, so netCDF4-python masks about 99.9 % of pixels unless the data are unpacked manually.

## 5. Coverage / examination table
| source | coverage of aircraft positions confirmed? | observation recorded? | downloaded? | pixels examined? | result |
|---|---|---|---|---|---|
| DMSP F15 OLS TIR+VIS, orbit 20:06 | **yes**: 100 % of posterior, 20:29–20:36 | yes | yes (window + 4 control nights) | **yes** | G1 p = 0.42, G2 p = 1.0. No candidate. Contrail test has no power at the posterior scale |
| DMSP F15 OLS, orbits 18:25 / 21:48 / 23:30 | yes: **no** posterior or northern-box coverage | yes | samples only | n/a | — |
| NOAA-18 AVHRR L3U (HRPT), 20:43 | **yes**: 36 % of posterior, 20:45–20:50 | yes | yes | **yes** (SST + mask) | G5 D = 0, p = 1. Clear sky at every imaged position |
| NOAA-19 AVHRR L3U 17:26, 19:15; NOAA-18 18:52 | yes: **not** covered (reception or geometry) | yes | yes | coverage only | — |
| MetOp-A AVHRR L3U (3-min global granules) | not computed (night passes at ~15:30 and 22:30 UTC fall far west; day pass ~03:30 UTC on 8 Mar over ~87°E is inferred) | yes | no | no | not investigated |
| GridSat-B1 IR (Meteosat-7 / MTSAT-1R) 18, 21, 00 UTC | yes | yes | yes | **yes** (context) | cloud context only |
| SNPP VIIRS DNB 18:54 granule (EOG grid) | yes (E11/E12) | yes | yes (E12) | **yes (E12)** | candidate light reproduced, modest likelihood ratio (E12) |
| SNPP VIIRS I5/M-bands, Aqua MODIS 19:00–19:10 (night) | yes (E11) | yes | no (LAADS needs Earthdata; NCI u39 has VIIRS L1A only for Jan 2014 and Aqua night only from 2016) | no | not investigated (blocked) |
| Aqua MODIS L1B day, 8 Mar 07:20 granule (NCI u39) | yes: covers 27–48°S 85–118°E (GEO read) | yes | GEO only | no | not investigated (daytime, ≥ 7 h after the end; no identified signature) |
| DMSP F16 / F17 OLS (22:22 / 23:20) | yes (E13) | NCEI archive (unverified) | no | no | awaiting NOAA |
| F15 SSM/I (CSU FCDR) | yes | yes | yes | ephemeris only | used for timing; no aircraft mechanism at 25–70 km footprints |
| SSMIS F16/F17/F18, AMSR2 (CSU FCDR) | yes (E11/E13) | yes | no | no | not investigated (no physical mechanism at ≥ 5 km footprints) |
| GPM_MERGIR half-hourly geostationary IR | — | yes | no (Earthdata, 403) | no | blocked |
| Meteosat-7 IODC full-res, MTSAT-2 hourly (Kochi, Chiba), FY-2D (86.5°E) / FY-2E (NSMC), Kalpana-1 / INSAT-3D (MOSDAC), Dundee HRPT | — | yes (believed) | no | no | blocked hosts / accounts |
| PATMOS-x (GAC 0.1°) | — | yes | no | no | superseded by the HRPT L3U for NOAA-18 |

## 6. Status / classification
* **Established:** F15 OLS timing (two independent, validated methods). New timed observation epochs at
  20:29–20:36 (F15, whole posterior) and 20:45–20:50 (NOAA-18, 36 %), both clear sky at the posterior positions.
* **Negative / limiting:** no feature in F15 TIR/VIS or the NOAA-18 cloud mask. The available gridded products
  lack the power to detect a 0.5–1.5 K young contrail under posterior-wide look-elsewhere. These nulls do **not**
  exclude any position.
* **No candidate.** Nothing here is a discovery.

## 7. Reusable pieces for the NOAA F16/F17 delivery
`f15_timing_filename.py` (EOG nadir and ephemeris matching), `f15_timing_moon.py` (lunar-clock timing for any EOG OLS
file without ephemeris), `f15_coverage.py` (posterior → scan-time positions for any sun-synchronous ephemeris),
and `f15_g1g2.py` (segment matched filter, shift null, injection). These apply unchanged to raw F16/F17 OLS once
geolocated. Big files are in `data/cache/e14/` (gitignored).
