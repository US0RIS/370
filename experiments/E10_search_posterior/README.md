# E10 — Search posterior: SATCOM × fuel × end-of-flight × negative seabed searches

**Question.** Combining the BTO/BFO path model (E02), the fuel-exhaustion likelihood (E09), an explicit end-of-flight
model and every seabed search whose coverage can be reconstructed (2014–17, 2018, 2025–26), where is the remaining
probability, and how much does that answer depend on each assumption?

## Data and provenance

| layer | source | area on our grid | grade |
|---|---|---|---|
| `p2` 2014–17 Phase 2 sonar | E08 union of AusSeabed L3 5 m mosaics (`s3://ausseabed-public-bathymetry`), primary | 123,657 km² (published ≈120,000) | A |
| `bf14` Bluefin-21 2014 | geojson from `gmkf7vfyfb-web/flight-mh370-revisited` (ATSB-published area) | 771 km² | B/C |
| `oi18` Ocean Infinity 2018 covered seabed | traced from the shaded "area covered" maps of the Malaysian MOT *Operational Search Updates* #10 and #18 (2018) by `lilani-dk/mh370-open-search-map` (commit 140d63d; method, georeferencing residuals 0.1–0.4 km, edge accuracy 1–2 km, and source-PDF SHA-256s in `data/raw/search_coverage/lilani-dk_oi-2018-traced_PROVENANCE.md`). We could not re-fetch the source PDFs (web.archive.org/mh370.gov.my blocked) | 104,091 km² (reported 106,200 by 27 May 2018; OI "over 112,000" incl. transits/extras) | C (primary maps, third-party tracing) |
| `oi18u` Site 4 north, reported but not mapped | same | 3,180 km² | C |
| `oi18c` 2018 outer outline (variant) | MH370-CAPTION KML tracing (via the gmkf7vfyfb repo); 96 % of `oi18` lies inside it — two independent tracings agree | 149,004 km² outline | C |
| `oi25` 2025–26 Armada "probably searched" | AIS-derived footprint (lilani-dk; from MH370-CAPTION hourly AIS); reported 7,571 km² | 7,517 km² | C− |
| slope | AusSeabed 150 m bathymetry (eCat 100315) at overview ×4 (~0.5 km), `fetch_bathy.py`; covers 100 % of `p2`, 76 % of `oi18` | — | A (but coarse) |

`oi26` (Dec 2026, 1,011 km²) was rasterised but not used (ongoing; area ~0.1 % of posterior mass scale).
SHA-256 of every file: `data/raw/SHA256SUMS`.

## Method
1. `sample.py` — two-stage adaptive importance sampling of each autopilot mode's parameters (start latitude on the
   19:41 arc, track/heading, Mach, FL, 19:41 BTO error) with the **E02 likelihood unchanged** (`satlike.py`) times
   the E09 fuel likelihood (and 8 fuel-prior variants evaluated on the same samples). 52–53 k samples for LNAV/CTT,
   joint ESS 13–15 k; CMT 30 k (ESS 7 k); CTH 27 k (ESS 233: kinematically excluded); CMH 14 k.
   Check: log Z_SATCOM reproduces E02 (LNAV −15.06 vs −15.2; CTT −15.42 vs −15.6; CMT −23.3 vs −23.6).
2. `fold.py` — mode weights ∝ prior × Z(SATCOM×fuel); resampled 00:19:29 end points; descent displacement:
   **A unpiloted** (along-track U(−20,+10) NM, cross-track N(−3, 8) NM, left-biased; Boeing simulator box 10 NM
   ahead/10 NM left of the flame-out point, which lies ~2–3 min before 00:19:29) vs **B piloted glide** (uniform
   direction, U(0,125) NM; Boeing driftdown 0.0034 NM/ft). Prior weight of B: 0.10 (variants 0, 0.25, 0.5).
3. Negative evidence, with **geographic coverage c and conditional detection probability POD kept separate**:
   P(not found | x) = Π_layers [1 − c_l(x)·f_l·POD_l·g(slope(x))], g = 1 below 8°, linear to r_steep at ≥20°.
   Base: Phase 2 POD_flat 0.92 (ATSB 2017: >95 % in high-confidence coverage, 70 % in lower-probability-of-detection
   areas, 0 % in holidays, which concentrate in steep terrain), r_steep 0.7; OI 2018 POD 0.90, completeness f 0.97
   (tracing vs reported area), r_steep 0.8; Site-4-unmapped f 0.5; 2025–26 POD 0.9 × f 0.8 (AIS footprint).
   Searches treated as independent. All variants in `fold.py:VARIANTS`.

## Results (BASE; full table `out/sensitivity.csv`, `out/sensitivity_table.md`; figure `figures/E10_posterior.png`)

* Mode weights after fuel: LNAV 0.53, CTT 0.47, CTH < 0.001, CMT < 0.001 (without fuel: LNAV 0.56, CTT 0.39, CTH 0.05).
* Impact latitude **before** the search null: median 36.05°S, 68 % 37.8–33.7°S, 95 % 39.0–30.9°S.
  **94 %** of this mass lies inside some searched layer.
* **Posterior predictive probability that all searches miss, given the model: 0.14** (range over variants 0.09–0.32).
  The model class and the null result are in tension at roughly this level.
* **After** the null: median 35.9°S, 68 % 38.0–33.2°S, 95 % 39.8–29.9°S. Of the remaining mass, **61 % is inside
  searched coverage (i.e. requires a detection failure)**, 33 % is the glide scenario beyond the searched width
  (glide share rises from 10 % to 37 %: the null is a Bayes factor ≈5 for "glided"), and only **5.5 % is unpiloted
  impact outside all coverage** (mostly south of 39.5°S and west of 84°E). `out/breakdown_BASE.json`.
* 1° latitude marginal: `out/latitude_marginal_BASE.csv` (post: 38–37°S 0.155, 37–36°S 0.168, 36–35°S 0.157,
  35–34°S 0.122, 34–33°S 0.087, 33–32°S 0.065; north of 30°S 0.026).

### Sensitivity (ranges across variants; each row changes one assumption)

| variant | post median | post 95 % | P(null ∣ model) | post in coverage (missed) | post S of 39.5°S | post 33–25°S |
|---|---|---|---|---|---|---|
| BASE | 35.9°S | 39.8–29.9 | 0.14 | 0.61 | 0.05 | 0.15 |
| no fuel likelihood | 37.7°S | 41.0–30.9 | 0.19 | 0.43 | **0.31** | 0.08 |
| fuel b = 0.99 / 1.03 | 36.0 / 36.0 | ≈39.8–30.0 | 0.14 | 0.61 | 0.06 | 0.13–0.15 |
| fuel: Boeing 17:07–18:28 path only | 35.9 | 39.8–29.8 | 0.14 | 0.61 | 0.05 | 0.15 |
| fuel sigmas doubled | 36.1 | 39.9–30.2 | 0.14 | 0.60 | 0.06 | 0.13 |
| 18:28–19:41 cruise / slow | 36.2 / 35.7 | 39.9–30.1 / 39.5–29.8 | 0.14 | 0.60–0.63 | 0.03–0.07 | 0.13–0.16 |
| without 23:14 BFO | 37.1 | 40.1–31.4 | 0.15 | 0.56 | 0.13 | 0.07 |
| mode prior: LNAV only / magnetic ×10 / true only | 36.3 / 35.9 / 35.9 | 39.9–31.2 / 39.8–29.5 | 0.14 | 0.59–0.61 | 0.05–0.08 | 0.10–0.15 |
| glide weight 0 / 0.25 / 0.5 | 36.0 / 35.9 / 35.9 | ≈39.8–29.6…30.2 | 0.10 / 0.21 / 0.32 | 0.91 / 0.39 / 0.23 | 0.04–0.05 | 0.14–0.15 |
| POD 0.80 / 0.97 (both campaigns) | 36.0 / 35.9 | 39.6–30.5 / 39.9–29.5 | 0.25 / 0.10 | 0.78 / 0.41 | 0.03 / 0.08 | 0.12 / 0.15 |
| steep-slope factor 0.3 / no slope effect | 35.9 / 36.0 | ≈39.8–30.0 | 0.15 / 0.14 | 0.63 / 0.59 | 0.05 | 0.15 |
| **no 2018 coverage** | **34.0°S** | 39.6–28.9 | 0.25 | 0.28 | 0.03 | **0.38** |
| 2018 = CAPTION outline × 0.85 | 36.0 | 39.8–29.7 | 0.14 | 0.60 | 0.05 | 0.21 |
| no 2025–26 coverage | 35.9 | 39.8–30.0 | 0.15 | 0.60 | 0.05 | 0.14 |
| no search at all | 36.05 | 39.0–30.9 | 1 | 0 | 0.01 | 0.10 |

**Robust across variants:** post-null median 34.0–37.7°S (35.7–37.1°S when both the 2018 coverage and the fuel likelihood are included), 95 % interval
never narrower than ~10° of latitude; P(null | model) 0.09–0.32. **Most influential assumptions:** whether the 2018
coverage is included (moves the median 1.9°), the fuel likelihood (removes most of the far-southern tail: 31 % → 5 %
south of 39.5°S), the 23:14 BFO (1.2°), the glide weight and POD (they decide whether the residual mass is "missed
inside coverage" or "glided outside it", 23–91 %), not the fuel-model details (≤0.3°).

**VIIRS-pixel end point** (E05, 37.36°S 89.53°E): posterior mass within 30 NM falls from 0.107 to 0.065 after the null
(0.022–0.099 across variants); 100 % of the 30-NM disc is inside 2014–17 coverage (E08), so this location now
requires a detection failure or a long glide.

## Status
**Quantified, assumption-explicit posterior; no new location.** The update from the negative searches is driven mostly
by assumptions with no data behind them (POD outside Phase 2, glide prior, independence of searches). This is a
reconstruction, not an independent geographic observation.

## Strongest objections
1. **Model class.** Constant Mach/FL and a single autopilot mode from 19:41, no turns after 19:41, BFO σ = 7 Hz.
   P(null | model) ≈ 0.14 says this class plus near-arc impact is itself questionable; mass "missed inside coverage"
   (61 %) is not a recommendation to re-search unless detection failure is independently plausible there.
2. **OI 2018 coverage is a third-party tracing of low-resolution government maps** (gaps < few km invisible), and
   no POD has been published for OI's AUV data. The 2025–26 layer is an AIS proxy.
3. **POD and slope.** POD values are priors (Phase 2 anchored to ATSB 2017 §"sonar coverage"; others assumed);
   slope is evaluated at ~0.5 km, which smooths the sub-kilometre relief that causes sonar shadows.
4. **Descent model** is a parametric stand-in for the Boeing/ATSB simulator results and the final BFO descent; the
   glide weight is a pure prior and the null pushes mass into it.
5. **Debris drift not used**: no ocean-current reanalysis is reachable (BRAN/HYCOM/OSCAR blocked); a drift likelihood
   built from secondary CSIRO conclusions would not be independent of their model choices. Not included.
6. Searches are treated as independent detection trials; correlated failure modes (e.g. a debris field that is
   intrinsically hard to see) would make the null less informative.

## Reproduce
```
python3 experiments/E10_search_posterior/fetch_bathy.py      # -> data/cache/bathy (gitignored)
python3 experiments/E10_search_posterior/coverage_layers.py
experiments/E10_search_posterior/run_all.sh                  # ~1 h on 4 cores; importance samples -> data/cache/e10_is/ (gitignored, ~60 MB)
python3 experiments/E10_search_posterior/fold.py
python3 experiments/E10_search_posterior/breakdown.py
python3 experiments/E10_search_posterior/viirs_fuel_check.py
```
