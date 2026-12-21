# E16: processing pipeline for the requested DMSP F16/F17 OLS orbits of 7 March 2014 (package `mh370ols/`)

**Status (2026-12-21):** the pipeline is built, pre-registered (`FREEZE.md`) and tested end to end on open stand-in
orbits and synthetic files. **No F16 or F17 data from 7 March 2014 exist here.** Every number below comes from a
TEST on other orbits or nights. None of it is a result about MH370.

## One-command use when NCEI delivers
```
python -m mh370ols inspect <file>                    # header / layout / plausibility diagnostics (do this first)
python -m mh370ols process <files...> --out runs/E16_f16f17   # full pre-registered pipeline
```
Inputs may be native NCEI OLS orbit files (OIS smooth; fine best-effort; .gz/.bz2/.xz/.zip/.tar/.Z unpacked), EOG-style
GeoTIFF layers (`F{ss}{YYYYMMDDHHMM}.night.OIS.{tir,vis,samples,flag,li}.co.tif`) or netCDF/HDF conversions.
Ephemeris comes first from the file. Otherwise `--ephem` is used, then `data/cache/dmsp_eph/f{sat}[_YYYYMMDD].cdf` (SPDF SSJ);
SSUSI SDR-disk is supported in code via `Ephemeris.from_ssusi`.
The run writes, per scene: `run_log.json` (time-stamped step log with the input file SHA-256s and the FREEZE SHA-256),
`*_tb.tif`, `*_linear_z.tif` (GeoTIFF; swaths carry GCPs), `*_census.geojson`, `*_S1_ranked_segments.geojson`,
`*_posterior_segments.geojson`, `*_S1_arrays.npz` (per-draw z, bins, null, soft-update factors), and `*_quicklook.png`.
Scenes that are not F16/F17 inside the 7 March target windows, and synthetic files, are labelled `TEST_` automatically.

## What the pipeline does (order fixed by FREEZE.md)
1. **Decode** (`formats/`): NGDC/NCEI archive layout reconstructed from the Unidata netCDF-Java DMSP IOSP (see
   FORMATS.md: ASCII header records + XDR scan records with time, ephemeris, scanner offset, gains, calibration,
   quality flags, 1465 visible + 1465 thermal bytes). EOG GeoTIFF and netCDF readers are included as well.
2. **Geolocate** (`geometry.py`): NGDC OLS scan model (sinusoidal scan angle, B/M constants per data type and satellite
   group) with per-scan ephemeris. The inverse is also implemented: point (at any altitude) → scan time, scan angle,
   and the parallax-projected apparent ground point. Checks: the coastline edge alignment (`coast.py`), and for grids the
   `samples`-layer residual.
3. **Calibrate** (`calib.py`): T = 190 K + DN·120/255, or the header offset/scale. Planck mixing for injections. A relative
   visible-radiance hook (Elvidge et al. 1999) needs the gain code from native files.
4. **Cloud classes** (`cloud.py`): thermal-only. Opaque high cloud is T < 245 K (unobservable). There are also local-uniformity and
   clear-sky-proxy classes.
5. **Detect** (`detect.py`): S1 segment trough filter; blind oriented line census (trough kernels, 12 orientations);
   E12-style visible point census.
6. **Rank and compare with the ensemble** (`ensemble.py`, `stats.py`): the E02 ensemble (2000 draws, mode-weighted, own FL)
   is projected into each pass. Each draw gets its scan time, its apparent position and a parallax-projected 60-s contrail
   locus. Draws are ranked by z. False-positive control has three layers: a 10,000 random-segment null in the same orbit,
   ±5° latitude band, ≥ 50 km from the posterior (normalisation); 1000 rigid translations of the whole posterior for the
   look-elsewhere-corrected p of G = max(−z); and the blind-census density as the descriptive false-positive rate.
7. **Injection–recovery before the target statistic** (`inject.py`, `stats.S1.injection_recovery`): contrails with
   width 0.1/0.3/1.0 km, τ 0.1–1.0 and T_c = 220 K, injected at the translated posterior segments. This gives d_j and the
   pre-registered "uninformative" decision.
8. **Exports** (`export.py`): GeoJSON, PNG and GeoTIFF.

Interfaces for other workstreams: any ensemble can be given as an npz (`t, lat, lon[, w, fl|alt_km]`;
`Ensemble.from_npz`). The engine can take the `weight_factor` array of `*_S1_arrays.npz` as an optional soft
likelihood layer. `detect.linear_census(..., backend='mh370detect')` would delegate to workstream B if it exposes
`line_filter_map`. Today `mh370detect` has `contrail_test` (km-based rotation controls) and `ols_degrade`, which are
complementary. E15's `run_ols16.py` measures *empirical* OLS detectability of real ADS-B aircraft on F16 2016. When it
reports, its measured rates should replace the model-based d_j in the §6 interpretation. That would be a deviation, logged.

## Relation to E14 (workstream A) and E15 (workstream B)
* Ephemeris: `Ephemeris.from_csu_fcdr` reads the CSU SSM/I-SSMIS FCDR spacecraft positions (F15–F18, any 2014 date;
  found by E14). `find_ephem` also picks up E14's `data/cache/e14/f{sat}_eph_20140307.npz`. This is a second timing and
  geolocation source next to SPDF SSJ. For F16/F17 the two should be cross-checked on the delivered orbit.
* E14's `li`-layer lunar fit recovers EOG pixel times to −108…+37 s. It is not used here, because the native files carry
  per-scan times.
* E14 G1/G2 (F15 7 March grid) found zero full-posterior power for 0.5–3 K contrails. That agrees with T3 below.
  FREEZE v2.1 therefore states before data that the expected outcome for smooth data is **UNINFORMATIVE**, and that
  a full-posterior null excludes nothing. It also adds S1-loc: pre-registered subsets of draws (`--subset`) with their
  own null, where ~1 K sensitivity is possible. A subset counts only if it is registered in FREEZE.md before the data are opened.

## TEST results (stand-ins; never results)
**T1 scan geometry vs EOG `samples` layer (residual in smooth samples, 5/50/95 %):** F16201003072133: -2.0, 0.0, 2.9 (n = 82674); F18201303071315: -0.9, 0.7, 4.4 (n = 85937)

**T2 native OIS writer → decoder round trip:** 99.994 % of 31558 pixels re-geolocate to the source grid within 0.5 K; endian big (XDR); synthetic files are auto-labelled TEST.

**T3 full S1 chain on stand-ins** (E02 ensemble moved rigidly under the test pass; z* = 99.5 % quantile of G under 1000 translations; P(detect) = fraction of injected contrails at translated posterior segments with −z ≥ z*):

| stand-in | sensitive / observed fraction | bin MAD (K) | z* | G (p) | posterior-mean d (τ 0.3, 0.1 km) |
|---|---|---|---|---|---|
| F18_201303071315_grid | 0.28 / 1.00 | 0.10, 0.13, 0.19, 0.33, 0.53 | 40.9 | 13.2 (0.224) | 0.000 |
| F16_201003071304_grid | 0.45 / 0.98 | 0.11, 0.22, 0.34, 0.46, 0.59 | 27.0 | 11.5 (0.141) | 0.000 |
| SYNTH_F16_2014_swath | 0.24 / 0.98 | 0.10, 0.10, 0.19, 0.35, 0.56 | 28.3 | 8.9 (0.401) | 0.000 |

Injection–recovery P(detect at z*) by width (km) × τ:

| stand-in | width | τ=0.1 | τ=0.2 | τ=0.3 | τ=0.5 | τ=1.0 | line ΔT at τ=1 (K) |
|---|---|---|---|---|---|---|---|
| F18_201303071315_grid | 0.1 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | -0.93 |
| F18_201303071315_grid | 0.3 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | -2.94 |
| F18_201303071315_grid | 1.0 | 0.00 | 0.00 | 0.11 | 0.43 | 0.60 | -10.65 |
| F16_201003071304_grid | 0.1 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | -0.85 |
| F16_201003071304_grid | 0.3 | 0.00 | 0.00 | 0.00 | 0.00 | 0.15 | -3.19 |
| F16_201003071304_grid | 1.0 | 0.00 | 0.11 | 0.13 | 0.28 | 0.50 | -11.42 |
| SYNTH_F16_2014_swath | 0.1 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | -0.90 |
| SYNTH_F16_2014_swath | 0.3 | 0.00 | 0.00 | 0.00 | 0.00 | 0.21 | -2.70 |
| SYNTH_F16_2014_swath | 1.0 | 0.00 | 0.18 | 0.31 | 0.46 | 0.60 | -9.68 |

**T4 generic injection (random 15 km segments; per-segment z vs the random null, no look-elsewhere):** P(z ≤ −5) [P(z ≤ −20)]; null false-alarm rates in the last column.

| background | w0.1 τ0.3 | w0.1 τ1 | w0.3 τ0.3 | w0.3 τ1 | w1 τ0.3 | w1 τ1 | null P(z≤−5) [P(z≤−20)] |
|---|---|---|---|---|---|---|---|
| F15_201403072006_corridor | 0.07 [0.00] | 0.42 [0.00] | 0.46 [0.00] | 0.94 [0.33] | 0.99 [0.41] | 1.00 [0.93] | 0.0183 [0.0010] |
| F16201603072118_corridor | 0.06 [0.00] | 0.34 [0.00] | 0.43 [0.00] | 0.87 [0.22] | 0.99 [0.41] | 1.00 [0.82] | 0.0130 [0.0008] |
| F16201703072042_corridor | 0.03 [0.00] | 0.42 [0.00] | 0.56 [0.00] | 0.97 [0.39] | 1.00 [0.49] | 1.00 [0.99] | 0.0064 [0.0000] |

**T5 visible point-source injection (F15 2014-03-07 corridor window, moon down; background DN median/99 % = 2, 5):** P(z ≥ 6) = 1 DN: 0.01, 2 DN: 0.04, 3 DN: 0.13, 5 DN: 0.17, 8 DN: 0.40, 12 DN: 0.99

**T6 negative-control census (F15, corridor box 84–104°E 36–6°S, best-covering orbit each night):** linear cold features (z ≤ −5) / visible points (z ≥ 6) per 10⁴ km²: 20140305 2038: 5.60 / 3.81; 20140306 2022: 5.41 / 2.69; 20140307 2006: 5.02 / 2.95; 20140308 1951: 4.09 / 2.42; 20140309 1935: 4.39 / 1.89

**CLI end-to-end on the synthetic native F16 2014 file** (true 2014 F16 geometry and E02 ensemble, F18 2013 background): G = 8.88, p = 0.401, z* = 28.3, sensitive fraction 0.24, decision `UNINFORMATIVE`; injection P(detect) w=1 km: τ0.1: 0.00, τ0.2: 0.11, τ0.3: 0.23, τ0.5: 0.40, τ1.0: 0.58; w=0.3 km: τ0.1: 0.00, τ0.2: 0.00, τ0.3: 0.00, τ0.5: 0.00, τ1.0: 0.22; w=0.1 km: all ≤ 0.00.

## Assumptions about the native format (see FORMATS.md for sources)
* The smooth OIS record layout is documented by Unidata code (grade D). It is verified only by our own writer/decoder
  round trip. No real NCEI file has been decoded.
* Fine (LF/TF, 0.55 km) files: the same 96-byte prefix is assumed, with offsets and sample counts from the header. The
  fine scan-model constants come from the Unidata code, which itself never applies them. Unvalidated.
* The delivery may be a different internal format (e.g. TeraScan TDF). Then `inspect` fails with a dump, and a decoder
  must be written once a file is in hand.

## What remains uncertain until real files arrive
1. Whether NCEI still holds **fine** TIR for these passes. The tests show smooth TIR has essentially no power for a
   100 m young contrail (see the TEST table). This is the single largest factor in whether the request can be informative.
2. Byte layout, compression, and the artificial-record/quality-flag semantics of the actual files.
3. The geolocation accuracy of NCEI's per-scan ephemeris ("ephemeris source: NORAD") over the corridor. It will be checked against
   Sumatra/Java/Cocos coasts if they are clear and in the swath. The posterior is 500–2000 km from those coasts.
4. The real cloud situation at 22:24 and 23:22 UTC. ERA5 (E11) suggests warm Sc decks in the south, which are favourable.
5. The contrail physics prior, P_form (E11: 0.29 = P(FL ≥ 380)), and the young-contrail width/τ. The FREEZE central case
   (0.1 km, τ 0.3) is conservative. Wider/older contrails are reported as sensitivities.

## Reproduce the tests
`python experiments/E16_ols_pipeline/run_tests.py [T1 ... T6]` → `tests_out/TEST_results.json`.
`python -m mh370ols process data/cache/ols_synth/SYNTH_F16_20140307_2215_bgF18_2013.OIS --out experiments/E16_ols_pipeline/tests_out/cli_synth_f16_2014 --n-null 300`
(the synthetic file is made by T2; it uses the true 2014 F16 geometry and an F18 2013 background).

## Provenance and hashes
* `FREEZE.md` sha256: `9b9a7bf88cb074441e3e1bbaaf3bdd6eac7408c04e2777ce48782793a2de812d`
* `mh370ols/` code (sorted *.py, path+content) sha256: `6d56f8d2e09ee7f42d68020e249fa7e7d92f197a5e22409e443256fe7a8cd5e9`
* `run_tests.py` sha256: `999d3432a45b3c9495447d871279d209f7acbe250d3df5eebe3f628b982a8dc1`
