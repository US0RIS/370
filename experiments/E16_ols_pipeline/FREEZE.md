# E16 pre-registration: DMSP F16/F17 OLS orbits of 7 March 2014 (frozen 2026-12-21, before any F16/F17 data exist here)

**Status when frozen.** NOAA NCEI has not delivered any F16 or F17 OLS data. No pixel of F16 or F17 for 7 March 2014
has been seen by this project. Before freezing, the author of this file had opened only the open World Bank / EOG
F15 orbit `F15201403072006.night.OIS` as summary value lists of a 200 × 150 overview read over 85–100°E, 35–15°S
(the `tir`, `vis`, `samples` and `flag` layers). No image was rendered, and no detector or statistic was run on it.
The F15 orbit is **not** covered by this freeze as a target. Its UTC timing is unresolved (E13). It is used only as a
pipeline test and negative-control background (§7).

This file **refines E11 FREEZE F2** and does not relax it. Where F2 is silent, this file decides. Where the two
differ, the stricter rule applies. F2's family-wise level, p < 0.01, is kept.

## 1. Data that are in scope
* **F16** orbit with ascending node near 21:28 UTC, 7 Mar 2014. The target pass is 22:15–22:35 UTC.
* **F17** orbit with ascending node near 22:24 UTC. The target pass is 23:15–23:35 UTC.
* Each orbit may come as smooth (OLS LS/TS, 2.7 km, 1465 samples/scan) and/or fine (LF/TF, 0.55 km, 7322 samples) data.
  **The primary resolution is fine TIR if it covers ≥ 50 % of the posterior segments (§3). Otherwise it is smooth TIR.**
  The other resolution is secondary. It is reported, but it does not count toward the decision.
* If NCEI delivers any other orbit (for example F18, F15 or another night), it is used as a negative control only (§6).

## 2. Fixed preprocessing (code: `mh370ols/`, version hashed in `experiments/E16_ols_pipeline/README.md`)
1. **Thermal calibration:** T = offset + scale·DN. The header `thermal offset` / `thermal scale` are used when present.
   Otherwise T = 190 K + DN·(120/255) K. No other recalibration is done.
2. **Geolocation:** per-scan ephemeris in the file, using the NGDC OLS scan model (`mh370ols/geometry.py`, after the
   Unidata DMSPiosp/GeolocateOLS implementation). If the file has no ephemeris, SPDF SSJ 1-s ephemeris
   (`data/cache/dmsp_eph/f16.cdf`, `f17.cdf`) is used.
   **Coastline check before any target look:** the TIR land/sea edge is compared with Natural Earth 10 m coasts and
   islands inside the delivered orbit (Sumatra, Java, Cocos, Christmas Island, W Australia, whichever lie in the
   swath). If the median edge offset is > 1 pixel, one along-track time offset and one cross-track scanner offset are
   fitted to the coast edges **only**, and then applied. The fit uses no pixels within 300 km of any posterior segment.
3. **Opaque high cloud:** a pixel with T < 245 K counts as unobservable (a contrail cannot be seen against it).
   A segment is **valid** only if ≥ 60 % of its pixels and ≥ 60 % of its flank pixels are observable and are not flagged bad
   (scan quality flag ≠ 0 or artificial record).
   Invalid segments are reported as "not observed". They are never counted as non-detections.

## 3. The posterior segments (the hypotheses being tested)
* **Ensemble:** E02 path samples `experiments/E02_path_ensemble/out/{LNAV,CTT,CTH}_samples.npz` (the "with2314" set),
  mixed by mode weights from `combined_summary.json` (LNAV 0.5641, CTT 0.3883, CTH 0.0475). The total is 2000 draws, seed 0.
  FL is each sample's own FL (column 3 of `X`). The position between handshakes is interpolated linearly in lat/lon.
  This is the same rule E13 `passes.py` used.
* For each draw j and satellite: the **scan time** t_s,j is the root of the along-track condition for the aircraft
  position at FL_j. The **apparent ground position** comes from extending the satellite→aircraft line of sight
  to the ellipsoid (full parallax correction).
* The **segment** is the contrail locus behind the aircraft, at aircraft positions t_s,j − a for a ∈ [0, 60] s
  (≈15 km), each point projected with its own parallax. Wind drift (≤ 2 km in 60 s) is not modelled. It is absorbed
  by testing lateral offsets of −1, 0 and +1 pixel and keeping the most negative filter value. **The same max is
  applied in every null.**

## 4. Statistics
### S1 (primary): young-contrail matched filter (implements F2)
* Filter value (v2, trough): t = max(c − L, c − R). Here c is the mean T sampled along the segment line (bilinear
  interpolation, ≤ 0.5-native-pixel step). L and R are the mean T of the parallel flank lines on each side, at 2, 3 and
  4 native pixels. Observable pixels only. A contrail colder than **both** flanks gives t < 0. A cloud-edge step does not.
* **Sensitivity cut (v2):** a segment counts toward G only if its flank standard deviation is ≤ 1.0 K. Noisier
  segments (broken cloud, edges) are "observed with insufficient sensitivity". They are reported, but they are not
  tested, and they get d_j = 0 in §6.
* **Per-segment normalisation:** 10,000 random segments in the same orbit and resolution. Each has its length and
  image orientation drawn from the posterior segments. Each is placed uniformly over valid pixels in the latitude band
  spanned by the posterior segments ±5°, at least 50 km from every posterior segment. The sensitive random segments are
  split into 5 bins by quintile of their flank standard deviation.
  z_j = (t_j − median_bin) / max(0.1 K, 1.4826·MAD_bin), where bin is the bin of segment j.
* **Global statistic:** G = max over valid draws j of (−z_j). It is the maximum over the posterior, so the look-elsewhere
  effect over the posterior is built in. The posterior weights enter through the 2000-draw sampling.
* **Null of G:** 1000 rigid translations of the whole set of posterior segments in image space. The along-track shift
  is uniform in ±(300…1500) km. The cross-track shift is uniform, kept inside the swath. A translation is accepted only if
  ≥ 50 % of the translated segments are *observed* (coverage criterion of §2.3). The sensitivity cut is then applied
  per segment, exactly as for the target. p = (1 + #{G_null ≥ G}) / (1 + N_null).
* **Decision (S1):** for each satellite separately, p < 0.005 makes a **candidate**. This is Bonferroni over F16 and
  F17 at a family-wise level of 0.01. If both satellites have p < 0.005, they are reported jointly. A candidate is never a
  "detection of MH370" until the §5 checks pass and an independent confirmation exists.

### S2 (secondary): joint F16 + F17 kinematic coincidence
J = max_j min(−z_j^F16, −z_j^F17), over the same draw j in both passes, 58 min apart. Its null is independent
translations in the two orbits, 1000 pairs. A result with p_J < 0.01 is reported as "kinematically consistent pair". It is
not decisive on its own. ERA5 says P(persistent) = 0, so the two contrails would be different contrails formed by the
same aircraft.

### S3 (secondary): visible point source at the apparent aircraft position
In the OLS night visible (PMT) channel: z of the brightest pixel within 1 pixel of each apparent position, against the
local 41 × 41-pixel median and MAD (the E12 census detector). Threshold: z ≥ 6 **and** the look-elsewhere p < 0.01 from
the same translation null. The prior expectation is null, since E11 gives SNR ≲ 0.01. Any hit must be checked against
fishing and ship lights on 5, 6, 8 and 9 March (persistence) before it is interpreted.

### S4 (descriptive only): blind census
All linear cold features (oriented matched filter, length 6 pixels, z ≤ −5) and all point sources (z ≥ 6) in the whole
delivered orbit are listed in GeoJSON. **The census is not used for inference about MH370.** Its density outside the
corridor is the empirical false-positive rate quoted next to any S1–S3 result.

## 5. Checks on any S1 candidate (fixed now; failure of any one demotes the candidate to "unexplained feature")
1. Orientation: the cold linear feature's image orientation is within ±30° of the posterior segment's orientation.
2. It is not a cloud edge. The two flanks differ by < 2·MAD (one-sided cold "trough", not a step).
3. It is not a scan artefact. The feature is not confined to ≤ 2 scan lines along the scan direction, and no bad-quality scan flag lies within ±3 lines.
4. Exclusivity: no other linear feature with the same or stronger z within 100 km has a similar orientation (a field of
   ordinary contrails or cirrus streaks would make the candidate non-specific).
5. The candidate's implied FL is ≥ 340. A contrail requires formation (E03: formation only at about FL ≥ 380 near 22:24).
   A candidate attached to a draw with FL < 360 is flagged as physically disfavoured, not rejected.

## 6. What counts as a null, and what a null means
* **Null:** p ≥ 0.005 for S1 in a satellite with ≥ 50 % of the draws' segments valid.
* **Before the target statistic is computed**, the pipeline runs injection–recovery in the delivered orbit
  (`mh370ols.inject`). It injects synthetic contrails (width 100 m, length 15 km, optical depth τ ∈ {0.1, 0.2, 0.3, 0.5,
  1.0}, T_contrail 220 K) at the posterior segments translated by the same random shifts as the G null. τ is the
  effective 11-µm absorption optical depth (emissivity 1 − e^−τ), the convention of the E11 SNR estimate.
  The pixel response is a Gaussian with FWHM = native resolution. The result is requantised to 8-bit DN. This gives the
  per-draw detection probability d_j(τ) at the threshold z* = the 99.5 % quantile of G_null.
  d_j is evaluated per background-heterogeneity bin (the §4 S1 quintiles) and assigned to each draw by its own bin.
  Invalid segments get d_j = 0.
* **Interpretation of a null:** each draw's weight is multiplied by (1 − P_form,j·d_j), with τ = 0.3 as the central
  value (0.1 and 1.0 as bounds). P_form,j is the E11 `contrail_along.py` formation indicator for draw j (overall 0.29).
  The result is reported as a **soft likelihood layer** for the engine. It is never used as a hard exclusion.
* Secondary sensitivities (reported, not decisive): widths 0.3 km and 1.0 km at the same τ grid, which represent older
  (1–5 min) short-lived contrails.
* **Uninformative:** if the posterior-weighted mean of d_j(0.3) at width 0.1 km is < 0.2, the orbit is declared *uninformative* for S1.
  An uninformative orbit is not reported as "negative".
* A null result in S3 is reported as expected (E11) and carries no weight.

### Expected outcome, stated before data (v2.1)
The E16 stand-in tests (README) and E14 G1/G2 on the F15 7 March grid agree. Smooth or gridded TIR has essentially **no
power** at the central case (0.1 km, τ ≤ 1) once the look-elsewhere correction over the full posterior is applied. The
z* found was 28–41, against injected median z of −2 to −6. E14 reports zero power for 0.5–3 K contrails over the full
posterior, and ~1 K only for a single fixed location. **The pre-registered expectation for smooth data is therefore
UNINFORMATIVE (§6). A full-posterior null from smooth data excludes nothing and must not be reported as negative evidence.**
Only fine (0.55 km) TIR, or a contrail ≥ ~0.3–1 km wide (an older short-lived contrail), can give an informative S1.

### S1-loc (secondary, conditional): fixed-hypothesis tests
The S1 statistic can be evaluated on a pre-named subset of draws only, e.g. a route family from the engine or
the trajectories through the E12 VIIRS candidate. It has its own translation null. The look-elsewhere set is then only
that subset, which can give ~1 K sensitivity (E14). **Any such subset must be appended to this file, with its
defining rule and the draw indices or file hash, before the F16/F17 data are opened.** None is registered as of v2.1.
A result is reported as conditional on that hypothesis and never as a posterior-wide statement.

## 7. Tests that are not results
The pipeline is exercised on open orbits only as **tests**. These are F15 2014-03-07 20:06 and other F15 2014 nights,
F16 2010, F16 2016–2017 and F18 2013. All outputs are labelled `TEST` in file names and metadata. No statement about
MH370 is ever drawn from them. The F15 7 March orbit becomes a target only if its timing is independently established.
It would then need its own amendment to this freeze, written before S1 is computed on it.

## 8. Pre-data revision history (no F16/F17 data existed at any revision)
* v1 (2026-12-21 07:57 UTC, sha256 9acf08ed…): first version.
* v1.1 (2026-12-21 ~08:20 UTC): the injection model was specified (τ is the 11-µm absorption optical depth, Gaussian
  pixel response, requantisation), and d_j was made per bin.
* v2 (2026-12-21, this version): the S1 filter was changed from the plain mean difference to the trough form. The flank-std
  sensitivity cut, 5 bins and the 0.1 K MAD floor were added. **Reason:** pipeline tests on the open F18 2013-03-07 13:15
  orbit, a stand-in in the same season and region (TEST, §7), showed that with v1 the G null was dominated by
  cloud-edge steps and quantisation-limited MAD (z* ≈ 44 for 50 translations). The test then had no power even for
  1 km-wide contrails. In the same revision, translation acceptance was changed from "≥ 50 % sensitive" to "≥ 50 %
  observed". This keeps the null's tested fraction comparable to the target's, which a cloudy target would otherwise bias. Only test
  orbits and synthetic files were used to make these changes.

* v2.1 (2026-12-21): the "expected outcome" paragraph and S1-loc were added after the E14 G1/G2 results were relayed
  (F15 grid, zero full-posterior power). This adds no data and changes no threshold.

## 9. Deviations after data arrive
Any change after data arrive is appended below, with the date and reason, and the S1 result is reported both
with and without the change.

(none)

## Amendment v2.2: S1-loc subset registered (2026-12-21, before any F16/F17 data exist)
**Subset VR1, "the E12 VIIRS candidate is MH370".** Defined by `s1loc/build_viirs_route_subset.py`, deterministic with seed 370:
- Start at the parallax-corrected candidate at 18:55:37 UTC.
- Single CTT/LNAV mode, track 182–194°, M0.76–0.84, FL250–410, ERA5 winds.
- Weighted by the 19:41–00:19 SATCOM likelihood (E02 observation set). The subset keeps draws with χ² ≤ χ²min + 11.07.
- 4,000 draws, 34 kept, ESS 12.

| Pass | lat 95 % | lon 95 % |
|---|---|---|
| F16 22:26 | 23.2–22.3°S | 90.7–91.6°E |
| F17 23:24 | 30.9–29.8°S | 89.6–90.9°E |

Files and hashes:
- `s1loc/viirs_route_ensemble.npz`, sha256 `db2d54e942291464e78fdb72073b0d2e0da5fd72c72c47c110993e18562b0bd3`
- `s1loc/subset_all.npy`, sha256 `f179b4cd669e1d21ae4b272b87bb750480ba30b320fef8e23164444e40cecfcb`

Run with `python -m mh370ols process <files> --ensemble experiments/E16_ols_pipeline/s1loc/viirs_route_ensemble.npz --subset experiments/E16_ols_pipeline/s1loc/subset_all.npy`.
All S1 thresholds, the translation null and the decision rules are those of v2.1, unchanged. The result is reported only as conditional on VR1.
No other S1-loc subset may be added after the data are opened.
