# E02 — Independent BTO/BFO path ensemble, 19:41 → 00:19 UTC

**Model.** Constant autopilot mode from a start point on the 19:41 BTO arc: LNAV great circle (LNAV),
constant true track (CTT), constant magnetic track (CMT, IGRF-13 declination), constant true heading
(CTH), constant magnetic heading (CMH). Constant Mach and pressure altitude; TAS from ERA5 temperature;
4-D ERA5 winds (hourly, 0.25°, log-p interpolation); RK2, 120 s steps. Parameters (uniform priors):
start latitude on arc (−12…12°), bearing/track/heading (120–240°), Mach (0.70–0.86), FL (250–430),
19:41 BTO error (±60 µs, σ 29).

**Measurements.** BTO 20:41, 21:41, 22:41, 00:11 (R1200, σ 29 µs); 00:19:29 R600 (18,400 µs after the
−4,600 µs log-on correction, σ 62); 00:19:37 (18,380 µs after the −4×7,820 µs anomaly correction, σ 43).
BFO 19:41, 20:41, 21:41, 22:41, 00:11 (σ 7 Hz), plus optionally 23:14 C-channel (AFC term
interpolated). The final two BFOs (descent) are excluded. Bias values from ATSB, reproduced in E01.

**Inference.** Population Monte Carlo (5 rounds; Student-t mixture proposals with a 10 % defensive
uniform; 100k–200k samples per round), giving importance-weighted posteriors and the prior-averaged
likelihood (evidence) per mode. Code: `ensemble.py`, `combine.py`; outputs in `out/`.

## Results

| mode | χ²_min (13 meas) | log Z | median end lat (95 %) | best Mach / FL |
|---|---|---|---|---|
| LNAV | 7.6 | −15.2 | −37.0 (−40.1, −32.1) | 0.837 / 387 |
| CTT | 8.6 | −15.6 | −36.0 (−39.4, −30.4) | 0.828 / 389 |
| CTH | 9.1 | −17.7 | −38.6 (−40.9, −37.1) | 0.758 / 430 |
| CMT | 21.9 | −23.6 | −25.2 (−30.4, −22.9) | 0.754 / 269 |
| CMH | 27.3 | −29.3 | −24.9 (−26.5, −23.0) | 0.737 / 250 |

(Without the 23:14 BFO: LNAV/CTT/CTH χ²_min 5.6/6.6/5.2; ranking unchanged.)

**Evidence-weighted mixture** (LNAV 56 %, CTT 39 %, CTH 5 %; magnetic modes < 0.01 %): end point at
00:19:29 **median 36.8°S, 90.4°E; 68 % 38.6–34.3°S; 95 % 40.1–30.9°S**. 85 % of the mass lies at
33–39.3°S, 7.6 % north of 33°S, 7.6 % south of 39.3°S. Without 23:14: median 38.0°S.
Map: `figures/E02_path_ensemble_map.png`.

**Interpretation and limits.**
* With SATCOM and winds alone, constant-true-direction autopilot modes are strongly preferred, and they
  point to the southern end of the arc. Magnetic modes are disfavoured by a Bayes factor of > 10³.
* **No fuel model yet.** The best LNAV/CTT solutions need M ≈ 0.83–0.84 at FL390–410 for 4.6 h. Fuel
  endurance (exhaustion ≈ 00:17) is known to favour slower, more northerly solutions; adding a fuel
  likelihood is backlog item B1. Until then, the latitude posterior is **conditional on no fuel
  constraint** and is biased south.
* The pre-19:41 route, the descent after 00:19 (±~15–30 km across-arc), debris drift and the negative
  search results are not yet folded in. The ±25–40 NM swath searched along 33–39°S in 2014–17 covers
  most of this posterior; a search-coverage likelihood (AusSeabed footprints) is backlog item B2.
* This reproduces the well-known result that pure BTO/BFO + constant-mode fits favour ~35–39°S (cf.
  DSTG 2016, ATSB 2017). It is a validated baseline for testing new observations, not a new location.
