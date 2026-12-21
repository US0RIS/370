# Engine models (core workstream)

Scope: `mh370engine/physics`, `mh370engine/traj`, `mh370engine/obs`, `mh370engine/evidence`. Everything here is either
read from a cited file or document, derived from such a source by a stated method, or labelled as an
**assumption**. Times are seconds since 2014-03-07T00:00Z; angles are degrees; altitudes are pressure altitudes (m)
unless stated otherwise.

## 1. Atmosphere (`physics/atmosphere.py`)

* **First run**: every cache below is built by `scripts/bootstrap_data.py` from public sources (see
  docs/engine/QUICKSTART.md); checksums in `data/bootstrap_manifest.json`.
* **Data**: ERA5 pressure-level subsets in `data/cache/era5_{u,v,t,z}_2014030{7,8}.nc` (hourly 15-23 Z on 7 Mar and
  0-2 Z on 8 Mar, 27 levels 100-1000 hPa, 25N-50S, 55-125E) packed into one float32 cube
  `data/cache/era5_cube_f32.npz` (time 12 x level 27 x lat 245 x lon 137 x {u, v, T, z}; lat -46..15, lon 78..112,
  0.25 deg; 174 MB). Build: `python scripts/bootstrap_data.py` (downloads the subsets from the public
  NSF-NCAR mirror `nsf-ncar-era5.s3.amazonaws.com` by HTTP range requests: one global hour is one HDF5 chunk, so
  ~3.0 GB are transferred for ~180 MB of subsets).
* **Lookup**: quadrilinear (time, ln p, lat, lon), Numba. Verified identical (max |diff| ~1e-13) to
  `src/flight.Wind` (scipy RegularGridInterpolator in ln p): `tests/core/test_physics.py`.
* **Outside the cube**: ISA temperature, zero wind, flag `ATM_OUTSIDE` (propagator flag `FLAG_ATM_OUTSIDE`).
  Pressures outside 100-1000 hPa are clamped (`ATM_VCLAMP`).
* **Geometric height** (for BTO/BFO/VIIRS): ERA5 geopotential at the aircraft's pressure, converted with
  `geometric_from_geopotential`; below 500 m the pressure altitude is used. The geoid undulation (MSL vs WGS-84,
  |N| < ~110 m here) is ignored (< 1 us BTO, < 0.1 km VIIRS).
* **Limitations**: ERA5 hourly, 0.25 deg; no turbulence or sub-grid wind; no ensemble spread (a wind-bias nuisance
  `wind_bias_u/v` exists in the propagator, default 0).

## 2. Magnetic declination (`physics/magvar.py`)

IGRF-13 via `ppigrf` for 2014-03-08 at 10 km on a 1-deg grid (60S-30N, 50-130E), bilinear. Identical to
`src/flight.Declination`. Used by CMT/CMH legs (magnetic = true - declination). Limitation: no secular variation
within the night (negligible), no crustal anomalies.

## 3. Boeing 777-200ER performance (`physics/b777.py`, `physics/fuel.py`)

* **Speeds**: TAS = M a(T); CAS<->Mach by the subsonic compressible pitot formula (ISA pressure at the pressure
  altitude). MMO 0.87, VMO 330 KCAS, max operating altitude 43,100 ft (Boeing 777 limits; FCOM-level values).
* **Where the tables come from on a fresh machine** (decision 2026-12-21): the Boeing-derived grids are **not** in
  git (they are B. Ulich's transcriptions, partly of confidential FPPM pages; we do not redistribute the values).
  `scripts/bootstrap_data.py` downloads the public workbook *9M-MRO Fuel Model V5.6* from a commit-pinned public
  copy (`raw.githubusercontent.com/gmkf7vfyfb-web/flight-mh370-revisited/ea0d1ae/...`, the copy recorded in
  `registry/access_log.md`; the repository's provenance records no URL for Ulich's own original posting), refuses it unless its SHA-256 is
  `a45373a2...f75a3`, and extracts `data/cache/fuel/tables.json` locally with openpyxl (same procedure as
  `experiments/E09_fuel_model/extract_tables.py`; the canonical SHA-256 of the extracted tables is checked against
  `data/bootstrap_manifest.json`). Because a stable, checksum-verifiable public URL exists, no fitted coefficients
  are committed either (option 2 of the decision, kept in reserve: commit only the derived log-polynomial
  coefficients and envelope, and parametric LRC/holding-Mach fits). Risk: if that public copy disappears, a fresh
  clone cannot build the fuel tables; the bootstrap then stops with a clear error, and option 2 would be needed.
* **Fuel flow**: port of E09 `FuelModel` (Boeing-derived FPPM tables for 9M-MRO: LRC, M0.84 and holding grids;
  log-polynomial in weight/delta and Mach, ISA-deviation correction kT = 0.03 per K-equivalent as in E09).
  Total = 2 engines x table flow x (1 + PDA). **PDA** (performance degradation) nuisance: 1.5 % +- 1 % (E09/Boeing
  assumption; the ACARS cruise check C4 gives obs/pred 1.026 at PDA 0). Equality with E09 to 1e-9 is tested.
* **E09 audit findings (carried over, not fixed in E09)**: (1) leave-one-table-out for the LRC grid has mean log
  residual -0.51 (the model cannot extrapolate to the LRC table when it is withheld: the three grids are not
  redundant; in-sample rms 0.0075 is the relevant figure only inside the convex hull of the tables); (2) Mach > 0.86
  is outside the fitted domain (Boeing Table 4 rows at M0.861/0.867 are excluded from C2); (3) the holding grid
  needs the documented /1.05 factor; (4) the Factual Information Table 1.6E column "GWT (Kg)" is in **lb**
  (480,600 lb = 217,996 kg; ZFW 174,369 kg + FOB 43,800 kg = 218,169 kg, 0.08 % apart: FQIS resolution).
* **Validation reproduced** (`tests/core/test_physics.py`): C3 (Boeing App. 1.6E Table 3 segments 17:07-18:28):
  arc-1 fuel equals E09's 33,564 kg vs Boeing 33,524 kg; C2 (Table 4 endurance from arc 1, 14 in-domain rows): rms
  0.243 h (E09 value).
* **Climb/descent**: potential-energy increment W g vs / (eta LHV) with eta = 0.30 (assumption), idle floor
  600 kg/h/engine x sqrt(delta) in descent (assumption).
* **Mass at 17:07** (ACARS): FOB 43,800 kg, ZFW 174,369 kg (Factual 2015, load sheet). **Default start state at
  18:22:12**: fuel = Boeing SIR App. 1.6E Table 3 end of segment 4, 75,425 lb = 34,212 kg, prior sigma 350 kg
  (assumption covering the unknown speed/altitude profile across the peninsula).
* **Schedules/limits**: LRC Mach vs (W, FL) and holding Mach from the dense FPPM grids; ceiling = highest FL with a
  valid LRC fuel-flow entry + 500 ft (capped FL431); max rate of climb = clip(300 + 25 (ceiling - FL), 0, 3000) fpm
  (**assumption**, shape only); minimum speed = holding Mach - 0.05 (approximation; flag only); buffet margin = the
  E09 envelope margin (cruise grids) < -0.02 (flag only). Max bank 25 deg (autopilot), 35 deg flagged invalid
  before MEFE.
* **Turns**: coordinated, rate = g tan(phi)/TAS, radius = TAS^2/(g tan(phi)) (13.67 km at 250 m/s, 25 deg).
* **Engine flameout order** (tier 2): first flameout when fuel <= `eof_imbalance` (0-500 kg prior; the Factual notes
  the right engine used more fuel), then single-engine drift-down to `oei_fl` (FL290, ATSB 2015 OEI glide case) at
  `oei_vs` (1.5 m/s), Mach -> holding Mach, fuel flow x `oei_ff_factor` (0.9-1.1, assumption). MEFE at fuel 0.

## 4. End-of-flight family (`physics/eof.py`)

After MEFE (tier >= 1), per-particle nuisance parameters:

| family | description | parameters (prior) | sources |
|---|---|---|---|
| 0 uncontrolled | wings level for `eof_t_wl` (default 40 s, prior 10-90 s), then a roll (left with p = 0.7) at `eof_roll_rate` (default 0.8, prior 0.5-1.5 deg/s) up to `eof_bank_max` (35-70 deg); descent rate ramps from glide (L/D 17) to `eof_vs_max` (15,000-25,000 fpm) over `eof_vs_tau` (30-120 s) | as listed | SIR 2018 (Boeing sims: gentle left roll, end within ~10 NM), ATSB 2016 (BFO-consistent runs within 15 NM, some airborne 20 min), Holland 2017 (descent 3,900-14,800 fpm at 00:19:29 and 14,800-25,300 fpm at 00:19:37) |
| 1 controlled glide | wings level on heading at MEFE + `eof_glide_dpsi` (N(0, 30 deg)), CAS `eof_glide_kcas` (220-270 kt), descent TAS/L-D with L/D N(17, 1) in [15, 19] | as listed | ATSB 2015 (120 NM from FL350 two-engine-out glide; 90 NM OEI from FL290), ATSB 2017 (L/D ~17, 2.8 NM per 1000 ft) |

Log-on delay (MEFE -> 00:19:29 log-on): U(100, 240) s (APU start ~1 min + SDU boot ~1-2 min 40 s; SIR 2018,
ATSB 2015); APU endurance ~14 min (SIR 2018). Range after MEFE is therefore not a fixed number. Family 0, measured
with the propagator from FL360 at Mach 0.77 in the preset-B winds: the defaults (used by presets A-G, where the EOF
parameters are not sampled) end 19.8 km (10.7 NM) from the MEFE point, 169 s after MEFE; the prior (preset H) gives
7-36 km (3.7-19.7 NM, 2.5-97.5 %, median 22 km), 136-235 s. Targets: SIR 2018 s.1.6 (Boeing/MAS simulator, no
intervention: end of flight 'within a 100 nm2 box that extended 10 nm beyond fuel exhaustion and 10 nm to the left')
and ATSB 2015 (BEA upset cases: 'all the impact points occurred within 20 NM from the point at which the emergency
began and, in the majority of cases, within 10 NM'); ATSB 2016 (runs consistent with the 00:19 BFOs impacted within
15 NM of the arc; up to ~21 NM rearwards). Before 2026-12-21 the defaults gave 36.8 km (19.9 NM) and the prior a median
of 42 km (61 % beyond 20 NM), which contradicted the 'few to ~20 km' stated here (found by E21); the defaults and
prior were retuned to the envelope above (tests/core/test_eof.py). Family 1 reaches up to ~200 km from FL350. **Limitation**: no flight-dynamics model (phugoid, flaperon
flutter, ditching attempt); the family is a parametrised envelope of the published simulation summaries, not a
simulation.

## 5. Propagator (`traj/propagator.py`, `LegPropagator`)

* Leg program (`api.Leg`): lateral LNAV (great circle with optional `offset`, 45-deg intercept within 2 NM), CTT,
  CMT, CTH, CMH, WPT (MEKAR, IGARI default table), HOLD (right-hand racetrack, 90 s legs); speed MACH, CAS, LRC
  (multiplier of LRC Mach); altitude target with |vs| (climb limited by the max climb rate).
* Integration: particle-major Numba kernel, explicit midpoint (RK2) with a lagged predictor (one atmosphere lookup
  per step), fixed step `dt` = 10 s truncated at every leg end, output time, first flameout and MEFE (events exact).
  Positions on a sphere (R = 6,371,008.8 m). Mach changes rate-limited to 0.0015/s (assumption). Turns at the leg
  bank, direction forced by `turn_dir` until first capture.
* Cost controls: atmosphere re-sampled every 2nd step (`atm_every=2`; 20 m endpoint change after 4 h), fuel flow
  every 6th step and immediately after any altitude/engine change (~4 kg after 4 h), limits every 18th step and at
  every leg change. dt convergence: dt 10 s vs 2 s (atm_every=1) endpoint after 5.4 h differs < 0.5 km (test).
* Outputs: `StateHistory` incl. `t_exhaust` (MEFE), `t_impact`, `t_flameout1`, `flags`, `valid`, `why`.
* Validity flags: MMO (+0.005), VMO (+3 kt), above ceiling (+500 ft), bank > 35 deg, bad input, altitude < 0 before
  MEFE are invalid by default; envelope, minimum speed, climb-limited, outside-ERA5, tier-0, impact, MEFE are
  informational.
* Backward propagation (ADR-13 `direction = -1`) is **not implemented** (`supports_backward = False`).
* **Benchmark** (4 threads, Xeon 2.1 GHz, machine shared with other agents' jobs; `python -m mh370engine.traj.bench
  20000 7 4` and the scratch single-mode bench): mixed-mode scenario 7.3e4 (tier 0), 9.7e4 (tier 1), 9.3e4 (tier 2)
  particle-hours/s; single-mode tier 1: CTT/MACH 1.3e5, CTH 1.6e5, CTT/LRC 1.1e5, LNAV 7e4 particle-h/s. **Below the
  2e5 target** (by 1.5-3x). A batch-lockstep variant was ~2x slower in Numba. The cost is dominated by the
  4-D atmosphere interpolation and great-circle trigonometry per 10-s step.

## 6. Satcom (`obs/satcom.py`, `obs/satcom_models.py`)

Port of `src/satcom.py` (equality to 1e-6 us / Hz tested). BTO = 2/c (|r_s - r_a| + |r_s - r_GES|) + bias
(-495,679 us, ATSB); BFO = up-Doppler + AES compensation (nominal satellite 0N 64.5E, horizontal velocity) -
f_down/c d|r_s - r_GES|/dt + (df_sat + df_AFC)(t) (ATSB Table 4, linear) + 150 Hz (+ nuisance `bfo_bias`,
prior N(0, 2 Hz): assumption). Ephemeris: ATSB Table 4, cubic Hermite. E01 regression reproduced: in-flight BTO
residuals -21 +- 19 us with E01's KLIA bias (-495,659 us); -1 us with the ATSB bias.

* `bto`: Normal(value - pred; sigma), sigma 29 us (R1200), 43 us (corrected anomalous R1200 log-on bursts,
  N x 7820 us), 62 us (R600, -4600 us). Values in the registry are already corrected (raw and correction in meta).
* `bfo`: single values sigma 7 Hz. Series (18:28:10 T-channel, 18:40 and 23:14 C-channel calls) reduced to the mean
  residual with variance sigma^2/n_eff + afc_sigma^2 (n_eff 1 for 18:28:10, 2 for the calls; afc_sigma 3 Hz for
  the interpolation of df_sat + df_AFC; reasons in the registry notes).
* `bfo_logon` (00:19:29/37): Holland 2017 warm-up offset U[17,136] / U[17,130] Hz + N(0, 4.3 Hz) noise (default
  diag; Hypothesis 2 = bounds [0,0]).
* E05 reproduced with the engine: the sensitivity.py best fit flown as a leg program gives chi2_satcom 3.32
  (E05: 3.33) and pixel miss 0.85 km with the exact projection (E05: 0.39 km with a flat 37.4-deg shift).

## 7. VIIRS (`obs/viirs.py`)

Exact line-of-sight projection of the 3-D aircraft position (ERA5 geometric height) onto the WGS-84 ellipsoid from
the Suomi NPP position. **TLE not obtained** (CelesTrak blocked, Space-Track needs credentials, HF mirror gated;
`scripts/fetch_snpp_tle.py`). The satellite position is built from the published geometry: view zenith 37.4 deg,
azimuth ~98 deg, range ~1049 km. Inconsistencies documented: implied satellite height 861 km vs ~830 km nominal;
published 9.3 km shift at FL380 vs 8.83 km exact (h tan 37.4 = 8.88 km). Likelihood (ADR-10):
(1 - p0) p_det N2(x_pix - P; sigma) + p0 (1 - p_det) rho_bg with sigma 0.93 km/axis (+ gs x 0.5 s along track),
p0 0.5, p_det 0.75 (assumption from 2/2 earlier detections), rho_bg 1.1e-4 km^-2 (from "1 in 6 patches of ~22 km").
The VNP02DNB granule in `data/cache/viirs/` is an Earthdata login HTML page, not data.

## 8. Coverage (`obs/coverage.py`)

Layers on a 0.01-deg grid (lat -45..-18, lon 78..110), each with a provenance class and POD (see CONSTRAINTS.md):
native 0.005-deg raster -> closing of isolated single-cell holes (the 200 m minimum gap is below the 450 m cell) ->
covered fraction -> Gaussian convolution with the impact-to-seabed kernel sigma = sqrt(2^2 + 0.3^2) km -> P(miss) =
1 - POD C_conv at the impact point. `coverage_gaps_geojson(obs)` gives the weakly-covered edge/hole cells as a UI
layer. Limitations: POD uniform per layer (in reality terrain-dependent), layers independent, traced 2018 polygons
have 1-2 km edge accuracy, AIS-derived 2025-26 footprints are approximate.

## 9. Debris

Registered (41 finds, `data/raw/docs/debris_finds_gmkf.csv`), mode off. `DebrisModel` raises NotImplementedError
unless off: **no drift likelihood is implemented and no drift probabilities are invented.**
