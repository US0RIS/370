# MH370 Constrained Trajectory Reconstruction Engine: architecture and decision record

Package: `mh370engine/` (Python 3.11+). Started 2026-12-21. This file is the binding interface contract between
workstreams. Change it only by appending an ADR entry.

## Layout
```
mh370engine/
  api.py              # shared dataclasses + protocols (the contract; see below)
  evidence/           # registry.yaml (versioned), loader, Observation dataclass, modes
  physics/            # atmosphere (ERA5 cache), b777 performance (drag/thrust/fuel), autopilot modes, turns, EOF
  obs/                # observation models -> likelihood terms: radar, satcom (BTO/BFO/log-on), viirs, coverage, debris
  traj/               # trajectory parameterisation (leg programs), vectorised propagator, state histories
  solver/             # arc-bridging SMC, parallel-tempering MCMC, DE feasibility search, niching, RJ moves
  analysis/           # contradiction analysis (deletion filter / IIS, minimal relaxation), ranking, Pareto, diagnostics
  runtime/            # experiment configs, SQLite store, checkpoint/resume, worker pool, resource limits, CLI
  server/             # FastAPI REST + WebSocket live feed
  ui/                 # static web app (MapLibre GL + uPlot), vendored, no internet needed
  validation/         # synthetic truths, blind recovery tests, adversarial tests, benchmarks
configs/experiments/  # presets A–H (YAML)
tests/                # pytest
launch.bat, launch.ps1, launch.sh
```

## Core decisions (ADR)

**ADR-1: Hybrid discrete-continuous trajectory representation ("leg programs").** A trajectory is a start state
(18:22:12 radar fix ± uncertainty, or an earlier anchor) plus an ordered list of *legs*. Each leg has a lateral mode
(LNAV great-circle / CTT / CMT / CTH / CMH / waypoint / offset / hold), its parameter, a speed mode (constant Mach,
constant CAS, LRC schedule), a target pressure altitude with a climb/descent rate, and an end time. Turns between legs
are coordinated turns at a bank angle (default 25° autopilot, configurable up to 35° manual). Complexity = number of
legs plus discrete changes; the prior penalises it (geometric, configurable). This keeps every trajectory physically
flyable by construction. "General manual" trajectories are long sequences of short legs with bounded bank, rate and
acceleration.

**ADR-2: Arc-bridging sequential Monte Carlo as the primary sampler.** The observation times (radar 18:22, BTO/BFO
18:25–18:28, 18:40 call, the VIIRS time 18:55:37, the arcs at 19:41, 20:41, 21:41, 22:41, 23:14 call, 00:11, 00:19)
split the flight into stages. Particles = partial trajectories. At each stage, propagate to the next observation
time with leg births and deaths (reversible-jump-style manoeuvre proposals: no change, single course change, speed or
altitude change), weight by that stage's likelihood with *adaptive tempering* (the next temperature is chosen so the
effective sample size stays ≥ 50 %), resample, then run MCMC rejuvenation moves on the full path history. Hard
constraints act as indicator likelihoods at the stage where they become evaluable, so inadmissible particles die
early. This is the main defence against "billions of inadmissible samples". The BTO arcs are used as guide surfaces
for *proposals*: optional speed or heading adjustments that steer a particle to reach the next arc band. The proposal
density is included in the weights, so posterior correctness is kept.

**ADR-3: Feasibility search is separate from inference.** Differential evolution and CMA-ES over leg parameters with
penalty and slack formulations find feasible points in strict presets (A, G) and the minimal-relaxation problems. Their
hit frequencies are never reported as probabilities. Posterior statements come only from SMC/PT, with ESS and
R-hat-style diagnostics across independent runs.

**ADR-4: Diversity.** Trajectories are clustered into families: (number of legs, lateral-mode sequence, end-latitude
band, ±turn direction). SMC resampling is stratified per family, with a minimum particle quota, so no family is lost
early. Families that die out are recorded with the stage and the constraint that killed them.

**ADR-5: Constraint modes.** Every observation has mode ∈ {hard, prob, diag, off}. A hard constraint is a likelihood
of 0 or 1 at a stated tolerance (default 3σ, configurable). Prob is the full log-likelihood. Diag is computed and
stored but not used. Off is skipped. Correlated evidence is grouped: e.g. the two R600/R1200 log-on BTOs share one
correction-model term, and the BFO bias has a per-flight random offset with a declared prior. The `depends_on` field
blocks double counting; the registry loader refuses to activate an observation together with its derived duplicate.

**ADR-6: Physics fidelity tiers.** Tier 0: kinematic (TAS from Mach and ERA5 T, ERA5 wind, coordinated turns). Tier
1: adds mass and fuel burn from the E09 corrected-parameter fuel model (Boeing-derived tables, PDA uncertainty) with
fuel-exhaustion timing. Tier 2: adds end-of-flight dynamics (engine flameout order, APU, descent and spiral models
parametrised from the published Boeing simulations in ATSB 2017) and the impact-to-seabed offset. SMC runs at Tier 1;
final candidates are re-verified at Tier 2.

**ADR-7: Compute.** NumPy-vectorised over particles (shape (N,)). Wind and temperature come from a pre-built compact
ERA5 cube (float32, 0.25°, levels 150–400 hPa, hourly, 7–8 Mar 2014), interpolated by fast trilinear lookup with
Numba. GPU: optional `xp` backend (CuPy) behind a single module (`mh370engine/xp.py`). It is used only if a benchmark
shows a win at N ≥ 1e5 particles; the propagator is memory-bandwidth-bound, so a GPU win is plausible on an RTX 5080.
This is to be measured, not assumed. Parallelism: multiprocessing worker per independent SMC replica or experiment
(Windows-safe `spawn`).

**ADR-8: Persistence.** One SQLite database per workspace (`runs/mh370.sqlite`, WAL mode): `experiments`, `runs`,
`stages`, `particles` (compressed parameter vectors), `trajectories` (retained candidates with full state history as
compressed npz blobs), `events`, `checkpoints`. Checkpoints are written every N stages or T minutes (atomic file
rename), so a run resumes after a crash or reboot from the last checkpoint with the RNG state restored. Seeds are
explicit.

**ADR-9: Search coverage as layers with provenance class.** Each coverage layer has a class (confirmed_sonar /
nominal_boundary / traced_derived / estimated / known_gap / low_pod) and a POD model (value or distribution).
Raster artefacts: gaps narrower than a configurable minimum (default 200 m, the ATSB debris-field scale) and
isolated single-cell holes are closed morphologically before use. The impact-to-seabed debris footprint is a
distribution (default: offset ~N(0, 2 km) + field radius 0.1–0.5 km), so exclusion uses the *convolved* coverage,
which prevents exploitation of sub-km artefacts.

**ADR-10: VIIRS observation model.** Inputs: raw pixel lat/lon, scan time (18:55:37 ± 0.5 s; each scan takes 1.779 s),
satellite position from the Suomi NPP TLE, line of sight. The likelihood of an aircraft state at time t is a
Gaussian in the image plane after projecting the aircraft's 3-D position along the line of sight to the ellipsoid
(parallax handled exactly, with no fixed 9.3 km shift). σ = pixel footprint (≈ 0.75 km, both directions as projected
at 37.4° view zenith) ⊕ geolocation error (≈ 0.4 km) ⊕ the two-pixel split. A mixture with an "unrelated" component
p0 is configurable (default p0 = 0.5, a prior on "not MH370"). The likelihood then becomes
(1 − p0)·L_hit + p0·L_bg, where L_bg = the chance that the aircraft was *not detected* given it passed by. The
detectability model (lights on, geometry) is a configurable nuisance.

**ADR-11: Contradiction analysis.** (a) Deletion filter over constraint groups to find a minimal infeasible subset
(IIS-style), with each feasibility test run as a budgeted DE+SMC search. Results are labelled "no solution found
within budget B" unless it is an analytic result (e.g. a speed bound violated by great-circle distance over elapsed
time; reachability sets computed conservatively). (b) Minimal relaxation: add slack variables per group and minimise
the weighted slack. (c) Per-observation residual attribution. Four-level verdict vocabulary: `not_found`,
`not_found_in_model_class`, `numerically_infeasible` (with search-completeness diagnostics), `proved_infeasible`.

**ADR-12: UI.** A local web app served by FastAPI at http://127.0.0.1:8370. The map uses MapLibre GL JS (vendored)
with offline vector layers (Natural Earth coastlines; bathymetry from GEBCO where obtainable, otherwise ETOPO1 via a
documented download script). Plots use uPlot. A WebSocket streams new particles and candidates. All controls map to
the experiment YAML schema; the UI never runs science itself.

## Contract (mh370engine/api.py)
See the file. Workstreams must implement or consume exactly these types:
`Observation`, `ConstraintMode`, `Leg`, `TrajectoryParams` (batched), `StateHistory` (batched arrays),
`ObservationModel.loglik(states, obs) -> (logL[N], residuals dict)`, `Propagator.propagate(params, t_grid) -> StateHistory`,
`Experiment` (YAML schema), `Store` (DB API).

**ADR-13 (appended 2026-12-21, solver workstream): optional backward propagation.** `TrajectoryParams` gains an
optional field `direction: int = 1`. With `direction = -1` the program starts at `t0` (e.g. a 7th-arc point at
00:19) and is integrated backwards in time; leg `t_end` values decrease, the last real leg has `t_end = -inf` and
padded legs have `t_end = +inf` (in both directions a leg is skipped if its end time has already passed when it would
start). Leg fields keep their *physical* forward-time meaning (a CTT leg with track 180° means the aircraft flew
south; going backwards the position moves north). Fuel increases going backwards. A propagator that supports this
sets the attribute `supports_backward = True`; one that does not must raise on `direction != 1`. The solver then
falls back to its tier-0 kinematic reverse integrator for proposals only, and re-verifies every backward or
meet-in-the-middle candidate forwards with the real propagator before it is reported.

**ADR-14 (appended 2026-12-21, core workstream): optional fields for offsets and end-of-flight outputs.**
`Leg` gains `offset: Any = 0.0` (LNAV lateral offset in metres, + right of the great circle; ignored by other lateral
modes). `StateHistory` gains three optional per-particle outputs: `t_impact` (time pressure altitude reached 0 after
MEFE, NaN if none in the window), `t_flameout1` (first engine flameout, tier 2, NaN if none) and `flags` (int64 bit
flags `FLAG_*` of `mh370engine/traj/propagator.py`; `valid` is derived from them with the propagator's invalid
mask). All default to 0 / None, so existing producers and consumers are unaffected. The core propagator
(`LegPropagator`) sets `supports_backward = False` and raises `NotImplementedError` for `direction = -1` (ADR-13).
Evidence-kind convention (registry): observations that must not be swept in by kind-wide experiment rules carry their
own kinds (`radar_position_alt`, `bto_uncalibrated`, `bfo_warmup`, `bfo_logon`, `fuel_derived`, `coverage_outline`);
the evidence class (measurement/derived/interpretation/assumption) is in `meta.evidence_class`, and coverage layers
keep their ADR-9 provenance class in `meta.class`.
