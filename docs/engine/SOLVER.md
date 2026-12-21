# Solver, analysis and runtime: algorithms, correctness and diagnostics

Code: `mh370engine/solver/`, `mh370engine/analysis/`, `mh370engine/runtime/`. Tests: `tests/solver/`, `tests/runtime/`.
Binding decisions: ARCHITECTURE.md ADR-1..13. The solver talks to the core only via `api.py`
(`Propagator.propagate`, `ObservationModel.loglik`, `Observation`, `TrajectoryParams`, `StateHistory`).

## 1. Parameterisation and prior (`solver/program.py`)

A trajectory is a **leg program**: start state at the fixed time `t0` (lat, lon, alt, track, fuel; mass is either
independent or `mass = fuel + ZFW` via `fuel_plus_ref`), an initial leg `leg0` (lateral mode + parameter, speed mode
+ parameter, target altitude, vertical speed, bank, turn direction), and up to `max_events` **change events**. An
event at elapsed time τ overwrites part of the active leg: `course` (lateral parameter + bank), `mode` (lateral mode +
parameter + bank), `speed` (speed mode + parameter), `alt` (target altitude + vertical speed). `to_params` turns this
into the `api.Leg` list (E+1 legs; padded legs follow the api.py/ADR-13 convention).

Prior, all components independent:
* start, leg0 and nuisance fields: the distributions in the config (`normal`, `truncnormal`, `uniform`, `angle`,
  `fixed`, `bernoulli`); anchors (`{anchor: OBS-ID}`) and core constants (`core_ref`) are resolved by the runtime;
* event times: a homogeneous Poisson process of rate λ = `changes_per_hour` on [0, T], truncated at `max_events`
  in total. Its density is λ^k e^{−λT}/C. **Complexity prior**: a geometric penalty ρ^k on a Poisson process of rate
  λ₀ is again a Poisson process, of rate ρλ₀, so `changes_per_hour` is the single complexity knob (preset E uses 0.1/h);
* event type ~ Categorical(`change_types`); event values are absolute draws from type-specific priors (not relative
  to the previous leg). This makes reversible-jump births exact draws from the prior.

The Poisson process is **memoryless**. Given the events before τ_s, the events after τ_s are again a truncated
Poisson process (`sample_events_in`, with an exact truncated-Poisson count). The SMC uses this to regenerate the
future exactly.

Prior assumptions in the presets (`configs/experiments/_base_mh370.yaml`), all stated there: radar-fix position
σ = 2 NM; cruise altitude U(FL295, FL410); initial track 270–330°; lateral modes LNAV/CTT/CTH/CMT/CMH with equal
weight; Mach U(0.70, 0.86) or LRC × U(0.97, 1.03); 0.5 changes/h; bank 25°; fuel at 18:22 and ZFW from
`physics/b777.py` (core constants with their documented sources). Measurements come only from the evidence registry.

## 2. Arc-bridging SMC (`solver/smc.py`; ADR-2, ADR-4)

The observation times define the stages. Observations within `merge_window` share a stage. Time-free constraints
(coverage, fuel, debris) form a final stage at `t_end`, because they need the whole path including the descent. The
target sequence over the **full** program θ is

    π_{s,φ}(θ) ∝ p(θ) · Π_{r<s} L_r(θ) · 1_hard,s(θ) · L_s^prob(θ)^φ ,   φ: 0 → 1 .

Each stage runs these units of work, which are also the checkpoint units:

1. **extend**: regenerate all events after τ_{s−1} from the prior conditional. Under π_{s−1,1} the future is
   distributed exactly as under the prior, because no earlier likelihood depends on it. So this is an exact Gibbs
   step and the weights do not change. *Leg births/deaths in the new segment come from this regeneration.*
   *Arc-guided option* (`guided: true`): draw K futures from the prior, choose one with probability ∝ g_k, where
   g = L_s^β · 1_hard,s, and multiply the weight by mean_k(g_k)/g_selected. This is the multiple-try/random-weight
   proper weighting: E[w·h(x_sel)] = E_prior[h]. It requires g > 0 on supp(π_s), which holds because g contains only
   the stage's own indicator and a positive power of its likelihood. The resulting logZ increment is included.
2. **hard**: the indicator constraints (and physics validity) that become evaluable at this stage. The incremental
   weight is the indicator. *Hard-constraint annealing* (`hard_annealing`, default on): when the models give
   residuals, the stage's hard constraints are introduced through nested sets {max_o z_o/tol_o ≤ c_j}, with c_j
   decreasing to 1. Each c_j is chosen so that a fraction `ess_target` of the weight survives, and MCMC runs under
   each relaxed target (subset simulation). The sets are nested, so the incremental weight is an indicator and
   Σ W·1 estimates Z_{c_j}/Z_{c_{j−1}} without bias. Without annealing, a hard constraint with tiny prior volume
   kills every particle at once. Assumption: the model's HARD rule equals z ≤ tol (the api.py convention).
   If every particle is still inadmissible, a rescue redraws the futures (guided) up to `rescue_attempts` times.
   After that the run ends with `no_admissible_particles` and the per-constraint kill fractions. **No posterior or
   least-bad solution is reported**: the verdict is `not_found`, and the feasibility/contradiction steps take over.
3. **temper**: φ increments chosen by bisection so that the conditional ESS
   CESS = (Σ W_i w_i)² / Σ W_i w_i² ≥ `ess_target`·N (Zhou, Johansen & Aston 2016; correct for non-uniform W).
   Then W ← W·L^Δφ and logZ += log Σ W_i w_i. If ESS < `resample_threshold`·N, family-stratified resampling.
   Always followed by `n_mcmc` MH moves under π_{s,φ}; with `n_mcmc_max` > `n_mcmc`, moves continue until the median
   particle has made `min_moves` accepted moves (or `n_mcmc_max` moves were made).

**Stratification by autopilot mode** (`stratify: lat_mode`, on in the presets since 2026-12-21). The population is
split into one sub-population per leg0 lateral mode m (LNAV, CTT, CMT, CTH, CMH; N/K particles each, the mode label
fixed and never redrawn). Each stratum runs the same stage/temper sequence with its own normalised weights and its
own evidence estimate Ẑ_m (starting at the prior mode probability p(m)); resampling happens inside a stratum, the
tempering increment is the largest one that keeps every live stratum's relative CESS ≥ `ess_target`, and the global
weights are W_i = W_{m,i} Ẑ_m / Σ_m Ẑ_m, with Ẑ = Σ_m Ẑ_m (unbiased as a sum of unbiased estimates). Slots of a stratum
that dies go to the live ones at the next resampling. Why: the modes are well-separated in parameter space (a
CTT and a CMT path with the same parameter drift apart by the declination change), MCMC cannot switch between them,
and in a single population whichever mode happened to be better placed after the middle arcs took all the mass
("rich get richer" through resampling): replicas ended in different modes with almost disjoint family
distributions. With strata, mass moves between modes only through the Ẑ_m estimates. `test_stratified_smc_*`
check the combined evidence against brute force and the stratum masses against the prior when the likelihood
ignores the mode. The per-stratum evidence is in `smc.strata` and in each stage record.

**Fuel lookahead guide** (`fuel_lookahead: true`, on in the presets since 2026-12-21). The 00:19:29 log-on requires
main-engine fuel exhaustion 100–240 s earlier, which depends on the fuel burned over the whole flight, but it only
enters at the 00:19 stage. Without help the middle stages keep paths whose speed/altitude profile cannot reach 00:17
with the fuel on board, and the 00:19 stage keeps a tiny, poorly explored fraction of them (replica-to-replica
evidence differences of 2–15 nats arose at that one stage). The guide G_s(θ) = P(MEFE in the log-on window | state
at the stage time) multiplies the intermediate target of every stage before the log-on stage
(`obs.kinematic_models.LogonLookaheadModel`: fuel F and mass M at t_s, burn rate r over the last 30 min, fuel flow ∝
mass, t̂ = t_s + (M/r)·ln(M/(M−F)), σ = √(10² + (κ·H_h·H)²) s with horizon H = t̂ − t_s and κ = `lookahead_kappa` = 0.02 per hour, matching the
spread of actual/predicted measured on posterior paths: 2 % at 1–1.6 h, 5 % at 2.6 h, 8 % at 4.6 h, 10 % at 5.6 h;
a constant 8 % made the guide loose at 1 h and then nearly exact at 00:11, which moved the bottleneck to that stage). Stage s carries G_s; the next stage's tempered
increment divides it out (`mcmc.Target`: G_{s−1} sits in "done" and is subtracted from "cur"), and the log-on and
final stages carry none, so the final target and Ẑ are exactly those without the guide; G only redistributes
particles earlier (twisted SMC). `test_guides_telescope_and_leave_evidence_unchanged` checks Ẑ against brute force
with a deliberately misplaced guide.

**Evidence**: Ẑ = Π (normalised incremental weights) is unbiased for Z, so log Ẑ is slightly biased low. Poor mixing
makes it low and variable. The tests check it against brute-force prior importance sampling, both unguided and
guided. **Family evidence**: Z_f = Ẑ · M_f, where M_f is the final posterior mass of family f.

**Rejuvenation stopping rule** (`min_jump`, on in preset B since 2026-12-21). After the `n_mcmc` sweeps of a
tempering step, sweeps continue (up to `n_mcmc_max`) until the median live particle has accumulated a standardised
squared jump Σ_sweeps Σ_k (Δx_k/sd_k)² ≥ `min_jump`, where x = (lat, lon, ground speed, altitude, fuel) of the state at
the stage time and sd_k is the weighted sd of x_k inside the particle's stratum at the start of the step (rejected
moves contribute 0, so this is the acceptance-weighted move distance). `min_jump: 1` means the median particle has
moved about one posterior sd away from where resampling put it, i.e. the resampled duplicates have separated. The
rule only decides how many π-invariant sweeps are made, from a median over the whole population (like
`min_moves`), so its dependence on any one particle is O(1/N) (the usual adaptive-SMC argument); the brute-force
evidence tests are re-run with it on.
`late_stages`/`late_n_mcmc`/`late_n_mcmc_max`/`late_min_moves`/`late_min_jump` give the last stages their own
settings (off by default: the measurements below show the error is not made in the last stages).
`strata_alloc: sqrt_mass` (off by default) resamples stratum m to a floor of `strata_min_frac`·N plus a share
∝ √(current stratum mass); the count only decides how many particles represent a stratum, so the estimator is unchanged
(`test_stratified_smc_with_sqrt_mass_allocation_and_jump_rule_keeps_evidence_and_mode_weights`). It is not used in the
presets because on preset B the stratum masses reverse at 00:11 (the modes that lead at 23:14 are not the ones that
lead at the end), so starving the trailing strata in the middle stages would hurt.

**Where the replica-to-replica error comes from** (measured 2026-12-21 on preset B, 4 seeds per row unless noted;
per-stratum log-evidence increments per stage). The sd of a stratum's final log Ẑ_m across seeds was 1.3–3.3 nats
at 1000 particles (200 per stratum), 1.0–1.9 at 4000, 0.7–2.6 at 1000 with `min_jump: 1`, 0.8–2.4 at 2000 with
`min_jump: 1` (3 seeds): it does **not** shrink like 1/√N in this range. Half or more of it appears at the 00:11
stage (sd 0.5–1.8 per stratum, at every particle number). Continuing **one** saved stage-9 population (2000
particles) four times with different random numbers gave a 00:11-stage sd of only 0.13–0.45 per stratum, and total
0.2–0.5 for stages 9–11: the error is inherited from the population that enters 00:11, not made there, so more MCMC at
the last stages cannot remove it. What the 00:11/00:19 data select is a small part of the 23:14 population, and
part of it is a **rare high-likelihood basin**: paths that turn east/north-east (course ~70–80°, or a CMH ~75° mode
change) between 23:14 and 00:11 and end at 24–29°S fit the last BTO/BFO about 5 nats better than the paths ending at
33–38°S, in a small prior volume. A replica finds it, or it does not, and then puts 0–0.56 of the posterior mass there
(the "−25..−28 region" of earlier runs). PT restricted to one structural family (the direction-(c) check; the top
families of one replica, 4 chains from the family's best particles) did not settle the within-family posterior
either: with 4 temperatures (β_min 0.05) and 400 iterations the split-R̂ of the end latitude was 6.5–17 (each chain
stays in the basin it started in); with 8 temperatures (β_min 0.002) and 3000 iterations (~3.5 min per family) the
chains reached both basins but R̂ was still 2.1–3.0 and the PT and SMC within-family medians differed by 4.1° and 7.5° of
latitude. The structural families (k, mode sequence, turn sign) contain both basins, and neither local nor
tempered MCMC crosses between them reliably at this budget. The
evidence of such a stratum is therefore a heavy-tailed random variable at any particle number that fits a desktop
budget.

**Pooling replicas** (`analysis/pooling.py`, used by the diagnostics step and `compare`). Because the error of one
run is dominated by which basins it found, several cheap independent replicas pooled by their evidence estimates beat
one large run per CPU-hour, use all cores without threading losses, and give a standard error. The estimator is the
stratified combination of independent SMC runs: Ẑ_m = mean_r Ẑ_{m,r} (unbiased per mode), the mode weight
P(m) = Ẑ_m/Σ_k Ẑ_k (an evidence ratio, not a resampling outcome), and inside mode m each replica's particles are
weighted by Ẑ_{m,r}/Σ_r Ẑ_{m,r}. Equivalently every particle of every replica keeps its unnormalised weight
Ẑ_{m,r}·W_{m,r,i}; Σ_r Ẑ_r·π̂_r(h) is unbiased for Z·π(h), so the pooled posterior expectations are consistent and
self-normalised (O(1/R) bias). A replica that missed a basin carries a smaller Ẑ_{m,r} and hence less weight; equal
weights would be wrong. Standard errors are the delete-one-replica jackknife (mode weights, end-band masses, family
masses, end-latitude quantiles, log Z); with R replicas they have R−1 degrees of freedom (use t_{R−1}, e.g. ±2.4 se
for 95 % at R = 8). `n_eff_replicas` = (Σ_r Ẑ_{m,r})²/Σ_r Ẑ_{m,r}² per mode: near 1 means one replica dominates that
mode and its se is unreliable. `predicted_tv_repeat` = Σ_k se_k/√π is the expected TV distance between this pooled
estimate and an independent repeat with the same number of replicas (E|X−Y| = 2se/√π), i.e. the quantity the TV < 0.2
thresholds are about. Tests: `tests/solver/test_pooling.py` (a mixture with known mode weights, end-band mass and
median: no bias beyond noise and calibrated jackknife errors over 150 repetitions; evidence weighting of replicas
that found different basins; stratified SMC replicas on a toy problem whose mode weights are known exactly).

**Families (ADR-4)**: the key is (#events in window, compressed lateral-mode sequence, end-latitude band of width
`lat_band` at the stage time, net-turn sign L/S/R with deadband `turn_deadband`). *Family-stratified resampling with
quotas*: every family with mass > `mass_floor` gets at least `min_quota` particles (total quota ≤ `quota_frac`·N);
the rest is proportional, with largest-remainder rounding and systematic resampling inside each family. Each
resampled particle of family f gets weight M_f/n_f. Then E[Σ W′h] = Σ W h, so the particle system stays properly
weighted for the same target and the evidence is unaffected; over-represented families just carry smaller weights
(see `test_family_stratified_resampling_is_properly_weighted`). The registry tracks *structural* families (without
the latitude band, which changes with time): first and last stage, and `killed_by` (the hard observations that zeroed
them, or the stage's likelihood observations if their mass fell below the floor). These appear as `family_died`
events.

## 3. MCMC kernel (`solver/mcmc.py`)

Target per particle: log p(θ) + β·[Σ_done l + φ Σ_cur l] + log 1[hard ∧ valid]. β is used by PT. Each move is MH:
* `rw_start`, `rw_leg0`, `rw_event`, `rw_nuis`: symmetric Gaussian random walks with adaptive scale (Robbins–Monro
  toward 0.3 acceptance). Circular variables wrap, which keeps the proposal symmetric. An event-time step that would
  leave the window or reorder events is rejected, so the 1/k event-selection probability is the same in both
  directions.
* `rw_pop` (SMC only, on by default: `pop_move`): a population-adapted Gaussian random walk. Particles are grouped
  by discrete structure (lateral and speed mode, turn direction, number/types/modes of in-window events); within a
  group every continuous coordinate (start, leg0, in-window event times and values, nuisances) moves jointly,
  x′ = x + s·L_g·ε, where L_g is the Cholesky factor of the group's weighted population covariance (angles unwrapped
  about the circular mean, plus a diagonal floor of 10⁻³ prior scales) and s = 2.38/√d·(adaptive factor, target
  acceptance 0.25). The covariance is fixed during a sweep and the move never changes the structure, so the proposal
  is symmetric (ratio π′/π); event times that would leave the window or reorder are rejected. Groups with fewer than
  max(20, 2d+2) particles are not moved by it. It follows the correlated ridge of the posterior (start position,
  speed, fuel and turn times trade off along the arcs), which the block random walks cross only in tiny steps.
  `test_population_random_walk_leaves_prior_invariant` checks invariance.
* `redraw`: an independent prior redraw of one component (the leg0 lateral mode is not redrawn when stratified): the leg0 lateral mode (the **mode-switch** move), the leg0
  speed mode and parameter, all values of one in-window event, or a Bernoulli nuisance. With q = prior, the ratio is
  the likelihood ratio alone.
* `bd` (reversible jump, Green 1995): birth of an event at u ~ U(0, W) with type and values from the prior, and death
  of one of the k in-window events chosen uniformly:
  α_b = π′/π · (1/(k+1)) / ((1/W) q_e(e)),  α_d = π′/π · ((1/W) q_e(e)) / (1/k). The Jacobian is 1 because the new
  values are drawn directly. With the Poisson prior this reduces to the classic λW/(k+1).
  **Birth vs death is chosen independently per particle.** Only the ½–½ mixture is π-invariant, so a choice shared
  by all particles biases the population; the prior-invariance test caught this. Every other move type may be shared
  by all particles in a step, because any sequence of π-invariant kernels is π-invariant.
* Correctness test: `test_kernel_leaves_prior_invariant` runs the kernel with no data from a deliberately wrong start
  (0 events) and checks the stationary event-count distribution (truncated Poisson), the uniformity of event times,
  and the start marginals.

## 4. Parallel tempering (`solver/pt.py`)

C chains × K temperatures vectorised as C·K particles. Only the likelihood is tempered: p(θ)·L^β·1_hard, so every
chain stays admissible. Moves come from the same kernel as the SMC (including RJ), and kernel adaptation stops after
burn-in. Adjacent swaps are accepted with min(1, exp((β_k − β_{k+1})(l_{k+1} − l_k))). `restrict_family` restricts the
target to the chain's structural family (MH on the conditional posterior: proposals that leave it are rejected).
Chains start from the highest-weight particle of each top SMC family. Diagnostics: split-R̂ across chains on end
lat/lon, log-likelihood and number of legs; swap rates per temperature pair; per-move acceptance.

## 5. Feasibility search (`solver/feasibility.py`; ADR-3), non-probabilistic

DE (`scipy.optimize.differential_evolution`, vectorised) and a compact CMA-ES (Hansen's defaults, reflection into
the box, IPOP restarts) run over fixed **structures** (lateral mode, speed mode, and a list of event types), with
increasing complexity. Penalty: slack_o = max(0, z_o − tol_o); group slack s_g = Σ slack^p (p = 2 for feasibility,
p = 1 for minimal relaxation); plus a physics penalty and an optional weighted χ² fit term. *Feasible* ⇔ all slack = 0
and physics valid; this is a constructive witness. z comes from `diag['z']`, or from |residual|/σ; a model without
residuals is treated as binary. All outputs carry `probabilistic: False`. Hit frequencies and penalties are never
reported as probabilities. Diagnostics: 1-D and 2-D coverage of the normalised box, which parameters sit at a bound,
best penalty per complexity, and agreement across seeds.

## 6. Backward reconstruction and meet-in-the-middle (`solver/backward.py`, `solver/kinematic.py`; ADR-13)

*Backward*: the same SMC on a direction = −1 space starting at the end time. The first stage (τ = 0) is the 7th arc
itself, so it concentrates a broad end-region prior onto arc points (the candidate impact points); stages then run
in decreasing time. This is valid inference under an **end-anchored prior** and is reported separately: it is not
comparable with forward evidences without reweighting. The real `LegPropagator` refuses `direction = −1`, so the
solver falls back to a tier-0 kinematic reverse integrator (ERA5 optional, ISA otherwise; LRC unsupported, no fuel).
That fallback is used for proposals only.
*MITM* at `t_junction` (for example the VIIRS time): a forward SMC up to t_j and a backward SMC down to t_j. Pairs
whose states agree (position, track, altitude tolerances) are joined into a forward program, with the backward leg
table converted to forward events. **Every joined program is re-evaluated forwards** with the full observation set
and the real propagator, and only that log-likelihood is reported. Joined candidates can seed PT for exact sampling.

## 7. Dedup (`solver/dedup.py`)

RMS great-circle (+ altitude) distance between position histories on a common grid; greedy leader clustering in
order of weight; leaders keep their members' summed weight. This collapses different programs that fly the same path.

## 8. Analysis (`analysis/`; ADR-11)

* **Verdicts** (weakest to strongest): `feasible` (witness) · `not_found` (seeds disagree or coverage < 0.8) ·
  `not_found_in_model_class` (seeds agree and coverage is adequate, but the best compromise sits on a bound or still
  improves with each added leg) · `numerically_infeasible` (seeds and methods agree on a positive minimum, interior
  optimum, complexity saturated; *not a proof*) · `proved_infeasible` (analytic). Optimiser failure is never called a
  disproof.
* **Analytic reachability** (`reachability.py`): with the stated assumption vmax = 330 m/s ground speed, pairwise
  lower bounds on the distance between observation shapes (points with tol·σ radius, plus 15 km for VIIRS parallax
  and geolocation; BTO rings when the registry supplies `geo` = ring), and a chained, sampled **outer approximation**
  of the reachable set. A sample is kept if it lies within vmax·Δt + δ_prev + δ_cur of a kept sample, so by induction
  no truly reachable point is lost. An empty set is therefore a proof (given vmax). The reachable arc bands are
  reported.
* **Deletion filter** (Chinneck): each test runs the analytic bound, then the budgeted DE/CMA search. The result is
  labelled "IIS conditional on budgeted searches" unless every infeasibility determination was analytic.
* **Minimal relaxation**: minimises the L1 group slack and reports per-group σ beyond tolerance.
  **Residual attribution**: per-observation z and χ² share.
* **Ranking** (`ranking.py`): Pareto fronts over fit (χ²), complexity, physical plausibility (a heuristic envelope
  score, not a probability), posterior (SMC/PT only) and unsearched probability (assumes the coverage model's PROB
  log-likelihood is log P(not detected)). Each criterion stays separate and is explained, with no weighted sum.
  *fit* = Σ z² over the PROB observations whose log-likelihood is Gaussian in their standardised residual
  (ll = c − z²/2 across the candidates: BTO, BFO, radar; listed in `fit_observations`). Observations whose z is a
  HARD-rule scale rather than a residual (VIIRS mixture, log-on delay box, coverage) are listed in `fit_excluded`;
  their information is in *posterior* and *unsearched*. (Fix 2026-12-21: before, every PROB observation entered
  with z², so in preset B the log-on's HARD-only "airborne at 00:19:29" condition made z = ∞ for every candidate
  that impacts before the log-on (fit = Infinity), and a VIIRS miss, which the B mixture explains as "not MH370",
  added z² ≈ 3000.) A candidate whose fit is still infinite names the responsible observations in
  `fit_infinite_terms`.
  Log-on and impact (fixed 2026-12-21): the log-on observation now requires "still airborne at 00:19:29" in every
  mode, as a graded term: PROB adds log Φ((t_impact − t_logon)/edge_sigma) and z ≥ tol + 0.1 + (t_logon −
  t_impact)/edge_sigma after an early impact (HARD rejects; the PROB-mode feasibility/contradiction searches see the
  same rule; E21 found they accepted paths impacting 45–75 s before the log-on). Before, the condition was HARD-only,
  and on preset B (2000 particles, 2 replicas) 52–69 % of the posterior mass impacted before 00:19:29.
* **Diagnostics** (`diagnostics.py`): per-stage ESS, tempering steps and acceptance; dead and alive families;
  weighted parameter coverage; **replica agreement** (sd of logZ, total-variation distance between family
  distributions, end-quantile spread; `converged` := sd(logZ) < 1 and TV < 0.2). Since 2026-12-21 also
  `end_band_tv_max` (TV between replicas of the posterior mass in 1° end-latitude bands, from all weighted particles)
  with `resting_point_converged` := sd(logZ) < 1 and end_band_tv_max < 0.2, and `strata_tv_max` (TV of the
  autopilot-mode masses). `converged` is about the structure (mode labels and event counts); `resting_point_converged`
  is about where the paths end. They can disagree, and a run can be quoted for the resting point only when the second
  holds.
  **Pooled** (`pooled`, when ≥ 2 replicas of the experiment have completed; added 2026-12-21): the evidence-weighted
  combination of all completed replicas (section 2, "Pooling replicas") with jackknife standard errors, and
  `pooled.verdict` (`pooled_verdict`): `pooled_resting_point_converged` := R ≥ 3, se(log Z) < 0.5, no mode with mass
  > 0.05 carried by essentially one replica (`min_n_eff_replicas` ≥ 1.5) and predicted end-band TV to a repeat < 0.2;
  `pooled_converged` additionally needs predicted mode and family TV < 0.2. `replica_agreement` asks "can one run be
  quoted?", `pooled.verdict` asks "would repeating the whole multi-replica experiment give the same answer?". The UI
  shows both in the Run tab (rows "Replica agreement" and "Pooled (n replicas)"); `python -m mh370engine compare`
  prints them for a list of run ids.

### Replica agreement on preset B, measured 2026-12-21 (4-core VM; 2 replicas per row; SMC + ranking + diagnostics)

All rows use the current observation models (log-on requires "airborne at 00:19:29" in every mode; EOF defaults
retuned) except the first. "family TV" is the documented `converged` criterion (structural families: mode sequence,
event count, turn sign); "end-band TV" is the TV of the 1° end-latitude band masses; both need < 0.2.

| configuration | particles | sd(logZ) | family TV | end-band TV | wall (2 replicas in parallel) |
|---|---|---|---|---|---|
| before (old log-on model, old sampler, n_mcmc 4) | 2000 | 1.12 | 0.79 | n/a | ~8-16 min (machine loaded) |
| old sampler, n_mcmc 4 | 2000 | 1.99 | 0.97 | 0.95 | 3.3 min |
| + rw_pop | 2000 | 0.25 | 0.98 | 0.73 | 2.9 min |
| + rw_pop, adaptive moves | 2000 | 1.68 | 0.92 | 0.88 | 5.0 min |
| + rw_pop, n_mcmc 6 | 4000 | 1.87 | 0.93 | 0.96 | 7.4 min |
| + stratified | 2000 | 1.04 | 0.85 | 0.36 | 4.0 min |
| + stratified, ess_target 0.8, adaptive moves | 2000 | 0.12 | 0.88 | 0.09 | 10.4 min |
| same | 4000 | 0.13 | 0.99 | 0.37 | 18.1 min |
| same + EOF parameters sampled | 2000 | 1.36 | 0.51 | 0.31 | 11 min |
| same + fuel lookahead (constant 8 %) | 2000 | 0.51 | 0.70 | 0.42 | 11 min |
| same + fuel lookahead (2 %/h, **preset default**) | 2000 | 0.92 | 0.39 | 0.20 | 10.3 min |
| same, preset default | 4000 | 0.66 | 0.53 | 0.41 | 20 min |

Result: the log-evidence now agrees (sd 0.1-0.9 instead of 1-2), but **the replicas still do not meet the documented
threshold**: they split the posterior mass differently between autopilot modes (CTT/CMT/CTH/CMH/LNAV have evidences
within ~1-3 nats of each other, and each stratum's evidence estimate still carries an error of 0.2-3 nats), and in
some runs between the -33..-37 and -25..-28 end regions. Do not quote posterior masses of families or end regions
from a single run; run >= 3 replicas and read `replica_agreement`. The remaining error is concentrated in the last
two arcs (00:11 and 00:19 stages), where the fuel/log-on timing selects a small part of the earlier posterior.

### Replica agreement after pooling: before/after, measured 2026-12-21 (4-core VM, single-threaded replicas, 4 in parallel)

"Before" = the preset default until this change (4000 particles, fixed-count rejuvenation `n_mcmc_max: 12`, one
replica quoted on its own). "After" = the new preset B default (1000 particles, `min_jump: 1`, `n_mcmc_max: 30`,
replicas pooled). Strict = preset B with every coverage layer HARD; VIIRS off = preset B without the VIIRS
observation (same models otherwise). Single-replica columns: pairwise TV between replicas, max / mean over pairs
(the `replica_agreement` criteria). Pooled columns: jackknife-predicted TV to an independent repeat of the whole
pooled experiment (modes / end bands / families), and the TV actually measured between two disjoint halves of the
replicas pooled separately (an independent repeat at half the replica count). Thresholds: sd(log Z) < 1 and TV < 0.2.
Wall times are per replica, single thread; on this VM 4 replicas run at once.

| preset | setting | R | wall/replica | sd(log Z) single | family TV single | end-band TV single | pooled log Z ± se | predicted TV modes / bands / families | min n_eff | halves: measured TV modes / bands / families | verdict (pooled) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| B | before, 4000 | 4 | 20.4 min | 0.60 | 0.80 / 0.68 | 0.35 / 0.26 | −151.25 ± 0.27 | 0.23 / 0.14 / 0.34 | 1.9 | n/a | resting point yes, structure no |
| B | after, 1000 + min_jump | 16 | 10.7 min | 0.74 | 0.86 / 0.66 | 0.76 / 0.47 | −151.52 ± 0.16 | 0.16 / 0.15 / 0.24 | 4.9 | (8 vs 8) 0.21 / 0.29 / 0.39 | resting point yes, structure no |
| strict | before, 4000 | 3 | 20.6 min | 1.65 | 1.00 / 0.93 | 0.68 / 0.48 | −153.19 ± 1.22 | 0.21 / 0.45 / 0.61 | 1.2 | n/a | no |
| strict | after, 1000 + min_jump | 8 | 9.5 min | 2.23 | 1.00 / 0.91 | 1.00 / 0.66 | −153.73 ± 0.55 | 0.22 / 0.25 / 0.37 | 1.3 | (4 vs 4) 0.15 / 0.43 / 0.47 | no |
| VIIRS off | before, 4000 | 3 | 18.1 min | 1.22 | 0.50 / 0.42 | 0.32 / 0.27 | −139.14 ± 1.03 | 0.28 / 0.17 / 0.31 | 1.3 | n/a | no |
| VIIRS off | after, 1000 + min_jump | 8 | 9.1 min | 1.05 | 0.93 / 0.68 | 0.67 / 0.42 | −139.76 ± 0.76 | 0.30 / 0.30 / 0.43 | 1.7 | (4 vs 4) 0.26 / 0.43 / 0.48 | no |
| B | after, full preset run through the runtime (`run`, workers auto = 4; PT on replica 0) | 16 | 10.2 min (8.7-13.7) | 0.63 | 0.95 / 0.70 | 0.88 / n/a | −151.51 ± 0.14 | 0.13 / 0.17 / 0.23 | 6.1 | vs the 16 above: 0.10 / 0.08 / 0.25 | resting point yes, structure no |

The last row is a second, fully independent 16-replica experiment (the preset as shipped, 41 min wall in total on
this VM); its TV to the first 16-replica pool is the direct reproducibility check: 0.10 for the mode weights, 0.08 for
the 1° end bands (both < 0.2), 0.25 for the structural families (> 0.2). Its pooled median end latitude is −34.50 ±
0.25 vs −34.63 ± 0.28, its mode weights CMT 0.47 ± 0.06, CTH 0.16 ± 0.04, CMH 0.14 ± 0.04, CTT 0.14 ± 0.05,
LNAV 0.09 ± 0.03. PT on replica 0 (24 chains x 600 iterations) gave acceptance 0.24 and R̂ ≥ 1.1 (not converged), as
expected from section 2.

Pooled preset B (all 16 "after" replicas; ± = jackknife se, 15 degrees of freedom): autopilot mode of the first
leg CMT 0.40 ± 0.08, CTT 0.23 ± 0.07, CTH 0.16 ± 0.05, CMH 0.10 ± 0.04, LNAV 0.10 ± 0.04; end bands −35° 0.32 ±
0.06, −36° 0.30 ± 0.05, −37° 0.09 ± 0.02, −34° 0.08 ± 0.03, −27° 0.08 ± 0.05, −26° 0.06 ± 0.02; end-latitude
quantiles 2.5/16/50/84/97.5 % = −36.65 / −35.74 / −34.63 / −27.89 / −25.40 (se 0.17 / 0.12 / 0.28 / 6.9 / 0.47).
The 4 "before" replicas pooled give CMT 0.32 ± 0.08, CTT 0.31 ± 0.13 and median −35.15 ± 0.12, consistent within
the errors. The 84 % quantile is the boundary between the two end regions and has no useful precision.

Result, stated plainly:

* **Single replicas still do not agree** at any budget tried (family TV 0.4–1.0, end-band TV 0.3–1.0, both
  presets), and they cannot at a desktop budget: the error is inherited from which basins a replica found before
  00:11 (section 2, "Where the replica-to-replica error comes from"). Directions (b) (more and adaptive final-stage
  rejuvenation) and (c) (PT per family) were measured and do not fix it; `min_jump` is kept because it halves the
  per-stratum log Ẑ spread at 1000 particles for half the cost of 4000 particles, not because it reaches the threshold.
* **Pooling is what works**: with 16 replicas preset B meets the resting-point criterion (sd(log Z) of the pooled
  estimate 0.16, predicted end-band TV 0.15, measured 0.29 between two 8-replica halves, i.e. ≈ 0.2 at 16 since TV
  scales as 1/√R) and mode weights have a quantified error (predicted mode TV 0.16). **Family masses do not meet
  TV < 0.2** (predicted 0.24 at 16 replicas; ≈ 30 replicas would be needed), so `pooled_converged` is false: quote
  mode weights and end bands with their se, not structural-family masses. At equal CPU, 4 pooled 4000-particle
  replicas do about as well as 8 pooled 1000-particle replicas; most of the gain comes from pooling.
* **Strict and VIIRS-off do not converge even pooled** (min n_eff 1.2–1.7: the mode masses are carried by one or
  two replicas; in strict, whole strata die at the final hard stage, so the per-mode evidence is a rare-event
  estimate). Their pooled numbers are reported with `pooled_converged: false` and should be read as indicative.
* The jackknife standard errors are calibrated on the toy problem (test above) but are optimistic when n_eff is small
  (heavy-tailed Ẑ_{m,r}): on B and VIIRS-off the measured half-vs-half TVs were 0.8–1.5× the jackknife-predicted
  ones of the halves, in strict up to 2× (end bands).

## 9. Diagnostics to read before quoting a result

ESS and tempering steps per stage (`stages` table); acceptance (target 0.2–0.4); family deaths and their killers;
replica agreement across `replicas ≥ 2`; the pooled estimate and its verdict (`pooled`, `pooled.verdict`, with
`min_n_eff_replicas`); PT R̂ < 1.1; for feasibility, seed agreement, coverage and bound activity. A posterior
statement needs `smc.status == completed` and either agreeing replicas or a pooled verdict that holds for the
quantity quoted (`pooled_resting_point_converged` for end-latitude statements, `pooled_converged` for family masses),
quoted with its jackknife se. On preset B the PT step runs on replica 0 only (`pt.replicas: 1`) and its R̂ is a
within-family check; it is not expected to reach 1.1 (section 2).

## 10. Known limitations

* The real observation models and the evidence registry (`mh370engine/obs`, `mh370engine/evidence`) did not exist
  while this layer was written. The presets reference them by kind, group and meta keys, and by the ADR example id
  `RADAR-182212`. If the registry uses other ids, `t0`/`start.lat`/`start.lon` anchors must be edited.
* Family keys use the band at the current stage time, so families "transition" between stages; the structural
  registry (without the band) is what records deaths.
* Restarting a step resumes from its last checkpoint. Feasibility, contradiction and MITM-backward checkpoint only
  at step or sub-step boundaries.
* WPT/HOLD lateral modes are not sampled (they need waypoint tables in the prior).
* **Single-replica agreement is not reached on preset B** at any desktop budget (1000-4000 particles: family TV
  0.4-1.0, end-band TV 0.3-0.8). The preset therefore pools 16 replicas. Pooled, the resting point (1° end bands)
  and the autopilot-mode weights meet the TV < 0.2 criterion within their errors; **structural-family masses do not**
  (predicted TV 0.24), and the share of the 24-29°S basin (≈ 0.15-0.2) has a relative error of about 30 %. The
  strict-coverage and VIIRS-off variants do not converge even pooled (one or two replicas carry each mode). The
  cause is a rare, narrow, high-likelihood basin (late east/north-east turn ending at 24-29°S) that local and tempered
  MCMC do not cross into reliably; see section 2.
* Presets that extend B (C, E, F, H) inherit its 1000-particle `min_jump` sampler and `threads_per_worker: 1`; C and
  E also inherit `replicas: 16, workers: 0`; this is intentional (decided 2026-12-21: keep C and E pooled for
  reproducibility, at about 40 min per run on 4 cores). F and H keep their own replica/worker counts (sweeps) and so report
  single-replica results, which carry the errors above. E21 (contradictions) pins the sampler it was measured with.
* The kinematic backward fallback is tier 0. Backward results are proposals unless re-verified forwards (MITM does
  this).
