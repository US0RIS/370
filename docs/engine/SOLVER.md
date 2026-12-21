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
   Always followed by `n_mcmc` MH moves under π_{s,φ}.

**Evidence**: Ẑ = Π (normalised incremental weights) is unbiased for Z, so log Ẑ is slightly biased low. Poor mixing
makes it low and variable. The tests check it against brute-force prior importance sampling, both unguided and
guided. **Family evidence**: Z_f = Ẑ · M_f, where M_f is the final posterior mass of family f.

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
* `redraw`: an independent prior redraw of one component: the leg0 lateral mode (the **mode-switch** move), the leg0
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
* **Diagnostics** (`diagnostics.py`): per-stage ESS, tempering steps and acceptance; dead and alive families;
  weighted parameter coverage; **replica agreement** (sd of logZ, total-variation distance between family
  distributions, end-quantile spread; `converged` := sd(logZ) < 1 and TV < 0.2).

## 9. Diagnostics to read before quoting a result

ESS and tempering steps per stage (`stages` table); acceptance (target 0.2–0.4); family deaths and their killers;
replica agreement across `replicas ≥ 2`; PT R̂ < 1.1; for feasibility, seed agreement, coverage and bound
activity. A posterior statement needs `smc.status == completed`, agreeing replicas, and (when refined) R̂ < 1.1.

## 10. Known limitations

* The real observation models and the evidence registry (`mh370engine/obs`, `mh370engine/evidence`) did not exist
  while this layer was written. The presets reference them by kind, group and meta keys, and by the ADR example id
  `RADAR-182212`. If the registry uses other ids, `t0`/`start.lat`/`start.lon` anchors must be edited.
* Family keys use the band at the current stage time, so families "transition" between stages; the structural
  registry (without the band) is what records deaths.
* Restarting a step resumes from its last checkpoint. Feasibility, contradiction and MITM-backward checkpoint only
  at step or sub-step boundaries.
* WPT/HOLD lateral modes are not sampled (they need waypoint tables in the prior).
* The kinematic backward fallback is tier 0. Backward results are proposals unless re-verified forwards (MITM does
  this).
