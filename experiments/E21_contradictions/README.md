# E21 — Contradictions between evidence groups (Round 3, task 5)

**Question.** Which evidence groups cannot all be satisfied together in the integrated engine (`mh370engine`)? For each
conflict, what is the smallest physical change that removes it, is that change defensible, and how much posterior mass
does each kind of resolution get under a preset-B-style probabilistic treatment? Which conclusions hold up when each
assumption is switched on and off?

**What started this.** A 300-particle smoke run of strict preset A (hard radar + BTO/BFO + VIIRS) had every particle
reach 00:11 and then lose all of them at the 00:19 log-on. Separately, E09 found the VIIRS-route solutions at FL250–260
fuel-infeasible, while FL410 LNAV was consistent.

All numbers below come from runs in this directory. Nothing is quoted from memory. Verdicts follow the engine's
vocabulary: `feasible` means a witness was found and every constraint has z ≤ tol = 3σ. `not_found` means the search
failed under the stated budget, which is **not** proof. Analytic reachability (`analysis/reachability.py`) never
returned `proved_infeasible` for any set.

## 1. Evidence groups (as wired in `e21lib.GROUP_RULES`)

| group | engine observations | strict ("hard") treatment | probabilistic treatment (B) |
|---|---|---|---|
| radar | RADAR-182212 (18:22 fix). ADSB-172018 and RADAR-180259 fall before t0 and are skipped | hard, 3σ | Gaussian ll |
| BTO | 14 BTO obs 18:25–00:19 | hard | Gaussian ll |
| BFO | 10 BFO obs + calls (18:28 T, 18:40, 23:14); `bfo_bias` nuisance | hard | Gaussian ll |
| log-on / fuel exhaustion | LOGON-001929: 00:19:29 − MEFE ∈ [100, 240] s (edge 10 s). Must be airborne at 00:19:29 | hard (tol window [70, 270] s) + airborne | ll |
| fuel model + performance | FOB at 18:22 (Boeing Table 3: 34,212 kg, prior σ 350 kg); PDA prior TN(1.5 %, 1 %); ISA-deviation coefficient kT TN(0.03, 0.01) | FOB fixed ("F" tests) or prior box ±4σ | priors |
| VIIRS 18:55:37 | VIIRS-185537 (σ 0.93 km) | hard, p0 = 0 | mixture, p0 = 0.5 |
| search coverage | COV-P2 (POD 0.925) only, or all five layers (P2, BF14, OI18, OI25, OI26) | excluded where POD·C > 0.5 (POD = 1 in "strict all") | POD-weighted miss ll |
| ERA5 winds | engine wind field | always on (not a constraint) | sensitivity only |
| autopilot-mode assumption | one mode {LNAV, CTT} × {MACH, LRC}, one turn before 19:41 | "base" structures | the same |
| — relaxed | `late` (one course/speed/alt change after 19:41), `climb` (alt change 18:40–19:41), `modes` (CMT/CMH/CTH) | per test | `late_course` in the posterior |
| end of flight | family 0 = uncontrolled (impact ≈ 195 s after MEFE, 33–39 km past the MEFE point); family 1 = piloted glide | family 0 unless "glide" | prior 0.9 / 0.1 |
| debris | off (not modelled) | — | — |

## 2. Feasibility verdicts (`run_tests.py`; `tests/*.json`; collected by `collect.py`)

Budget per test and per structure: 2 warm-started CMA-ES seeds (popsize 48, σ 0.01 normalized, 4,032 evaluations each)
plus 1 DE seed (LHS, ~4,000 evaluations). That is about 73k evaluations per `not_found` test across 6 structures. The
seed CMA s0/s1 and DE s0 runs are recorded in each JSON file. "box" means FOB is free within the prior ±4σ; "F" means
FOB is fixed at 34,212 kg. PDA is fixed at 1.5 % unless a knob is said to vary it.

| set | single mode after 19:41 | + change after 19:41 | + piloted glide |
|---|---|---|---|
| SAT = radar+BTO+BFO (T01) | **feasible** 37.09S 89.66E FL380 | | |
| SAT + fuel, box (T02) | feasible, but FOB 35,274 (+3.0σ) | | |
| SAT + fuel, F (T02F) | **not_found** (best z 3.1) | | |
| SAT + fuel, F, CMT/CMH/CTH (T02M) | not_found (z ≤ 4.8) | | |
| BTO+BFO+fuel, no radar, F (D1) | **not_found** (z 3.2) → radar not needed for the fuel conflict | | |
| SAT + VIIRS (T03) | **feasible** 37.07S 89.30E FL395 | | |
| SAT + VIIRS + fuel, box (T04) | feasible, FOB 35,311 (+3.1σ), LNAV M0.83 FL398, end 37.19S 89.70E | T13 feasible (box) | |
| SAT + VIIRS + fuel, F (T04F) | **not_found** (z 4.6) | **T13F feasible**: LNAV M0.785 FL371, course 185.9°→180.3° at 21:04:51, end 35.65S 92.62E | |
| same + climb 18:40–19:41, F (T15F) | not_found (T15 feasible only with FOB +3.7σ) | | |
| SAT + P2 (T05) | **not_found** (best z 3.2) | **T05L feasible**: 186.1°→180.2° at 21:08:30, end 35.80S 92.58E | |
| SAT + P2, CMT/CMH/CTH (T05M) | not_found (z 4.0) | | |
| BTO+BFO+P2, no radar (D6) | feasible 37.80S 90.37E (bfo_bias −6.9 Hz) | | |
| SAT + VIIRS + P2 (T07) | not_found | **T07L feasible**: 185.7°→179.9° at 21:00:51, end 35.84S 92.94E (outside all five layers) | **T17 feasible**: glide 204 km (110 NM), end 38.22S 91.26E |
| SAT + fuel + P2 (T06) | not_found | | |
| **preset A** = SAT+VIIRS+fuel+P2, box (T08) / F (T08F) | **not_found** / not_found | **T14F feasible (F, PDA 1.5 %)**: LNAV M0.79 FL384, 186.3°→181.0° at 20:50:20, end 35.93S 92.30E; T14R: 21:07:06, end 35.71S 92.62E | **T16 feasible** (box, FOB +3.0σ): glide 187 km (101 NM), end 38.58S 90.04E; T16F (F) not_found |
| SAT + fuel + all 5 layers strict (T09 / T09L, F) | not_found | not_found (best z 3.5 on OI18) | |
| preset A + all 5 layers strict, F (T18L) | | not_found (best z 3.5 on OI18) | |
| drop SATCOM: radar+VIIRS+fuel (T10) | feasible 36.15S 83.22E | | |
| drop BFO: radar+BTO+VIIRS+fuel (T11) / radar+BTO+fuel F (D3) / radar+BTO+P2 (D4) | feasible 37.12S 89.99E / **north** 43.8N 75.4E / **north** 45.7N 73.9E | | |
| drop BTO: radar+BFO+VIIRS+fuel (T12) / +fuel F (D2) / +P2 (D5) | feasible 34.57S 78.60E / 32.8S 107.2E / 33.0S 106.6E | | |

**Implied irreducible sets.** These hold only within the budgeted search and the single-mode-after-19:41 class. They
are `not_found`, not `proved_infeasible`.
* **I-fuel** = {BTO, BFO, log-on/fuel at nominal FOB and PDA}. Radar is not needed (D1). Adding VIIRS makes it worse
  (T04F z 4.6 vs T02F 3.1).
* **I-cov** = {radar, BTO, BFO, P2 exclusion}. Without radar the set becomes feasible (D6). Other modes do not help
  (T05M).
* Preset A contains both, which is why the smoke run lost every particle at 00:19.

Both conflicts are **marginal at 3σ**. The best `not_found` points have worst z of 3.1–3.2 against a tolerance of
3.0 (T02F, T05, D1). The feasible region at 3σ is therefore either very thin or empty. It is not grossly violated.

## 3. Minimal relaxations (`run_knobs.py`, `knobs/*.json`; `sensitivity.py`; `coverage_geometry*.py`)

Method: the knob search minimises 1e3·(constraint penalty) + Σ|Δknob|/scale over path and knob together, for each of
4 structures and 2 seeds. The best knob value is then re-checked by an independent search with that knob held fixed
("verified").

| conflict | smallest change found (physical units) | how found | defensible? |
|---|---|---|---|
| I-fuel, SAT + fuel (no VIIRS) | **PDA 1.5 % → 1.17 % (−0.33 pp ≈ −0.3 % fuel flow)** | K09, verified | **yes**. Well inside the prior (−0.3σ). E09 Boeing Table 4 control reproduces endurance at PDA 0. |
| I-fuel + VIIRS (SAT+VIIRS+fuel) | **PDA ≤ 0.27 % (−1.23 pp ≈ −1.2 % fuel flow)**. VIIRS costs about 0.9 pp ≈ 3 min of endurance | K16, verified (K01: 0.13 %) | **plausible**: −1.2σ under the engine prior, inside E09's b ~ N(1.01, 0.02). But it pulls against E09's ACARS C4 ratio 1.026, which needs +1.1 pp. |
| same | **FOB at 18:22 +512 kg (34,724 kg, +1.5 %, +1.46σ)** | K02, verified | **plausible**: inside the prior. E09's 33.7 t at 18:28 (95 % 32.5–34.8 t) is consistent with nominal, and +0.5 t is at roughly its 75th–80th percentile. |
| same | ISA-deviation coefficient kT 0.03 → −0.006 (sign reversal) | K03, not verified | **no**: −3.6σ, and the sign is unphysical. |
| same | ~5–6° course change after 19:41 (≈186° → 180–181° at 20:50–21:08 UTC), with FOB and PDA nominal | T13F, T14F, T14R | **open**. It breaks the "single mode after the final major turn" assumption. It needs either a pilot input or an LNAV flight-plan leg change, and the data cannot tell these apart. BFO residuals at 20:41/21:41 stay < 1σ. |
| same | climb 18:40–19:41 | T15/T15F | does not resolve it at nominal FOB |
| same | other lateral modes (CMT/CMH/CTH) | T02M | does not resolve it (z 4.8) |
| same | BFO bias / drift | K04 (did not converge) | **unresolved**: the slack starts were infeasible because the 00:19 BTOs are fuel-coupled |
| same | ERA5 wind error | sensitivity.py: dMEFE/dv-wind ≈ 0 (the required changes are hundreds to thousands of m/s) | **not a lever** |
| I-cov (radar+BTO+BFO+P2) | ~6° course change at 21:00–21:08 (T05L, T07L). It ends at 35.8S 92.6–92.9E, outside P2. T07L is outside all five layers | test | **open** (same caveat as above) |
| same, as geometry | SAT+VIIRS-exact paths end **≥ 22.9 km (12 NM) inside** the P2 0.5-POD contour (K11). From the E05 VIIRS-route end (37.36S 89.53E) to the nearest non-excluded cell (36.915S 89.055E) is **65 km (35 NM)**. From T04 it is 59 km (32 NM) | knobs + coverage_geometry.json | glide: **lateral offset ≥ 32–35 NM beyond the uncontrolled 18–21 NM spiral** is needed. The glide witnesses found used 101–110 NM (T16, T17). That requires a pilot at the end. |
| same, as sonar | at those end points P(not detected | inside P2) = **1 − 0.925 = 7.5 %** | coverage_geometry.json | **defensible as a probability, not as a rule**. It is a 1-in-13 miss. |
| preset A (I-fuel + I-cov) | **one late course change alone** (T14F: 186.3°→181.0° at 20:50:20; FOB, PDA nominal). It ends in the P2/OI18 seam: P2 C = 0.03–0.10, OI18 C = 0.96–0.99 | test | It moves the conflict onto OI18. If OI18 is also strict, the search fails by a small margin (T18L best z 3.5; 4–21 km from the OI18 edge). P(OI18 miss) ≈ 0.2 at POD 0.8. |
| preset A | piloted glide + FOB +369 kg (K18, +1.05σ) or PDA 0.49 % (K17, −1.0 pp) | knob runs. Feasible witnesses exist, but the fixed-knob re-search did not reproduce them | plausible fuel. The glide is the strong assumption. |
| preset A | VIIRS light unrelated → back to I-fuel alone (−0.33 pp) plus I-cov | K09 | as above |

Fixed-path sensitivities (sensitivity.py, about 20 witnesses at nominal FOB): MEFE moves about **−3.5 min per +1 pp
PDA** and about **+0.94 min per +100 kg FOB**. the kT effect is path-dependent (0 to about −3.5 min per +0.01; on some paths the sign flips). Pool witnesses that were
not re-optimised for fuel run dry 9–15 min early at nominal fuel. Once the path is re-optimised, only −0.33 pp is needed
(K09). The fuel conflict is therefore mostly about **path choice inside the SATCOM corridor** (the slower and higher
paths). It is not a gross fuel shortage.

## 4. Posterior mass of the resolution families (preset-B-style)

The posterior is preset B as above: every group probabilistic, VIIRS p0 = 0.5, coverage as a POD-weighted miss
likelihood over all five layers. Fuel nuisances are PDA TN(1.5 %, 1 %) and kT; FOB is on its prior. EOF family 0/1 has
prior 0.9/0.1. Each structure ∈ {CTT,LNAV}×{MACH,LRC} (+ LNAV/MACH+late_course) runs as 64 adaptive-Metropolis chains ×
1,500 steps, followed by GMM importance sampling with 4,000 draws (`pmc.py`, `run_posterior.sh`). Structures are mixed
using the IS evidences. Within-structure fractions come from the thinned chain draws (`chain_analysis.py` →
`chain_posterior.json`).

**The pooled IS weights alone are not usable.** Their ESS is 2–13 (`posterior_analysis.py` → `posterior.json`, every
variant flagged NOT ESTIMABLE). The masses below therefore use the chain draws within each structure (2 seeds × 8
structure/family sets + 1 late-course set). Treat them as indicative to about ±0.15. Evidence agrees across seeds for
CTT/MACH (f0 −153.5/−153.6, f1 −149.2/−149.3). It differs for CTT/LRC (f0 −152.3/−150.9, f1 −148.2/−147.2) and LNAV/MACH
(f0 −158.1/−164.8). Some LRC and LNAV chains have tails at 27–29S and, for LNAV/MACH, at 44–45N.

| resolution family (B baseline) | mass |
|---|---|
| VIIRS is MH370 · end inside searched area (needs a sonar miss) | 0.09 |
| VIIRS is MH370 · outside, by piloted glide | 0.26 |
| VIIRS is MH370 · outside, uncontrolled end | 0.00 |
| VIIRS unrelated · inside searched area (sonar miss) | 0.13 |
| VIIRS unrelated · outside by glide | 0.51 |
| VIIRS unrelated · outside, uncontrolled | 0.01 |
| *late-course-change structure (all of the above)* | 0.002 (logZ −155.5, one seed, IS ESS 4.5) |

Structure × family mass: CTT/LRC glide 0.74, CTT/MACH glide 0.13, CTT/LRC uncontrolled 0.12, CTT/MACH uncontrolled
0.01, LNAV (any) < 0.01.

Summary of the baseline: P(VIIRS hit) ≈ 0.35 (prior 0.5). **P(glide) ≈ 0.87 against a prior of 0.1.** The family-1
evidence is about e^4 higher per structure, because a glide escapes the coverage penalty (a Bayes factor of about 60).
With a glide prior of 0.01, P(glide) would be about 0.4. P(end inside searched area) ≈ 0.22, and the mean P(not
detected | inside) there is 0.10. End latitude median 38.4S (68 %: 38.8–36.8S; the 95 % range runs from 39.3S to a
tail at 28S). FL at 19:41 median 388 (95 %: 277–405). PDA median −0.3 % (95 %: −2.2…+1.3 %), i.e. **the posterior pulls
PDA about 1.8 pp below the 1.5 % flight-plan value**. FOB median 34,800 kg (+590 kg, +1.7σ).

Within each structure, the fuel posterior is consistent: PDA medians are −0.1 to −1.0 % for CTT and LRC, +0.7 to +1.1 %
for the LNAV/MACH sets (low evidence), and +1.2 % for the late-course structure. FOB medians are 34.7–35.2 t (34.4 t for
late-course). In the B treatment, the late course change is the fuel-cheap way out (PDA near nominal, FOB near
nominal), but the glide family wins on evidence.

Variants (chain re-weighting): coverage strict on all layers (with POD or POD = 1) → P(in) = 0, P(glide) = 0.995, end
median 38.5S. VIIRS certainly MH370 (p0 = 0) → glide 0.73 / sonar miss 0.27, end 38.3S (95 % 38.8–36.8S, the northern
tail disappears). Minus VIIRS → glide 0.79 / sonar miss 0.20. Minus coverage → P(in) = 0.77, glide 0.54 (the glide
then has no work to do), end median 37.5S. Minus fuel/log-on is not estimable by re-weighting (ESS ≈ 1).

## 5. Robustness: assumptions on and off

Sources: the T and D tests (Section 2) and the chain-draw re-weighting variants (`chain_posterior.json`; ESS per set is
recorded there).

| conclusion | survives | breaks / artefact |
|---|---|---|
| **End latitude band ~35.6–38.6S, 89–93E** | every SATCOM+BFO witness (all such sets, with or without radar, VIIRS, fuel, P2, late change, glide). B baseline median 38.4S. VIIRS certain (p0 = 0): median 38.3S (95 % 38.8–36.8S) | **drop BFO** → northern routes 44–46N become feasible (D3, D4); B minus-BFO (IS re-weighting, ESS 10) puts its 97.5 % quantile at 44N. **Drop BTO** → 32.8–34.6S at 78–107E (unconstrained). The band rests on BTO **and** BFO together. |
| Position within the band | without glide or late change: 36.4–37.6S (inside P2). Late change: 35.6–35.9S. Glide: 38.0–38.9S | it depends on the end-of-flight and mode assumptions, which is exactly the contradiction |
| **Fuel-feasible altitude** | every fuel-consistent southern witness flies **FL371–403** at M0.785–0.83 (T02, T04, T13F, T14F/R, T16, K-runs). B chains: FL 5–95 % ≈ 370–405 in the CTT/MACH structures | the FL250–260 VIIRS route (E09) is not reproduced in any feasible set. Lower FLs (FL268–FL350) appear only in posterior tails of LRC/LNAV chains. K15 shows PDA down to −6 % still admits FL367. |
| Fuel conflict is small | PDA −0.33 pp (no VIIRS) / −1.2 pp (VIIRS), within the prior | magnitude depends on the 3σ tolerance and on FOB σ = 350 kg (an engine assumption) |
| Coverage conflict | P2 alone or all layers, strict or probabilistic: single-mode uncontrolled ends are always inside P2. coverage_strict_all → P(in) = 0, everything moves to glide (0.995) | "strict" (POD·C > 0.5) turns a 7.5 % miss into impossibility. That is a modelling choice, not data. |
| VIIRS | removing it (B minus_viirs) barely moves the end latitude (median 38.4S) or FL, but it widens the northern tail (2.5 % at 29.8S → 28.1S). Hard VIIRS adds about 0.9 pp PDA to the fuel need | the VIIRS contribution is mostly the fuel cost |
| Radar | removing it: D1 still not_found, D6 feasible (coverage only); B minus_radar unchanged | radar matters only for I-cov |
| ERA5 winds | not a lever for MEFE timing | the wind-error model itself was not varied (no ensemble) |
| Engine SMC (E21_B_relaxed) | — | **not converged**: 600 particles: replicas at 34.9S (CMT) vs 30.6S (CMH). 2,000 particles: 34.0S vs 36.6S, family TV 0.95, median end distance 293 km, ΔlogZ 0.98. No conclusions are drawn from it. |

Not estimable by re-weighting: minus_fuel_logon (chain-draw ESS = 1). The engine F-ablation sweep
(`configs/experiments/contradictions/E21_F_ablation.yaml`, 13 variants) was **not launched**: SMC does not converge at
2,000 particles, so a 500-particle sweep would not be interpretable. Ablation evidence comes from the tests and
re-weightings above.

## 6. Caveats

* Every infeasibility here is `not_found` under a stated budget, inside a stated model class. None is a proof.
* The conflicts are 3σ-marginal (worst z 3.1–3.2), so their existence depends on the tolerance.
* The posterior masses are indicative only (see the ESS and seed-spread notes in Section 4).
* The FOB prior σ = 350 kg and the EOF family-0 displacement (33–39 km measured; `docs/engine/MODELS.md` says "few to ~20
  km") are engine assumptions that set the size of both conflicts.
* The late-change witnesses come from one structure (LNAV/MACH + course). Speed and altitude late changes were tried
  (T13 found a late climb with FOB +3.3σ) but not explored systematically.

## 7. Engine issues found

1. **Bug, fixed** (`mh370engine/analysis/contradiction.py`, `groups_of`): observations before t0 (ADSB-172018,
   RADAR-180259-PERAK) were not dropped. Their NaN state became a binary slack, so every contradiction test containing the
   radar/ADS-B group was spuriously infeasible. The fix skips `problem.skipped`.
2. **Cross-workstream** (`obs/kinematic_models.py`, LogonModel, edited by another workstream): "airborne at the log-on" is
   now enforced only in HARD mode. `feasibility.Penalty` evaluates in PROB mode, so feasibility and contradiction searches
   accept paths that impact up to about 45–75 s before 00:19:29. E21 restores the condition in `e21lib.StrictPenalty`.
3. Coverage hard z is flat inside a layer (z = POD·C/0.5·tol), which gives the engine's feasibility search no gradient
   toward the edge. E21 adds a graded edge distance in `StrictPenalty`.
4. Doc/model mismatch: the family-0 post-MEFE displacement is 33–39 km vs MODELS.md "few to ~20 km".

## 8. Reproduce

All runs used `NUMBA_NUM_THREADS=1` on 4 shared cores. Run from this directory with `PYTHONPATH=../..`.
* Pools: `python run_tests.py pool viirs|sat` and `python run_tests.py diverse` → `data/cache/e21/pool.json`
* Tests: `python run_tests.py test <NAME ...>` → `tests/<NAME>.json` (seeds: CMA 0,1; DE 0).
* Knobs: `python run_knobs.py <K ...>` → `knobs/<K>.json` (seeds 0,1 per structure, plus verification).
  K01–K04 and the first T-test batch used CMA σ = 0.05; later runs used 0.01.
* Sensitivity, geometry: `sensitivity.py` → `sensitivity.json`; `coverage_geometry.py` → `coverage_geometry.json`,
  `coverage_geometry_late.json`; `witness_details.py` → `witness_details.json`.
* Posterior: `./run_posterior.sh <seed>` (seeds 0, 1) and `pmc.py LNAV/MACH+turn+late_course 0 0 64 1500 4000` →
  `data/cache/e21/pmc/is_*.npz`; then `posterior_analysis.py` → `posterior.json` and `chain_analysis.py 6` →
  `chain_posterior.json` (chain evaluations cached in `data/cache/e21/pmc/chain_eval/`).
* Tables: `collect.py` → `summary.json`.
* Engine SMC: `python -m mh370engine --store data/cache/e21/e21.sqlite run configs/experiments/contradictions/E21_B_relaxed.yaml`
  (seed 2100, runs run_20261221_092344_6d33ff / _21b4a2) and `E21_B_relaxed_2k.yaml` (seeds 2500/3500,
  run_20261221_095925_898e68 / _66fc6c).
