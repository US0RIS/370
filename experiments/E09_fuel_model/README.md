# E09 — Fuel-endurance model and fuel-exhaustion likelihood for 9M-MRO

**Question.** Given the fuel on board at the last ACARS report (17:06:43, 43,800 kg), which of the BTO/BFO-consistent
paths (E02) are compatible with fuel exhaustion just before the 00:19:29 log-on, and how uncertain is that constraint?

## Data and provenance

| item | source | class |
|---|---|---|
| Fuel/weight at 16:41–17:06 (5-min ACARS: FL, Mach, SAT, GWT [lb, 40 lb resolution], FQIS fuel [kg, 100 kg resolution]) | Malaysian Factual Information 2015 Table 1.9A (`data/raw/docs/factual_information_2015.pdf`) and SIR 2018 | primary |
| ZFW 174,369 kg, take-off fuel, PDA 1.5 % (flight plan) | Factual Info 2015 Table 1.6E; Ulich workbook note | primary / secondary |
| **Boeing performance analysis** (SIR 2018 Appendix 1.6E): Table 3 (17:07→18:28 segment burns, arc-1 fuel 73,908 lb, standard day), Table 4 (endurance and range from arc 1 for 22 FL/TAS combinations), driftdown 0.0034 NM/ft, simulator end-of-flight box | `data/raw/docs/boeing_performance_appendix_1_6E.txt` — **text transcription** found in `gmkf7vfyfb-web/flight-mh370-revisited` (commit ea0d1ae, path `ISO Sept 28 Status/inputs/end-of-flight/report-text/`). The original PDF (mot.gov.my) is not reachable from here. The numbers are internally consistent (TAS×hours reproduces the printed ranges to ≤1.3 %; arc-1 fuel also quoted, as 33,500 / 33,524 kg, in two other third-party repos) | secondary transcription of a primary document |
| SIR 2018 main volume (court-filing copy, 495 pp.) — APU ≈1 min + SDU ≈1 min to log-on, APU fuel ~14 min | `data/raw/docs/malaysia_SIR_2018_main_courtfiling.pdf` (same repo, `inputs/papers/aero/sir.pdf`) | primary (copy) |
| ATSB Flight Path Analysis Update, 8 Oct 2014 (text) | `data/raw/docs/atsb_20141008_flightpath_update.txt` (same repo) | secondary transcription |
| B777-200ER/Trent 892B performance grids: LRC Mach & fuel flow, M0.84 fuel flow, holding Mach & fuel flow (Boeing FPPM-derived; some cells from a confidential source per the author), MRC and CI52 grids (author's reconstructions) | B. Ulich, *9M-MRO Fuel Model* V5.6 (2017), public workbook; copy found in the same repo (`Archive Sep 29 loose files/downloads/MH370/9M-MRO Fuel Model V5.X.xlsm`), SHA-256 a45373a2…f75a3. Kept **only in `data/cache/fuel/` (gitignored)**; values are not redistributed. Cell classes (open FPPM / confidential FPPM / optimum / filler / derived) are kept from the colour legend (`extract_tables.py`) | secondary (published by an independent researcher; Boeing-derived) |
| MH371 (9M-MRO, KUL-bound flight the day before) 5-min ACARS | `data/raw/acars/mh371-acars.xlsx` (same repo, `library_full_audit/MH370/`) | **provenance unverified**; used only as a separate control |
| ISA deviations | ERA5 (cached) | primary |

## Method

`fuelmodel.py` — corrected-parameter similarity: FF_engine/(δ·θ^0.5) = G(ln W/δ, Mach) + linear pressure-altitude
term, fitted by least squares (degree-3×4 polynomial) to all 568 non-filler cells at FL≥200 of the LRC, M0.84 and
holding grids (holding grid ÷1.05 for its racetrack allowance). In-sample rms 0.75 %. Off-ISA: ×(1 + kT·ΔISA/10)
(FPPM footnote: 3 %/10 °C). Aircraft factor ×b. Packs-off: −Δpack kg/h/engine. An envelope check flags states
heavier/higher than any tabulated state at that Mach.

`fuellike.py` — per path sample and K Monte-Carlo nuisance draws: 17:07→18:28 burn on the Boeing Table 3 segments
(our model, ERA5 temperatures, path factor a1), 18:28→19:41 burn from the 18:28 radar/BTO position to the sample's
19:41 start (cruise-speed-with-detours vs slow/loiter scenarios), then 19:41→exhaustion along the sample's own path
and ERA5 temperatures. Likelihood = kernel density (sd 3 min) of modelled two-engine exhaustion time at
t_target = 00:19:29.4 − D_boot − 0.22·τ. **Priors** (all explicit, `PRIOR_MAIN`):

| parameter | prior | basis |
|---|---|---|
| b (aircraft × model fuel-flow factor) | N(1.01, 0.02) | MH371 1.007, MH370 ACARS 1.026, Boeing Table 4 −0.0…−0.02, flight-plan PDA 1.5 % |
| kT | N(3 %, 1 %) per 10 °C | FPPM footnote |
| extra error at Mach <0.74 or >0.84 | N(0, 3 %) | Boeing Table 4 residuals at the table edge |
| packs off | p = 0.15, saving U(55, 90) kg/h/engine | Ulich workbook (two values given) |
| a1 (17:07–18:28 altitude/path) | U(0.87, 1.02) × N(1, 0.03) | 0.875 = same radar speeds flown at FL350 (possible at the real ISA+10 °C, below MMO); 1.0 = Boeing's FL300 assumption (made for a standard day to stay below MMO) |
| ΔISA 17:07–18:28 | +10.4 °C (FL350), +13.3 °C (FL300) ± 1.5 | ERA5; ACARS SAT +10.5 °C |
| ZFW | N(174,300, 100) kg | loadsheet 174,369; ACARS GWT−FOB 174,197 |
| 18:28 position | 6.0–6.8°N, 95.95°E | E05 (18:22 radar + 18:28 BTO) |
| 18:28–19:41 scenario | 50 % cruise Mach with detours / 50 % slow: max(required Mach on (1+ε)·great circle, holding Mach), ε ~ Exp(0.15) | no data; both extremes carried |
| manoeuvre/climb allowance | U(0, 600) kg | assumption |
| D_boot (2nd flame-out → log-on) | U(120, 222) s | SIR 2018 p.372 (1+1 min); ATSB 2015 p.33 (1 min + 2 min 40 s) |
| τ (1st → 2nd flame-out) | U(0, 900) s, weight 0.22 | ATSB 2015 "within minutes"; LRC-INOP/LRC fuel-flow ratio |

## Controls (`validate.py` → `validation.json`)

| control | result |
|---|---|
| C2 **Boeing App. 1.6E Table 4** (positive control; endurance from arc 1 with 33,524 kg, ISA) — 14 rows inside the table Mach domain | model − Boeing: mean **0.00 h**, rms **0.24 h**, max 0.64 h (PDA 0). Cruise-relevant rows (M 0.74–0.85): −0.21…+0.02 h, i.e. model endurance 0–4 % shorter. Low-Mach rows (M 0.48–0.73) are worst (+0.3…+0.6 h). One printed row is internally inconsistent (FL350, 466 kt, "M0.824"; TAS implies M0.808) |
| C3 **Boeing Table 3** (17:07→18:28 segment burns, ISA) | arc-1 fuel **33,564 kg vs Boeing 33,524 kg** (PDA 0); 33,411 kg with PDA 1.5 % |
| C4 MH370 ACARS 17:01:43→17:06:43 level at FL350, M0.82, ISA+10.5 | burn from GWT **581 ± 18 kg**, model 566 kg (PDA 0) → ratio 1.026 (FQIS: 700 ± 100 kg) |
| C5 MH371 cruise, 42 constant-altitude 5-min intervals (FL276–400) — provenance unverified | observed/model **1.007** (30-min block sd 0.6 %), uniform across FL |
| C1 out-of-table | Ulich's MRC/CI52 reconstructions (intermediate Mach) predicted with rms 2.0 %/1.5 %, bias −1.6 %/−1.0 %. Leave-one-grid-out fails when the LRC or holding grid is removed (Mach extrapolation, rms 23–74 %): the surface needs all three grids and must not be used outside Mach 0.60–0.86 |

## Results

* **Fuel at 18:28** 33.7 t (95 % 32.5–34.8 t), above Boeing's 33.5 t because the real atmosphere (ISA+10 °C) permits the
  radar-derived speeds at FL350 instead of FL300. **Fuel at 19:41** ≈ 25.4 t (95 % 23.0–27.1 t).
* **E02 (BTO/BFO-only) posterior is fuel-inconsistent on average** (`fuel_likelihood.py`, `out/e02_reweight_summary.json`):
  predicted exhaustion LNAV median **23:42** (95 % 22:43–00:23), CTT 23:47, CMT 23:40, CMH 23:23; only 7–11 % of
  LNAV/CTT/CMT samples last past 00:15.
* **CTH is excluded kinematically**, not by fuel: its 19:41 start points (3.7–7°S) need M>0.95 from the 18:28 position
  (98.6 % of draws infeasible).
* **What fuel selects** (joint posterior, E10): Mach stays 0.81–0.85 (LNAV/CTT) but **flight level moves up to FL345–425
  (median ≈FL390)**; the low-altitude half of the BTO/BFO speed–altitude degeneracy is removed. Joint-posterior exhaustion
  still median ≈00:04 (95 % −13…+13 min around midnight) — a residual ~10-min tension with the observed ≈00:12–00:17.
* **Uncertainty budget** (`budget.py`, representative LNAV path): total sd **16 min** for the exhaustion time; b alone
  8 min, a1 4.6 min, packs 3.5 min, manoeuvre allowance 1.6 min, kT 0.9 min; ZFW, 18:28 position, ΔISA < 1 min.
  A ±2 % fuel-flow uncertainty is ±8 min of endurance: the fuel constraint cannot resolve paths that differ by less
  than ~15 min of endurance.
* **Ulich & Bodin VIIRS-pixel paths** (E05 solutions, `../E10_search_posterior/viirs_fuel_check.py`): the FL250–260
  solutions run dry at **22:54–23:10** (fuel-infeasible); the LNAV **FL410 M0.835** solution is fuel-consistent
  (exhaustion median 00:04, 22 % after 00:13; likelihood above the joint-posterior mean). Fuel restricts the pixel
  hypothesis to high altitude but does not refute it.

## Status
**Reproduced positive controls (Boeing Tables 3 and 4, two ACARS data sets); likelihood implemented and propagated.**
The fuel constraint is real but weak in latitude (see E10): its main effects are to remove low-altitude solutions,
CTH, and most of the far-southern tail.

## Strongest objections
1. The grids are Boeing-derived values transcribed by a third party; part are flagged as from a confidential source,
   and we cannot check them against Boeing documents. Mitigation: the independent Boeing App. 1.6E numbers (Tables 3, 4)
   are reproduced to ≈1–3 %.
2. App. 1.6E and the ATSB Oct-2014 report are used as text transcriptions; the original PDFs (mot.gov.my, atsb.gov.au)
   are unreachable here.
3. Constant Mach/FL after 19:41 (E02 model class). Real autopilot speed schedules (LRC/MRC/CI, Mach decreasing with
   weight), step climbs, or a pre-19:41 descent change the endurance by tens of minutes; the 18:28–19:41 segment is
   essentially unconstrained.
4. b is a single factor for both engines; the right engine burned more (Rolls-Royce/Boeing), and the tank split at
   flame-out is treated only through τ.
5. MH371 data provenance is unverified (C5 is not relied on; prior on b is wide enough to cover C2–C4 alone).
6. The 00:19:29 log-on as fuel exhaustion is itself an inference (SIR/ATSB), not a measurement.

## Reproduce
```
python3 experiments/E09_fuel_model/extract_tables.py        # needs data/cache/fuel/ulich_9M-MRO_fuel_model_v5.6.xlsm (sha256 pinned)
python3 experiments/E09_fuel_model/validate.py
python3 experiments/E09_fuel_model/fuel_likelihood.py 48     # E02 reweighting diagnostic
python3 experiments/E09_fuel_model/budget.py                 # after E10/sample.py
```
