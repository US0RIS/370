# Quickstart: run the MH370 engine on your own machine

This gets a fresh clone from zero to a finished experiment in the browser. Tested from a fresh clone with a new
virtual environment on Linux (Python 3.13, 4 cores); the Windows launcher runs the same steps.

## Windows 11

1. Install **Python 3.13** (or 3.12 / 3.11) from https://www.python.org/downloads/ and tick *Add python.exe to PATH*.
   Python 3.14 may work but is not tested; if several versions are installed the launcher picks 3.13, 3.12 or 3.11.
2. Get the repository (`git clone ...`, or download the ZIP and unpack it to a folder without special characters,
   e.g. `C:\mh370\370`). Keep about **4 GB free** on that drive (1 GB environment + 0.5 GB data caches + headroom).
3. **Double-click `launch.bat`.** A console window opens and:
   1. creates `.venv` and installs `requirements.txt` (~250 MB of wheels, 1-3 min);
   2. downloads the basemap if missing (it is in the repository, so normally skipped);
   3. runs `scripts\bootstrap_data.py`, which builds the engine data caches from public sources (first run only;
      see below for size and time);
   4. starts the server and opens http://127.0.0.1:8370 in your browser.
   Keep the console window open while you use the UI; closing it stops the server (running experiments keep running
   as separate processes and can be controlled again after the next start).
4. Later starts take a few seconds: the bootstrap only checks that the files are there.

PowerShell alternative: `powershell -ExecutionPolicy Bypass -File launch.ps1`. Linux/macOS: `./launch.sh`.

## First-run download

| item | source | transferred | kept on disk |
|---|---|---|---|
| Python packages | PyPI | ~250 MB | ~650 MB (`.venv`) |
| ERA5 wind/temperature/geopotential, 7-8 Mar 2014 | public NSF-NCAR ERA5 mirror on AWS (`nsf-ncar-era5.s3.amazonaws.com`, no account) | **2.8 GB** | 250 MB subsets + 174 MB cube |
| Fuel-model workbook (B. Ulich, V5.6) | commit-pinned public GitHub copy, SHA-256 checked | 2.4 MB | 2.5 MB |
| IGRF declination, search-coverage grids | computed locally from committed inputs | 0 | 1.2 MB |

The ERA5 files store one global hour per compressed block, so ~2.8 GB must be read to keep the 7-8 March subset.
Measured on the test machine (fast datacentre link, ~15 MB/s): the whole bootstrap took **3.5 min**. On a
100 Mbit/s home connection expect **5-8 min**, on 30 Mbit/s about **15-20 min**. If it is interrupted (network,
closed window), run `launch.bat` again: finished files are kept and verified, it continues where it stopped.

Behind a corporate proxy set `HTTPS_PROXY` before launching. Every downloaded or built file is checked against
`data/bootstrap_manifest.json`; a mismatch stops with a message naming the file.

Check the data at any time:

```bat
.venv\Scripts\python.exe scripts\bootstrap_data.py --check
.venv\Scripts\python.exe -m mh370engine data
```

## What the first run should show

1. The top bar chip reads **engine connected** (if it reads *engine: data missing*, hover it: the tooltip lists the
   missing files; run `scripts\bootstrap_data.py`). The map shows the coastlines, the BTO arcs, the radar track and
   the search-coverage layers (evidence layers work even before any experiment).
2. Click **Configure**, set *Start from* to preset **B** (probabilistic VIIRS). For a first try set `replicas` to 1
   and, in the `solver` section (or under *Raw JSON*), `"smc": {"n_particles": 600}` and `"pt": {"n_iter": 100}`.
   Click **Launch**. (The
   form is generated from the YAML schema; it is the same config as the YAML files.) The *Events* tab shows the stages (one per
   observation time: 18:25 ... 00:19, then the final coverage stage) and the progress bar advances.
3. That run (B, 600 particles, 1 replica, PT 100 iterations, reachability, ranking) took **2.6 min** on 4 threads
   (Linux, 4-core VM). The default preset B (16 replicas x 1000 particles, pooled; see "Run time") takes
   about 41 min here (16 replicas, 4 at a time; measured), and an estimated 12-25 min on an 8-16 core desktop. A single small run is a smoke test, not a result: see "Before quoting a result" below.
4. When it completes: candidate trajectories coloured by family, the resting-point layer (accepted/rejected end
   points) and the latest particles appear on the map. Click a trajectory: the inspector shows altitude, speed,
   track, fuel and the **BTO and BFO predicted vs measured** plots with residuals. The *Run* tab shows ESS,
   tempering steps and family masses per stage; the ranking lists the candidates with their fit (chi-square),
   complexity, plausibility, posterior mass and unsearched probability, each criterion separate.

The same from the command line:

```bat
.venv\Scripts\python.exe -m mh370engine presets
.venv\Scripts\python.exe -m mh370engine run configs\experiments\B_probabilistic_viirs.yaml   (detached workers)
.venv\Scripts\python.exe -m mh370engine status
.venv\Scripts\python.exe -m mh370engine export <run_id> --geojson -o result.geojson
```

## Toggling evidence

Every observation has a mode: `hard` (accept/reject at `tol_sigma`), `prob` (full likelihood), `diag` (computed and
stored, not used) or `off`. In the UI, the experiment dialog's constraint rules map one-to-one to the YAML; in YAML,
add rules to a config that `extends` a preset (later rules win):

```yaml
name: B_without_viirs
extends: B
constraints:
  rules:
    - {match: {kind: viirs_light}, mode: "off"}                                   # VIIRS off
    # - {match: {kind: viirs_light}, mode: prob, meta: {p0: 0.5}}                 # VIIRS probabilistic (preset B)
    # - {match: {kind: viirs_light}, mode: hard, tol_sigma: 3, meta: {p0: 0.0}}   # VIIRS hard (preset A)
    # - {match: {kind: coverage}, mode: "off"}                                    # ignore searched areas
    # - {match: {kind: coverage}, mode: prob}                                     # POD-weighted (preset B)
    # strict: treat every searched layer (not the known gap) as fully searched and exclude it
    # - {match: {kind: coverage, meta.class: [confirmed_sonar, nominal_boundary, traced_derived, estimated, low_pod]},
    #    mode: hard, meta: {coverage_mode: strict}}
```

Presets: A strict (hard) VIIRS, B probabilistic VIIRS, C satellite only (VIIRS off), D sonar contradiction,
E minimum complexity, F evidence ablation (one run per removed group), G maximum coverage avoidance, H end-of-flight
sensitivity. See [SOLVER.md](SOLVER.md) and [CONSTRAINTS.md](CONSTRAINTS.md).

## Before quoting a result

A posterior statement needs several independent replicas. Preset B runs 16 (`replicas: 16`, `workers: 0` = one worker
process per core) and the **diagnostics** step of the replica that finishes last pools all completed replicas. In the
UI, select a run of the experiment (the last one to finish) and open the *Run* tab; the summary table shows two rows:

* **Replica agreement**: whether *single* replicas agree with each other. `structure converged` means sd(log Z) < 1 and
  the largest total-variation (TV) distance between two replicas' structural-family masses (autopilot-mode sequence,
  number of changes, turn sign) is < 0.2; `resting point converged` uses the TV of the masses in 1-degree end-latitude
  bands instead. "yes" means any one replica could be quoted.
* **Pooled (n replicas)**: the estimate to quote. All replicas are combined by their per-mode evidence
  (SOLVER.md section 2, "Pooling replicas"), with jackknife standard errors (`±`, R-1 degrees of freedom: for 95 % use
  ±2.1 se at 16 replicas). "predicted TV to a repeat" is the expected TV distance between this pooled answer and the
  answer of an independent repeat of the whole experiment; `pooled converged` / `resting point` "yes" means it is
  < 0.2 (for modes, families and end bands / for end bands only), log Z se < 0.5 and no autopilot mode is carried by
  a single replica.

The same numbers are in the diagnostics JSON (`replica_agreement`, `pooled`, `pooled.verdict`) and from the command
line: `python -m mh370engine compare <run_id> <run_id> ...` with the replicas' run ids.

**Status 2026-12-21** (SOLVER.md section 8, "Replica agreement after pooling"): on preset B, *Replica agreement*
reads **no** (single replicas split the mass differently between autopilot modes and between the 33-38°S and
24-29°S end regions), and *Pooled (16 replicas)* reads **resting point: yes, converged: no**. The pooled mode weights
and 1-degree end-band masses have standard errors of 0.02-0.08 (predicted TV to a repeat 0.13-0.17); two
independent 16-replica runs of the preset differed by TV 0.10 (modes) and 0.08 (end bands). Structural-family masses do not
meet the threshold (predicted TV 0.24). Quote pooled mode weights, end bands and the median end latitude with their
standard errors, never the masses of one run, and treat the 24-29°S share (≈ 0.15-0.2, ±30 %) as poorly determined.
The strict-coverage and VIIRS-off variants do not converge even pooled.

## Run time

The core is Numba CPU code. Replicas are independent processes (`workers`, one replica each at a time; `0` = one per
core, limited to one per 1.2 GB of free memory); the Numba kernels scale poorly beyond 1-2 threads per process, so
preset B uses `threads_per_worker: 1` and as many workers as cores. Expected wall time of the default preset B
(16 replicas x 1000 particles, `min_jump` rejuvenation, PT on replica 0 only, reachability, ranking, diagnostics):
41 min measured on the 4-core VM (4 workers; each replica 9-14 min single-threaded, the PT replica the longest).
On an 8-core desktop expect about 2 rounds of ~8-12 min, i.e. ~20-28 min; on 16 cores one round, ~10-15 min (estimates
from the per-replica time here, not measurements). Memory: about 0.9 GB per worker; `workers: 0` caps the worker count
at one per 1.2 GB of available RAM, so a 16-core machine with 16 GB runs fewer workers at once and takes longer. To
run faster at lower precision, set `replicas: 8` (standard errors grow by about √2; the resting-point verdict is then
usually "no"). A GPU is not used (see INSTALL.md, "GPU"). Measured numbers are in the verification notes below.

## Troubleshooting

* `engine runtime unavailable` with a numba/scipy import error: `.venv\Scripts\python.exe -m pip install -r
  requirements.txt` (use Python 3.11-3.13).
* Bootstrap `HTTP 403/407` or network errors: a proxy or firewall blocks `nsf-ncar-era5.s3.amazonaws.com` or
  `raw.githubusercontent.com`; allow them or set `HTTPS_PROXY`, then re-run.
* `checksum mismatch`: delete the named file and re-run the bootstrap.

## Verification notes (2026-12-21, Linux, 4-core VM, no GPU)

Measured in a fresh clone with a new venv (`./launch.sh`), current defaults (stratified SMC, fuel lookahead,
population moves; SOLVER.md section 2):

| step | time |
|---|---|
| bootstrap, first run (2.8 GB ERA5 + workbook + IGRF + coverage grids) | 212 s and 332 s (two clones) |
| B, 600 particles, 1 replica, PT 100 iterations + reachability + ranking, 4 threads | 2 min 36 s |
| B, 2000 particles, 2 replicas in parallel (2 threads each), SMC + ranking + diagnostics | 7.3-9.3 min (VIIRS hard: 12.3 min) |
| B, 4000 particles (old preset default), 2 replicas in parallel, SMC + ranking + diagnostics | 18-20 min |
| B, 4000 particles (old default), 1 replica single-threaded, 4 at a time, SMC only | 20.4 min each |
| B, 1000 particles + `min_jump` (new default), 1 replica single-threaded, 4 at a time, SMC only | 9-11 min each |
| **B as shipped** (16 replicas, workers auto = 4, PT on replica 0, reachability, ranking, diagnostics/pooling) | **41 min** |

A worker uses about 0.9 GB of RAM; the GPU is not used. Other jobs shared this machine during some measurements, so treat them as upper bounds.
