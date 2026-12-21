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
   (Linux, 4-core VM). The default preset (4000 particles x 2 replicas) takes about 20 min here (see "Run time").
   A single small run is a smoke test, not a result: see "Before quoting a result" below.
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

Run at least 2 (better 3) replicas and open the *Run* tab's diagnostics: `replica_agreement.converged` (structure) and
`resting_point_converged` (end-point distribution in 1-degree latitude bands). As of 2026-12-21 preset B does **not**
reach the documented agreement threshold at 2000-4000 particles: the replicas agree on the evidence (sd(logZ) < 1) but
split the mass differently between autopilot modes and sometimes between the -33..-37 and -25..-28 end regions
(SOLVER.md, "Replica agreement on preset B"). Treat family masses and region probabilities from one run as indicative.

## Run time

See the verification notes at the end of this file for the measured numbers. The core is Numba CPU code; it uses
all cores you give it (`resources.threads_per_worker`, and one worker process per replica). A GPU is not used (see
INSTALL.md, "GPU").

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
| B, 4000 particles (preset default), 2 replicas in parallel, SMC + ranking + diagnostics | 18-20 min |

The full default preset B adds PT (24 chains x 600 iterations) and reachability: expect roughly 30-40 min here. On an
8-16 core desktop CPU with both replicas in parallel and 4-8 threads each, expect roughly 8-15 min for the SMC part
and 15-25 min in total (an estimate from the scaling seen here, not a measurement). A worker uses about 0.9 GB of
RAM; the GPU is not used. Other jobs shared this machine during some measurements, so treat them as upper bounds.
