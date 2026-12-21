# Runtime API (for server/UI consumers)

Status: binding for `mh370engine/server` and `mh370engine/ui`. Owner: solver/runtime workstream.
Everything here is importable without starting any computation. All functions are synchronous and
thread-safe to call from a FastAPI worker (each call opens its own SQLite connection).

## 1. Entry points (`mh370engine.runtime`)

```python
from mh370engine import runtime as rt

cfg  = rt.load_config('configs/experiments/A_strict_viirs.yaml')   # dict, validated, presets merged
errs = rt.validate_config(cfg_dict)        # list[str]; [] = valid (JSON schema + semantic checks)
sch  = rt.config_schema()                  # dict: JSON schema (also configs/experiments/schema.json)
rt.list_presets()                          # [{'id':'A','name':...,'path':...,'description':...}, ...]

run_ids = rt.launch(cfg_or_path, store='runs/mh370.sqlite', detach=True)
#   creates the experiment row + one run per replica (and per ablation for preset F), spawns a worker
#   process per run (multiprocessing 'spawn', Windows-safe), returns immediately when detach=True.
rt.pause(run_id, store=...)     # cooperative: worker checkpoints at the next stage/tempering boundary and idles
rt.resume(run_id, store=...)    # if the worker is alive -> continue; if not (crash/reboot) -> respawn from checkpoint
rt.stop(run_id, store=...)      # cooperative: checkpoint, status 'stopped', worker exits
rt.status(run_id=None, store=...)   # dict (one run) or list of dicts (all runs), see Run row below
rt.compare(run_ids, store=...)      # dict: per-run summary + pairwise differences (logZ, family masses, end points, verdicts)
rt.export_geojson(run_id, path=None, store=..., kinds=None) -> dict  # FeatureCollection (also written if path)
```

CLI (same functions): `python -m mh370engine run <config.yaml> [--store P] [--foreground]`,
`pause|resume|stop <run_id>`, `status [run_id]`, `export <run_id> --geojson [-o file]`,
`compare <run_id> <run_id>...`, `presets`, `validate <config.yaml>`.

Control can also be issued by writing a file `runs/control/<run_id>.flag` containing `pause`, `run` or `stop`
(used when the DB is unavailable; the table takes precedence when both exist and are newer).

## 2. Store (`mh370engine.runtime.store.Store`)

```python
from mh370engine.runtime.store import Store
s = Store('runs/mh370.sqlite')        # creates schema, WAL mode, busy_timeout 30 s
```
Read methods (the server should only use these + control):

| method | returns |
|---|---|
| `list_experiments()` | list of experiment dicts |
| `get_experiment(exp_id)` | dict incl. `config` (parsed) |
| `list_runs(experiment_id=None, status=None)` | list of run dicts |
| `get_run(run_id)` | run dict (see columns) incl. parsed `result` |
| `get_stages(run_id)` | list of stage dicts ordered by stage |
| `latest_particles(run_id)` | dict of numpy arrays: `lat, lon, w, family(str), loglik, t` (stage snapshot) or None |
| `particles_at(run_id, stage)` | same, for one stage |
| `get_trajectories(run_id, kind=None, family=None, preserved=None, limit=200)` | list of dicts (no history) |
| `get_history(traj_id)` | dict of numpy arrays `t, lat, lon, alt, gs, trk, tas, fuel, leg_index` |
| `get_families(run_id)` | list of family dicts |
| `events_since(after_id=0, run_id=None, types=None, limit=1000)` | list of event dicts ordered by id (poll this for the live feed) |
| `latest_resources(run_id=None, n=1)` | resource samples |
| `get_analyses(run_id, kind=None)` | list of analysis dicts (parsed `result`) |
| `get_control(run_id)` / `set_control(run_id, command)` | 'run' / 'pause' / 'stop' |
| `get_layers(run_id, name=None)` | list of `{run_id, name, geojson (FeatureCollection), meta, created_at}`; name `coverage_gaps:<obs_id>` = ADR-9 convolved-coverage gaps |
| `latest_checkpoint(run_id)` | `{path, stage, bytes, sha256, created_at}` or None |

### Tables (SQLite, WAL)
* `experiments(id, name, preset, config_yaml, config_hash, created_at)`
* `runs(id, experiment_id, replica, seed, label, status, pid, host, created_at, started_at, updated_at,
  finished_at, progress, stage, n_stages, message, result_json, checkpoint_path)`;
  `status ∈ {queued, running, paused, stopping, stopped, completed, failed}`; `progress ∈ [0,1]`.
* `stages(run_id, stage, t_obs, label, n_temper, ess, log_z_inc, log_z, n_alive, acc_rate, n_families, wall_s, created_at)`
* `particles(run_id, stage, t, blob, created_at)` — zlib-compressed npz snapshot of a subsample (≤ 2000) at the stage time.
* `trajectories(id, run_id, kind, family, weight, loglik, log_prior, n_legs, params_json, summary_json, history, preserved, created_at)`;
  `kind ∈ {posterior, map, family_rep, feasible, best_fit, discovery, backward, joined, pt}`.
  `summary_json` (parsed as `summary` by `get_trajectories`) has `end_lat, end_lon` (+ `end_t`, `complexity`,
  `source`, `structure`, ... depending on kind) and, for every stored trajectory, the per-observation keys:
  `residuals {obs_id: z}` (standardised; signed when the model gives a signed scalar residual, else |z| max over components),
  `predicted {obs_id: value or [values]}` (model `diag['predicted']`), `measured {obs_id: value or [values]}` (numeric
  `Observation.value`), `obs_t {obs_id: t}`, `violations {obs_id: bool, 'physics': bool}` (HARD observation outside its
  tolerance; physics invalid), `obs_mode {obs_id: hard|prob|diag}`. Observations are evaluated in PROB mode for these
  diagnostics; solver weights are unaffected. Feasibility witnesses also carry `z` and `probabilistic: false`.
* `get_history(traj_id)` arrays (≤ 400 samples): `t, lat, lon, alt, gs, trk, hdg, vs, tas, fuel, leg_index`.
* `layers(run_id, name, geojson, meta_json, created_at)` — map layers per run. The runner stores
  `coverage_gaps:<obs_id>` when a loaded coverage observation model exposes `coverage_gaps_geojson(obs)` (or
  `gaps_geojson(obs)`) returning a FeatureCollection (contract for the obs workstream; ADR-9 convolved coverage).
* `families(run_id, family, key_json, first_stage, last_stage, status, killed_by, mass, log_evidence, n_particles, updated_at)`
* `events(id, run_id, ts, type, level, payload_json)`; `type ∈ {status, stage, progress, discovery, family_born,
  family_died, checkpoint, resource, warning, error, verdict, analysis, log}`.
* `checkpoints(run_id, stage, path, bytes, sha256, created_at)`
* `control(run_id, command, issued_at)`
* `resources(run_id, ts, cpu_pct, rss_mb, sys_mem_pct, gpu_util, gpu_mem_mb)`
* `analyses(id, run_id, kind, result_json, created_at)`; `kind ∈ {contradiction, ranking, diagnostics, reachability, families, comparison, feasibility}`.

### Event payloads (JSON)
* `stage`: `{stage, t, label, ess, log_z, n_alive, n_families, acc_rate}`
* `progress`: `{progress, stage, n_stages, evals, wall_s}`
* `discovery`: `{what: 'new_family'|'new_feasible_region'|'new_best_fit', traj_id, family, loglik, detail}`
* `family_died`: `{family, stage, killed_by}`
* `verdict`: `{subset: [groups], verdict: 'not_found'|'not_found_in_model_class'|'numerically_infeasible'|'proved_infeasible'|'feasible', detail}`
* `resource`: `{cpu_pct, rss_mb, sys_mem_pct, gpu_util, gpu_mem_mb}`

## 3. Run result (`get_run(run_id)['result']`)
Keys present depending on the pipeline: `problem` (stages, skipped observations, constraint audit, observations with
geo, core references, prior space), `smc` (status, logZ, ess, families [{family, mass, log_evidence, ess,
n_particles}], structural_families {name: {first_stage, last_stage, status, killed_by, mass}}, records (per stage),
end_lat_q/end_lon_q [2.5,16,50,84,97.5 %], diag_summary (DIAG observations on the posterior, e.g. coverage
posterior_mean_p_not_detected), verdict/verdict_note when no admissible particle exists), `pt` (rhat, swap_acc,
acceptance, end quantiles), `feasibility` (verdict, detail, witness, runs; probabilistic=false), `contradiction`
(deletion_filter {iis, tests, label}, minimal_relaxation, residual_attribution, verdict), `reachability`
(proved_infeasible, violations, bands, assumption), `backward`, `mitm` (candidates with loglik_forward), `ranking`
(criteria with meaning, candidates with pareto_front and rank_by), `diagnostics` (smc, parameter_coverage,
replica_agreement), `headline`, `n_evals`. A failed run has `error` and `traceback`.
`status == 'failed'` with message `CoreNotAvailable: ...` means a core module (evidence/obs/traj) is missing.

## 4. Experiment config
See `configs/experiments/schema.json` (JSON schema, draft 2020-12) and docs/engine/SOLVER.md. Presets A–H are
`configs/experiments/{A..H}_*.yaml`; a config may `extends: A` and override keys (deep merge).
