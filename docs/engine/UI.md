# Local graphical application (mh370engine/server + mh370engine/ui)

ADR-12 in [ARCHITECTURE.md](ARCHITECTURE.md). Install and launch: [INSTALL.md](INSTALL.md).

The app is a FastAPI server at **http://127.0.0.1:8370** (local only) that serves a single-page web app and a REST +
WebSocket API. **The server and the browser never do science.** Experiments are created, validated, run, paused,
resumed and stopped by the runtime (`mh370engine.runtime`, [RUNTIME_API.md](RUNTIME_API.md)). The server reads the
runtime's SQLite store and sends control commands. The only computation in the server is display geometry for
evidence layers (iso-BTO loci from the project's validated satcom forward model, discs and buffers around published
points) and display aggregation in the browser (histograms, heatmap, decimated polylines).

## Runtime modes (shown in the top-bar chip)

| mode | when | what works |
|---|---|---|
| `engine connected` | `mh370engine.runtime` imports and the store opens (default `runs/mh370.sqlite`, or `--store PATH`) | everything |
| `engine runtime unavailable` | the runtime cannot be imported (the reason is in the chip tooltip and in `/api/info`) | evidence layers, measuring, import/export of static layers. Experiment endpoints answer HTTP 503 |
| `FIXTURE (dev only)` | only with the explicit flag `--fixture tests/ui/fixtures/fixture_run.json` | a synthetic recorded run for UI development and tests. A red banner is shown on every page, every API payload carries `fixture: true`, launching is disabled. **Never a default and never shown as results** |

## Screen layout

* **Top bar:** runtime chip; experiment and run selectors; Start / Pause / Resume / Stop (these call
  `rt.resume/pause/stop`, which are cooperative: they take effect at the next stage boundary, with a checkpoint);
  run progress; **Configure** (experiment config editor); **Import** / **Export** GeoJSON.
* **Left panel:** the evidence-class legend, then the layers in groups (Search coverage, Evidence, Models, Engine
  results, Imported). Each layer has a toggle, an evidence badge, a legend and an opacity slider. The `basemap` link
  toggles the graticule and the bathymetry hillshade and sets the hillshade opacity. The BTO-arc layer has an
  altitude selector (the arcs are recomputed by the server at that altitude).
* **Map:** MapLibre GL JS, offline. Bottom-left: coordinate readout (decimal degrees and DMS) and scale bar. **Measure**
  tool: click points to get the cumulative great-circle distance in km and NM and the true bearing of the last leg;
  double-click or Esc ends it. **Fit** zooms back to the flight area. Clicking a feature opens a popup with its
  properties, source and confidence notes. Clicking a candidate trajectory or a resting location opens the inspector.
* **Right panel** (collapsible):
  * *Trajectory*: summary (family, kind, weight, log-likelihood and log-prior, chi2, legs and complexity, resting
    point, P(unsearched), number of constraint violations); a timeline with play/pause and speed (60x, 300x, 1200x),
    synchronised with a playhead on the map and a vertical marker in every plot; a live state readout; and plots of
    altitude, TAS/GS, heading/track, fuel, vertical speed, leg program, BTO and BFO predicted vs measured, BTO/BFO
    residuals with ±3 lines, and all constraint residuals as bars (violations in red). Hovering one plot moves the
    cursor in all of them.
  * *Run diagnostics*: run status, families (alive or dead, killed by which observation at which stage), analyses
    (contradiction verdicts etc.), the convergence rows from the diagnostics step (replica agreement of single
    replicas, and the pooled estimate of all completed replicas with standard errors and its verdict; QUICKSTART.md
    "Before quoting a result"), and plots of the objective (cumulative log Z per stage), search progress (ESS,
    alive particles, number of families), the weighted resting-latitude distribution of accepted trajectories, a
    histogram of rejected resting points, and the complexity of retained trajectories.
  * *Live feed*: events streamed from the store (stage, progress, discovery, family_died, verdict, warning, error).

## Visual convention: the four evidence classes

Every feature carries an `evidence` property, and the style follows it everywhere: map, legend and badges.

| class | meaning | lines | points | areas | badge |
|---|---|---|---|---|---|
| **observed** | measured or documented directly: ADS-B track, published radar points, iso-BTO arcs of measured BTOs, the VIIRS pixel as imaged, debris finds, AusSeabed-confirmed sonar coverage | solid, opaque | filled dot with white rim | plain translucent fill, solid outline | solid border |
| **inferred** | derived from observations through a stated model or tracing, with uncertainty: radar uncertainty discs, the straight-line radar track, ±2σ BTO bands, VIIRS parallax line and FL250–450 region, traced OI-2018 coverage, nominal boxes, the OI 2025–27 zone, geometric search gaps | dashed (4-3) | translucent dot with outline | lighter fill (hatched where noted), dashed outline | dashed border |
| **modelled** | trajectory-model output: engine candidates, resting locations, density, particles; earlier project-experiment paths (E02) | solid thin, colour = family | hollow ring | heatmap | purple, tinted |
| **speculative** | conditional on unverified evidence or assumed geometry: the E05 route through the VIIRS candidate, ship-AIS "probably searched" footprints, any imported GeoJSON without an `evidence` property | dotted (1-2), low opacity | small hollow dotted ring | faint fill, dotted outline | dotted border |

Within engine results, *accepted* trajectories and resting points use the family colours. *Rejected* ones are grey,
with dashed lines and hollow circles. The accepted flag is the runtime's `summary.accepted` / `admissible` / `feasible`
/ `hard_ok`. If none of these is present, a trajectory counts as accepted when it has a finite log-likelihood and an
inference kind (posterior, map, family_rep, feasible, best_fit, pt, joined). Family colours come from a
colour-blind-safe palette (Paul Tol), assigned by sorted family name.

## Layers

| id | title | class | source |
|---|---|---|---|
| `flight_track` | ADS-B track KLIA–IGARI, last ADS-B point, published radar points (IGARI 17:21, Pulau Perak 18:02:59, 18:22:12), straight-line radar track | observed (track: inferred) | `data/raw/adsb/sladen_all-combined.csv`; `data/raw/radar/published_radar_fixes.csv`; Factual Information 2015; Ashton et al. 2015 |
| `radar_regions` | discs: 18:22:12 r = 2 NM (stated ±1–2 NM); IGARI r = 4.2 NM (caption "~3.2 NM after IGARI", direction not published); Pulau Perak r = 5 NM (**assumed display radius**, only "over Pulau Perak" is published) | inferred | same; the basis is in each feature's `basis` property |
| `bto_arcs` | iso-BTO loci for 18:25:27 (R600 log-on, −4,600 µs), 18:28:05, 19:41, 20:41, 21:41, 22:41, 00:11, 00:19:29 (R600, −4,600 µs), with ±2σ bands (σ = 29 µs, 62 µs for R600). Drawn at FL350, the 7th arc at sea level; `?alt_ft=` redraws all arcs at another altitude. There is no arc for the 23:14 call (BFO only) | arc observed, band inferred | Inmarsat SU log CSV; ATSB Jun-2014 satellite ephemeris; bias −495,679 µs; `src/satcom.py` (E01), or `mh370engine.obs.satcom` if it exposes `bto_model`, `geodetic_to_ecef`, `ecef_to_geodetic` and `load_ephemeris` |
| `viirs` | DNB pixel as imaged (94.1292E 5.3686N, 18:55:37); parallax line for 0–45,000 ft (linear in altitude, from the E05 38,000 ft correction); FL250–450 region buffered by 2σ = 1.7 km (σ = 0.75 km footprint ⊕ 0.4 km geolocation, ADR-10) | pixel observed (identification unverified), rest inferred | Ulich & Bodin 2026 via mh370map.com; experiments/E05 |
| `debris` | 41 recovered items; filled = officially confirmed / almost certain / highly likely, hollow = other or unconfirmed | observed | `data/raw/docs/debris_finds_gmkf.csv` (registry D040: secondary compilation that cites Malaysia/ATSB item numbers; https://raw.githubusercontent.com/gmkf7vfyfb-web/MH370-Revisited/HEAD/data/debris_finds.csv) |
| `cov_confirmed` | 2014–17 sonar/bathymetry coverage, `prov_class=confirmed` | observed | AusSeabed L3 grids via the E08 mask (`deliverables/mh370_overview.geojson`) |
| `cov_traced` | OI 2018 covered seabed, `traced_derived` (1–2 km edge accuracy) | inferred | `data/raw/search_coverage/oi-2018-coverage-traced.geojson` (+ PROVENANCE.md) |
| `cov_nominal` | Bluefin-21 2014 area, OI 2018 site boxes, CAPTION outline: boundaries, not swaths | inferred | `data/raw/search_coverage/*` |
| `cov_estimated` | OI 2025–26 and 2026–27 ship-AIS footprints | speculative | `oi-2025-ship.geojson`, `oi-2026-ship.geojson` |
| `search_gaps` | holes (≥ 20 km²) in the union of confirmed and traced coverage, plus the OI-2018 Site-4-north "reported but unmapped" strip. Geometry only, not a POD statement; the engine's convolved-coverage gaps (ADR-9) belong in run layers | inferred | derived |
| `search_current` | OI 2025–27 target zone (boundary as described) and the latest ship footprint | inferred / speculative | `oi-2025-zone.geojson`, `oi-2026-ship.geojson` |
| `project_paths` | E02 ensemble median and 95 % end interval (modelled); E05 route through the VIIRS candidate and the unmodelled 18:22–19:41 segment (speculative). Pre-engine experiments, not engine results | modelled / speculative | `deliverables/mh370_overview.geojson` |
| `candidates` | retained trajectories of the selected run (≤ 200, decimated to ≤ 160 points), colour = family | modelled | `Store.get_trajectories` + `get_history` |
| `resting` | end points of retained trajectories, accepted vs rejected | modelled | trajectory `summary.end_lat/end_lon` |
| `density` | weighted heatmap of accepted resting points (weights normalised to the maximum) | modelled | same |
| `particles` | latest particle snapshot (≤ 2000), opacity = weight; pushed live over the WebSocket after each stage | modelled | `Store.latest_particles` |

**Basemap.** Natural Earth 1:50m land and coastline (public domain) and a 5° graticule. Optional bathymetry
hillshade: Geoscience Australia / AusSeabed MH370 150 m bathymetry (CC BY 4.0) at about 600 m resolution. It covers
the 2014–17 survey corridor and the survey ships' transit lines only. **There is no global bathymetry:** GEBCO
(www.gebco.net), NOAA ETOPO (www.ngdc.noaa.gov) and the Natural Earth CDN (naciscdn.org) were not reachable when
this was built. Natural Earth is fetched from raw.githubusercontent.com (nvkelso/natural-earth-vector) instead. No
text labels are drawn on the map (no glyph server offline); names are in popups.

## REST and WebSocket API

Interactive OpenAPI docs: http://127.0.0.1:8370/api/docs. Time is seconds since 2014-03-07T00:00:00Z.

| method | path | notes |
|---|---|---|
| GET | `/api/health`, `/api/info` | runtime mode, evidence and coverage class definitions |
| GET | `/api/layers` | catalogue: id, title, group, evidence, default visibility, style hints, legend, scope (`static` or `run`), url |
| GET | `/api/layers/{id}` | GeoJSON; `bto_arcs?alt_ft=0..50000` |
| GET | `/api/evidence/bto` | the BTO table used for the arcs (measured values for the BTO plot) |
| POST | `/api/geojson/import` | multipart field `file`; validated, kept under `runs/ui_imports/`; listed as layer `import:<id>` |
| GET/DELETE | `/api/imports/{id}` | |
| GET | `/api/export/geojson?layers=a,b&run_id=` | one FeatureCollection; each feature gets `layer` |
| GET | `/api/schema`, `/api/presets`, `/api/presets/{id}` | from `rt.config_schema()`, `rt.list_presets()`, `rt.load_config()` |
| POST | `/api/validate` `{config}` | `rt.validate_config` |
| GET/POST/PUT | `/api/drafts[/{id}]` | configs edited but not launched (`runs/ui_drafts/*.json`), validated on save |
| GET | `/api/experiments`, `/api/experiments/{id}` | experiments with their runs |
| POST | `/api/experiments` `{config}` | validate, then `rt.launch(cfg, store, detach=True)`; returns `run_ids` |
| POST | `/api/runs/{run_id}/{start\|pause\|resume\|stop}` | start = resume (respawn from checkpoint if needed) |
| GET | `/api/runs/{id}`, `/stages`, `/analyses`, `/particles.geojson[?stage=]`, `/trajectories`, `/trajectories.geojson`, `/resting.geojson`, `/trajectories/{traj_id}`, `/export.geojson` | read-only store access; `trajectories/{traj_id}` returns the full state history arrays plus the trajectory row |
| GET | `/api/compare?run_ids=a,b`, `/api/events?after=&run_id=`, `/api/resources` | |
| WS | `/ws/live?run_id=&after=` | sends `hello`, then every 0.5 s new `event`s; after `stage`/`discovery` events a `particles` FeatureCollection; every 2 s the run `status`. Send `{"run_id": ...}` to switch the subscription |

## Experiment configuration form

**Configure** loads the JSON schema from the runtime and builds a form from it: objects become fieldsets; enums
become selects; there are booleans, numbers with min/max, strings and comma lists. Maps whose values are flat
objects become tables, and so do arrays of flat objects, e.g. `constraints.rules`
(`match / mode hard|prob|diag|off / tol_sigma / sigma / sigma_scale / meta / note`), which is where per-observation
constraint modes and uncertainty overrides are set. Untyped fields (distribution specs) and free objects become
JSON inputs. Fields left untouched are omitted, so presets (`extends`) keep their defaults. You can start from a
preset, a saved draft or an existing experiment. The raw JSON is editable too. **Validate** calls the runtime
validator, **Save draft** stores the config without running it, and **Launch** validates and launches.

## Wired vs pending (state on 2026-12-21)

* Wired to the real runtime API (tested against `mh370engine.runtime.store.Store` in `tests/ui/test_real_store.py`):
  experiments, runs, stages, families, particles, trajectories and histories, events, analyses, resources, schema,
  presets, validate, launch, pause/resume/stop, compare, export.
* The runtime's trajectory `summary` does not yet carry per-observation `residuals`, `predicted`, `measured`,
  `obs_t` or `violations`. The inspector draws the BTO/BFO-vs-prediction, residual and violation plots when these
  keys are present, and otherwise shows the measured BTOs and says that predictions are missing. `history` holds
  `t, lat, lon, alt, gs, trk, tas, fuel, leg_index`. The plots also use `vs`, `hdg`, `mass` if they are added;
  vertical speed otherwise comes from a finite difference of altitude, labelled as such.
* `mh370engine.obs` does not exist yet. The BTO arcs use `src/satcom.py` until it exposes the functions listed above.
* Engine-computed search gaps and convolved coverage (ADR-9) are not in the store API yet. `search_gaps` is the
  geometric stand-in described above.

## Tests

`python -m pytest tests/ui` runs the API tests (FastAPI TestClient: fixture mode, a stub with exactly the documented
runtime API, the real Store, unavailable mode) and a Playwright smoke test (Node `playwright`, chromium). The smoke
test loads the page in fixture and in default mode, toggles layers, changes an opacity, measures a distance, opens a
trajectory, scrubs and plays the timeline, opens run diagnostics, the live feed and the config form, and fails on
any browser console error. Screenshots: `tests/ui/screenshots/{fixture,default}/*.png`.
`tests/ui/fixtures/make_fixture.py` regenerates the synthetic fixture.
