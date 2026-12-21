# Installing and launching the MH370 engine UI

**Start with [QUICKSTART.md](QUICKSTART.md)** (exact first-run steps, download size, what to expect).

Requirements: Python 3.11-3.13 (3.13 tested; the launchers prefer 3.13/3.12/3.11 when several are installed, because
every requirement has wheels for them). The browser can be any recent Chrome, Edge or Firefox with WebGL.
After the first setup (which downloads ~3 GB of public ERA5 data, see below) no internet connection is needed: MapLibre GL JS, uPlot and the basemap are stored in the
repository (`mh370engine/ui/vendor`, `mh370engine/ui/basemap`). No API keys are needed.

## Windows 11

1. Install Python from https://www.python.org/downloads/ (tick *Add python.exe to PATH*; the `py` launcher also works).
2. Double-click **`launch.bat`** in the repository folder, or run it from a terminal:
   ```bat
   launch.bat
   launch.bat --port 8371 --store D:\mh370\runs\mh370.sqlite
   ```
   On the first run it creates `.venv`, installs `requirements.txt`, downloads the Natural Earth basemap if it is
   missing, builds the engine data caches (`scripts/bootstrap_data.py`, below), starts the server and opens http://127.0.0.1:8370 in the default browser. Later runs start in a few
   seconds. Close the window, or press Ctrl+C, to stop the server. Running experiments are separate worker
   processes: they keep running and can be paused, resumed or stopped from the UI the next time it is opened.
3. PowerShell alternative: `powershell -ExecutionPolicy Bypass -File launch.ps1`.

## Linux / macOS

```bash
./launch.sh                 # creates .venv, installs, fetches the basemap if missing, serves, opens the browser
./launch.sh --port 8371 --store /data/mh370/runs/mh370.sqlite
```

## Manual

```bash
python -m venv .venv && . .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python scripts/fetch_basemap.py                    # once; --no-bathy to skip the hillshade, --vendor to refresh JS libs
python scripts/bootstrap_data.py                   # once: engine data caches (~3 GB download), idempotent
python -m mh370engine.server --open                # http://127.0.0.1:8370
```

Server options: `--host` (default 127.0.0.1; keep it local: there is no authentication), `--port` (8370),
`--store` (default `runs/mh370.sqlite`), `--open` (open the browser), and `--fixture PATH` (**development only**,
see [UI.md](UI.md)).

## What the fetch script downloads

| file | from | size |
|---|---|---|
| `mh370engine/ui/basemap/ne_50m_land.geojson`, `ne_50m_coastline.geojson`, `ne_110m_land.geojson` | raw.githubusercontent.com/nvkelso/natural-earth-vector (public domain) | 2.5 MB |
| `mh370engine/ui/basemap/bathy_hillshade.png` + `.json` | AusSeabed MH370 150 m bathymetry (CC BY 4.0, S3 `ausseabed-public-bathymetry`), read through GDAL `/vsicurl` with `rasterio`, or built from `data/cache/bathy/bathy_ov4.npz` if present | 1 MB |
| `mh370engine/ui/vendor/*` (only with `--vendor`) | registry.npmjs.org tarballs, sha512-checked | 1.7 MB |

If the bathymetry step fails (no `rasterio`, or no network), the map works without the hillshade. GEBCO and NOAA
ETOPO were not reachable from the build environment, so there is no global bathymetry option.

## Engine data (`scripts/bootstrap_data.py`)

The engine reads caches under `data/cache/` that are not in git. The bootstrap builds them from public sources,
is idempotent (re-running skips finished items and continues an interrupted run), prints progress, and checks every
result against `data/bootstrap_manifest.json`. `--check` only reports; `python -m mh370engine data` does the same
from the engine CLI. Items: ERA5 subsets and cube (public NSF-NCAR mirror, ~3.0 GB transferred), IGRF declination
(computed with ppigrf), fuel-model tables (Ulich workbook, 2.4 MB, SHA-256 checked, extracted locally; see
MODELS.md section 3), search-coverage grids (computed from committed inputs). Behind a proxy, set `HTTPS_PROXY`.

## GPU (optional)

The numerical core (propagator, atmosphere, fuel) is Numba CPU code; it does not use the GPU. `mh370engine/xp.py`
can switch array code to CuPy (`MH370_XP=cupy`, needs `pip install cupy-cuda12x`, CUDA 12.8+ driver for an RTX
50-series card), but no core module opts in yet, so installing CuPy brings no speed-up today. Nothing requires it.

## The engine runtime

The UI needs `mh370engine.runtime` and the numerical core to show and control experiments. If they cannot be
imported (for example, a missing package such as numba), the top-bar chip reads **engine runtime unavailable** and its
tooltip gives the import error. If the packages are there but the data caches are not, the chip reads **engine: data
missing** and launching an experiment answers with the list of missing files and the bootstrap command. The evidence
layers still work. Install the runtime's own requirements (its section of `requirements.txt`) to enable it.

## Tests

```bash
pip install pytest httpx
python -m pytest tests/core tests/solver tests/runtime tests/ui   # tests/ui browser smoke test needs Node + playwright
```
