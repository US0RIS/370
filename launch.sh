#!/usr/bin/env bash
# MH370 engine - local UI launcher (Linux / macOS).
# Creates .venv (first run), installs requirements.txt, fetches the offline basemap if missing, builds the engine data
# caches from public sources (scripts/bootstrap_data.py, first run only), starts the server at
# http://127.0.0.1:8370 and opens the browser. Extra arguments go to the server (e.g. ./launch.sh --port 8371).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
command -v "$PY" >/dev/null || { echo "python3 (3.11+) not found"; exit 1; }
if [ ! -x .venv/bin/python ]; then
  echo "[launch] creating virtual environment .venv ..."
  "$PY" -m venv .venv
fi
VPY=.venv/bin/python
echo "[launch] installing / checking requirements ..."
"$VPY" -m pip install --disable-pip-version-check -q --upgrade pip >/dev/null
"$VPY" -m pip install --disable-pip-version-check -q -r requirements.txt
if [ ! -f mh370engine/ui/basemap/ne_50m_land.geojson ]; then
  echo "[launch] fetching offline basemap (one time) ..."
  "$VPY" scripts/fetch_basemap.py || echo "[launch] basemap download failed; map will lack coastlines"
fi
echo "[launch] checking engine data (first run: downloads ~3 GB of public ERA5 data and builds caches) ..."
if ! "$VPY" scripts/bootstrap_data.py; then
  echo "[launch] WARNING: data bootstrap did not finish - the UI starts, but experiments cannot run until"
  echo "[launch]          $VPY scripts/bootstrap_data.py completes (re-running continues where it stopped)."
fi
echo "[launch] starting server on http://127.0.0.1:8370 (Ctrl+C to stop)"
exec "$VPY" -m mh370engine.server --open "$@"
