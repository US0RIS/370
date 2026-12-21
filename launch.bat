@echo off
REM MH370 engine - local UI launcher for Windows 10/11.
REM Creates .venv (first run), installs requirements.txt, fetches the offline basemap if missing, builds the engine
REM data caches from public sources (scripts\bootstrap_data.py; first run only), starts the server at http://127.0.0.1:8370 and opens the browser. Extra arguments go to the server,
REM e.g.  launch.bat --port 8371   or   launch.bat --store D:\runs\mh370.sqlite
setlocal
cd /d "%~dp0"

set "PY="
REM prefer a Python version with wheels for every requirement (numba, rasterio, h5py): 3.13, 3.12, 3.11
for %%V in (3.13 3.12 3.11) do (
  if not defined PY ( py -%%V -c "import sys" >nul 2>nul && set "PY=py -%%V" )
)
if not defined PY (
  where py >nul 2>nul && set "PY=py -3"
)
if not defined PY (
  where python >nul 2>nul && set "PY=python"
)
if not defined PY (
  echo Python 3.11+ not found. Install it from https://www.python.org/downloads/ ^(tick "Add python.exe to PATH"^) and re-run.
  pause
  exit /b 1
)

if not exist ".venv\Scripts\python.exe" (
  echo [launch] creating virtual environment .venv ...
  %PY% -m venv .venv || goto :fail
)
set "VPY=.venv\Scripts\python.exe"

echo [launch] installing / checking requirements ...
"%VPY%" -m pip install --disable-pip-version-check -q --upgrade pip >nul
"%VPY%" -m pip install --disable-pip-version-check -q -r requirements.txt || goto :fail

if not exist "mh370engine\ui\basemap\ne_50m_land.geojson" (
  echo [launch] fetching offline basemap ^(one time^) ...
  "%VPY%" scripts\fetch_basemap.py || echo [launch] basemap download failed - the map will show no coastlines until it succeeds.
)

echo [launch] checking engine data (first run: downloads ~3 GB of public ERA5 data and builds caches, 10-40 min) ...
"%VPY%" scripts\bootstrap_data.py
if errorlevel 1 (
  echo [launch] WARNING: data bootstrap did not finish - the UI will start, but experiments cannot run until
  echo [launch]          "%VPY%" scripts\bootstrap_data.py   completes ^(re-running continues where it stopped^).
)

echo [launch] starting server on http://127.0.0.1:8370  ^(close this window or press Ctrl+C to stop^)
"%VPY%" -m mh370engine.server --open %*
goto :eof

:fail
echo [launch] FAILED - see the messages above.
pause
exit /b 1
