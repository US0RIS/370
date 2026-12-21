# MH370 engine - local UI launcher (PowerShell, Windows 10/11).
# Usage:  powershell -ExecutionPolicy Bypass -File launch.ps1 [server args, e.g. --port 8371]
$ErrorActionPreference = 'Stop'
Set-Location -Path $PSScriptRoot

$pyExe = $null; $pyArgs = @()
if (Get-Command py -ErrorAction SilentlyContinue) { $pyExe = 'py'; $pyArgs = @('-3') }
elseif (Get-Command python -ErrorAction SilentlyContinue) { $pyExe = 'python' }
if (-not $pyExe) { Write-Host 'Python 3.11+ not found. Install it from https://www.python.org/downloads/ and re-run.'; exit 1 }

if (-not (Test-Path '.venv\Scripts\python.exe')) {
    Write-Host '[launch] creating virtual environment .venv ...'
    & $pyExe @pyArgs -m venv .venv
    if ($LASTEXITCODE -ne 0) { Write-Host '[launch] venv creation failed'; exit 1 }
}
$vpy = Join-Path $PSScriptRoot '.venv\Scripts\python.exe'

Write-Host '[launch] installing / checking requirements ...'
& $vpy -m pip install --disable-pip-version-check -q --upgrade pip | Out-Null
& $vpy -m pip install --disable-pip-version-check -q -r requirements.txt
if ($LASTEXITCODE -ne 0) { Write-Host '[launch] pip install failed'; exit 1 }

if (-not (Test-Path 'mh370engine\ui\basemap\ne_50m_land.geojson')) {
    Write-Host '[launch] fetching offline basemap (one time) ...'
    & $vpy scripts\fetch_basemap.py
}

Write-Host '[launch] starting server on http://127.0.0.1:8370 (Ctrl+C to stop)'
& $vpy -m mh370engine.server --open @args
