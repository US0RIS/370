"""First-run data bootstrap: build every gitignored cache the engine needs from public sources.

    python scripts/bootstrap_data.py            # build what is missing (idempotent), with progress output
    python scripts/bootstrap_data.py --check    # report only; exit 1 if something required is missing
    python scripts/bootstrap_data.py --verify   # re-hash existing files against data/bootstrap_manifest.json
    python -m mh370engine data [--fetch]        # same report / build from the engine CLI

Items (all written under data/cache/, which is gitignored):

  era5_nc     data/cache/era5_{u,v,t,z}_2014030{7,8}.nc   ERA5 pressure-level subsets (hourly 15-23 Z on 7 Mar and
              00-02 Z on 8 Mar 2014, 27 levels 100-1000 hPa, 50S-25N, 55-125E), read by HTTP range requests from the
              public NSF-NCAR ERA5 mirror (s3://nsf-ncar-era5, https://nsf-ncar-era5.s3.amazonaws.com, no account).
              The source files store one global hour per HDF5 chunk, so ~3 GB are transferred for ~170 MB kept.
  era5_cube   data/cache/era5_cube_f32.npz   compact float32 cube (mh370engine.physics.atmosphere.build_cube).
  igrf        data/cache/igrf_decl_20140308.npz   IGRF declination grid computed locally with ppigrf.
  fuel_wb     data/cache/fuel/ulich_9M-MRO_fuel_model_v5.6.xlsm   B. Ulich's public '9M-MRO Fuel Model' V5.6
              workbook, downloaded from a commit-pinned public GitHub copy and SHA-256 checked (never committed).
  fuel_tables data/cache/fuel/tables.json   performance grids extracted locally from the workbook (openpyxl, no
              macros), same procedure as experiments/E09_fuel_model/extract_tables.py.
  coverage    data/cache/coverage_engine_<hash>.npz   convolved seabed-search coverage per layer, built locally from
              committed inputs (experiments/E08_search_coverage/coverage_mask_0p005.npz, data/raw/search_coverage/).

Checksums: data/bootstrap_manifest.json (committed) holds the expected SHA-256 of the workbook (exact) and of the
data arrays of the ERA5 subsets, the cube and the fuel tables (exact: these are copies of published numbers), and
numerical fingerprints with tolerances for the locally computed IGRF and coverage grids (floating-point results can
differ in the last bits across platforms and library versions). What was built is recorded in
data/cache/bootstrap_state.json.
"""
from __future__ import annotations

import hashlib
import io
import json
import os
import sys
import time
import urllib.error
import urllib.request

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
CACHE = os.path.join(ROOT, 'data', 'cache')
MANIFEST = os.path.join(ROOT, 'data', 'bootstrap_manifest.json')
STATE = os.path.join(CACHE, 'bootstrap_state.json')

ERA5_URL = 'https://nsf-ncar-era5.s3.amazonaws.com/e5.oper.an.pl/{ym}/e5.oper.an.pl.{code}.{grid}.{d}00_{d}23.nc'
ERA5_VARS = {'u': ('128_131_u', 'll025uv', 'U'), 'v': ('128_132_v', 'll025uv', 'V'),
             't': ('128_130_t', 'll025sc', 'T'), 'z': ('128_129_z', 'll025sc', 'Z')}
ERA5_DAYS = {'20140307': list(range(15, 24)), '20140308': [0, 1, 2]}
ERA5_LAT = (25.0, -50.0)
ERA5_LON = (55.0, 125.0)
ERA5_MIN_LEVEL = 100

FUEL_DIR = os.path.join(CACHE, 'fuel')
FUEL_WB = os.path.join(FUEL_DIR, 'ulich_9M-MRO_fuel_model_v5.6.xlsm')
FUEL_TABLES = os.path.join(FUEL_DIR, 'tables.json')
# Commit-pinned public copy (gmkf7vfyfb-web/flight-mh370-revisited, commit ea0d1ae; registry/access_log.md). The
# file is B. Ulich's public workbook; its SHA-256 is checked, so a changed or substituted file is refused.
FUEL_URL = ('https://raw.githubusercontent.com/gmkf7vfyfb-web/flight-mh370-revisited/ea0d1ae/'
            'Archive%20Sep%2029%20loose%20files/downloads/MH370/9M-MRO%20Fuel%20Model%20V5.X.xlsm')
FUEL_SHEETS = {'lrc_mach': 'LRC Mach', 'lrc_ff': 'LRC FF', 'm084_ff': 'M0.84 FF', 'hold_mach': 'Holding Mach',
               'hold_ff': 'Holding FF', 'mrc_mach': 'MRC Mach', 'mrc_ff': 'MRC FF', 'ci52_mach': 'CI=52 Mach',
               'ci52_ff': 'CI=52 FF'}

USER_AGENT = 'mh370engine-bootstrap/1.0'


class BootstrapError(RuntimeError):
    pass


def log(msg):
    print(f'[bootstrap] {msg}', flush=True)


def _human(n):
    for u in ('B', 'kB', 'MB', 'GB'):
        if abs(n) < 1000 or u == 'GB':
            return f'{n:.0f} {u}' if u == 'B' else f'{n:.1f} {u}'
        n /= 1000.0


def load_manifest():
    with open(MANIFEST) as f:
        return json.load(f)


def load_state():
    try:
        with open(STATE) as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def save_state(st):
    os.makedirs(CACHE, exist_ok=True)
    tmp = STATE + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(st, f, indent=1, sort_keys=True)
    os.replace(tmp, STATE)


def sha256_file(path, bufsize=1 << 20):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(bufsize), b''):
            h.update(b)
    return h.hexdigest()


def sha256_array(a):
    import numpy as np
    a = np.ascontiguousarray(a)
    h = hashlib.sha256()
    h.update(str(a.dtype.str).encode()); h.update(str(a.shape).encode()); h.update(a.tobytes())
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ HTTP
def _urlopen(req, timeout=120):
    return urllib.request.urlopen(req, timeout=timeout)


def _retry(fn, what, attempts=6):
    delay = 2.0
    for k in range(attempts):
        try:
            return fn()
        except urllib.error.HTTPError as e:
            if e.code in (401, 403, 404, 407):
                raise BootstrapError(f'{what}: HTTP {e.code} {e.reason}. The public source refused the request '
                                     '(blocked by a proxy/firewall, or moved). See docs/engine/QUICKSTART.md.') from e
            err = e
        except (urllib.error.URLError, OSError, TimeoutError) as e:
            err = e
        if k < attempts - 1:
            log(f'  {what}: {type(err).__name__}: {err} - retry in {delay:.0f} s')
            time.sleep(delay); delay = min(delay * 2, 60)
    raise BootstrapError(f'{what}: network error after {attempts} attempts ({type(err).__name__}: {err}). Check the '
                         'internet connection (or proxy settings: HTTPS_PROXY) and run the bootstrap again; finished '
                         'files are kept.')


class Progress:
    def __init__(self, label, total=None):
        self.label, self.total, self.done, self.t0, self.last = label, total, 0, time.time(), 0.0

    def add(self, n):
        self.done += n
        now = time.time()
        if now - self.last >= 2.0:
            self.last = now
            rate = self.done / max(now - self.t0, 1e-6)
            tot = f' / {_human(self.total)}' if self.total else ''
            print(f'[bootstrap]   {self.label}: {_human(self.done)}{tot} ({_human(rate)}/s)', flush=True)


class HttpRangeFile(io.RawIOBase):
    """Read-only, seekable file over HTTP range requests (for h5py). Small reads go through a block cache; large
    reads (an HDF5 chunk) are fetched in one request. Uses urllib, so HTTPS_PROXY / system CA settings apply."""

    def __init__(self, url, block=1 << 20, progress=None):
        super().__init__()
        self.url, self.block, self.pos, self.progress = url, block, 0, progress
        self.cache = {}
        def head():
            req = urllib.request.Request(url, method='HEAD', headers={'User-Agent': USER_AGENT})
            with _urlopen(req, 60) as r:
                return int(r.headers['Content-Length'])
        self.size = _retry(head, f'HEAD {url}')

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def _get(self, a, b):           # bytes [a, b)
        def go():
            req = urllib.request.Request(self.url, headers={'Range': f'bytes={a}-{b - 1}', 'User-Agent': USER_AGENT})
            with _urlopen(req, 300) as r:
                data = r.read()
            if len(data) != b - a:
                raise OSError(f'short read {len(data)} of {b - a} bytes')
            return data
        data = _retry(go, f'GET {self.url} [{a}-{b})')
        if self.progress:
            self.progress.add(len(data))
        return data

    def _blk(self, i):
        if i not in self.cache:
            if len(self.cache) > 64:
                self.cache.clear()
            a = i * self.block
            self.cache[i] = self._get(a, min(a + self.block, self.size))
        return self.cache[i]

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        n = max(0, min(n, self.size - self.pos))
        if n == 0:
            return b''
        a, b = self.pos, self.pos + n
        if n >= 4 * self.block:
            out = self._get(a, b)
        else:
            parts = []
            for i in range(a // self.block, (b - 1) // self.block + 1):
                blk = self._blk(i); o = i * self.block
                parts.append(blk[max(a - o, 0):min(b - o, len(blk))])
            out = b''.join(parts)
        self.pos = b
        return out

    def readinto(self, buf):
        d = self.read(len(buf)); buf[:len(d)] = d
        return len(d)


def download(url, dest, sha256=None, label=None):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + '.part'
    def go():
        req = urllib.request.Request(url, headers={'User-Agent': USER_AGENT})
        with _urlopen(req, 300) as r, open(tmp, 'wb') as f:
            pr = Progress(label or os.path.basename(dest), int(r.headers.get('Content-Length') or 0) or None)
            for b in iter(lambda: r.read(1 << 16), b''):
                f.write(b); pr.add(len(b))
    _retry(go, f'download {url}')
    if sha256:
        got = sha256_file(tmp)
        if got != sha256:
            os.remove(tmp)
            raise BootstrapError(f'{os.path.basename(dest)}: SHA-256 mismatch (got {got}, expected {sha256}). The '
                                 f'public copy at {url} changed; the file was not used.')
    os.replace(tmp, dest)
    return dest


# ------------------------------------------------------------------------------------------------ items
def era5_nc_path(var, day):
    return os.path.join(CACHE, f'era5_{var}_{day}.nc')


def era5_nc_digest(path, var):
    import xarray as xr
    with xr.open_dataset(path) as ds:
        a = ds[var].values.astype('<f4')
        return {'sha256': sha256_array(a), 'shape': list(a.shape),
                'nan': int(__import__('numpy').isnan(a).sum())}


def fetch_era5_subset(var, day, out=None):
    """Download one ERA5 variable/day subset into a netCDF file (same subset as src/fetch_era5.py)."""
    import numpy as np, h5py, xarray as xr
    code, grid, name = ERA5_VARS[var]
    hours = ERA5_DAYS[day]
    out = out or era5_nc_path(var, day)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    url = ERA5_URL.format(ym=day[:6], code=code, grid=grid, d=day)
    pr = Progress(f'ERA5 {var} {day}')
    f = HttpRangeFile(url, progress=pr)
    with h5py.File(f, 'r') as h:
        lat = h['latitude'][:]; lon = h['longitude'][:]; lev = h['level'][:]
        iy = np.where((lat <= ERA5_LAT[0]) & (lat >= ERA5_LAT[1]))[0]
        ix = np.where((lon >= ERA5_LON[0]) & (lon <= ERA5_LON[1]))[0]
        il = np.where(lev >= ERA5_MIN_LEVEL)[0]
        arr = np.empty((len(hours), len(il), len(iy), len(ix)), np.float32)
        for k, hr in enumerate(hours):
            t0 = time.time()
            arr[k] = h[name][hr, il[0]:il[-1] + 1, iy[0]:iy[-1] + 1, ix[0]:ix[-1] + 1]
            log(f'  ERA5 {var} {day} {hr:02d}Z  {time.time() - t0:.1f} s  (total {_human(pr.done)})')
    times = np.array([np.datetime64(f'{day[:4]}-{day[4:6]}-{day[6:]}T{hh:02d}:00') for hh in hours])
    ds = xr.Dataset({var: (('time', 'level', 'latitude', 'longitude'), arr)},
                    coords=dict(time=times, level=lev[il], latitude=lat[iy], longitude=lon[ix]))
    ds.attrs['source'] = url
    tmp = out + '.part.nc'
    ds.to_netcdf(tmp, encoding={var: {'zlib': True, 'complevel': 4}})
    os.replace(tmp, out)
    return out, pr.done


def coverage_specs():
    """(layer, kwargs) of every coverage grid the default observation models will request."""
    from .evidence import load_registry
    from .obs import get_models
    models = get_models()
    cov = models.get('coverage')
    base = dict(getattr(cov, 'grid_kw', {}) or {})
    out = []
    for o in load_registry().observations:
        if o.model != 'coverage':
            continue
        key = o.value['layer'] if isinstance(o.value, dict) else str(o.value)
        kw = dict(base)
        for k in ('min_gap_m', 'offset_sigma_km', 'field_radius_km'):
            if k in (o.meta or {}):
                kw[k] = o.meta[k]
        if (key, kw) not in out:
            out.append((key, kw))
    return out


def coverage_path(layer, kw):
    """Cache path CoverageGrid.build uses for a single-layer grid (mirrors its hashing)."""
    d = dict(min_gap_m=200.0, offset_sigma_km=2.0, field_radius_km=0.3); d.update(kw)
    key = json.dumps([sorted([layer]), d['min_gap_m'], d['offset_sigma_km'], d['field_radius_km'], 1], sort_keys=True)
    h = hashlib.sha1(key.encode()).hexdigest()[:10]
    return os.path.join(CACHE, f'coverage_engine_{h}.npz')


def fuel_extract(wb_path=FUEL_WB, out=FUEL_TABLES):
    """Extract the weight x FL grids (values + cell class) from the workbook. Same mapping as
    experiments/E09_fuel_model/extract_tables.py (openpyxl, data_only, no macro execution)."""
    import openpyxl
    import warnings
    warnings.filterwarnings('ignore', message='wmf image format', category=UserWarning)  # drawings are not needed

    def cls(c, sheet):
        f = c.fill
        if f is None or not f.fill_type: return 'derived'
        col = f.fgColor
        if col.type == 'rgb': return {'FF99FF99': 'fppm-open', 'FFFFFF00': 'fppm-confidential'}.get(col.rgb, 'derived')
        if col.type == 'theme':
            t = round(col.tint, 2)
            if col.theme == 2 and t < 0: return 'filler'
            if col.theme == 9 and t < 0: return 'vmo-limit' if sheet == 'LRC KIAS' else 'unlabelled'
            if col.theme == 8: return 'fppm-optimum'
        return 'derived'

    def grid(ws):
        rows = list(ws.iter_rows(max_row=60))
        lab = next(c for r in rows for c in r if isinstance(c.value, str) and c.value.startswith('Flight Level'))
        hdr = next(r for r in rows[lab.row:] if sum(isinstance(c.value, (int, float)) for c in r) >= 3)
        flc = [c for c in hdr if isinstance(c.value, (int, float))]
        wcol = flc[0].column - 2
        body = []
        for r in rows[hdr[0].row:]:
            w = r[wcol].value
            if not isinstance(w, (int, float)): break
            body.append(r)
        g = dict(fl=[float(c.value) for c in flc], w=[float(r[wcol].value) for r in body], v=[], c=[])
        for r in body:
            g['v'].append([float(r[h.column - 1].value) if isinstance(r[h.column - 1].value, (int, float)) else None for h in flc])
            g['c'].append([cls(r[h.column - 1], ws.title) if isinstance(r[h.column - 1].value, (int, float)) else None for h in flc])
        return g

    wb = openpyxl.load_workbook(wb_path, data_only=True)
    T = {k: grid(wb[s]) for k, s in FUEL_SHEETS.items()}
    src = os.path.relpath(wb_path, ROOT).replace(os.sep, '/')
    tmp = out + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(dict(source=src, sha256=sha256_file(wb_path), tables=T), f)
    os.replace(tmp, out)
    return out


def fuel_tables_digest(path=FUEL_TABLES):
    with open(path) as f:
        T = json.load(f)['tables']
    return hashlib.sha256(json.dumps(T, sort_keys=True).encode()).hexdigest()


def igrf_fingerprint(path):
    import numpy as np
    z = np.load(path)
    d = z['decl']
    return {'shape': list(d.shape), 'mean': float(d.mean()), 'min': float(d.min()), 'max': float(d.max()),
            'probe': [float(d[i, j]) for i, j in ((10, 10), (45, 40), (60, 50), (80, 70))]}


def coverage_fingerprint(path):
    import numpy as np
    z = np.load(path)
    info = json.loads(str(z['info']))
    out = {}
    for k in info['layers']:
        a = z[k].astype(np.float64)
        out[k] = {'shape': list(a.shape), 'sum': float(a.sum()), 'max': float(a.max())}
    return out


def cube_digest(path):
    import numpy as np
    z = np.load(path)
    return {'sha256': sha256_array(z['data']), 'shape': list(z['data'].shape)}


def _close(a, b, rtol, atol):
    import numpy as np
    return np.allclose(np.asarray(a, float), np.asarray(b, float), rtol=rtol, atol=atol)


# ------------------------------------------------------------------------------------------------ status
REQUIRED = ('era5_cube', 'igrf', 'fuel_tables')


def items():
    """List of (item id, path, description, required by the engine at run time)."""
    out = []
    for v in ERA5_VARS:
        for d in ERA5_DAYS:
            out.append((f'era5_nc:{v}:{d}', era5_nc_path(v, d), f'ERA5 {v} {d} subset (input of the cube; tests)', False))
    out.append(('era5_cube', os.path.join(CACHE, 'era5_cube_f32.npz'), 'ERA5 wind/temperature cube', True))
    out.append(('igrf', os.path.join(CACHE, 'igrf_decl_20140308.npz'), 'IGRF magnetic declination grid', True))
    out.append(('fuel_wb', FUEL_WB, 'Ulich fuel-model workbook (input of the fuel tables)', False))
    out.append(('fuel_tables', FUEL_TABLES, 'B777 performance grids (fuel model, LRC/holding schedules)', True))
    try:
        specs = coverage_specs()
    except Exception:
        specs = []
    for layer, kw in specs:
        out.append((f'coverage:{layer}', coverage_path(layer, kw), f'search-coverage grid {layer} (built on demand '
                    'if missing)', False))
    return out


def missing(required_only=True):
    return [(i, p, d) for i, p, d, req in items() if (req or not required_only) and not os.path.exists(p)]


def engine_data_ready():
    """(ok, message) for the run-time requirements of the default (real-data) engine."""
    m = missing(True)
    if not m:
        return True, 'engine data present'
    names = ', '.join(os.path.relpath(p, ROOT).replace(os.sep, '/') for _, p, _ in m)
    return False, (f'engine data missing: {names}. Run "python scripts/bootstrap_data.py" (or launch.bat / '
                   'launch.sh, which runs it) to build them from public sources (first run downloads ~3 GB).')


def report():
    rows = []
    for i, p, d, req in items():
        ok = os.path.exists(p)
        rows.append({'item': i, 'path': os.path.relpath(p, ROOT).replace(os.sep, '/'), 'present': ok,
                     'required': req, 'bytes': os.path.getsize(p) if ok else 0, 'what': d})
    return rows


def print_report():
    rows = report()
    for r in rows:
        flag = 'ok     ' if r['present'] else ('MISSING' if r['required'] else 'missing')
        print(f"  {flag} {r['path']:<55s} {_human(r['bytes']) if r['present'] else '':>9s}  {r['what']}")
    ok, msg = engine_data_ready()
    print(('[bootstrap] ' + msg) if not ok else '[bootstrap] all data required by the engine are present')
    return ok


# ------------------------------------------------------------------------------------------------ build
def _check_deps(names):
    miss = []
    for n in names:
        try:
            __import__(n)
        except ImportError:
            miss.append(n)
    if miss:
        raise BootstrapError(f'missing Python packages: {", ".join(miss)}. Install them with '
                             f'"python -m pip install -r requirements.txt".')


def run(force=False, verify=False, skip_coverage=False, keep_going=False):
    """Build every missing item. Returns a summary dict; raises BootstrapError on the first failure unless
    keep_going (then failures are collected)."""
    import numpy as np
    man = load_manifest()
    os.makedirs(FUEL_DIR, exist_ok=True)        # also creates data/cache (absent in a fresh clone)
    st = load_state()
    summary = {'built': [], 'skipped': [], 'failed': [], 'downloaded_bytes': 0}
    t_start = time.time()

    def record(item, **kw):
        st[item] = {**kw, 'built_at': time.strftime('%Y-%m-%dT%H:%M:%S')}
        save_state(st)

    def step(item, fn):
        try:
            fn()
        except BootstrapError as e:
            summary['failed'].append((item, str(e)))
            log(f'FAILED {item}: {e}')
            if not keep_going:
                raise
        except Exception as e:  # unexpected: wrap with context
            msg = f'{type(e).__name__}: {e}'
            summary['failed'].append((item, msg))
            log(f'FAILED {item}: {msg}')
            if not keep_going:
                raise BootstrapError(f'{item}: {msg}') from e

    # ---- ERA5 subsets
    cube_path = os.path.join(CACHE, 'era5_cube_f32.npz')
    need_nc = force or not os.path.exists(cube_path) or verify
    for v in ERA5_VARS:
        for d in ERA5_DAYS:
            item = f'era5_nc:{v}:{d}'; path = era5_nc_path(v, d); exp = man['era5_nc'][f'{v}_{d}']

            def do(v=v, d=d, item=item, path=path, exp=exp):
                _check_deps(['numpy', 'h5py', 'xarray'])
                if os.path.exists(path) and not force:
                    if verify or item not in st:
                        dg = era5_nc_digest(path, v)
                        if dg['sha256'] != exp['sha256']:
                            raise BootstrapError(f'{path}: data checksum mismatch (got {dg["sha256"][:16]}..., expected '
                                                 f'{exp["sha256"][:16]}...). Delete the file and run again.')
                        record(item, sha256=dg['sha256'])
                    summary['skipped'].append(item); return
                if not need_nc:
                    summary['skipped'].append(item); return
                log(f'ERA5 {v} {d}: downloading subset (~{exp["approx_download_mb"]} MB transferred) ...')
                _, nbytes = fetch_era5_subset(v, d, path)
                summary['downloaded_bytes'] += nbytes
                dg = era5_nc_digest(path, v)
                if dg['sha256'] != exp['sha256']:
                    os.replace(path, path + '.bad')
                    raise BootstrapError(f'ERA5 {v} {d}: data checksum mismatch after download (got {dg["sha256"]}, '
                                         f'expected {exp["sha256"]}); kept as {path}.bad for inspection.')
                record(item, sha256=dg['sha256'], downloaded_bytes=nbytes)
                summary['built'].append(item)
                log(f'ERA5 {v} {d}: ok ({_human(os.path.getsize(path))} written, checksum ok)')
            step(item, do)

    # ---- cube
    def do_cube():
        exp = man['era5_cube']
        if os.path.exists(cube_path) and not force:
            if verify or 'era5_cube' not in st:
                dg = cube_digest(cube_path)
                if dg['sha256'] != exp['sha256']:
                    raise BootstrapError(f'{cube_path}: checksum mismatch; delete it and run again.')
                record('era5_cube', sha256=dg['sha256'])
            summary['skipped'].append('era5_cube'); return
        _check_deps(['xarray'])
        miss = [era5_nc_path(v, d) for v in ERA5_VARS for d in ERA5_DAYS if not os.path.exists(era5_nc_path(v, d))]
        if miss:
            raise BootstrapError(f'cannot build the ERA5 cube: inputs missing: {miss}')
        log('ERA5 cube: building data/cache/era5_cube_f32.npz ...')
        from .physics.atmosphere import build_cube
        tmp = cube_path[:-4] + '.part.npz'
        build_cube(tmp)
        dg = cube_digest(tmp)
        if dg['sha256'] != exp['sha256']:
            raise BootstrapError(f'ERA5 cube: checksum mismatch (got {dg["sha256"]}, expected {exp["sha256"]}); '
                                 f'left as {tmp}.')
        os.replace(tmp, cube_path)
        record('era5_cube', sha256=dg['sha256'])
        summary['built'].append('era5_cube')
        log(f'ERA5 cube: ok ({_human(os.path.getsize(cube_path))}, checksum ok)')
    step('era5_cube', do_cube)

    # ---- IGRF
    def do_igrf():
        path = os.path.join(CACHE, 'igrf_decl_20140308.npz'); exp = man['igrf']
        built = False
        if not os.path.exists(path) or force:
            _check_deps(['ppigrf'])
            log('IGRF declination: computing with ppigrf ...')
            from .physics.magvar import build
            build(path); built = True
        elif not (verify or 'igrf' not in st):
            summary['skipped'].append('igrf'); return
        fp = igrf_fingerprint(path)
        if fp['shape'] != exp['shape'] or not _close([fp['mean'], fp['min'], fp['max']] + fp['probe'],
                                                     [exp['mean'], exp['min'], exp['max']] + exp['probe'], 0, 1e-4):
            raise BootstrapError(f'IGRF declination grid differs from the reference fingerprint ({fp} vs {exp}). '
                                 'Check the ppigrf version.')
        record('igrf', fingerprint=fp)
        summary['built' if built else 'skipped'].append('igrf')
        if built: log('IGRF declination: ok (fingerprint ok)')
    step('igrf', do_igrf)

    # ---- fuel workbook + tables
    def do_fuel():
        exp = man['fuel']
        have_tables = os.path.exists(FUEL_TABLES)
        if have_tables and not force:
            if verify or 'fuel_tables' not in st:
                dg = fuel_tables_digest()
                if dg != exp['tables_sha256']:
                    raise BootstrapError(f'{FUEL_TABLES}: table checksum mismatch (got {dg}); delete it and run again.')
                record('fuel_tables', sha256=dg)
            summary['skipped'].append('fuel_tables'); return
        _check_deps(['openpyxl'])
        if not os.path.exists(FUEL_WB) or force or sha256_file(FUEL_WB) != exp['workbook_sha256']:
            log(f'fuel model: downloading the Ulich 9M-MRO workbook ({_human(exp["workbook_bytes"])}) ...')
            download(FUEL_URL, FUEL_WB, exp['workbook_sha256'], 'fuel workbook')
            summary['downloaded_bytes'] += os.path.getsize(FUEL_WB)
            record('fuel_wb', sha256=exp['workbook_sha256'], url=FUEL_URL)
            summary['built'].append('fuel_wb')
        log('fuel model: extracting the performance grids (openpyxl, no macros) ...')
        fuel_extract(FUEL_WB, FUEL_TABLES)
        dg = fuel_tables_digest()
        if dg != exp['tables_sha256']:
            os.replace(FUEL_TABLES, FUEL_TABLES + '.bad')
            raise BootstrapError(f'fuel tables: checksum mismatch after extraction (got {dg}, expected '
                                 f'{exp["tables_sha256"]}); check the openpyxl version. Kept as tables.json.bad.')
        record('fuel_tables', sha256=dg)
        summary['built'].append('fuel_tables')
        log('fuel model: ok (workbook and table checksums ok)')
    step('fuel', do_fuel)

    # ---- coverage
    if not skip_coverage:
        def do_cov():
            exp_all = man.get('coverage', {})
            specs = coverage_specs()
            todo = [(l, kw) for l, kw in specs if force or not os.path.exists(coverage_path(l, kw))]
            if todo:
                _check_deps(['rasterio', 'affine', 'scipy'])
            from .obs.coverage import CoverageGrid
            for layer, kw in specs:
                path = coverage_path(layer, kw); item = f'coverage:{layer}'
                if (layer, kw) in todo:
                    log(f'coverage {layer}: building convolved grid ...')
                    if force and os.path.exists(path):
                        os.remove(path)
                    CoverageGrid.build(layers=[layer], **kw)
                    if not os.path.exists(path):
                        raise BootstrapError(f'coverage {layer}: expected cache {path} was not written')
                    built = True
                elif not (verify or item not in st):
                    summary['skipped'].append(item); continue
                else:
                    built = False
                fp = coverage_fingerprint(path)[layer]
                exp = exp_all.get(layer)
                if exp and (fp['shape'] != exp['shape'] or not _close([fp['sum'], fp['max']], [exp['sum'], exp['max']], 1e-3, 1e-3)):
                    raise BootstrapError(f'coverage {layer}: grid differs from the reference fingerprint ({fp} vs {exp})')
                record(item, fingerprint=fp)
                summary['built' if built else 'skipped'].append(item)
                if built: log(f'coverage {layer}: ok')
        step('coverage', do_cov)

    summary['wall_s'] = round(time.time() - t_start, 1)
    return summary


def make_manifest():
    """Developer helper: write data/bootstrap_manifest.json from the current (validated) caches."""
    man = {'note': 'Expected checksums for scripts/bootstrap_data.py. Exact SHA-256 for downloaded/copied data '
                   '(ERA5 data arrays, cube data array, workbook file, canonical fuel-table JSON); fingerprints with '
                   'tolerances for locally computed grids (IGRF, coverage).', 'era5_nc': {}}
    approx = {'u_20140307': 588, 'v_20140307': 627, 't_20140307': 483, 'z_20140307': 410,
              'u_20140308': 195, 'v_20140308': 210, 't_20140308': 160, 'z_20140308': 136}
    for v in ERA5_VARS:
        for d in ERA5_DAYS:
            dg = era5_nc_digest(era5_nc_path(v, d), v)
            man['era5_nc'][f'{v}_{d}'] = {'sha256': dg['sha256'], 'shape': dg['shape'],
                                          'approx_download_mb': approx[f'{v}_{d}']}
    man['era5_cube'] = cube_digest(os.path.join(CACHE, 'era5_cube_f32.npz'))
    man['igrf'] = igrf_fingerprint(os.path.join(CACHE, 'igrf_decl_20140308.npz'))
    man['fuel'] = {'url': FUEL_URL, 'workbook_sha256': sha256_file(FUEL_WB), 'workbook_bytes': os.path.getsize(FUEL_WB),
                   'tables_sha256': fuel_tables_digest()}
    man['coverage'] = {}
    for layer, kw in coverage_specs():
        man['coverage'][layer] = coverage_fingerprint(coverage_path(layer, kw))[layer]
    with open(MANIFEST, 'w') as f:
        json.dump(man, f, indent=1)
    return man


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(prog='scripts/bootstrap_data.py', description=__doc__.split('\n\n')[0])
    ap.add_argument('--check', action='store_true', help='only report what is present / missing (exit 1 if a '
                                                         'required item is missing)')
    ap.add_argument('--verify', action='store_true', help='re-hash existing files against the manifest')
    ap.add_argument('--force', action='store_true', help='rebuild everything (re-downloads ~3 GB)')
    ap.add_argument('--skip-coverage', action='store_true', help='do not pre-build the coverage grids (they are '
                                                                  'then built on first use)')
    ap.add_argument('--keep-going', action='store_true', help='continue with the other items after a failure')
    ap.add_argument('--write-manifest', action='store_true', help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    if a.write_manifest:
        print(json.dumps(make_manifest(), indent=1)); return 0
    if a.check:
        return 0 if print_report() else 1
    log(f'data directory: {CACHE}')
    try:
        s = run(force=a.force, verify=a.verify, skip_coverage=a.skip_coverage, keep_going=a.keep_going)
    except BootstrapError as e:
        log(f'ERROR: {e}')
        log('the engine cannot run real-data experiments until this is fixed; finished items are kept, so re-running '
            'continues where it stopped.')
        return 2
    log(f"done in {s['wall_s']} s: built {len(s['built'])}, already present {len(s['skipped'])}, "
        f"downloaded {_human(s['downloaded_bytes'])}" + (f", FAILED {len(s['failed'])}" if s['failed'] else ''))
    ok = print_report()
    return 0 if ok and not s['failed'] else 2


if __name__ == '__main__':
    sys.exit(main())
