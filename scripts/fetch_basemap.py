"""Fetch the offline basemap (and optionally re-fetch the vendored JS libraries) for the MH370 engine UI.

Everything lands under mh370engine/ui/ so the app needs no network at runtime and no API keys.

    python scripts/fetch_basemap.py            # Natural Earth land + coastlines (+ bathymetry hillshade if possible)
    python scripts/fetch_basemap.py --no-bathy # skip the bathymetry hillshade
    python scripts/fetch_basemap.py --vendor   # also re-download MapLibre GL JS and uPlot from registry.npmjs.org

Sources
-------
* Natural Earth 1:50m physical vectors (public domain), from the nvkelso/natural-earth-vector GitHub repository via
  raw.githubusercontent.com (naciscdn.org, the usual Natural Earth CDN, is not reachable from the build sandbox).
* Bathymetry hillshade: Geoscience Australia / AusSeabed "MH370 Phase 1 and 2 150 m bathymetry" (CC BY 4.0),
  s3://ausseabed-public-bathymetry L3/4421-30_mh370_2017_eCat100315/bathymetry_150m_all_3857.tif, read at overview
  factor 4 (~600 m Mercator pixels). It covers only the 2014-17 survey corridor (about 13 % of 84-106E / 42-22S).
  If data/cache/bathy/bathy_ov4.npz (written by experiments/E10_search_posterior/fetch_bathy.py) exists it is reused.
  GEBCO (www.gebco.net) and NOAA ETOPO (www.ngdc.noaa.gov) were NOT reachable from the build sandbox, so there is no
  global bathymetry layer; see docs/engine/UI.md.
* MapLibre GL JS and uPlot: npm registry tarballs, checked against the registry's sha512 integrity string.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import io
import json
import os
import sys
import tarfile
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UI = os.path.join(ROOT, 'mh370engine', 'ui')
BASEMAP = os.path.join(UI, 'basemap')
VENDOR = os.path.join(UI, 'vendor')
NE = 'https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/'
NE_FILES = ['ne_50m_land.geojson', 'ne_50m_coastline.geojson', 'ne_110m_land.geojson']
BATHY_URL = ('/vsicurl/https://ausseabed-public-bathymetry.s3.amazonaws.com/L3/4421-30_mh370_2017_eCat100315/'
             'bathymetry_150m_all_3857.tif')
VENDOR_PKGS = {
    # package: (version, {file in tarball: destination relative to vendor/})
    'maplibre-gl': ('6.23.0', {'package/dist/maplibre-gl.mjs': 'maplibre-gl/maplibre-gl.mjs',
                               'package/dist/maplibre-gl-worker.mjs': 'maplibre-gl/maplibre-gl-worker.mjs',
                               'package/dist/maplibre-gl.css': 'maplibre-gl/maplibre-gl.css',
                               'package/LICENSE.txt': 'maplibre-gl/LICENSE.txt'}),
    'uplot': ('1.6.32', {'package/dist/uPlot.iife.min.js': 'uplot/uPlot.iife.min.js',
                         'package/dist/uPlot.min.css': 'uplot/uPlot.min.css',
                         'package/LICENSE': 'uplot/LICENSE'}),
}


def get(url: str, timeout: float = 120) -> bytes:
    req = urllib.request.Request(url, headers={'User-Agent': 'mh370engine-fetch/1.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def _round_coords(obj, nd=4):
    if isinstance(obj, list):
        if obj and isinstance(obj[0], (int, float)):
            return [round(float(v), nd) for v in obj]
        return [_round_coords(v, nd) for v in obj]
    return obj


def fetch_natural_earth(force: bool = False) -> None:
    os.makedirs(BASEMAP, exist_ok=True)
    meta = {}
    for fn in NE_FILES:
        out = os.path.join(BASEMAP, fn)
        if os.path.exists(out) and not force:
            print('have', fn)
            continue
        print('GET', NE + fn)
        d = json.loads(get(NE + fn))
        # keep geometry only (properties are large and unused); round to 1e-4 deg (~10 m) to shrink the files
        feats = [{'type': 'Feature', 'properties': {},
                  'geometry': {'type': f['geometry']['type'], 'coordinates': _round_coords(f['geometry']['coordinates'])}}
                 for f in d['features'] if f.get('geometry')]
        b = json.dumps({'type': 'FeatureCollection', 'features': feats}, separators=(',', ':')).encode()
        with open(out + '.tmp', 'wb') as f:
            f.write(b)
        os.replace(out + '.tmp', out)
        meta[fn] = {'url': NE + fn, 'sha256': hashlib.sha256(b).hexdigest(), 'features': len(feats)}
        print('  wrote', out, len(b) // 1024, 'KiB')
    if meta:
        mp = os.path.join(BASEMAP, 'SOURCES.json')
        old = json.load(open(mp)) if os.path.exists(mp) else {}
        old.update(meta)
        json.dump(old, open(mp, 'w'), indent=1)


def _load_bathy():
    import numpy as np
    cache = os.path.join(ROOT, 'data', 'cache', 'bathy', 'bathy_ov4.npz')
    if os.path.exists(cache):
        b = np.load(cache)
        print('using cached', cache)
        return b['z'], b['lat'], b['lon'], 'data/cache/bathy/bathy_ov4.npz (from ' + BATHY_URL[9:] + ')'
    import rasterio
    from rasterio.windows import from_bounds
    from rasterio.enums import Resampling
    from pyproj import Transformer
    tr = Transformer.from_crs('EPSG:4326', 'EPSG:3857', always_xy=True)
    x0, y0 = tr.transform(84.0, -42.0)
    x1, y1 = tr.transform(106.0, -22.0)
    F = 4
    print('reading', BATHY_URL, '(overview factor', F, ')')
    with rasterio.open(BATHY_URL) as s:
        win = from_bounds(x0, y0, x1, y1, s.transform).round_offsets().round_lengths()
        shp = (int(win.height // F), int(win.width // F))
        z = s.read(1, window=win, out_shape=shp, resampling=Resampling.nearest).astype('float32')
        wt = s.window_transform(win)
        nod = s.nodata
    z = np.where((z < -1e30) | (z == nod) | ~np.isfinite(z), np.nan, z)
    px = wt.a * F
    py = -wt.e * F
    xs = wt.c + px * (np.arange(shp[1]) + 0.5)
    ys = wt.f - py * (np.arange(shp[0]) + 0.5)
    inv = Transformer.from_crs('EPSG:3857', 'EPSG:4326', always_xy=True)
    lon, _ = inv.transform(xs, np.full_like(xs, y0))
    _, lat = inv.transform(np.full_like(ys, x0), ys)
    return z, np.asarray(lat), np.asarray(lon), BATHY_URL[9:]


def fetch_bathy_hillshade() -> bool:
    """Write basemap/bathy_hillshade.png (RGBA) + bathy_hillshade.json (corner coordinates). Returns success."""
    try:
        import numpy as np
        from PIL import Image
        z, lat, lon, src = _load_bathy()
    except Exception as e:  # network / rasterio missing: optional layer
        print('bathymetry hillshade NOT built:', type(e).__name__, e)
        return False
    # the grid is uniform in Web Mercator (rows north->south), so a MapLibre image source with 4 corners is exact
    step = max(1, int(round(max(z.shape) / 2200)))
    z = z[::step, ::step]
    lat = lat[::step]
    lon = lon[::step]
    valid = np.isfinite(z)
    zf = np.where(valid, z, np.nanmean(z))
    # hillshade (sun az 315, alt 45), pixel size ~ (lon step in m) at each latitude
    dx = np.abs(np.diff(lon).mean()) * 111320 * np.cos(np.radians(lat))[:, None]
    dy = np.abs(np.diff(lat).mean()) * 110540
    gy, gx = np.gradient(zf)
    gx = gx / dx
    gy = -gy / dy
    slope = np.arctan(np.hypot(gx, gy) * 3.0)  # 3x vertical exaggeration
    aspect = np.arctan2(-gx, gy)
    az, alt = np.radians(315.0), np.radians(45.0)
    hs = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - aspect)
    hs = np.clip(hs, 0, 1)
    # depth tint: deep = dark blue, shallow = light
    t = np.clip((zf + 6500) / 5500, 0, 1)
    r = (20 + 60 * t) * (0.45 + 0.55 * hs)
    g = (45 + 90 * t) * (0.45 + 0.55 * hs)
    b = (90 + 120 * t) * (0.45 + 0.55 * hs)
    a = np.where(valid, 255, 0)
    img = np.dstack([r, g, b, a]).clip(0, 255).astype('uint8')
    os.makedirs(BASEMAP, exist_ok=True)
    Image.fromarray(img, 'RGBA').save(os.path.join(BASEMAP, 'bathy_hillshade.png'), optimize=True)
    dlat = abs(lat[1] - lat[0]) / 2
    dlon = abs(lon[1] - lon[0]) / 2
    n, s_, w, e = float(lat[0] + dlat), float(lat[-1] - dlat), float(lon[0] - dlon), float(lon[-1] + dlon)
    meta = {'coordinates': [[w, n], [e, n], [e, s_], [w, s_]], 'source': src,
            'licence': 'CC BY 4.0, Geoscience Australia (AusSeabed)', 'shape': list(img.shape[:2]),
            'note': 'AusSeabed MH370 150 m bathymetry at overview 4, hillshade az 315 alt 45, 3x exaggeration. '
                    'Survey corridor only; no global bathymetry (GEBCO/ETOPO hosts not reachable when built).'}
    json.dump(meta, open(os.path.join(BASEMAP, 'bathy_hillshade.json'), 'w'), indent=1)
    print('wrote bathy_hillshade.png', img.shape)
    return True


def _check_integrity(data: bytes, integrity: str) -> None:
    algo, _, b64 = integrity.partition('-')
    h = hashlib.new(algo, data).digest()
    if base64.b64encode(h).decode() != b64:
        raise RuntimeError('integrity mismatch')


def fetch_vendor() -> None:
    for pkg, (ver, files) in VENDOR_PKGS.items():
        meta = json.loads(get(f'https://registry.npmjs.org/{pkg}/{ver}'))
        tgz = get(meta['dist']['tarball'])
        _check_integrity(tgz, meta['dist']['integrity'])
        with tarfile.open(fileobj=io.BytesIO(tgz), mode='r:gz') as tf:
            for member, dest in files.items():
                data = tf.extractfile(member).read()
                if dest.endswith('.mjs'):  # drop the source-map comment (maps are not vendored)
                    data = b'\n'.join(l for l in data.split(b'\n') if not l.startswith(b'//# sourceMappingURL='))
                out = os.path.join(VENDOR, dest)
                os.makedirs(os.path.dirname(out), exist_ok=True)
                with open(out, 'wb') as f:
                    f.write(data)
        print('vendored', pkg, ver, meta['dist']['integrity'][:24] + '...')


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--no-bathy', action='store_true')
    ap.add_argument('--force', action='store_true', help='re-download Natural Earth files')
    ap.add_argument('--vendor', action='store_true', help='re-download MapLibre GL JS + uPlot')
    a = ap.parse_args(argv)
    ok = True
    try:
        fetch_natural_earth(a.force)
    except Exception as e:
        print('Natural Earth download failed:', e, file=sys.stderr)
        ok = False
    if not a.no_bathy and not os.path.exists(os.path.join(BASEMAP, 'bathy_hillshade.png')):
        fetch_bathy_hillshade()
    if a.vendor:
        fetch_vendor()
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
