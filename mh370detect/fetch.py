"""Anonymous fetchers with on-disk cache. No credentials, no accounts.

Hosts used: <bucket>.s3.amazonaws.com (NOAA open data, World Bank globalnightlight), samples.adsbexchange.com.
"""
import os, re, json, time, threading
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import urllib.request, urllib.error
import xml.etree.ElementTree as ET

REPO = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get('MH370DETECT_CACHE', REPO / 'data' / 'cache' / 'e15'))
ADSB = 'https://samples.adsbexchange.com'
SAT_BUCKET = {'npp': 'noaa-nesdis-snpp-pds', 'j01': 'noaa-nesdis-n20-pds'}
_NS = '{http://s3.amazonaws.com/doc/2006-03-01/}'


def _get(url, tries=4, timeout=120):
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'mh370detect/0.1'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                raise
            last = e
        except Exception as e:  # transient network error
            last = e
        time.sleep(2 * (k + 1))
    raise last


def s3_list(bucket, prefix):
    """All (key, size) under prefix (handles continuation)."""
    out, token = [], None
    while True:
        u = f'https://{bucket}.s3.amazonaws.com/?list-type=2&prefix={prefix}'
        if token:
            u += '&continuation-token=' + urllib.request.quote(token)
        root = ET.fromstring(_get(u))
        for c in root.findall(_NS + 'Contents'):
            out.append((c.find(_NS + 'Key').text, int(c.find(_NS + 'Size').text)))
        t = root.find(_NS + 'NextContinuationToken')
        if t is None:
            return out
        token = t.text


def s3_url(bucket, key):
    return f'https://{bucket}.s3.amazonaws.com/{key}'


def download(url, dest=None, keep=True):
    """Download url to dest (default: CACHE/files/<basename>), atomically; returns Path."""
    dest = Path(dest) if dest else CACHE / 'files' / url.rsplit('/', 1)[1]
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + f'.part{threading.get_ident()}')
    tmp.write_bytes(_get(url))
    os.replace(tmp, dest)
    return dest


def h5_remote_attrs(url, group, keys):
    """Read selected HDF5 attributes of `group` via HTTP range requests (fsspec), without downloading the file."""
    import fsspec, h5py
    fs = fsspec.filesystem('https')
    with fs.open(url, block_size=256 * 1024, cache_type='readahead') as fo:
        with h5py.File(fo) as f:
            g = f[group]
            return {k: g.attrs[k] for k in keys if k in g.attrs}


def granule_index(sat, date, product='VIIRS-DNB-SDR', workers=16):
    """List granules for sat ('npp'|'j01') and date 'YYYY-MM-DD' with day/night flag and G-ring (cached json)."""
    y, m, d = date.split('-')
    f = CACHE / 'index' / f'{sat}_{product}_{y}{m}{d}.json'
    if f.exists():
        return json.loads(f.read_text())
    bucket = SAT_BUCKET[sat]
    keys = [k for k, s in s3_list(bucket, f'{product}/{y}/{m}/{d}/') if k.endswith('.h5')]
    grp = f'Data_Products/{product}/{product}_Gran_0'
    want = ['N_Day_Night_Flag', 'G-Ring_Latitude', 'G-Ring_Longitude', 'Ascending/Descending_Indicator']

    def one(k):
        for t in range(3):
            try:
                a = h5_remote_attrs(s3_url(bucket, k), grp, want)
                return dict(key=k, daynight=a['N_Day_Night_Flag'].ravel()[0].decode(),
                            glat=[float(x) for x in a['G-Ring_Latitude'].ravel()],
                            glon=[float(x) for x in a['G-Ring_Longitude'].ravel()],
                            asc=int(a['Ascending/Descending_Indicator'].ravel()[0]))
            except Exception as e:
                err = repr(e)
                time.sleep(2)
        return dict(key=k, error=err)
    with ThreadPoolExecutor(workers) as ex:
        rows = list(ex.map(one, keys))
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(rows))
    return rows


def granule_time(key):
    """(start, end) datetime (UTC) from a JPSS file name."""
    import datetime as dt
    m = re.search(r'_d(\d{8})_t(\d{6})(\d)_e(\d{6})(\d)_', key)
    d0 = dt.datetime.strptime(m.group(1) + m.group(2), '%Y%m%d%H%M%S') + dt.timedelta(seconds=int(m.group(3)) / 10)
    d1 = dt.datetime.strptime(m.group(1) + m.group(4), '%Y%m%d%H%M%S') + dt.timedelta(seconds=int(m.group(5)) / 10)
    if d1 < d0:
        d1 += dt.timedelta(days=1)
    return d0, d1


def companion_key(sat, key, product):
    """Find the companion file (e.g. GDNBO for an SVDNB granule) by matching the _d.._t.._e.._b orbit stem."""
    stem = re.search(r'_(npp|j01)_(d\d{8}_t\d{7}_e\d{7}_b\d{5})_', key).group(2)
    y, m, d = stem[1:5], stem[5:7], stem[7:9]
    lst = _companion_cache.get((sat, product, y, m, d))
    if lst is None:
        lst = [k for k, s in s3_list(SAT_BUCKET[sat], f'{product}/{y}/{m}/{d}/') if k.endswith('.h5')]
        _companion_cache[(sat, product, y, m, d)] = lst
    hits = [k for k in lst if stem in k]
    return hits[0] if hits else None


_companion_cache = {}


def adsb_snapshot(date, sec_of_day):
    """Global ADS-B Exchange snapshot nearest (5-s grid) to sec_of_day on date 'YYYY-MM-DD'; returns parsed dict."""
    s = int(round(sec_of_day / 5.0) * 5) % 86400
    y, m, d = date.split('-')
    name = f'{s // 3600:02d}{(s % 3600) // 60:02d}{s % 60:02d}Z.json'
    p = download(f'{ADSB}/readsb-hist/{y}/{m}/{d}/{name}.gz', CACHE / 'adsb' / f'{y}{m}{d}' / name)
    raw = p.read_bytes()
    if raw[:2] == b'\x1f\x8b':
        import gzip
        raw = gzip.decompress(raw)
    return json.loads(raw)


def adsb_trace(date, hexid):
    y, m, d = date.split('-')
    hexid = hexid.lower()
    p = download(f'{ADSB}/traces/{y}/{m}/{d}/{hexid[-2:]}/trace_full_{hexid}.json',
                 CACHE / 'adsb' / f'{y}{m}{d}' / 'traces' / f'trace_full_{hexid}.json')
    raw = p.read_bytes()
    if raw[:2] == b'\x1f\x8b':
        import gzip
        raw = gzip.decompress(raw)
    return json.loads(raw)
