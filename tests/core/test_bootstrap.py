"""First-run data bootstrap (mh370engine/bootstrap.py, scripts/bootstrap_data.py). No network: HTTP is served by a
local test server; checks that need the real caches are skipped when they are absent."""
import hashlib
import http.server
import json
import os
import threading

import numpy as np
import pytest

from mh370engine import bootstrap as B


class _RangeHandler(http.server.BaseHTTPRequestHandler):
    payload = b''

    def log_message(self, *a):
        pass

    def do_HEAD(self):
        self.send_response(200)
        self.send_header('Content-Length', str(len(self.payload)))
        self.send_header('Accept-Ranges', 'bytes')
        self.end_headers()

    def do_GET(self):
        rng = self.headers.get('Range')
        data = self.payload
        if rng:
            a, b = rng.split('=')[1].split('-')
            data = data[int(a):int(b) + 1]
            self.send_response(206)
        else:
            self.send_response(200)
        self.send_header('Content-Length', str(len(data)))
        self.end_headers()
        self.wfile.write(data)


@pytest.fixture()
def server():
    _RangeHandler.payload = np.random.default_rng(1).integers(0, 256, 3_000_000, dtype=np.uint8).tobytes()
    srv = http.server.ThreadingHTTPServer(('127.0.0.1', 0), _RangeHandler)
    th = threading.Thread(target=srv.serve_forever, daemon=True); th.start()
    os.environ['NO_PROXY'] = os.environ.get('NO_PROXY', '') + ',127.0.0.1'
    os.environ['no_proxy'] = os.environ['NO_PROXY']
    yield f'http://127.0.0.1:{srv.server_address[1]}/f.bin', _RangeHandler.payload
    srv.shutdown()


def test_manifest_complete():
    m = B.load_manifest()
    assert set(m['era5_nc']) == {f'{v}_{d}' for v in B.ERA5_VARS for d in B.ERA5_DAYS}
    for k in ('era5_cube', 'igrf', 'fuel', 'coverage'):
        assert k in m
    assert len(m['fuel']['workbook_sha256']) == 64 and m['fuel']['url'] == B.FUEL_URL
    # the registry's coverage layers all have a reference fingerprint
    assert {l for l, _ in B.coverage_specs()} <= set(m['coverage'])


def test_http_range_file_reads_exact_bytes(server):
    url, payload = server
    f = B.HttpRangeFile(url, block=1 << 16)
    assert f.size == len(payload)
    f.seek(12345); assert f.read(100) == payload[12345:12445]          # small read via block cache
    f.seek(70000); assert f.read(1_000_000) == payload[70000:1_070000]  # large read in one request
    f.seek(-10, 2); assert f.read() == payload[-10:]
    buf = bytearray(50); f.seek(5); assert f.readinto(buf) == 50 and bytes(buf) == payload[5:55]


def test_download_checks_sha256(server, tmp_path):
    url, payload = server
    good = hashlib.sha256(payload).hexdigest()
    p = B.download(url, str(tmp_path / 'a.bin'), good)
    assert open(p, 'rb').read() == payload
    with pytest.raises(B.BootstrapError, match='SHA-256 mismatch'):
        B.download(url, str(tmp_path / 'b.bin'), '0' * 64)
    assert not (tmp_path / 'b.bin').exists() and not (tmp_path / 'b.bin.part').exists()


def test_http_errors_are_clear(monkeypatch):
    import urllib.error
    def refuse(req, timeout=0):
        raise urllib.error.HTTPError(req.full_url, 403, 'Forbidden', {}, None)
    monkeypatch.setattr(B, '_urlopen', refuse)
    with pytest.raises(B.BootstrapError, match='HTTP 403'):
        B.HttpRangeFile('https://example.invalid/x')


def test_missing_data_is_reported_and_blocks_real_launch(monkeypatch, tmp_path):
    fake = [('era5_cube', str(tmp_path / 'nope.npz'), 'cube', True), ('x', str(tmp_path / 'opt'), 'opt', False)]
    monkeypatch.setattr(B, 'items', lambda: fake)
    ok, msg = B.engine_data_ready()
    assert not ok and 'nope.npz' in msg and 'bootstrap_data.py' in msg
    from mh370engine.runtime import api as rt
    from mh370engine.runtime.config import load_config
    cfg = load_config('B')
    assert rt.uses_real_core(cfg)
    with pytest.raises(rt.DataMissing, match='bootstrap_data.py'):
        rt.check_engine_data(cfg)
    # synthetic (test-factory) configs are never blocked
    syn = {'model': {'propagator': {'factory': 'x:y'}}}
    assert not rt.uses_real_core(syn)
    rt.check_engine_data(syn)


def test_cli_data_check_runs(capsys):
    from mh370engine.runtime.cli import main
    rc = main(['data'])
    out = capsys.readouterr().out
    assert rc in (0, 1) and 'era5_cube_f32.npz' in out


def test_coverage_paths_match_engine_cache():
    """bootstrap.coverage_path must name the file CoverageGrid.build writes (same hashing)."""
    from mh370engine.obs.coverage import CoverageGrid
    import inspect
    assert "coverage_engine_{h}.npz" in inspect.getsource(CoverageGrid.build)
    specs = B.coverage_specs()
    have = [os.path.exists(B.coverage_path(l, kw)) for l, kw in specs]
    if not any(have):
        pytest.skip('coverage caches not built')
    assert all(have)


@pytest.mark.skipif(not os.path.exists(B.FUEL_WB), reason='fuel workbook not downloaded (run the bootstrap)')
def test_fuel_extraction_reproduces_manifest(tmp_path):
    out = str(tmp_path / 'tables.json')
    B.fuel_extract(B.FUEL_WB, out)
    assert B.fuel_tables_digest(out) == B.load_manifest()['fuel']['tables_sha256']
    assert json.load(open(out))['sha256'] == B.load_manifest()['fuel']['workbook_sha256']


@pytest.mark.skipif(not os.path.exists(os.path.join(B.CACHE, 'era5_cube_f32.npz')), reason='cube not built')
def test_existing_caches_verify():
    m = B.load_manifest()
    assert B.cube_digest(os.path.join(B.CACHE, 'era5_cube_f32.npz'))['sha256'] == m['era5_cube']['sha256']
    fp = B.igrf_fingerprint(os.path.join(B.CACHE, 'igrf_decl_20140308.npz'))
    assert np.allclose(fp['probe'], m['igrf']['probe'], atol=1e-4)

