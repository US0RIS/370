"""Browser smoke test: starts the server (fixture mode, and default mode) and drives the page with Playwright (Node).

Skips when node or the playwright package is not available. Screenshots go to tests/ui/screenshots/ (override with
MH370_UI_SHOTS). The fixture is synthetic; the smoke test checks the UI mechanics, not results.
"""
import json
import os
import shutil
import socket
import subprocess
import sys
import time
import urllib.request

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SHOTS = os.environ.get('MH370_UI_SHOTS', os.path.join(HERE, 'screenshots'))


def _node_playwright():
    node = shutil.which('node')
    if not node:
        return None
    r = subprocess.run([node, '-e', "try{require('playwright')}catch(e){require(require('child_process').execSync('npm root -g').toString().trim()+'/playwright')}"],
                       capture_output=True)
    return node if r.returncode == 0 else None


def _free_port():
    s = socket.socket()
    s.bind(('127.0.0.1', 0))
    p = s.getsockname()[1]
    s.close()
    return p


def _serve(args):
    port = _free_port()
    proc = subprocess.Popen([sys.executable, '-m', 'mh370engine.server', '--port', str(port), *args], cwd=ROOT,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    url = f'http://127.0.0.1:{port}'
    for _ in range(100):
        try:
            urllib.request.urlopen(url + '/api/health', timeout=1)
            return proc, url
        except Exception:
            time.sleep(0.2)
    proc.kill()
    raise RuntimeError('server did not start: ' + proc.stdout.read().decode(errors='replace'))


NODE = _node_playwright()


@pytest.mark.skipif(NODE is None, reason='node + playwright not available')
@pytest.mark.parametrize('mode', ['fixture', 'default'])
def test_ui_smoke(mode):
    args = ['--fixture', os.path.join(HERE, 'fixtures', 'fixture_run.json')] if mode == 'fixture' else []
    proc, url = _serve(args)
    try:
        out = os.path.join(SHOTS, mode)
        cmd = [NODE, os.path.join(HERE, 'smoke.mjs'), url, out] + (['--fixture'] if mode == 'fixture' else [])
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=240, cwd=ROOT)
        line = (r.stdout.strip().splitlines() or ['{}'])[-1]
        res = json.loads(line) if line.startswith('{') else {'errors': [r.stdout + r.stderr]}
        assert r.returncode == 0, json.dumps(res, indent=1) + r.stderr[-2000:]
        assert os.path.exists(os.path.join(out, '01_initial.png'))
    finally:
        proc.terminate()
        proc.wait(10)
