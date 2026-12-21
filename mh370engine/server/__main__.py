"""python -m mh370engine.server [--host 127.0.0.1] [--port 8370] [--store runs/mh370.sqlite] [--open]
                                [--fixture tests/ui/fixtures/fixture_run.json   # DEVELOPMENT ONLY]"""
from __future__ import annotations

import argparse
import threading
import time
import webbrowser


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog='python -m mh370engine.server', description='MH370 engine local UI server')
    ap.add_argument('--host', default='127.0.0.1', help='bind address (default 127.0.0.1: local only)')
    ap.add_argument('--port', type=int, default=8370)
    ap.add_argument('--store', default=None, help='SQLite store (default runs/mh370.sqlite)')
    ap.add_argument('--fixture', default=None,
                    help='DEVELOPMENT ONLY: serve a recorded UI fixture instead of the engine store (shown with a red banner)')
    ap.add_argument('--open', action='store_true', help='open the browser once the server is up')
    a = ap.parse_args(argv)
    import uvicorn
    from .app import create_app
    app = create_app(store=a.store, fixture=a.fixture)
    b = app.state.bridge
    print(f'[mh370engine.server] runtime mode: {b.mode} - {b.message}')
    inf = b.info()
    if inf.get('data_ready') is False:
        print(f"[mh370engine.server] WARNING: {inf.get('data_message')}")
    url = f'http://{a.host}:{a.port}/'
    if a.open:
        threading.Thread(target=lambda: (time.sleep(1.5), webbrowser.open(url)), daemon=True).start()
    print(f'[mh370engine.server] serving {url}  (Ctrl+C to stop)')
    uvicorn.run(app, host=a.host, port=a.port, log_level='warning')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
