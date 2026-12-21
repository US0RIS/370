"""Local web application server for the MH370 engine (ADR-12).

FastAPI app serving the static single-page UI (mh370engine/ui) and a REST + WebSocket API. The server never does
science itself: experiment control, particles, candidates and trajectory histories come from the runtime
(mh370engine.runtime, see docs/engine/RUNTIME_API.md) through :mod:`mh370engine.server.bridge`. Static evidence layers
(documented positions, arcs, coverage) are assembled in :mod:`mh370engine.server.layers` from files in data/raw and
from the core satcom model.

Run:  python -m mh370engine.server  (http://127.0.0.1:8370)
"""
def create_app(*a, **kw):  # lazy import keeps `import mh370engine.server.layers` light
    from .app import create_app as _c
    return _c(*a, **kw)
