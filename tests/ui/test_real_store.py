"""Server against the REAL runtime Store (mh370engine.runtime.store), populated through its own write methods with
placeholder rows. Checks wiring and conversions only; skipped when the runtime is not importable."""
import numpy as np
import pytest
from fastapi.testclient import TestClient

rt = pytest.importorskip('mh370engine.runtime')
from mh370engine.runtime.store import Store  # noqa: E402
from mh370engine.server.app import create_app  # noqa: E402


@pytest.fixture(scope='module')
def client(tmp_path_factory):
    d = tmp_path_factory.mktemp('ws')
    path = str(d / 'mh370.sqlite')
    s = Store(path)
    eid = s.create_experiment('ui-wiring-test', 'A', 'name: ui-wiring-test\n')
    rid = s.create_run(eid, 0, 1, 'replica 0', {'name': 'ui-wiring-test'})
    s.add_stage(rid, {'stage': 0, 't': 66327.0, 'label': 'test', 'ess': 10.0, 'log_z': -1.0, 'n_alive': 20, 'n_families': 1})
    s.add_particles(rid, 0, 66327.0, {'lat': np.array([6.0, 5.9]), 'lon': np.array([96.0, 95.9]), 'w': np.array([0.5, 0.5]),
                                      'family': np.array(['f0', 'f0']), 'loglik': np.zeros(2)})
    t = np.arange(66000.0, 67000.0, 100.0)
    tid = s.add_trajectory(rid, 'posterior', family='f0', weight=1.0, loglik=-1.0, log_prior=0.0, n_legs=1,
                           params={'legs': []}, summary={'end_lat': 5.0, 'end_lon': 95.0},
                           history={'t': t, 'lat': np.linspace(6.5, 5, t.size), 'lon': np.linspace(96.5, 95, t.size),
                                    'alt': np.full(t.size, 10000.0), 'gs': np.full(t.size, 230.0), 'trk': np.full(t.size, 200.0),
                                    'tas': np.full(t.size, 230.0), 'fuel': np.linspace(20000, 19000, t.size), 'leg_index': np.zeros(t.size, int)})
    s.upsert_family(rid, 'f0', status='alive', mass=1.0)
    s.add_event(rid, 'stage', {'stage': 0})
    app = create_app(store=path, imports_dir=str(d / 'imp'))
    assert app.state.bridge.mode == 'engine', app.state.bridge.message
    return TestClient(app), rid, tid


def test_real_store_endpoints(client):
    c, rid, tid = client
    exps = c.get('/api/experiments').json()
    assert exps[0]['runs'][0]['id'] == rid
    assert c.get(f'/api/runs/{rid}').json()['families'][0]['family'] == 'f0'
    assert len(c.get(f'/api/runs/{rid}/particles.geojson').json()['features']) == 2
    g = c.get(f'/api/runs/{rid}/trajectories.geojson').json()
    assert g['features'][0]['properties']['traj_id'] == tid
    h = c.get(f'/api/runs/{rid}/trajectories/{tid}').json()
    assert h['row']['summary']['end_lat'] == 5.0 and len(h['history']['t']) == 10
    assert c.get(f'/api/runs/{rid}/resting.geojson').json()['features'][0]['properties']['accepted'] is True
    assert c.get(f'/api/runs/{rid}/stages').json()[0]['label'] == 'test'
    ev = c.get('/api/events?after=0').json()
    assert any(e['type'] == 'stage' for e in ev)
    assert c.get('/api/schema').json()['type'] == 'object'
    assert isinstance(c.get('/api/presets').json(), list)


def test_real_store_pause_records_control(client):
    c, rid, _ = client
    assert c.post(f'/api/runs/{rid}/pause').status_code == 200
