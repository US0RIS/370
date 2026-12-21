"""Observation models (mode handling, radar, VIIRS geometry, coverage, log-on/fuel, debris) and the registry."""
from dataclasses import replace
import numpy as np
import pytest

from tests.core.conftest import one
from mh370engine.api import Leg, Observation, ConstraintMode as CM, StateHistory
from mh370engine.physics.geo import hms, NM
from mh370engine.obs import get_models
from mh370engine.evidence import load_registry, DoubleCountingError, RegistryError

M = get_models()
T0 = hms(18, 22, 12)


def _hist(lat, lon, alt=11000.0, t=(T0, T0 + 60), trk=180.0, gs=240.0, **kw):
    n = np.size(lat); T = len(t)
    a = lambda v: np.broadcast_to(np.asarray(v, float), (T, n)).copy()
    return StateHistory(t=np.asarray(t, float), lat=a(lat), lon=a(lon), alt=a(alt), tas=a(gs), gs=a(gs), hdg=a(trk),
                        trk=a(trk), vs=a(0.0), bank=a(0.0), mass=a(2e5), fuel=a(3e4), engines=np.full((T, n), 2),
                        leg_index=np.zeros((T, n), int), valid=np.ones(n, bool), **kw)


def _o(kind, model, t, value, sigma, mode=CM.PROB, **kw):
    return Observation(f'X-{kind}', kind, t, kw.pop('t_sigma', 0.0), value, sigma, model, 'test', 'established', mode, **kw)


def test_modes_radar():
    h = _hist(np.array([6.5, 6.5 + 8 / 111.195]), np.array([96.3, 96.3]))
    o = _o('radar_position', 'radar_position', T0, {'lat': 6.5, 'lon': 96.3}, 1852.0)
    ll, d = M['radar_position'].loglik(h, o, None)
    assert ll[0] > ll[1] and abs(d["z"][1] - 8 / 1.852) < 0.01
    llh, _ = M['radar_position'].loglik(h, replace(o, mode=CM.HARD), None)
    assert llh[0] == 0.0 and llh[1] == -np.inf
    lld, dd = M['radar_position'].loglik(h, replace(o, mode=CM.DIAG), None)
    assert np.all(lld == 0) and np.isfinite(dd['residual']).all()
    llo, _ = M['radar_position'].loglik(h, replace(o, mode=CM.OFF), None)
    assert np.all(llo == 0)


def test_radar_ellipse_orientation():
    o = _o('radar_position', 'radar_position', T0, {'lat': 0.0, 'lon': 0.0}, {'along_m': 3 * 1852, 'cross_m': 1852, 'axis_deg': 90.0})
    h = _hist(np.array([0.0, 2 * 1.852 / 111.195]), np.array([2 * 1.852 / 111.195, 0.0]))   # 2 NM east / 2 NM north
    _, d = M['radar_position'].loglik(h, o, None)
    assert abs(d['z'][0] - 2 / 3) < 0.01 and abs(d['z'][1] - 2.0) < 0.01


def test_viirs_exact_parallax():
    from mh370engine.obs.viirs import apparent_position, satellite_from_geometry
    from mh370engine.obs.common import local_en_km
    sat = satellite_from_geometry(5.36855, 94.12915, 37.4, 98.0, 1049.0)
    # a light at the pixel at sea level maps onto itself
    la, lo = apparent_position(np.array([5.36855]), np.array([94.12915]), np.array([0.0]), sat)
    assert abs(la[0] - 5.36855) < 1e-7 and abs(lo[0] - 94.12915) < 1e-7
    # an aircraft at 38,000 ft that appears at the pixel lies ~8.8 km toward the satellite (mh370map: 9.3 km; see docs)
    from mh370engine.physics.geo import gc_dest
    best = None
    for d in np.linspace(8.0, 10.0, 201):
        a_la, a_lo = gc_dest(5.36855, 94.12915, 98.0, d * 1e3)
        pl, po = apparent_position(np.array([a_la]), np.array([a_lo]), np.array([38000 * 0.3048]), sat)
        e, n = local_en_km(pl[0], po[0], 5.36855, 94.12915)
        m = np.hypot(e, n)
        if best is None or m < best[0]:
            best = (m, d)
    assert best[0] < 0.05 and 8.6 < best[1] < 9.0


def test_viirs_mixture_and_hard():
    from mh370engine.obs.viirs import satellite_from_geometry
    o = _o('viirs_light', 'viirs_light', T0 + 30, {'lat': 5.36855, 'lon': 94.12915}, 0.93, meta={'alt_model': 'pressure'})
    h = _hist(np.array([5.36855, 4.0]), np.array([94.12915, 94.0]), alt=0.0)
    ll, d = M['viirs_light'].loglik(h, o, None)
    floor = np.log(0.5) + np.log(0.25 * 1.1e-4)
    assert abs(ll[1] - floor) < 1e-6 and ll[0] > floor + 7
    llh, _ = M['viirs_light'].loglik(h, replace(o, mode=CM.HARD, meta={'alt_model': 'pressure', 'p0': 0.0}), None)
    assert llh[0] == 0 and llh[1] == -np.inf


def test_bfo_series_neff():
    t = hms(18, 40, 0)
    h = _hist(np.array([5.0]), np.array([94.0]), t=(t - 100, t + 100))
    pred = M['bfo'].predict(h, _o('bfo', 'bfo', t, 0.0, 7.0), None)[2][0, 0]
    ser = _o('bfo', 'bfo', t, [pred + 7.0] * 10, 7.0, meta={'times': [t] * 10, 'n_eff': 2})
    _, d = M['bfo'].loglik(h, ser, None)
    assert abs(d['z'][0] - 7.0 / (7.0 / np.sqrt(2))) < 1e-6
    ser2 = replace(ser, meta={'times': [t] * 10, 'n_eff': 2, 'afc_sigma': 3.0})
    _, d2 = M['bfo'].loglik(h, ser2, None)
    assert abs(d2['sigma_eff'] - np.sqrt(49 / 2 + 9)) < 1e-9
    # bias nuisance shifts the prediction
    class P: nuisance = {'bfo_bias': np.array([7.0])}
    _, d3 = M['bfo'].loglik(h, ser, P())
    assert abs(d3['residual'][0]) < 1e-9


def test_logon_and_fuel_models():
    t = hms(0, 19, 29.416, 8)
    h = _hist(np.array([-37.0, -37.0, -37.0]), np.array([89.0] * 3), t=(t - 600, t + 10),
              t_exhaust=np.array([t - 150, t - 400, np.nan]), t_impact=np.array([np.nan, np.nan, np.nan]))
    o = _o('logon', 'logon', t, 'x', None, meta={'type': 'eof_logon', 'delay_range_s': [100, 240], 'edge_sigma_s': 10})
    ll, d = M['logon'].loglik(h, o, None)
    assert np.isfinite(ll[0]) and ll[1] < ll[0] - 50 and ll[2] < ll[1] and np.isfinite(ll[2])   # graded, no cliff
    assert d['mefe_after_logon'][2]
    llh, _ = M['logon'].loglik(h, replace(o, mode=CM.HARD), None)
    assert list(llh == 0) == [True, False, False]
    h.t_impact = np.array([t - 5, np.nan, np.nan])
    ll, _ = M['logon'].loglik(h, o, None)
    llh, _ = M['logon'].loglik(h, replace(o, mode=CM.HARD), None)
    assert np.isfinite(ll[0]) and llh[0] == -np.inf          # impacted before the log-on: HARD rejects
    f = _o('fuel', 'fuel_mefe', None, t - 120, 60.0)
    ll, d = M['fuel_mefe'].loglik(h, f, None)
    assert abs(d['z'][0] - 0.5) < 1e-9 and np.isfinite(ll[2]) and ll[2] < ll[0]


def test_coverage_inside_and_outside():
    reg = load_registry()
    o = reg.by_id['COV-P2']
    # a point well inside the Phase-2 searched area (E08/ATSB: arc 7 near 35.5S 92.9E) and one far outside
    h = _hist(np.array([-35.0, -20.0]), np.array([93.4, 80.0]), t=(T0, T0 + 1))
    ll, d = M['coverage'].loglik(h, o, None)
    assert d['predicted'][0] > 0.95 and d['predicted'][1] == 0.0
    assert abs(ll[0] - np.log(1 - 0.925 * d['predicted'][0])) < 1e-6 and ll[1] == 0.0
    lls, ds = M['coverage'].loglik(h, replace(o, meta={**o.meta, 'strict': True}), None)
    assert lls[0] < ll[0]
    llh, _ = M['coverage'].loglik(h, replace(o, mode=CM.HARD), None)
    assert llh[0] == -np.inf and llh[1] == 0.0
    gj = M['coverage'].coverage_gaps_geojson(o)
    assert gj['type'] == 'FeatureCollection'


def test_debris_placeholder():
    o = load_registry().by_id['DEBRIS-reunion-right-flaperon']
    h = _hist(np.array([-37.0]), np.array([89.0]))
    assert np.all(M['debris_drift'].loglik(h, o, None)[0] == 0)
    with pytest.raises(NotImplementedError):
        M['debris_drift'].loglik(h, replace(o, mode=CM.PROB), None)


def test_registry_contents_and_rules():
    reg = load_registry()
    b = reg.by_id
    assert reg.header['schema_version'] == 1
    assert b['BTO-182527'].value == 17120 - 4600 and b['BTO-182527'].sigma == 62
    assert b['BTO-182534'].value == 51700 - 5 * 7820 and b['BTO-182534'].sigma == 43
    assert b['BTO-001937'].value == 49660 - 4 * 7820 and b['BTO-001059'].sigma == 29
    assert b['BFO-1840-CALL'].meta['n_eff'] == 2 and len(b['BFO-1840-CALL'].value) > 30
    assert b['FUEL-MEFE'].depends_on == ['LOGON-001929'] and b['FUEL-MEFE'].meta['evidence_class'] == 'derived'
    assert b['VIIRS-185537'].confidence == 'candidate' and b['VIIRS-185537'].mode == CM.DIAG
    assert b['COV-P2'].meta['class'] == 'confirmed_sonar'
    assert all(o.mode == CM.OFF for o in reg.observations if o.kind == 'debris')
    assert 'RADAR-182212' in b
    with pytest.raises(DoubleCountingError):
        load_registry(overrides={'FUEL-MEFE': 'prob'})
    with pytest.raises(RegistryError):
        load_registry(overrides={'NO-SUCH-ID': 'prob'})
    r = load_registry(overrides={'kind:bto': 'hard', 'BTO-001929': 'off', 'group:viirs': {'mode': 'prob', 'meta': {'p0': 0.2}}})
    assert r.by_id['BTO-001929'].mode == CM.OFF and r.by_id['BTO-182527'].mode == CM.HARD
    assert r.by_id['VIIRS-185537'].meta['p0'] == 0.2 and r.by_id['VIIRS-185537'].meta['p_det'] == 0.75


def test_registry_kind_rules_do_not_double_count():
    """Experiment rules like 'kind: [radar_position, bto, bfo, logon, fuel] -> hard' must not activate alternative /
    uncalibrated / derived duplicates (they carry their own kinds)."""
    from mh370engine.runtime.config import apply_rules
    obs = load_registry().observations
    out, _ = apply_rules(obs, [{'match': {'kind': ['radar_position', 'bto', 'bfo', 'logon', 'fuel']}, 'mode': 'hard'},
                               {'match': {'kind': 'coverage'}, 'mode': 'hard'}])
    act = {o.id for o in out if o.mode == CM.HARD}
    assert 'RADAR-182212-NDA' not in act and 'BTO-182810-T' not in act and 'FUEL-MEFE' not in act


def test_all_registry_models_exist():
    for o in load_registry().observations:
        assert o.model in M, o.id


def test_series_time_is_last_element():
    """A solver that propagates to obs.t must have the state for every element of a BFO series."""
    for o in load_registry().observations:
        if isinstance(o.meta, dict) and o.meta.get('times'):
            assert abs(o.t - max(o.meta['times'])) < 1e-6, o.id
