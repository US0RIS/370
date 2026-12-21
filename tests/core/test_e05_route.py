"""Reproduce E05 with the engine (propagator + observation models):
 (1) the sensitivity.py best fit (Ulich-Bodin route family with pixel): chi2_satcom ~3.3, pixel miss < 1 km;
 (2) the E05 endpoint: CTT 185.85 deg, M0.775, FL260 from the raw pixel at 18:55:37 -> ~37.33S 89.45E at 00:19:29."""
import json, os, sys
import numpy as np
import pytest

from tests.core.conftest import ROOT, one
from mh370engine.api import Leg, Observation, ConstraintMode
from mh370engine.physics.geo import hms, gc_dest, NM

BEST = json.load(open(os.path.join(ROOT, 'experiments/E05_viirs_pixel_consistency/results_sensitivity.json')))


def _best():
    d = BEST
    for k in ('best_with_pixel', 'fit_with_pixel', 'best_fit_with_pixel'):
        if k in d:
            return d[k]
    for v in d.values():
        if isinstance(v, dict):
            for k in ('best_with_pixel',):
                if k in v:
                    return v[k]
    raise KeyError('best_with_pixel not found')


@pytest.fixture(scope='module')
def e05():
    sys.path.insert(0, os.path.join(ROOT, 'src'))
    sys.path.insert(0, os.path.join(ROOT, 'experiments/E05_viirs_pixel_consistency'))
    cwd = os.getcwd(); os.chdir(ROOT)
    try:
        import sensitivity as S
    finally:
        os.chdir(cwd)
    return S


def test_e05_best_fit_reproduced(prop, e05):
    S = e05
    b = _best(); p = b.get('params', b)
    # offset phase end time from E05's own kinematics (the phase ends when the lateral offset is reached)
    pp = {k: float(p[k]) for k in S.KEYS}; full = dict(S.NOMINAL); full.update(pp)
    T, LA, LO, TR, GS, alt = S.fly({k: np.array([v]) for k, v in full.items()}, t_end=pp['t_turn'] + 10)
    off_heading = (TR[:, 0] - (296 + pp['off_ang'])) % 360
    in_off = np.where((T >= pp['t_off']) & (np.abs((off_heading + 180) % 360 - 180) < 0.5))[0]
    t_offend = T[in_off[-1]] if len(in_off) else pp['t_off'] + 300
    lat0, lon0 = gc_dest(6.503889, 96.491111, 296.0, pp['d_beyond'] * NM)
    lat0, lon0 = gc_dest(lat0, lon0, 296.0 + 90, pp['xtrk0'] * NM)
    alt = pp['fl'] * 30.48
    mk = lambda trk, tend, td=0: Leg('CTT', trk, 'MACH', pp['mach'], alt, 5.0, tend, pp['bank'], td)
    legs = [mk(296.0, pp['t_off']), mk(296.0 + pp['off_ang'], t_offend), mk(296.0 + pp['par_dtrk'], pp['t_turn']),
            mk(pp['final_trk'], np.inf, -1)]
    tobs = [o[0] for o in S.BTO_OBS] + [o[0] for o in S.BFO_28] + [o[0] for o in S.BFO_40] + [S.T_PIX]
    grid = np.unique(np.r_[hms(18, 22, 12), tobs, np.arange(hms(18, 22, 12), S.T_PIX + 61, 60)])
    prm, h = one(prop, legs, hms(18, 22, 12), lat0, lon0, alt, 296.0, grid=grid, tier=0)
    from mh370engine.obs import get_models
    M = get_models()
    mk_o = lambda oid, kind, t, v, s, meta: Observation(oid, kind, t, 0.0, v, s, kind, 'E05', 'reproduced',
                                                         ConstraintMode.PROB, meta=meta)
    chi = {'bto': 0.0, 'bfo': 0.0}
    for i, (t, v, s) in enumerate(S.BTO_OBS):
        _, d = M['bto'].loglik(h, mk_o(f'b{i}', 'bto', t, v, s, {'alt_model': 'pressure'}), prm)
        chi['bto'] += float(d['z'][0]) ** 2
    for i, (t, v) in enumerate(S.BFO_28 + S.BFO_40):
        _, d = M['bfo'].loglik(h, mk_o(f'f{i}', 'bfo', t, v, 7.0, {'alt_model': 'pressure'}), prm)
        chi['bfo'] += float(d['z'][0]) ** 2
    sat = chi['bto'] + chi['bfo']
    vo = Observation('V', 'viirs_light', S.T_PIX, 0.0, {'lat': 5.3686, 'lon': 94.1292}, 0.93, 'viirs_light', 'E05',
                     'candidate', ConstraintMode.PROB, meta={'alt_model': 'pressure', 'geometry': {'sat_azimuth_deg': 99.0}})
    _, dv = M['viirs_light'].loglik(h, vo, prm)
    miss = float(dv['miss_km'][0])
    print('chi2', chi, 'satcom', sat, 'E05', b.get('chi2'), 'miss_km', miss)
    assert sat < 6.0, chi                  # E05: 3.33 (bto 2.85, bfo28 0.40, bfo40 0.08)
    assert abs(sat - 3.33) < 0.3            # engine: 3.32
    assert miss < 1.0                      # E05: 0.39 km


def test_e05_ctt_endpoint(prop):
    t0 = hms(18, 55, 37.06); te = hms(0, 19, 29.416, day=8)
    legs = [Leg('CTT', 185.85, 'MACH', 0.775, 26000 * 0.3048, 0.0, np.inf)]
    _, h = one(prop, legs, t0, 5.36855, 94.12915, 26000 * 0.3048, 185.85, grid=[t0, te], tier=0)
    assert abs(h.lat[-1, 0] - (-37.33)) < 0.03 and abs(h.lon[-1, 0] - 89.45) < 0.03


def test_e05_ctt_dt_convergence(prop):
    from mh370engine.traj.propagator import LegPropagator
    t0 = hms(18, 55, 37.06); te = hms(0, 19, 29.416, day=8)
    legs = [Leg('CTT', 185.85, 'MACH', 0.775, 26000 * 0.3048, 0.0, np.inf)]
    fine = LegPropagator(prop.atm, prop.decl, prop.fm, prop.perf, dt=2.0, atm_every=1)
    _, a = one(prop, legs, t0, 5.36855, 94.12915, 26000 * 0.3048, 185.85, grid=[t0, te], tier=0)
    _, b = one(fine, legs, t0, 5.36855, 94.12915, 26000 * 0.3048, 185.85, grid=[t0, te], tier=0)
    d = np.hypot((a.lat[-1, 0] - b.lat[-1, 0]) * 111.2, (a.lon[-1, 0] - b.lon[-1, 0]) * 111.2 * 0.8)
    assert d < 0.5, d
