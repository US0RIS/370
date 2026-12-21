"""Physics: ERA5 cube vs src/flight.Wind, IGRF declination, ISA/speed conversions, turn physics, fuel model port
vs E09 (equality and the E09 validation numbers), mass bookkeeping, EOF prior."""
import os, sys, json
import numpy as np
import pytest

from tests.core.conftest import ROOT


def test_era5_cube_matches_src_flight_wind(src_modules):
    _, _, flight = src_modules
    from mh370engine.physics.atmosphere import Atmosphere
    atm = Atmosphere.load()
    W = flight.Wind()
    rng = np.random.default_rng(1)
    n = 400
    t = rng.uniform(15 * 3600, 26 * 3600, n); lat = rng.uniform(-45, 15, n); lon = rng.uniform(80, 110, n)
    p = rng.uniform(150e2, 900e2, n)
    u0, v0, T0 = W(t, p, lat, lon)
    s = atm.sample(t, p, lat, lon)
    assert np.max(np.abs(s['u'] - u0)) < 1e-3
    assert np.max(np.abs(s['v'] - v0)) < 1e-3
    assert np.max(np.abs(s['T'] - T0)) < 1e-3
    assert np.all(s['flag'] == 0)


def test_era5_outside_cube_flags_isa():
    from mh370engine.physics.atmosphere import Atmosphere, isa_temperature, ATM_OUTSIDE
    atm = Atmosphere.load()
    s = atm.sample_alt(20 * 3600, 10000.0, -60.0, 95.0)
    assert (int(s['flag'][0]) & ATM_OUTSIDE) and s['u'][0] == 0.0
    assert abs(s['T'][0] - isa_temperature(10000.0)) < 1e-9


def test_declination_matches_src_flight(src_modules):
    _, _, flight = src_modules
    from mh370engine.physics.magvar import Declination
    D = Declination(); D0 = flight.Declination()
    lat = np.array([6.5, -20.0, -38.0, 0.0]); lon = np.array([96.0, 93.0, 88.0, 100.0])
    assert np.allclose(D(lat, lon), D0(lat, lon), atol=1e-6)


def test_isa_and_speed_conversions():
    from mh370engine.physics.atmosphere import isa_pressure, isa_temperature, pressure_to_alt
    from mh370engine.physics.b777 import mach_from_cas, cas_from_mach, tas_from_mach
    assert abs(isa_pressure(0.0) - 101325.0) < 1e-6
    assert abs(isa_pressure(11000.0) - 22632.06) < 0.5            # tropopause
    assert abs(isa_temperature(11000.0) - 216.65) < 1e-6
    assert abs(pressure_to_alt(isa_pressure(10668.0)) - 10668.0) < 1e-3
    p = isa_pressure(10668.0)                                     # FL350
    m = mach_from_cas(cas_from_mach(0.82, p), p)
    assert abs(m - 0.82) < 1e-9
    # 280 KCAS at FL350 ~ M0.82 (standard aviation figure, +-0.01)
    assert abs(mach_from_cas(280 * 0.514444, p) - 0.82) < 0.01
    assert abs(tas_from_mach(1.0, 288.15) - 340.294) < 0.01


def test_turn_radius_and_rate():
    from mh370engine.physics.b777 import turn_radius_m, turn_rate_deg_s, load_factor
    assert abs(turn_radius_m(250.0, 25.0) - 250.0 ** 2 / (9.80665 * np.tan(np.radians(25)))) < 1e-6
    assert abs(turn_radius_m(250.0, 25.0) / 1e3 - 13.67) < 0.01
    assert abs(turn_rate_deg_s(250.0, 25.0) - np.degrees(9.80665 * np.tan(np.radians(25)) / 250.0)) < 1e-9
    assert abs(load_factor(60.0) - 2.0) < 1e-9


@pytest.fixture(scope='module')
def e09():
    sys.path.insert(0, os.path.join(ROOT, 'experiments/E09_fuel_model'))
    cwd = os.getcwd(); os.chdir(ROOT)
    import fuelmodel
    fm0 = fuelmodel.FuelModel()
    os.chdir(cwd)
    return fuelmodel, fm0


def test_fuel_port_equals_e09(e09):
    fuelmodel, fm0 = e09
    from mh370engine.physics.fuel import FuelModel
    fm = FuelModel()
    rng = np.random.default_rng(2)
    W = rng.uniform(180e3, 220e3, 200); fl = rng.uniform(250, 400, 200); m = rng.uniform(0.75, 0.85, 200)
    a = fm.ff_total(W, fl, m, 2.0, 0.03, 0.015); b = fm0.ff_total(W, fl, m, 2.0, 0.03, 0.015)
    assert np.max(np.abs(a / b - 1)) < 1e-9


def test_fuel_e09_c3_reproduction():
    """C3: Boeing Appendix 1.6E Table 3 segment burns 17:07-18:28 -> arc-1 fuel; E09: model 33,564 kg vs Boeing
    33,524 kg (pda 0)."""
    from mh370engine.physics.fuel import FuelModel
    LB = 0.45359237
    fm = FuelModel()
    zfw = (480600 - 96562.5) * LB
    f = 96562.5 * LB
    for hrs, fl, m, _ in [(0.36, 350, 0.829, 91242), (0.023, 350, 0.815, 90911), (0.54, 300, 0.865, 81104),
                          (0.34, 300, 0.852, 75425), (0.092, 300, 0.838, 73908)]:
        for _ in range(20):
            f -= fm.ff_total(zfw + f, fl, m, 0, 0.03, 0.0) * hrs / 20
    val = json.load(open(os.path.join(ROOT, 'experiments/E09_fuel_model/validation.json')))
    assert abs(f - val['C3_boeing_table3']['pda0.0']['arc1_model_kg']) < 2.0
    assert abs(f - 73908 * LB) < 100.0


def test_fuel_e09_c2_endurance_in_domain():
    """C2 (Boeing Table 4 endurance from arc 1): E09 rms 0.243 h over the 14 in-domain rows (pda 0)."""
    from mh370engine.physics.fuel import FuelModel, isa
    val = json.load(open(os.path.join(ROOT, 'experiments/E09_fuel_model/validation.json')))['C2_boeing_table4']
    fm = FuelModel(); LB = 0.45359237
    fuel0 = 73908 * LB; zfw = (480600 - 96562.5) * LB
    d = []
    for r in val['rows']:
        if not r['in_table_domain']:
            continue
        f, t = fuel0, 0.0
        while f > 0:
            ff = fm.ff_total(zfw + f, r['FL'], r['mach_from_TAS'], 0.0, 0.03, 0.0)
            h = min(60.0, f / ff * 3600); f -= ff * h / 3600; t += h
        d.append(t / 3600 - r['boeing_h'])
    rms = float(np.sqrt(np.mean(np.square(d))))
    assert len(d) == val['model_h_pda0']['n']
    assert abs(rms - val['model_h_pda0']['rms_h']) < 0.01


def test_mass_bookkeeping_constants():
    from mh370engine.physics import b777
    assert b777.ZFW == 174369.0
    assert abs(b777.GWT_1707 - 480600 * 0.45359237) < 1.0
    # ZFW + FOB vs GWT: within 0.1 % (FOB is FQIS to 100 kg; GWT label error documented)
    assert abs(b777.ZFW + b777.FOB_1707 - b777.GWT_1707) / b777.GWT_1707 < 1e-3
    W, f = b777.mass_state_1822()
    assert abs(f - 75425 * 0.45359237) < 1.0 and abs(W - b777.ZFW - f) < 1e-6


def test_performance_limits_monotonic():
    from mh370engine.physics.b777 import Performance
    P = Performance()
    w = np.array([200e3, 210e3, 220e3, 240e3])
    c = P.max_fl(w)
    assert np.all(np.diff(c) <= 0) and 380 <= c[0] <= 431
    m = P.lrc_mach(np.full(3, 205e3), np.array([300, 350, 390]))
    assert np.all((m > 0.75) & (m < 0.86))


def test_eof_prior_ranges():
    from mh370engine.physics import eof
    s = eof.sample_prior(5000, np.random.default_rng(0), p_controlled=0.2)
    assert np.all((s['logon_delay'] >= 100) & (s['logon_delay'] <= 240))
    assert 0.1 < s['eof_family'].mean() < 0.3
    assert np.all(s['eof_ld'] >= 15) and np.all(s['eof_ld'] <= 19)
