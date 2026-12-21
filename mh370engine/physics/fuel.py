"""B777-200ER / Trent 892B fuel-flow model (port of experiments/E09_fuel_model/fuelmodel.py).

Corrected-parameter similarity fitted to the Boeing-derived weight x flight-level grids in Ulich's public
workbook (data/cache/fuel/tables.json, built by experiments/E09_fuel_model/extract_tables.py; SHA-256 of the
workbook recorded there):

    FF_engine / (delta * theta^x) = exp(P(u, v) + c * (FL - 350)/100),   u = (ln(W/delta [t]) - 6.5)/0.4,
                                                                        v = (Mach - 0.7)/0.1

P is a total-degree-4 polynomial (u up to 3, v up to 4), x = 0.5. Off-ISA: x (1 + kT * dISA/10), kT = 0.03
(FPPM footnote coefficient, ~3 % per 10 C). Engine/airframe deterioration: x (1 + PDA). Units: W kg, FL in
hundreds of ft, FF kg/h (both engines from ff_total).

The port is numerically identical to the E09 class (regression test in tests/core/test_physics.py) and adds a
Numba scalar evaluator with the fitted coefficients for use inside the propagator.

Audit of E09 (2026-12-21): validate.py results reproduced (in-sample rms 0.75 %; Boeing Table 4 endurance rms
0.24 h over 14 in-domain rows; Table 3 arc-1 fuel 33,564 kg vs Boeing 33,524 kg at PDA 0). Points to note:
(1) leave-one-table-out on the LRC grid gives a -0.51 (log) mean residual: the model is NOT reliable when the
LRC table is withheld, i.e. the M0.84 + holding grids alone do not constrain low-Mach/high-W/delta states;
the full fit (all three tables) is what is validated. (2) Table 4 rows with Mach > ~0.86 are outside the table
domain (model overestimates endurance by 0.3-0.5 h there); `envelope_margin()` flags such states. (3) The
holding grid is divided by 1.05 (racetrack allowance) before fitting - correct per the FPPM note, but it means
the model represents straight-and-level flight at holding speed, not a racetrack. (4) validate.py C4 uses the
Factual Information GWT column labelled 'Kg' as pounds; the values (480,600) are only consistent with pounds
(218.0 t vs ZFW 174,369 kg + FOB 43,800 kg = 218.2 t), so the E09 interpretation is correct and the Factual
table's unit label is wrong.
"""
from __future__ import annotations
import os, json
import numpy as np
import numba as nb

P0, T0 = 101325.0, 288.15
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
TABLES = os.path.join(ROOT, 'data/cache/fuel/tables.json')
TAB_DEFAULT = ('lrc', 'm084', 'hold')


def isa(fl):
    h = np.asarray(fl, float) * 30.48
    T = np.where(h < 11000, T0 - 0.0065 * h, 216.65)
    p = np.where(h < 11000, P0 * (1 - 2.25577e-5 * h) ** 5.25588, 22632.06 * np.exp(-(h - 11000) / 6341.62))
    return p / P0, T


def load_tables(path=TABLES):
    return json.load(open(path))


def load_points(tables=TAB_DEFAULT, path=TABLES, drop=('filler', 'unlabelled')):
    T = json.load(open(path))['tables']
    rows = []

    def add(ffk, mk, name, mach_const=None, scale=1.0):
        g = T[ffk]; gm = T[mk] if mk else None
        for i, w in enumerate(g['w']):
            for j, fl in enumerate(g['fl']):
                v = g['v'][i][j]; c = g['c'][i][j]
                if v is None or c in drop: continue
                if mach_const is not None: m = mach_const
                else:
                    try:
                        jj = gm['fl'].index(fl); ii = gm['w'].index(w)
                    except ValueError: continue
                    m = gm['v'][ii][jj]
                    if m is None or gm['c'][ii][jj] in drop: continue
                rows.append((w * 1000.0, fl, m, v / scale, name))
    if 'lrc' in tables: add('lrc_ff', 'lrc_mach', 'lrc')
    if 'm084' in tables: add('m084_ff', None, 'm084', mach_const=0.84)
    if 'hold' in tables: add('hold_ff', 'hold_mach', 'hold', scale=1.05)
    if 'mrc' in tables: add('mrc_ff', 'mrc_mach', 'mrc')
    if 'ci52' in tables: add('ci52_ff', 'ci52_mach', 'ci52')
    W, FL, M, FF = (np.array([r[k] for r in rows], float) for k in range(4))
    return W, FL, M, FF, np.array([r[4] for r in rows])


def design(lw0, m, deg=(3, 4), fl=None):
    u = (lw0 - 6.5) / 0.4; v = (m - 0.7) / 0.1
    cols = [u ** a * v ** b for a in range(deg[0] + 1) for b in range(deg[1] + 1) if a + b <= max(deg)]
    if fl is not None: cols.append(np.broadcast_to((np.asarray(fl, float) - 350.0) / 100.0, np.shape(u)))
    return np.stack(cols, -1)


class FuelModel:
    def __init__(self, tables=TAB_DEFAULT, x=0.5, deg=(3, 4), fl_min=200, path=TABLES):
        W, FL, M, FF, src = load_points(tables, path)
        k = FL >= fl_min
        self.pts = (W[k], FL[k], M[k], FF[k], src[k]); self.x = x; self.deg = deg
        d, T = isa(FL[k]); th = T / T0
        y = np.log(FF[k] / (d * th ** x)); A = design(np.log(W[k] / 1000 / d), M[k], deg, FL[k])
        self.coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        self.resid = y - A @ self.coef
        lw0 = np.log(W[k] / 1000 / d)
        self.mb = np.arange(0.55, 0.90, 0.01)
        self.w0max = np.array([lw0[np.abs(M[k] - mb) < 0.02].max() if np.any(np.abs(M[k] - mb) < 0.02) else np.nan
                               for mb in self.mb])
        self.mrange = (M[k].min(), M[k].max())
        # exponents of the polynomial terms in the order used by design()
        self.powers = np.array([(a, b) for a in range(deg[0] + 1) for b in range(deg[1] + 1) if a + b <= max(deg)],
                               np.int64)
        ok = np.isfinite(self.w0max)
        self.env_m = np.ascontiguousarray(self.mb[ok]); self.env_w0 = np.ascontiguousarray(self.w0max[ok])

    def ff_engine_isa(self, W, fl, m):
        d, T = isa(fl); th = T / T0
        return d * th ** self.x * np.exp(design(np.log(np.asarray(W) / 1000 / d), np.asarray(m, float), self.deg, fl) @ self.coef)

    def ff_total(self, W, fl, m, disa=0.0, kT=0.03, pda=0.015, dpack=0.0):
        return 2.0 * (self.ff_engine_isa(W, fl, m) * (1 + kT * np.asarray(disa) / 10.0) - dpack) * (1 + pda)

    def envelope_margin(self, W, fl, m):
        d, _ = isa(fl)
        lw0 = np.log(np.asarray(W) / 1000 / d)
        return np.interp(m, self.env_m, self.env_w0) - lw0

    def nb_params(self):
        """Tuple consumed by nb_ff_engine_isa / nb_envelope_margin."""
        return (np.ascontiguousarray(self.coef[:-1]), float(self.coef[-1]), self.powers, float(self.x),
                self.env_m, self.env_w0)


@nb.njit(cache=True, fastmath=True)
def nb_ff_engine_isa(coef, cfl, powers, x, W, delta, theta, fl, m):
    """Per-engine ISA fuel flow (kg/h) for weight W (kg), pressure ratio delta, temperature ratio theta."""
    u = (math.log(W / 1000.0 / delta) - 6.5) / 0.4
    v = (m - 0.7) / 0.1
    s = cfl * (fl - 350.0) / 100.0
    for k in range(coef.shape[0]):
        s += coef[k] * (u ** powers[k, 0]) * (v ** powers[k, 1])
    return delta * theta ** x * math.exp(s)


@nb.njit(cache=True, fastmath=True)
def nb_envelope_margin(env_m, env_w0, W, delta, m):
    n = env_m.shape[0]
    if m <= env_m[0]:
        w0 = env_w0[0]
    elif m >= env_m[n - 1]:
        w0 = env_w0[n - 1]
    else:
        i = 0
        while env_m[i + 1] < m:
            i += 1
        f = (m - env_m[i]) / (env_m[i + 1] - env_m[i])
        w0 = env_w0[i] * (1 - f) + env_w0[i + 1] * f
    return w0 - math.log(W / 1000.0 / delta)


import math  # noqa: E402  (used inside the njit functions above)
