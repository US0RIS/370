"""E09 fuel-flow model for 9M-MRO (B777-200ER, RR Trent 892B), built from the Boeing-derived performance grids in
Ulich's public workbook (see extract_tables.py) using the classical corrected-parameter similarity:
    FF_engine / (delta * theta^x) = G(W/delta, Mach)          (ISA tables; Reynolds effects neglected)
G is a smooth polynomial surface in (ln W0, Mach) fitted by least squares to every non-filler grid cell.
Off-ISA: fuel flow scales by (1 + kT * dISA/10)  with kT the FPPM footnote coefficient (~3 % per 10 C), at fixed
Mach and W/delta. Engine deterioration / airframe-specific factor: (1 + PDA). Packs-off: -dpack kg/h/engine.

Units: W in kg, FL in hft, FF in kg/h (both engines unless stated)."""
import json, numpy as np
P0, T0 = 101325.0, 288.15

def isa(fl):
    h = np.asarray(fl, float) * 30.48
    T = np.where(h < 11000, T0 - 0.0065 * h, 216.65)
    p = np.where(h < 11000, P0 * (1 - 2.25577e-5 * h) ** 5.25588, 22632.06 * np.exp(-(h - 11000) / 6341.62))
    return p / P0, T

TAB_DEFAULT = ('lrc', 'm084', 'hold')

def load_points(tables=TAB_DEFAULT, path='data/cache/fuel/tables.json', drop=('filler', 'unlabelled')):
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
    if 'hold' in tables: add('hold_ff', 'hold_mach', 'hold', scale=1.05)   # tables include +5 % racetrack allowance
    if 'mrc' in tables: add('mrc_ff', 'mrc_mach', 'mrc')
    if 'ci52' in tables: add('ci52_ff', 'ci52_mach', 'ci52')
    W, FL, M, FF = (np.array([r[k] for r in rows], float) for k in range(4))
    return W, FL, M, FF, np.array([r[4] for r in rows])

def design(lw0, m, deg=(3, 4), fl=None):
    """Polynomial basis in u = scaled ln(W/delta [t]) and v = scaled Mach, plus a linear pressure-altitude term
    (absorbs Reynolds-number / residual temperature effects at ISA; reduces table rms from 1.35 % to 0.75 %)."""
    u = (lw0 - 6.5) / 0.4; v = (m - 0.7) / 0.1
    cols = [u ** a * v ** b for a in range(deg[0] + 1) for b in range(deg[1] + 1) if a + b <= max(deg)]
    if fl is not None: cols.append(np.broadcast_to((np.asarray(fl, float) - 350.0) / 100.0, np.shape(u)))
    return np.stack(cols, -1)

class FuelModel:
    def __init__(self, tables=TAB_DEFAULT, x=0.5, deg=(3, 4), fl_min=200):
        W, FL, M, FF, src = load_points(tables)
        k = FL >= fl_min
        self.pts = (W[k], FL[k], M[k], FF[k], src[k]); self.x = x; self.deg = deg
        d, T = isa(FL[k]); th = T / T0
        y = np.log(FF[k] / (d * th ** x)); A = design(np.log(W[k] / 1000 / d), M[k], deg, FL[k])
        self.coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        self.resid = y - A @ self.coef
        # envelope: max W/delta seen in the tables per Mach bin (used to flag infeasible / extrapolated states)
        lw0 = np.log(W[k] / 1000 / d)
        self.mb = np.arange(0.55, 0.90, 0.01)
        self.w0max = np.array([lw0[np.abs(M[k] - mb) < 0.02].max() if np.any(np.abs(M[k] - mb) < 0.02) else np.nan for mb in self.mb])
        self.mrange = (M[k].min(), M[k].max())

    def ff_engine_isa(self, W, fl, m):
        d, T = isa(fl); th = T / T0
        return d * th ** self.x * np.exp(design(np.log(np.asarray(W) / 1000 / d), np.asarray(m, float), self.deg, fl) @ self.coef)

    def ff_total(self, W, fl, m, disa=0.0, kT=0.03, pda=0.015, dpack=0.0):
        """Both engines, kg/h. kT: fractional FF change per 10 C ISA deviation; dpack: kg/h/engine saved if packs off."""
        return 2.0 * (self.ff_engine_isa(W, fl, m) * (1 + kT * np.asarray(disa) / 10.0) - dpack) * (1 + pda)

    def envelope_margin(self, W, fl, m):
        """ln(W0max(M)) - ln(W0): <0 means heavier/higher than any tabulated state at that Mach (beyond the cruise
        envelope covered by the FPPM grids)."""
        d, _ = isa(fl)
        lw0 = np.log(np.asarray(W) / 1000 / d)
        return np.interp(m, self.mb[np.isfinite(self.w0max)], self.w0max[np.isfinite(self.w0max)]) - lw0
