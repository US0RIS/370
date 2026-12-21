"""Boeing 777-200ER (9M-MRO, RR Trent 892B) performance, limits and mass bookkeeping.

Everything here is either (a) taken from a cited document, (b) derived from the Boeing-derived performance
grids in data/cache/fuel/tables.json (Ulich workbook V5.6, see experiments/E09_fuel_model/extract_tables.py), or
(c) an explicitly labelled approximation. See docs/engine/MODELS.md section 'b777'.

Speeds
  TAS = M * sqrt(gamma R T) with T the ambient (ERA5) static temperature.
  CAS <-> Mach: standard compressible-flow (subsonic) relations with ISA sea-level reference.
Limits (validity flags, see LIMIT_* bit codes)
  MMO 0.87, VMO 330 KCAS (777-200ER AFM values as quoted in SIR Appendix 1.6E for MMO; VMO is the type value).
  Maximum altitude vs weight: highest tabulated FL of the FPPM LRC fuel-flow grid at that weight (+5 FL, half a
  grid step), capped at the certified 43,100 ft. This is the FPPM 'max cruise altitude' envelope (thrust/1.3 g
  buffet limited) as far as the grid shows it; between grid FLs it is uncertain by +-5 FL.
  Cruise envelope: E09 envelope_margin (W/delta beyond any tabulated state at that Mach) < -0.02 -> flagged.
  Minimum speed (approximation): holding-speed Mach of the FPPM holding grid minus 0.05 (holding speed is close
  to minimum-drag speed; flying slower is 'back side' and not a normal autopilot state). Soft flag only.
  Max climb rate (approximation): ROC_max = clip(300 ft/min + 25 ft/min per FL below the weight ceiling, 0, 3000).
  It reproduces the usual definition of the cruise ceiling (300 ft/min residual climb). Not data-derived.
  Bank: autopilot 25 deg (B777 AFDS limit in LNAV/HDG SEL AUTO); manual 35 deg normal maximum (bank-angle
  aural warning threshold); > 35 deg flagged.
Mass at 17:06:43 (last ACARS position report, Factual Information 2015 Table 1.9A and Table 1.6E):
  FOB 43,800 kg (FQIS, 100 kg resolution), ZFW 174,369 kg (load sheet). GWT 480,600 lb = 217,996 kg
  (the column is labelled 'Kg' but is in lb). ZFW + FOB = 218,169 kg; the 173 kg discrepancy (0.08 %) is within
  the FQIS resolution plus GWT computation tolerance and is carried as part of the fuel prior.
Fuel at 18:22:12: Boeing SIR Appendix 1.6E Table 3 (ISA, assumed FL350/FL300 segments): 75,425 lb = 34,212 kg at
  the last radar point, 73,908 lb = 33,524 kg at arc 1 (18:28). The engine default prior is N(34,212 kg, 350 kg);
  sigma covers PDA 0-3 % on the 9.6 t burnt since 17:07 (+-145 kg) and the unknown speed/altitude profile over the
  peninsula and the Strait (Boeing had to assume FL300 for the high-speed segments to stay below MMO) - an
  assumption, documented as such.
"""
from __future__ import annotations
import json, math
import numpy as np
import numba as nb

from .atmosphere import GAMMA, R_AIR, P0, T0_ISA, isa_pressure
from .geo import G0, KT, FT

MMO = 0.87
VMO_KCAS = 330.0
MAX_ALT_FT = 43100.0
BANK_AP = 25.0
BANK_MANUAL_MAX = 35.0
WING_AREA = 427.8                  # m^2 (777-200ER reference area)

# mass bookkeeping (kg)
LB = 0.45359237
ZFW = 174369.0                     # Factual Information 2015, Table 1.6E
FOB_1707 = 43800.0                 # ACARS 17:06:43 TOTFW (FQIS, 100 kg resolution)
GWT_1707 = 480600.0 * LB           # ACARS 17:06:43 GWT (lb, mislabelled 'Kg' in the table) = 217,996 kg
T_ACARS = 17 * 3600 + 6 * 60 + 43.0
FUEL_1822_BOEING = 75425.0 * LB    # SIR App. 1.6E Table 3, end of segment 4 (last radar point)
FUEL_ARC1_BOEING = 73908.0 * LB    # SIR App. 1.6E Table 3/4, arc 1 (18:28)
FUEL_1822_SIGMA = 350.0            # engine default prior sigma (assumption, see module doc)
PDA_MEAN, PDA_SIGMA = 0.015, 0.010 # performance-degradation allowance prior (E09; MH371 C5 ratio 1.007)

# limit bit codes (combined with traj flags; see traj/propagator.py)
LIM_MMO = 1 << 0
LIM_VMO = 1 << 1
LIM_ALT = 1 << 2
LIM_ENVELOPE = 1 << 3
LIM_MINSPEED = 1 << 4
LIM_CLIMB = 1 << 5
LIM_BANK = 1 << 6


def mass_state_1822(n=None, rng=None, sigma=FUEL_1822_SIGMA):
    """Default (mass0, fuel0) prior at the 18:22:12 radar fix. Returns scalars (n=None) or arrays of size n."""
    if n is None:
        return ZFW + FUEL_1822_BOEING, FUEL_1822_BOEING
    rng = rng or np.random.default_rng()
    f = FUEL_1822_BOEING + sigma * rng.standard_normal(n)
    return ZFW + f, f


# ------------------------------------------------------------------------------- speed conversions
def tas_from_mach(M, T):
    return np.asarray(M) * np.sqrt(GAMMA * R_AIR * np.asarray(T))


def mach_from_tas(tas, T):
    return np.asarray(tas) / np.sqrt(GAMMA * R_AIR * np.asarray(T))


A0 = math.sqrt(GAMMA * R_AIR * T0_ISA)     # 340.294 m/s


def mach_from_cas(cas, p):
    """CAS (m/s) at static pressure p (Pa) -> Mach (subsonic)."""
    qc = P0 * ((1 + 0.2 * (np.asarray(cas) / A0) ** 2) ** 3.5 - 1)
    return np.sqrt(5 * ((qc / np.asarray(p) + 1) ** (2 / 7) - 1))


def cas_from_mach(M, p):
    qc = np.asarray(p) * ((1 + 0.2 * np.asarray(M) ** 2) ** 3.5 - 1)
    return A0 * np.sqrt(5 * ((qc / P0 + 1) ** (2 / 7) - 1))


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_mach_from_cas(cas, p):
    qc = P0 * ((1.0 + 0.2 * (cas / A0) ** 2) ** 3.5 - 1.0)
    return math.sqrt(5.0 * ((qc / p + 1.0) ** (2.0 / 7.0) - 1.0))


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_cas_from_mach(M, p):
    qc = p * ((1.0 + 0.2 * M * M) ** 3.5 - 1.0)
    return A0 * math.sqrt(5.0 * ((qc / P0 + 1.0) ** (2.0 / 7.0) - 1.0))


# ------------------------------------------------------------------------------- table-derived schedules
def _dense_grid(g, drop=('filler', 'unlabelled', None)):
    """FPPM grid -> dense (nw, nfl) array with invalid cells filled by nearest valid value along FL."""
    w = np.array(g['w']) * 1000.0; fl = np.array(g['fl'])
    v = np.full((w.size, fl.size), np.nan)
    for i in range(w.size):
        for j in range(fl.size):
            if g['v'][i][j] is not None and g['c'][i][j] not in drop:
                v[i, j] = g['v'][i][j]
    valid = np.isfinite(v)
    for i in range(w.size):
        ok = np.where(valid[i])[0]
        if ok.size == 0: continue
        for j in range(fl.size):
            if not valid[i, j]:
                v[i, j] = v[i, ok[np.argmin(np.abs(ok - j))]]
    return w, fl, v, valid


class Performance:
    """Table-derived schedules and limits (LRC Mach, holding Mach, ceiling vs weight)."""

    def __init__(self, path=None):
        from .fuel import TABLES
        T = json.load(open(path or TABLES))['tables']
        self.lrc_w, self.lrc_fl, self.lrc_m, valid = _dense_grid(T['lrc_mach'])
        self.hold_w, self.hold_fl, self.hold_m, _ = _dense_grid(T['hold_mach'])
        wf, flf, _, vff = _dense_grid(T['lrc_ff'])
        self.ceil_w = wf
        self.ceil_fl = np.array([flf[np.where(vff[i])[0]].max() + 5.0 for i in range(wf.size)])
        self.ceil_fl = np.minimum(self.ceil_fl, MAX_ALT_FT / 100.0)

    def lrc_mach(self, W, fl):
        return _bilin(self.lrc_w, self.lrc_fl, self.lrc_m, W, fl)

    def hold_mach(self, W, fl):
        return _bilin(self.hold_w, self.hold_fl, self.hold_m, W, fl)

    def max_fl(self, W):
        return np.interp(W, self.ceil_w, self.ceil_fl)

    def max_roc_fpm(self, W, fl):
        return np.clip(300.0 + 25.0 * (self.max_fl(W) - np.asarray(fl)), 0.0, 3000.0)

    def nb_params(self):
        return (self.lrc_w, self.lrc_fl, np.ascontiguousarray(self.lrc_m), self.hold_w, self.hold_fl,
                np.ascontiguousarray(self.hold_m), self.ceil_w, self.ceil_fl)


def _bilin(xw, xf, v, W, fl):
    W = np.asarray(W, float); fl = np.asarray(fl, float)
    out = np.empty(np.broadcast(W, fl).shape)
    Wb, Fb = np.broadcast_arrays(W, fl)
    for idx in np.ndindex(out.shape):
        out[idx] = nb_bilin(xw, xf, v, Wb[idx], Fb[idx])
    return out


@nb.njit(cache=True, fastmath=True)
def nb_bilin(xw, xf, v, W, fl):
    """Bilinear interpolation on a (W, FL) grid with edge clamping."""
    nw = xw.shape[0]; nf = xf.shape[0]
    if W <= xw[0]: i = 0; a = 0.0
    elif W >= xw[nw - 1]: i = nw - 2; a = 1.0
    else:
        i = 0
        while xw[i + 1] < W: i += 1
        a = (W - xw[i]) / (xw[i + 1] - xw[i])
    if fl <= xf[0]: j = 0; b = 0.0
    elif fl >= xf[nf - 1]: j = nf - 2; b = 1.0
    else:
        j = 0
        while xf[j + 1] < fl: j += 1
        b = (fl - xf[j]) / (xf[j + 1] - xf[j])
    return ((1 - a) * ((1 - b) * v[i, j] + b * v[i, j + 1]) + a * ((1 - b) * v[i + 1, j] + b * v[i + 1, j + 1]))


@nb.njit(cache=True, fastmath=True, inline='always')
def nb_interp1(x, y, q):
    n = x.shape[0]
    if q <= x[0]: return y[0]
    if q >= x[n - 1]: return y[n - 1]
    i = 0
    while x[i + 1] < q: i += 1
    f = (q - x[i]) / (x[i + 1] - x[i])
    return y[i] * (1 - f) + y[i + 1] * f


# ------------------------------------------------------------------------------- turns
def turn_rate_deg_s(tas, bank_deg):
    """Coordinated level turn: psi_dot = g tan(phi) / V (rad/s) -> deg/s."""
    return np.degrees(G0 * np.tan(np.radians(bank_deg)) / np.asarray(tas))


def turn_radius_m(tas, bank_deg):
    return np.asarray(tas) ** 2 / (G0 * np.tan(np.radians(bank_deg)))


def load_factor(bank_deg):
    return 1.0 / np.cos(np.radians(bank_deg))


# ------------------------------------------------------------------------------- climb/descent fuel increment
ETA_OVERALL = 0.30          # approximation: overall propulsive efficiency used for the climb fuel increment
LHV = 43.0e6                # J/kg, Jet A-1 lower heating value
FF_IDLE_ENGINE = 600.0      # kg/h per engine at altitude idle (approximation, order of magnitude)


def climb_fuel_increment(W, vs):
    """Extra total fuel flow (kg/h) to change potential energy at vs (m/s): W g vs / (eta LHV). Approximation."""
    return np.asarray(W) * G0 * np.asarray(vs) / (ETA_OVERALL * LHV) * 3600.0
