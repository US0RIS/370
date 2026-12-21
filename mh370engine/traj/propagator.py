"""Leg-program trajectory propagator (implements api.Propagator).

Integration
  Particle-major Numba kernel (`prange` over particles, all time steps of one particle in registers). Fixed step
  `dt` (default 10 s), truncated so that every leg end time, every output grid time and every fuel event (first
  engine flameout, MEFE) is hit exactly. Scheme: explicit midpoint (RK2). The slope at the start of a step uses
  the wind/temperature sampled at the previous step's midpoint (lag dt/2): the predictor error is O(dt), which
  keeps the midpoint method second-order while needing ONE atmosphere lookup per step. Positions are advanced on
  the sphere (R_E) with the midpoint velocity.
  Cost controls (accuracy/speed trade-offs, all measured, see docs/engine/MODELS.md):
    atm_every (default 2): wind/T are re-sampled every 2nd step (20 s, ~5 km of flight; always re-sampled when
      the pressure level changes). Endpoint change vs atm_every=1: ~0.02 km after 4 h (CTT test case).
    ff_every (default 6): fuel flow re-evaluated every 6th step (1 min) and immediately after any change of
      altitude, Mach command or engine count. Fuel after 4 h changes by ~4 kg (0.01 %) vs ff_every=1.
    limits are checked every 18th step (3 min) and at every new leg.
  A batch-lockstep variant (B particles advanced with a common step) was tried and was ~2x slower in Numba;
  the particle-major form is kept.

Lateral modes (api.LATERAL_MODES): LNAV (great circle from the leg start along initial bearing lat_param, with
  optional lateral offset `Leg.offset` m, + right, captured with a 45 deg intercept), CTT/CMT (constant true /
  magnetic track: wind-corrected heading), CTH/CMH (constant true / magnetic heading), WPT (direct to waypoint
  index lat_param of params.nuisance['waypoints'] or the default table; after passing it the arrival track is
  held), HOLD (right-hand racetrack at the leg-start position, inbound course lat_param, 90 s outbound legs,
  turns at the leg bank angle; the inbound leg is flown with a 45 deg intercept law so wind drift is corrected).
Turns: coordinated, heading rate g tan(bank)/TAS, bank = Leg.bank (into this leg), direction Leg.turn_dir
  (0 shortest, -1 left, +1 right; a forced direction applies until the first heading capture of the leg).
  Roll-in/roll-out is instantaneous except for a linear roll-out inside the last step of a turn.
Speed modes (api.SPEED_MODES): MACH (speed_param = Mach), CAS (m/s), LRC (speed_param x FPPM LRC Mach at the
  current weight and FL). Mach changes are rate-limited to `mach_rate` (default 0.0015 /s, ~0.9 kt/s): assumption.
Vertical: climb/descend toward alt_target at |vs|; climbs are limited to the approximate max climb rate.
Fuel (tier >= 1): E09 fuel model with ERA5 ISA deviation, PDA nuisance (params.nuisance['pda'], default 0.015),
  plus a potential-energy increment in climb (b777.climb_fuel_increment) and an idle floor in descent.
Engines/EOF: tier 1: 2 engines until fuel = 0 (MEFE), then the deterministic default EOF descent.
  tier 2: first flameout when fuel <= eof_imbalance, single-engine drift-down (Mach -> holding Mach, descend to
  oei_fl at oei_vs, fuel x oei_ff_factor), MEFE at fuel = 0, then the EOF family (physics/eof.py) with
  per-particle nuisance parameters. Impact when pressure altitude reaches 0 (t_impact); the state is frozen after.
  tier 0: kinematic only (no fuel, no EOF).
Validity: bit flags per particle (FLAG_* below). `valid` is False if any flag in `invalid_mask` was raised
  before MEFE (EOF dives are expected to leave the normal envelope and are not flagged as invalid).
"""
from __future__ import annotations
import math
import numpy as np
import numba as nb

from ..api import TrajectoryParams, StateHistory, Leg, LATERAL_MODES, SPEED_MODES
from ..physics.geo import (R_E, G0, KT, FT, nb_gc_step, nb_bearing, nb_dist, nb_wrap180)
from ..physics.atmosphere import Atmosphere, nb_atmos, nb_isa_p, nb_isa_t, GAMMA, R_AIR, P0, T0_ISA
from ..physics.magvar import Declination, nb_decl
from ..physics.fuel import FuelModel, nb_envelope_margin
from ..physics.b777 import (Performance, nb_bilin, nb_interp1, nb_mach_from_cas, nb_cas_from_mach, MMO,
                            VMO_KCAS, ETA_OVERALL, LHV, FF_IDLE_ENGINE, BANK_MANUAL_MAX)
from ..physics import eof as eofmod

# ---------------------------------------------------------------- flags
FLAG_MMO = 1 << 0
FLAG_VMO = 1 << 1
FLAG_ALT = 1 << 2            # above max altitude for weight
FLAG_ENVELOPE = 1 << 3       # beyond FPPM cruise grids (E09 envelope margin < -0.02)
FLAG_MINSPEED = 1 << 4       # below holding Mach - 0.05 (approximate minimum speed)
FLAG_CLIMB = 1 << 5          # commanded climb rate above approximate capability (climb was limited)
FLAG_BANK = 1 << 6           # bank above 35 deg before MEFE
FLAG_ATM_OUTSIDE = 1 << 7    # left the ERA5 cube (ISA, zero wind used)
FLAG_NO_FUEL_MODEL = 1 << 8  # tier 0
FLAG_IMPACT = 1 << 9         # reached sea level (info)
FLAG_MEFE = 1 << 10          # fuel exhausted inside the window (info)
FLAG_BAD_INPUT = 1 << 11     # invalid leg program (e.g. unknown mode index)
FLAG_ALT_NEG = 1 << 12       # commanded altitude below 0 before MEFE
FLAG_NAMES = {FLAG_MMO: 'Mach>MMO', FLAG_VMO: 'CAS>VMO', FLAG_ALT: 'above max altitude for weight',
              FLAG_ENVELOPE: 'outside FPPM cruise envelope', FLAG_MINSPEED: 'below approx. minimum speed',
              FLAG_CLIMB: 'climb rate limited', FLAG_BANK: 'bank>35deg', FLAG_ATM_OUTSIDE: 'outside ERA5 cube',
              FLAG_NO_FUEL_MODEL: 'tier0 (no fuel)', FLAG_IMPACT: 'impact', FLAG_MEFE: 'MEFE',
              FLAG_BAD_INPUT: 'bad leg program', FLAG_ALT_NEG: 'altitude below 0 before MEFE'}
DEFAULT_INVALID_MASK = FLAG_MMO | FLAG_VMO | FLAG_ALT | FLAG_BANK | FLAG_BAD_INPUT | FLAG_ALT_NEG

# default waypoint table (lat, lon). Only waypoints with a documented position:
#   MEKAR 6.503889N 96.491111E (OpenNav via github huming0618/mh370-data; secondary)
#   IGARI 06 56 N 103 35 E (Factual Information 2015 s.1.1)
WAYPOINTS = {'MEKAR': (6.503889, 96.491111), 'IGARI': (6.0 + 56 / 60, 103.0 + 35 / 60)}
WAYPOINT_NAMES = list(WAYPOINTS)
DEFAULT_WPT_ARRAY = np.array([WAYPOINTS[k] for k in WAYPOINT_NAMES], float)

LEGF = ('lat_param', 'speed_param', 'alt_target', 'vs', 't_end', 'bank', 'offset')
LEGI = ('lateral', 'speed_mode', 'turn_dir')
NUIS_F = ('pda', 'kT', 'wind_bias_u', 'wind_bias_v', 'eof_imbalance', 'oei_ff_factor', 'oei_fl', 'oei_vs',
          'eof_t_wl', 'eof_roll_dir', 'eof_roll_rate', 'eof_bank_max', 'eof_vs_max', 'eof_vs_tau', 'eof_ld',
          'eof_glide_kcas', 'eof_glide_dpsi', 'eof_family')
NUIS_DEFAULT = dict(pda=0.015, kT=0.03, wind_bias_u=0.0, wind_bias_v=0.0)
HOLD_LEG_S = 90.0
INTERCEPT_DEG = 45.0
INTERCEPT_FULL_M = 2.0 * 1852.0


# ======================================================================= kernel helpers
@nb.njit(cache=True, fastmath=True, inline='always')
def _xte_atd(lat, lon, alat, alon, blat, blon):
    """Cross-track (m, + right of A->B) and along-track (m from A) distance on the sphere."""
    d13 = nb_dist(alat, alon, lat, lon) / R_E
    t13 = math.radians(nb_bearing(alat, alon, lat, lon))
    t12 = math.radians(nb_bearing(alat, alon, blat, blon))
    s = math.sin(d13) * math.sin(t13 - t12)
    if s > 1.0: s = 1.0
    if s < -1.0: s = -1.0
    xt = math.asin(s)
    c = math.cos(d13) / max(math.cos(xt), 1e-12)
    if c > 1.0: c = 1.0
    if c < -1.0: c = -1.0
    at = math.acos(c)
    if math.cos(t13 - t12) < 0.0:
        at = -at
    return xt * R_E, at * R_E


@nb.njit(cache=True, fastmath=True, inline='always')
def _wca_heading(trk, tas, u, v):
    """Heading that makes good true track `trk` with air speed tas and wind (u east, v north). Returns (hdg, gs)."""
    tr = math.radians(trk)
    cross = -u * math.cos(tr) + v * math.sin(tr)
    r = cross / max(tas, 1.0)
    if r > 1.0: r = 1.0
    if r < -1.0: r = -1.0
    wca = math.asin(r)
    gs = tas * math.cos(wca) + u * math.sin(tr) + v * math.cos(tr)
    return trk + math.degrees(wca), gs


@nb.njit(cache=True, fastmath=True, inline='always')
def _ff_total(coef, cfl, powers, x, W, alt, p, Ti, mach, T_amb, pda, kT):
    """Total two-engine fuel flow (kg/h), E09 model with ISA deviation from the ambient temperature.
    p, Ti: ISA pressure and temperature at pressure altitude alt (passed in to avoid recomputation)."""
    delta = p / P0; theta = Ti / T0_ISA; fl = alt / 30.48
    u = (math.log(W / 1000.0 / delta) - 6.5) / 0.4
    vv = (mach - 0.7) / 0.1
    up0 = 1.0; up1 = u; up2 = u * u; up3 = up2 * u
    vp0 = 1.0; vp1 = vv; vp2 = vv * vv; vp3 = vp2 * vv; vp4 = vp3 * vv
    s = cfl * (fl - 350.0) / 100.0
    for k in range(coef.shape[0]):
        a = powers[k, 0]; b = powers[k, 1]
        ua = up0 if a == 0 else (up1 if a == 1 else (up2 if a == 2 else up3))
        vb = vp0 if b == 0 else (vp1 if b == 1 else (vp2 if b == 2 else (vp3 if b == 3 else vp4)))
        s += coef[k] * ua * vb
    ffe = delta * math.exp(s + x * math.log(theta))
    disa = T_amb - Ti
    return 2.0 * ffe * (1.0 + kT * disa / 10.0) * (1.0 + pda)


# ======================================================================= atmosphere helpers (lean)
@nb.njit(cache=True, fastmath=True, inline='always')
def _level(lnp_lev, p):
    """Vertical interpolation index/weight in ln(p); third value True if clamped."""
    lnp = math.log(p); nl = lnp_lev.shape[0]
    if lnp <= lnp_lev[0]:
        return 0, 0.0, lnp < lnp_lev[0]
    if lnp >= lnp_lev[nl - 1]:
        return nl - 2, 1.0, lnp > lnp_lev[nl - 1]
    il = 0
    while lnp_lev[il + 1] < lnp:
        il += 1
    return il, (lnp - lnp_lev[il]) / (lnp_lev[il + 1] - lnp_lev[il]), False


@nb.njit(cache=True, fastmath=True, inline='always')
def _uvT(data, t0, dt, nt, lat0, dlat, nlat, lon0, dlon, nlon, il, wl, t, lat, lon):
    """Quadrilinear u, v, T with a precomputed level index/weight. Returns (u, v, T, outside)."""
    ft = (t - t0) / dt; fy = (lat - lat0) / dlat; fx = (lon - lon0) / dlon
    if ft < 0.0 or fy < 0.0 or fx < 0.0 or ft > nt - 1 or fy > nlat - 1 or fx > nlon - 1:
        return 0.0, 0.0, 0.0, True
    it = min(int(ft), nt - 2); iy = min(int(fy), nlat - 2); ix = min(int(fx), nlon - 2)
    wt = ft - it; wy = fy - iy; wx = fx - ix
    u = 0.0; v = 0.0; T = 0.0
    for a in range(2):
        wa = wt if a == 1 else 1.0 - wt
        for b in range(2):
            wab = wa * (wl if b == 1 else 1.0 - wl)
            for c in range(2):
                wabc = wab * (wy if c == 1 else 1.0 - wy)
                w0 = wabc * (1.0 - wx); w1 = wabc * wx
                u += w0 * data[it + a, il + b, iy + c, ix, 0] + w1 * data[it + a, il + b, iy + c, ix + 1, 0]
                v += w0 * data[it + a, il + b, iy + c, ix, 1] + w1 * data[it + a, il + b, iy + c, ix + 1, 1]
                T += w0 * data[it + a, il + b, iy + c, ix, 2] + w1 * data[it + a, il + b, iy + c, ix + 1, 2]
    return u, v, T, False


@nb.njit(cache=True, fastmath=True, inline='always')
def _unit_bearing(slat, clat, lon, slat2, clat2, lon2):
    """Unit vector (east, north) of the initial great-circle bearing from point 1 to point 2."""
    dl = math.radians(lon2 - lon)
    y = math.sin(dl) * clat2
    x = clat * slat2 - slat * clat2 * math.cos(dl)
    nrm = math.sqrt(x * x + y * y)
    if nrm < 1e-15:
        return 0.0, 1.0
    return y / nrm, x / nrm


@nb.njit(cache=True, fastmath=True, inline='always')
def _cs_small(a):
    """cos(a), sin(a) by Taylor series for |a| <= 0.5 rad (error < 2e-8), libm otherwise."""
    if a > 0.5 or a < -0.5:
        return math.cos(a), math.sin(a)
    a2 = a * a
    c = 1.0 - a2 * (0.5 - a2 * (1.0 / 24.0 - a2 * (1.0 / 720.0 - a2 / 40320.0)))
    s = a * (1.0 - a2 * (1.0 / 6.0 - a2 * (1.0 / 120.0 - a2 / 5040.0)))
    return c, s


@nb.njit(cache=True, fastmath=True, inline='always')
def _rot(x, y, ang_rad):
    """Rotate the heading unit vector (east, north) clockwise (right turn) by ang_rad."""
    c, s = _cs_small(ang_rad)
    return x * c + y * s, y * c - x * s


@nb.njit(cache=True, fastmath=True, inline='always')
def _wca_vec(dx, dy, tas, u, v):
    """Air-heading unit vector that makes good the track unit vector d in wind (u, v)."""
    an = -(u * dy - v * dx)               # air component to the right of d
    if an > tas: an = tas
    if an < -tas: an = -tas
    ad = math.sqrt(tas * tas - an * an)
    it = 1.0 / max(tas, 1e-6)
    return (ad * dx + an * dy) * it, (ad * dy - an * dx) * it


# ======================================================================= main kernel
@nb.njit(cache=True, fastmath=True, parallel=True)
def _kernel(t0a, lat0a, lon0a, alt0a, trk0a, mass0a, fuel0a, legF, legI, nuis, wpts, tgrid, dt, tier, mach_rate,
            invalid_mask, ff_every, atm_every,
            adata, at0, adt, ant, alnp, alat0, adlat, anlat, alon0, adlon, anlon,
            dgrid, dlat0, ddlat, dnlat, dlon0, ddlon, dnlon,
            fcoef, fcfl, fpow, fx, env_m, env_w0,
            lrc_w, lrc_fl, lrc_m, hold_w, hold_fl, hold_m, ceil_w, ceil_fl,
            o_lat, o_lon, o_alt, o_tas, o_gs, o_hdg, o_trk, o_vs, o_bank, o_mass, o_fuel, o_eng, o_leg,
            o_flags, o_texh, o_timp, o_tfo1, o_valid, o_nsteps):
    N = lat0a.shape[0]; L = legF.shape[0]; T = tgrid.shape[0]
    DEG = 57.29577951308232; RAD = 0.017453292519943295
    for i in nb.prange(N):
        # ---------------- per-particle nuisance
        pda = nuis[0, i]; kT = nuis[1, i]; wbu = nuis[2, i]; wbv = nuis[3, i]
        imbal = nuis[4, i] if tier >= 2 else 0.0
        oei_ff = nuis[5, i]; oei_alt = nuis[6, i] * 30.48; oei_vs = nuis[7, i]
        e_twl = nuis[8, i]; e_dir = nuis[9, i]; e_rr = nuis[10, i]; e_bmax = nuis[11, i]
        e_vsmax = nuis[12, i]; e_vstau = nuis[13, i]; e_ld = nuis[14, i]; e_kcas = nuis[15, i]
        e_dpsi = nuis[16, i]; e_fam = int(nuis[17, i] + 0.5)
        # ---------------- initial state
        t = t0a[i]; lat = lat0a[i]; lon = lon0a[i]; alt = alt0a[i]
        fuel = fuel0a[i]; zfw = mass0a[i] - fuel0a[i]
        engines = 2; flags = 0
        if tier == 0:
            flags |= FLAG_NO_FUEL_MODEL
        texh = np.nan; timp = np.nan; tfo1 = np.nan
        impacted = False
        k = 0
        while k < L - 1 and not (legF[k, i, 4] > t):
            k += 1
        # ISA / level cache
        c_alt = alt; c_p = nb_isa_p(alt); c_Ti = nb_isa_t(alt)
        c_il, c_wl, vcl = _level(alnp, c_p)
        u, v, Tamb, outside = _uvT(adata, at0, adt, ant, alat0, adlat, anlat, alon0, adlon, anlon, c_il, c_wl,
                                   t, lat, lon)
        if outside:
            Tamb = c_Ti; flags |= FLAG_ATM_OUTSIDE
        ua = u; va = v; Ta = Tamb; atm_age = 1 << 30
        u += wbu; v += wbv
        sm = legI[k, i, 1]; spv = legF[k, i, 1]
        if sm == 0:
            mach = spv
        elif sm == 1:
            mach = nb_mach_from_cas(spv, c_p)
        else:
            mach = spv * nb_bilin(lrc_w, lrc_fl, lrc_m, zfw + fuel, alt / 30.48)
        tas = mach * math.sqrt(GAMMA * R_AIR * Tamb)
        tr0 = trk0a[i] * RAD
        hx, hy = _wca_vec(math.sin(tr0), math.cos(tr0), tas, u, v)
        ve = tas * hx + u; vn = tas * hy + v
        vs_out = 0.0; bank_out = 0.0
        ff = 0.0; ff_age = 1 << 30; mcmd_age = 1 << 30; mcmd = mach; roc = 0.0
        # leg state
        cur_leg = -1; lm = 0
        dx = 0.0; dy = 1.0                       # target track/heading unit vector (constant-direction modes)
        d_age = 1 << 30
        a_lat = 0.0; a_lon = 0.0; b_lat = 0.0; b_lon = 0.0
        sb = 0.0; cb = 1.0                       # sin/cos lat of the LNAV/WPT target point
        n1 = 0.0; n2 = 0.0; n3 = 0.0             # LNAV great-circle unit normal
        turn_force = 0; wpt_done = False
        hold_phase = 0; hold_t = 0.0
        hmx = 0.0; hmy = 1.0                     # heading at MEFE
        nstep = 0; chk_leg = -1
        tanb_leg = 0.0; tanb_bank = -1.0
        slat_c = math.sin(lat * RAD); clat_c = math.cos(lat * RAD)
        # ---------------- grid entries before t0 are NaN
        g = 0
        while g < T and tgrid[g] < t - 1e-9:
            o_lat[g, i] = np.nan; o_lon[g, i] = np.nan; o_alt[g, i] = np.nan; o_tas[g, i] = np.nan
            o_gs[g, i] = np.nan; o_hdg[g, i] = np.nan; o_trk[g, i] = np.nan; o_vs[g, i] = np.nan
            o_bank[g, i] = np.nan; o_mass[g, i] = np.nan; o_fuel[g, i] = np.nan; o_eng[g, i] = 0
            o_leg[g, i] = -1
            g += 1
        while g < T:
            if nstep > 5000000:
                flags |= FLAG_BAD_INPUT
                break
            # ---- leg transitions (steps are truncated at t_end, so this is exact)
            while k < L - 1 and t >= legF[k, i, 4] - 1e-9:
                k += 1
            if k != cur_leg:
                cur_leg = k
                lm = legI[k, i, 0]
                turn_force = legI[k, i, 2]
                wpt_done = False; d_age = 1 << 30; mcmd_age = 1 << 30; ff_age = 1 << 30
                if lm == 1 or lm == 3:
                    a = legF[k, i, 0] * RAD
                    dx = math.sin(a); dy = math.cos(a)
                elif lm == 0:
                    a_lat = lat; a_lon = lon
                    b_lat, b_lon = nb_gc_step(lat, lon, legF[k, i, 0], 9.0e6)
                    sb = math.sin(b_lat * RAD); cb = math.cos(b_lat * RAD)
                    sa = math.sin(a_lat * RAD); ca = math.cos(a_lat * RAD)
                    ax_ = ca * math.cos(a_lon * RAD); ay_ = ca * math.sin(a_lon * RAD); az_ = sa
                    bx_ = cb * math.cos(b_lon * RAD); by_ = cb * math.sin(b_lon * RAD); bz_ = sb
                    n1 = ay_ * bz_ - az_ * by_; n2 = az_ * bx_ - ax_ * bz_; n3 = ax_ * by_ - ay_ * bx_
                    nn = math.sqrt(n1 * n1 + n2 * n2 + n3 * n3)
                    n1 /= nn; n2 /= nn; n3 /= nn
                elif lm == 5:
                    wi = int(legF[k, i, 0] + 0.5)
                    if wi < 0 or wi >= wpts.shape[0]:
                        flags |= FLAG_BAD_INPUT
                        wi = 0
                    b_lat = wpts[wi, 0]; b_lon = wpts[wi, 1]
                    sb = math.sin(b_lat * RAD); cb = math.cos(b_lat * RAD)
                elif lm == 6:
                    b_lat = lat; b_lon = lon
                    a_lat, a_lon = nb_gc_step(lat, lon, legF[k, i, 0] + 180.0, 100.0e3)
                    hold_phase = 1; hold_t = 0.0
                    turn_force = 1
                elif lm < 0 or lm > 6:
                    flags |= FLAG_BAD_INPUT
            # ---- output at grid time
            if abs(t - tgrid[g]) < 1e-6:
                o_lat[g, i] = lat; o_lon[g, i] = lon; o_alt[g, i] = alt; o_tas[g, i] = tas
                o_gs[g, i] = math.sqrt(ve * ve + vn * vn)
                o_hdg[g, i] = (math.atan2(hx, hy) * DEG) % 360.0
                o_trk[g, i] = (math.atan2(ve, vn) * DEG) % 360.0
                o_vs[g, i] = vs_out; o_bank[g, i] = bank_out
                o_mass[g, i] = zfw + fuel; o_fuel[g, i] = fuel; o_eng[g, i] = engines; o_leg[g, i] = k
                if impacted:
                    o_gs[g, i] = 0.0; o_tas[g, i] = 0.0; o_vs[g, i] = 0.0
                g += 1
                if g >= T:
                    break
            if impacted:
                t = tgrid[g]
                continue
            # ---- step size (truncate at grid time, leg end, fuel events)
            h = dt
            if lm == 6 and h > 2.0:
                h = 2.0
            if tgrid[g] - t < h:
                h = tgrid[g] - t
            te = legF[k, i, 4]
            if k < L - 1 and te > t and te - t < h:
                h = te - t
            if tier >= 1 and engines > 0 and ff > 0.0:
                thr = imbal if engines == 2 else 0.0
                if fuel > thr:
                    th = (fuel - thr) / ff * 3600.0
                    if th < h:
                        h = max(th, 1e-3)
            if h < 1e-6:
                h = 1e-6
            nstep += 1
            post = engines == 0 and tier >= 1
            # ---- predictor: midpoint position from the previous velocity, then ONE atmosphere sample
            mlat = lat + 0.5 * h * vn / R_E * DEG
            mlon = lon + 0.5 * h * ve / (R_E * clat_c) * DEG
            malt = alt + 0.5 * h * vs_out
            if abs(malt - c_alt) > 0.5:
                c_alt = malt; c_p = nb_isa_p(max(malt, -500.0)); c_Ti = nb_isa_t(max(malt, -500.0))
                c_il, c_wl, vcl = _level(alnp, c_p)
                mcmd_age = 1 << 30
                atm_age = 1 << 30
            if atm_age >= atm_every:
                ua, va, Ta, outside = _uvT(adata, at0, adt, ant, alat0, adlat, anlat, alon0, adlon, anlon, c_il,
                                           c_wl, t + 0.5 * h, mlat, mlon)
                if outside:
                    Ta = c_Ti; flags |= FLAG_ATM_OUTSIDE
                atm_age = 0
            atm_age += 1
            u = ua + wbu; v = va + wbv; Tamb = Ta
            a_snd = math.sqrt(GAMMA * R_AIR * Tamb)
            W = zfw + fuel
            tau = t + 0.5 * h - texh
            # ---- speed
            if post:
                if e_fam == 1:
                    if mcmd_age > 6:
                        mcmd = nb_mach_from_cas(e_kcas * KT, c_p); mcmd_age = 0
                    lim = 10.0 * mach_rate * h
                else:
                    mcmd = mach; lim = 0.0
            else:
                lim = mach_rate * h
                if engines == 1:
                    if mcmd_age > 6:
                        mcmd = nb_bilin(hold_w, hold_fl, hold_m, W, malt / 30.48); mcmd_age = 0
                else:
                    sm = legI[k, i, 1]
                    if sm == 0:
                        mcmd = legF[k, i, 1]
                    elif mcmd_age > 6:
                        if sm == 1:
                            mcmd = nb_mach_from_cas(legF[k, i, 1], c_p)
                        else:
                            mcmd = legF[k, i, 1] * nb_bilin(lrc_w, lrc_fl, lrc_m, W, malt / 30.48)
                        mcmd_age = 0
            mcmd_age += 1
            dm = mcmd - mach
            if dm > lim: dm = lim
            if dm < -lim: dm = -lim
            mach_n = mach + dm
            tas = (mach + 0.5 * dm) * a_snd
            # ---- vertical
            if post:
                if e_fam == 1:
                    svs = -tas / e_ld
                else:
                    if tau < e_twl:
                        svs = -tas / 17.0
                    else:
                        ramp = (tau - e_twl) / max(e_vstau, 1.0)
                        if ramp > 1.0: ramp = 1.0
                        svs = -(tas / 17.0) * (1.0 - ramp) - e_vsmax * ramp
                        tas = tas * (1.0 + 0.25 * ramp)
            else:
                tgt = legF[k, i, 2]; vsl = abs(legF[k, i, 3])
                if engines == 1:
                    if tgt > oei_alt: tgt = oei_alt
                    vsl = oei_vs
                dz = tgt - alt
                if dz > 0.0:
                    if nstep % 6 == 1 or roc <= 0.0:
                        roc = (300.0 + 25.0 * (nb_interp1(ceil_w, ceil_fl, W) - alt / 30.48)) * FT / 60.0
                        if roc > 3000.0 * FT / 60.0: roc = 3000.0 * FT / 60.0
                        if roc < 0.01: roc = 0.01
                    if vsl > roc * 1.2 + 0.5:
                        flags |= FLAG_CLIMB
                    if vsl > roc: vsl = roc
                    svs = min(vsl, dz / h)
                elif dz < 0.0:
                    svs = max(-vsl, dz / h)
                else:
                    svs = 0.0
            # ---- lateral: command heading unit vector (cx, cy) and turn
            straight = False
            if post and e_fam == 0:
                if tau < e_twl:
                    sbank = 0.0
                else:
                    sbank = e_rr * (tau - e_twl)
                    if sbank > e_bmax: sbank = e_bmax
                alpha = G0 * math.tan(sbank * RAD) / max(tas, 30.0) * h * e_dir
                nhx, nhy = _rot(hx, hy, alpha)
                bank_out = e_dir * sbank
            else:
                if post:          # controlled glide: wings level on (heading at MEFE + dpsi), 25 deg turns
                    cx, cy = _rot(hmx, hmy, e_dpsi * RAD)
                    sbank = 25.0
                else:
                    sbank = legF[k, i, 5]
                    if lm == 1 or lm == 3:
                        pass
                    elif lm == 2 or lm == 4:
                        if d_age > 6:
                            a = (legF[k, i, 0] + nb_decl(dgrid, dlat0, ddlat, dnlat, dlon0, ddlon, dnlon, mlat, mlon)) * RAD
                            dx = math.sin(a); dy = math.cos(a); d_age = 0
                    elif lm == 0:
                        sl = math.sin(mlat * RAD); cl = math.cos(mlat * RAD)
                        px = cl * math.cos(mlon * RAD); py = cl * math.sin(mlon * RAD)
                        sx = n1 * px + n2 * py + n3 * sl
                        xte = -R_E * math.asin(max(-1.0, min(1.0, sx)))       # + right of A->B
                        e = (xte - legF[k, i, 6]) / INTERCEPT_FULL_M
                        if d_age > 2 or abs(e) < 1.5:
                            bx, by = _unit_bearing(sl, cl, mlon, sb, cb, b_lon)
                            if e > 1.0: e = 1.0
                            if e < -1.0: e = -1.0
                            if e != 0.0:
                                dx, dy = _rot(bx, by, -INTERCEPT_DEG * e * RAD)
                            else:
                                dx = bx; dy = by
                            d_age = 0
                    elif lm == 5:
                        if not wpt_done:
                            sl = math.sin(mlat * RAD); cl = math.cos(mlat * RAD)
                            dist = nb_dist(mlat, mlon, b_lat, b_lon)
                            if d_age > 2 or dist < 20000.0:
                                dx, dy = _unit_bearing(sl, cl, mlon, sb, cb, b_lon); d_age = 0
                            if dist < max(tas * h, 500.0):
                                wpt_done = True
                    else:     # HOLD
                        inb = legF[k, i, 0]
                        if hold_phase == 0:
                            xt, at_ = _xte_atd(mlat, mlon, a_lat, a_lon, b_lat, b_lon)
                            e = xt / INTERCEPT_FULL_M
                            if e > 1.0: e = 1.0
                            if e < -1.0: e = -1.0
                            a = (inb - INTERCEPT_DEG * e) * RAD
                        elif hold_phase == 1 or hold_phase == 2:
                            a = (inb + 180.0) * RAD
                        else:
                            a = inb * RAD
                        dx = math.sin(a); dy = math.cos(a)
                    d_age += 1
                    if lm == 3 or lm == 4:
                        cx = dx; cy = dy
                    else:
                        cx, cy = _wca_vec(dx, dy, tas, u, v)
                # turn toward (cx, cy) at the bank-limited rate
                if sbank != tanb_bank:
                    tanb_bank = sbank; tanb_leg = math.tan(sbank * RAD)
                alpha = G0 * tanb_leg / max(tas, 30.0) * h
                dot = hx * cx + hy * cy
                sc = hy * cx - hx * cy          # sin of the angle from h to c (+ = c to the right)
                a2 = alpha * alpha
                if dot > 1.0 - 1e-12 and (turn_force == 0 or post):
                    nhx = cx; nhy = cy; bank_out = 0.0; straight = True
                elif dot >= 1.0 - a2 * (0.5 - a2 / 24.0) and (turn_force == 0 or turn_force * sc >= -1e-9 or post):
                    nhx = cx; nhy = cy
                    bank_out = sbank * sc / max(alpha * (1.0 - a2 / 6.0), 1e-9) if alpha > 1e-9 else 0.0
                    turn_force = 0
                else:
                    if turn_force != 0 and not post:
                        sdir = turn_force
                    elif sc > 0.0 or (sc == 0.0 and dot < 0.0):
                        sdir = 1
                    else:
                        sdir = -1
                    nhx, nhy = _rot(hx, hy, sdir * alpha)
                    bank_out = sdir * sbank
            # midpoint heading (chord bisector)
            if straight:
                mx = nhx; my = nhy
            else:
                mx = hx + nhx; my = hy + nhy
                mn = math.sqrt(mx * mx + my * my)
                if mn > 1e-9:
                    mn = 1.0 / mn; mx *= mn; my *= mn
                else:
                    mx = nhx; my = nhy
            vh = tas
            if svs != 0.0:
                vh = math.sqrt(max(tas * tas - svs * svs, 0.0))
            ve = vh * mx + u; vn = vh * my + v
            # ---- fuel (evaluated every ff_every steps, and immediately after any state change)
            if tier >= 1 and engines > 0:
                if ff_age >= ff_every:
                    ff = _ff_total(fcoef, fcfl, fpow, fx, W, malt, c_p, c_Ti, mach_n, Tamb, pda, kT)
                    ffmin = 2.0 * FF_IDLE_ENGINE * (1.0 + pda) * math.sqrt(c_p / P0)
                    ff += W * G0 * svs / (ETA_OVERALL * LHV) * 3600.0
                    if ff < ffmin: ff = ffmin
                    if engines == 1:
                        ff *= oei_ff
                    ff_age = 0
                ff_age += 1
            # ---- commit the step
            t = t + h
            lat = lat + h * vn / R_E * DEG
            # cos(lat_mid) from the cached sin/cos of lat (small-angle rotation; no libm call)
            dl_m = 0.5 * h * vn / R_E
            cdm, sdm = _cs_small(dl_m)
            cmid = clat_c * cdm - slat_c * sdm
            lon = lon + h * ve / (R_E * cmid) * DEG
            cdf, sdf = _cs_small(2.0 * dl_m)
            slat_n = slat_c * cdf + clat_c * sdf; clat_n = clat_c * cdf - slat_c * sdf
            if nstep % 64 == 0:
                rn = 1.0 / math.sqrt(slat_n * slat_n + clat_n * clat_n)
                slat_n *= rn; clat_n *= rn
            slat_c = slat_n; clat_c = clat_n
            if lon > 180.0: lon -= 360.0
            if lon < -180.0: lon += 360.0
            if svs != 0.0:
                ff_age = ff_every        # altitude change: refresh fuel flow next step
            alt = alt + h * svs
            if straight:
                hx = nhx; hy = nhy
            else:
                nh = 1.0 / math.sqrt(nhx * nhx + nhy * nhy)
                hx = nhx * nh; hy = nhy * nh
            mach = mach_n
            vs_out = svs
            if tier >= 1 and engines > 0:
                fuel = fuel - ff * h / 3600.0
                if engines == 2 and imbal > 0.0 and fuel <= imbal + 1e-6:
                    engines = 1; tfo1 = t; ff_age = ff_every; mcmd_age = 1 << 30
                if fuel <= 1e-6:
                    fuel = 0.0; engines = 0; texh = t; flags |= FLAG_MEFE
                    hmx = hx; hmy = hy; ff = 0.0
            # ---- hold phase machine
            if lm == 6 and not post:
                inb = legF[k, i, 0]
                if hold_phase == 1:
                    if turn_force == 0:
                        hold_phase = 2; hold_t = 0.0
                elif hold_phase == 2:
                    hold_t += h
                    if hold_t >= HOLD_LEG_S:
                        hold_phase = 3; turn_force = 1
                elif hold_phase == 3:
                    if turn_force == 0:
                        hold_phase = 0
                else:
                    xt, at_ = _xte_atd(lat, lon, a_lat, a_lon, b_lat, b_lon)
                    if at_ >= 100.0e3:
                        hold_phase = 1; turn_force = 1
            # ---- limits (before MEFE), every 6th step and on every new leg
            if not post and (nstep % 18 == 0 or chk_leg != k):
                chk_leg = k
                pl = nb_isa_p(max(alt, 0.0))
                if alt < -1.0:
                    flags |= FLAG_ALT_NEG
                if mach > MMO + 0.005:
                    flags |= FLAG_MMO
                if nb_cas_from_mach(mach, pl) > (VMO_KCAS + 3.0) * KT:
                    flags |= FLAG_VMO
                if alt / 30.48 > nb_interp1(ceil_w, ceil_fl, zfw + fuel) + 5.0:
                    flags |= FLAG_ALT
                if abs(bank_out) > BANK_MANUAL_MAX + 0.5:
                    flags |= FLAG_BANK
                if tier >= 1 and alt > 6000.0:
                    if nb_envelope_margin(env_m, env_w0, zfw + fuel, pl / P0, mach) < -0.02:
                        flags |= FLAG_ENVELOPE
                    if mach < nb_bilin(hold_w, hold_fl, hold_m, zfw + fuel, alt / 30.48) - 0.05:
                        flags |= FLAG_MINSPEED
            # ---- impact
            if post and alt <= 0.0:
                frac = alt / svs if svs < 0.0 else 0.0
                timp = t - frac
                alt = 0.0; impacted = True; flags |= FLAG_IMPACT
                vs_out = 0.0
        o_flags[i] = flags; o_texh[i] = texh; o_timp[i] = timp; o_tfo1[i] = tfo1
        o_valid[i] = (flags & invalid_mask) == 0
        o_nsteps[i] = nstep


# ======================================================================= Python wrapper
def _as_index(x, names, n):
    if isinstance(x, str):
        return np.full(n, names.index(x), np.int64)
    a = np.asarray(x)
    if a.dtype.kind in 'US':
        return np.array([names.index(s) for s in np.broadcast_to(a, (n,))], np.int64)
    return np.ascontiguousarray(np.broadcast_to(a, (n,)).astype(np.int64))


def pack_legs(legs: list[Leg], n: int):
    """Leg list -> float array (L, N, len(LEGF)) and int array (L, N, len(LEGI))."""
    L = max(len(legs), 1)
    F = np.zeros((L, n, len(LEGF))); I = np.zeros((L, n, len(LEGI)), np.int64)
    F[:, :, 4] = -np.inf
    for k, lg in enumerate(legs):
        for j, name in enumerate(LEGF):
            F[k, :, j] = np.broadcast_to(np.asarray(getattr(lg, name, 0.0), float), (n,))
        I[k, :, 0] = _as_index(lg.lateral, LATERAL_MODES, n)
        I[k, :, 1] = _as_index(lg.speed_mode, SPEED_MODES, n)
        I[k, :, 2] = np.broadcast_to(np.asarray(lg.turn_dir, np.int64), (n,))
    return F, I


class LegPropagator:
    """api.Propagator implementation. Construct once (loads ERA5 cube, IGRF grid, fuel/perf tables)."""
    supports_backward = False      # ADR-13: direction=-1 raises NotImplementedError

    def __init__(self, atmosphere: Atmosphere | None = None, declination: Declination | None = None,
                 fuel_model: FuelModel | None = None, performance: Performance | None = None,
                 dt: float = 10.0, mach_rate: float = 0.0015, invalid_mask: int = DEFAULT_INVALID_MASK,
                 ff_every: int = 6, atm_every: int = 2, n_threads: int | None = None):
        self.atm = atmosphere or Atmosphere.load()
        self.decl = declination or Declination()
        self.fm = fuel_model or FuelModel()
        self.perf = performance or Performance()
        self.dt = float(dt); self.mach_rate = float(mach_rate); self.invalid_mask = int(invalid_mask)
        self.ff_every = int(ff_every); self.atm_every = max(1, int(atm_every))
        if n_threads:
            nb.set_num_threads(int(n_threads))
        self._fp = self.fm.nb_params(); self._pp = self.perf.nb_params()

    def propagate(self, params: TrajectoryParams, t_grid: np.ndarray, tier: int = 1) -> StateHistory:
        n = int(np.size(params.lat0))
        tg = np.ascontiguousarray(np.sort(np.asarray(t_grid, float)))
        b = lambda x: np.ascontiguousarray(np.broadcast_to(np.asarray(x, float), (n,)))
        if getattr(params, 'direction', 1) != 1:
            raise NotImplementedError('backward propagation (direction=-1) is not implemented in LegPropagator')
        F, I = pack_legs(params.legs, n)
        F, I = _compact_padded(F, I)
        nuis = np.empty((len(NUIS_F), n))
        for j, key in enumerate(NUIS_F):
            if key in params.nuisance:
                nuis[j] = np.broadcast_to(np.asarray(params.nuisance[key], float), (n,))
            elif key in NUIS_DEFAULT:
                nuis[j] = NUIS_DEFAULT[key]
            else:
                nuis[j] = float(eofmod.DEFAULTS[key])
        wp = np.ascontiguousarray(np.asarray(params.nuisance.get('waypoints', DEFAULT_WPT_ARRAY), float).reshape(-1, 2))
        T = tg.size
        out = {k: np.empty((T, n)) for k in ('lat', 'lon', 'alt', 'tas', 'gs', 'hdg', 'trk', 'vs', 'bank', 'mass', 'fuel')}
        eng = np.empty((T, n), np.int8); leg = np.empty((T, n), np.int16)
        flags = np.zeros(n, np.int64); texh = np.empty(n); timp = np.empty(n); tfo1 = np.empty(n)
        valid = np.empty(n, np.bool_); nsteps = np.zeros(n, np.int64)
        fp, pp = self._fp, self._pp
        _kernel(b(params.t0), b(params.lat0), b(params.lon0), b(params.alt0), b(params.trk0), b(params.mass0),
                b(params.fuel0), F, I, nuis, wp, tg, self.dt, int(tier), self.mach_rate, self.invalid_mask,
                self.ff_every, self.atm_every,
                *self.atm.params, *self.decl.params,
                fp[0], fp[1], fp[2], fp[3], fp[4], fp[5], *pp,
                out['lat'], out['lon'], out['alt'], out['tas'], out['gs'], out['hdg'], out['trk'], out['vs'],
                out['bank'], out['mass'], out['fuel'], eng, leg, flags, texh, timp, tfo1, valid, nsteps)
        self.last_nsteps = nsteps
        why = np.array([describe_flags(f & self.invalid_mask) for f in flags], dtype=object)
        return StateHistory(t=tg, engines=eng, leg_index=leg, valid=valid, why=why, t_exhaust=texh,
                            t_impact=timp, t_flameout1=tfo1, flags=flags, **out)


def _compact_padded(F, I):
    """Make padded legs (t_end = -inf) inert. Per particle the last real leg is extended to +inf (it keeps flying
    until fuel exhaustion / end of the grid) and later pads copy it, so the kernel never activates a pad. Pads in
    the middle of a program copy the previous leg with its end time and are skipped immediately."""
    L, n = F.shape[0], F.shape[1]
    real = ~np.isneginf(F[:, :, 4])
    last = np.where(real.any(0), L - 1 - np.argmax(real[::-1], 0), 0)
    for k in range(1, L):
        pad = ~real[k]
        if pad.any():
            F[k, pad, :] = F[k - 1, pad, :]
            I[k, pad, :] = I[k - 1, pad, :]
    idx = np.arange(n)
    F[last, idx, 4] = np.inf
    for k in range(L):
        after = k > last
        F[k, after, 4] = np.inf
    return np.ascontiguousarray(F), np.ascontiguousarray(I)


def describe_flags(f: int) -> str:
    return ';'.join(name for bit, name in FLAG_NAMES.items() if f & bit)
