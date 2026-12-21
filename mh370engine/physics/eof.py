"""End-of-flight (EOF) model family: engine flameout order, single-engine drift-down, and the descent after
main-engine fuel exhaustion (MEFE). Parameter definitions, defaults and priors; the dynamics are integrated in
mh370engine/traj/propagator.py (so EOF trajectories obey the same wind/turn kinematics as the cruise).

Sources (all in data/raw/docs, text extracted with pdftotext):
  [SIR18]  Malaysian SIR 2018 s.1.6 (Boeing/MAS simulator sessions, no intervention): 'the aircraft would roll
           gently to the left due to residual rudder deflection commanded by the TAC, end of flight within a
           100 NM^2 box that extended 10 NM beyond fuel exhaustion and 10 NM to the left'. Max range after dual
           flameout with manual wings-level control: ~120 NM beyond the dual-flameout location.
           SIR18 s.2 (APU): APU auto-starts after both transfer buses lose power, ~1 min to power the buses, the
           SDU then needs ~1 min to log on; APU can run ~14 min on the ~30 lb below the engine inlets.
  [ATSB15] ATSB 'MH370 - Definition of Underwater Search Areas' (Jul 2015 update): one engine flames out
           'followed, within minutes, by the other'; APU ~1 min + SDU ~2 min 40 s to the 00:19:29 log-on, so the
           autopilot would have been disengaged ~3 min 40 s at log-on; max unpowered glide 120 NM from FL350,
           90 NM from the OEI altitude FL290; uncontrolled -> spiral; BEA review: upset impacts within 20 NM
           (mostly 10 NM) of the start of the emergency.
  [ATSB16] ATSB 'Search and debris examination update' (2 Nov 2016): Boeing engineering-simulator runs aligned
           to 2 min after loss of engine power; aircraft could travel ~21 NM rearwards; runs whose descent rates
           matched the 00:19 BFOs impacted within 15 NM of the arc; some remained airborne ~20 min after the
           second flameout; clockwise and anticlockwise descents; phugoids; some outside the certified envelope.
  [ATSB17] ATSB 'The Operational Search for MH370' (2017) p.99: glide ratio ~17:1 (2.8 NM per 1000 ft);
           >100 NM from 40,000 ft at 2,500-3,000 ft/min.
  [HOL17]  Holland (2017, arXiv:1702.02432): descent 2,900-14,800 ft/min at 00:19:29 and 13,800-25,300 ft/min at
           00:19:37 depending on hypothesis; downward acceleration ~0.68 g.

Model family (per particle; `params.nuisance[...]`, arrays of shape (N,) or scalars):
  eof_imbalance  [kg]  fuel left in the fuller tank when the first engine flames out (Tier 2). Prior U(0, 500 kg):
                       ASSUMPTION calibrated only to 'within minutes' [ATSB15] (0-~8 min single-engine time).
  oei_ff_factor  [-]   single-engine total fuel flow / two-engine fuel flow at the same state. Default 1.0,
                       prior U(0.9, 1.1): ASSUMPTION (same total thrust, similar SFC at MCT).
  oei_fl         [FL]  single-engine drift-down level, default 290 [ATSB15 Table 1 'OEI altitude of FL290'].
  oei_vs         [m/s] drift-down rate magnitude, default 1.5 (300 ft/min): ASSUMPTION.
  eof_family     {0,1} 0 = uncontrolled (no inputs; spiral), 1 = controlled glide (pilot, wings level).
  eof_t_wl       [s]   uncontrolled: time after MEFE before the roll-off starts. Default 40, prior U(10, 90).
                       With roll_rate (default 0.8, prior U(0.5, 1.5)) it sets the distance from the MEFE point to
                       the impact: measured with the propagator (FL360, Mach 0.77, preset-B winds) the defaults give
                       10.7 NM (19.8 km) in 169 s, and the prior gives 3.7 / 12.0 / 19.7 NM (2.5 / 50 / 97.5 %),
                       136-235 s. Targets: [SIR18] end of flight within 10 NM beyond fuel exhaustion; [ATSB15] BEA
                       upset cases all within 20 NM, most within 10 NM. (Until 2026-12-21 the defaults were 60 s /
                       0.5 deg/s, giving 19.9 NM, and the prior U(20, 180) / U(0.2, 1.0) gave a median of 22.8 NM with
                       61 % beyond 20 NM, outside the envelope this comment claimed; found by E21.)
  eof_roll_dir   {-1,+1} roll direction; prior P(left) = 0.7 (Boeing/MAS left roll [SIR18]; both seen [ATSB16]).
  eof_roll_rate  [deg/s] bank build-up rate after t_wl, default 0.8, prior U(0.5, 1.5) (gentle roll [SIR18]: 35 deg
                       in 23-70 s).
  eof_bank_max   [deg] prior U(35, 70).
  eof_vs_max     [m/s] terminal descent-rate magnitude, prior U(15,000, 25,000) ft/min [HOL17, ATSB16].
  eof_vs_tau     [s]   time from roll-off start to vs_max (linear ramp), prior U(30, 120): reproduces the
                       ~0.3-0.7 g downward acceleration inferred by [HOL17] only as an order of magnitude.
  eof_ld         [-]   controlled glide ratio, prior N(17, 1) truncated to [15, 19] [ATSB17].
  eof_glide_kcas [kt]  controlled glide CAS, prior U(220, 270): ASSUMPTION; with L/D 17 it gives the
                       2,500-3,000 ft/min average quoted in [ATSB17] at high altitude.
  eof_glide_dpsi [deg] heading change at MEFE for the controlled glide, default 0, prior N(0, 30).
  logon_delay    [s]   (used by the fuel/log-on observation, not by the propagator) t_logon - t_MEFE:
                       [SIR18] ~120 s, [ATSB15] ~220 s -> default prior U(100, 240) s.

What the model does NOT do: phugoid oscillations, structural failure, APU-powered control, engine relight, flaps.
The uncontrolled-family priors are tuned to reproduce the published *envelopes* (within 10-20 NM of the MEFE point),
not individual simulator traces (which are not public). Test: tests/core/test_eof.py checks the default point and the
prior envelope with the real propagator.
"""
from __future__ import annotations
import numpy as np

from .geo import FPM

DEFAULTS = dict(eof_imbalance=0.0, oei_ff_factor=1.0, oei_fl=290.0, oei_vs=1.5,
                eof_family=0, eof_t_wl=40.0, eof_roll_dir=-1.0, eof_roll_rate=0.8, eof_bank_max=50.0,
                eof_vs_max=20000 * FPM, eof_vs_tau=60.0, eof_ld=17.0, eof_glide_kcas=245.0, eof_glide_dpsi=0.0,
                logon_delay=120.0)

LOGON_DELAY_RANGE = (100.0, 240.0)     # s, [SIR18] ~2 min ... [ATSB15] 3 min 40 s
APU_ENDURANCE = 14 * 60.0              # s, [SIR18]


def sample_prior(n, rng=None, p_controlled=0.0, tier=2):
    """Draw EOF nuisance parameters. p_controlled: prior probability of the controlled-glide family."""
    rng = rng or np.random.default_rng()
    U = rng.uniform
    ld = np.clip(rng.normal(17.0, 1.0, n), 15.0, 19.0)
    out = dict(
        eof_imbalance=U(0.0, 500.0, n) if tier >= 2 else np.zeros(n),
        oei_ff_factor=U(0.9, 1.1, n),
        oei_fl=np.full(n, 290.0), oei_vs=np.full(n, 1.5),
        eof_family=(rng.random(n) < p_controlled).astype(np.int64),
        eof_t_wl=U(10.0, 90.0, n),
        eof_roll_dir=np.where(rng.random(n) < 0.7, -1.0, 1.0),
        eof_roll_rate=U(0.5, 1.5, n), eof_bank_max=U(35.0, 70.0, n),
        eof_vs_max=U(15000.0, 25000.0, n) * FPM, eof_vs_tau=U(30.0, 120.0, n),
        eof_ld=ld, eof_glide_kcas=U(220.0, 270.0, n), eof_glide_dpsi=rng.normal(0.0, 30.0, n),
        logon_delay=U(*LOGON_DELAY_RANGE, n))
    return out


def nuisance_array(nuis: dict, key: str, n: int, dtype=float):
    v = nuis.get(key, DEFAULTS[key])
    return np.ascontiguousarray(np.broadcast_to(np.asarray(v, dtype), (n,)).copy())
