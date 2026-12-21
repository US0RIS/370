"""Backward reconstruction and bidirectional meet-in-the-middle (MITM).

Backward mode: the same arc-bridging SMC on a ProgramSpace with direction = -1 (ADR-13): particles start at
time t0 = end of flight (e.g. the 00:19 7th-arc handshakes) with a broad end-region prior, and are propagated
backwards in time; stages are the observation times in decreasing order, so the first stage (tau = 0) is the 7th
arc itself, which concentrates the start states onto the arc ("candidate impact points"). This is valid Bayesian
inference under an *end-anchored* prior p_b(theta) (prior on the end state and the backward leg program). It is not
the same prior as the forward run's (start-anchored) prior, so backward posteriors and evidences are reported
separately and never mixed with forward ones without importance reweighting.

MITM at a junction time t_m (default: the VIIRS scan time): a forward SMC from the start to t_m and a backward SMC
from the end to t_m; pairs whose states at t_m agree (position, track, altitude within tolerances) are joined into
one forward leg program. Joining is a *proposal mechanism*: every joined program is re-evaluated forwards with the
full observation set and the real propagator, and only that forward log-likelihood is reported. The joined
candidates can seed parallel tempering, whose samples are then exact for the forward posterior.
"""
from __future__ import annotations
import numpy as np

from . import program as P
from .program import Program, ProgramSpace
from .problem import Problem
from .smc import ArcBridgingSMC, SMCConfig


def make_backward_problem(space_cfg: dict, t_end_abs: float, t_stop_abs: float, propagator, observations, models,
                          dt=60.0, tier=1, merge_window=180.0, fallback_propagator=None):
    """Backward Problem from t_end_abs (start of backward integration) down to t_stop_abs."""
    sp = ProgramSpace.from_config(space_cfg, t0=t_end_abs, t_end=t_stop_abs, direction=-1)
    prop = propagator
    used_fallback = False
    if not getattr(propagator, 'supports_backward', False):
        if fallback_propagator is None:
            from .kinematic import KinematicPropagator
            fallback_propagator = KinematicPropagator()
        prop = fallback_propagator; used_fallback = True
    pb = Problem(sp, prop, observations, models, dt=dt, tier=tier if not used_fallback else 0, merge_window=merge_window)
    pb.used_fallback = used_fallback
    return pb


def leg_table(space: ProgramSpace, p: Program, i: int) -> list[dict]:
    """Cumulative leg parameters (L_0, L_1, ...) for particle i, with the event (time, type) that starts each."""
    cur = {k: p.leg0[k][i] for k in p.leg0}
    out = [dict(cur, t_start=space.t0, ev_type=None)]
    for j in range(p.E):
        if not np.isfinite(p.ev_tau[i, j]): break
        ty = int(p.ev_type[i, j]); v, a, md = p.ev_val[i, j], p.ev_aux[i, j], p.ev_mode[i, j]
        if ty in (P.COURSE, P.MODE): cur['lat_param'] = v; cur['bank'] = a
        if ty == P.MODE: cur['lat_mode'] = md
        if ty == P.SPEED: cur['spd_mode'] = md; cur['spd_param'] = v
        if ty == P.ALT: cur['alt_tgt'] = v; cur['vs'] = a
        out.append(dict(cur, t_start=float(space.t_of(p.ev_tau[i, j])), ev_type=ty))
    return out


def join_programs(fsp: ProgramSpace, fprog: Program, fi: int, bsp: ProgramSpace, bprog: Program, bi: int,
                  t_m: float, out_space: ProgramSpace) -> dict:
    """Build the forward program dict (Program.to_dict format) for forward particle fi + backward particle bi."""
    fd = fprog.to_dict(fi, fsp)
    tau_m = float(out_space.tau_of(t_m))
    events = [e for e in fd['events'] if e['tau'] <= tau_m]
    bl = leg_table(bsp, bprog, bi)
    # backward leg active at t_m: the deepest one whose start time (going backwards) is >= t_m
    K = max(k for k, L in enumerate(bl) if L['t_start'] >= t_m)
    LK = bl[K]
    eps = 1.0
    from ..api import LATERAL_MODES, SPEED_MODES
    events += [{'tau': tau_m, 'type': 'mode', 'mode': LATERAL_MODES[int(LK['lat_mode'])], 'val': float(LK['lat_param']), 'bank': float(LK['bank'])},
               {'tau': tau_m + eps, 'type': 'speed', 'mode': SPEED_MODES[int(LK['spd_mode'])], 'val': float(LK['spd_param'])},
               {'tau': tau_m + 2 * eps, 'type': 'alt', 'val': float(LK['alt_tgt']), 'vs': float(LK['vs'])}]
    for k in range(K, 0, -1):          # forward in time: at bl[k].t_start switch from L_k back to L_{k-1}
        L = bl[k - 1]; ty = bl[k]['ev_type']; tau = float(out_space.tau_of(bl[k]['t_start']))
        if ty == P.COURSE: e = {'type': 'course', 'val': float(L['lat_param']), 'bank': float(L['bank'])}
        elif ty == P.MODE: e = {'type': 'mode', 'mode': LATERAL_MODES[int(L['lat_mode'])], 'val': float(L['lat_param']), 'bank': float(L['bank'])}
        elif ty == P.SPEED: e = {'type': 'speed', 'mode': SPEED_MODES[int(L['spd_mode'])], 'val': float(L['spd_param'])}
        else: e = {'type': 'alt', 'val': float(L['alt_tgt']), 'vs': float(L['vs'])}
        e['tau'] = tau; events.append(e)
    fd['events'] = sorted(events, key=lambda e: e['tau'])
    fd['nuisance'] = {**{k: v for k, v in bprog.to_dict(bi).get('nuisance', {}).items()}, **fd.get('nuisance', {})}
    return fd


def meet_in_the_middle(fwd: ArcBridgingSMC, bwd: ArcBridgingSMC, full_problem: Problem, t_m: float, *, n_draw=400,
                       tol_km=15.0, tol_trk=20.0, tol_alt=1500.0, max_pairs=400, rng=None):
    """Join forward and backward particle systems at t_m and re-verify forwards.
    Returns dict with candidates sorted by forward log-likelihood (all prob obs) and match statistics."""
    rng = rng or np.random.default_rng(0)
    from .resample import systematic
    fi = systematic(rng, fwd.W, n_draw); bi = systematic(rng, bwd.W, n_draw)
    ff = fwd.pb.evaluate(fwd.prog.take(fi), fwd.pb.space.T, []).feat
    bf = bwd.pb.evaluate(bwd.prog.take(bi), bwd.pb.space.T, []).feat
    la1, lo1 = np.radians(ff['lat'])[:, None], np.radians(ff['lon'])[:, None]
    la2, lo2 = np.radians(bf['lat'])[None, :], np.radians(bf['lon'])[None, :]
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    dkm = 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
    dtrk = np.abs((bf['trk'][None, :] - ff['trk'][:, None] + 540) % 360 - 180)
    dalt = np.abs(bf['alt'][None, :] - ff['alt'][:, None])
    ok = (dkm <= tol_km) & (dtrk <= tol_trk) & (dalt <= tol_alt)
    pi, pj = np.nonzero(ok)
    stats = {'n_forward': int(n_draw), 'n_backward': int(n_draw), 'n_pairs': int(len(pi)),
             'min_dist_km': float(dkm.min()) if dkm.size else None,
             'match_fraction': float(ok.mean()) if ok.size else 0.0}
    if len(pi) == 0:
        return {'candidates': [], 'stats': stats, 'programs': None}
    if len(pi) > max_pairs:
        sel = rng.choice(len(pi), max_pairs, replace=False); pi, pj = pi[sel], pj[sel]
    E = full_problem.space.max_events
    dicts = [join_programs(fwd.pb.space, fwd.prog, int(fi[i]), bwd.pb.space, bwd.prog, int(bi[j]), t_m, full_problem.space)
             for i, j in zip(pi, pj)]
    Emax = max(E, max(len(d['events']) for d in dicts))
    prog = Program.from_dicts(dicts, Emax)
    ids = full_problem.all_obs_ids()
    hard = full_problem.all_obs_ids(kind='hard'); prob = full_problem.all_obs_ids(kind='prob')
    r = full_problem.evaluate(prog, full_problem.space.T, ids)
    ok_h = r.hard_ok(hard); ll = np.where(ok_h, r.sum(prob), -np.inf)
    order = np.argsort(-ll)
    cands = [{'loglik_forward': float(ll[k]), 'hard_ok': bool(ok_h[k]), 'junction_miss_km': float(dkm[pi[k], pj[k]]),
              'program': dicts[k], 'end_lat': float(r.feat['lat'][k]), 'end_lon': float(r.feat['lon'][k])} for k in order]
    stats['n_hard_ok_forward'] = int(ok_h.sum())
    return {'candidates': cands, 'stats': stats, 'programs': prog.take(order), 'note':
            'joined programs are proposals; loglik_forward is the forward re-verification with the full observation set'}
