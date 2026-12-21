"""Run executor: builds the Problem from the config through the core adapter, executes the solver pipeline with
cooperative pause/resume/stop, periodic atomic checkpoints (RNG included), live events, resource monitoring and
automatic preservation of notable discoveries (new family, new feasible region, new best fit)."""
from __future__ import annotations
import copy, math, os, time, traceback
import numpy as np

from .store import Store
from . import checkpoint as ck
from .monitor import Monitor, set_limits
from .core_adapter import build_problem, load_propagator, load_models, load_observations
from ..api import ConstraintMode
from ..solver.program import Program, ProgramSpace, log_prior
from ..solver.problem import Problem, zscore
from ..solver.smc import ArcBridgingSMC, SMCConfig, family_codes
from ..solver.pt import ParallelTempering, PTConfig
from ..solver.resample import systematic
from ..solver.dedup import dedup
from ..solver import feasibility as F
from ..solver import backward as B
from ..analysis import contradiction as C
from ..analysis import reachability as R
from ..analysis import ranking as RK
from ..analysis import diagnostics as DG
from ..analysis import pooling as PL

DEFAULT_PIPELINE = ['smc', 'pt', 'ranking', 'diagnostics']


class Stopped(Exception):
    pass


def _mode(o):
    return o.mode.value if isinstance(o.mode, ConstraintMode) else o.mode


def history_dict(h, i, max_pts=400):
    T = len(h.t); sel = np.unique(np.linspace(0, T - 1, min(T, max_pts)).astype(int))
    out = {'t': h.t[sel]}
    for k in ('lat', 'lon', 'alt', 'gs', 'trk', 'hdg', 'vs', 'tas', 'fuel', 'leg_index'):
        out[k] = np.asarray(getattr(h, k))[sel, i]
    return out


def _jsonable(x):
    try:
        a = np.asarray(x, float)
    except (TypeError, ValueError):
        return None
    if a.ndim == 0: return float(a) if np.isfinite(a) else None
    return [None if not np.isfinite(v) else float(v) for v in a.ravel()[:16]]


def obs_summaries(pb, prog, tau=None):
    """Per-row, per-observation keys for trajectory summaries (consumed by the UI inspector):
    residuals {id: z} (standardised, signed where the model gives a signed residual), predicted {id}, measured {id},
    obs_t {id}, violations {id: bool} (HARD observations outside tolerance or physics invalid), mode {id}.
    Every non-OFF observation is evaluated in PROB mode for diagnostics; the weights used by the solver are unaffected."""
    obs = [o for o in pb.obs.values() if _mode(o) != 'off']
    if not obs or prog.n == 0: return [dict() for _ in range(prog.n)]
    tau = pb.space.T if tau is None else tau
    obs_eval = [o for o in obs if o.t is None or 0.0 <= float(pb.space.tau_of(o.t)) <= tau + 1e-6]
    r = pb.evaluate(prog, tau, obs_eval, want_diag=True, mode_override=ConstraintMode.PROB)
    out = []
    for k in range(prog.n):
        res, pred, meas, ot, viol, md = {}, {}, {}, {}, {}, {}
        for o in obs_eval:
            dg = r.diag.get(o.id) or {}
            z = None
            if 'z' in dg:
                zz = np.asarray(dg['z'], float); z = zz[k] if zz.ndim == 1 else zz.reshape(zz.shape[0], -1)[k]
            else:
                za = zscore(o, dg, r.ll[o.id]); z = None if za is None else za[k]
                if z is not None and 'residual' in dg:
                    rr = np.asarray(dg['residual'], float)
                    if rr.ndim == 1: z = float(np.sign(rr[k]) * z)
            zj = _jsonable(z) if z is not None else None
            if isinstance(zj, list): zj = max((abs(v) for v in zj if v is not None), default=None)
            res[o.id] = zj
            if 'predicted' in dg:
                p = np.asarray(dg['predicted']) if not isinstance(dg['predicted'], dict) else None
                if p is not None and p.ndim >= 1 and p.shape[0] == prog.n: pred[o.id] = _jsonable(p[k])
            mv = o.value if isinstance(o.value, (int, float)) else (o.value if isinstance(o.value, (list, tuple)) and len(o.value) <= 16
                                                                     and all(isinstance(v, (int, float)) for v in o.value) else None)
            if mv is not None: meas[o.id] = mv
            if o.t is not None: ot[o.id] = float(o.t)
            md[o.id] = _mode(o)
            tol = float(o.tol_sigma)
            viol[o.id] = bool(_mode(o) == 'hard' and zj is not None and abs(zj) > tol)
        viol['physics'] = not bool(r.valid[k])
        out.append({'residuals': res, 'predicted': pred, 'measured': meas, 'obs_t': ot, 'violations': viol, 'obs_mode': md})
    return out


class Runner:
    def __init__(self, store_path: str, run_id: str):
        self.store = Store(store_path); self.run_id = run_id
        run = self.store.get_run(run_id)
        if run is None: raise KeyError(run_id)
        self.run_row = run; self.cfg = run['config']; self.seed = int(run['seed'] or 0)
        ckcfg = self.cfg.get('checkpoint') or {}
        self.ck_dir = os.path.join(ckcfg.get('dir') or os.path.join(os.path.dirname(self.store.path), 'checkpoints'), run_id)
        self.ck_every_units = int(ckcfg.get('every_units', 1)); self.ck_every_s = float(ckcfg.get('every_s', 120.0))
        self.ck_keep = int(ckcfg.get('keep', 3))
        self.state = {'step': 0, 'step_state': None, 'results': {}, 'best_loglik': -np.inf, 'feasible_ends': [],
                      'smc_final': None, 'wall_used': 0.0}
        self.units = 0; self.t_ck = time.time(); self.t_start = time.time()
        self.monitor = None
        self.budget_wall = float((self.cfg.get('budgets') or {}).get('wall_s', np.inf))

    # ------------------------------------------------------------------------------------------- plumbing
    def ev(self, type_, payload=None, level='info'):
        self.store.add_event(self.run_id, type_, payload or {}, level)

    def checkpoint(self, force=False):
        if not force and self.units % self.ck_every_units and time.time() - self.t_ck < self.ck_every_s: return
        self.state['wall_used'] += time.time() - self.t_start; self.t_start = time.time()
        path = os.path.join(self.ck_dir, f'ckpt_{int(time.time() * 1000)}_{self.units:06d}.pkl')
        n, sha = ck.write_atomic(path, self.state)
        self.store.add_checkpoint(self.run_id, self.state['step'], path, n, sha)
        ck.prune(self.ck_dir, self.ck_keep)
        self.t_ck = time.time()
        self.ev('checkpoint', {'path': path, 'bytes': n, 'step': self.state['step']})

    def control(self, solver_state_fn=None):
        """Check control flag and resource breaches; implements pause (blocking) and stop."""
        cmd = self.store.get_control(self.run_id)
        if self.monitor is not None and self.monitor.breach and cmd == 'run':
            self.ev('warning', {'msg': 'resource limit breached: ' + self.monitor.breach + ' -> pausing'}, 'warning')
            self.store.set_control(self.run_id, 'pause'); self.monitor.breach = None; cmd = 'pause'
        if self.state['wall_used'] + time.time() - self.t_start > self.budget_wall:
            self.ev('warning', {'msg': 'wall-time budget exhausted -> stopping'}, 'warning'); cmd = 'stop'
        if cmd == 'run': return
        if solver_state_fn: self.state['step_state'] = solver_state_fn()
        self.checkpoint(force=True)
        if cmd == 'stop':
            self.store.set_status(self.run_id, 'stopped', 'stopped by request'); raise Stopped()
        self.store.set_status(self.run_id, 'paused', 'paused by request')
        while True:
            time.sleep(0.5)
            c = self.store.get_control(self.run_id)
            if c == 'run':
                self.store.set_status(self.run_id, 'running', 'resumed'); self.t_start = time.time(); return
            if c == 'stop':
                self.store.set_status(self.run_id, 'stopped', 'stopped by request'); raise Stopped()

    def tick(self, solver_state_fn):
        self.units += 1
        self.control(solver_state_fn)
        if self.units % self.ck_every_units == 0 or time.time() - self.t_ck > self.ck_every_s:
            self.state['step_state'] = solver_state_fn(); self.checkpoint(force=True)

    def rng(self, tag: int):
        return np.random.default_rng([self.seed, 7919, tag])

    # ------------------------------------------------------------------------------------------- main
    def run(self):
        rc = self.cfg.get('resources') or {}
        set_limits(rc.get('threads_per_worker'), rc.get('nice'))
        self.store.claim_run(self.run_id)
        self.store.set_status(self.run_id, 'running', 'starting')
        self.monitor = Monitor(self.store, self.run_id, float(rc.get('monitor_every_s', 5.0)), rc.get('max_rss_mb'),
                               rc.get('max_sys_mem_pct'), bool(rc.get('gpu', True)))
        self.monitor.start()
        try:
            last = self.store.latest_checkpoint(self.run_id)
            if last and os.path.exists(last['path']):
                self.state = ck.read(last['path'])
                self.ev('log', {'msg': f"resumed from checkpoint {last['path']} (step {self.state['step']})"})
            self.pb, self.info = build_problem(self.cfg, **self._variant_kwargs())
            self.store.update_run(self.run_id, n_stages=len(self.pb.stages))
            self._store_model_layers()
            if self.state['step'] == 0 and not self.state['results']:
                self.state['results']['problem'] = {k: self.info[k] for k in ('stages', 'skipped', 'constraint_audit', 'observations')}
                self.state['results']['problem']['core'] = {k: self.info.get(k) for k in ('propagator', 'models', 'evidence')}
                self.state['results']['problem']['space'] = self.pb.space.describe()
                self.ev('log', {'msg': 'problem built', 'n_stages': len(self.pb.stages), 'core': self.state['results']['problem']['core']})
            pipeline = (self.cfg.get('solver') or {}).get('pipeline', DEFAULT_PIPELINE)
            while self.state['step'] < len(pipeline):
                name = pipeline[self.state['step']]
                self.ev('log', {'msg': f'step {name} start'})
                getattr(self, 'step_' + name)()
                self.state['step'] += 1; self.state['step_state'] = None
                self.checkpoint(force=True)
            res = self._final_result()
            self.store.update_run(self.run_id, result=res, progress=1.0)
            self.store.set_status(self.run_id, 'completed', res.get('headline', 'completed'))
            return res
        except Stopped:
            return None
        except Exception as e:
            tb = traceback.format_exc()
            self.ev('error', {'msg': str(e), 'traceback': tb}, 'error')
            try:
                self.store.update_run(self.run_id, result={'error': str(e), 'traceback': tb, **self.state.get('results', {})})
            except Exception:
                pass
            self.store.set_status(self.run_id, 'failed', f'{type(e).__name__}: {e}')
            raise
        finally:
            if self.monitor: self.monitor.stop()

    def _store_model_layers(self):
        """ADR-9: if a loaded observation model exposes convolved-coverage gaps (method `coverage_gaps_geojson(obs)` or
        `gaps_geojson(obs)` returning a GeoJSON FeatureCollection), store them as run layer 'coverage_gaps' for the UI."""
        for o in self.pb.obs.values():
            if o.kind != 'coverage' or _mode(o) == 'off': continue
            mdl = self.pb.models.get(o.model)
            fn = getattr(mdl, 'coverage_gaps_geojson', None) or getattr(mdl, 'gaps_geojson', None)
            if fn is None: continue
            try:
                gj = fn(o)
                if gj: self.store.add_layer(self.run_id, 'coverage_gaps' if o.id is None else f'coverage_gaps:{o.id}', gj,
                                            {'obs_id': o.id, 'class': (o.meta or {}).get('class'), 'mode': _mode(o),
                                             'source': 'coverage observation model (ADR-9 convolved coverage)'})
            except Exception as ex:
                self.ev('warning', {'msg': f'coverage gaps layer for {o.id} failed: {ex}'}, 'warning')

    def _variant_kwargs(self):
        return {}

    def _final_result(self):
        r = self.state['results']
        smc = r.get('smc', {})
        head = []
        if smc: head.append(f"SMC {smc.get('status')} logZ={smc.get('logZ', float('nan')):.2f} families={len(smc.get('families', []))}")
        if 'feasibility' in r: head.append('feasible witness found' if r['feasibility'].get('witness') else 'no feasible witness within budget')
        if 'contradiction' in r: head.append(f"contradiction: {r['contradiction'].get('verdict')}")
        r['headline'] = '; '.join(head) or 'completed'
        r['n_evals'] = self.pb.n_evals
        return r

    # ------------------------------------------------------------------------------------------- SMC
    def _smc_cfg(self, base: dict | None = None):
        sc = dict((self.cfg.get('solver') or {}).get('smc') or {}); sc.update(base or {})
        b = self.cfg.get('budgets') or {}
        if b.get('max_particles'): sc['n_particles'] = min(int(sc.get('n_particles', 2000)), int(b['max_particles']))
        if b.get('max_evals'): sc['max_evals'] = float(b['max_evals'])
        return SMCConfig.from_dict(sc)

    def _smc_callback(self, tag, smc: ArcBridgingSMC):
        for e in smc.drain_events():
            t = e.pop('type')
            if t == 'stage':
                self.store.add_stage(self.run_id, e)
                self.store.update_run(self.run_id, stage=e['stage'], progress=(e['stage'] + 1) / len(smc.pb.stages) * self._prog_scale())
                self._snapshot(smc, e)
                self.ev('stage', {**e, 'solver': tag})
            elif t == 'family_born':
                self.store.upsert_family(self.run_id, e['family'], first_stage=e['stage'], last_stage=e['stage'], status='alive')
                tid = self._preserve_family_rep(smc, e['family'])
                self.ev('discovery', {'what': 'new_family', 'family': e['family'], 'stage': e['stage'], 'traj_id': tid, 'solver': tag})
            elif t == 'family_died':
                self.store.upsert_family(self.run_id, e['family'], status='dead', killed_by=e['killed_by'], last_stage=e['stage'])
                self.ev('family_died', e)
            elif t == 'progress':
                self.ev('progress', {**e, 'n_stages': len(smc.pb.stages), 'evals': smc.pb.n_evals, 'solver': tag})
            else:
                self.ev(t, e, 'warning' if t == 'warning' else 'info')

    def _prog_scale(self):
        pl = (self.cfg.get('solver') or {}).get('pipeline', DEFAULT_PIPELINE)
        return (self.state['step'] + 1) / len(pl)

    def _snapshot(self, smc, e):
        W = smc.W; n = len(W)
        idx = np.arange(n) if n <= 2000 else systematic(self.rng(99), W, 2000)
        st = smc.pb.stages[e['stage']]
        codes, names = family_codes(smc.prog, smc.parts['feat'], st.tau, smc.cfg.lat_band, smc.cfg.turn_deadband)
        fam = np.array([names[int(c)] for c in codes[idx]])
        self.store.add_particles(self.run_id, e['stage'], st.t, {
            'lat': smc.parts['feat']['lat'][idx], 'lon': smc.parts['feat']['lon'][idx], 'w': W[idx] if n <= 2000 else np.full(len(idx), 1 / len(idx)),
            'family': fam, 'loglik': (smc.parts['ll_done'] + smc.parts['ll_cur'])[idx]})

    def _preserve_family_rep(self, smc, structural_name):
        try:
            st = smc.pb.stages[smc.stage]
            codes, names = family_codes(smc.prog, smc.parts['feat'], st.tau, smc.cfg.lat_band, smc.cfg.turn_deadband, structural=True)
            inv = {v: k for k, v in names.items()}
            if structural_name not in inv: return None
            m = np.flatnonzero(codes == inv[structural_name])
            i = int(m[np.argmax(smc.W[m])])
            one = smc.prog.take([i])
            r = smc.pb.evaluate(one, st.tau, [], want_hist=True)
            return self.store.add_trajectory(self.run_id, 'discovery', family=structural_name, weight=float(smc.W[i]),
                                             loglik=float(smc.parts['ll_done'][i] + smc.parts['ll_cur'][i]),
                                             n_legs=int(one.n_events(st.tau)[0]), params=one.to_dict(0, smc.pb.space),
                                             summary={'stage': smc.stage, 'what': 'new_family', 'end_lat': float(r.feat['lat'][0]),
                                                      'end_lon': float(r.feat['lon'][0]), **obs_summaries(smc.pb, one, st.tau)[0]},
                                             history=history_dict(r.hist, 0), preserved=True)
        except Exception as ex:
            self.ev('warning', {'msg': f'could not preserve family representative: {ex}'}, 'warning'); return None

    def _run_smc(self, pb, tag, cfg_over=None, seed_tag=1):
        smc = ArcBridgingSMC(pb, self._smc_cfg(cfg_over), seed=0, rng=self.rng(seed_tag))
        ss = self.state['step_state']
        if ss and ss.get('tag') == tag: smc.load_state(ss['smc'])
        st_fn = lambda: {'tag': tag, 'smc': smc.get_state()}
        def cb(s):
            self._smc_callback(tag, s); self.tick(st_fn)
        smc.run(callback=cb)
        self._smc_callback(tag, smc)
        return smc

    def step_smc(self):
        smc = self._run_smc(self.pb, 'smc')
        self.state['smc_final'] = smc.get_state()
        self.state['results']['smc'] = self._summarise_smc(smc, self.pb, 'posterior')

    def _smc_from_state(self, pb=None, key='smc_final'):
        pb = pb or self.pb
        smc = ArcBridgingSMC(pb, self._smc_cfg(), seed=0)
        smc.load_state(self.state[key]); smc._refresh() if smc.prog is not None else None
        return smc

    def _summarise_smc(self, smc, pb, kind):
        s = smc.summary()
        out = {k: s[k] for k in ('status', 'stage', 'n_stages', 'logZ', 'ess', 'n_evals', 'families', 'structural_families',
                                 'fail_info', 'acceptance', 'skipped_obs')}
        out['records'] = s['records']; out['verdict'] = s.get('verdict'); out['verdict_note'] = s.get('verdict_note')
        if s.get('strata'): out['strata'] = s['strata']
        if s['status'] == 'no_admissible_particles':
            self.ev('verdict', {'subset': 'smc:' + str((s['fail_info'] or {}).get('label')), 'verdict': 'not_found', 'detail': s['fail_info']})
            return out
        if smc.prog is None or smc.W is None or not smc.W.sum() > 0: return out
        for f in s['families']:
            self.store.upsert_family(self.run_id, f['family'], mass=f['mass'], log_evidence=f['log_evidence'], n_particles=f['n_particles'],
                                     status='alive', last_stage=smc.stage)
        # resting-point distribution from all weighted particles: mass per 1-deg end-latitude band (replica agreement)
        if smc.parts is not None and 'lat' in smc.parts['feat']:
            el = np.asarray(smc.parts['feat']['lat'], float); ok = np.isfinite(el) & (smc.W > 0)
            bands = np.floor(el[ok]).astype(int); wb = smc.W[ok] / smc.W[ok].sum()
            out['end_band_mass'] = {f'{b:+d}': float(wb[bands == b].sum()) for b in np.unique(bands)}
        try:
            out.update(self._pooling_inputs(smc))
        except Exception as ex:     # diagnostics only; never fail the run for it
            self.ev('warning', {'msg': f'pooling summary failed: {ex}'}, 'warning')
        M = int((self.cfg.get('solver') or {}).get('n_posterior_store', 200))
        rng = self.rng(11)
        idx = systematic(rng, smc.W, max(M, 1))
        sub = smc.prog.take(idx)
        tau = pb.stages[min(smc.stage, len(pb.stages) - 1)].tau
        ids = pb.all_obs_ids(min(smc.stage, len(pb.stages) - 1))
        r = pb.evaluate(sub, tau, ids, want_hist=True)
        prob = [i for i in ids if _mode(pb.obs[i]) == 'prob']
        ll = r.sum(prob)
        out['end_lat_q'] = np.percentile(r.feat['lat'], [2.5, 16, 50, 84, 97.5]).tolist()
        out['end_lon_q'] = np.percentile(r.feat['lon'], [2.5, 16, 50, 84, 97.5]).tolist()
        out['end_time'] = float(pb.space.t_of(tau))
        if pb.diag_obs and smc.stage == len(pb.stages) - 1:
            # DIAG observations: computed on the posterior sample, never used in weights (ADR-5)
            rd = pb.evaluate(sub, tau, pb.diag_obs, mode_override=ConstraintMode.PROB)
            ds = {}
            for o in pb.diag_obs:
                l = rd.ll[o.id]; fin = np.isfinite(l)
                d = {'kind': o.kind, 'mean_loglik': float(np.mean(l[fin])) if fin.any() else None, 'frac_finite': float(fin.mean())}
                if o.kind == 'coverage':
                    d['posterior_mean_p_not_detected'] = float(np.mean(np.exp(np.minimum(l, 0.0))))
                    d['note'] = 'assumes the coverage model PROB log-likelihood is log P(not detected | trajectory)'
                ds[o.id] = d
            out['diag_summary'] = ds
        h = r.hist
        thr = float(((self.cfg.get('solver') or {}).get('dedup') or {}).get('threshold_m', 5000.0))
        dd = dedup(h.lat, h.lon, h.alt, None, threshold_m=thr)
        codes, names = family_codes(sub, r.feat, tau, smc.cfg.lat_band, smc.cfg.turn_deadband)
        lp = log_prior(pb.space, sub)
        stored = []
        leaders = dd['leaders'][:100]
        osum = obs_summaries(pb, sub.take(leaders), tau)
        for li, l in enumerate(leaders):
            tid = self.store.add_trajectory(self.run_id, kind, family=names[int(codes[l])], weight=float(dd['leader_weight'][li] / len(idx)),
                                            loglik=float(ll[l]), log_prior=float(lp[l]), n_legs=int(sub.n_events()[l]),
                                            params=sub.to_dict(int(l), pb.space),
                                            summary={'end_lat': float(r.feat['lat'][l]), 'end_lon': float(r.feat['lon'][l]),
                                                     'end_t': float(pb.space.t_of(tau)), 'complexity': int(sub.n_events()[l]), **osum[li]},
                                            history=history_dict(h, int(l)))
            stored.append(tid)
        out['n_distinct_posterior_paths'] = int(len(dd['leaders'])); out['posterior_traj_ids'] = stored
        b = int(np.argmax(ll))
        self._maybe_best(float(ll[b]), sub, b, pb, h, kind)
        return out

    def _pooling_inputs(self, smc, n_sample=400):
        """Per-replica inputs of the stratified combiner (analysis/pooling.py): structural-family masses of the final
        population, and per stratum (autopilot mode) its evidence, its within-stratum end-band and family masses and an
        equally weighted end-latitude sample (systematic resampling of the stratum's weighted particles)."""
        if smc.parts is None or smc.W is None or not smc.W.sum() > 0: return {}
        st = smc.pb.stages[min(smc.stage, len(smc.pb.stages) - 1)]
        codes, names = family_codes(smc.prog, smc.parts['feat'], st.tau, smc.cfg.lat_band, smc.cfg.turn_deadband, structural=True)
        fam = np.array([names[int(c)] for c in codes])
        el = np.asarray(smc.parts['feat']['lat'], float)
        rng = self.rng(13)

        def dists(rows, W):
            W = np.where(np.isfinite(el[rows]), W, 0.0)
            if not W.sum() > 0: return None
            W = W / W.sum(); b = np.floor(np.where(np.isfinite(el[rows]), el[rows], 0.0)).astype(int); f = fam[rows]
            x = el[rows][systematic(rng, W, n_sample)]
            return {'dists': {'end_band_mass': {f'{v:+d}': float(W[b == v].sum()) for v in np.unique(b[W > 0])},
                              'family_mass': {k: float(W[f == k].sum()) for k in np.unique(f[W > 0])}},
                    'x': {'end_lat': [float(v) for v in x]}}
        allr = np.arange(len(smc.W))
        d0 = dists(allr, smc.W)
        out = {'final_structural_mass': d0['dists']['family_mass'] if d0 else {},
               'end_lat_sample': d0['x']['end_lat'] if d0 else []}
        if smc.S is not None:
            det = {}
            for m, c in enumerate(smc.strata_codes):
                rows = np.flatnonzero(smc.S == m)
                if not np.isfinite(smc.logZm[m]) or not smc.Wm[rows].sum() > 0: continue
                d = dists(rows, smc.Wm[rows])
                if d is None: continue
                from ..api import LATERAL_MODES
                det[LATERAL_MODES[int(c)]] = {'logZ': float(smc.logZm[m]), **d}
            out['strata_detail'] = det
        return out

    def _maybe_best(self, ll, prog, i, pb, h, source):
        if ll > self.state['best_loglik'] + 0.5 and np.isfinite(ll):
            self.state['best_loglik'] = ll
            tid = self.store.add_trajectory(self.run_id, 'best_fit', loglik=ll, n_legs=int(prog.n_events()[i]), params=prog.to_dict(int(i), pb.space),
                                            summary={'source': source, 'end_lat': float(h.lat[-1, i]), 'end_lon': float(h.lon[-1, i]),
                                                     **obs_summaries(pb, prog.take([i]))[0]},
                                            history=history_dict(h, int(i)), preserved=True)
            self.ev('discovery', {'what': 'new_best_fit', 'loglik': ll, 'traj_id': tid, 'source': source})

    # ------------------------------------------------------------------------------------------- PT
    def step_pt(self):
        if not self.state.get('smc_final'):
            self.ev('warning', {'msg': 'pt skipped: no SMC result'}, 'warning'); return
        smc = self._smc_from_state()
        if smc.W is None or not smc.W.sum() > 0:
            self.ev('warning', {'msg': 'pt skipped: SMC has no admissible particles'}, 'warning'); return
        pc = PTConfig.from_dict((self.cfg.get('solver') or {}).get('pt'))
        if pc.replicas and int(self.run_row.get('replica') or 0) >= pc.replicas:
            self.ev('log', {'msg': f"pt skipped: pt.replicas = {pc.replicas} (only the first replicas run the PT check)"}); return
        fams, codes, names = smc.final_families()
        init_idx = []
        for f in fams[:pc.n_chains]:
            m = np.flatnonzero(codes == f['code']); init_idx.append(int(m[np.argmax(smc.W[m])]))
        while len(init_idx) < pc.n_chains: init_idx.append(init_idx[len(init_idx) % max(len(fams), 1)])
        pt = ParallelTempering(self.pb, smc.prog.take(init_idx), pc, rng=self.rng(21), smc_cfg=smc.cfg)
        ss = self.state['step_state']
        if ss and ss.get('tag') == 'pt': pt.load_state(ss['pt'])
        st_fn = lambda: {'tag': 'pt', 'pt': pt.get_state()}
        def cb(p):
            if p.it % 10 == 0:
                self.ev('progress', {'solver': 'pt', 'it': p.it, 'n_iter': pc.n_iter, 'acc': p.kernel.acceptance()})
                self.tick(st_fn)
        pt.run(callback=cb)
        res = pt.result()
        samples = res.pop('samples'); sll = res.pop('sample_ll')
        out = {k: v for k, v in res.items()}
        if samples is not None and samples.n:
            r = self.pb.evaluate(samples, self.pb.space.T, [], want_hist=True)
            out['end_lat_q'] = np.percentile(r.feat['lat'], [2.5, 16, 50, 84, 97.5]).tolist()
            out['end_lon_q'] = np.percentile(r.feat['lon'], [2.5, 16, 50, 84, 97.5]).tolist()
            dd = dedup(r.hist.lat, r.hist.lon, r.hist.alt, None, threshold_m=5000.0, max_leaders=30)
            osum = obs_summaries(self.pb, samples.take(dd['leaders']))
            for li, l in enumerate(dd['leaders']):
                self.store.add_trajectory(self.run_id, 'pt', weight=float(dd['leader_weight'][li] / samples.n), loglik=float(sll[l]),
                                          n_legs=int(samples.n_events()[l]), params=samples.to_dict(int(l), self.pb.space),
                                          summary={'end_lat': float(r.feat['lat'][l]), 'end_lon': float(r.feat['lon'][l]), **osum[li]},
                                          history=history_dict(r.hist, int(l)))
            b = int(np.argmax(sll)); self._maybe_best(float(sll[b]), samples, b, self.pb, r.hist, 'pt')
        out['converged_rhat_lt_1.1'] = bool(all(v < 1.1 for v in res['rhat'].values() if v == v)) if res['rhat'] else False
        self.state['results']['pt'] = out
        self.store.add_analysis(self.run_id, 'diagnostics', {'pt': out})

    # ------------------------------------------------------------------------------------------- feasibility / contradiction
    def _constraint_ids(self, fc):
        ids = self.pb.all_obs_ids(kind='hard')
        if fc.get('include_prob', False): ids += self.pb.all_obs_ids(kind='prob')
        return ids

    def step_feasibility(self):
        fc = dict((self.cfg.get('solver') or {}).get('feasibility') or {})
        ids = self._constraint_ids(fc)
        seeds = tuple(int(self.seed * 10 + s) for s in fc.get('seeds', [0, 1]))
        def on_result(r: F.SearchResult):
            self.ev('progress', {'solver': 'feasibility', 'structure': r.structure, 'method': r.method, 'feasible': r.feasible,
                                 'best_penalty': r.best_penalty})
            if r.feasible and r.best_program:
                self._store_witness(r)
        def should_stop():
            self.control(); return 'run'
        s = F.search(self.pb, ids, fit_ids=self.pb.all_obs_ids(kind='prob') if fc.get('fit_prob', False) else (),
                     max_events=int(fc.get('max_events', 2)), seeds=seeds, methods=tuple(fc.get('methods', ['de', 'cmaes'])),
                     max_evals_per_run=int(fc.get('max_evals_per_run', 20000)), stop_on_feasible=bool(fc.get('stop_on_feasible', True)),
                     fit_weight=float(fc.get('fit_weight', 0.0)), should_stop=should_stop, on_result=on_result)
        v, d = C.verdict_from_search(s, C.ContradictionConfig.from_dict(fc))
        out = {'verdict': v, 'detail': d, 'witness': s.get('witness'), 'constraints': ids, 'n_runs': len(s['runs']),
               'probabilistic': False, 'note': F.NOTE,
               'runs': [{k: r[k] for k in ('method', 'structure', 'seed', 'feasible', 'best_penalty', 'n_evals', 'at_bound', 'coverage')} for r in s['runs']]}
        self.state['results']['feasibility'] = out
        self.store.add_analysis(self.run_id, 'feasibility', out)
        self.ev('verdict', {'subset': 'all hard constraints', 'verdict': v, 'detail': d})

    def _store_witness(self, r):
        prog = Program.from_dicts([r.best_program], max(self.pb.space.max_events, len(r.best_program['events'])))
        h = self.pb.evaluate(prog, self.pb.space.T, [], want_hist=True)
        end = (float(h.feat['lat'][0]), float(h.feat['lon'][0]))
        new_region = all(R.gc_km(end[0], end[1], a, b) > 50.0 for a, b in self.state['feasible_ends'])
        self.state['feasible_ends'].append(end)
        tid = self.store.add_trajectory(self.run_id, 'feasible', loglik=None, n_legs=len(r.best_program['events']), params=r.best_program,
                                        summary={'structure': r.structure, 'method': r.method, 'end_lat': end[0], 'end_lon': end[1],
                                                 'z': r.z, 'probabilistic': False, **obs_summaries(self.pb, prog)[0]},
                                        history=history_dict(h.hist, 0), preserved=new_region)
        if new_region:
            self.ev('discovery', {'what': 'new_feasible_region', 'traj_id': tid, 'end': end, 'structure': r.structure})
        return tid

    def step_contradiction(self):
        cc = C.ContradictionConfig.from_dict({**((self.cfg.get('solver') or {}).get('contradiction') or {}),
                                              'vmax_mps': (self.cfg.get('analysis') or {}).get('vmax_mps', 330.0)})
        groups_cfg = ((self.cfg.get('solver') or {}).get('contradiction') or {}).get('groups')
        def should_stop():
            self.control(); return 'run'
        def on_test(t):
            self.ev('verdict', {'subset': t['set'], 'removed': t['removed'], 'verdict': t['verdict']})
        df = C.deletion_filter(self.pb, cc, groups_cfg, should_stop=should_stop, on_test=on_test)
        out = {'deletion_filter': df, 'verdict': df['tests'][0]['verdict'] if df['tests'] else None}
        if not df.get('all_feasible'):
            mr = C.minimal_relaxation(self.pb, cc, groups_cfg, should_stop=should_stop)
            out['minimal_relaxation'] = mr
            if mr.get('program'):
                prog = Program.from_dicts([mr['program']], max(self.pb.space.max_events, len(mr['program']['events'])))
                out['residual_attribution'] = C.residual_attribution(self.pb, prog)[0]
        self.state['results']['contradiction'] = out
        self.store.add_analysis(self.run_id, 'contradiction', out)

    def step_reachability(self):
        vmax = (self.cfg.get('analysis') or {}).get('vmax_mps', 330.0)
        obs = list(self.pb.obs.values()) + [C._start_shape_obs(self.pb)]
        out = R.check(obs, vmax=vmax)
        self.state['results']['reachability'] = out
        self.store.add_analysis(self.run_id, 'reachability', out)

    # ------------------------------------------------------------------------------------------- backward / MITM
    def _backward_problem(self, t_start, t_stop, bc):
        prior = copy.deepcopy(self.cfg['model']['prior'])
        if bc.get('end_prior'): prior['start'] = {**prior['start'], **bc['end_prior']}
        from .config import parse_time
        from .core_adapter import resolve_dist
        by_id = self.pb.obs
        prior['start'] = {k: resolve_dist(v, by_id, k) for k, v in prior['start'].items()}
        if bc.get('leg0_lat_param') is not None: prior['leg0_lat_param'] = bc['leg0_lat_param']
        obs = [o for o in self.pb.obs.values()]
        return B.make_backward_problem(prior, t_start, t_stop, self.pb.prop, obs, self.pb.models, dt=self.pb.dt,
                                       tier=self.pb.tier, merge_window=self.pb.merge_window)

    def step_backward(self):
        from .config import parse_time
        bc = dict((self.cfg.get('solver') or {}).get('backward') or {})
        t_start = parse_time(bc.get('t_start', self.cfg['model']['t_end']), self.pb.obs)
        t_stop = parse_time(bc.get('t_stop', self.cfg['model']['t0']), self.pb.obs)
        bpb = self._backward_problem(t_start, t_stop, bc)
        smc = self._run_smc(bpb, 'backward', bc.get('smc'), seed_tag=31)
        self.state['backward_final'] = smc.get_state()
        out = self._summarise_smc(smc, bpb, 'backward')
        out['used_tier0_fallback'] = bool(getattr(bpb, 'used_fallback', False))
        out['note'] = ('posterior under an END-anchored prior (not comparable with the forward evidence without reweighting)'
                       + ('; propagated with the tier-0 kinematic fallback (proposal quality only)' if out['used_tier0_fallback'] else ''))
        self.state['results']['backward'] = out

    def step_mitm(self):
        from .config import parse_time
        mc = dict((self.cfg.get('solver') or {}).get('mitm') or {})
        tj = parse_time(mc['t_junction'], self.pb.obs)
        t0 = self.pb.space.t0; t_end = self.pb.space.t_end
        fwd_pb, _ = build_problem(self.cfg, propagator=self.pb.prop, models=self.pb.models, observations=list(self.pb.obs.values()),
                                  t0=t0, t_end=tj)
        ss = self.state['step_state'] or {}
        if not ss.get('fwd_done'):
            fwd = self._run_smc(fwd_pb, 'mitm_fwd', mc.get('smc'), seed_tag=41)
            self.state['mitm_fwd'] = fwd.get_state(); self.state['step_state'] = {'fwd_done': True}
            self.checkpoint(force=True)
        fwd = ArcBridgingSMC(fwd_pb, self._smc_cfg(mc.get('smc')), seed=0); fwd.load_state(self.state['mitm_fwd'])
        bpb = self._backward_problem(t_end, tj, mc)
        bwd = self._run_smc(bpb, 'mitm_bwd', mc.get('smc'), seed_tag=42)
        res = B.meet_in_the_middle(fwd, bwd, self.pb, tj, n_draw=int(mc.get('n_draw', 400)), tol_km=float(mc.get('tol_km', 15.0)),
                                   tol_trk=float(mc.get('tol_trk', 20.0)), tol_alt=float(mc.get('tol_alt', 1500.0)), rng=self.rng(43))
        progs = res.pop('programs')
        if progs is not None and progs.n:
            top = progs.take(np.arange(min(20, progs.n)))
            r = self.pb.evaluate(top, self.pb.space.T, [], want_hist=True)
            osum = obs_summaries(self.pb, top)
            for k in range(top.n):
                c = res['candidates'][k]
                self.store.add_trajectory(self.run_id, 'joined', loglik=c['loglik_forward'], n_legs=int(top.n_events()[k]),
                                          params=c['program'], summary={'junction_miss_km': c['junction_miss_km'], 'hard_ok': c['hard_ok'],
                                                                        'end_lat': c['end_lat'], 'end_lon': c['end_lon'], **osum[k]},
                                          history=history_dict(r.hist, k))
            if res['candidates'][0]['hard_ok']:
                self._maybe_best(res['candidates'][0]['loglik_forward'], top, 0, self.pb, r.hist, 'mitm')
        res['candidates'] = res['candidates'][:20]
        res['backward_used_tier0_fallback'] = bool(getattr(bpb, 'used_fallback', False))
        self.state['results']['mitm'] = res

    # ------------------------------------------------------------------------------------------- ranking / diagnostics
    def step_ranking(self):
        cands, progs, meta = [], [], []
        if self.state.get('smc_final'):
            smc = self._smc_from_state()
            if smc.W is not None and smc.W.sum() > 0:
                fams, codes, names = smc.final_families()
                for f in fams[:30]:
                    m = np.flatnonzero(codes == f['code']); i = int(m[np.argmax(smc.W[m])])
                    progs.append(smc.prog.take([i])); meta.append({'source': 'smc_family_rep', 'family': f['family'], 'posterior': f['mass']})
        for t in self.store.get_trajectories(self.run_id, kind='feasible', limit=50) + self.store.get_trajectories(self.run_id, kind='joined', limit=20):
            p = t['params']
            progs.append(Program.from_dicts([p], max(self.pb.space.max_events, len(p['events']))))
            meta.append({'source': t['kind'], 'traj_id': t['id'], 'posterior': None})
        if not progs:
            self.state['results']['ranking'] = {'candidates': [], 'note': 'no candidates'}; return
        E = max(p.E for p in progs)
        def padE(p):
            if p.E == E: return p
            q = Program.from_dicts([p.to_dict(0)], E); return q
        allp = Program.concat([padE(p) for p in progs])
        prob = self.pb.all_obs_ids(kind='prob'); cover = [o.id for o in self.pb.obs.values() if o.kind == 'coverage']
        r = self.pb.evaluate(allp, self.pb.space.T, list(dict.fromkeys(prob + cover)), want_hist=True, want_diag=True,
                             mode_override=ConstraintMode.PROB)
        plaus = RK.physical_plausibility(r.hist)
        # 'fit' is a chi-square: only observations whose PROB log-likelihood is Gaussian in their z (ll = c - z^2/2,
        # e.g. BTO, BFO, radar) enter it. For the others (VIIRS mixture, coverage, log-on delay box) z is the HARD-rule
        # scale, not a residual: a VIIRS miss is the 'not MH370' branch of the B mixture and gave z^2 ~ 3000, and a
        # log-on z was inf after an impact before 00:19:29 (fit = Infinity). Their information is in 'posterior' and
        # 'unsearched'; they are listed in fit_excluded.
        zs, gauss = {}, []
        for oid in prob:
            z = zscore(self.pb.obs[oid], r.diag.get(oid), r.ll[oid]); zs[oid] = z
            if z is None or self.pb.obs[oid].kind == 'coverage': continue     # coverage is the 'unsearched' criterion
            ll = np.asarray(r.ll[oid], float); ok = np.isfinite(ll) & np.isfinite(z)
            c = -2.0 * ll[ok] - z[ok] ** 2
            if ok.sum() >= 3 and np.ptp(z[ok]) > 1e-6:
                if float(np.ptp(c)) < 0.5: gauss.append(oid)
            elif self.pb.obs[oid].model in ('bto', 'bfo', 'radar_position'):   # too few candidates to test
                gauss.append(oid)
        excluded = [o for o in prob if o not in gauss]
        for k, mt in enumerate(meta):
            chi2 = 0.0; inf_terms = []
            for oid in gauss:
                z = zs[oid]
                term = float(z[k]) ** 2 if np.isfinite(z[k]) else (np.inf if not np.isfinite(r.ll[oid][k]) else -2 * float(r.ll[oid][k]))
                if not np.isfinite(term): inf_terms.append(oid)
                chi2 += term
            if inf_terms: mt = {**mt, 'fit_infinite_terms': inf_terms}
            uns = float(np.prod([math.exp(min(0.0, float(r.ll[c][k]))) for c in cover])) if cover else None
            cands.append({**mt, 'fit': chi2 if gauss else None, 'complexity': int(allp.n_events()[k]), 'plausibility': float(plaus[k]),
                          'unsearched': uns, 'end_lat': float(r.feat['lat'][k]), 'end_lon': float(r.feat['lon'][k])})
        out = RK.rank(cands)
        out['fit_observations'] = gauss; out['fit_excluded'] = excluded
        out['note'] = ("'fit' = chi-square over the Gaussian-residual observations in fit_observations. "
                       'Each criterion is reported separately; the Pareto front is the set not dominated on all available criteria. '
                       "'unsearched' assumes the coverage model's PROB log-likelihood is log P(not detected | trajectory).")
        self.state['results']['ranking'] = out
        self.store.add_analysis(self.run_id, 'ranking', out)

    @staticmethod
    def _rep(s):
        # family masses of the final population (the structural-family registry keeps the last mass seen of families
        # that disappeared without being killed, which leaked stale mass into the TV; used only for older results)
        fm = s.get('final_structural_mass') or {k: v.get('mass', 0.0) for k, v in s.get('structural_families', {}).items() if v.get('status') != 'dead'}
        d = {'logZ': s['logZ'], 'family_mass': fm,
             'end_lat_q': [s['end_lat_q'][i] for i in (0, 2, 4)], 'end_lon_q': [s['end_lon_q'][i] for i in (0, 2, 4)]}
        if s.get('end_band_mass'): d['end_band_mass'] = s['end_band_mass']
        if s.get('strata'): d['strata_mass'] = {k: v['mass'] for k, v in s['strata'].items()}
        if s.get('strata_detail'): d['strata_detail'] = s['strata_detail']
        if s.get('end_lat_sample'): d['end_lat_sample'] = s['end_lat_sample']
        return d

    def step_diagnostics(self):
        out = {}
        if self.state['results'].get('smc'):
            out['smc'] = DG.smc_diagnostics(self.state['results']['smc'])
            smc = self._smc_from_state()
            if smc.W is not None and smc.W.sum() > 0:
                out['parameter_coverage'] = DG.parameter_coverage(smc.prog, smc.W, self.pb.space)
        # replica agreement with sibling runs of the same experiment and label that already completed
        sib = [r for r in self.store.list_runs(self.run_row['experiment_id']) if r['label'] == self.run_row['label'] and r['status'] == 'completed']
        reps = []
        for r in sib:
            res = (self.store.get_run(r['id']) or {}).get('result') or {}
            s = res.get('smc')
            if s and 'end_lat_q' in s:
                reps.append(self._rep(s))
        s = self.state['results'].get('smc')
        if s and 'end_lat_q' in s:
            reps.append(self._rep(s))
        out['replica_agreement'] = DG.replica_agreement(reps)
        if len(reps) >= 2:
            # all completed replicas pooled into one estimate with jackknife standard errors (analysis/pooling.py)
            out['pooled'] = PL.pool_replicas(reps)
            out['pooled']['verdict'] = DG.pooled_verdict(out['pooled'])
        self.state['results']['diagnostics'] = out
        self.store.add_analysis(self.run_id, 'diagnostics', out)


def worker_main(store_path: str, run_id: str | None = None, loop: bool = False):
    """Worker entry point (spawned process). With loop=True keeps claiming queued runs until none are left."""
    st = Store(store_path)
    while True:
        rid = run_id
        if rid is None:
            rid = st.claim_run()
            if rid is None: return
        try:
            Runner(store_path, rid).run()
        except Exception:
            pass   # failure already recorded in the store
        if not loop or run_id is not None: return
