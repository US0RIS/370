// Trajectory inspector (full state history, playback, plots) and run diagnostics.
import { api, esc, fmtT } from './api.js';
import { histogram, linePlot, plotBox, setPlayhead } from './plots.js';

const KT = 1.943844, FT = 3.28084;
let btoTable = null;

function interp(t, ts, ys) {
  if (!ys) return null;
  let i = 0, j = ts.length - 1;
  if (t <= ts[0]) return ys[0];
  if (t >= ts[j]) return ys[j];
  while (j - i > 1) { const k = (i + j) >> 1; if (ts[k] <= t) i = k; else j = k; }
  const w = (t - ts[i]) / (ts[j] - ts[i]);
  return ys[i] == null || ys[j] == null ? null : ys[i] * (1 - w) + ys[j] * w;
}
const fmt = (v, d = 1) => (v == null || !isFinite(v) ? '-' : Number(v).toFixed(d));

// Replica agreement and pooled estimate (analysis/diagnostics.py, analysis/pooling.py), see SOLVER.md section 9.
function convergenceRows(r) {
  const ra = r.replica_agreement || {}; const po = r.pooled; const rows = [];
  const yn = (b) => (b ? '<b>yes</b>' : '<span class="warn">no</span>');
  if (!ra.n || ra.n < 2) rows.push(`<tr><td>Convergence</td><td><span class="warn">not assessed</span>: ${esc(ra.n || 0)} completed replica(s); run >= 3 replicas</td></tr>`);
  else {
    rows.push(`<tr><td>Replica agreement</td><td>${esc(ra.n)} replicas: structure converged ${yn(ra.converged)} (family TV ${fmt(ra.family_tv_max, 2)}),
      resting point converged ${yn(ra.resting_point_converged)} (end-band TV ${fmt(ra.end_band_tv_max, 2)}), sd(log Z) ${fmt(ra.logZ_sd, 2)}; thresholds TV &lt; 0.2, sd &lt; 1</td></tr>`);
  }
  if (po && po.n >= 2) {
    const v = po.verdict || {}; const pr = po.predicted_tv_repeat || {};
    const modes = Object.entries(po.strata || {}).sort((a, b) => b[1].mass - a[1].mass).map(([k, x]) => `${esc(k)} ${fmt(x.mass, 2)}&plusmn;${fmt(x.mass_se, 2)}`).join(', ');
    const q = po.end_lat_quantiles || {}; const qv = q.value || []; const qs = q.se || [];
    rows.push(`<tr><td>Pooled (${esc(po.n)} replicas)</td><td>converged ${yn(v.pooled_converged)}, resting point ${yn(v.pooled_resting_point_converged)};
      predicted TV to a repeat: end bands ${fmt(pr.end_band_mass, 2)}, modes ${fmt(pr.strata, 2)}, families ${fmt(pr.family_mass, 2)};
      log Z ${fmt(po.logZ, 2)}&plusmn;${fmt(po.logZ_se, 2)}${modes ? `; modes ${modes}` : ''}${qv.length ? `; end lat median ${fmt(qv[2], 2)}&plusmn;${fmt(qs[2], 2)}, 95 % ${fmt(qv[0], 1)}..${fmt(qv[4], 1)}` : ''}</td></tr>`);
  }
  return rows.join('');
}

export class Inspector {
  constructor(mapView) {
    this.mv = mapView; this.plots = []; this.runPlots = []; this.h = null; this.playing = false;
    this.slider = document.getElementById('tl-slider');
    this.slider.addEventListener('input', () => this.seekFrac(this.slider.value / 1000));
    document.getElementById('tl-play').addEventListener('click', () => this.togglePlay());
    document.querySelectorAll('.tabs button').forEach((b) => b.addEventListener('click', () => this.tab(b.dataset.tab)));
    document.getElementById('insp-toggle').addEventListener('click', () => this.toggle());
    window.addEventListener('resize', () => this._resize());
  }

  toggle(open) {
    const el = document.getElementById('inspector');
    const c = open === undefined ? !el.classList.contains('collapsed') : !open;
    el.classList.toggle('collapsed', c);
    document.getElementById('insp-toggle').innerHTML = c ? '&#9664;' : '&#9654;';
    setTimeout(() => { this.mv.map.resize(); this._resize(); }, 220);
  }

  tab(name) {
    document.querySelectorAll('.tabs button').forEach((b) => b.classList.toggle('active', b.dataset.tab === name));
    for (const t of ['traj', 'run', 'events']) document.getElementById(`tab-${t}`).hidden = t !== name;
    this._resize();
  }

  _resize() {
    for (const u of [...this.plots, ...this.runPlots]) {
      const w = u.root.parentElement.clientWidth;
      if (w > 100 && Math.abs(w - u.width) > 4) u.setSize({ width: w, height: u.height });
    }
  }

  // ---------------------------------------------------------------- trajectory
  async openTrajectory(runId, trajId) {
    this.toggle(true); this.tab('traj');
    const d = await api(`/api/runs/${encodeURIComponent(runId)}/trajectories/${encodeURIComponent(trajId)}`);
    if (!btoTable) btoTable = await api('/api/evidence/bto').catch(() => []);
    this.stop();
    const h = this.h = d.history, row = d.row || {}, s = row.summary || {};
    document.getElementById('traj-empty').hidden = true;
    document.getElementById('traj-body').hidden = false;
    const coords = h.lon.map((x, i) => [x, h.lat[i]]).filter((c) => c[0] != null && c[1] != null);
    this.mv.highlight(coords);
    const nViol = Object.entries(s.residuals || {}).filter(([k, z]) => (s.violations && s.violations[k]) || Math.abs(z) > 3).length;
    const rows = [
      ['Trajectory', `${esc(trajId)} ${d.fixture ? '<span class="warn">FIXTURE</span>' : ''}`],
      ['Family / kind', `${esc(row.family)} / ${esc(row.kind)}`],
      ['Status', s.accepted === false ? '<span class="warn">rejected</span>' : 'accepted'],
      ['Weight', fmt(row.weight, 5)], ['log L / log prior', `${fmt(row.loglik, 2)} / ${fmt(row.log_prior, 2)}`],
      ['chi2', fmt(s.chi2, 2)], ['Legs / complexity', `${row.n_legs ?? '-'} / ${s.complexity ?? '-'}`],
      ['End (resting) point', `${fmt(s.end_lat, 3)}, ${fmt(s.end_lon, 3)} at ${fmt(s.end_t, 0)} s (${fmtT(s.end_t)})`],
      ['P(unsearched)', fmt(s.unsearched_p, 3)], ['Plausibility', fmt(s.plausibility, 3)],
      ['Constraint violations', nViol ? `<span class="warn">${nViol}</span>` : '0'],
    ];
    document.getElementById('traj-summary').innerHTML = `<table>${rows.map(([k, v]) => `<tr><td>${k}</td><td>${v}</td></tr>`).join('')}</table>`;
    this._trajPlots(h, s);
    this.seekFrac(0);
  }

  _trajPlots(h, s) {
    const box = document.getElementById('traj-plots');
    for (const u of this.plots) u.destroy();
    this.plots = []; box.innerHTML = '';
    const t = h.t, sync = 'traj', P = (title, opts, note) => { const u = linePlot(plotBox(box, title, note), { time: true, sync, x: t, ...opts }); this.plots.push(u); return u; };
    if (h.alt) P('Altitude', { y: 'FL', series: [{ label: 'pressure alt (FL)', data: h.alt.map((v) => v == null ? null : v * FT / 100), color: '#1f5fa8' }] });
    const sp = [];
    if (h.tas) sp.push({ label: 'TAS kt', data: h.tas.map((v) => v == null ? null : v * KT), color: '#1f5fa8' });
    if (h.gs) sp.push({ label: 'GS kt', data: h.gs.map((v) => v == null ? null : v * KT), color: '#ee6677' });
    if (sp.length) P('Speeds', { y: 'kt', series: sp });
    const hd = [];
    if (h.trk) hd.push({ label: 'track \u00b0T', data: h.trk, color: '#228833' });
    if (h.hdg) hd.push({ label: 'heading \u00b0T', data: h.hdg, color: '#aa3377', dash: [4, 3] });
    if (hd.length) P('Heading / track', { y: 'deg', series: hd });
    if (h.fuel) P('Fuel', { y: 'kg', series: [{ label: 'fuel kg', data: h.fuel, color: '#ccbb44' }] });
    let vs = h.vs, vsNote = null;
    if (!vs && h.alt) { vs = h.alt.map((a, i) => (i ? (a - h.alt[i - 1]) / (t[i] - t[i - 1]) : null)); vsNote = 'Finite difference of the stored altitude history (display only; runtime did not provide vs).'; }
    if (vs) P('Vertical speed', { y: 'ft/min', series: [{ label: 'VS ft/min', data: vs.map((v) => v == null ? null : v * FT * 60), color: '#66ccee' }] }, vsNote);
    if (h.leg_index) P('Leg program (complexity)', { y: 'leg', series: [{ label: 'leg index', data: h.leg_index, color: '#6b46c1', stepped: true }] });

    // BTO / BFO predicted vs measured, residuals
    const res = s.residuals || {}, pred = s.predicted || {}, meas = { ...(s.measured || {}) }, obsT = { ...(s.obs_t || {}) };
    for (const b of btoTable || []) { if (meas[b.obs_id] == null) meas[b.obs_id] = b.bto_us; if (obsT[b.obs_id] == null) obsT[b.obs_id] = b.t; }
    for (const kind of ['BTO', 'BFO']) {
      const ids = Object.keys({ ...meas, ...pred, ...res }).filter((k) => k.startsWith(kind + '-') && obsT[k] != null).sort((a, b) => obsT[a] - obsT[b]);
      if (!ids.length) continue;
      const x = ids.map((k) => obsT[k]);
      const hasPred = ids.some((k) => pred[k] != null);
      if (ids.some((k) => meas[k] != null) || hasPred) {
        const ser = [{ label: `predicted ${kind}`, data: ids.map((k) => pred[k] ?? null), color: '#6b46c1', points: true, fill: 'rgba(0,0,0,0)', size: 11 },
          { label: `measured ${kind}`, data: ids.map((k) => meas[k] ?? null), color: '#1f2328', points: true, size: 5 }];
        const u = linePlot(plotBox(box, `${kind}: predicted vs measured`, hasPred ? null : 'Runtime summary has no predicted values for this trajectory; only measurements shown.'),
          { time: true, sync, x, y: kind === 'BTO' ? '\u00b5s' : 'Hz', series: ser });
        this.plots.push(u);
      }
      if (ids.some((k) => res[k] != null)) {
        const u = linePlot(plotBox(box, `${kind} residuals`, 'Normalised residual z (runtime convention); dashed lines: \u00b13'),
          { time: true, sync, x, y: 'z', hlines: [-3, 3], series: [{ label: 'z', data: ids.map((k) => res[k] ?? null), color: '#ee6677', points: true }] });
        this.plots.push(u);
      }
    }
    // constraint violations (all observations)
    const ids = Object.keys(res);
    if (ids.length) {
      const z = ids.map((k) => res[k]);
      const viol = ids.map((k, i) => ((s.violations && s.violations[k]) || Math.abs(z[i]) > 3));
      const u = linePlot(plotBox(box, 'Constraint residuals and violations', 'Bars: |z| per observation; red = violation (runtime flag or |z| > 3).'), {
        x: ids.map((_, i) => i), y: '|z|', hlines: [3], height: 200, xlabel: 'observation', xrotate: -50, xsize: 78,
        xvalues: (u, v) => v.map((i) => (Number.isInteger(i) && ids[i] ? ids[i] : '')),
        series: [{ label: 'within tol', data: z.map((v, i) => (viol[i] ? null : Math.abs(v))), color: '#4477aa', bars: true },
          { label: 'violation', data: z.map((v, i) => (viol[i] ? Math.abs(v) : null)), color: '#c53030', bars: true }],
      });
      this.plots.push(u);
    }
  }

  seekFrac(f) {
    if (!this.h) return;
    const t0 = this.h.t[0], t1 = this.h.t[this.h.t.length - 1];
    this.seek(t0 + f * (t1 - t0));
  }

  seek(t) {
    const h = this.h; if (!h) return;
    const t0 = h.t[0], t1 = h.t[h.t.length - 1];
    t = Math.max(t0, Math.min(t1, t)); this.t = t;
    this.slider.value = Math.round(1000 * (t - t0) / (t1 - t0 || 1));
    document.getElementById('tl-time').textContent = fmtT(t);
    const lat = interp(t, h.t, h.lat), lon = interp(t, h.t, h.lon);
    this.mv.setPlayhead(lon, lat);
    const g = (k, m = 1, d = 0) => fmt(h[k] ? interp(t, h.t, h[k]) * m : null, d);
    document.getElementById('tl-state').innerHTML =
      `<span>lat <b>${fmt(lat, 3)}</b></span><span>lon <b>${fmt(lon, 3)}</b></span><span>FL <b>${g('alt', FT / 100)}</b></span><span>GS <b>${g('gs', KT)}</b> kt</span>` +
      `<span>TAS <b>${g('tas', KT)}</b> kt</span><span>trk <b>${g('trk')}</b>\u00b0</span><span>fuel <b>${g('fuel')}</b> kg</span><span>leg <b>${g('leg_index')}</b></span>`;
    setPlayhead(this.plots, t);
  }

  togglePlay() { this.playing ? this.stop() : this.play(); }
  play() {
    if (!this.h) return;
    this.playing = true; document.getElementById('tl-play').innerHTML = '&#10074;&#10074;';
    if (this.t >= this.h.t[this.h.t.length - 1]) this.seekFrac(0);
    let last = performance.now();
    const step = (now) => {
      if (!this.playing) return;
      const k = Number(document.getElementById('tl-speed').value);
      this.seek(this.t + (now - last) / 1000 * k); last = now;
      if (this.t >= this.h.t[this.h.t.length - 1]) return this.stop();
      this._raf = requestAnimationFrame(step);
    };
    this._raf = requestAnimationFrame(step);
  }
  stop() { this.playing = false; cancelAnimationFrame(this._raf); document.getElementById('tl-play').innerHTML = '&#9654;'; }

  // ---------------------------------------------------------------- run diagnostics
  async showRun(runId, resting) {
    const box = document.getElementById('run-plots');
    for (const u of this.runPlots) u.destroy();
    this.runPlots = []; box.innerHTML = '';
    document.getElementById('run-empty').hidden = !!runId;
    document.getElementById('run-summary').innerHTML = '';
    if (!runId) return;
    const [run, stages, analyses] = await Promise.all([
      api(`/api/runs/${encodeURIComponent(runId)}`), api(`/api/runs/${encodeURIComponent(runId)}/stages`).catch(() => []),
      api(`/api/runs/${encodeURIComponent(runId)}/analyses`).catch(() => [])]);
    const fams = (run.families || []).map((f) => `<tr><td>${esc(f.family)}</td><td>${esc(f.status)}${f.killed_by ? ` (killed by ${esc(f.killed_by)} at stage ${esc(f.last_stage)})` : ''}, mass ${fmt(f.mass, 3)}</td></tr>`).join('');
    const ana = analyses.map((a) => { const r = a.result || {}; if (a.kind === 'diagnostics') return convergenceRows(r); return `<tr><td>${esc(a.kind)}</td><td>${esc(r.verdict || '')} ${esc((r.subset || []).join(', '))} ${esc(r.detail || '')}</td></tr>`; }).join('');
    document.getElementById('run-summary').innerHTML = `<table>
      <tr><td>Run</td><td>${esc(run.id)} ${run.fixture ? '<span class="warn">FIXTURE</span>' : ''}</td></tr>
      <tr><td>Status</td><td>${esc(run.status)} (stage ${esc(run.stage)} / ${esc(run.n_stages)}, ${fmt((run.progress || 0) * 100, 0)} %)</td></tr>
      <tr><td>Message</td><td>${esc(run.message || '')}</td></tr>${fams}${ana}</table>`;
    const P = (title, opts, note) => { const u = linePlot(plotBox(box, title, note), opts); this.runPlots.push(u); };
    if (stages.length) {
      const x = stages.map((s) => s.stage);
      const xv = (u, v) => v.map((i) => (Number.isInteger(i) ? String(i) : ''));
      P('Objective: cumulative log evidence', { x, xvalues: xv, xlabel: 'stage', y: 'log Z', series: [{ label: 'log Z', data: stages.map((s) => s.log_z), color: '#1f5fa8', points: true, width: 2 }] },
        'SMC estimate after each observation stage (runtime stages table).');
      P('Search progress', { x, xvalues: xv, xlabel: 'stage', y: 'particles', y2: 'families', series: [
        { label: 'ESS', data: stages.map((s) => s.ess), color: '#228833' }, { label: 'alive', data: stages.map((s) => s.n_alive), color: '#4477aa' },
        { label: 'families', data: stages.map((s) => s.n_families), color: '#aa3377', scale: 'y2', dash: [4, 3] }] });
    }
    const feats = (resting && resting.features) || [];
    const acc = feats.filter((f) => f.properties.accepted);
    if (feats.length) {
      const hst = histogram(acc.map((f) => f.geometry.coordinates[1]), acc.map((f) => f.properties.weight || 0), 0.5);
      const hrej = histogram(feats.filter((f) => !f.properties.accepted).map((f) => f.geometry.coordinates[1]), feats.filter((f) => !f.properties.accepted).map(() => 1), 0.5);
      if (hst.x.length) P('Resting-location distribution (accepted, weighted)', { x: hst.x, xlabel: 'latitude', y: 'weight', series: [{ label: 'weight / 0.5\u00b0 lat', data: hst.y, color: '#6b46c1', bars: true }] },
        `${acc.length} accepted, ${feats.length - acc.length} rejected resting points (retained trajectories only).`);
      if (hrej.x.length) P('Rejected resting locations', { x: hrej.x, xlabel: 'latitude', y: 'count', series: [{ label: 'count / 0.5\u00b0 lat', data: hrej.y, color: '#9aa0a6', bars: true }] });
    }
    const trajs = await api(`/api/runs/${encodeURIComponent(runId)}/trajectories?limit=2000`).catch(() => []);
    const cx = trajs.map((r) => (r.summary && r.summary.complexity) ?? r.n_legs).filter((v) => v != null);
    if (cx.length) {
      const hc = histogram(cx, cx.map(() => 1), 1);
      P('Complexity of retained trajectories', { x: hc.x.map((v) => v - 0.5), xlabel: 'complexity', y: 'count', series: [{ label: 'trajectories', data: hc.y, color: '#ccbb44', bars: true }] });
    }
  }
}
