// Application wiring: runtime status, layer panel, experiment/run selection, live feed, config editor, import/export.
import { api, post, put, liveSocket, esc, fmtT, toast } from './api.js';
import { MapView } from './map.js';
import { Inspector } from './inspector.js';
import { buildForm } from './forms.js';
import { EV_ORDER, EVIDENCE, evidenceSwatch, familyColors } from './style.js';

const S = { info: null, layers: [], runId: null, expId: null, experiments: [], loaded: {}, resting: null, form: null };
const $ = (id) => document.getElementById(id);
const GROUP_ORDER = ['Search coverage', 'Evidence', 'Models', 'Engine results', 'Imported'];
window.__mh370 = S; // for tests / debugging

const mv = new MapView($('map'), { onTrajClick: (id) => openTraj(id) });
const insp = new Inspector(mv);

async function openTraj(id) {
  if (!S.runId) return;
  try { await insp.openTrajectory(S.runId, id); } catch (e) { toast(`trajectory: ${e.message}`, true); }
}

// ------------------------------------------------------------------ runtime status
function renderRuntime(info) {
  const rt = info.runtime, chip = $('runtime-chip');
  chip.className = `chip ${rt.mode}`;
  chip.textContent = { engine: 'engine connected', unavailable: 'engine runtime unavailable', fixture: 'FIXTURE (dev only)' }[rt.mode] || rt.mode;
  chip.title = rt.message || '';
  if (rt.mode === 'engine' && rt.data_ready === false) {
    chip.textContent = 'engine: data missing'; chip.className = 'chip unavailable';
    chip.title = rt.data_message || '';
  }
  $('fixture-banner').hidden = !rt.fixture;
  const ul = $('evidence-legend');
  ul.innerHTML = EV_ORDER.map((c) => `<li title="${esc(info.evidence_classes[c] || '')}">${evidenceSwatch(c)}<span><b>${esc(EVIDENCE[c].label)}</b><small>${esc(EVIDENCE[c].short)}</small></span></li>`).join('');
}

// ------------------------------------------------------------------ layers
function legendFor(def) {
  const st = def.style || {}, c = st.color || '#444';
  switch (st.kind) {
    case 'arcs': return `<span><i style="background:${c};height:2px"></i>iso-BTO arc</span><span><i style="background:${c};opacity:.25"></i>\u00b12\u03c3 band</span><span><i style="background:${c};height:3px"></i>7th arc</span>`;
    case 'viirs': return `<span><i style="background:${c};border-radius:50%"></i>pixel as imaged</span><span><i style="border:1px dashed ${c}"></i>parallax / FL250-450 region</span>`;
    case 'debris': return `<span><i style="background:${c};border-radius:50%"></i>confirmed / almost certain / highly likely</span><span><i style="border:1.4px solid ${c};border-radius:50%"></i>other / unconfirmed</span>`;
    case 'family_lines': return '<span><i style="background:#4477aa;height:2px"></i>accepted (colour = family)</span><span><i style="border-top:1px dashed #9aa0a6"></i>rejected</span>';
    case 'resting': return '<span><i style="background:#4477aa;border-radius:50%"></i>accepted</span><span><i style="border:1px solid #7a7f85;border-radius:50%"></i>rejected</span>';
    case 'heatmap': return '<span><i style="background:linear-gradient(90deg,#fde0c5,#f59e72,#e24c5a,#7a0177)"></i>weighted density of accepted resting points</span>';
    case 'particles': return '<span><i style="background:#4477aa;border-radius:50%;opacity:.6"></i>particle (opacity = weight)</span>';
    case 'line+circle': return `<span><i style="background:${c};height:2px"></i>ADS-B (observed)</span><span><i style="border-top:2px dashed ${c}"></i>radar track (inferred)</span>`;
    default: return `<span><i style="background:${st.kind === 'outline' ? 'transparent' : c + '80'};border:1.5px ${def.evidence === 'observed' ? 'solid' : def.evidence === 'inferred' ? 'dashed' : 'dotted'} ${c}"></i>${esc(def.legend || '')}</span>`;
  }
}

function layerUrl(def) { return def.scope === 'run' ? (S.runId ? def.url.replace('{run_id}', encodeURIComponent(S.runId)) : null) : def.url; }

async function loadLayer(def, force = false) {
  const url = layerUrl(def);
  if (!url) { mv.setData(def.id, null); return; }
  if (S.loaded[def.id] === url && !force) return;
  S.loaded[def.id] = url;
  try {
    const d = await api(url);
    if (def.id === 'resting' || def.id === 'density') {
      const maxw = Math.max(1e-12, ...d.features.map((f) => f.properties.weight || 0));
      d.features.forEach((f) => (f.properties.wn = (f.properties.weight || 0) / maxw));
      if (def.id === 'resting') S.resting = d;
    }
    if (def.id === 'candidates') mv.setFamilyColors(familyColors(d.features.map((f) => f.properties.family)));
    mv.setData(def.id, d);
    const row = document.querySelector(`.layer[data-id="${CSS.escape(def.id)}"] .note`);
    if (row) row.textContent = d.features.length ? '' : (def.scope === 'run' ? 'no features for this run yet' : 'no features');
  } catch (e) {
    S.loaded[def.id] = null;
    const row = document.querySelector(`.layer[data-id="${CSS.escape(def.id)}"] .note`);
    if (row) row.textContent = e.status === 503 ? 'engine runtime unavailable' : `failed: ${e.message}`;
  }
}

function renderLayerPanel() {
  const box = $('layer-list'); box.innerHTML = '';
  const groups = {};
  for (const d of S.layers) (groups[d.group] ||= []).push(d);
  const order = [...GROUP_ORDER, ...Object.keys(groups).filter((g) => !GROUP_ORDER.includes(g))];
  for (const g of order.filter((g) => groups[g])) {
    const sec = document.createElement('div'); sec.className = 'lgroup'; sec.innerHTML = `<h3>${esc(g)}</h3>`;
    for (const def of groups[g]) {
      const el = document.createElement('div'); el.className = 'layer'; el.dataset.id = def.id;
      el.innerHTML = `<div class="row"><label><input type="checkbox" ${mv.layers[def.id]?.visible ? 'checked' : ''}><span class="t" title="${esc(def.title)}">${esc(def.title)}</span></label>
        <span class="badge ${esc(def.evidence)}" title="${esc(S.info.evidence_classes[def.evidence] || '')}">${esc(def.evidence)}</span></div>
        <div class="lrow"><div class="legend">${legendFor(def)}</div><input type="range" min="0" max="100" value="${Math.round((mv.layers[def.id]?.opacity ?? 1) * 100)}" title="opacity" aria-label="opacity ${esc(def.title)}"></div>
        <div class="note"></div>`;
      el.querySelector('input[type=checkbox]').addEventListener('change', (e) => {
        mv.setVisible(def.id, e.target.checked);
        if (e.target.checked) loadLayer(def);
      });
      el.querySelector('input[type=range]').addEventListener('input', (e) => mv.setOpacity(def.id, e.target.value / 100));
      if (def.id === 'bto_arcs') {
        const alt = document.createElement('div'); alt.className = 'sub';
        alt.innerHTML = '<small>arc altitude</small><select aria-label="arc altitude"><option value="">FL350, 7th arc at sea level</option><option value="0">sea level</option><option value="20000">20,000 ft</option><option value="35000">35,000 ft</option><option value="40000">40,000 ft</option></select>';
        alt.querySelector('select').addEventListener('change', (e) => { def.url = '/api/layers/bto_arcs' + (e.target.value ? `?alt_ft=${e.target.value}` : ''); loadLayer(def, true); });
        el.appendChild(alt);
      }
      if (def.id.startsWith('import:')) {
        const rm = document.createElement('button'); rm.className = 'link'; rm.textContent = 'remove';
        rm.onclick = async () => { await api(def.url, { method: 'DELETE' }); mv.removeLayer(def.id); S.layers = S.layers.filter((x) => x.id !== def.id); renderLayerPanel(); };
        el.querySelector('.row').appendChild(rm);
      }
      sec.appendChild(el);
    }
    box.appendChild(sec);
  }
}

async function initLayers() {
  S.layers = await api('/api/layers');
  const order = (d) => GROUP_ORDER.indexOf(d.group) + (d.id === 'search_current' ? 0.5 : 0);
  for (const def of [...S.layers].sort((a, b) => order(a) - order(b))) mv.addLayer(def, null);
  renderLayerPanel();
  await Promise.all(S.layers.filter((d) => d.visible).map((d) => loadLayer(d)));
}

function basemapPanel() {
  const b = $('basemap-opts');
  b.innerHTML = `<label><input type="checkbox" id="bm-grat" checked> graticule (5\u00b0)</label>` +
    (mv.bathyMeta ? `<label><input type="checkbox" id="bm-bathy" checked> bathymetry hillshade (AusSeabed, survey corridor only)</label>
      <label>hillshade opacity <input type="range" id="bm-bathy-op" min="0" max="100" value="40"></label>` : '<div>Bathymetry hillshade not installed (run scripts/fetch_basemap.py).</div>') +
    '<div style="color:#5f6670">Land/coast: Natural Earth 1:50m. No global bathymetry (GEBCO/ETOPO not reachable when built).</div>';
  $('bm-grat').onchange = (e) => mv.setBasemap({ graticule: e.target.checked });
  if (mv.bathyMeta) {
    $('bm-bathy').onchange = (e) => mv.setBasemap({ bathy: e.target.checked });
    $('bm-bathy-op').oninput = (e) => mv.setBasemap({ bathyOpacity: e.target.value / 100 });
  }
  $('btn-basemap').onclick = () => (b.hidden = !b.hidden);
}

// ------------------------------------------------------------------ experiments / runs
async function refreshExperiments() {
  if (S.info.runtime.mode === 'unavailable') { setControls(); return; }
  try { S.experiments = await api('/api/experiments'); } catch (e) { toast(e.message, true); return; }
  const es = $('exp-select'), cur = S.expId;
  es.innerHTML = '<option value="">(none)</option>' + S.experiments.map((e) => `<option value="${esc(e.id)}">${esc(e.name || e.id)}${e.preset ? ` [${esc(e.preset)}]` : ''}</option>`).join('');
  if (cur && S.experiments.some((e) => String(e.id) === String(cur))) es.value = cur;
  else if (!cur && S.experiments.length) { es.value = S.experiments[S.experiments.length - 1].id; }
  selectExperiment(es.value, false);
}

function selectExperiment(id, autoRun = true) {
  S.expId = id || null;
  const e = S.experiments.find((x) => String(x.id) === String(id));
  const rs = $('run-select'), runs = e ? e.runs : [];
  rs.innerHTML = '<option value="">(none)</option>' + runs.map((r) => `<option value="${esc(r.id)}">${esc(r.label || r.id)} - ${esc(r.status)}</option>`).join('');
  const keep = runs.some((r) => String(r.id) === String(S.runId));
  rs.value = keep ? S.runId : (runs[0] ? runs[0].id : '');
  if (!keep || autoRun) selectRun(rs.value);
}

async function selectRun(id) {
  S.runId = id || null; S.resting = null;
  live.subscribe(S.runId);
  for (const def of S.layers.filter((d) => d.scope === 'run')) { S.loaded[def.id] = null; await loadLayer(def); }
  setControls();
  insp.showRun(S.runId, S.resting).catch((e) => toast(`run diagnostics: ${e.message}`, true));
}

function runRow() { for (const e of S.experiments) for (const r of e.runs || []) if (String(r.id) === String(S.runId)) return r; return null; }

function setControls(run = runRow()) {
  const st = run ? run.status : null, ok = !!run && S.info.runtime.mode !== 'unavailable';
  $('btn-start').disabled = !ok || !['queued', 'paused', 'stopped', 'failed'].includes(st);
  $('btn-pause').disabled = !ok || st !== 'running';
  $('btn-resume').disabled = !ok || !['paused', 'stopped', 'failed'].includes(st);
  $('btn-stop').disabled = !ok || !['running', 'paused', 'queued'].includes(st);
  const p = run ? (run.progress || 0) : 0;
  $('progress').querySelector('.bar').style.width = `${Math.round(p * 100)}%`;
  $('progress').querySelector('.txt').textContent = run ? `${st} ${Math.round(p * 100)}% (stage ${run.stage ?? '-'}/${run.n_stages ?? '-'})` : (S.info.runtime.mode === 'unavailable' ? 'no runtime' : '-');
  $('btn-config').disabled = S.info.runtime.mode === 'unavailable';
}

async function control(action) {
  if (!S.runId) return;
  try { await post(`/api/runs/${encodeURIComponent(S.runId)}/${action}`); toast(`${action} sent to run ${S.runId}`); await refreshExperiments(); }
  catch (e) { toast(`${action}: ${e.message}`, true); }
}

// ------------------------------------------------------------------ live feed
const MAX_LOG = 400;
function logEvent(e) {
  const ul = $('event-log'), li = document.createElement('li');
  li.className = e.level || '';
  const p = e.payload || {};
  const brief = e.type === 'stage' ? `stage ${p.stage} ${p.label || ''} ESS ${p.ess} alive ${p.n_alive} families ${p.n_families}`
    : e.type === 'progress' ? `${Math.round((p.progress || 0) * 100)}% stage ${p.stage}/${p.n_stages}`
      : JSON.stringify(p).slice(0, 160);
  li.textContent = `#${e.id} ${new Date((e.ts || 0) * 1000).toISOString().slice(11, 19)} ${e.run_id ?? ''} ${e.type}: ${brief}`;
  ul.prepend(li);
  while (ul.children.length > MAX_LOG) ul.lastChild.remove();
}

let refreshTimer = null;
const live = liveSocket((m) => {
  if (m.type === 'event') {
    logEvent(m.event);
    const t = m.event.type;
    if (['stage', 'discovery', 'family_died', 'status', 'verdict'].includes(t) && String(m.event.run_id) === String(S.runId)) {
      clearTimeout(refreshTimer);
      refreshTimer = setTimeout(() => {
        for (const def of S.layers.filter((d) => d.scope === 'run' && d.id !== 'particles')) loadLayer(def, true);
        insp.showRun(S.runId, S.resting).catch(() => {});
      }, 1500);
    }
  } else if (m.type === 'particles' && String(m.run_id) === String(S.runId)) {
    mv.setData('particles', m.geojson);
  } else if (m.type === 'status' && m.run) {
    for (const e of S.experiments) for (const r of e.runs || []) if (String(r.id) === String(m.run.id)) Object.assign(r, m.run);
    setControls();
  }
}, (state) => { $('runtime-chip').style.outline = state === 'open' ? '' : '1px solid #c53030'; });

// ------------------------------------------------------------------ config editor
async function openConfig() {
  const dlg = $('config-dlg');
  let schema;
  try { schema = await api('/api/schema'); } catch (e) { toast(`schema: ${e.message}`, true); return; }
  S.schema = schema;
  const [presets, drafts] = await Promise.all([api('/api/presets').catch(() => []), api('/api/drafts').catch(() => [])]);
  $('cfg-preset').innerHTML = '<option value="">(preset)</option>' + presets.map((p) => `<option value="${esc(p.id)}">${esc(p.id)}: ${esc(p.name || '')}</option>`).join('');
  $('cfg-draft').innerHTML = '<option value="">(saved draft)</option>' + drafts.map((d) => `<option value="${esc(d.id)}">${esc(d.name)} (${esc(d.updated || '')})</option>`).join('');
  $('cfg-exp').innerHTML = '<option value="">(existing experiment)</option>' + S.experiments.map((e) => `<option value="${esc(e.id)}">${esc(e.name || e.id)}</option>`).join('');
  const cur = S.experiments.find((e) => String(e.id) === String(S.expId));
  setForm(cur && cur.config ? cur.config : {});
  S.draftId = null;
  $('cfg-errors').textContent = '';
  dlg.showModal();
}
function setForm(cfg) {
  S.form = buildForm($('cfg-form'), S.schema, cfg);
  $('cfg-raw').value = JSON.stringify(cfg, null, 1);
}
function formValue() {
  const raw = $('cfg-raw');
  if (raw.dataset.dirty === '1') { raw.dataset.dirty = ''; const v = JSON.parse(raw.value); setForm(v); return v; }
  const v = S.form.getValue(); raw.value = JSON.stringify(v, null, 1); return v;
}
function showErrors(errs) {
  const e = $('cfg-errors');
  e.className = 'errors' + (errs.length ? '' : ' ok');
  e.textContent = errs.length ? errs.join('\n') : 'Valid (runtime validator).';
}
function wireConfig() {
  $('btn-config').onclick = openConfig;
  $('cfg-raw').addEventListener('input', () => ($('cfg-raw').dataset.dirty = '1'));
  $('cfg-preset').onchange = async (e) => { if (e.target.value) setForm(await api(`/api/presets/${encodeURIComponent(e.target.value)}`)); };
  $('cfg-draft').onchange = async (e) => { if (e.target.value) { const d = await api(`/api/drafts/${encodeURIComponent(e.target.value)}`); S.draftId = d.id; setForm(d.config); showErrors(d.errors || []); } };
  $('cfg-exp').onchange = (e) => { const x = S.experiments.find((y) => String(y.id) === e.target.value); if (x) setForm(x.config || {}); };
  $('cfg-validate').onclick = async () => { try { showErrors((await post('/api/validate', { config: formValue() })).errors); } catch (e) { showErrors([e.message]); } };
  $('cfg-save').onclick = async () => {
    try { const cfg = formValue(); const d = S.draftId ? await put(`/api/drafts/${S.draftId}`, { config: cfg }) : await post('/api/drafts', { config: cfg }); S.draftId = d.id; showErrors(d.errors || []); toast(`draft ${d.id} saved`); }
    catch (e) { showErrors([e.message]); }
  };
  $('cfg-launch').onclick = async () => {
    try { const r = await post('/api/experiments', { config: formValue() }); toast(`launched runs: ${r.run_ids.join(', ')}`); $('config-dlg').close(); await refreshExperiments(); }
    catch (e) { showErrors([e.message]); }
  };
}

// ------------------------------------------------------------------ import / export
function wireIO() {
  $('btn-import').onclick = () => $('file-import').click();
  $('file-import').onchange = async (e) => {
    const f = e.target.files[0]; if (!f) return;
    const fd = new FormData(); fd.append('file', f);
    try {
      const r = await api(`/api/geojson/import?name=${encodeURIComponent(f.name)}`, { method: 'POST', body: fd });
      S.layers = await api('/api/layers');
      const def = S.layers.find((d) => d.id === r.id);
      mv.addLayer(def, null); renderLayerPanel(); await loadLayer(def, true);
      toast(`imported ${r.features} features (styled as speculative unless they carry an evidence property)`);
    } catch (err) { toast(`import: ${err.message}`, true); }
    e.target.value = '';
  };
  $('btn-export').onclick = () => {
    const vis = S.layers.filter((d) => mv.layers[d.id]?.visible && d.id !== 'density').map((d) => d.id);
    const q = new URLSearchParams({ layers: vis.join(',') }); if (S.runId) q.set('run_id', S.runId);
    const a = document.createElement('a'); a.href = `/api/export/geojson?${q}`; a.download = 'mh370_export.geojson'; a.click();
  };
}

// ------------------------------------------------------------------ boot
async function boot() {
  S.info = await api('/api/info');
  renderRuntime(S.info);
  await mv.init();
  window.__mh370_map = mv.map; window.__mh370_open = openTraj; // test hooks
  basemapPanel();
  await initLayers();
  $('exp-select').onchange = (e) => selectExperiment(e.target.value);
  $('run-select').onchange = (e) => selectRun(e.target.value);
  for (const a of ['start', 'pause', 'resume', 'stop']) $(`btn-${a}`).onclick = () => control(a);
  $('btn-measure').onclick = () => mv.toggleMeasure();
  $('btn-home').onclick = () => mv.fitHome();
  wireConfig(); wireIO();
  setControls();
  await refreshExperiments();
  setInterval(() => { if (S.info.runtime.mode !== 'unavailable') refreshExperiments(); }, 15000);
  document.body.dataset.ready = '1';
}
boot().catch((e) => { console.error(e); toast(`startup failed: ${e.message}`, true, 15000); document.body.dataset.ready = 'error'; });
