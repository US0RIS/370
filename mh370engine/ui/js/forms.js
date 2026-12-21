// Generic form generator for the runtime's experiment JSON schema (draft 2020-12 subset).
// Supports: object/properties/required, additionalProperties maps (rendered as a table when values are flat objects,
// e.g. per-observation constraint modes), enum -> select, boolean, number/integer (min/max), string, nullable types,
// arrays of primitives (comma list), local $ref ($defs / definitions), allOf merge. Anything else falls back to a
// JSON text area so no config key is ever unreachable.
import { esc } from './api.js';

let ROOT = null;
function resolve(s) {
  if (!s) return {};
  if (s.$ref && s.$ref.startsWith('#/')) {
    const tgt = s.$ref.slice(2).split('/').reduce((o, k) => (o ? o[k] : undefined), ROOT) || {};
    const { $ref, ...rest } = s;
    return resolve({ ...tgt, ...rest });
  }
  if (s.allOf) {
    let m = { ...s }; delete m.allOf;
    for (const p of s.allOf.map(resolve)) m = { ...m, ...p, properties: { ...(m.properties || {}), ...(p.properties || {}) }, required: [...(m.required || []), ...(p.required || [])] };
    return m;
  }
  return s;
}
const types = (s) => (Array.isArray(s.type) ? s.type : s.type ? [s.type] : []);
const isPrimitive = (s) => { s = resolve(s); const t = types(s).filter((x) => x !== 'null'); return !!s.enum || ['string', 'number', 'integer', 'boolean'].includes(t[0]); };

function primitive(s, value, id) {
  s = resolve(s);
  const t = types(s), nullable = t.includes('null'), base = t.filter((x) => x !== 'null')[0] || (s.enum ? 'enum' : 'string');
  let el;
  if (s.enum) {
    el = document.createElement('select');
    const opts = (nullable || value == null ? [''] : []).concat(s.enum.filter((v) => v !== null));
    for (const v of opts) { const o = document.createElement('option'); o.value = JSON.stringify(v); o.textContent = v === '' ? '(unset)' : String(v); el.appendChild(o); }
    el.value = JSON.stringify(value ?? (opts.includes(s.default) ? s.default : opts[0]));
    if (value == null && !nullable && s.default === undefined) el.value = JSON.stringify('');
    return { el, get: () => { const v = JSON.parse(el.value || '""'); return v === '' ? undefined : v; } };
  }
  if (base === 'boolean') {
    el = document.createElement('input'); el.type = 'checkbox'; el.checked = !!(value ?? s.default);
    let dirty = false; el.addEventListener('change', () => (dirty = true));
    return { el, get: () => (value === undefined && !dirty ? undefined : el.checked) };  // untouched + unset -> omit (keep preset default)
  }
  el = document.createElement('input');
  if (base === 'number' || base === 'integer') {
    el.type = 'number'; el.step = base === 'integer' ? '1' : 'any';
    if (s.minimum !== undefined) el.min = s.minimum; if (s.maximum !== undefined) el.max = s.maximum;
    el.value = value ?? ''; el.placeholder = s.default !== undefined ? `default ${s.default}` : (nullable ? 'null' : '');
    return { el, get: () => (el.value === '' ? (nullable && value === null ? null : undefined) : base === 'integer' ? parseInt(el.value, 10) : Number(el.value)) };
  }
  el.type = 'text'; el.value = value ?? ''; el.placeholder = s.default !== undefined ? `default ${s.default}` : '';
  if (id) el.id = id;
  return { el, get: () => (el.value === '' ? (nullable && value === null ? null : undefined) : el.value) };
}

function jsonArea(value) {
  const txt = value === undefined ? '' : JSON.stringify(value);
  const long = txt.length > 70;
  const el = document.createElement(long ? 'textarea' : 'input');
  if (long) el.rows = Math.min(8, 2 + Math.floor(txt.length / 90)); else el.type = 'text';
  el.style.width = '100%'; el.style.font = '11px monospace'; el.placeholder = 'JSON (number, list, object or distribution spec)';
  el.value = long ? JSON.stringify(value, null, 1) : txt;
  return { el, get: () => { const t = el.value.trim(); if (!t) return undefined; try { return JSON.parse(t); } catch { throw new Error(`invalid JSON: ${t.slice(0, 60)}`); } } };
}

function jsonCell(value) {
  const el = document.createElement('input'); el.type = 'text'; el.className = 'jcell'; el.style.width = '100%';
  el.value = value === undefined ? '' : JSON.stringify(value); el.placeholder = 'JSON';
  return { el, get: () => { const t = el.value.trim(); if (!t) return undefined; try { return JSON.parse(t); } catch { return t; } } };
}

function arrayTable(s, value, title) {
  // array of objects (e.g. constraints.rules: match / mode / tol_sigma / sigma ...) -> editable table
  const it = resolve(s.items), cols = Object.keys(it.properties || {});
  const fs = document.createElement('fieldset');
  fs.innerHTML = `<legend>${esc(title)}</legend>${s.description ? `<div class="d" style="font-size:11px;color:#5f6670">${esc(s.description)}</div>` : ''}`;
  const tb = document.createElement('table'); tb.className = 'map';
  tb.innerHTML = `<tr>${cols.map((c) => `<th title="${esc(resolve(it.properties[c]).description || '')}">${esc(c)}</th>`).join('')}<th></th></tr>`;
  fs.appendChild(tb);
  const rows = [];
  const addRow = (v) => {
    const tr = document.createElement('tr'); const g = {};
    for (const c of cols) {
      const ps = it.properties[c], td = document.createElement('td');
      const ctl = isPrimitive(ps) ? primitive(ps, v ? v[c] : undefined) : jsonCell(v ? v[c] : undefined);
      g[c] = ctl.get; td.appendChild(ctl.el); tr.appendChild(td);
    }
    const td = document.createElement('td'); const rm = document.createElement('button'); rm.type = 'button'; rm.textContent = '\u2715'; rm.title = 'remove row';
    const row = { tr, g }; rm.onclick = () => { tr.remove(); rows.splice(rows.indexOf(row), 1); };
    td.appendChild(rm); tr.appendChild(td); tb.appendChild(tr); rows.push(row);
  };
  (value || []).forEach(addRow);
  const add = document.createElement('button'); add.type = 'button'; add.textContent = '+ add row'; add.style.marginTop = '4px';
  add.onclick = () => addRow({}); fs.appendChild(add);
  return { el: fs, get: () => { const out = rows.map(({ g }) => { const o = {}; for (const [c, f] of Object.entries(g)) { const v = f(); if (v !== undefined) o[c] = v; } return o; }); return out.length || value !== undefined ? out : undefined; } };
}

function field(label, desc, ctl, req) {
  const d = document.createElement('div'); d.className = 'field';
  d.innerHTML = `<label class="${req ? 'req' : ''}">${esc(label)}</label>`;
  d.appendChild(ctl.el);
  if (desc) { const x = document.createElement('div'); x.className = 'd'; x.textContent = desc; d.appendChild(x); }
  return d;
}

function mapTable(s, value, title) {
  // additionalProperties with flat object values -> table (rows = keys, columns = value properties)
  const vs = resolve(s.additionalProperties);
  const cols = Object.keys(vs.properties || {});
  const fs = document.createElement('fieldset');
  fs.innerHTML = `<legend>${esc(title)}</legend>${s.description ? `<div class="d" style="font-size:11px;color:#5f6670">${esc(s.description)}</div>` : ''}`;
  const tb = document.createElement('table'); tb.className = 'map';
  tb.innerHTML = `<tr><th>key</th>${cols.map((c) => `<th>${esc(c)}</th>`).join('')}</tr>`;
  fs.appendChild(tb);
  const rows = {};
  const addRow = (k, v) => {
    const tr = document.createElement('tr'); const td0 = document.createElement('td'); td0.textContent = k; tr.appendChild(td0);
    const getters = {};
    for (const c of cols) { const td = document.createElement('td'); const p = primitive(vs.properties[c], v ? v[c] : undefined); getters[c] = p.get; td.appendChild(p.el); tr.appendChild(td); }
    tb.appendChild(tr); rows[k] = getters;
  };
  for (const [k, v] of Object.entries(value || {})) addRow(k, v);
  const add = document.createElement('div'); add.style.marginTop = '4px';
  add.innerHTML = '<input type="text" placeholder="new key (e.g. BTO-194102)" style="width:220px"> <button type="button">Add</button>';
  add.querySelector('button').onclick = () => { const k = add.querySelector('input').value.trim(); if (k && !rows[k]) { addRow(k, {}); add.querySelector('input').value = ''; } };
  fs.appendChild(add);
  return { el: fs, get: () => { const o = {}; for (const [k, g] of Object.entries(rows)) { o[k] = {}; for (const [c, f] of Object.entries(g)) { const v = f(); if (v !== undefined) o[k][c] = v; } } return Object.keys(o).length || value !== undefined ? o : undefined; } };
}

function node(s, value, title, req) {
  s = resolve(s);
  const t = types(s);
  if (isPrimitive(s)) return { row: true, ...primitive(s, value) };
  if (t.includes('array') && s.items && isPrimitive(s.items)) {
    const it = resolve(s.items), num = ['number', 'integer'].includes(types(it)[0]);
    const el = document.createElement('input'); el.type = 'text'; el.value = (value || []).join(', '); el.placeholder = 'comma-separated';
    return { row: true, el, get: () => (el.value.trim() === '' ? (value === undefined ? undefined : []) : el.value.split(',').map((x) => x.trim()).filter(Boolean).map((x) => (num ? Number(x) : x))) };
  }
  if (t.includes('array') && s.items && resolve(s.items).properties) return arrayTable(s, value, title);
  if ((t.includes('object') || s.properties) && !s.oneOf && !s.anyOf) {
    const props = s.properties || {};
    if (!Object.keys(props).length && !(s.additionalProperties && typeof s.additionalProperties === 'object' && resolve(s.additionalProperties).properties))
      return { row: true, ...jsonArea(value) };
    if (!Object.keys(props).length && s.additionalProperties && typeof s.additionalProperties === 'object') {
      const ap = resolve(s.additionalProperties);
      if (ap.properties && Object.values(ap.properties).every(isPrimitive)) return mapTable(s, value, title);
    }
    const fs = document.createElement('fieldset');
    if (title) fs.innerHTML = `<legend>${esc(title)}</legend>`;
    if (s.description && title) { const d = document.createElement('div'); d.style.cssText = 'font-size:11px;color:#5f6670'; d.textContent = s.description; fs.appendChild(d); }
    const getters = {}, reqd = new Set(s.required || []);
    for (const [k, ps] of Object.entries(props)) {
      const n = node(ps, value ? value[k] : undefined, k, reqd.has(k));
      getters[k] = n.get;
      fs.appendChild(n.row ? field(k, resolve(ps).description, n, reqd.has(k)) : n.el);
    }
    const extra = Object.keys(value || {}).filter((k) => !(k in props));
    let extraGet = null;
    if (extra.length && s.additionalProperties !== false) {
      const ex = {}; extra.forEach((k) => (ex[k] = value[k]));
      const j = jsonArea(ex); fs.appendChild(field('(other keys)', 'keys not described by the schema, as JSON', j)); extraGet = j.get;
    }
    return { el: fs, get: () => {
      const o = {}; for (const [k, g] of Object.entries(getters)) { const v = g(); if (v !== undefined) o[k] = v; }
      if (extraGet) Object.assign(o, extraGet() || {});
      return Object.keys(o).length || value !== undefined || !title ? o : undefined;  // omit untouched empty sections
    } };
  }
  return { row: true, ...jsonArea(value) };
}

export function buildForm(container, schema, value) {
  ROOT = schema; container.innerHTML = '';
  const n = node(schema, value || {}, null, false);
  container.appendChild(n.el);
  return { getValue: n.get };
}
