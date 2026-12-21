// Map view: offline basemap, generic evidence-aware layer rendering, popups, measuring, coordinate readout.
import * as maplibregl from '../vendor/maplibre-gl/maplibre-gl.mjs';
import { EVIDENCE, EV_ORDER, hatchImage, matchExpr } from './style.js';
import { esc, fmtT } from './api.js';

const POLY = ['in', ['geometry-type'], ['literal', ['Polygon', 'MultiPolygon']]];
const LINE = ['in', ['geometry-type'], ['literal', ['LineString', 'MultiLineString']]];
const PT = ['in', ['geometry-type'], ['literal', ['Point', 'MultiPoint']]];
const EMPTY = { type: 'FeatureCollection', features: [] };
export const HOME = [[74, -46], [112, 12]];

function graticule(step = 5) {
  const f = [];
  for (let lon = -180; lon <= 180; lon += step) f.push({ type: 'Feature', properties: { major: lon % 10 === 0 }, geometry: { type: 'LineString', coordinates: Array.from({ length: 33 }, (_, i) => [lon, -80 + i * 5]) } });
  for (let lat = -80; lat <= 80; lat += step) f.push({ type: 'Feature', properties: { major: lat % 10 === 0 }, geometry: { type: 'LineString', coordinates: Array.from({ length: 73 }, (_, i) => [-180 + i * 5, lat]) } });
  return { type: 'FeatureCollection', features: f };
}

export function haversine(a, b) {
  const R = 6371.0088, r = Math.PI / 180;
  const dp = (b[1] - a[1]) * r, dl = (b[0] - a[0]) * r;
  const h = Math.sin(dp / 2) ** 2 + Math.cos(a[1] * r) * Math.cos(b[1] * r) * Math.sin(dl / 2) ** 2;
  return 2 * R * Math.asin(Math.min(1, Math.sqrt(h)));
}
function bearing(a, b) {
  const r = Math.PI / 180;
  const y = Math.sin((b[0] - a[0]) * r) * Math.cos(b[1] * r);
  const x = Math.cos(a[1] * r) * Math.sin(b[1] * r) - Math.sin(a[1] * r) * Math.cos(b[1] * r) * Math.cos((b[0] - a[0]) * r);
  return (Math.atan2(y, x) / r + 360) % 360;
}
const dms = (v, pos, neg) => { const a = Math.abs(v), d = Math.floor(a), m = (a - d) * 60; return `${d}\u00b0${m.toFixed(2).padStart(5, '0')}'${v >= 0 ? pos : neg}`; };

export class MapView {
  constructor(el, { onTrajClick } = {}) {
    this.el = el; this.onTrajClick = onTrajClick; this.layers = {}; this.measuring = false; this.mpts = [];
    this.familyMap = {};
  }

  async init() {
    let bathy = null;
    try { const r = await fetch('basemap/bathy_hillshade.json'); if (r.ok) bathy = await r.json(); } catch (e) { /* optional */ }
    this.bathyMeta = bathy;
    const sources = {
      land: { type: 'geojson', data: 'basemap/ne_50m_land.geojson' },
      coast: { type: 'geojson', data: 'basemap/ne_50m_coastline.geojson' },
      grat: { type: 'geojson', data: graticule() },
    };
    const layers = [{ id: 'bg', type: 'background', paint: { 'background-color': '#dde7ee' } }];
    if (bathy) {
      sources.bathy = { type: 'image', url: 'basemap/bathy_hillshade.png', coordinates: bathy.coordinates };
      layers.push({ id: 'bathy', type: 'raster', source: 'bathy', paint: { 'raster-opacity': 0.4, 'raster-fade-duration': 0 } });
    }
    layers.push(
      { id: 'grat', type: 'line', source: 'grat', paint: { 'line-color': '#b9c8d3', 'line-width': ['case', ['get', 'major'], 0.7, 0.35] } },
      { id: 'land', type: 'fill', source: 'land', paint: { 'fill-color': '#f2f0ea' } },
      { id: 'coast', type: 'line', source: 'coast', paint: { 'line-color': '#7d858c', 'line-width': 0.6 } },
    );
    this.map = new maplibregl.Map({
      container: this.el, style: { version: 8, sources, layers }, bounds: HOME, attributionControl: false,
      maxZoom: 14, dragRotate: false, pitchWithRotate: false, preserveDrawingBuffer: true,
    });
    this.map.addControl(new maplibregl.NavigationControl({ showCompass: false }), 'top-right');
    this.map.addControl(new maplibregl.ScaleControl({ unit: 'metric' }), 'bottom-left');
    this.map.addControl(new maplibregl.AttributionControl({ compact: true, customAttribution: 'Natural Earth (public domain); bathymetry: Geoscience Australia AusSeabed (CC BY 4.0)' }), 'bottom-right');
    this.map.doubleClickZoom.disable();
    await new Promise((res) => this.map.on('load', res));
    this.map.addSource('hl', { type: 'geojson', data: EMPTY });
    this.map.addSource('playhead', { type: 'geojson', data: EMPTY });
    this.map.addSource('measure', { type: 'geojson', data: EMPTY });
    this.map.addLayer({ id: 'hl-casing', type: 'line', source: 'hl', paint: { 'line-color': '#fff', 'line-width': 6, 'line-opacity': 0.9 } });
    this.map.addLayer({ id: 'hl-line', type: 'line', source: 'hl', paint: { 'line-color': '#111', 'line-width': 2.6 } });
    this.map.addLayer({ id: 'playhead', type: 'circle', source: 'playhead', paint: { 'circle-radius': 7, 'circle-color': '#ffcc00', 'circle-stroke-color': '#111', 'circle-stroke-width': 2 } });
    this.map.addLayer({ id: 'measure-line', type: 'line', source: 'measure', filter: LINE, paint: { 'line-color': '#d00', 'line-width': 2, 'line-dasharray': [2, 1] } });
    this.map.addLayer({ id: 'measure-pt', type: 'circle', source: 'measure', filter: PT, paint: { 'circle-radius': 4, 'circle-color': '#fff', 'circle-stroke-color': '#d00', 'circle-stroke-width': 2 } });
    this._wire();
  }

  // -------------------------------------------------------------- generic layers
  _hatch(id, color) {
    const name = `hatch-${id}`;
    if (!this.map.hasImage(name)) this.map.addImage(name, hatchImage(color));
    return name;
  }

  _add(entry, spec) {
    this.map.addLayer({ ...spec, layout: { ...(spec.layout || {}), visibility: entry.visible ? 'visible' : 'none' } }, 'hl-casing');
    entry.sub.push(spec.id);
    const base = {};
    for (const k of ['line-opacity', 'fill-opacity', 'circle-opacity', 'circle-stroke-opacity', 'heatmap-opacity', 'raster-opacity'])
      if (spec.paint && k in spec.paint) base[k] = spec.paint[k];
    entry.base[spec.id] = base;
  }

  addLayer(def, data) {
    const id = def.id, src = `src-${id}`, st = def.style || {}, color = st.color || '#444';
    if (this.layers[id]) this.removeLayer(id);
    this.map.addSource(src, { type: 'geojson', data: data || EMPTY });
    const entry = this.layers[id] = { def, sub: [], base: {}, visible: !!def.visible, opacity: 1 };
    const kind = st.kind || 'generic';
    const ev = (c) => ['==', ['get', 'evidence'], c];
    if (kind === 'family_lines') {
      this._add(entry, { id: `${id}-rej`, type: 'line', source: src, filter: ['all', LINE, ['!', ['get', 'accepted']]], paint: { 'line-color': '#9aa0a6', 'line-width': 0.8, 'line-opacity': 0.45, 'line-dasharray': [2, 2] } });
      this._add(entry, { id: `${id}-acc`, type: 'line', source: src, filter: ['all', LINE, ['get', 'accepted']], paint: { 'line-color': '#4477aa', 'line-width': st.width || 1.3, 'line-opacity': 0.8 } });
    } else if (kind === 'resting') {
      this._add(entry, { id: `${id}-rej`, type: 'circle', source: src, filter: ['!', ['get', 'accepted']], paint: { 'circle-radius': 3, 'circle-color': '#fff', 'circle-opacity': 0.6, 'circle-stroke-color': '#7a7f85', 'circle-stroke-width': 1, 'circle-stroke-opacity': 0.8 } });
      this._add(entry, { id: `${id}-acc`, type: 'circle', source: src, filter: ['get', 'accepted'], paint: { 'circle-radius': 4.5, 'circle-color': '#4477aa', 'circle-opacity': 0.95, 'circle-stroke-color': '#fff', 'circle-stroke-width': 1.2, 'circle-stroke-opacity': 1 } });
    } else if (kind === 'heatmap') {
      this._add(entry, { id: `${id}-heat`, type: 'heatmap', source: src, filter: ['get', 'accepted'], paint: {
        'heatmap-weight': ['coalesce', ['get', 'wn'], 0.5], 'heatmap-radius': ['interpolate', ['linear'], ['zoom'], 3, 18, 8, 40],
        'heatmap-intensity': 1, 'heatmap-opacity': 0.75,
        'heatmap-color': ['interpolate', ['linear'], ['heatmap-density'], 0, 'rgba(255,255,255,0)', 0.15, '#fde0c5', 0.4, '#f59e72', 0.7, '#e24c5a', 1, '#7a0177'] } });
    } else if (kind === 'particles') {
      this._add(entry, { id: `${id}-pt`, type: 'circle', source: src, paint: { 'circle-radius': 2.2, 'circle-color': '#4477aa', 'circle-opacity': ['interpolate', ['linear'], ['get', 'w'], 0, 0.25, 1, 0.9] } });
    } else if (kind === 'debris') {
      this._add(entry, { id: `${id}-pt`, type: 'circle', source: src, paint: {
        'circle-radius': ['case', ['get', 'confirmed'], 5, 3.5], 'circle-color': ['case', ['get', 'confirmed'], color, '#ffffff'],
        'circle-opacity': 1, 'circle-stroke-color': color, 'circle-stroke-width': 1.4, 'circle-stroke-opacity': 1 } });
    } else {
      for (const c of EV_ORDER) {
        const E = EVIDENCE[c];
        if (kind !== 'line') {
          const fop = (st.opacity ?? 0.3) * E.fillMul;
          const fillPaint = { 'fill-color': color, 'fill-opacity': kind === 'outline' ? 0.04 : fop };
          if (st.pattern === 'hatch') fillPaint['fill-pattern'] = this._hatch(id, color);
          const bandFilter = kind === 'arcs' ? ['==', ['get', 'layer_part'], 'band'] : true;
          this._add(entry, { id: `${id}-fill-${c}`, type: 'fill', source: src, filter: ['all', POLY, ev(c), bandFilter], paint: kind === 'arcs' ? { 'fill-color': color, 'fill-opacity': 0.10 } : fillPaint });
          if (kind !== 'arcs') {
            const op = { 'line-color': color, 'line-width': st.width || (kind === 'outline' ? 1.4 : 0.9), 'line-opacity': E.lineOpacity };
            const dash = kind === 'outline' && c === 'inferred' && st.dash ? st.dash : E.dash;
            if (dash) op['line-dasharray'] = dash;
            this._add(entry, { id: `${id}-outline-${c}`, type: 'line', source: src, filter: ['all', POLY, ev(c)], paint: op });
          }
        }
        const lp = { 'line-color': color, 'line-width': st.width || 1.6, 'line-opacity': E.lineOpacity };
        if (kind === 'arcs') lp['line-width'] = ['case', ['==', ['get', 'obs_id'], 'BTO-001929'], 2.6, ['==', ['get', 'obs_id'], 'BTO-182527'], 1.0, ['==', ['get', 'obs_id'], 'BTO-182805'], 1.0, st.width || 1.4];
        if (E.dash) lp['line-dasharray'] = E.dash;
        this._add(entry, { id: `${id}-line-${c}`, type: 'line', source: src, filter: ['all', LINE, ev(c)], layout: { 'line-cap': c === 'speculative' ? 'round' : 'butt' }, paint: lp });
        const cp = {
          observed: { 'circle-radius': 4.5, 'circle-color': color, 'circle-opacity': 1, 'circle-stroke-color': '#fff', 'circle-stroke-width': 1.2, 'circle-stroke-opacity': 1 },
          inferred: { 'circle-radius': 3.5, 'circle-color': color, 'circle-opacity': 0.35, 'circle-stroke-color': color, 'circle-stroke-width': 1, 'circle-stroke-opacity': 1 },
          modelled: { 'circle-radius': 4, 'circle-color': '#fff', 'circle-opacity': 0.9, 'circle-stroke-color': color, 'circle-stroke-width': 1.6, 'circle-stroke-opacity': 1 },
          speculative: { 'circle-radius': 3.5, 'circle-color': '#fff', 'circle-opacity': 0.4, 'circle-stroke-color': color, 'circle-stroke-width': 1, 'circle-stroke-opacity': 0.7 },
        }[c];
        this._add(entry, { id: `${id}-pt-${c}`, type: 'circle', source: src, filter: ['all', PT, ev(c)], paint: cp });
      }
    }
    this.setOpacity(id, entry.opacity);
    return entry;
  }

  removeLayer(id) {
    const e = this.layers[id]; if (!e) return;
    for (const s of e.sub) if (this.map.getLayer(s)) this.map.removeLayer(s);
    if (this.map.getSource(`src-${id}`)) this.map.removeSource(`src-${id}`);
    delete this.layers[id];
  }

  setData(id, data) {
    const s = this.map.getSource(`src-${id}`);
    if (s) s.setData(data || EMPTY);
  }

  setVisible(id, v) {
    const e = this.layers[id]; if (!e) return;
    e.visible = v;
    for (const s of e.sub) this.map.setLayoutProperty(s, 'visibility', v ? 'visible' : 'none');
  }

  setOpacity(id, k) {
    const e = this.layers[id]; if (!e) return;
    e.opacity = k;
    for (const s of e.sub) for (const [p, v] of Object.entries(e.base[s] || {})) {
      if (typeof v === 'number') this.map.setPaintProperty(s, p, Math.max(0, Math.min(1, v * k)));
      else this.map.setPaintProperty(s, p, ['*', v, k]);
    }
  }

  setBasemap(opt) {
    if ('bathy' in opt && this.map.getLayer('bathy')) this.map.setLayoutProperty('bathy', 'visibility', opt.bathy ? 'visible' : 'none');
    if ('bathyOpacity' in opt && this.map.getLayer('bathy')) this.map.setPaintProperty('bathy', 'raster-opacity', opt.bathyOpacity);
    if ('graticule' in opt) this.map.setLayoutProperty('grat', 'visibility', opt.graticule ? 'visible' : 'none');
  }

  // colour engine layers by family (called when a run's trajectories are loaded)
  setFamilyColors(map) {
    this.familyMap = map;
    const expr = matchExpr('family', map, '#4477aa');
    for (const [id, sub, prop] of [['candidates', 'candidates-acc', 'line-color'], ['resting', 'resting-acc', 'circle-color'], ['particles', 'particles-pt', 'circle-color']])
      if (this.layers[id] && this.map.getLayer(sub)) this.map.setPaintProperty(sub, prop, expr);
  }

  highlight(coords) { this.map.getSource('hl').setData(coords && coords.length > 1 ? { type: 'Feature', properties: {}, geometry: { type: 'LineString', coordinates: coords } } : EMPTY); }
  setPlayhead(lon, lat) { this.map.getSource('playhead').setData(lon == null ? EMPTY : { type: 'Feature', properties: {}, geometry: { type: 'Point', coordinates: [lon, lat] } }); }
  fitHome() { this.map.fitBounds(HOME, { duration: 600 }); }
  fitCoords(coords) {
    if (!coords || !coords.length) return;
    const b = coords.reduce((b, c) => b.extend(c), new maplibregl.LngLatBounds(coords[0], coords[0]));
    this.map.fitBounds(b, { padding: 60, duration: 600, maxZoom: 7 });
  }

  // -------------------------------------------------------------- interaction
  _ourLayers() { return Object.values(this.layers).filter((e) => e.visible).flatMap((e) => e.sub).filter((s) => this.map.getLayer(s)); }

  _wire() {
    const m = this.map, ro = document.getElementById('readout');
    m.on('mousemove', (e) => {
      const { lng, lat } = e.lngLat;
      ro.textContent = `${lat.toFixed(4)}, ${lng.toFixed(4)}   ${dms(lat, 'N', 'S')} ${dms(lng, 'E', 'W')}`;
      if (this.measuring && this.mpts.length) this._drawMeasure([lng, lat]);
      const f = m.queryRenderedFeatures(e.point, { layers: this._ourLayers() });
      m.getCanvas().style.cursor = this.measuring ? 'crosshair' : (f.length ? 'pointer' : '');
    });
    m.on('click', (e) => {
      if (this.measuring) { this.mpts.push([e.lngLat.lng, e.lngLat.lat]); this._drawMeasure(); return; }
      const box = [[e.point.x - 4, e.point.y - 4], [e.point.x + 4, e.point.y + 4]];
      const fs = m.queryRenderedFeatures(box, { layers: this._ourLayers() });
      if (!fs.length) return;
      const t = fs.find((f) => f.properties && f.properties.traj_id);
      if (t && this.onTrajClick) { this.onTrajClick(t.properties.traj_id); return; }
      this._popup(e.lngLat, fs);
    });
    m.on('dblclick', () => { if (this.measuring) this.toggleMeasure(false); });
    window.addEventListener('keydown', (e) => { if (e.key === 'Escape' && this.measuring) this.toggleMeasure(false); });
  }

  _popup(lngLat, fs) {
    const seen = new Set(), rows = [];
    for (const f of fs) {
      const lid = f.layer.id.replace(/-(fill|outline|line|pt|acc|rej|heat)(-\w+)?$/, '');
      const key = lid + '|' + (f.properties.name || f.properties.obs_id || f.id || JSON.stringify(f.properties).slice(0, 60));
      if (seen.has(key)) continue; seen.add(key);
      rows.push({ lid, p: f.properties });
      if (rows.length >= 3) break;
    }
    const skip = new Set(['name', 'evidence', 'source', 'layer_part', 'confidence', 'rule']);
    const html = rows.map(({ lid, p }) => {
      const title = this.layers[lid]?.def.title || lid;
      const kv = Object.entries(p).filter(([k, v]) => !skip.has(k) && v !== null && v !== '' && String(v).length < 300).slice(0, 12)
        .map(([k, v]) => `<tr><td>${esc(k)}</td><td>${esc(k === 't' ? fmtT(+v) + ` (${v} s)` : v)}</td></tr>`).join('');
      return `<h4>${esc(p.name || title)}</h4><div><span class="badge ${esc(p.evidence)}">${esc(p.evidence || '')}</span> <small>${esc(title)}</small></div>
        <table>${kv}</table>${p.source ? `<div class="src">Source: ${esc(p.source)}</div>` : ''}${p.confidence ? `<div class="src">${esc(String(p.confidence).slice(0, 400))}</div>` : ''}`;
    }).join('<hr>');
    new maplibregl.Popup({ maxWidth: '380px' }).setLngLat(lngLat).setHTML(html).addTo(this.map);
  }

  toggleMeasure(on = !this.measuring) {
    this.measuring = on;
    document.getElementById('btn-measure').classList.toggle('active', on);
    const out = document.getElementById('measure-out');
    if (on) { this.mpts = []; out.hidden = false; out.textContent = 'Click to add points; double-click or Esc to finish.'; this._drawMeasure(); }
    else if (this.mpts.length < 2) { out.hidden = true; this.map.getSource('measure').setData(EMPTY); }
  }

  _drawMeasure(cursor) {
    const pts = cursor ? [...this.mpts, cursor] : this.mpts;
    const feats = pts.map((c) => ({ type: 'Feature', properties: {}, geometry: { type: 'Point', coordinates: c } }));
    if (pts.length > 1) feats.push({ type: 'Feature', properties: {}, geometry: { type: 'LineString', coordinates: pts } });
    this.map.getSource('measure').setData({ type: 'FeatureCollection', features: feats });
    if (pts.length > 1) {
      let d = 0; for (let i = 1; i < pts.length; i++) d += haversine(pts[i - 1], pts[i]);
      const last = bearing(pts[pts.length - 2], pts[pts.length - 1]);
      document.getElementById('measure-out').textContent = `${d.toFixed(1)} km  |  ${(d / 1.852).toFixed(1)} NM  |  last leg ${last.toFixed(1)}\u00b0T  (${pts.length - 1} legs, great circle)`;
    }
  }
}
