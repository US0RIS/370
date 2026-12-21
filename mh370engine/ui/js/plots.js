// uPlot helpers (uPlot is loaded as a global from vendor/uplot/uPlot.iife.min.js).
import { fmtT, esc } from './api.js';

const U = () => window.uPlot;

function playheadPlugin() {
  return {
    hooks: {
      draw: (u) => {
        if (u._tl == null) return;
        const x = u.valToPos(u._tl, 'x', true);
        if (!isFinite(x)) return;
        const c = u.ctx; c.save();
        c.strokeStyle = '#d69e00'; c.lineWidth = 2 * devicePixelRatio;
        c.beginPath(); c.moveTo(x, u.bbox.top); c.lineTo(x, u.bbox.top + u.bbox.height); c.stroke(); c.restore();
      },
    },
  };
}

function hlinesPlugin(levels) {
  return {
    hooks: {
      draw: (u) => {
        const c = u.ctx; c.save(); c.setLineDash([4 * devicePixelRatio, 3 * devicePixelRatio]);
        c.strokeStyle = '#c53030'; c.lineWidth = devicePixelRatio;
        for (const v of levels) {
          const y = u.valToPos(v, 'y', true);
          if (!isFinite(y)) continue;
          c.beginPath(); c.moveTo(u.bbox.left, y); c.lineTo(u.bbox.left + u.bbox.width, y); c.stroke();
        }
        c.restore();
      },
    },
  };
}

export function plotBox(parent, title, note) {
  const d = document.createElement('div'); d.className = 'plot';
  d.innerHTML = `<h4>${esc(title)}</h4><div class="pc"></div>${note ? `<div class="pnote">${esc(note)}</div>` : ''}`;
  parent.appendChild(d);
  return d.querySelector('.pc');
}

/**
 * Line / scatter plot.
 * opts: {x: [...], series: [{label, data, color, dash, points:bool, width, scale}], time: bool, y: label, y2: label,
 *        height, hlines: [..], sync: key, xvalues: fn}
 */
export function linePlot(el, opts) {
  const width = Math.max(260, el.clientWidth || el.parentElement.clientWidth || 460);
  const axisX = { stroke: '#5f6670', grid: { stroke: '#eceff2' }, ticks: { stroke: '#dcdfe3' }, size: 34 };
  if (opts.time) axisX.values = (u, v) => v.map((t) => fmtT(t, false));
  if (opts.xvalues) axisX.values = opts.xvalues;
  const ysize = (u, vals) => (vals ? Math.max(36, Math.max(...vals.map((v) => String(v).length)) * 7 + 12) : 36) + (opts.y ? 14 : 0);
  if (opts.xrotate) { axisX.rotate = opts.xrotate; axisX.size = opts.xsize || 64; axisX.space = 12; axisX.incrs = [1]; }
  const axes = [axisX, { stroke: '#5f6670', grid: { stroke: '#eceff2' }, ticks: { stroke: '#dcdfe3' }, label: opts.y, labelSize: 14, size: ysize }];
  const scales = { x: { time: false }, y: opts.yrange ? { range: opts.yrange } : {} };
  if (opts.y2) { axes.push({ side: 1, scale: 'y2', stroke: '#5f6670', grid: { show: false }, label: opts.y2, labelSize: 14, size: ysize }); scales.y2 = {}; }
  const series = [{ label: opts.xlabel || (opts.time ? 'UTC' : 'x'), value: opts.time ? (u, v) => fmtT(v) : undefined }];
  for (const s of opts.series) {
    const ss = { label: s.label, stroke: s.color, width: s.width ?? 1.5, scale: s.scale || 'y', spanGaps: s.spanGaps ?? false,
      value: (u, v) => (v == null ? '-' : (Math.abs(v) >= 100 ? v.toFixed(0) : v.toFixed(2))) };
    if (s.dash) ss.dash = s.dash;
    if (s.points) { ss.paths = () => null; ss.points = { show: true, size: s.size || 6, stroke: s.color, fill: s.fill || s.color, width: 1.5 }; }
    else ss.points = { show: false };
    if (s.bars) { ss.paths = U().paths.bars({ size: [0.7, 40] }); ss.fill = s.fill || s.color; ss.points = { show: false }; }
    if (s.stepped) ss.paths = U().paths.stepped({ align: 1 });
    series.push(ss);
  }
  const plugins = [playheadPlugin()];
  if (opts.hlines) plugins.push(hlinesPlugin(opts.hlines));
  const u = new (U())({
    width, height: opts.height || 150, series, axes, scales, plugins,
    legend: { show: true, live: true }, cursor: opts.sync ? { sync: { key: opts.sync } } : {},
  }, [opts.x, ...opts.series.map((s) => s.data)], el);
  return u;
}

export function setPlayhead(plots, t) { for (const u of plots) { u._tl = t; u.redraw(false, false); } }

// weighted histogram for display (bins of fixed width)
export function histogram(values, weights, width) {
  const v = values.map(Number).filter((x, i) => isFinite(x) && isFinite(weights[i]));
  if (!v.length) return { x: [], y: [] };
  const lo = Math.floor(Math.min(...v) / width) * width, hi = Math.ceil(Math.max(...v) / width) * width + width;
  const n = Math.max(1, Math.round((hi - lo) / width)), y = new Array(n).fill(0);
  values.forEach((x, i) => { x = Number(x); if (isFinite(x) && isFinite(weights[i])) y[Math.min(n - 1, Math.floor((x - lo) / width))] += Number(weights[i]); });
  return { x: y.map((_, i) => lo + (i + 0.5) * width), y };
}
