// Visual convention for the four evidence classes (documented in docs/engine/UI.md).
//   observed    : solid lines, opaque filled markers, plain translucent fills
//   inferred    : dashed lines, hollow-ish markers, hatched or lighter fills
//   modelled    : thin solid lines in family colours, ring markers (engine / experiment output)
//   speculative : dotted lines, low opacity, dotted outlines, no fill emphasis
export const EVIDENCE = {
  observed:    { dash: null,     lineOpacity: 1.0,  fillMul: 1.0,  label: 'Observed evidence', short: 'measured or documented directly' },
  inferred:    { dash: [4, 3],   lineOpacity: 0.9,  fillMul: 0.75, label: 'Inferred state / region', short: 'derived, with stated uncertainty' },
  modelled:    { dash: null,     lineOpacity: 0.8,  fillMul: 0.6,  label: 'Modelled trajectory', short: 'trajectory-model output' },
  speculative: { dash: [1, 2],   lineOpacity: 0.7,  fillMul: 0.45, label: 'Speculative hypothesis', short: 'conditional / unverified' },
};
export const EV_ORDER = ['observed', 'inferred', 'modelled', 'speculative'];

// colour-blind-safe categorical palette for trajectory families (stable assignment by sorted family name)
export const FAMILY_PALETTE = ['#4477aa', '#ee6677', '#228833', '#ccbb44', '#66ccee', '#aa3377', '#ee8866', '#44bb99',
  '#9970ab', '#bbbbbb', '#1b7837', '#762a83'];
export function familyColors(families) {
  const f = [...new Set(families.map(String))].sort();
  const m = {}; f.forEach((k, i) => (m[k] = FAMILY_PALETTE[i % FAMILY_PALETTE.length]));
  return m;
}
export function matchExpr(prop, map, fallback = '#888') {
  const e = ['match', ['to-string', ['get', prop]]];
  for (const [k, v] of Object.entries(map)) e.push(k, v);
  e.push(fallback);
  return Object.keys(map).length ? e : fallback;
}

// SVG swatch for the evidence legend
export function evidenceSwatch(cls) {
  const c = { observed: '#1f2328', inferred: '#5f6670', modelled: '#6b46c1', speculative: '#b7791f' }[cls];
  const dash = { observed: '', inferred: 'stroke-dasharray="5 3"', modelled: '', speculative: 'stroke-dasharray="1.5 2.5"' }[cls];
  const mk = {
    observed: `<circle cx="38" cy="7" r="4" fill="${c}"/>`,
    inferred: `<circle cx="38" cy="7" r="4" fill="${c}" fill-opacity=".35" stroke="${c}" stroke-dasharray="2 1.5"/>`,
    modelled: `<circle cx="38" cy="7" r="4" fill="none" stroke="${c}" stroke-width="1.6"/>`,
    speculative: `<circle cx="38" cy="7" r="3.5" fill="none" stroke="${c}" stroke-dasharray="1 1.5"/>`,
  }[cls];
  return `<svg class="evsw" viewBox="0 0 46 14"><line x1="2" y1="7" x2="30" y2="7" stroke="${c}" stroke-width="${cls === 'modelled' ? 1.6 : 2}" ${dash} stroke-linecap="round"/>${mk}</svg>`;
}

// hatch pattern image (for inferred polygons with style.pattern = 'hatch')
export function hatchImage(color, size = 8) {
  const c = document.createElement('canvas'); c.width = c.height = size;
  const g = c.getContext('2d');
  g.strokeStyle = color; g.globalAlpha = 0.75; g.lineWidth = 1.2;
  g.beginPath(); g.moveTo(0, size); g.lineTo(size, 0); g.moveTo(-size / 2, size / 2); g.lineTo(size / 2, -size / 2);
  g.moveTo(size / 2, size * 1.5); g.lineTo(size * 1.5, size / 2); g.stroke();
  const d = g.getImageData(0, 0, size, size);
  return { width: size, height: size, data: new Uint8Array(d.data.buffer) };
}
