// driftlet/plot (1.x's src/plot.js, drawing a 2.0 result): a level diagram as an SVG string, with no
// dependencies and no DOM, so it works the same in a page, a Web Worker or Node. Put it in a page
// with `element.innerHTML = bandDiagram(r)`. For your own plotting, `traces()` in the kit gives the
// same lines as data (src/traces.js, whose contract says what each line is).
//
// CONTRACT
//
// - levelChart(tr, opts) draws traces as they are: each line's points at (x, y) mapped linearly onto
//   the frame, so a point's pixel read back through the tick labels is its value; NaN breaks a line.
//   The range is opts.range, else what's drawn in the window fitted and padded (never NaN or ±∞:
//   a range that isn't finite with lo < hi is refused). The axis is titled from tr.energy
//   ('electron energy (eV)' or 'voltage (V)') unless ylabel is given.
// - bandDiagram(r, opts) is levelChart(traces(r, …), …), its options split between the two.
// - Refusals are KitErrors naming the fix; unknown options are refused.
//
// The theme (explained in docs/visualization.md): species voltages V_i are thick solid lines and standard levels
// V°_i thin solid ones, in the species' colour; redox levels are thick dashed lines and their
// standard levels thin dashed ones; φ is thin, dotted and grey. Electrons are steel blue, cations
// (holes too) warm colours, anions cool ones, redox levels blue-violets; each colour follows its
// species; a role's members past its colours repeat them, solid lines dashed. A species drawn with a
// display offset carries a ⌇ mark. A solid line lying on another
// of its weight everywhere in view (E_Fn and E_Fp at equilibrium) is dashed over it, so that
// both colours show. The colours are CSS custom properties (--driftlet-electron,
// --driftlet-cation-1 …, --driftlet-anion-1 …, --driftlet-redox-1 …, --driftlet-ink, …) with light
// and dark defaults of no specificity, so any rule on the page restyles them.

import { TRACES_OPTIONS, padded, traces } from './traces.js';
import { powi } from './pow.js';
import { need, isObj, options } from './kit-error.js';

// Colours by role, light and dark (validated together for colour-vision deficiency; line weight,
// dash and the legend carry identity too). A role with more members than colours cycles, each cycle
// past the first a solid line dashed in turn (CYCLE_DASH), so two members of one colour still differ
// in the legend: electrons have one colour, and a cell's two electrodes' Fermi levels drawn as
// slots 0 and 1 showed two identical swatches (demos/stack.html's close-up, dec6-fixes).
export const THEME = Object.freeze({
  light: { electron: ['#3a74b4'], cation: ['#d1362f', '#c8650f', '#b8417a', '#8a5a12'], anion: ['#11968a', '#0a9bbd', '#2e8b57'], redox: ['#5a4bc6', '#9a3fae', '#3f5fa8'] },
  dark: { electron: ['#5b95d6'], cation: ['#e8584f', '#d0772a', '#d65d95', '#b88a3e'], anion: ['#219c8f', '#2aa5bb', '#3aa874'], redox: ['#8b7ff0', '#a86bc9', '#7a9ae0'] },
});
const ROLES = ['electron', 'cation', 'anion', 'redox'];
const MUTED = { light: '#52514e', dark: '#c3c2b7' }; // (φ's, and lines of no species)

/**
 * The colour of a trace's role and slot (a CSS colour), for drawing other charts in the same
 * colours as the level diagrams.
 * @overload
 * @param {'electron' | 'cation' | 'anion' | 'redox'} role
 * @param {number} slot
 * @param {{ dark?: boolean }} [opts]
 * @returns {string}
 */
/**
 * φ's colour, the muted ink ('neutral': a neutral species' profile, drawn as φ is); its slot, if
 * given, is read and ignored.
 * @overload
 * @param {'phi' | 'neutral'} role
 * @param {number} [slot]
 * @param {{ dark?: boolean }} [opts]
 * @returns {string}
 */
/** @param {any} role @param {any} slot @param {any} [opts] */
export function themeColor(role, slot, { dark = false } = {}) {
  options('themeColor', arguments[2], ['dark']);
  need(typeof dark === 'boolean', `themeColor: dark is true or false, got ${dark}`);
  need(ROLES.includes(role) || role === 'phi' || role === 'neutral', `themeColor: no role '${role}' (${[...ROLES, 'phi', 'neutral'].join(', ')})`);
  need(slot === undefined ? role === 'phi' || role === 'neutral' : Number.isInteger(slot) && slot >= 0, `themeColor: slot must be a whole number ≥ 0, got ${slot}${slot === undefined ? ` (a ${role}'s colour is per slot)` : ''}`);
  if (role === 'phi' || role === 'neutral') return MUTED[dark ? 'dark' : 'light'];
  const list = THEME[dark ? 'dark' : 'light'][role];
  return list[slot % list.length];
}

const CYCLE_DASH = ['10 4', '3 3', '10 3 3 3'];
// Line weight and dash by kind (thick: what carriers feel; thin: standard levels).
const STROKE = {
  level: { width: 2.8, dash: '' },
  standard: { width: 1.3, dash: '' },
  redox: { width: 2.8, dash: '8 5' },
  'redox-standard': { width: 1.3, dash: '6 4' },
  phi: { width: 1.3, dash: '1.5 3' },
};

const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');

/**
 * A label split into plain and subscript runs. Labels mark subscripts TeX-style: `V_{e⁻}`, or
 * `C_ox` for a run of letters, digits and charge signs. Everything else is literal.
 * @param {string} label
 * @returns {{ text: string, sub: boolean }[]}
 */
export function labelParts(label) {
  need(typeof label === 'string', `labelParts: a label is a string, got ${typeof label}`);
  const out = [];
  const re = /_(?:\{([^}]*)\}|([\p{L}\p{N}⁺⁻]+))/gu;
  let at = 0;
  for (const m of String(label).matchAll(re)) {
    if (m.index > at) out.push({ text: label.slice(at, m.index), sub: false });
    out.push({ text: m[1] ?? m[2], sub: true });
    at = m.index + m[0].length;
  }
  if (at < label.length) out.push({ text: label.slice(at), sub: false });
  return out;
}
// The label as plain text (for titles and accessible names): braces dropped, `_` kept.
const plain = (label) => labelParts(label).map((p) => (p.sub ? `_${p.text}` : p.text)).join('');
// The label as SVG text content, subscripts lowered and shrunk (`dy`, which every browser
// supports, rather than baseline-shift).
const rich = (label, font) => {
  const dy = Math.round(0.3 * font * 10) / 10;
  let low = false;
  return labelParts(label)
    .map((p) => {
      const shift = p.sub === low ? '' : ` dy="${p.sub ? dy : -dy}"`;
      low = p.sub;
      return p.sub ? `<tspan${shift} font-size="${0.75 * font}">${esc(p.text)}</tspan>` : shift ? `<tspan${shift}>${esc(p.text)}</tspan>` : esc(p.text);
    })
    .join('');
};
// Its width in characters, for layout.
const span = (label) => labelParts(label).reduce((n, p) => n + (p.sub ? 0.75 : 1) * [...p.text].length, 0);

// Round ticks over [a, b], about n of them, with the step they're spaced by. Each tick is
// counted from the first rather than summed, and the loop is capped and must advance: over a
// range one ulp wide `t += step` added nothing, and over ±∞ there was no end (round 6's plot
// chase).
function ticks(a, b, n) {
  if (!(Number.isFinite(a) && Number.isFinite(b) && b > a)) return { values: [], step: NaN };
  const step0 = (b - a) / n;
  const mag = powi(10, Math.floor(Math.log10(step0)));
  const step = [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= step0) ?? 10 * mag;
  const values = [], first = Math.ceil(a / step);
  for (let k = 0; k <= 4 * n; k++) {
    const t = (first + k) * step;
    if (!(t <= b + 1e-9 * step)) break;
    const v = Math.abs(t) < 1e-9 * step ? 0 : t;
    if (values.length && !(v > values[values.length - 1])) continue;
    values.push(v);
  }
  return { values, step };
}
// Tick labels with the decimals their step needs (0.05: two), trailing zeros dropped. Four
// significant digits wrote 10985 nm as "10990", a label 5 nm from its tick on a 20 nm axis,
// and [1, 1.00004] as 1, 1, 1, 1 (round 6's plot chase).
const tickFormat = (step) => {
  const d = Number.isFinite(step) ? Math.min(20, Math.max(0, -Math.floor(Math.log10(step) + 1e-9))) : 0;
  return (v) => String(+v.toFixed(d));
};

// The range of what's drawn within [xs, xe], padded: the nodes inside the window and the lines'
// values where they cross its edges, so a line leaving through an edge stays in the frame (a
// zoom fitted to the nodes alone let it out). Drawn traces are fitted whether or not they're
// zoomed: an edited trace's cached range left its plot empty (round 6's plot chase).
function fit(tr, xs, xe) {
  const { x } = tr;
  let lo = Infinity, hi = -Infinity;
  const take = (v) => {
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  };
  for (const s of tr.series) {
    const y = s.y;
    for (let g = 0; g < x.length; g++) {
      if (!Number.isFinite(y[g])) continue;
      if (x[g] >= xs && x[g] <= xe) take(y[g]);
      if (g > 0 && Number.isFinite(y[g - 1])) {
        for (const e of [xs, xe]) if (x[g - 1] < e && e < x[g]) take(y[g - 1] + ((y[g] - y[g - 1]) * (e - x[g - 1])) / (x[g] - x[g - 1]));
      }
    }
  }
  const fitted = padded(lo, hi);
  if (!fitted) return validRange(tr.range) ? tr.range : [-1, 1];
  // Flat in view: the suggested range where it still holds the line (the context of the whole
  // device), else a volt about it.
  if (hi - lo <= 1e-12 * Math.max(Math.abs(lo), Math.abs(hi)) && validRange(tr.range) && tr.range[0] < lo && hi < tr.range[1]) return tr.range;
  return fitted;
}
const validRange = (r) => Array.isArray(r) && r.length === 2 && Number.isFinite(r[0]) && Number.isFinite(r[1]) && r[1] > r[0];

// Length unit for the x axis, from the device's extent.
function lengthUnit(L) {
  if (L >= 1e-3) return { scale: 1e3, name: 'mm' };
  if (L >= 1e-6) return { scale: 1e6, name: 'µm' };
  return { scale: 1e9, name: 'nm' };
}

// The palette follows the color-scheme the SVG is drawn in: a page's (light unless it declares dark, as a
// page with a dark background does; a plain white page on a dark-mode machine keeps a light figure, whose
// ink would otherwise be white on white), data-theme on the page's :root forcing either, and the OS's when
// the SVG is its own :root (a standalone file or an <img>, as GitHub's README shows it). A browser without
// light-dark() keeps the OS's, as before.
const style = (id) => {
  const vars = (mode) => ROLES.flatMap((role) => THEME[mode][role].map((c, k) => [`--driftlet-${role}${role === 'electron' ? '' : `-${k + 1}`}`, c]));
  const light = [...vars('light'), ['--driftlet-ink', '#0b0b0b'], ['--driftlet-muted', MUTED.light], ['--driftlet-grid', '#e4e3df'], ['--driftlet-band', '#f1f0ec'], ['--driftlet-face', '#a8a7a1']];
  const dark = new Map([...vars('dark'), ['--driftlet-ink', '#ffffff'], ['--driftlet-muted', MUTED.dark], ['--driftlet-grid', '#3a3a37'], ['--driftlet-band', '#262624'], ['--driftlet-face', '#6b6a64']]);
  const decl = (pairs) => pairs.map(([k, v]) => `${k}:${v};`).join('');
  const both = decl(light.map(([k, v]) => [k, `light-dark(${v},${dark.get(k)})`]));
  const LD = '@supports (color:light-dark(#000,#fff))';
  return (
    `<style>` +
    `:where(#${id}){${decl(light)}}` +
    `${LD}{:where(#${id}){${both}}#${id}:root{color-scheme:light dark}` +
    `:where(:root[data-theme="dark"] #${id}){color-scheme:dark}:where(:root[data-theme="light"] #${id}){color-scheme:light}}` +
    `@supports not (color:light-dark(#000,#fff)){` +
    `@media (prefers-color-scheme: dark){:where(:root:not([data-theme="light"]) #${id},#${id}:root){${decl([...dark])}}}` +
    `:where(:root[data-theme="dark"] #${id}){${decl([...dark])}}}` +
    `</style>`
  );
};

let counter = 0;
// Ids unique on a page, even with two copies of this module loaded (a CDN one and a local one).
const instance = Math.random().toString(36).slice(2, 8);

// (bandDiagram takes these too, with traces')
const LEVELCHART_OPTIONS = ['width', 'height', 'ylabel', 'range', 'xlim', 'title', 'ytick'];

/**
 * Line chart of level-diagram traces as an SVG string.
 * @param {ReturnType<typeof traces>} tr from `traces()`
 * @param {{ width?: number, height?: number, ylabel?: string, range?: [number, number], xlim?: [number, number], title?: string, ytick?: (v: number) => string }} [opts]
 *   Without `range`, the range fits what's drawn (edited lines too). `xlim` (m) zooms into part
 *   of the device; the range then fits what's shown. `ylabel` defaults to the traces' own
 *   quantity, 'electron energy (eV)' for `traces(r, { energy: true })` and 'voltage (V)'
 *   otherwise. `ytick` writes the y axis's tick labels, say as powers of ten for lines that are
 *   log₁₀ of something
 * @returns {string}
 */
export function levelChart(tr, opts) {
  options('levelChart', opts, LEVELCHART_OPTIONS);
  need(isObj(tr) && tr.x?.length > 0 && Array.isArray(tr.series) && Array.isArray(tr.regions) && Array.isArray(tr.faces), 'levelChart(tr): tr is traces(r) (or your own { x, series, regions, faces }): a result is drawn by bandDiagram(r)');
  const { width = 640, height = 360, ylabel = tr.energy ? 'electron energy (eV)' : 'voltage (V)', range, xlim, title, ytick } = opts ?? {};
  need([width, height].every((v) => typeof v === 'number' && Number.isFinite(v) && v > 0), `levelChart: width and height are sizes in px > 0, got ${width} × ${height}`);
  need(ytick === undefined || typeof ytick === 'function', 'levelChart: ytick is a function writing a tick label from its value, (v) => string');
  // (a range over ±∞ ran the tick loop without end; 1.x's round 6)
  const asText = (r) => (Array.isArray(r) ? `[${r.join(', ')}]` : String(r));
  need(range === undefined || validRange(range), `levelChart: range must be [lo, hi], finite, with lo < hi; got ${asText(range)}`);
  need(xlim === undefined || validRange(xlim), `levelChart: xlim must be [x0, x1] in m, finite, with x0 < x1; got ${asText(xlim)}`);
  const id = `driftlet-plot-${instance}-${++counter}`;
  const { x, series, regions } = tr;
  const xs = xlim ? xlim[0] : x[0], xe = xlim ? xlim[1] : x[x.length - 1];
  const [y0, y1] = range ?? fit(tr, xs, xe);
  const unit = lengthUnit(xe - xs);

  // Legend entries, flowed into rows above the plot.
  const font = 12, charW = 0.6 * font;
  const rows = [[]];
  let rowW = 0;
  for (const s of series) {
    const w = 28 + span(s.label) * charW + 14;
    if (rowW + w > width - 16 && rows[rows.length - 1].length) {
      rows.push([]);
      rowW = 0;
    }
    rows[rows.length - 1].push({ s, x: 8 + rowW });
    rowW += w;
  }
  const legendH = series.length > 1 ? rows.length * 18 + 8 : 0;
  const pad = { l: 56, r: 14, t: legendH + (title ? 22 : 8) + 16, b: 40 };
  const pw = width - pad.l - pad.r, ph = height - pad.t - pad.b;
  const px = (v) => pad.l + ((v - xs) / (xe - xs)) * pw;
  const py = (v) => pad.t + (1 - (v - y0) / (y1 - y0)) * ph;
  const r2 = (v) => Math.round(v * 100) / 100;

  const out = [];
  out.push(
    `<svg id="${id}" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" style="max-width:100%;height:auto" role="img" ` +
      `aria-label="${esc(`${title ? `${plain(title)}: ` : ''}${series.map((s) => plain(s.label)).join(', ')} against x`)}" ` +
      `font-family="system-ui, sans-serif" font-size="${font}">`,
  );
  out.push(style(id));
  if (title) out.push(`<text x="8" y="16" fill="var(--driftlet-ink)" font-weight="600">${rich(title, font)}</text>`);

  // Region bands (every other one shaded) with their materials, and the faces between them.
  regions.forEach((r, k) => {
    if (r.x1 <= xs || r.x0 >= xe) return;
    const a = px(Math.max(r.x0, xs)), b = px(Math.min(r.x1, xe));
    if (k % 2 === 1) out.push(`<rect x="${r2(a)}" y="${pad.t}" width="${r2(b - a)}" height="${ph}" fill="var(--driftlet-band)"/>`);
    // A region's name with its material (a graded region's said so: its material is its one end);
    // the material alone where the name is the material's (2.0's regions are all named, by the user;
    // 1.x's unnamed 'region k' were drawn by material). Hand-made traces may give either.
    const mat = r.graded ? `${r.material}, graded` : r.material;
    const named = r.name ?? r.material;
    const label = r.name && r.material !== undefined && r.name !== r.material ? `${r.name} (${mat})` : named;
    // Narrow, the name shortened rather than the material alone: at a phone's width a salt
    // bridge's band read "water" (Fable round 3's review of the demos).
    const fits = (t) => b - a > t.length * charW + 4, room = Math.floor((b - a - 4) / charW) - 1;
    const shown = [label, named].find(fits) ?? (room >= 3 && named.length > room ? `${named.slice(0, room)}…` : null);
    if (shown) out.push(`<text x="${r2((a + b) / 2)}" y="${pad.t - 5}" text-anchor="middle" fill="var(--driftlet-muted)">${esc(shown)}</text>`);
  });
  // Grid and axes.
  const yt = ticks(y0, y1, 5), ylab = ytick ?? tickFormat(yt.step);
  for (const t of yt.values) {
    out.push(`<line x1="${pad.l}" x2="${pad.l + pw}" y1="${r2(py(t))}" y2="${r2(py(t))}" stroke="var(--driftlet-grid)"/>`);
    out.push(`<text x="${pad.l - 6}" y="${r2(py(t) + 4)}" text-anchor="end" fill="var(--driftlet-muted)">${esc(ylab(t))}</text>`);
  }
  const xt = ticks(xs * unit.scale, xe * unit.scale, 6), xlab = tickFormat(xt.step);
  for (const t of xt.values) {
    out.push(`<text x="${r2(px(t / unit.scale))}" y="${pad.t + ph + 16}" text-anchor="middle" fill="var(--driftlet-muted)">${xlab(t)}</text>`);
  }
  // The faces, dotted lines across; where they crowd (under 6 px apart: a myelinated axon's 40
  // nodes at a phone's width hid its levels), ticks along the bottom instead.
  const fx = tr.faces.filter((f) => f > xs && f < xe).map(px), crowded = fx.some((v, k) => k > 0 && v - fx[k - 1] < 6);
  for (const v of fx) out.push(crowded
    ? `<line x1="${r2(v)}" x2="${r2(v)}" y1="${r2(pad.t + ph - 6)}" y2="${pad.t + ph}" stroke="var(--driftlet-face)"/>`
    : `<line x1="${r2(v)}" x2="${r2(v)}" y1="${pad.t}" y2="${pad.t + ph}" stroke="var(--driftlet-face)" stroke-dasharray="2 3"/>`);
  out.push(`<text x="${r2(pad.l + pw / 2)}" y="${height - 8}" text-anchor="middle" fill="var(--driftlet-ink)">x (${unit.name})</text>`);
  out.push(`<text transform="translate(14 ${r2(pad.t + ph / 2)}) rotate(-90)" text-anchor="middle" fill="var(--driftlet-ink)">${rich(ylabel, font)}</text>`);

  // Lines, clipped to the plot, broken where undefined.
  out.push(`<clipPath id="${id}-clip"><rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}"/></clipPath>`);
  out.push(`<g clip-path="url(#${id}-clip)" fill="none" stroke-linejoin="round">`);
  const colour = (s) => {
    if (s.role === 'phi' || s.role === 'neutral' || !s.role) return 'var(--driftlet-muted)';
    if (s.role === 'electron') return 'var(--driftlet-electron)';
    return `var(--driftlet-${s.role}-${(s.slot % THEME.light[s.role].length) + 1})`;
  };
  // (its kind's dash, else, past its role's colours, its cycle's)
  const dashOf = (s) => {
    const n = THEME.light[s.role]?.length, cycle = n && Number.isInteger(s.slot) ? Math.floor(s.slot / n) : 0;
    return (STROKE[s.kind] ?? STROKE.level).dash || (cycle > 0 ? CYCLE_DASH[(cycle - 1) % CYCLE_DASH.length] : '');
  };
  const stroke = (s, dash = dashOf(s)) => `stroke="${colour(s)}" stroke-width="${(STROKE[s.kind] ?? STROKE.level).width}"${dash ? ` stroke-dasharray="${dash}"` : ''}`;
  // Thin lines first, so the thick ones the carriers feel sit on top.
  const order = [...series].sort((a, b) => (STROKE[a.kind]?.width ?? 2) - (STROKE[b.kind]?.width ?? 2));
  // A solid line lying within a pixel of one already drawn (same weight, another colour)
  // everywhere in view would hide it: at equilibrium E_Fp covered E_Fn, and pn.html's legend
  // showed a blue swatch with no blue line (round 6's plot chase). It's drawn dashed over the
  // other instead, so the two colours alternate along the one level. Where they part, as under
  // bias, both are solid.
  const tol = (0.75 * (y1 - y0)) / ph;
  const covers = (s, e) => {
    let n = 0;
    for (let g = 0; g < x.length; g++) {
      if (!Number.isFinite(s.y[g]) || x[g] < xs || x[g] > xe) continue;
      if (!(Math.abs(s.y[g] - e.y[g]) <= tol)) return false;
      n++;
    }
    return n > 0;
  };
  const solid = (s) => !dashOf(s);
  const drawn = [];
  const marks = [];
  for (const s of order) {
    let d = '', pen = false;
    for (let g = 0; g < x.length; g++) {
      const v = s.y[g];
      if (!Number.isFinite(v)) {
        pen = false;
        continue;
      }
      d += `${pen ? 'L' : 'M'}${r2(px(x[g]))} ${r2(py(v))}`;
      pen = true;
    }
    const width = (STROKE[s.kind] ?? STROKE.level).width;
    const over = solid(s) && drawn.some((e) => solid(e) && (STROKE[e.kind] ?? STROKE.level).width === width && colour(e) !== colour(s) && covers(s, e));
    if (d) {
      out.push(`<path d="${d}" ${stroke(s, over ? '7 7' : dashOf(s))}><title>${esc(plain(s.label))}</title></path>`);
      drawn.push(s);
    }
    // A species drawn with a display offset: a small zigzag across its V_i, near the left.
    if (s.shift && s.kind === 'level') {
      const g = [...x.keys()].find((k) => x[k] >= xs + 0.04 * (xe - xs) && Number.isFinite(s.y[k]) && s.y[k] >= y0 && s.y[k] <= y1);
      if (g !== undefined) marks.push({ x: px(x[g]), y: py(s.y[g]), s });
    }
  }
  for (const m of marks) {
    const zz = `M${r2(m.x - 3)} ${r2(m.y - 9)}l6 4.5l-6 4.5l6 4.5l-6 4.5`;
    out.push(`<path d="${zz}" stroke="var(--driftlet-ink)" stroke-width="1.6" fill="none"><title>${esc(plain(m.s.label))}</title></path>`);
  }
  out.push(`</g>`);
  if (series.some((s) => s.shift)) {
    // With no legend, the note gives the offset, which was otherwise only in a tooltip (round
    // 6's plot chase).
    const lone = series.length === 1 ? ` (${series[0].shift > 0 ? '+' : '−'}${Math.abs(series[0].shift)} ${tr.energy ? 'eV' : 'V'})` : '';
    out.push(`<text x="${pad.l + pw - 6}" y="${pad.t + ph - 6}" text-anchor="end" fill="var(--driftlet-muted)">⌇ = per-species offset${lone}</text>`);
  }
  out.push(`<rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="var(--driftlet-face)"/>`);

  // Legend (two or more lines): a swatch in each line's colour and dash, its label in ink.
  if (series.length > 1) {
    rows.forEach((row, k) => {
      const yy = (title ? 22 : 0) + 14 + k * 18;
      for (const { s, x: xx } of row) {
        out.push(`<line x1="${xx}" x2="${xx + 22}" y1="${yy - 4}" y2="${yy - 4}" ${stroke(s)}/>`);
        out.push(`<text x="${xx + 28}" y="${yy}" fill="var(--driftlet-ink)">${rich(s.label, font)}</text>`);
      }
    });
  }
  out.push(`</svg>`);
  return out.join('');
}

/**
 * A result's level diagram as an SVG string: each charged species' voltage (thick) and
 * standard level (thin), regions as bands; or with `energy: true`, the familiar energy-up band
 * diagram of electrons and holes. Options are those of `traces()` and `levelChart()`.
 * @param {import('./traces.js').ResultLike} r a result of a 2.0 device (a solve, an advance or a carry)
 * @param {Parameters<typeof traces>[1] & Parameters<typeof levelChart>[1]} [opts]
 * @returns {string}
 */
export function bandDiagram(r, opts) {
  options('bandDiagram', opts, [...LEVELCHART_OPTIONS, ...TRACES_OPTIONS]);
  const { width, height, ylabel, range, xlim, title, ytick, ...pick } = opts ?? {};
  const chart = Object.fromEntries(Object.entries({ width, height, ylabel, range, xlim, title, ytick }).filter(([, v]) => v !== undefined));
  return levelChart(traces(r, pick), chart);
}
