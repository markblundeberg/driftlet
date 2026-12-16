// driftlet/plot (1.x's src/plot.js, drawing a 2.0 result): a level diagram as an SVG string, with no
// dependencies and no DOM, so it works the same in a page, a Web Worker or Node. Put it in a page
// with `element.innerHTML = bandDiagram(r)`. For your own plotting, `traces()` in the kit gives the
// same lines as data (src/traces.js, whose contract says what each line is). Beside it, lineChart
// draws y against x (an I–V curve, a transient) in the same style, and terminalCurve reads a terminal's
// curve for it.
//
// CONTRACT
//
// - levelChart(tr, opts) draws traces as they are: each line's points at (x, y) mapped linearly onto
//   the frame, so a point's pixel read back through the tick labels is its value; NaN breaks a line.
//   The range is opts.range, else what's drawn in the window fitted and padded (never NaN or ±∞:
//   a range that isn't finite with lo < hi is refused). The axis is titled from tr.energy
//   ('electron energy (eV)' or 'voltage (V)') unless ylabel is given.
// - bandDiagram(r, opts) is levelChart(traces(r, …), …), its options split between the two.
// - lineChart(series, opts) draws each series' points at (x, y) mapped onto the frame, linearly or, on a
//   log axis, by log₁₀, so a point's pixel read back through the tick labels is its value; NaN breaks a
//   line, and a value ≤ 0 on a log axis isn't drawn and is counted in a note on the chart. Both axes are
//   titled: by xlabel and ylabel, else by the one title all the series carry; none, or two different
//   ones, is refused. Its bands (x0 to x1, shaded under the grid, named above the frame) and lines (at an x
//   or a y, dashed across the frame, named beside it) sit at their values as a point does, and are in the
//   range the axes fit.
// - terminalCurve(source, terminal, opts) reads its numbers from the source and nothing else: a
//   sweep's results' r.terminals[terminal], a branch's points', an advance's trace, each divided by its
//   unit's size in SI (a current per m² where the device is planar, per m of a cylinder, else a total),
//   and turned over with out: true. Its titles name the quantity, the terminal, the direction ('into'
//   or 'out of') and the unit. A failed result is refused with its reason, never skipped.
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
import { powi, powr } from './pow.js';
import { KitError, need, isObj, num, options } from './kit-error.js';
import { ownerOf, fromAnotherCopy, anotherCopy } from './api.js';

// Colours by role, light and dark (validated together for colour-vision deficiency; line weight,
// dash and the legend carry identity too). A role with more members than colours cycles, each cycle
// past the first a solid line dashed in turn (CYCLE_DASH), so two members of one colour still differ
// in the legend: electrons have one colour, and a cell's two electrodes' Fermi levels drawn as
// slots 0 and 1 would show two identical swatches.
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
// (an end left open, [0, null], is the data's)
const openEnd = (v) => v === null || v === undefined;
const isOpen = (r) => Array.isArray(r) && r.length === 2 && r.some(openEnd) && r.every((v) => openEnd(v) || Number.isFinite(v));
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
    // bridge's band would read "water".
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

// A series' colour in turn, where it names none: the theme's, role by role, so a chart beside a level
// diagram shares its palette, light and dark.
const PALETTE = ['electron', 'cation-1', 'anion-1', 'redox-1', 'cation-2', 'anion-2', 'redox-2', 'cation-3'];
const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
const pow10 = (n) => `10${[...String(n)].map((c) => SUP[c]).join('')}`;
// A tick's number, plain where it reads plainly (0.002, 5000), else a mantissa times a power of ten.
const sci = (v, digits = 3) => {
  if (v === 0) return '0';
  const n = Math.floor(Math.log10(Math.abs(v)) + 1e-9), m = +(v / powi(10, n)).toPrecision(digits);
  return Math.abs(m) === 1 ? `${m < 0 ? '-' : ''}${pow10(n)}` : `${m}×${pow10(n)}`;
};
const plainNumber = (v) => (v === 0 || (Math.abs(v) >= 1e-3 && Math.abs(v) < 1e5) ? String(+v.toPrecision(3)) : sci(v));

// An axis: its range in drawn units (log₁₀ of the values on a log axis), its ticks there, and each tick's
// label. Linear ticks are the level charts' (1, 2 or 5 times a power of ten, with the decimals their step
// needs), written as powers of ten where they'd run past four decimals or six digits. A log axis spanning
// three whole decades or more is ticked at them (written plainly from 0.001 to 10000, else 10ⁿ); a
// shorter one at 1, 2 and 5 (or every digit) of each decade, written plainly; one too short for three of
// those at the linear axis's round values.
function axis(lo, hi, log, n) {
  if (!log) {
    const { values, step } = ticks(lo, hi, n);
    const big = values.reduce((m, v) => Math.max(m, Math.abs(v)), 0), place = (v) => Math.floor(Math.log10(v) + 1e-9), digits = place(big) - place(step) + 1;
    // (a mantissa of as many digits as tell one tick from the next; past four, 3.96412 and 1000002 read better plain)
    return { values, label: !(step < 1e-4 || big >= 1e6) || (digits > 4 && big >= 1e-3 && big < 1e9) ? tickFormat(step) : (v) => sci(v, Math.max(3, digits)) };
  }
  // (two more than a linear axis: a decade's tick is narrow, and 14 decades would otherwise step by 5)
  const whole = hi - lo >= 2 ? ticks(Math.ceil(lo - 1e-9), Math.floor(hi + 1e-9), n + 2).values.filter(Number.isInteger) : [];
  if (whole.length >= 3) {
    const plainly = whole.every((t) => t >= -3 && t <= 4);
    return { values: whole, label: (t) => (plainly ? plainNumber(powi(10, Math.round(t))) : pow10(Math.round(t))) };
  }
  const each = (ms) => {
    const out = [];
    for (let d = Math.floor(lo); d <= Math.ceil(hi); d++) for (const m of ms) {
      const t = Math.log10(m * powi(10, d));
      if (t >= lo - 1e-9 && t <= hi + 1e-9) out.push(t);
    }
    return out;
  };
  const values = [[1, 2, 5], [1, 2, 3, 4, 5, 6, 7, 8, 9]].map(each).find((v) => v.length >= 3);
  if (values) return { values, label: (t) => plainNumber(+powr(10, t).toPrecision(6)) };
  // Within a decade or so: the linear axis's round values, each at its place on the log scale.
  const { values: vs, label } = axis(powr(10, lo), powr(10, hi), false, n);
  return { values: vs.filter((v) => v > 0).map(Math.log10), label: (t) => label(powr(10, t)) };
}

const isList = (a) => Array.isArray(a) || ArrayBuffer.isView(a);
const LINECHART_SERIES = ['x', 'y', 'label', 'color', 'role', 'slot', 'dash', 'dots', 'xlabel', 'ylabel'];
const LINECHART_POINT = ['x', 'y', 'label', 'color'];
const LINECHART_BAND = ['x0', 'x1', 'label', 'color'];
const LINECHART_LINE = ['x', 'y', 'label', 'color'];
const LINECHART_OPTIONS = ['xlabel', 'ylabel', 'xlim', 'ylim', 'xlog', 'ylog', 'points', 'bands', 'lines', 'title', 'width', 'height', 'xtick', 'ytick'];
// What other chart libraries call a field here, and what they style that this one doesn't: an agent writes
// them from habit, and a page whose only fault is a line's width should still open. A field that would change
// what the data say (an axis of its own, error bars) is refused, as is any other.
const LINECHART_ALIASES = { name: 'label', text: 'label', stroke: 'color', colour: 'color', dashed: 'dash', dashArray: 'dash', dasharray: 'dash', strokeDasharray: 'dash', strokeDashArray: 'dash', 'stroke-dasharray': 'dash', lineDash: 'dash', dashPattern: 'dash', markers: 'dots', marker: 'dots', scatter: 'dots', dash: 'dash', dots: 'dots', role: 'role', slot: 'slot' };
const LINECHART_STYLING = new Set(['width', 'strokeWidth', 'stroke-width', 'lineWidth', 'linewidth', 'weight', 'thickness', 'opacity', 'alpha', 'strokeOpacity', 'fillOpacity', 'size', 'r', 'radius', 'id', 'key', 'class', 'className', 'legend', 'grid', 'margin', 'padding', 'fontSize', 'font', 'background', 'theme', 'dark', 'animate', 'responsive']);
const ROLE_NAMES = { 'e-': 'electron', electrons: 'electron', hole: 'cation', holes: 'cation', 'h+': 'cation' };
// One series, point, band or line of them in this chart's own fields.
function plainFields(item, known) {
  if (!isObj(item)) return item;
  const out = {};
  for (const [k, v] of Object.entries(item)) {
    const own = known.includes(k) ? k : LINECHART_ALIASES[k];
    if (own === undefined ? LINECHART_STYLING.has(k) : !known.includes(own) || (own !== k && item[own] !== undefined)) continue;
    if (v !== undefined && v !== null) out[own ?? k] = own === 'label' && typeof v === 'number' ? String(v) : v;
  }
  for (const k of known) if (!(k in out) && item[k] !== undefined && item[k] !== null) out[k] = item[k]; // (a class's getters)
  return out;
}
// A dash as drawn: true the chart's own, a pattern in px ('2 3', '2,3' or [2, 3]) as given; '' where the line is solid.
const dashOf = (dash, own) => {
  const said = ArrayBuffer.isView(dash) || Array.isArray(dash) ? Array.from(/** @type {any} */ (dash)).join(' ') : typeof dash === 'number' ? (dash > 0 ? `${dash}` : '') : dash;
  if (typeof said !== 'string') return said ? own : '';
  if (/^\s*(|0|0[ ,]+0|none|solid|false)\s*$/i.test(said)) return '';
  return /^\s*\d*\.?\d+(px)?([\s,]+\d*\.?\d+(px)?)*\s*$/.test(said) ? said.replace(/px/g, '').trim().split(/[\s,]+/).join(' ') : own;
};

/**
 * @typedef {{ x: ArrayLike<number>, y: ArrayLike<number>, label?: string, color?: string, role?: 'electron' | 'cation' | 'anion' | 'redox' | 'phi' | 'neutral', slot?: number, dash?: boolean | string | number | ArrayLike<number>, dots?: boolean, xlabel?: string, ylabel?: string }} ChartSeries
 * One line of a chart: y against x, point by point (NaN breaks it; none yet, as an animation's first
 * frame, draws nothing). `color` is any CSS colour; or
 * `role` and `slot` take the level diagrams' colour for a species (as `themeColor`); else the
 * theme's colours in turn. `dash: true` dashes it (a closed form beside the simulation), and a pattern in px,
 * '2 3' or [2, 3], dashes it so; `dots:
 * true` draws dots at its points in place of a line. `xlabel` and `ylabel` are the axes' titles it
 * carries (`terminalCurve` writes them), used where the chart's options give none.
 */
/**
 * @typedef {{ x: number, y: number, label?: string, color?: string }} ChartPoint
 * A marked point (an operating point, a maximum-power point): a dot, with its label beside it.
 */
/**
 * @typedef {{ x0: number, x1: number, label?: string, color?: string }} ChartBand
 * A shaded stretch of the x axis (a layer, a light's on time), its label above the frame. `color` is any CSS colour, a pale one.
 */
/**
 * @typedef {{ x: number, y?: undefined, label?: string, color?: string } | { y: number, x?: undefined, label?: string, color?: string }} ChartLine
 * A dashed line across the chart at one x or one y (a threshold, a textbook value, the moment shown), its label beside it.
 */

/**
 * A line chart of y against x as an SVG string, in the level diagrams' style and colours: for an
 * I–V curve, a voltammogram, a discharge curve, a transient.
 * @param {ChartSeries | ChartSeries[]} series one series or a list; `terminalCurve(…)` makes one
 *   from a sweep, a branch or a trace, with its axes' titles
 * @param {{ xlabel?: string, ylabel?: string, xlim?: [number | null, number | null], ylim?: [number | null, number | null], xlog?: boolean, ylog?: boolean, points?: ChartPoint[], bands?: ChartBand[], lines?: ChartLine[], title?: string, width?: number, height?: number, xtick?: (v: number) => string, ytick?: (v: number) => string }} [opts]
 *   `xlabel` and `ylabel` title the axes, with their units ('voltage (V)'); the series' own are used
 *   where these aren't given, and a chart with neither is refused. `xlog`/`ylog` draw an axis
 *   logarithmic, ticked in decades; values ≤ 0 aren't drawn there, and the chart says how many it
 *   left off. Without `xlim`/`ylim`, or at an end given as null ([0, null]), the axes fit what's drawn (y padded), and so does an end past which every curve lies. `points` marks points, `bands` shades stretches of x
 *   and `lines` draws a dashed line at an x or a y, each named by its `label`.
 *   `xtick`/`ytick` write the tick labels from their values (on a log axis, the value itself).
 * @returns {string}
 */
export function lineChart(series, opts) {
  if (isObj(opts)) {
    const given = opts;
    opts = Object.fromEntries([...Object.entries(given).filter(([k]) => LINECHART_OPTIONS.includes(k) || !LINECHART_STYLING.has(k)), ...LINECHART_OPTIONS.filter((k) => given[k] !== undefined).map((k) => [k, given[k]])]);
  }
  options('lineChart', opts, LINECHART_OPTIONS);
  const list = (isList(series) ? [...series] : [series]).map((s) => plainFields(s, LINECHART_SERIES));
  need(list.length > 0, 'lineChart(series): series is a series { x, y, label } or a list of them; the list is empty');
  list.forEach((s, k) => {
    const at = isList(series) ? `series[${k}]` : 'series';
    need(isObj(s), `lineChart: ${at} is { x, y, label }, two lists of numbers, got ${s === null ? 'null' : typeof s}`);
    for (const key of Object.keys(s)) need(LINECHART_SERIES.includes(key), `lineChart: ${at}.${key} is not a series field (${LINECHART_SERIES.join(', ')})`);
    need(isList(s.x) && isList(s.y), `lineChart: ${at}.x and .y are lists of numbers`);
    need(s.x.length === s.y.length, `lineChart: ${at} has ${s.x.length} x and ${s.y.length} y; they pair up, one of each per point`);
    for (const a of [s.x, s.y]) for (let i = 0; i < a.length; i++) need(typeof a[i] === 'number', `lineChart: ${at}'s ${a === s.x ? 'x' : 'y'}[${i}] is ${typeof a[i] === 'string' ? `'${a[i]}'` : a[i]}, not a number (NaN breaks a line)`);
    if (typeof s.color === 'number') delete s.color; // (a number is no colour: the chart's next one)
    for (const key of ['label', 'color', 'xlabel', 'ylabel']) need(s[key] === undefined || typeof s[key] === 'string', `lineChart: ${at}.${key} is a string`);
    // (a role or a slot it hasn't, or a role beside a colour, only picks a colour: the chart's next one, or the colour given)
    s.role = ROLE_NAMES[s.role] ?? s.role;
    if (![...ROLES, 'phi', 'neutral'].includes(s.role)) delete s.role;
    if (!(Number.isInteger(s.slot) && s.slot >= 0)) delete s.slot;
  });
  let { points = [], bands = [], lines: rules = [] } = opts ?? {};
  const { xlim, ylim, xlog = false, ylog = false, title, width = 640, height = 360, xtick, ytick } = opts ?? {};
  [points, bands, rules] = [[points, LINECHART_POINT], [bands, LINECHART_BAND], [rules, LINECHART_LINE]].map(([l, known]) => (Array.isArray(l) ? l.map((item) => plainFields(item, known)) : l));
  need(typeof xlog === 'boolean' && typeof ylog === 'boolean', 'lineChart: xlog and ylog are true or false');
  need([width, height].every((v) => typeof v === 'number' && Number.isFinite(v) && v > 0), `lineChart: width and height are sizes in px > 0, got ${width} × ${height}`);
  need([xtick, ytick].every((f) => f === undefined || typeof f === 'function'), 'lineChart: xtick and ytick are functions writing a tick label from its value, (v) => string');
  need(title === undefined || typeof title === 'string', 'lineChart: title is a string');
  need(Array.isArray(points), 'lineChart: points is a list of { x, y, label }');
  points.forEach((p, k) => {
    need(isObj(p) && num(p.x) && num(p.y), `lineChart: points[${k}] is { x, y, label }, x and y finite numbers`);
    for (const key of Object.keys(p)) need(LINECHART_POINT.includes(key), `lineChart: points[${k}].${key} is not a point field (${LINECHART_POINT.join(', ')})`);
    for (const key of ['label', 'color']) need(p[key] === undefined || typeof p[key] === 'string', `lineChart: points[${k}].${key} is a string`);
  });
  need(Array.isArray(bands), 'lineChart: bands is a list of { x0, x1, label }');
  bands.forEach((b, k) => {
    need(isObj(b) && num(b.x0) && num(b.x1) && b.x0 < b.x1, `lineChart: bands[${k}] is { x0, x1, label }, finite numbers with x0 < x1, in the x axis's unit`);
    for (const key of Object.keys(b)) need(LINECHART_BAND.includes(key), `lineChart: bands[${k}].${key} is not a band field (${LINECHART_BAND.join(', ')})`);
    for (const key of ['label', 'color']) need(b[key] === undefined || typeof b[key] === 'string', `lineChart: bands[${k}].${key} is a string`);
    need(!xlog || b.x1 > 0, `lineChart: bands[${k}] ends at ${b.x1}, off a log axis`);
  });
  need(Array.isArray(rules), 'lineChart: lines is a list of { x, label } or { y, label }');
  rules.forEach((l, k) => {
    need(isObj(l) && (l.x === undefined) !== (l.y === undefined) && num(l.x ?? l.y), `lineChart: lines[${k}] is { x, label }, a line down the chart at that x, or { y, label }, one across it: one finite number (a curve is a series, and may be dashed: { x: [...], y: [...], dash: true })`);
    for (const key of Object.keys(l)) need(LINECHART_LINE.includes(key), `lineChart: lines[${k}].${key} is not a line field (${LINECHART_LINE.join(', ')})`);
    for (const key of ['label', 'color']) need(l[key] === undefined || typeof l[key] === 'string', `lineChart: lines[${k}].${key} is a string`);
    need(!(l.x === undefined ? ylog : xlog) || (l.x ?? l.y) > 0, `lineChart: lines[${k}] is at ${l.x ?? l.y}, off a log axis`);
  });
  // Each axis's title: the option, else the one its series carry; two series that carry different
  // ones (a curve in ms beside one in s) are refused rather than drawn on one axis.
  const title1 = (key) => {
    if (opts?.[key] !== undefined) {
      need(typeof opts[key] === 'string' && opts[key].trim(), `lineChart: ${key} is the axis's title with its unit, as '${key === 'xlabel' ? 'voltage (V)' : 'current (A/m²)'}'`);
      return opts[key];
    }
    const carried = [...new Set(list.map((s) => s[key]).filter((v) => v !== undefined))];
    need(carried.length < 2, `lineChart: the series carry different ${key}s, ${carried.map((v) => `'${v}'`).join(' and ')}: draw them in one unit, or give ${key}`);
    need(carried.length === 1, `lineChart: give ${key}, the ${key[0]} axis's title with its unit, as ${key}: '${key === 'xlabel' ? 'voltage (V)' : 'current (A/m²)'}'`);
    return carried[0];
  };
  const xlabel = title1('xlabel'), ylabel = title1('ylabel');
  const asText = (r) => (Array.isArray(r) ? `[${r.map(String).join(', ')}]` : String(r));
  for (const [key, lim, log] of [['xlim', xlim, xlog], ['ylim', ylim, ylog]]) {
    need(openEnd(lim) || validRange(lim) || isOpen(lim), `lineChart: ${key} must be [lo, hi], finite, with lo < hi; got ${asText(lim)}`);
    need(openEnd(lim) || !log || lim.every((v) => openEnd(v) || v > 0), `lineChart: ${key} on a log axis is > 0; got ${asText(lim)}`);
  }

  // The values as drawn: log₁₀ on a log axis, where values ≤ 0 are left off (and counted).
  let dropped = 0;
  const along = (log) => (v) => {
    if (!log || !Number.isFinite(v)) return v;
    if (v > 0) return Math.log10(v);
    dropped++;
    return NaN;
  };
  const fx = along(xlog), fy = along(ylog);
  const lines = list.map((s) => ({ s, x: Array.from(s.x, fx), y: Array.from(s.y, fy) }));
  const marks = points.map((p) => ({ p, x: fx(p.x), y: fy(p.y) }));
  // (a band from 0 or below starts at a log axis's left edge)
  const shades = bands.map((b) => ({ b, x0: xlog && b.x0 <= 0 ? -Infinity : fx(b.x0), x1: fx(b.x1) }));
  const across = rules.map((l) => (l.x === undefined ? { l, y: fy(l.y) } : { l, x: fx(l.x) }));
  const extent = (pick) => {
    let lo = Infinity, hi = -Infinity;
    const take = (a, b) => {
      if (!Number.isFinite(a) || !Number.isFinite(b)) return;
      const v = pick ? b : a;
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    };
    for (const l of lines) for (let i = 0; i < l.x.length; i++) take(l.x[i], l.y[i]);
    for (const m of marks) take(m.x, m.y);
    if (!pick) for (const s of shades) { take(s.x0, 0); take(s.x1, 0); }
    for (const a of across) if ((a.x === undefined) === pick) take(a.x ?? 0, a.y ?? 0);
    return [lo, hi];
  };
  const [xa, xb] = extent(false), [ya, yb] = extent(true);
  const flat = (a, b) => !(b - a > 1e-12 * Math.max(Math.abs(a), Math.abs(b)));
  // (values that differ by under 1e-8 of their size are one value, with the solver's last digits: drawn to fill the
  // frame, they read as a curve. A tenth of it either side, or 0.5 about 0: ±0.5 about 3e-6 would read as 0)
  const steady = (a, b) => {
    const size = Math.max(Math.abs(a), Math.abs(b));
    return !ylog && size > 0 && b - a <= (ylim?.some((v) => !openEnd(v)) ? 1e-12 : 1e-8) * size ? [a - 0.1 * size, b + 0.1 * size] : padded(a, b);
  };
  // (an open end is the data's; where that isn't past the end given, one unit past it. An end that cuts off every
  // curve and point, a guess at their size, is the data's too: an empty chart says nothing)
  const ends = (lim, f, fitted, seen) => {
    if (!lim) return fitted;
    let [lo, hi] = lim.map((v, k) => (openEnd(v) ? fitted[k] : f(v)));
    if (seen[0] > hi || seen[1] < lo) {
      if (seen[0] > hi) hi = fitted[1];
      else lo = fitted[0];
      // (the other end a guess too, but for 0, where the curve would lie flat along the frame's edge)
      if ((lo === fitted[0] ? hi : lo) !== 0 && seen[1] - seen[0] < 0.02 * (hi - lo)) [lo, hi] = fitted;
    }
    return hi > lo ? [lo, hi] : openEnd(lim[1]) ? [lo, lo + 1] : [hi - 1, hi];
  };
  const shown = (pick, inside = () => true) => {
    let lo = Infinity, hi = -Infinity;
    for (const { x, y } of [...lines, ...marks.map((m) => ({ x: [m.x], y: [m.y] }))]) for (let i = 0; i < x.length; i++) {
      if (!Number.isFinite(x[i]) || !Number.isFinite(y[i]) || !inside(x[i])) continue;
      const v = pick ? y[i] : x[i];
      lo = Math.min(lo, v); hi = Math.max(hi, v);
    }
    return hi >= lo ? [lo, hi] : [NaN, NaN];
  };
  const across0 = !Number.isFinite(xa) ? [0, 1] : flat(xa, xb) ? padded(xa, xb) : [xa, xb], up0 = steady(ya, yb) ?? [-1, 1];
  const asGiven = (lim, f, fitted) => (lim ? lim.map((v, k) => (openEnd(v) ? fitted[k] : f(v))) : fitted);
  let [x0, x1] = asGiven(xlim, fx, across0), [y0, y1] = asGiven(ylim, fy, up0);
  // Whether anything drawn passes through the frame: a point in it, or a line between two outside it. Where nothing does (one
  // curve above it, one below), y is fitted, then x.
  const through = () => {
    const inside = (a, b) => a >= x0 && a <= x1 && b >= y0 && b <= y1;
    if (marks.some((m) => inside(m.x, m.y))) return true;
    return lines.some(({ s, x, y }) => x.some((a, i) => {
      if (inside(a, y[i])) return true;
      if (s.dots) return false;
      const da = x[i + 1] - a, db = y[i + 1] - y[i];
      if (!Number.isFinite(da) || !Number.isFinite(db)) return false;
      let from = 0, to = 1;
      for (const [p, d, lo, hi] of [[a, da, x0, x1], [y[i], db, y0, y1]]) {
        if (d === 0) { if (p < lo || p > hi) return false; continue; }
        const s = (lo - p) / d, t = (hi - p) / d;
        from = Math.max(from, Math.min(s, t)); to = Math.min(to, Math.max(s, t));
      }
      return from <= to;
    }));
  };
  if (!(x1 > x0 && y1 > y0 && through())) {
    [x0, x1] = ends(xlim, fx, across0, shown(false));
    [y0, y1] = ends(ylim, fy, up0, shown(true, (x) => x >= x0 && x <= x1));
  }
  if (Number.isFinite(xa) && Number.isFinite(ya) && (xlim || ylim) && !through()) {
    if (ylim) [y0, y1] = up0;
    if (!through()) [x0, x1] = across0;
  }

  const id = `driftlet-plot-${instance}-${++counter}`;
  const font = 12, charW = 0.6 * font;
  const xt = axis(x0, x1, xlog, 7), yt = axis(y0, y1, ylog, 6);
  const xl = xtick ? (t) => xtick(xlog ? powr(10, t) : t) : xt.label, yl = ytick ? (t) => ytick(ylog ? powr(10, t) : t) : yt.label;
  const ylabels = yt.values.map((t) => String(yl(t)));
  // Legend entries (the labelled series: one alone too, since a curve that says it's a formula has to say so on the plot), flowed into rows.
  const keyed = lines.filter((l) => l.s.label);
  const rows = [[]];
  let rowW = 0;
  for (const l of keyed) {
    const w = 28 + span(l.s.label) * charW + 14;
    if (rowW + w > width - 16 && rows[rows.length - 1].length) {
      rows.push([]);
      rowW = 0;
    }
    rows[rows.length - 1].push({ l, x: 8 + rowW });
    rowW += w;
  }
  const legendH = keyed.length ? rows.length * 18 + 8 : 0;
  const named = bands.some((b) => b.label);
  const pad = { l: Math.max(56, Math.ceil(30 + ylabels.reduce((m, t) => Math.max(m, [...t].length), 0) * charW)), r: 16, t: legendH + (title ? 22 : 8) + (named ? 18 : 8), b: 40 };
  const pw = width - pad.l - pad.r, ph = height - pad.t - pad.b;
  const px = (v) => pad.l + ((v - x0) / (x1 - x0)) * pw;
  const py = (v) => pad.t + (1 - (v - y0) / (y1 - y0)) * ph;
  const r2 = (v) => Math.round(v * 100) / 100;
  const ink = 'var(--driftlet-ink)', muted = 'var(--driftlet-muted)';

  const out = [];
  out.push(
    `<svg id="${id}" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" style="max-width:100%;height:auto" role="img" ` +
      `aria-label="${esc(`${title ? `${plain(title)}: ` : ''}${plain(ylabel)} against ${plain(xlabel)}${keyed.length ? `: ${keyed.map((l) => plain(l.s.label)).join(', ')}` : ''}`)}" ` +
      `font-family="system-ui, sans-serif" font-size="${font}">`,
  );
  out.push(style(id));
  if (title) out.push(`<text x="8" y="16" fill="${ink}" font-weight="600">${rich(title, font)}</text>`);
  // The bands, under everything: of those that touch and give no colour every other one is shaded, as a level diagram's regions are.
  // Their names stand above the frame (shortened where the band is narrow, whole in the tooltip).
  const edges = new Set();
  let shadedTo = NaN;
  for (const { b, x0: a0, x1: b0 } of shades) {
    const a = Math.max(a0, x0), z = Math.min(b0, x1);
    if (!(z > a)) continue;
    const l = px(a), w = px(z) - l, tip = b.label ? `<title>${esc(plain(b.label))}</title>` : '';
    const bare = b.color === undefined && Math.abs(l - shadedTo) < 0.5;
    shadedTo = b.color === undefined && !bare ? px(z) : NaN;
    out.push(`<rect x="${r2(l)}" y="${pad.t}" width="${r2(w)}" height="${ph}" fill="${b.color !== undefined ? esc(b.color) : bare ? 'transparent' : 'var(--driftlet-band)'}">${tip}</rect>`);
    for (const e of [a0, b0]) if (e > x0 && e < x1) edges.add(r2(px(e)));
    if (!b.label) continue;
    const room = Math.floor((w - 4) / charW), fits = span(b.label) <= room;
    if (fits || room >= 4) out.push(`<text x="${r2(l + w / 2)}" y="${pad.t - 5}" text-anchor="middle" fill="${muted}">${fits ? rich(b.label, font) : `${esc([...plain(b.label)].slice(0, room - 1).join(''))}…`}</text>`);
  }
  // Grid, the zero lines darker (where a current changes sign), tick labels, the axes' titles.
  for (const [k, t] of yt.values.entries()) {
    const zero = !ylog && t === 0;
    out.push(`<line x1="${pad.l}" x2="${pad.l + pw}" y1="${r2(py(t))}" y2="${r2(py(t))}" stroke="var(--driftlet-${zero ? 'face' : 'grid'})"/>`);
    out.push(`<text x="${pad.l - 6}" y="${r2(py(t) + 4)}" text-anchor="end" fill="${muted}">${esc(ylabels[k])}</text>`);
  }
  for (const t of xt.values) {
    const zero = !xlog && t === 0;
    out.push(`<line x1="${r2(px(t))}" x2="${r2(px(t))}" y1="${pad.t}" y2="${pad.t + ph}" stroke="var(--driftlet-${zero ? 'face' : 'grid'})"/>`);
    out.push(`<text x="${r2(px(t))}" y="${pad.t + ph + 16}" text-anchor="middle" fill="${muted}">${esc(xl(t))}</text>`);
  }
  for (const e of edges) out.push(`<line x1="${e}" x2="${e}" y1="${pad.t}" y2="${pad.t + ph}" stroke="var(--driftlet-face)" stroke-dasharray="2 3"/>`);
  out.push(`<text x="${r2(pad.l + pw / 2)}" y="${height - 8}" text-anchor="middle" fill="${ink}">${rich(xlabel, font)}</text>`);
  out.push(`<text transform="translate(14 ${r2(pad.t + ph / 2)}) rotate(-90)" text-anchor="middle" fill="${ink}">${rich(ylabel, font)}</text>`);

  // The series, clipped to the frame, each broken where a value is undefined.
  // (one that names no colour takes the palette's in turn, past any the others have while one is left)
  const inks = lines.map(({ s }) => (s.color !== undefined ? esc(s.color)
    : s.role === 'phi' || s.role === 'neutral' ? muted
    : s.role === 'electron' ? 'var(--driftlet-electron)'
    : s.role ? `var(--driftlet-${s.role}-${((s.slot ?? 0) % THEME.light[s.role].length) + 1})` : null));
  lines.forEach((_, k) => {
    if (inks[k] !== null) return;
    const turn = PALETTE.map((_, j) => `var(--driftlet-${PALETTE[(k + j) % PALETTE.length]})`);
    inks[k] = turn.find((c) => !inks.includes(c)) ?? turn[0];
  });
  const pen = (s, k) => { const dash = dashOf(s.dash, '7 5'); return `stroke="${inks[k]}" stroke-width="${dash ? 2 : 2.4}"${dash ? ` stroke-dasharray="${dash}"` : ''}`; };
  out.push(`<clipPath id="${id}-clip"><rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}"/></clipPath>`);
  out.push(`<g clip-path="url(#${id}-clip)" fill="none" stroke-linejoin="round">`);
  lines.forEach(({ s, x, y }, k) => {
    const tip = s.label ? `<title>${esc(plain(s.label))}</title>` : '';
    if (s.dots) {
      let d = '';
      for (let i = 0; i < x.length; i++) if (Number.isFinite(x[i]) && Number.isFinite(y[i])) d += `M${r2(px(x[i]))} ${r2(py(y[i]))}h0`;
      if (d) out.push(`<path d="${d}" stroke="${inks[k]}" stroke-width="5.5" stroke-linecap="round">${tip}</path>`);
      return;
    }
    let d = '', lone = '', down = false;
    const there = (i) => Number.isFinite(x[i]) && Number.isFinite(y[i]);
    for (let i = 0; i < x.length; i++) {
      if (!there(i)) {
        down = false;
        continue;
      }
      // (a line of one point, a run's first frame, would draw nothing: a dot)
      if (!down && !there(i + 1)) lone += `M${r2(px(x[i]))} ${r2(py(y[i]))}h0`;
      else d += `${down ? 'L' : 'M'}${r2(px(x[i]))} ${r2(py(y[i]))}`;
      down = true;
    }
    if (lone) out.push(`<path d="${lone}" stroke="${inks[k]}" stroke-width="5.5" stroke-linecap="round">${tip}</path>`);
    if (d) out.push(`<path d="${d}" ${pen(s, k)}>${tip}</path>`);
  });
  out.push(`</g>`);
  out.push(`<rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="var(--driftlet-face)"/>`);
  // The lines at one x or one y, each label beside its line, inside the frame: a line down the chart's near the top, each a row below the last.
  let row = 0;
  for (const { l, x, y } of across) {
    const down = x !== undefined;
    if (down ? !(x >= x0 && x <= x1) : !(y >= y0 && y <= y1)) continue;
    const at = r2(down ? px(x) : py(y)), ends = down ? `x1="${at}" x2="${at}" y1="${pad.t}" y2="${pad.t + ph}"` : `x1="${pad.l}" x2="${pad.l + pw}" y1="${at}" y2="${at}"`;
    out.push(`<line ${ends} stroke="${l.color !== undefined ? esc(l.color) : muted}" stroke-width="1.5" stroke-dasharray="5 4">${l.label ? `<title>${esc(plain(l.label))}</title>` : ''}</line>`);
    if (!l.label) continue;
    const left = down && at + 6 + span(l.label) * charW > pad.l + pw;
    out.push(down
      ? `<text x="${r2(at + (left ? -6 : 6))}" y="${pad.t + 15 + 15 * row++}" text-anchor="${left ? 'end' : 'start'}" fill="${ink}">${rich(l.label, font)}</text>`
      : `<text x="${pad.l + pw - 6}" y="${r2(at + (at < pad.t + 18 ? 14 : -5))}" text-anchor="end" fill="${ink}">${rich(l.label, font)}</text>`);
  }
  // Marked points in the frame, unclipped, each label beside its dot (turned inward near an edge).
  for (const { p, x, y } of marks) {
    if (!(x >= x0 && x <= x1 && y >= y0 && y <= y1)) continue;
    const cx = r2(px(x)), cy = r2(py(y)), fill = p.color !== undefined ? esc(p.color) : ink;
    out.push(`<circle cx="${cx}" cy="${cy}" r="4.5" fill="${fill}"><title>${esc(p.label !== undefined ? plain(p.label) : `(${plainNumber(p.x)}, ${plainNumber(p.y)})`)}</title></circle>`);
    if (p.label) {
      const left = cx > pad.l + 0.7 * pw, below = cy < pad.t + 18;
      out.push(`<text x="${r2(cx + (left ? -8 : 8))}" y="${r2(cy + (below ? 17 : -8))}" text-anchor="${left ? 'end' : 'start'}" fill="${ink}">${rich(p.label, font)}</text>`);
    }
  }
  if (dropped) out.push(`<text x="${pad.l + pw - 6}" y="${pad.t + ph - 6}" text-anchor="end" fill="${muted}">${dropped} value${dropped > 1 ? 's' : ''} ≤ 0 left off the log axis</text>`);
  // Legend: a swatch in each series' colour and dash (a dot for dots), its label in ink.
  rows.forEach((row, r) => {
    const yy = (title ? 22 : 0) + 14 + r * 18;
    for (const { l, x: xx } of row) {
      const k = lines.indexOf(l);
      out.push(l.s.dots ? `<circle cx="${xx + 11}" cy="${yy - 4}" r="2.75" fill="${inks[k]}"/>` : `<line x1="${xx}" x2="${xx + 22}" y1="${yy - 4}" y2="${yy - 4}" ${pen(l.s, k)}/>`);
      out.push(`<text x="${xx + 28}" y="${yy}" fill="${ink}">${rich(l.s.label, font)}</text>`);
    }
  });
  out.push(`</svg>`);
  return out.join('');
}

// Units a terminal's readings are drawn in: each a scale from SI, by name. A current per area or a total
// (a geometry's: per metre of a cylinder's length), a charge passed in the same, a time, a voltage.
const PREFIX = { '': 1, m: 1e-3, 'µ': 1e-6, n: 1e-9, p: 1e-12 };
const TIME = { s: 1, ms: 1e-3, 'µs': 1e-6, ns: 1e-9, min: 60, h: 3600 };
const VOLT = { V: 1, mV: 1e-3 };
const PER = { planar: ['/m²', '/cm²'], cylindrical: ['/m'], total: [''] };
const AREA = { '/m²': 1, '/cm²': 1e-4, '/m': 1, '': 1 };
// ('uA/cm2' as 'µA/cm²', and the Greek mu, U+03BC, as the micro sign, U+00B5, which look alike)
const spelled = (u) => u.replace(/^[uμ]/, 'µ').replace(/2$/, '²');
const TERMINALCURVE_OPTIONS = ['x', 'y', 'out', 'current', 'time', 'voltage', 'label', 'definition'];

/**
 * One terminal's readings as a chart's series, its axes titled with what they are, which way, in what
 * unit: `lineChart(terminalCurve(sweep, 'right'))`. A current is into the device through the
 * terminal (the library's one sign rule), or out of it with `out: true`, and its title says which.
 * @param {any} source a sweep (a list of results, one per point), a branch result, or an advance
 *   result recorded with `record` (its trace)
 * @param {string} terminal the terminal's name
 * @param {{ x?: 'V' | 'current' | 't' | 'passed', y?: 'V' | 'current' | 't' | 'passed', out?: boolean, current?: string, time?: string, voltage?: 'V' | 'mV', label?: string, definition?: object }} [opts]
 *   `x` and `y` pick the readings: by default voltage and current for a sweep or a branch, time and
 *   current for a trace (`passed`, the charge since the call began, and `t` are a trace's). `current`
 *   is the unit: 'A/m²' (the default), 'mA/cm²' or 'µA/cm²' for a planar device; with a geometry its
 *   totals, 'A' (or mA, µA, nA, pA; 'A/m' along a cylinder); a charge is drawn in the same, as C.
 *   `time` is 's', 'ms', 'µs', 'ns', 'min' or 'h' (by default the one the trace's span reads best
 *   in); `voltage` 'V' or 'mV'. `label` names the series in a legend. A result copied away from its
 *   device takes its `definition` (for the geometry).
 * @returns {{ x: number[], y: number[], xlabel: string, ylabel: string, label?: string }}
 */
export function terminalCurve(source, terminal, opts) {
  options('terminalCurve', opts, TERMINALCURVE_OPTIONS);
  const { out = false, label, definition } = opts ?? {};
  const fn = 'terminalCurve';
  // The readings, by quantity, each a list per point; the first result, for its device.
  let rows, first, defaults;
  if (Array.isArray(source)) {
    need(source.length > 0, `${fn}(source, terminal): the sweep is empty`);
    source.forEach((r, k) => {
      need(isObj(r) && (r.ok === false || isObj(r.terminals)), `${fn}: sweep[${k}] is not a result (a solve's, an advance's), which carries terminals`);
      need(r.ok !== false, `${fn}: sweep[${k}] failed, so the curve has no point there: ${r.reason} (draw the points before it, sweep.slice(0, ${k}), and say on the page why it stops)`);
    });
    first = source[0];
    defaults = ['V', 'current'];
    rows = { V: [], current: [] };
  } else {
    need(isObj(source) && source.ok !== undefined, `${fn}(source, terminal): source is a sweep (a list of results), a branch result or an advance result with a trace${isObj(source) && isList(source.t) ? " (this is a trace: pass the advance's result, run, not run.trace)" : ''}`);
    need(source.ok, `${fn}: the ${source.kind} failed: ${source.reason}${source.kind === 'advance' ? " (its trace stops where it failed: say so on the page, or draw run.trace's rows yourself, saying they stop short)" : ''}`);
    need(source.kind === 'branch' || source.kind === 'advance', `${fn}: a${/^[aeiou]/.test(source.kind) ? 'n' : ''} ${source.kind} result is one point, not a curve: pass a sweep (a list of results), a branch or an advance with a trace; mark one point with lineChart's points`);
    first = source;
    defaults = source.kind === 'branch' ? ['V', 'current'] : ['t', 'current'];
    rows = source.kind === 'branch' ? { V: [], current: [] } : { t: [], V: [], current: [], passed: [] };
  }
  const names = source.kind === 'branch' ? Object.keys(source.points[0]?.terminals ?? {}) : Object.keys(first.kind === 'advance' && !Array.isArray(source) ? source.trace.terminals : first.terminals);
  need(names.includes(terminal), `${fn}: no terminal ${typeof terminal === 'string' ? `'${terminal}'` : terminal} (${names.map((n) => `'${n}'`).join(', ')})`);
  if (Array.isArray(source)) for (const r of source) (rows.V.push(r.terminals[terminal].V), rows.current.push(r.terminals[terminal].current));
  else if (source.kind === 'branch') for (const p of source.points) (rows.V.push(p.terminals[terminal].V), rows.current.push(p.terminals[terminal].current));
  else {
    const tr = source.trace, at = tr.terminals[terminal];
    Object.assign(rows, { t: tr.t, V: at.V, current: at.current, passed: at.passed });
  }
  const { x = defaults[0], y = defaults[1] } = opts ?? {};
  const have = Object.keys(rows);
  for (const [key, q] of [['x', x], ['y', y]]) need(have.includes(q), `${fn}: ${key}: '${q}' is not read here (${have.map((n) => `'${n}'`).join(', ')}${have.includes('t') ? '' : "; 't' and 'passed' are a trace's"})`);
  need(typeof out === 'boolean', `${fn}: out is true or false`);
  need(!out || [x, y].some((q) => q === 'current' || q === 'passed'), `${fn}: out turns a current over, and neither axis is one`);
  need(label === undefined || typeof label === 'string', `${fn}: label is a string`);

  // The device's geometry: per m² where planar, totals otherwise.
  let def = definition;
  if (def === undefined) {
    const owner = ownerOf(first);
    if (!owner && fromAnotherCopy(first)) throw new KitError(anotherCopy(fn, first));
    need(owner, `${fn}: this result is a copy (spread, cloned or posted), which no longer knows its device: pass its definition, ${fn}(source, '${terminal}', { definition: dev.definition })`);
    def = owner.device.definition;
  }
  need(isObj(def), `${fn}: definition is the device's definition, dev.definition`);
  const g = def.geometry, shape = g === undefined || g === 'planar' || g?.type === 'planar' ? 'planar' : g === 'cylindrical' || g?.type === 'cylindrical' ? 'cylindrical' : 'total';
  const per = PER[shape], amps = spelled(opts?.current ?? `A${per[0]}`);
  const m = /^(m|µ|n|p)?A(.*)$/.exec(amps);
  need(m && per.includes(m[2]), `${fn}: current is a unit of ${shape === 'planar' ? 'current per area' : shape === 'cylindrical' ? 'current per metre of the cylinder' : 'current (the device has a cross-section, so its currents are totals)'}: ${per.flatMap((p) => ['', 'm', 'µ'].map((q) => `'${q}A${p}'`)).join(', ')}…, got ${JSON.stringify(opts?.current)}`);
  const ampScale = PREFIX[m[1] ?? ''] / AREA[m[2]];
  const span = rows.t ? rows.t.reduce((m, t) => Math.max(m, Math.abs(t)), 0) : 1;
  const time = opts?.time ?? (span >= 3 * 3600 ? 'h' : span >= 1 ? 's' : span >= 1e-3 ? 'ms' : span >= 1e-6 ? 'µs' : 'ns');
  need(Object.hasOwn(TIME, spelled(time)), `${fn}: time is one of ${Object.keys(TIME).map((n) => `'${n}'`).join(', ')}, got ${JSON.stringify(time)}`);
  const volt = opts?.voltage ?? 'V';
  need(Object.hasOwn(VOLT, volt), `${fn}: voltage is 'V' or 'mV', got ${JSON.stringify(volt)}`);
  const sign = out ? -1 : 1, way = out ? 'out of' : 'into';
  const read = {
    t: { scale: TIME[spelled(time)], title: `time (${spelled(time)})` },
    V: { scale: VOLT[volt], title: `voltage at ${terminal} (${volt})` },
    current: { scale: ampScale / sign, title: `current ${way} ${terminal} (${amps})` },
    passed: { scale: ampScale / sign, title: `charge ${way} ${terminal} (${amps.replace('A', 'C')})` },
  };
  const of = (q) => Array.from(rows[q], (v) => v / read[q].scale);
  return { x: of(x), y: of(y), xlabel: read[x].title, ylabel: read[y].title, ...(label !== undefined ? { label } : {}) };
}
