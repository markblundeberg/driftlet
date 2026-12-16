import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY, GAS_CONSTANT, EPS0 } from '../src/index.js';
import { ohmic, half, bath, aqueous, metal, AgAgCl, IONS, semiconductor, KitError } from '../src/kit.js';
import { lineChart, terminalCurve } from '../src/plot.js';
import { pnDef, ND, NA, paths, points } from './plot-fixtures.js';

// lineChart and terminalCurve: the chart beside the level diagrams (an I–V curve, a transient). What
// a reader sees is read back off the drawn SVG through its own tick labels, as test/plot-levels does
// for the level diagrams: each drawn point against the data it was given, on linear and log axes, and
// end to end against the textbook (a short diode's Shockley current, Cottrell's transient), so a
// flipped sign, a wrong unit or a tick label away from its tick shows as a wrong number.

// A tick label's value: '0.5', '-2', '10⁻³', '2.5×10⁻⁹', '-10⁶'.
const SUP = { '⁻': '-', '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9' };
const tickValue = (s) => {
  const m = /^(-?[\d.]+×)?(-?)10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)$/.exec(s);
  if (!m) return /^-?[\d.]+$/.test(s) ? +s : NaN;
  const e = +[...m[3]].map((c) => SUP[c]).join('');
  return (m[1] ? +m[1].slice(0, -1) : m[2] ? -1 : 1) * 10 ** e;
};
const frameOf = (svg) => {
  const m = svg.match(/<rect x="([^"]*)" y="([^"]*)" width="([^"]*)" height="([^"]*)" fill="none"/);
  return { x0: +m[1], y0: +m[2], x1: +m[1] + +m[3], y1: +m[2] + +m[4] };
};
// The axes' ticks as drawn ({ px, value }), and the maps from a pixel back to a value that they imply,
// each checked against every tick of its axis (a label away from its tick fails here).
function reader(svg, { xlog = false, ylog = false } = {}) {
  const f = frameOf(svg);
  const yt = [...svg.matchAll(/<text x="([^"]*)" y="([^"]*)" text-anchor="end" fill="var\(--driftlet-muted\)">([^<]*)<\/text>/g)]
    .filter((m) => +m[1] === f.x0 - 6).map((m) => ({ px: +m[2] - 4, value: tickValue(m[3]), label: m[3] }));
  const xt = [...svg.matchAll(/<text x="([^"]*)" y="([^"]*)" text-anchor="middle" fill="var\(--driftlet-muted\)">([^<]*)<\/text>/g)]
    .filter((m) => +m[2] === f.y1 + 16).map((m) => ({ px: +m[1], value: tickValue(m[3]), label: m[3] }));
  const fit = (ts, log, name) => {
    assert.ok(ts.length >= 2, `${name}: ${ts.length} ticks`);
    for (const t of ts) assert.ok(Number.isFinite(t.value) && (!log || t.value > 0), `${name} tick '${t.label}' reads as a number`);
    const v = (t) => (log ? Math.log10(t.value) : t.value), a = ts[0], b = ts.at(-1);
    const slope = (b.px - a.px) / (v(b) - v(a));
    for (const t of ts) assert.ok(Math.abs(a.px + slope * (v(t) - v(a)) - t.px) < 0.02, `${name} tick '${t.label}' at ${t.px}, not where the others put it`);
    return (px) => {
      const u = v(a) + (px - a.px) / slope;
      return log ? 10 ** u : u;
    };
  };
  return { f, xt, yt, x: fit(xt, xlog, 'x'), y: fit(yt, ylog, 'y') };
}
// Each drawn series, by its title, as its points read back: [{ move, x, y }].
const drawn = (svg, opts) => {
  const r = reader(svg, opts), out = {};
  for (const p of paths(svg)) if (p.title) out[p.title] = points(p.d).map((q) => ({ move: q.move, x: r.x(q.px), y: r.y(q.py) }));
  return out;
};
const ylabel = (svg) => svg.match(/rotate\(-90\)[^>]*>(.*?)<\/text>/)[1].replace(/<[^>]+>/g, '');
const xlabel = (svg) => [...svg.matchAll(/<text x="[^"]*" y="[^"]*" text-anchor="middle" fill="var\(--driftlet-ink\)">(.*?)<\/text>/g)].at(-1)[1].replace(/<[^>]+>/g, '');
const refused = (f, re) => assert.throws(f, (e) => e instanceof KitError && re.test(e.message), re);

test('lineChart: each point drawn reads back, through the tick labels, to the value it was given', () => {
  // Linear axes over three scales (tick labels plain, and as powers of ten where they'd be long); a NaN
  // breaks the line; y runs up the page and x to the right.
  for (const scale of [1, 3e-9, 2e7]) {
    const x = Array.from({ length: 41 }, (_, k) => -1 + k * 0.2), y = x.map((v) => scale * Math.sin(v));
    y[20] = NaN;
    const svg = lineChart([{ x, y, label: 'sin' }, { x, y: x.map((v) => -0.5 * scale * v), label: 'line', dash: true }], { xlabel: 'x (m)', ylabel: 'y (V)' });
    const L = drawn(svg), r = reader(svg), tol = (k) => 0.01 * Math.abs((r.y(0) - r.y(1)) * k); // 0.01 px, in value
    assert.deepEqual(Object.keys(L), ['sin', 'line']);
    assert.equal(L.sin.length, 40, 'a point per finite value');
    assert.deepEqual(L.sin.filter((p) => p.move).length, 2, 'the NaN breaks it in two');
    const finite = x.map((v, k) => [v, y[k]]).filter(([, v]) => Number.isFinite(v));
    finite.forEach(([xv, yv], k) => {
      assert.ok(Math.abs(L.sin[k].x - xv) < 0.01 * Math.abs(r.x(1) - r.x(0)), `x ${L.sin[k].x} for ${xv}`);
      assert.ok(Math.abs(L.sin[k].y - yv) < tol(1), `scale ${scale}: y ${L.sin[k].y} for ${yv}`);
    });
    for (const t of [r.yt, r.xt]) for (let k = 1; k < t.length; k++) assert.ok(t[k].value > t[k - 1].value, 'ticks rise');
    assert.ok(r.yt[1].px < r.yt[0].px && r.xt[1].px > r.xt[0].px, 'y up the page, x to the right');
    if (scale !== 1) assert.ok(r.yt.some((t) => /×10|10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]/.test(t.label)), `scale ${scale}: ${r.yt.map((t) => t.label)}`);
    // the dashed series is dashed, in the legend too
    assert.match(svg, /<path d="[^"]*" stroke="[^"]*" stroke-width="2" stroke-dasharray="7 5"><title>line<\/title>/);
    assert.equal(svg.match(/<line [^>]*stroke-dasharray="7 5"\/>/g)?.length, 1);
  }
});

test('lineChart: log axes, ticked in decades or at 1, 2, 5, and the values ≤ 0 they leave off said on the chart', () => {
  const x = Array.from({ length: 51 }, (_, k) => k * 0.1), y = x.map((v) => 10 ** (3 * v - 9));
  y[0] = 0;
  y[1] = -1e-9;
  const svg = lineChart({ x, y, label: 'exp' }, { xlabel: 'V (V)', ylabel: '|I| (A/m²)', ylog: true });
  const L = drawn(svg, { ylog: true }), r = reader(svg, { ylog: true });
  assert.equal(L.exp.length, 49);
  const decadesPerPx = Math.log10(r.y(r.f.y0) / r.y(r.f.y1)) / (r.f.y1 - r.f.y0); // (0.01 px rounding: 5e-4 decades here)
  for (const [k, p] of L.exp.entries()) assert.ok(Math.abs(Math.log10(p.y) - Math.log10(y[k + 2])) < 0.011 * decadesPerPx, `${p.y} for ${y[k + 2]}`);
  assert.ok(r.yt.every((t) => /^10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+$/.test(t.label)), `whole decades: ${r.yt.map((t) => t.label)}`);
  assert.match(svg, />2 values ≤ 0 left off the log axis</);
  // A log axis under two decades: 1, 2 and 5 of each, written plainly; decades within 0.001…10⁴ plainly.
  const short = lineChart({ x: [1, 2, 3], y: [2, 9, 30] }, { xlabel: 't (s)', ylabel: 'c (mM)', ylog: true });
  assert.deepEqual(reader(short, { ylog: true }).yt.map((t) => t.label), ['2', '5', '10', '20']);
  assert.doesNotMatch(short, /left off/);
  const both = lineChart({ x: [0.3, 3, 30], y: [700, 200, 70] }, { xlabel: 't (ms)', ylabel: 'I (A/m²)', xlog: true, ylog: true });
  assert.deepEqual(reader(both, { xlog: true, ylog: true }).xt.map((t) => t.label), ['0.5', '1', '2', '5', '10', '20']);
  // Three decades and more: whole decades, written plainly from 0.001 to 10⁴.
  assert.deepEqual(reader(lineChart({ x: [0, 1], y: [1e-3, 10] }, { xlabel: 'x', ylabel: 'c (M)', ylog: true }), { ylog: true }).yt.map((t) => t.label), ['0.001', '0.01', '0.1', '1', '10']);
  // Within a decade: the linear axis's round values, each at its place on the log scale (read back above).
  assert.deepEqual(reader(lineChart({ x: [0, 1], y: [1.2, 1.9] }, { xlabel: 'x', ylabel: 'y', ylog: true }), { ylog: true }).yt.map((t) => t.label), ['1.2', '1.4', '1.6', '1.8']);
  // xlim and ylim are in the data's units, > 0 on a log axis.
  const zoom = lineChart({ x, y }, { xlabel: 'V (V)', ylabel: '|I| (A/m²)', ylog: true, ylim: [1e-6, 1e3], xlim: [1, 4] });
  const z = reader(zoom, { ylog: true });
  assert.ok(Math.abs(z.y(z.f.y1) - 1e-6) < 1e-9 && Math.abs(z.y(z.f.y0) / 1e3 - 1) < 1e-3 && Math.abs(z.x(z.f.x0) - 1) < 1e-3 && Math.abs(z.x(z.f.x1) - 4) < 1e-3);
  refused(() => lineChart({ x, y }, { xlabel: 'V', ylabel: 'I', ylog: true, ylim: [0, 1] }), /ylim on a log axis is > 0/);
});

test('terminalCurve on a sweep: the current into the terminal, as the result says, and the chart reads Shockley', () => {
  const dev = compile(pnDef());
  let s = dev.solve();
  const sweep = [0, 0.1, 0.2, 0.3, 0.4, 0.5].map((V) => (s = dev.solve({ from: s, V: { right: V } })));
  const c = terminalCurve(sweep, 'right');
  assert.deepEqual(c.x, sweep.map((r) => r.terminals.right.V));
  assert.deepEqual(c.y, sweep.map((r) => r.terminals.right.current));
  assert.equal(c.xlabel, 'voltage at right (V)');
  assert.equal(c.ylabel, 'current into right (A/m²)');
  // Forward bias with the p side on the right: positive into the right, negative into the left.
  assert.ok(c.y.at(-1) > 1000 && terminalCurve(sweep, 'left').y.at(-1) < -1000);
  const out = terminalCurve(sweep, 'right', { out: true, current: 'mA/cm²', label: 'out' });
  assert.equal(out.ylabel, 'current out of right (mA/cm²)');
  out.y.forEach((v, k) => assert.ok(Math.abs(v - -c.y[k] / 10) <= 1e-12 * Math.abs(c.y[k]), 'mA/cm² is A/m² over 10'));
  assert.equal(out.label, 'out');
  assert.equal(terminalCurve(sweep, 'right', { current: 'uA/cm2' }).ylabel, 'current into right (µA/cm²)');
  // (the Greek mu, U+03BC, typed for the micro sign, U+00B5, which looks the same in the refusal)
  assert.equal(terminalCurve(sweep, 'right', { current: '\u03bcA/cm²' }).ylabel, 'current into right (µA/cm²)');
  assert.equal(terminalCurve(sweep, 'right', { x: 'current', y: 'V', voltage: 'mV' }).ylabel, 'voltage at right (mV)');

  // End to end: the chart read at 0.5 V against Shockley's short diode (templates-semiconductors.md's junction:
  // each side's quasi-neutral width in place of a diffusion length, n_i from the same band data).
  const svg = lineChart(c);
  assert.equal(ylabel(svg), 'current into right (A/m²)');
  assert.equal(xlabel(svg), 'voltage at right (V)');
  assert.deepEqual(drawn(svg), {}, 'a lone unlabelled series has no title');
  const r = reader(svg), line = points(paths(svg).find((q) => q.d.startsWith('M')).d);
  const at05 = { V: r.x(line.at(-1).px), I: r.y(line.at(-1).py) };
  const si = semiconductor('Si').materials.Si, e = si.species['e-'], h = si.species['h+'], VT = (GAS_CONSTANT * 300) / FARADAY;
  const ni2 = e.cRef * h.cRef * Math.exp(-h.mu0 / (GAS_CONSTANT * 300));
  const w = Math.sqrt(((2 * si.epsr * EPS0 * (VT * Math.log((ND * NA) / ni2) - 0.5)) / FARADAY) * (1 / ND + 1 / NA));
  const J = FARADAY * ni2 * (e.D / (NA * (1e-6 - (w * ND) / (ND + NA))) + h.D / (ND * (1e-6 - (w * NA) / (ND + NA)))) * Math.expm1(0.5 / VT);
  assert.ok(Math.abs(at05.V - 0.5) < 1e-3, `${at05.V}`);
  // (2198 against 2248: the depletion approximation's 2%, as the template prints)
  assert.ok(Math.abs(at05.I / J - 1) < 0.03, `read ${at05.I}, Shockley ${J}`);
  assert.ok(Math.abs(at05.I / sweep.at(-1).terminals.right.current - 1) < 1e-3, 'the chart reads the result');
});

test('terminalCurve on a trace: a potential step read off the chart is Cottrell, the time in ms', () => {
  // llms.txt's electrode template: Fe²⁺ oxidised at a step 0.5 V past rest, diffusion-limited.
  const bulk = { 'K+': 500, 'Cl-': 535, 'Fe3+': 5, 'Fe2+': 10 };
  const dev = compile({
    T: 298.15,
    library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'layer', material: 'water', length: 20e-6, c0: bulk }],
    interfaces: { 'Pt|layer': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.5 }), right: bath(bulk, { reference: AgAgCl, V: 0 }) },
    grid: { hmin: 10e-9, hmax: 0.5e-6 },
  });
  const rest = dev.solve({ I: { left: 0 } }), E = rest.terminals.left.V;
  const run = dev.advance({ from: dev.solve({ from: rest, V: { left: E } }), by: 0.03, V: { left: E + 0.5 }, record: { times: [3e-3, 1e-2, 2e-2, 3e-2] } });
  const c = terminalCurve(run, 'left', { label: 'driftlet' });
  assert.equal(c.xlabel, 'time (ms)');
  assert.equal(c.ylabel, 'current into left (A/m²)');
  assert.deepEqual(c.x, run.trace.t.map((t) => t / 1e-3));
  const cottrell = (tms) => FARADAY * 10 * Math.sqrt(IONS['Fe2+'].D / (Math.PI * tms * 1e-3));
  const svg = lineChart([c, { x: c.x, y: c.x.map((t) => (t > 0 ? cottrell(t) : NaN)), dash: true, label: 'Cottrell' }], { ylim: [0, 400] });
  const L = drawn(svg);
  // Anodic (oxidation) at the working electrode: positive into it. At 3–30 ms the depletion layer is
  // still thin against the 20 µm layer (1% off by about 0.1 s): Cottrell within a percent.
  for (const p of L.driftlet.slice(1)) assert.ok(Math.abs(p.y / cottrell(p.x) - 1) < 0.01, `${p.x} ms: ${p.y}, Cottrell ${cottrell(p.x)}`);
  assert.equal(terminalCurve(run, 'left', { time: 's' }).xlabel, 'time (s)');
  const q = terminalCurve(run, 'left', { y: 'passed', out: true });
  assert.equal(q.ylabel, 'charge out of left (C/m²)');
  q.y.forEach((v, k) => assert.equal(v, -run.trace.terminals.left.passed[k]));
  assert.deepEqual(terminalCurve(run, 'left', { x: 'V', y: 'current' }).x, run.trace.terminals.left.V);
});

test('terminalCurve on a branch, and the units of a device with a cross-section', () => {
  const dev = compile(pnDef());
  const br = dev.branch({ from: dev.solve(), terminal: 'right', to: 0.3, stability: false });
  const c = terminalCurve(br, 'right');
  assert.deepEqual(c.y, br.points.map((p) => p.terminals.right.current));
  assert.equal(c.xlabel, 'voltage at right (V)');
  // A sphere's currents are totals (A); a cylinder's per metre of its length (A/m).
  for (const [geometry, unit, wrong] of [[{ type: 'spherical', r0: 1e-6 }, 'A', 'mA/cm²'], [{ type: 'cylindrical', r0: 1e-6 }, 'A/m', 'A']]) {
    const g = compile({ ...pnDef(), geometry });
    const r = [g.solve({ V: { right: 0.2 } })];
    assert.equal(terminalCurve(r, 'right').ylabel, `current into right (${unit})`);
    refused(() => terminalCurve(r, 'right', { current: wrong }), /current is a unit of/);
  }
  const sph = [compile({ ...pnDef(), geometry: { type: 'spherical', r0: 1e-6 } }).solve({ V: { right: 0.2 } })];
  assert.equal(terminalCurve(sph, 'right', { current: 'nA' }).y[0], sph[0].terminals.right.current / 1e-9);
  refused(() => terminalCurve([compile(pnDef()).solve()], 'right', { current: 'A' }), /current per area: 'A\/m²'/);
});

test('terminalCurve: what it refuses, naming the fix', () => {
  const dev = compile(pnDef());
  const ok = dev.solve(), bad = dev.solve({ from: ok, V: { right: 0.2 }, numerics: { maxIterations: 1 } });
  assert.equal(bad.ok, false);
  refused(() => terminalCurve([ok, bad], 'right'), /sweep\[1\] failed[^]*sweep\.slice\(0, 1\)/);
  refused(() => terminalCurve(ok, 'right'), /a solve result is one point, not a curve[^]*points/);
  refused(() => terminalCurve([], 'right'), /the sweep is empty/);
  refused(() => terminalCurve([ok], 'p'), /no terminal 'p' \('left', 'right'\)/);
  refused(() => terminalCurve([ok], 'right', { y: 'passed' }), /'passed' is not read here[^]*a trace's/);
  refused(() => terminalCurve([ok], 'right', { x: 'V', y: 'V', out: true }), /out turns a current over/);
  refused(() => terminalCurve([ok], 'right', { time: 'hours' }), /time is one of/);
  refused(() => terminalCurve([ok], 'right', { sign: -1 }), /"sign" is not an option/);
  refused(() => terminalCurve([{ ...ok }], 'right'), /a copy[^]*definition: dev\.definition/);
  assert.equal(terminalCurve([{ ...ok }], 'right', { definition: dev.definition }).y[0], ok.terminals.right.current);
  const run = dev.advance({ from: ok, by: 1e-9, record: { every: 5e-10 } });
  refused(() => terminalCurve(run.trace, 'right'), /pass the advance's result, run, not run\.trace/);
});

test('lineChart: an axis end left open is the data\'s, [0, null] a floor alone', () => {
  const s = { x: [1, 2, 3], y: [5, 8, 20] }, t = { xlabel: 'x (m)', ylabel: 'y (V)' };
  const ticks = (svg) => [...svg.matchAll(/text-anchor="end" fill="[^"]*">([^<]+)<\/text>/g)].map((m) => Number(m[1]));
  const floor = ticks(lineChart(s, { ...t, ylim: [0, null] })), roof = ticks(lineChart(s, { ...t, ylim: [undefined, 10] }));
  assert.equal(floor[0], 0);
  assert.ok(Math.max(...floor) >= 20, `${floor}`);
  assert.ok(Math.max(...roof) === 10 && Math.min(...roof) > 0, `${roof}`);
  assert.equal(lineChart(s, { ...t, ylim: null, xlim: [null, null] }).replace(/plot-\w+-\d+/g, ''), lineChart(s, t).replace(/plot-\w+-\d+/g, ''), 'both open: the fitted axes');
  assert.doesNotMatch(lineChart(s, { ...t, ylim: [30, null] }), /NaN|Infinity/, 'an end past the data still draws');
  // a limit guessed a thousand times too small would leave the frame empty: that end is the data's, the other stays
  const big = { x: [1, 2, 3], y: [570, 800, 1100] }, tall = ticks(lineChart(big, { ...t, ylim: [0, 1.25] })), under = ticks(lineChart(big, { ...t, ylim: [2000, 3000] }));
  assert.ok(tall[0] === 0 && Math.max(...tall) >= 1000, `${tall}`);
  assert.ok(Math.min(...under) < 1100 && Math.max(...under) === 3000, `${under}`);
  assert.equal(Math.max(...ticks(lineChart([big, s], { ...t, ylim: [0, 10] }))), 10, 'one curve inside: the limit stands');
  // one curve above the frame and one below it, or a line that passes its corner by: fitted, not empty; one that crosses with no point inside stands
  const between = ticks(lineChart([big, s], { ...t, ylim: [100, 200] })), corner = { x: [0, 10], y: [0, 10] }, past = ticks(lineChart(corner, { ...t, xlim: [2, 3], ylim: [7, 8] })), through = ticks(lineChart(corner, { ...t, xlim: [2, 3], ylim: [2, 3] }));
  assert.ok(Math.min(...between) <= 100 && Math.max(...between) >= 1000, `${between}`);
  assert.ok(Math.min(...past) === 0 && Math.max(...past) === 10, `${past}`);
  assert.ok(Math.min(...through) === 2 && Math.max(...through) === 3, `${through}`);
  // a line that crosses a frame it has no point in is zoomed on as asked; dots that miss it are no line, so they're fitted
  const steep = { x: [0, 1, 2], y: [-1, 1, 2] }, zoomed = ticks(lineChart(steep, { ...t, xlim: [0.4, 1.5], ylim: [-0.1, 0.1] })), dots = ticks(lineChart({ x: [1, 2], y: [-1, 1], dots: true }, { ...t, ylim: [-0.1, 0.1] }));
  assert.ok(Math.min(...zoomed) === -0.1 && Math.max(...zoomed) === 0.1, `${zoomed}`);
  assert.ok(Math.min(...dots) === -1 && Math.max(...dots) === 1, `${dots}`);
  // far below a frame with no 0 in it, both ends are guesses
  assert.ok(Math.max(...ticks(lineChart(s, { ...t, ylim: [5000, 7000] }))) <= 25);
  refused(() => lineChart(s, { ...t, ylim: [0, 'auto'] }), /ylim must be \[lo, hi\]/);
  refused(() => lineChart(s, { ...t, ylog: true, ylim: [0, null] }), /ylim on a log axis is > 0; got \[0, null\]/);
});

test("lineChart: a series or the options may be an object of a class, the fields getters", () => {
  class Sweep { get x() { return [1, 2]; } get y() { return [3, 4]; } get label() { return 'a sweep'; } }
  const t = { xlabel: 'x', ylabel: 'y' }, bare = (svg) => svg.replace(/plot-\w+-\d+/g, '');
  assert.equal(bare(lineChart(new Sweep(), t)), bare(lineChart({ x: [1, 2], y: [3, 4], label: 'a sweep' }, t)));
  class Axes { get xlabel() { return 'x'; } get ylabel() { return 'y'; } get xlog() { return true; } get ylim() { return [0, 20]; } }
  assert.equal(bare(lineChart(new Sweep(), new Axes())), bare(lineChart(new Sweep(), { ...t, xlog: true, ylim: [0, 20] })));
});

test('lineChart: a series that names no colour isn\'t drawn in one the others have', () => {
  const s = { x: [0, 1], y: [0, 1] }, t = { xlabel: 'x', ylabel: 'y' };
  const strokes = (list) => [...lineChart(list, t).matchAll(/<path d="[^"]*" stroke="([^"]*)"/g)].map((m) => m[1]);
  const two = strokes([{ ...s, label: 'microphone' }, { ...s, label: 'output', role: 'electron' }]);
  assert.equal(two[1], 'var(--driftlet-electron)');
  assert.notEqual(two[0], two[1]);
  assert.equal(new Set(strokes([s, s, { ...s, role: 'electron' }, { ...s, role: 'cation' }, s])).size, 5);
  assert.deepEqual(strokes([s, s]), ['var(--driftlet-electron)', 'var(--driftlet-cation-1)'], 'and in the palette\'s order where none does');
});

test('lineChart: axis titles are required, carried by the series or given; mismatched ones refused', () => {
  const a = { x: [0, 1], y: [0, 1] };
  refused(() => lineChart(a), /give xlabel, the x axis's title with its unit/);
  refused(() => lineChart(a, { xlabel: 'V (V)' }), /give ylabel/);
  refused(() => lineChart([{ ...a, xlabel: 'time (ms)', ylabel: 'I' }, { ...a, xlabel: 'time (s)', ylabel: 'I' }]), /different xlabels, 'time \(ms\)' and 'time \(s\)'/);
  assert.match(lineChart([{ ...a, xlabel: 'time (ms)', ylabel: 'I' }, { ...a, xlabel: 'time (s)', ylabel: 'I' }], { xlabel: 't' }), /<svg/);
  refused(() => lineChart({ ...a, yAxis: 'right' }, { xlabel: 'x', ylabel: 'y' }), /series\.yAxis is not a series field \(x, y, label, color, role, slot, dash, dots/);
  refused(() => lineChart([a, { x: [0, 1, 2], y: [0, 1] }], { xlabel: 'x', ylabel: 'y' }), /series\[1\] has 3 x and 2 y/);
  refused(() => lineChart({ x: [0, 1], y: [0, '1'] }, { xlabel: 'x', ylabel: 'y' }), /y\[1\] is '1', not a number/);
  refused(() => lineChart([], { xlabel: 'x', ylabel: 'y' }), /the list is empty/);
  refused(() => lineChart(a, { xlabel: 'x', ylabel: 'y', range: [0, 1] }), /"range" is not an option/);
  refused(() => lineChart(a, { xlabel: 'x', ylabel: 'y', points: [{ x: 0 }] }), /points\[0\] is \{ x, y, label \}/);
});

test("lineChart: a look spelled another library's way draws, and never costs the page its chart", () => {
  const x = [0, 1, 2], a = { x, y: x }, t = { xlabel: 'x', ylabel: 'y' }, same = (s, as, o = t) => assert.equal(lineChart(s, o).replace(/driftlet-plot-[\w-]+/g, ''), lineChart(as, t).replace(/driftlet-plot-[\w-]+/g, ''));
  const dashes = (dash) => /stroke-dasharray="([^"]*)"/.exec(lineChart({ ...a, dash }, t))?.[1];
  for (const [dash, drawn] of [['5 4', '5 4'], ['2,3', '2 3'], ['6px 4px', '6 4'], [[2, 3], '2 3'], [4, '4'], [true, '7 5'], ['dashed', '7 5'], ['"><script>', '7 5'], [false, undefined], ['', undefined], ['none', undefined], ['solid', undefined], [0, undefined], [[], undefined], [null, undefined]]) assert.equal(dashes(dash), drawn, JSON.stringify(dash));
  same({ ...a, name: 'n', strokeDasharray: '7 5', strokeWidth: 3, opacity: 0.5 }, { ...a, label: 'n', dash: true });
  same({ ...a, label: 'n', name: 'other', stroke: 'red' }, { ...a, label: 'n', color: 'red' });
  same({ ...a, marker: true }, { ...a, dots: true });
  same({ ...a, role: 'cation', color: 'red' }, { ...a, color: 'red' });
  same({ ...a, role: 'cathode' }, a);
  same({ ...a, slot: 2 }, a);
  same({ ...a, color: 2 }, a);
  same([{ ...a, role: 'hole' }, { ...a, role: 'e-' }], [{ ...a, role: 'cation' }, { ...a, role: 'electron' }]);
  same(a, a, { ...t, legend: true, grid: true });
  lineChart(a, { ...t, points: [{ x: 1, y: 1, label: 2, size: 6 }], bands: [{ x0: 0, x1: 1, name: 'n', opacity: 0.2 }], lines: [{ y: 1, dash: '4 2', width: 1 }] });
});

test('lineChart: legend, colours, dots, marked points, zero lines, and an accessible name', () => {
  const x = [-1, 0, 1, 2];
  const svg = lineChart(
    [{ x, y: [-1, 0, 1, 4], label: 'C_{dl}' }, { x, y: [1, 1, 1, 1], label: 'Na⁺', role: 'cation' }, { x, y: [0, 2, 0, 2], label: 'data', dots: true, color: '#123456' }],
    { xlabel: 'V (V)', ylabel: 'I (A/m²)', title: 'a <chart>', xlim: [-1, 2], points: [{ x: 1, y: 1, label: 'MPP' }, { x: 3, y: 1, label: 'off' }] },
  );
  assert.match(svg, /^<svg [^>]*role="img"[^>]*aria-label="a &lt;chart&gt;: I \(A\/m²\) against V \(V\): C_dl, Na⁺, data"/);
  for (const tag of ['svg', 'g', 'path', 'text', 'tspan', 'style', 'clipPath', 'title', 'circle']) {
    const open = svg.match(new RegExp(`<${tag}[ >]`, 'g'))?.length ?? 0, close = svg.match(new RegExp(`</${tag}>`, 'g'))?.length ?? 0;
    const selfClosed = svg.match(new RegExp(`<${tag}[^>]*/>`, 'g'))?.length ?? 0;
    assert.equal(open, close + selfClosed, tag);
  }
  // Colours: the theme's in turn, a species' by its role, or the one given.
  assert.match(svg, /stroke="var\(--driftlet-electron\)" stroke-width="2.4"><title>C_dl/);
  assert.match(svg, /stroke="var\(--driftlet-cation-1\)"[^>]*><title>Na⁺/);
  assert.match(svg, /<path d="(M[\d.]+ [\d.]+h0){4}" stroke="#123456" stroke-width="5.5"/);
  // The legend: a subscript lowered, a dot for the dots.
  assert.match(svg, />C<tspan dy="3.6" font-size="9">dl<\/tspan><\/text>/);
  assert.match(svg, /<circle cx="[^"]*" cy="[^"]*" r="2.75" fill="#123456"\/>/);
  // The point in view is marked and labelled; the one outside isn't drawn.
  assert.match(svg, /<circle [^>]*r="4.5" fill="var\(--driftlet-ink\)"><title>MPP<\/title><\/circle>/);
  assert.doesNotMatch(svg, />off</);
  // Zero lines darker than the grid, where a current changes sign.
  const f = frameOf(svg), r = reader(svg);
  const zeroY = r.yt.find((t) => t.value === 0).px, zeroX = r.xt.find((t) => t.value === 0).px;
  assert.match(svg, new RegExp(`<line x1="${f.x0}" x2="${f.x1}" y1="${zeroY}" y2="${zeroY}" stroke="var\\(--driftlet-face\\)"/>`));
  assert.match(svg, new RegExp(`<line x1="${zeroX}" x2="${zeroX}" [^>]*stroke="var\\(--driftlet-face\\)"/>`));
  // A series with no points yet (an animation's first frame) draws nothing, and is still in the legend.
  const empty = lineChart([{ x: [], y: [], label: 'seen' }, { x, y: x, label: 'theory', dash: true }], { xlabel: 'x', ylabel: 'y' });
  assert.equal(paths(empty).length, 1);
  assert.match(empty, />seen<\/text>/);
  // A lone series has its label in a legend too (a formula has to say it is one on the plot); without one, none.
  assert.match(lineChart({ x, y: x, label: 'formula' }, { xlabel: 'x', ylabel: 'y' }), /<line x1="8"[\s\S]*>formula<\/text>/);
  assert.doesNotMatch(lineChart({ x, y: x }, { xlabel: 'x', ylabel: 'y' }), /<line x1="8"/);
});

test('lineChart: bands and lines sit, read back through the tick labels, at the values given, on linear and log axes', () => {
  const x = Array.from({ length: 21 }, (_, k) => 1 + k), y = x.map((v) => 10 * v);
  for (const log of [false, true]) {
    const bands = [{ x0: 2, x1: 5, label: 'a layer' }, { x0: 5, x1: 12, label: 'another', color: 'pink' }], lines = [{ x: 7, label: 'now' }, { y: 60, label: 'a_{limit}' }];
    const svg = lineChart({ x, y, label: 'c' }, { xlabel: 'x (nm)', ylabel: 'c (mM)', xlog: log, ylog: log, bands, lines });
    const r = reader(svg, { xlog: log, ylog: log }), at = (a, b) => assert.ok(Math.abs(a / b - 1) < 2e-3, `read ${a}, given ${b}`);
    const shaded = [...svg.matchAll(/<rect x="([^"]*)" y="[^"]*" width="([^"]*)" height="[^"]*" fill="([^"]*)"><title>([^<]*)<\/title>/g)];
    assert.deepEqual(shaded.map((m) => [m[3], m[4]]), [['var(--driftlet-band)', 'a layer'], ['pink', 'another']]);
    shaded.forEach((m, k) => { at(r.x(+m[1]), bands[k].x0); at(r.x(+m[1] + +m[2]), bands[k].x1); });
    const down = /<line x1="([^"]*)" x2="\1" [^>]*stroke-dasharray="5 4"><title>now</.exec(svg), across = /y1="([^"]*)" y2="\1" [^>]*stroke-dasharray="5 4"><title>a_limit</.exec(svg);
    at(r.x(+down[1]), 7);
    at(r.y(+across[1]), 60);
    for (const word of ['a layer', 'another', 'now']) assert.ok(svg.includes(`>${word}</text>`), `${word} is written on the chart`);
    assert.ok(svg.indexOf('a layer') < svg.indexOf('<path'), 'the bands lie under the curve');
    assert.equal(Object.keys(drawn(svg, { xlog: log, ylog: log })).length, 1, 'no more curves than were given');
  }
});

test('lineChart: the axes fit a band and a line past the data; a window cuts them; a band from 0 starts at a log axis\'s edge', () => {
  const s = { x: [0, 1], y: [0, 1] }, t = { xlabel: 'x', ylabel: 'y' };
  const wide = reader(lineChart(s, { ...t, bands: [{ x0: -1, x1: 0 }], lines: [{ x: 3 }, { y: 4 }] }));
  assert.ok(Math.abs(wide.x(wide.f.x0) + 1) < 1e-2 && Math.abs(wide.x(wide.f.x1) - 3) < 1e-2 && wide.y(wide.f.y0) > 4, 'both in the frame');
  const cut = lineChart(s, { ...t, xlim: [0, 1], ylim: [0, 1], bands: [{ x0: 0.5, x1: 9, label: 'in part' }, { x0: 2, x1: 3, label: 'out' }], lines: [{ x: 3, label: 'off' }, { y: 4, label: 'above' }] });
  const c = reader(cut), m = /<rect x="([^"]*)" y="[^"]*" width="([^"]*)" height="[^"]*" fill="var\(--driftlet-band\)"/.exec(cut);
  assert.ok(Math.abs(c.x(+m[1]) - 0.5) < 1e-2 && Math.abs(+m[1] + +m[2] - c.f.x1) < 0.02, 'cut at the frame');
  assert.doesNotMatch(cut, />(out|off|above)</);
  const three = lineChart(s, { ...t, bands: [0, 0.2, 0.6].map((x0, k) => ({ x0, x1: [0.2, 0.6, 1][k], label: 'nip'[k] })) });
  assert.deepEqual([...three.matchAll(/fill="([^"]*)"><title>([nip])<\/title>/g)].map((m) => m[1]), ['var(--driftlet-band)', 'transparent', 'var(--driftlet-band)'], 'of bands that touch, every other one is shaded');
  assert.equal(three.match(/stroke-dasharray="2 3"/g).length, 2, 'and each edge inside the frame is drawn, once');
  const log = lineChart({ x: [1, 1000], y: [1, 2] }, { ...t, xlog: true, bands: [{ x0: 0, x1: 10, label: 'early' }] }), l = reader(log, { xlog: true });
  const e = /<rect x="([^"]*)" y="[^"]*" width="([^"]*)"/.exec(log);
  assert.ok(+e[1] === l.f.x0 && Math.abs(l.x(+e[1] + +e[2]) / 10 - 1) < 1e-2);
});

test('lineChart: what bands and lines refuse, naming the fix', () => {
  const s = { x: [1, 2], y: [1, 2] }, t = { xlabel: 'x', ylabel: 'y' }, no = (opts, re) => refused(() => lineChart(s, { ...t, ...opts }), re);
  no({ bands: [{ x0: 2, x1: 1 }] }, /bands\[0\] is \{ x0, x1, label \}, finite numbers with x0 < x1/);
  no({ bands: [{ x0: 1, x1: 2, y0: 0 }] }, /bands\[0\]\.y0 is not a band field \(x0, x1, label, color\)/);
  no({ lines: [{ x: 1, y: 1 }] }, /lines\[0\] is \{ x, label \}[^]*or \{ y, label \}/);
  no({ lines: [{ x: [1, 2], y: [1, 2] }] }, /a curve is a series, and may be dashed/);
  no({ lines: [{ x: 1, slope: 2 }] }, /lines\[0\]\.slope is not a line field/);
  no({ lines: [{ y: 0 }], ylog: true }, /lines\[0\] is at 0, off a log axis/);
  no({ bands: [{ x0: -1, x1: 0 }], xlog: true }, /bands\[0\] ends at 0, off a log axis/);
  no({ vlines: [1] }, /"vlines" is not an option/);
});

test('lineChart: a line of one point, a live chart\'s first, is drawn as a dot, as is one alone between gaps', () => {
  const t = { xlabel: 'x', ylabel: 'y' }, lone = (svg) => [...svg.matchAll(/<path d="((?:M[\d. ]+h0)+)"[^>]*stroke-linecap="round"/g)].map((m) => m[1].split('M').length - 1);
  assert.deepEqual(lone(lineChart([{ x: [0.5], y: [1], label: 'so far' }, { x: [0, 1], y: [0, 2], label: 'formula', dash: true }], t)), [1]);
  const gaps = lineChart({ x: [0, 1, 2, 3, 4], y: [1, NaN, 2, NaN, 3] }, t);
  assert.deepEqual(lone(gaps), [3]);
  assert.deepEqual(lone(lineChart({ x: [0, 1, 2, 3], y: [1, 2, NaN, 3] }, t)), [1]);
});

test('lineChart: over a narrow range of large values each tick\'s label is its own, and a constant is drawn flat', () => {
  const labels = (y, opts) => [...lineChart({ x: [0, 1], y }, { xlabel: 'x', ylabel: 'y', ...opts }).matchAll(/text-anchor="end"[^>]*>([^<]*)</g)].map((m) => m[1]);
  for (const y of [[3.9641, 3.9642], [1e6, 1e6 + 3], [0.0012341, 0.0012342], [5.4321e-7, 5.4323e-7], [4.00001e12, 4.00003e12]]) {
    const at = labels(y);
    assert.ok(at.length >= 3 && new Set(at).size === at.length, `${y}: ${at}`);
    assert.ok(at.every((s) => [...s].length <= 14), `${y}: ${at}`);
  }
  assert.deepEqual(labels([0, 3e-6]), ['0', '10⁻⁶', '2×10⁻⁶', '3×10⁻⁶'], 'as they were');
  // (a solver's last digits about 300 aren't a curve; and a small constant isn't drawn as 0)
  assert.deepEqual(labels([300, 300 + 1e-7]), ['280', '300', '320']);
  for (const [y, ylim] of [[3e-6, [0, null]], [1e23, [1e23, null]], [-1e23, [null, null]], [1e23, [null, null]]]) {
    const svg = lineChart({ x: [0, 1], y: [y, y] }, { xlabel: 'x', ylabel: 'y', ylim });
    assert.doesNotMatch(svg, /NaN/); assert.ok(labels([y, y], { ylim }).length >= 2, `${y} with ${ylim}`);
  }
  assert.equal(labels([3e-6, 3e-6], { ylim: [0, null] }).at(-1), '3×10⁻⁶');
  assert.ok(new Set(labels([1, 1 + 4e-7])).size > 2, 'under a millionth, but a curve');
  assert.ok(new Set(labels([1.1e-22, 1.5e-22], { ylog: true })).size > 2, 'and on a short log axis');
  assert.deepEqual(labels([3e-6, 3e-6]), ['2.8×10⁻⁶', '3×10⁻⁶', '3.2×10⁻⁶']);
});
