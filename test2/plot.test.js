import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { half, bath, traces, typeset, speciesRole, KitError } from '../src2/kit.js';
import { bandDiagram, levelChart, labelParts, themeColor } from '../src2/plot.js';
import { cell, pn, silver } from './plot-fixtures.js';

// 1.x's test/plot.test.js on 2.0 results: plot-ready traces, and the SVG level diagram drawn from
// them. Where 2.0 differs: every region is named by the user (1.x's unnamed 'region k' drew its
// material), a trace's y is a plain array (2.0's results are plain), and refusals are KitErrors.

test('traces: a line per level, colour slots that follow the species, regions and a range', () => {
  const r = cell();
  const tr = traces(r, { phi: true, levels: [{ half: silver, label: 'Ag+/Ag' }] });
  assert.deepEqual(
    tr.series.map((s) => [s.id, s.kind, s.role, s.slot]),
    [
      ['V:Ag+', 'level', 'cation', 0],
      ['Vstd:Ag+', 'standard', 'cation', 0],
      ['V:NO3-', 'level', 'anion', 0],
      ['Vstd:NO3-', 'standard', 'anion', 0],
      ['V:e-', 'level', 'electron', 0], // a metal's Fermi level, with no standard level
      ['phi', 'phi', 'phi', 0],
      ['level:0', 'redox', 'redox', 0],
    ],
  );
  // Showing fewer species doesn't repaint the rest; a couple's two levels share a colour.
  assert.deepEqual(traces(r, { species: ['NO3-'] }).series.map((s) => [s.role, s.slot]), [['anion', 0], ['anion', 0]]);
  const both = traces(r, { species: [], levels: [{ half: silver }, { half: silver, standard: true }] }).series;
  assert.deepEqual(both.map((s) => [s.kind, s.slot]), [['redox', 0], ['redox-standard', 0]]);
  // φ only in the regions named (by name or material), NaN elsewhere.
  const phiIn = traces(r, { species: [], phi: ['electrolyte'] }).series[0].y;
  r.x.forEach((_, g) => assert.equal(Number.isNaN(phiIn[g]), r.region[g] !== 1));
  assert.equal(phiIn[r.x.length >> 1], r.phi[r.x.length >> 1]);
  assert.throws(() => traces(r, { phi: ['oxide'] }), (e) => e instanceof KitError && /no region or material 'oxide'/.test(e.message));
  // A display offset moves all of a species' lines, and says so.
  const shifted = traces(r, { species: ['NO3-'], shifts: { 'NO3-': -1.5 } }).series;
  const g = r.x.length >> 1;
  assert.ok(Math.abs(shifted[0].y[g] - (r.V['NO3-'][g] - 1.5)) < 1e-12 && shifted[0].shift === -1.5 && /⌇−1.5 V$/.test(shifted[0].label));
  assert.ok(Math.abs(shifted[1].y[g] - (r.Vstd['NO3-'][g] - 1.5)) < 1e-12 && /⌇−1.5 V$/.test(shifted[1].label));
  // The regions by the definition's names, each over its own nodes; a face where one meets the next.
  assert.deepEqual(tr.regions.map((x) => [x.name, x.material]), [['Ag1', 'Ag'], ['electrolyte', 'water'], ['Ag2', 'Ag']]);
  assert.ok(Math.abs(tr.regions[1].x0 - 1e-6) < 1e-15 && Math.abs(tr.regions[1].x1 - 11e-6) < 1e-15 && tr.faces.length === 2 && tr.faces[0] === tr.regions[1].x0);
  for (const s of tr.series) for (const v of s.y) if (Number.isFinite(v)) assert.ok(v > tr.range[0] && v < tr.range[1]);
  assert.throws(() => traces(r, { species: ['Cl-'] }), /no charged species 'Cl-'/);
});

test('the SVG level diagram: one path per line, broken where a level is undefined, a legend, a label', () => {
  const r = cell();
  const svg = bandDiagram(r, { title: 'silver cell' });
  assert.match(svg, /^<svg [^>]*role="img"[^>]*aria-label="silver cell: V_Ag⁺, V°_Ag⁺, V_NO₃⁻, V°_NO₃⁻, V_e⁻ against x"/);
  assert.ok(svg.endsWith('</svg>'));
  // Tags balance (no parser in node, so count them).
  for (const tag of ['svg', 'g', 'path', 'text', 'tspan', 'style', 'clipPath', 'title']) {
    const open = svg.match(new RegExp(`<${tag}[ >]`, 'g'))?.length ?? 0, close = svg.match(new RegExp(`</${tag}>`, 'g'))?.length ?? 0;
    assert.equal(open, close, tag);
  }
  const ps = [...svg.matchAll(/<path d="([^"]*)"[^>]*><title>([^<]*)<\/title>/g)].map((m) => ({ d: m[1], label: m[2] }));
  // Thin standard levels first, so the thick species voltages sit on top.
  assert.deepEqual(ps.map((p) => p.label), ['V°_Ag⁺', 'V°_NO₃⁻', 'V_Ag⁺', 'V_NO₃⁻', 'V_e⁻']);
  const byLabel = Object.fromEntries(ps.map((p) => [p.label, p]));
  // Ag⁺ lives in the solution only: one stretch. The Fermi level is in both metals: two.
  const moves = (p) => p.d.match(/M/g).length;
  assert.equal(moves(byLabel['V_Ag⁺']), 1);
  assert.equal(moves(byLabel['V_e⁻']), 2);
  assert.match(svg, />electrolyte \(water\)<\/text>/);
  // A narrow region shows its name, shortened if need be, not its material alone.
  assert.match(svg, />Ag1<\/text>/);
  // A single line needs no legend.
  const lone = levelChart(traces(r, { species: ['e-'] }));
  assert.equal((lone.match(/<line [^>]*stroke-width=/g) ?? []).length, 0);
  // Species voltages thick, standard levels thin; a shifted species is marked and explained.
  assert.match(svg, /stroke-width="2.8"><title>V_Ag⁺<\/title>/);
  assert.match(svg, /stroke-width="1.3"><title>V°_Ag⁺<\/title>/);
  const marked = bandDiagram(r, { shifts: { 'NO3-': -1 } });
  assert.match(marked, /⌇ = per-species offset/);
  assert.match(marked, /<path d="M[^"]*l6 4.5l-6 4.5[^"]*" stroke="var\(--driftlet-ink\)"[^>]*><title>V_NO₃⁻ ⌇−1 V<\/title>/);
  // Legend entries set the species as a subscript, lowered with dy and raised back after it.
  assert.match(marked, />V<tspan dy="3.6" font-size="9">NO₃⁻<\/tspan><tspan dy="-3.6"> ⌇−1 V<\/tspan><\/text>/);
  // Two diagrams in one page don't share ids.
  assert.notEqual(svg.match(/id="([^"]+)"/)[1], lone.match(/id="([^"]+)"/)[1]);
});

test('labels mark subscripts TeX-style: braced, or a bare run of letters, digits and charge signs', () => {
  assert.deepEqual(labelParts('V°_{e⁻}(SHE) = φ'), [{ text: 'V°', sub: false }, { text: 'e⁻', sub: true }, { text: '(SHE) = φ', sub: false }]);
  assert.deepEqual(labelParts('C / C_ox at 1 kHz'), [{ text: 'C / C', sub: false }, { text: 'ox', sub: true }, { text: ' at 1 kHz', sub: false }]);
  assert.deepEqual(labelParts('V_SO₄²⁻'), [{ text: 'V', sub: false }, { text: 'SO₄²⁻', sub: true }]);
  assert.deepEqual(labelParts('plain'), [{ text: 'plain', sub: false }]);
  // In titles and axis labels too, escaped.
  const svg = bandDiagram(cell(), { title: 'a <b>_{x}', ylabel: 'V_{e⁻} (V)' });
  assert.match(svg, />a &lt;b&gt;<tspan dy="3.6" font-size="9">x<\/tspan><\/text>/);
  assert.match(svg, /aria-label="a &lt;b&gt;_x: /);
  assert.match(svg, />V<tspan dy="3.6" font-size="9">e⁻<\/tspan><tspan dy="-3.6"> \(V\)<\/tspan><\/text>/);
});

test('zooming with xlim: only the regions in view, ticks over the window, the range fitted to it', () => {
  const r = cell();
  const full = bandDiagram(r), zoom = bandDiagram(r, { xlim: [0.9e-6, 1.1e-6] });
  assert.match(full, />electrolyte \(water\)<\/text>/);
  // The window covers the first face: metal and solution, and ticks in nm.
  assert.match(zoom, /x \(nm\)/);
  assert.equal((zoom.match(/stroke-dasharray="2 3"/g) ?? []).length, 1, 'one face in view');
  const visible = traces(r).series.flatMap((s) => [...s.y].filter((v, g) => Number.isFinite(v) && r.x[g] >= 0.9e-6 && r.x[g] <= 1.1e-6));
  const ticks = [...zoom.matchAll(/text-anchor="end"[^>]*>([-\d.e]+)</g)].map((m) => +m[1]);
  assert.ok(Math.min(...ticks) >= Math.min(...visible) - 0.2 && Math.max(...ticks) <= Math.max(...visible) + 0.2);
});

test('ytick writes the y axis labels, escaped: say powers of ten for log profiles', () => {
  const r = cell();
  const tr = { x: r.x, regions: traces(r).regions, faces: [], series: [{ id: 'c', label: 'c', kind: 'level', role: 'cation', slot: 0, y: r.c['Ag+'].map((c) => Math.log10(c)) }] };
  const svg = levelChart(tr, { range: [-3, 2], ytick: (v) => `<10^${v}>` });
  const labels = [...svg.matchAll(/text-anchor="end"[^>]*>([^<]*)</g)].map((m) => m[1]);
  assert.ok(labels.includes('&lt;10^-2&gt;') && labels.includes('&lt;10^1&gt;'), labels.join(' '));
});

test('typeset: a species name with its charge as a superscript and its counts as subscripts', () => {
  assert.equal(typeset('SO42-', -2), 'SO₄²⁻');
  assert.equal(typeset('Fe(CN)63-', -3), 'Fe(CN)₆³⁻');
  assert.equal(typeset('e-', -1), 'e⁻');
  assert.equal(typeset('H2PO4-', -1), 'H₂PO₄⁻');
  assert.equal(typeset('Li', 0), 'Li');
  assert.equal(typeset('odd', 1), 'odd', 'a name not ending in its charge is left alone');
  assert.throws(() => typeset('Fe3+'), (e) => e instanceof KitError && /z is the species' charge number/.test(e.message));
  // Redox levels' default labels typeset the species they know.
  const tr = traces(cell(), { species: [], levels: [{ half: silver }] });
  assert.equal(tr.series[0].label, 'Ag⁺ + e⁻ = Ag(s)');
});

test('energy: true draws the familiar band diagram, energy up: E_c, E_v and the quasi-Fermi levels in eV', () => {
  const r = pn(0.3);
  const tr = traces(r, { energy: true, phi: true });
  const by = Object.fromEntries(tr.series.map((s) => [s.id, s]));
  assert.deepEqual(tr.series.map((s) => s.label), ['E_{Fn}', 'E_c', 'E_{Fp}', 'E_v', '−qφ']);
  const g = r.x.length >> 2;
  assert.equal(by['V:e-'].y[g], -r.V['e-'][g]);
  assert.equal(by['Vstd:h+'].y[g], -r.Vstd['h+'][g]);
  assert.equal(by.phi.y[g], -r.phi[g]);
  assert.ok(by['Vstd:e-'].y[g] > by['Vstd:h+'].y[g], 'the conduction band on top');
  assert.match(bandDiagram(r, { energy: true }), /electron energy \(eV\)/);
  assert.match(traces(r, { energy: true, shifts: { 'h+': 0.5 } }).series.find((s) => s.id === 'V:h+').label, /⌇\+0\.5 eV/);
  // Electrons alone (in metals) have one Fermi level; ions have no band.
  const ions = cell();
  assert.deepEqual(traces(ions, { energy: true }).series.map((s) => s.label), ['E_F']);
  assert.throws(() => traces(ions, { energy: true, species: ['Ag+'] }), /no band to draw as an energy/);
});

test("themeColor() covers every role traces() gives, φ too, and refuses others; every trace's y is a plain array; speciesRole() refuses what has no role", () => {
  const r = pn(0.2);
  for (const opts of [{ phi: true }, { phi: true, energy: true }, { phi: ['Si'] }, { shifts: { 'h+': 0.1 } }]) {
    for (const s of traces(r, opts).series) {
      assert.ok(Array.isArray(s.y) && s.y.length === r.x.length, `${JSON.stringify(opts)}: ${s.id}`);
      for (const dark of [false, true]) assert.match(themeColor(s.role, s.slot, { dark }), /^#[0-9a-f]{6}$/, `${s.id}: ${s.role} ${s.slot}`);
    }
  }
  assert.equal(themeColor('neutral', 3), themeColor('phi', 0), 'a neutral in the muted ink, as φ');
  assert.equal(themeColor('neutral', 0, { dark: true }), themeColor('phi', 0, { dark: true }));
  assert.throws(() => themeColor('solvent', 0), (e) => e instanceof KitError && /no role 'solvent'/.test(e.message));
  assert.throws(() => themeColor('anion', -1), (e) => e instanceof KitError && /slot/.test(e.message));
  assert.throws(() => themeColor('anion', 0, { night: true }), (e) => e instanceof KitError && /"night" is not an option/.test(e.message));
  assert.throws(() => speciesRole(r, 'Na+'), (e) => e instanceof KitError && /no species 'Na\+'/.test(e.message));
  assert.throws(() => traces(r, { species: ['Na+'] }), (e) => e instanceof KitError);
  assert.throws(() => traces(r, { levels: [half('Fe3+ + e- = Fe2+')] }), (e) => e instanceof KitError && /its half a half\(\)/.test(e.message));
  assert.throws(() => traces(r, { colour: 'red' }), (e) => e instanceof KitError && /"colour" is not an option/.test(e.message));
  assert.throws(() => bandDiagram(r, { colour: 'red' }), (e) => e instanceof KitError && /"colour" is not an option/.test(e.message));
});

test('faces crowding a diagram (under 6 px apart) are ticks along its bottom, not lines across', () => {
  // A myelinated axon's 40 nodes at a phone's width hid its levels behind dotted lines.
  const x = Array.from({ length: 201 }, (_, g) => g * 1e-6), n = 80;
  const regions = Array.from({ length: n }, (_, k) => ({ x0: (k * 200e-6) / n, x1: ((k + 1) * 200e-6) / n, material: 'w' }));
  const tr = (faces) => ({ x, regions, faces, series: [{ id: 'V', label: 'V', kind: 'level', role: 'cation', slot: 0, y: x.map(() => 0) }] });
  const many = levelChart(tr(regions.slice(1).map((g) => g.x0)), { width: 340, range: [-1, 1] });
  assert.equal((many.match(/stroke-dasharray="2 3"/g) ?? []).length, 0);
  assert.equal((many.match(/<line [^>]*stroke="var\(--driftlet-face\)"\/>/g) ?? []).length, n - 1);
  const few = levelChart(tr([50e-6, 150e-6]), { width: 340, range: [-1, 1] });
  assert.equal((few.match(/stroke-dasharray="2 3"/g) ?? []).length, 2);
});

test('a neutral species has no line: it is left out by default and refused by name as a line, and its role is the muted ink, for a profile beside one', () => {
  // KCl with glucose, a neutral solute: its μ̄ is a level of its own, with no species voltage.
  const salt = (c, drive) => bath({ 'K+': c, 'Cl-': c, Glc: 5 }, { reference: 'Cl-', ...drive });
  const def = {
    T: 298.15,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Glc', z: 0, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -282.5e3 }, Glc: { D: 0.67e-9, mu0: -917e3 }, 'Cl-': { D: 2.03e-9, mu0: -131.2e3 } } } },
    regions: [{ name: 'water', material: 'water', length: 1e-6 }],
    contacts: { left: salt(100, { V: 0 }), right: salt(10, { I: 0 }) },
  };
  const dev = compile(def), r = dev.solve();
  assert.ok(r.ok, r.reason);
  assert.deepEqual(traces(r).series.map((s) => s.id), ['V:K+', 'Vstd:K+', 'V:Cl-', 'Vstd:Cl-']);
  // (Glc sits between the ions in the list, and takes no slot from them)
  assert.deepEqual([speciesRole(r, 'K+'), speciesRole(r, 'Cl-')], [{ role: 'cation', slot: 0 }, { role: 'anion', slot: 0 }]);
  // (until 5 Dec 2026 refused, so a profile couldn't draw an inserted Li⁰ by name: the insertion port)
  for (const source of [r, dev.definition]) assert.deepEqual(speciesRole(source, 'Glc'), { role: 'neutral', slot: 0 });
  const svg = levelChart({ x: r.x, regions: traces(r).regions, faces: [], series: [{ id: 'c:Glc', label: 'c_{Glc}', kind: 'level', ...speciesRole(r, 'Glc'), y: Array.from(r.c.Glc) }] }, { width: 400, range: [0, 10] });
  assert.match(svg, /<path [^>]*stroke="var\(--driftlet-muted\)"/, 'drawn in the muted ink');
  assert.throws(() => traces(r, { species: ['Glc'] }), (e) => e instanceof KitError && /no charged species 'Glc'/.test(e.message));
});

// A role's members past its colours repeat them, each cycle past the first dashed: electrons have one
// colour, so a second electron line (a cell's two electrodes, demos/stack.html's close-up) is dashed,
// in the plot and in its legend swatch; a kind's own dash (a redox level's) stays its own (dec6-fixes).
test('levelChart: a member past its role\'s colours is dashed, line and swatch; slot 0 and a kind\'s dash unchanged', async () => {
  const { levelChart } = await import('../src2/plot.js');
  const x = [0, 1, 2, 3], at = (v) => x.map(() => v);
  const tr = { x, regions: [{ name: 'm', x0: 0, x1: 3 }], faces: [], series: [
    { id: 'a', label: 'E_a', kind: 'level', role: 'electron', slot: 0, y: at(0) },
    { id: 'b', label: 'E_b', kind: 'level', role: 'electron', slot: 1, y: at(1) },
    { id: 'c', label: 'c5', kind: 'level', role: 'cation', slot: 4, y: at(2) },
    { id: 'r', label: 'r', kind: 'redox', role: 'redox', slot: 3, y: at(3) },
  ] };
  const svg = levelChart(tr, { range: [-1, 4] });
  const strokes = (label) => [...svg.matchAll(/<(?:path|line) [^>]*?(stroke="var\(--driftlet-[^"]*\)" stroke-width="[\d.]+"(?: stroke-dasharray="[^"]*")?)[^>]*>(?:<title>([^<]*)<\/title>)?/g)].filter((m) => m[2] === label).map((m) => m[1]);
  assert.deepEqual(strokes('E_a'), ['stroke="var(--driftlet-electron)" stroke-width="2.8"']);
  assert.deepEqual(strokes('E_b'), ['stroke="var(--driftlet-electron)" stroke-width="2.8" stroke-dasharray="10 4"']);
  assert.deepEqual(strokes('c5'), ['stroke="var(--driftlet-cation-1)" stroke-width="2.8" stroke-dasharray="10 4"']);
  assert.deepEqual(strokes('r'), ['stroke="var(--driftlet-redox-1)" stroke-width="2.8" stroke-dasharray="8 5"']);
  // (the legend's swatches: one line each, the same stroke as the trace's)
  const swatches = [...svg.matchAll(/<line x1="[\d.]+" x2="[\d.]+" y1="[\d.]+" y2="[\d.]+" (stroke="[^"]*" stroke-width="[\d.]+"(?: stroke-dasharray="[^"]*")?)\/>/g)].map((m) => m[1]);
  assert.deepEqual(swatches, ['stroke="var(--driftlet-electron)" stroke-width="2.8"', 'stroke="var(--driftlet-electron)" stroke-width="2.8" stroke-dasharray="10 4"', 'stroke="var(--driftlet-cation-1)" stroke-width="2.8" stroke-dasharray="10 4"', 'stroke="var(--driftlet-redox-1)" stroke-width="2.8" stroke-dasharray="8 5"']);
});
