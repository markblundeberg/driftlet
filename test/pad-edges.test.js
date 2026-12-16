// The edges of contact pads, a port's window that holds a level, and of a gate along a film: where a current changes at once, the grid has a node. φ̂ has a corner at a
// pad's edge, and with one inside each of two neighbouring cells a uniform resistor rectified (46% low at 0.1 V, 18% better one way than the other),
// with no warning and an estimate of 0. Held against Ohm's law, the charge-sheet transistor, and grids ten times finer.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT as R } from '../src/index.js';
import { check } from '../src/kit.js';

const T = 300, VT = (R * T) / F, L = 100e-6, um = (v) => v * 1e-6;
const pad = (a, b, V) => ({ region: 'film', window: [um(a), um(b)], V, terminal: 'e-', species: { 'e-': 'equilibrium' } });
const film = ({ D = 2.6e-5, donors = 0.01, epsr = 0, ports, contacts, grid, ...region }) => ({ T, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr, species: { 'e-': { D, mu0: 0 } } } },
  regions: [{ name: 'film', material: 'film', length: L, donors, ...region }], ports, ...(contacts && { contacts }), ...(grid && { grid }) });
const solved = (def) => { const r = compile(def).solve(); assert.ok(r.ok, r.detail); return r; };
const said = (r) => r.warnings.filter((w) => w.code === 'grid.error');

test('two pads on a uniform film are a resistor: Ohm\'s law on any grid, for any gap wherever it falls in the cells, and odd in V', () => {
  const grids = { default: undefined, 'five cells': { minCells: 5 }, 'eight cells': { minCells: 8 }, uniform: { minCells: 37 }, graded: { hmin: 1e-7, hmax: 2e-5, ratio: 2 } };
  let n = 0;
  for (const [name, grid] of Object.entries(grids)) for (const [a, b] of [[49.75, 50.25], [48, 52], [46, 51], [45, 45.001], [12.3, 12.35], [20, 71.7]]) for (const V of [0.025, 0.1, 1]) {
    const I = [V, -V].map((v) => solved(film({ ports: { source: pad(10, a, 0), drain: pad(b, 90, v) }, grid })).terminals.drain.current), exact = (F * 0.01 * 2.6e-5 * V) / (VT * um(b - a));
    assert.ok(Math.abs(I[0] / exact - 1) < 1e-9, `${name} grid, ${a} to ${b} µm, ${V} V: ${I[0]} for ${exact}`);
    assert.ok(Math.abs(I[0] + I[1]) < 1e-9 * exact, `${name} grid, ${a} to ${b} µm: ${I[0]} at ${V} V, ${I[1]} at −${V} V`);
    n++;
  }
  assert.equal(n, 90);
  // a pad and an end contact, through a cylinder: I = 2πr·J, η's line in ln r
  const r0 = 3e-5, ring = solved({ ...film({ ports: { tap: pad(33.3, 60, 0.1) }, contacts: { left: { V: 0, terminal: 'e-', phi: 'uncharged', species: { 'e-': 'equilibrium' } } } }), geometry: { type: 'cylindrical', r0 } });
  const want = (2 * Math.PI * F * 0.01 * 2.6e-5 * 0.1) / (VT * Math.log1p(um(33.3) / r0));
  assert.ok(Math.abs(ring.terminals.tap.current / want - 1) < 1e-9, `${ring.terminals.tap.current} for ${want}`);
});

test('a tracer held at a window\'s edge, eddy mixing beside its diffusion: the line between its two levels, exact (it stopped at the next node)', () => {
  const level = (c) => R * T * Math.log(c), { left, tap } = solved({ T, species: [{ name: 'A', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 } } } }, regions: [{ name: 'film', material: 'w', length: L, mixing: 3e-9, c0: { A: 1 } }],
    contacts: { left: { species: { A: { type: 'equilibrium', mu: level(1) } } } }, ports: { tap: { region: 'film', window: [um(41.7), L], species: { A: { type: 'equilibrium', mu: level(3) } } } }, grid: { minCells: 10 } }).terminals;
  const want = (4e-9 * 2) / um(41.7);
  assert.ok(Math.abs(tap.supply.A / want - 1) < 1e-9 && Math.abs(left.supply.A / want + 1) < 1e-9, `${tap.supply.A}, ${left.supply.A} for ${want}`);
});

const t = 10e-9, C = 1e-3, Z0 = 0.3, mu = 1e-2; // a transistor: m, F/m², V, m²/(V·s)
const gate = (V, window) => ({ region: 'film', V, area: 1 / t, capacitance: { C, zeroCharge: Z0 }, ...(window && { window: window.map(um) }) });
const tft = ([a, b], Vg, Vd, o = {}) => film({ D: mu * VT, donors: o.donors ?? 0, ports: { source: pad(10, a, 0), drain: pad(b, 90, Vd), gate: gate(Vg, o.window) } });
// σ where the electrons' level is V: F·N_c·e^((φ − V)/V_T)·t = C(V_G − Z0 − φ), by bisection
const sheet = (Vg, V, donors = 0) => { let lo = -5, hi = 5; for (let k = 0; k < 200; k++) { const p = (lo + hi) / 2; if (F * 46 * Math.exp((p - V) / VT) * t > C * (Vg - Z0 - p) + F * donors * t) hi = p; else lo = p; } return C * (Vg - Z0 - (lo + hi) / 2) + F * donors * t; };

test('pads on a gated film, no grid given: the charge-sheet transistor, linear and saturated, and where it is over 1% off it says so', () => {
  for (const ends of [[45, 55], [47.3, 51.1], [49.75, 50.25]]) for (const [Vg, Vd, most] of [[0.2, 0.5, 0.006], [1, 0.05, 2e-4], [1, 0.5, 0.021], [1, -0.5, 0.021], [1, 3, 0.1], [2, 3, 0.13]]) {
    const r = solved(tft(ends, Vg, Vd)), s = sheet(Vg, 0), d = sheet(Vg, Vd), want = ((mu / um(ends[1] - ends[0])) * ((s * s - d * d) / (2 * C) + VT * (s - d))) / t, off = r.terminals.drain.current / want - 1, what = `${ends} µm, ${Vg} V, ${Vd} V: ${100 * off}%`;
    assert.ok(Math.abs(off) < most, what);
    if (Math.abs(off) > 0.012) assert.equal(said(r).length, 1, what);
  }
});

test('pads on a doped film with ε > 0, the corner a Debye length wide, against a grid ten times finer: 5% off at most, odd in V, and the estimate reads what is left', () => {
  const at = (donors, [a, b], V, grid) => solved(film({ D: mu * VT, donors, epsr: 10, ports: { source: pad(10, a, 0), drain: pad(b, 90, V) }, grid }));
  let judged = 0;
  for (const donors of [1e-4, 1e-3, 1e-2]) for (const ends of [[45, 55], [48, 52], [49.75, 50.25]]) for (const V of [0.3, 1]) {
    const r = at(donors, ends, V), I = r.terminals.drain.current, off = I / at(donors, ends, V, { hmin: 5e-9, hmax: 2e-7, ratio: 1.05 }).terminals.drain.current - 1, what = `${donors} mol/m³, ${ends} µm, ${V} V: ${100 * off}%`;
    assert.ok(Math.abs(off) < 0.055, what);
    if (Math.abs(off) > 0.012) assert.ok(said(r).length, what);
    assert.ok(Math.abs(I + at(donors, ends, -V).terminals.drain.current) < 1e-9 * I, `${what}, not odd`);
    // (half the error or more: past its first order where a Debye length is under a cell)
    const error = check(r, { refine: false, order: false }).gridErrors.terminals.drain.current / I;
    if (Math.abs(off) > 2e-3) { judged++; assert.ok(error / off > 0.5 && error / off < 1.25, `${what}, said ${100 * error}%`); }
  }
  assert.ok(judged >= 8, `${judged} judged`);
});

const ends = (Vd) => ({ left: { V: 0, terminal: 'e-', phi: 'uncharged', species: { 'e-': 'equilibrium' } }, right: { V: Vd, terminal: 'e-', phi: 'uncharged', species: { 'e-': 'equilibrium' } } });
const loud = (r) => r.warnings.filter((w) => !w.note);

test('a gate that stops along a neutral film: two resistors end to end, exact on any grid to what each is alone (a node a hair either side of the end)', () => {
  // in its linear range each stretch is a resistance ∫dx/(D·n), n = σ/(F·t) under the gate and the doping past it; with one node at the end the current was 31% off on ten cells, 7% on 37
  const donors = 0.01, Vd = 1e-5, under = sheet(1, 0, donors) / (F * t), g = (n, l) => (F * n * mu) / um(l);
  for (const grid of [undefined, { minCells: 10 }, { minCells: 37 }, { hmin: 1e-6, hmax: 1e-5 }]) for (const [a, b] of [[20, 60], [33.3, 71.1], [0, 50], [47, 47.2]]) {
    const r = solved(film({ D: mu * VT, donors, contacts: ends(Vd), ports: { gate: gate(1, [a, b]) }, grid })), want = Vd / (1 / g(under, b - a) + 1 / g(donors, 100 - b + a));
    assert.ok(Math.abs(r.terminals.right.current / want - 1) < 1e-4 && !loud(r).length, `${JSON.stringify(grid)}, gate ${a} to ${b}: ${r.terminals.right.current} for ${want}; ${loud(r).map((w) => w.code)}`);
  }
});

test('a gate\'s ends, beside pads or between contacts, ε 0 and over it, doped and not, on no grid and on a page\'s own: right within 2%, or said, and nothing said of one that is right', () => {
  const layouts = { short: { s: [10, 45], d: [55, 90], g: [46, 54] }, 'one side': { s: [10, 45], d: [55, 90], g: [40, 51.3] }, aligned: { s: [10, 45], d: [55, 90], g: [45, 55] }, over: { s: [10, 45], d: [55, 90], g: [43.1, 57.7] }, half: { g: [0, 53] }, middle: { g: [21.3, 64.7] } };
  let n = 0, quiet = 0;
  for (const [epsr, donors] of [[0, 1e-3], [0, 4.6], [3.9, 0], [3.9, 0.1], [3.9, 4.6]]) for (const [name, { s, d, g }] of Object.entries(layouts)) for (const [Vg, Vd] of [[1, 0.1], [2, -0.3]]) {
    const at = (grid) => solved(film({ D: mu * VT, donors, epsr, ...(!s && { contacts: ends(Vd) }), ports: { ...(s && { source: pad(...s, 0), drain: pad(...d, Vd) }), gate: gate(Vg, g) }, grid })), I = (r) => (r.terminals.drain ?? r.terminals.right).current;
    const want = I(at({ hmin: 2.5e-9, hmax: 2.5e-7, ratio: 1.05 }));
    for (const grid of [undefined, { hmin: 1e-6, hmax: 1e-5 }, { hmin: 1e-7, hmax: 1e-6, ratio: 1.15 }]) {
      const r = at(grid), off = I(r) / want - 1, [w] = said(r), what = `ε ${epsr}, ${donors} mol/m³, ${name}, ${Vg} V, ${Vd} V, ${JSON.stringify(grid)}: ${100 * off}% off, said ${100 * w?.relative}%`;
      n++;
      if (Math.abs(off) > 0.02) assert.ok(w, what);
      if (w && Math.abs(off) > 0.01) assert.ok(Math.abs(w.relative) < 2 * Math.abs(off), what);
      if (Math.abs(off) < 0.005) { quiet++; assert.equal(loud(r).length, 0, `${what}: ${loud(r).map((q) => q.message)}`); }
      if (!grid) assert.ok(Math.abs(off) < 0.015, what);
    }
  }
  assert.ok(n === 180 && quiet > 120, `${quiet} of ${n} right`);
});

test('a voltage step where a plate\'s window ends at a box\'s edge: no plate of rounding\'s width on the box beside it, which left the step singular', () => {
  // (a blocking face between two neutral salts, each with a double layer through a window of its own; the window's ends midway between nodes of 40 nm)
  const salt = { 'Na+': 100, 'Cl-': 100 }, side = (name) => ({ name, material: 'w', length: 1e-6, c0: salt, grid: { hmin: 4e-8, hmax: 4e-8 } }), plate = (region, x0, V) => ({ region, window: [x0 + 3e-7, x0 + 7e-7], V, terminal: 'Na+', species: { 'Na+': { type: 'conductance', G: 1e3, offset: -0.06 } }, area: 1e6, capacitance: { C: 0.1, zeroCharge: 0 } });
  const end = (V) => ({ V, bath: { c: salt, reference: 'phi' } });
  const dev = compile({ T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { w: { epsr: 0, species: { 'Na+': { D: 1.3e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } }, regions: [side('a'), side('b')],
    interfaces: { 'a|b': { capacitance: { C: 0.02 }, diffuse: { epsr: 78 } } }, contacts: { left: end(0), right: end(0.1) }, ports: { pa: plate('a', 0, 0), pb: plate('b', 1e-6, 0.1) } });
  const r = dev.solve();
  assert.ok(r.ok, r.detail);
  for (const pb of [0.12, -0.1]) { const next = dev.advance({ from: r, by: 1e-6, V: { pb } }); assert.ok(next.ok, `${pb} V: ${next.detail}`); }
});

test('the nodes: none but at the edges, the user\'s own kept; none for a membrane; pads of any width, at any distance; two that touch refused', () => {
  const xs = (def) => Array.from(compile(def).x), holds = (x, v) => x.some((q) => Math.abs(q - um(v)) < 1e-16);
  // on a uniform grid a node more at an edge between two, and the rest as they were; where every edge is on a node, the same grid to the bit
  const even = { minCells: 20 }, leak = (a, b) => ({ ...pad(a, b, 0), species: { 'e-': { type: 'conductance', G: 1 } } }), bare = xs(film({ ports: { source: leak(10, 41) }, grid: even })), off = xs(film({ ports: { source: pad(10, 41, 0), drain: pad(55, 90, 1) }, grid: even }));
  assert.deepEqual(xs(film({ ports: { source: pad(10, 45, 0), drain: pad(55, 90, 1) }, grid: even })), bare);
  assert.equal(off.length, bare.length + 1);
  assert.ok(holds(off, 41) && bare.every((v) => off.some((q) => Math.abs(q - v) < 1e-16)));
  // a ratio of 1 is a uniform grid too, with hmin or without
  for (const same of [{ hmin: um(5), hmax: um(10), ratio: 1 }, { hmin: um(5), ratio: 1 }, { minCells: 20, ratio: 1 }]) for (const epsr of [0, 12]) assert.deepEqual(xs(film({ epsr, ports: { source: pad(10, 45, 0), drain: pad(55, 90, 1) }, grid: same })), xs(film({ epsr, ports: { source: leak(10, 41) }, grid: same })));
  // a node a hundredth of a cell off goes to the edge
  const near = xs(film({ ports: { source: pad(10, 45.04, 0), drain: pad(55, 90, 1) }, grid: even }));
  assert.ok(near.length === bare.length && holds(near, 45.04));
  // a membrane's windows along an axon, its charge nothing beside the ions': the grid as it was
  const axon = (ports) => ({ T, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 }], materials: { w: { epsr: 0, species: { 'K+': { D: 2e-9, mu0: 0 }, 'A-': { D: 1e-9, mu0: 0 } } } }, regions: [{ name: 'film', material: 'w', length: L, c0: { 'K+': 140, 'A-': 140 } }], ports });
  const stim = { region: 'film', window: [0, um(5)], V: 0, terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1e6 } } }, patch = (k) => ({ region: 'film', window: [um(4 * k), um(4 * k + 2)], V: 0, area: 4e5, capacitance: { C: 0.01, zeroCharge: 0 } });
  assert.deepEqual(xs(axon({ stim, ...Object.fromEntries(Array.from({ length: 24 }, (_, k) => [`p${k}`, patch(k)])) })), xs(axon({ stim })));
  // a nanometre wide, on a 100 µm film; and carried as they slide
  const thin = (x) => film({ ports: { source: pad(x, x + 0.001, 0), drain: pad(x + 0.003, x + 0.004, 0.02) } }), exact = (F * 0.01 * 2.6e-5 * 0.02) / (VT * 2e-9);
  let dev = compile(thin(5)), r = dev.solve();
  for (const x of [5.3, 31.7, 12]) {
    dev = dev.edit({ 'ports/source/window': [um(x), um(x + 0.001)], 'ports/drain/window': [um(x + 0.003), um(x + 0.004)] });
    const c = dev.carry(r);
    assert.ok(c.ok, c.detail);
    r = dev.solve({ from: c });
    assert.ok(r.ok && Math.abs(r.terminals.drain.current / exact - 1) < 1e-6, `${x}: ${r.terminals?.drain.current} for ${exact}`);
  }
  for (const b of [49, 48, 49 + 1e-13]) assert.throws(() => compile(film({ ports: { source: pad(10, 49, 0), drain: pad(b, 90, 0.1) } })), /holds 'e-'s level at the same node/);
});
