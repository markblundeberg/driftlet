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
const sheet = (Vg, V) => { let lo = -5, hi = 5; for (let k = 0; k < 200; k++) { const p = (lo + hi) / 2; if (F * 46 * Math.exp((p - V) / VT) * t > C * (Vg - Z0 - p)) hi = p; else lo = p; } return C * (Vg - Z0 - (lo + hi) / 2); };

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

test('a gate that stops along a film: as fine there as at the film\'s ends; on cells too long for it the current is said to be off, by about what it is, and the warning\'s own grid mends it', () => {
  const ends = { left: 0, right: 0.1 }, contacts = Object.fromEntries(Object.entries(ends).map(([k, V]) => [k, { V, terminal: 'e-', phi: 'uncharged', species: { 'e-': 'equilibrium' } }]));
  const half = (grid, window) => film({ contacts, ports: { gate: gate(1.5, window) }, grid }), fine = { hmin: 1e-8, hmax: 1e-7, ratio: 1.1 };
  for (const window of [[20, 60], [33, 71], [0, 50]]) {
    const want = solved(half(fine, window)).terminals.right.current, off = (r) => r.terminals.right.current / want - 1, r = solved(half(undefined, window));
    assert.ok(Math.abs(off(r)) < 4e-3 && !said(r).length, `${window}: ${off(r)}`);
    for (const minCells of [10, 37]) {
      const dev = compile(half({ minCells }, window)), coarse = dev.solve(), [w] = said(coarse), what = `${window}, ${minCells} cells: ${off(coarse)}`;
      assert.ok(Math.abs(off(coarse)) > 0.015 && w, what);
      assert.ok(Math.abs(w.severity / off(coarse) - 1) < 0.05 && /where a gate stops\. \(grid\.error\)$/.test(w.message), `${what}, said ${w.severity}: ${w.message}`);
      assert.ok(Math.abs(off(dev.regrid(w.regrid).solve())) < 0.02, what);
    }
  }
  // and short of the pads, the film between bare: the current was 67 times what it should be
  const short = tft([45, 55], 1, 0.05, { donors: 1e-3, window: [47.3, 52.9] }), r = solved(short), off = r.terminals.drain.current / solved({ ...short, grid: fine }).terminals.drain.current - 1;
  assert.ok(Math.abs(off) < 0.035 && said(r).length === 1, `${off}`);
});

test('the nodes: none but at the edges, the user\'s own kept; none for a membrane; pads of any width, at any distance; two that touch refused', () => {
  const xs = (def) => Array.from(compile(def).x), holds = (x, v) => x.some((q) => Math.abs(q - um(v)) < 1e-16);
  // on a uniform grid a node more at an edge between two, and the rest as they were; where every edge is on a node, the same grid to the bit
  const even = { minCells: 20 }, leak = (a, b) => ({ ...pad(a, b, 0), species: { 'e-': { type: 'conductance', G: 1 } } }), bare = xs(film({ ports: { source: leak(10, 41) }, grid: even })), off = xs(film({ ports: { source: pad(10, 41, 0), drain: pad(55, 90, 1) }, grid: even }));
  assert.deepEqual(xs(film({ ports: { source: pad(10, 45, 0), drain: pad(55, 90, 1) }, grid: even })), bare);
  assert.equal(off.length, bare.length + 1);
  assert.ok(holds(off, 41) && bare.every((v) => off.some((q) => Math.abs(q - v) < 1e-16)));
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
