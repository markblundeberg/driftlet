// The grid's own error (src/grid-error.js) beyond a planar slab of ideal ions: shells and other cross-sections, flows, statistics models, grades and ports.
// Each is held against the same device on cells 4 and 8 times finer, and what it can't follow it says nothing of.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
import { semiconductor, ohmic, check } from '../src/kit.js';
import { ACCEPTED } from '../src/steady.js';
import { gridError, shellDefect } from '../src/grid-error.js';
import { gridReadings, trustOf, peakOf } from '../src/grid-voice.js';
import { finerGrid } from '../src/grid.js';
import { wider, rng, hash } from '../bench/families.js';

const T = 298.15, RT = 8.31446261815324 * T;
const look = (dev, call = {}) => {
  let seen = null;
  const r = dev.solve({ ...call, numerics: { [ACCEPTED]: (a) => { const est = gridError(a, { cold: true }); seen = { est, spec: a.model.spec, readings: est.ok ? gridReadings(a.model, a.state, est) : null, read: (by) => gridReadings(a.model, a.state, by) }; } } });
  assert.ok(r.ok, r.detail);
  return { r, ...seen };
};
// the readings that are off by more than `from` of their scale: each estimate within `tol` of the truth, two finer grids' limit. And on cells a quarter
// as long, where they are off by a sixteenth, within a quarter of tol: a term left out, or one that isn't there, stays, as a part of the error, however
// short the cells (settles: false where a window's edges fall elsewhere in a cell on each grid, which moves the error itself)
function judged(what, def, call, { tol, from = 1e-3, least = 1, settles = true }) {
  const dev = compile(def), { est, spec } = look(dev, call), on = (f) => dev.regrid({ regions: finerGrid(dev.definition, spec, f) });
  assert.ok(est.ok, `${what}: ${est.reason}`);
  for (const f of settles ? [1, 4] : [1]) {
    const at = look(f === 1 ? dev : on(f), call), [a, b] = [4 * f, 8 * f].map((q) => new Map(look(on(q), call).read(est).map(({ key, value }) => [key, value])));
    const bar = from / (f * f), most = f === 1 ? tol : tol / 4;
    let n = 0;
    for (const { key, kind, value, error, scale } of at.readings) {
      if (kind === 'stored' || kind === 'charge' || !Number.isFinite(scale)) continue;
      const off = value - (b.get(key) + (b.get(key) - a.get(key)) / 3);
      if (Math.abs(off / scale) < bar) { assert.ok(Math.abs(error / scale) < 2 * bar, `${what}, ${key}: said ${error / scale} of one right to ${off / scale}`); continue; }
      n++;
      assert.ok(Math.abs(error / off - 1) < most, `${what}, ${key}, cells cut by ${f}: ${error} for ${off}, ${(100 * off) / scale}% of its scale`);
    }
    assert.ok(n >= least, `${what}: ${n} readings worth reading`);
  }
}

test('what a cross-section adds to a segment\'s defect: −⟨1/A⟩ and −⟨∫A·s⟩ under e^{Pt}, against quadrature', () => {
  const h = 0.02, N = 4000;
  for (const [A, a1] of [[(x) => (1 + x) ** 2, 2], [(x) => 1 + x, 1], [(x) => 1 - 3 * x, -3]]) for (const P of [0, 0.4, -0.4, 1.5, -1.5]) for (const [flux, s] of [[1, 0], [0, 1]]) {
    let mean = 0, weight = 0, sum = 0;
    for (let k = 0; k < N; k++) {
      const x = h * ((k + 0.5) / N - 0.5), w = Math.exp(P * (x / h - 0.5 * Math.sign(P))), made = [0.5 - 0.5 / Math.sqrt(3), 0.5 + 0.5 / Math.sqrt(3)].reduce((t, q) => t + (A(x * q) * x) / 2, 0);
      mean += 1 / A(x) / N; weight += w; sum += (w * made) / A(x);
    }
    let ratio = 0;
    for (let k = 0; k < N; k++) { const x = h * ((k + 0.5) / N - 0.5); ratio += Math.exp(P * (x / h - 0.5 * Math.sign(P))) / A(x) / weight; }
    // (the source's share less the planar one, −λhs; the error is third order in h)
    const lambda = P === 0 ? 0 : 0.5 / Math.tanh(P / 2) - 1 / P, want = flux ? 1 - ratio / mean : -(sum / weight) + lambda * h;
    assert.ok(Math.abs(shellDefect(h, flux, P, a1, s) - want) < 40 * h ** 3, `${A}, P ${P}, ${flux ? 'the flux' : 'a source'}: ${shellDefect(h, flux, P, a1, s)} for ${want}`);
  }
});

// a neutral tracer made in a reaction, and carried by a flow or through shells, between two ends that hold it
const react = (extra, region = {}) => ({ T, species: [{ name: 'A', z: 0, cRef: 1 }], materials: { w: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 } } } }, regions: [{ name: 'film', material: 'w', length: 1e-4, ...region }],
  contacts: { left: { species: { A: { type: 'equilibrium', mu: 0 } } }, right: { species: { A: { type: 'equilibrium', mu: RT * Math.log(3) } } } }, bulkReactions: [{ equation: 'A = B', fixed: { B: -20e3 }, kf: { w: 2 } }], grid: { minCells: 8 }, ...extra });
// a salt between two baths
const ions = { 'Na+': 1, 'K+': 1, 'Cl-': -1 }, mix = (na, k) => ({ 'Na+': na, 'K+': k, 'Cl-': na + k }), bath = (c, V) => ({ bath: { c, reference: 'phi' }, V });
const salt = (extra, region = {}, epsr = 0) => ({ T, species: Object.entries(ions).map(([name, z]) => ({ name, z, cRef: 1000 })), materials: { w: { epsr, species: { 'Na+': { D: 1.3e-9, mu0: 0 }, 'K+': { D: 2e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } },
  regions: [{ name: 'film', material: 'w', length: 1e-4, c0: mix(100, 10), ...region }], contacts: { left: bath(mix(100, 10), 0), right: bath(mix(10, 50), 0.03) }, grid: { minCells: 16 }, ...extra });

test('shells and a taper: a reaction in a wire\'s and a sphere\'s shell, a salt through a cone', () => {
  judged('a sphere', react({ geometry: { type: 'spherical', r0: 3e-5 } }), {}, { tol: 0.1, from: 3e-3 });
  judged('a wire', react({ geometry: { type: 'cylindrical', r0: 3e-5 } }), {}, { tol: 0.1, from: 3e-3 });
  judged('a cone', salt({ geometry: { area: { x: [0, 1e-4], values: [1e-6, 5e-6] } } }), {}, { tol: 0.1, from: 3e-4 });
  // (and a reading's error in the units of a total)
  const dev = compile(react({ geometry: { type: 'spherical', r0: 3e-5 } }));
  assert.equal(look(dev).est.readings.get('right supply A').unit, 'mol/s');
});

test('a flow: a tracer reacting as it is carried, a salt carried against its field', () => {
  judged('a tracer', react({}, { velocity: 4e-5 }), {}, { tol: 0.15, from: 3e-3 });
  judged('a salt', salt({ grid: { minCells: 10 } }, { velocity: 6e-5 }), {}, { tol: 0.15, from: 1e-4 });
});

test('statistics models: Fermi and Dirac\'s carriers in a diode, ions that crowd', () => {
  const lib = semiconductor('GaAs'), statistics = [{ type: 'fermi-dirac', species: ['e-', 'h+'] }];
  lib.materials.GaAs = { ...lib.materials.GaAs, statistics };
  judged('a diode', { T: 300, library: [lib], regions: [{ name: 'n', material: 'GaAs', length: 1e-7, donors: units.perCm3(5e18) }, { name: 'p', material: 'GaAs', length: 2e-7, acceptors: units.perCm3(1e18) }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { GaAs: 1e9 } }], grid: { hmin: 4e-9, hmax: 2e-8 } }, { V: { right: 1.35 } }, { tol: 0.2, from: 2e-3 });
  const crowded = salt({});
  crowded.materials.w.statistics = [{ type: 'lattice', species: Object.keys(ions), cMax: 250 }];
  for (const side of ['left', 'right']) crowded.contacts[side].bath.reference = 'Cl-';
  judged('a salt on a lattice', crowded, {}, { tol: 0.1, from: 3e-4 });
});

test('grades: a gap, a permittivity, a density of states and a mobility that change through a layer', () => {
  const lib = semiconductor('GaAs'), sp = lib.materials.GaAs.species, [from, to] = [1e-7, 1.6e-7], line = (a, b) => ({ x: [from, to], values: [a, b] });
  const grade = { epsr: line(11, 13), species: { 'e-': { mu0: line(sp['e-'].mu0 + 15e3, sp['e-'].mu0), cRef: line(1.6 * sp['e-'].cRef, sp['e-'].cRef), D: line(0.3 * sp['e-'].D, sp['e-'].D) }, 'h+': { mu0: line(sp['h+'].mu0 + 9e3, sp['h+'].mu0) } } };
  judged('a graded diode', { T: 300, library: [lib], regions: [{ name: 'n', material: 'GaAs', length: 1e-7, donors: units.perCm3(3e17) }, { name: 'graded', material: 'GaAs', length: 6e-8, donors: units.perCm3(3e17), grade }, { name: 'p', material: 'GaAs', length: 1e-7, acceptors: units.perCm3(3e17) }],
    interfaces: { 'n|graded': { dipole: 0 }, 'graded|p': { dipole: 0 } }, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { GaAs: 1e9 } }], grid: { hmin: 2e-9, hmax: 6e-9 } }, { V: { right: 1 } }, { tol: 0.15, from: 2e-3 });
});

// one term at a time, large: a tracer's reaction where its D and its c_ref change tenfold; ions too few to bend the field, in a field that a
// wire's shells, or a permittivity that changes tenfold, does
test('each grade alone, and a field that a shell or a graded permittivity bends', () => {
  const line = (a, b) => ({ x: [0, 1e-4], values: [a, b] });
  judged('D', react({}, { grade: { species: { A: { D: line(3e-10, 3e-9) } } } }), {}, { tol: 0.2, from: 2e-3 });
  const held = react({}, { grade: { species: { A: { cRef: line(1, 10) } } } });
  held.contacts.right.species.A.mu = RT * Math.log(0.3);
  judged('c_ref', held, {}, { tol: 0.1, from: 8e-3 });
  const few = (extra, region) => ({ ...salt(extra, { length: 1e-6, c0: mix(1e-7, 1e-8), ...region }, 80), contacts: { left: bath(mix(1e-7, 1e-8), 0), right: bath(mix(1e-8, 5e-8), 0.1) }, grid: { minCells: 8 } });
  // (through shells alone the grid's flux is exact, ions and field through the same A: nothing to say)
  judged('a wire\'s field', few({ geometry: { type: 'cylindrical', r0: 2e-7 } }), {}, { tol: 0.1, from: 1e-4, least: 0 });
  judged('ε', few({}, { grade: { epsr: { x: [0, 1e-6], values: [8, 80] } } }), {}, { tol: 0.1, from: 2e-3 });
});

// K⁺ alone in a membrane of fixed charge that sets its amount: J = (∫v/D dx − ΔV/V_T)/∫dx/(D·c), to rounding
test('a flow, and a light, where D is graded; a table of c0 through shells: each against its closed form', () => {
  const L = 1e-4, D = 1e-9, c = 100, VT = RT / 96485.33212331001, F = 96485.33212331001, a = 0.1, end = (o) => ({ ...o, terminal: 'K+', phi: 'uncharged', species: { 'K+': 'equilibrium' } });
  const membrane = (velocity, right) => ({ T, species: [{ name: 'K+', z: 1, cRef: 1000 }], materials: { m: { epsr: 0, species: { 'K+': { D, mu0: 0 } } } }, regions: [{ name: 'film', material: 'm', length: L, fixedCharge: -F * c, velocity, grade: { species: { 'K+': { D: { x: [0, L], values: [a * D, D] } } } } }], contacts: { left: end({ V: 0 }), right: end(right) }, grid: { minCells: 16 } });
  const stop = ((0.05 / VT) * D * (1 - a)) / (-Math.log(a) * L), reads = (def, key, want, least) => {
    const { r, readings } = look(compile(def)), q = readings.find((x) => x.key === key), off = q.value - want;
    assert.ok(Math.abs(off / want) > least && Math.abs(q.error / off - 1) < 0.05, `${key}: ${q.error} said for ${off}, of ${want}`);
    return r;
  };
  for (const v of [0.8, 1.2]) assert.ok(reads(membrane(v * stop, { V: 0.05 }), 'left current', F * c * (v - 1) * stop, 0.02).warnings.some((w) => w.code === 'grid.error'), `${v}`);
  reads(membrane(1e-5, { I: 0 }), 'right V', (VT * 1e-5 * L * -Math.log(a)) / (D * (1 - a)), 5e-3);
  // a film lit all through, its two contacts at one level: each carrier's J from its own ∫x/D ÷ ∫1/D, where there is light enough to read and too little to matter
  const G = 1e-2, l = 1e-6, De = 1e-5, film = { T, species: [{ name: 'e-', z: -1, cRef: 1e-3 }, { name: 'h+', z: 1, cRef: 1e-3 }], materials: { m: { epsr: 0, species: { 'e-': { D: De, mu0: 0 }, 'h+': { D: De, mu0: 0 } } } }, regions: [{ name: 'film', material: 'm', length: l, grade: { species: { 'e-': { D: { x: [0, l], values: [a * De, De] } } } } }], contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, light: { sun: { material: 'm', rate: G } }, grid: { minCells: 8 } };
  reads(film, 'left current', F * G * l * (1 / -Math.log(a) - a / (1 - a) - 0.5), 0.02);
  // a sealed ion's amount in a sphere's shell, by a table that says what a number would: the same estimate (it was 10¹² times the current)
  const wall = (V) => ({ V, terminal: 'K+', phi: 'bulk', species: { 'K+': 'equilibrium', 'Cl-': 'blocked' } });
  const shell = (cl) => look(compile({ T, geometry: { type: 'spherical', r0: L }, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { w: { epsr: 0, species: { 'K+': { D, mu0: 0 }, 'Cl-': { D, mu0: 0 } } } }, regions: [{ name: 'shell', material: 'w', length: L, c0: { 'Cl-': cl } }], contacts: { left: wall(0), right: wall(0.05) }, grid: { minCells: 16 } })).readings.find((x) => x.key === 'left current').error;
  const [number, table] = [shell(100), shell({ x: [0, L], values: [100, 100] })];
  assert.ok(Math.abs(table / number - 1) < 1e-6, `${table} for ${number}`);
});

// (a window's edges fall inside cells, and what it spreads starts within one; where it holds a level there is a node, at which φ̂ turns a corner)
test('ports: a membrane\'s conductance and a held ion through a window of a salt, and a gate along a film of its carriers alone', () => {
  const port = (species) => ({ ports: { p: { region: 'film', window: [2.13e-5, 6.47e-5], V: 0.04, bath: { c: mix(30, 80), reference: 'phi' }, species } } });
  judged('a conductance', salt(port({ 'K+': { type: 'conductance', G: 4e8 } })), {}, { tol: 0.15, from: 5e-4, settles: false });
  judged('a held ion', salt(port({ 'Cl-': 'equilibrium' }), {}, 0), {}, { tol: 0.15, from: 1e-3 });
  // and with its edges on nodes, of every grid: a conductance; a held ion that reacts there with another, whose own making, met by the port, bends no field
  const even = (species) => ({ ...port(species), grid: { minCells: 20 } });
  const whole = (species, extra) => { const def = { ...salt(even(species)), ...extra }; def.ports.p.window = [2e-5, 8e-5]; return def; };
  judged('a conductance between nodes', whole({ 'K+': { type: 'conductance', G: 4e8 } }), {}, { tol: 0.15, from: 2e-4 });
  judged('a held ion that reacts', whole({ 'Cl-': 'equilibrium' }, { bulkReactions: [{ equation: 'K+ + Cl- = S', fixed: { S: -1e5 }, kf: { w: 3e-2 } }] }), {}, { tol: 0.15, from: 1e-4 });
  // what reacts where a level is held is made up by the port there, and crosses nothing; its profile has a corner at the window's edges
  const fed = react({ ports: { feed: { region: 'film', window: [2.5e-5, 6.25e-5], species: { A: { type: 'equilibrium', mu: RT * Math.log(5) } } } } });
  judged('a held tracer that reacts', fed, {}, { tol: 0.1, from: 2e-3 });
  // and a current between a contact and a port, the far end sealed: no two ends of one current along x
  const { right, ...ends } = salt({}).contacts;
  judged('a contact and a port', { ...salt(port({ 'K+': { type: 'conductance', G: 4e8 }, 'Cl-': { type: 'conductance', G: 2e8 } })), contacts: ends }, {}, { tol: 0.15, from: 5e-4, settles: false });
  const hold = { terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' };
  const film = (window, grid) => ({ T, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr: 0, species: { 'e-': { D: 2.6e-5, mu0: 0 } } } }, regions: [{ name: 'channel', material: 'film', length: 1e-5, donors: 0.01 }], contacts: { left: { V: 0, ...hold }, right: { V: 2, ...hold } },
    ports: { gate: { region: 'channel', V: 1.5, area: 5e7, capacitance: { C: 1e-3, zeroCharge: 0.3 }, ...(window && { window }) } }, ...(grid && { grid }) });
  judged('a gate', film(), {}, { tol: 0.1, from: 1e-3 });
  // (pinched off within one cell: no number)
  assert.equal(trustOf(look(compile(film(null, { minCells: 10 }))).est), 'none');
  // and a gate over half its channel, where the carriers jump with its ends: twenty cells have it to 1e-5, and are said to (it had no estimate, and was 7% off)
  const half = (minCells) => look(compile(film([2.1e-6, 6.3e-6], { minCells }))), few = half(20), I = (q) => q.r.terminals.right.current;
  assert.ok(few.est.ok && trustOf(few.est) === 'about' && Math.abs(I(few) / I(half(640)) - 1) < 2e-5, `${I(few)} for ${I(half(640))}`);
  assert.ok(few.readings.every(({ kind, relative }) => kind !== 'current' || Math.abs(relative) < 2e-5));
});

test('a held window inside a region that stores charge: a species that passes its edge, whose corner the region fills in over a Debye length', () => {
  const layer = (V, donors) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 4e-7, donors: units.perCm3(donors) }], contacts: { left: ohmic({ V: 0 }) }, ports: { tap: { region: 'n', window: [2.13e-7, 3.1e-7], terminal: 'e-', species: { 'e-': 'equilibrium' }, V } }, grid: { hmin: 5e-9, hmax: 4e-8, ratio: 1.5 } });
  assert.ok(look(compile(layer(0, 1e16))).est.ok);
  for (const [donors, V] of [[1e16, 0.3], [1e16, -0.3], [1e15, 0.3]]) judged(`a tap at ${V} V in ${donors} cm⁻³`, layer(V, donors), {}, { tol: 0.15, from: 1e-3, settles: false });
});

// wave 29's silicon junction, its depletion layer on five cells and fewer: at −0.5 V its current was 4% low in silence, at 0.1 V the total 13.4% low and said 1.8%
test('a junction on a coarse grid: what recombines, or is generated, inside its depletion layer\'s cells', () => {
  const junction = (grid, shape) => compile({ ...(shape && { geometry: shape }), T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }], grid });
  const wire = { type: 'cylindrical', r0: 1e-7 }, finest = { hmin: 0.25e-9, hmax: 5e-9 }, flat = junction(finest), round = junction(finest, wire);
  for (const [grid, V, off, shape] of [[{ hmin: 20e-9, hmax: 200e-9 }, -0.5, -0.041], [{ hmin: 20e-9, hmax: 200e-9 }, 0.1, -0.134], [{ hmin: 10e-9, hmax: 100e-9 }, 0.1, -0.07], [{ hmin: 10e-9, hmax: 100e-9 }, -0.2, 0.013], [{ minCells: 20 }, 0.1, -0.238], [undefined, -2, 0.0085], [{ hmin: 20e-9, hmax: 200e-9 }, 0.1, 0.1745, wire]]) {
    const { r, est, readings } = look(junction(grid, shape), { V: { right: V } }), of = (shape ? round : flat).solve({ V: { right: V } }), q = readings.find((x) => x.key === 'bulk 0'), I = readings.find((x) => x.key === 'right current'), what = `${JSON.stringify(grid)} at ${V} V`;
    const [total, current] = [r.bulkReactions[0].total - of.bulkReactions[0].total, r.terminals.right.current - of.terminals.right.current];
    assert.ok(Math.abs(total / of.bulkReactions[0].total - off) < 0.03 * Math.abs(off) + 2e-4, `${what}: ${total / of.bulkReactions[0].total}`);
    assert.ok(Math.abs(q.error / total - 1) < 0.03 && Math.abs(I.error / current - 1) < 0.03, `${what}: ${q.error} for ${total}, ${I.error} for ${current}`);
    // (in a wire no end cell is solved again, so a number is a floor)
    const trust = shape ? 'at least' : 'about';
    assert.equal(trustOf(est, peakOf(est, readings)), trust, what);
    assert.equal(r.warnings.some((w) => w.code === 'grid.error' && w.trust === trust), Math.abs(off) > 0.01, what);
  }
});

// The dark current of a long junction, with no grid: each carrier's level flat through the depletion layer (its own side's), so that Poisson's equation has a
// first integral E(u) on each side, u the bending from its bulk; the SRH rate over dx = du·VT/E; and Shockley's two diffusion currents
function junctionCurrent({ Nd, Na, Ln, Lp, tau }, V) {
  const F = 96485.33212, R = 8.314462618, T = 300, VT = (R * T) / F, { epsr, species: { 'e-': e, 'h+': h } } = semiconductor('Si').materials.Si, eps = epsr * 8.8541878128e-12;
  const ni2 = e.cRef * h.cRef * Math.exp(-(e.mu0 + h.mu0) / (R * T)), ni = Math.sqrt(ni2), np = ni2 * Math.exp(V / VT);
  const most = (N) => N / 2 + Math.sqrt((N * N) / 4 + np), total = Math.log((most(Nd) * most(Na)) / np);
  const field = (N, u) => Math.sqrt(((2 * F * VT) / eps) * (most(N) * (Math.expm1(-u) + u) + (np / most(N)) * (Math.expm1(u) - u))), rate = (c) => (np - ni2) / (tau * (c + np / c + 2 * ni));
  let lo = 0, hi = total;
  for (let k = 0; k < 100; k++) { const u = (lo + hi) / 2; if (field(Na, u) < field(Nd, total - u)) lo = u; else hi = u; }
  const layer = (N, end, steps = 4000) => { let sum = 0; for (let k = 0; k < steps; k++) { const [a, b] = [k, k + 1].map((q) => end * 1e-7 ** (1 - q / steps)), u = Math.sqrt(a * b); sum += ((rate(most(N) * Math.exp(-u)) - rate(most(N))) * VT * (b - a)) / field(N, u); } return sum; };
  const bulk = (D, N, L) => { const l = Math.sqrt(D * tau); return ((np / most(N) - ni2 / N) * D) / (l * Math.tanh(L / l)); };
  const wide = (N, u) => Math.sqrt((2 * eps * VT * (u - 1)) / (F * N));
  return F * (layer(Na, lo) + layer(Nd, total - lo) + bulk(e.D, Na, Lp - wide(Na, lo)) + bulk(h.D, Nd, Ln - wide(Nd, total - lo)));
}
test('a depletion layer inside one cell of a wafer: how far off its current is, from 79 times too small to 68 times too large', () => {
  const per = units.perCm3, wafer = ({ Nd, Na, Ln, Lp, tau }) => compile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: Ln, donors: Nd }, { name: 'p', material: 'Si', length: Lp, acceptors: Na }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }] });
  for (const [Nd, Na, Ln, Lp, times] of [[1e19, 1e17, 10e-6, 300e-6, { 0.1: 1 / 79, 0.2: 1 / 14.1, 0.3: 1 / 3.12, 0.4: 0.744 }], [1e17, 1e19, 300e-6, 10e-6, { 0.2: 1 / 22.9, 0.3: 1 / 4.53 }], [1e18, 3e15, 1e-6, 300e-6, { 0.3: 0.704, 0.35: 0.853 }], [1e19, 1e19, 300e-6, 300e-6, { 0.5: 68.3, 0.6: 13 }]]) {
    const at = { Nd: per(Nd), Na: per(Na), Ln, Lp, tau: 1e-6 }, dev = wafer(at);
    for (const [V, off] of Object.entries(times)) {
      const { r, readings } = look(dev, { V: { right: +V } }), I = readings.find((x) => x.key === 'right current'), want = junctionCurrent(at, +V), w = r.warnings.find((q) => q.code === 'grid.error'), what = `n ${Nd}, p ${Na} at ${V} V`;
      assert.ok(Math.abs(I.value / want / off - 1) < 0.02, `${what}: ${I.value / want} of the current`);
      assert.ok(Math.abs((I.value - I.error) / want - 1) < 0.08, `${what}: ${I.value} is said to be ${I.value - I.error}, and ${want} is right`);
      assert.equal(w?.trust, 'about', what);
    }
  }
  // (in cells of 200 Debye lengths, where the correction is past trusting: in words, but not in silence)
  const thick = wafer({ Nd: per(1e19), Na: per(1e19), Ln: 300e-6, Lp: 300e-6, tau: 1e-6 }).solve({ V: { right: 0.2 } });
  assert.match(thick.warnings.find((w) => !w.note)?.message ?? 'nothing', /may be well off, by how much this can't say/);
});

// (a trap's states stay where they are, and a rate that fills and empties them is read at the nodes alone: the estimate puts the total 1.5% high where it is 12%)
test('a trap that fills and empties on few cells: the grid said to be too coarse for it, and by how much not', () => {
  const { def, plan } = wider.graded(rng(hash('graded') + 700409)), fine = compile(def), { spec } = look(fine), call = { V: { [plan.side]: plan.V } }, dev = fine.regrid({ regions: finerGrid(fine.definition, spec, 1 / 1.5) }), { r, est, readings } = look(dev, call);
  const limit = look(dev.regrid({ regions: finerGrid(dev.definition, spec, 2) }), call).r.bulkReactions[0].total, peak = peakOf(est, readings), q = readings.find((x) => x.key === 'bulk 0'), off = (r.bulkReactions[0].total - limit) / q.scale;
  assert.ok(off > 0.1 && q.error / q.scale < 0.02, `${off} of its scale, put at ${q.error / q.scale}`);
  assert.ok(peak?.share > 0.05 && trustOf(est, peak) === 'none' && trustOf(est) !== 'none', JSON.stringify(est.peaks));
  const w = r.warnings.find((x) => x.code === 'grid.error');
  assert.match(w.message, /^The total of .* = X.* may be well off, by how much this can't say: the grid it was calculated on is too coarse at /);
  assert.match(w.detail, /too long for a peak there in what .* does/);
  assert.equal(check(r, { refine: false }).gridErrors, null);
});
