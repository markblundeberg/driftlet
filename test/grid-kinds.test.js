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

// (a window's edges fall inside cells: what it spreads starts within one, and a level it holds turns φ̂ a corner there)
test('ports: a membrane\'s conductance and a held ion through a window of a salt, and a gate along a film of its carriers alone', () => {
  const port = (species) => ({ ports: { p: { region: 'film', window: [2.13e-5, 6.47e-5], V: 0.04, bath: { c: mix(30, 80), reference: 'phi' }, species } } });
  judged('a conductance', salt(port({ 'K+': { type: 'conductance', G: 4e8 } })), {}, { tol: 0.15, from: 5e-4, settles: false });
  judged('a held ion', salt(port({ 'Cl-': 'equilibrium' }), {}, 0), {}, { tol: 0.2, from: 1e-3, settles: false });
  // and with its edges on nodes, of every grid: a conductance; a held ion that reacts there with another, whose own making, met by the port, bends no field
  const even = (species) => ({ ...port(species), grid: { minCells: 20 } });
  const whole = (species, extra) => { const def = { ...salt(even(species)), ...extra }; def.ports.p.window = [2e-5, 8e-5]; return def; };
  judged('a conductance between nodes', whole({ 'K+': { type: 'conductance', G: 4e8 } }), {}, { tol: 0.15, from: 2e-4 });
  judged('a held ion that reacts', whole({ 'Cl-': 'equilibrium' }, { bulkReactions: [{ equation: 'K+ + Cl- = S', fixed: { S: -1e5 }, kf: { w: 3e-2 } }] }), {}, { tol: 0.15, from: 1e-4 });
  // what reacts where a level is held is made up by the port there, and crosses nothing; its profile has a corner at the window's edges
  const fed = react({ ports: { feed: { region: 'film', window: [2.5e-5, 6.25e-5], species: { A: { type: 'equilibrium', mu: RT * Math.log(5) } } } } });
  judged('a held tracer that reacts', fed, {}, { tol: 0.1, from: 2e-3, settles: false });
  // and a current between a contact and a port, the far end sealed: no two ends of one current along x
  const { right, ...ends } = salt({}).contacts;
  judged('a contact and a port', { ...salt(port({ 'K+': { type: 'conductance', G: 4e8 }, 'Cl-': { type: 'conductance', G: 2e8 } })), contacts: ends }, {}, { tol: 0.15, from: 5e-4, settles: false });
  const hold = { terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' };
  const film = (window, grid) => ({ T, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr: 0, species: { 'e-': { D: 2.6e-5, mu0: 0 } } } }, regions: [{ name: 'channel', material: 'film', length: 1e-5, donors: 0.01 }], contacts: { left: { V: 0, ...hold }, right: { V: 2, ...hold } },
    ports: { gate: { region: 'channel', V: 1.5, area: 5e7, capacitance: { C: 1e-3, zeroCharge: 0.3 }, ...(window && { window }) } }, ...(grid && { grid }) });
  judged('a gate', film(), {}, { tol: 0.1, from: 1e-3 });
  // (pinched off within one cell: no number)
  assert.equal(trustOf(look(compile(film(null, { minCells: 10 }))).est), 'none');
  // and a gate over half its channel, where the carriers jump with its edge, gets none
  assert.match(look(compile(film([2e-6, 6e-6]))).est.reason, /^no estimate: a plate that stops inside 'channel' \('gate'\)$/);
});

test('a held window inside a region that stores charge: an estimate at rest, none of a species that passes its edge', () => {
  const layer = (V) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 4e-7, donors: units.perCm3(1e17) }], contacts: { left: ohmic({ V: 0 }) }, ports: { tap: { region: 'n', window: [2e-7, 3e-7], terminal: 'e-', species: { 'e-': 'equilibrium' }, V } }, grid: { hmin: 2e-9, hmax: 2e-8 } });
  assert.ok(look(compile(layer(0))).est.ok);
  assert.match(look(compile(layer(0.1))).est.reason, /^no estimate: e- passing the edge of a port's window inside 'n', where ε > 0$/);
});

// (a reverse-biased junction whose traps recombine on two or three nodes of its depletion layer: the estimate, linear, puts the total 3% low where it is 32% high)
test('a reaction that peaks on few cells: the grid said to be too coarse for it, and by how much not', () => {
  const { def, plan } = wider.graded(rng(hash('graded') + 700001));
  delete def.geometry;
  const fine = compile(def), { spec } = look(fine), call = { V: { [plan.side]: plan.V } }, dev = fine.regrid({ regions: finerGrid(fine.definition, spec, 1 / 3) }), { r, est, readings } = look(dev, call);
  const limit = look(dev.regrid({ regions: finerGrid(dev.definition, spec, 2) }), call).r.bulkReactions[0].total, peak = peakOf(est, readings), q = readings.find((x) => x.key === 'bulk 0');
  assert.ok((r.bulkReactions[0].total - limit) / q.scale > 0.1 && q.error / q.scale < -0.01, `${r.bulkReactions[0].total} beside ${limit}, its error put at ${q.error}`);
  assert.ok(peak?.key === 'bulk 0' && peak.share > 0.1 && trustOf(est, peak) === 'none' && trustOf(est) !== 'none');
  const w = r.warnings.find((x) => x.code === 'grid.error');
  assert.match(w.message, /^The total of e- \+ h\+ = 0 may be well off, by how much this can't say: the grid it was calculated on is too coarse at /);
  assert.match(w.detail, /too long for a peak there in what e- \+ h\+ = 0 does/);
  assert.equal(check(r, { refine: false }).gridErrors, null);
  // and where the cells follow it, its size again
  const at = look(fine.regrid({ regions: finerGrid(fine.definition, spec, 4) }), call);
  assert.equal(peakOf(at.est, at.readings), null);
});
