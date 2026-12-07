// A sealed species inside a statistics model of several species: the cold start's flat level for its
// stretch (start.js step 4) bisected from its store's own inverse, which a model of several species
// doesn't have (statStore's inverse is NaN there), and from a NaN guess every probe was NaN: "no level of
// its stretch holds its starting amount", where the amount changes sign between η = −1 and 0. (The
// oracle's F4, 2.0/oracle-fixes-b: a sealed KCl under Debye–Hückel, 1.x's carry 7, and a lattice partner,
// carry 40; their workaround was the ideal solve, an edit and a carry.) The second routes: the uniform
// neutral closed form, and that carried route.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

// closed KCl, 10 mol/m³, both ions blocked at both ends of a 1 µm cell: the steady state is c0, uniform
// and neutral, whatever the statistics (no field, no gradient)
const kcl = (statistics) => ({
  T: 298.15, species: [{ name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }],
  materials: { w: { epsr: 80, species: { 'K+': { D: 1e-9, cRef: 10, mu0: 0 }, 'Cl-': { D: 1e-9, cRef: 10, mu0: 0 } }, ...(statistics && { statistics }) } },
  regions: [{ name: 'cell', material: 'w', length: 1e-6, c0: { 'K+': 10, 'Cl-': 10 } }],
  contacts: {
    left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { 'K+': 'blocked', 'Cl-': 'blocked' } },
    right: { phi: 'uncharged', species: { 'K+': 'blocked', 'Cl-': 'blocked' } },
  },
  grid: { minCells: 8 },
});

test('a sealed KCl under Debye–Hückel starts cold: c0 everywhere, as the ideal-then-carried route gives', () => {
  for (const a of [4e-10, 0]) {
    const DH = [{ type: 'debye-huckel', species: ['K+', 'Cl-'], a }];
    const dev = compile(kcl(DH)), r = dev.solve({});
    assert.ok(r.ok, `a = ${a}: ${r.reason}`);
    for (const s of ['K+', 'Cl-']) assert.ok(r.c[s].every((c) => Math.abs(c - 10) <= 1e-12 * 10), `${s}: ${Math.min(...r.c[s])} … ${Math.max(...r.c[s])}`);
    // the carried route
    const ideal = compile(kcl()), r0 = ideal.solve({}), d = ideal.edit({ 'materials/w/statistics': DH }), carried = d.solve({ from: d.carry(r0) });
    assert.ok(carried.ok, carried.reason);
    for (const s of ['K+', 'Cl-']) carried.c[s].forEach((c, g) => assert.ok(Math.abs(c - r.c[s][g]) <= 1e-12 * 10, `${s} at ${g}: cold ${r.c[s][g]}, carried ${c}`));
    // and advance's cold start, from c0
    const t = dev.advance({ by: 1e-6 });
    assert.ok(t.ok, t.reason);
    assert.ok(t.c['K+'].every((c) => Math.abs(c - 10) <= 1e-12 * 10));
  }
});

test('a sealed species on a lattice beside an open partner starts cold: the lattice\'s closed form', () => {
  // X sealed at 5 mol/m³, Y held at the left at μ_Y; one lattice of c_max 100 (c_ref 1 each). At rest X
  // is uniform at its c0 and Y at its level: c_Y/(c_max − c_X − c_Y)·(c_max/c_ref) = e^{μ_Y/RT}, so
  // c_Y = (c_max − c_X)·w/(1 + w), w = e^{μ_Y/RT}·c_ref/c_max
  const T = 298.15, RT = 8.314462618 * T, muY = -1916.7045086538742;
  const def = {
    T, species: [{ name: 'X', z: 0 }, { name: 'Y', z: 0 }],
    materials: { film: { epsr: 4, species: { X: { D: 1e-9, cRef: 1, mu0: 0 }, Y: { D: 1e-9, cRef: 1, mu0: 0 } }, statistics: [{ type: 'lattice', species: ['X', 'Y'], cMax: 100 }] } },
    regions: [{ name: 'film', material: 'film', length: 1e-6, c0: { X: 5, Y: 30 } }],
    contacts: { left: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { Y: { type: 'equilibrium', mu: muY }, X: 'blocked' } }, right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 }, species: { X: 'blocked', Y: 'blocked' } } },
    grid: { minCells: 8 },
  };
  const w = Math.exp(muY / RT) / 100, cY = (95 * w) / (1 + w); // 0.436447 mol/m³
  const dev = compile(def), r = dev.solve({});
  assert.ok(r.ok, r.reason);
  assert.ok(r.c.X.every((c) => Math.abs(c - 5) <= 1e-12 * 5), `X ${r.c.X}`);
  assert.ok(r.c.Y.every((c) => Math.abs(c - cY) <= 1e-9 * cY), `Y ${r.c.Y[3]} against ${cY}`);
  const t = dev.advance({ by: 1e-12 });
  assert.ok(t.ok, t.reason);
  // (at 1 ps c0 but beside the left end, whose Y the contact holds: the first cell's exchange,
  // D·Δc/h·t over its box, moves node 1 by ~6e-8 of its c0)
  assert.ok(t.c.X.every((c) => Math.abs(c - 5) <= 1e-6 * 5) && t.c.Y.slice(1).every((c) => Math.abs(c - 30) <= 1e-6 * 30), `at 1 ps, still c0: X ${t.c.X}, Y ${t.c.Y}`);
});
