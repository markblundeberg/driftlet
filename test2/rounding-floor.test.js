// A Newton correction at its rows' rounding floor (steady.js: floorStall, coherent, roundingFloor).
// Two tethered couples fill a Pt face to a bare fraction b: their four levels' common mode sits in
// Σθ = 1 − b, which the couples' amounts hold to an ulp of 1, so Newton's correction there is that
// rounding over b (2e-15: 0.02–0.09 RT, every row passing). Before, the solve refused at 200
// iterations ("did not converge", its worst row 2e-3 of its tolerance), and where a correction dipped
// under stepTol by chance it promised 2e-8 RT of a state resolved to 1e-6 (loose-ends 3, item 1).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { metal, ohmic, bath } from '../src2/kit.js';

const T = 298.15, salt = { 'Na+': 100, 'Cl-': 100 };
const lib = { species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { el: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } } };
// Ox_k + Na⁺ + e⁻ = Red_k at a Pt face in 100 mM NaCl, the couples' totals 0.7 and 0.3 of 1 − b
const couples = (b, V = 0) => ({
  version: 2, T, library: [lib, metal('Pt')],
  regions: [{ name: 'm', material: 'Pt', length: 1e-7 }, { name: 'el', material: 'el', length: 1e-6, c0: salt }],
  interfaces: { 'm|el': {
    capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 },
    surface: Object.fromEntries([[0, 0, 0.7], [1, -10e3, 0.3]].flatMap(([k, mu0, share]) => [[`Ox${k}`, { capacity: 1e-5, mu0, theta0: (share * (1 - b)) / 2 }], [`Red${k}`, { capacity: 1e-5, mu0, theta0: (share * (1 - b)) / 2 }]])),
    reactions: [0, 1].map((k) => ({ equation: `Ox${k} + Na+ + e- = Red${k}`, k0: 1e-2, alpha: 0.5 })),
  } },
  contacts: { left: ohmic({ carriers: ['e-'], V }), right: bath(salt, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-8, hmax: 1e-7 },
});

test('a Newton correction at its rows\' rounding floor: the state is taken, resolved to that floor and saying so, never promised to stepTol; where Newton resolves it, the floor is silent', () => {
  // b 2e-15 at rest: every row passing for 180 iterations, the corrections undoing each other
  const r = compile(couples(2e-15)).solve(), d = r.diagnostics;
  assert.ok(r.ok, r.reason);
  assert.ok(d.floor && d.floor.correction <= d.floor.rounding, JSON.stringify(d.floor));
  assert.equal(r.state.errorBound, undefined, 'a state at its floor promises no bound');
  assert.match(d.unbounded, /resolved to that, not to 1e-8/);
  assert.ok(r.warnings.some((w) => w.code === 'solve.unbounded'), 'and says so');
  // its totals kept to rounding, and its bare fraction b within what the common mode is resolved to
  const f = r.interfaces['m|el'], b = 2e-15;
  for (const [k, share] of [[0, 0.7], [1, 0.3]]) assert.ok(Math.abs((f.theta[`Ox${k}`] + f.theta[`Red${k}`]) / (share * (1 - b)) - 1) < 1e-14, `couple ${k}'s total`);
  assert.ok(Math.abs(Math.log(f.bare / b)) <= d.floor.rounding, `bare ${f.bare} against ${b}, resolved to ${d.floor.rounding} RT`);
  // b 1e-10 at rest: its correction dipped under stepTol after stalling at 1e-6 RT, which promised
  // 2e-8 RT before; now the state is the same kind of result, at its floor
  const dip = compile(couples(1e-10)).solve();
  assert.ok(dip.ok && dip.diagnostics.floor && dip.state.errorBound === undefined, JSON.stringify({ ok: dip.ok, floor: dip.diagnostics.floor, bound: dip.state?.errorBound }));
  assert.ok(Math.abs(Math.log(dip.interfaces['m|el'].bare / 1e-10)) <= dip.diagnostics.floor.rounding);
  // b 1e-4: well resolved, bounded, no floor
  const easy = compile(couples(1e-4)).solve();
  assert.ok(easy.ok && !easy.diagnostics.floor && easy.state.errorBound === 2e-8, JSON.stringify({ floor: easy.diagnostics.floor, bound: easy.state?.errorBound }));
});
