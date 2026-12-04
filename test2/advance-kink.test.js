// The carried error after a kink in the drive (advance.js, estimateBE's head): the first BDF2 step after a BE
// step takes its defect's F̈ from inside the step (its start, its halves' middle, its end), not through the
// rate at the breakpoint, which belongs to the drive before the kink and to the relaxation the kink sets off.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY } from '../src2/index.js';
import { ohmic, aqueous, bath, metal, triangle } from '../src2/kit.js';

test('the ferrocene triangle\'s return sweep: no rerun for a kink\'s relaxation, its estimate past the vertex a small part of its scale', () => {
  // docs/device.md's surface-confined couple under a 0.01 V/s triangle, the whole 120 s cycle recorded every
  // 0.5 s. Through the vertex's rate, the first BDF2 step read the double layer's charging current flipping,
  // 2·C·|V̇|·c₃ ≈ 1.3e-3 A/m², as the next landing's error: 667× its scale at 61 s where the true error is 6.2e-9
  // A/m², 0.003× (against a run at rtol 1e-8), and its two reruns took 7,089 steps where this takes 557, the worst
  // true error over the trace 0.94× its scale, estimated 0.94× (2.0/speed-build, tri2.mjs)
  const G = 1e-6, sol = aqueous(['K+', 'ClO4-'], { epsr: 0 }), phi = sol.materials.water.species['ClO4-'].mu0 / FARADAY;
  const dev = compile({ T: 298.15, library: [sol, metal('Au')], regions: [{ name: 'gold', material: 'Au', length: 1e-6 }, { name: 'sol', material: 'water', length: 100e-9, grid: { minCells: 4 } }],
    interfaces: { 'gold|sol': { capacitance: { C: 0.2, zeroCharge: -phi }, diffuse: { epsr: 78.4 }, surface: { Fc: { mu0: 0, capacity: G, theta0: 0.98 }, FcClO4: { mu0: 0, capacity: G, theta0: 0.01 } },
      reactions: [{ equation: 'Fc + ClO4- = FcClO4 + e-', k0: 10 * G, alpha: 0.5 }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: -0.3 }), right: bath({ 'K+': 1000, 'ClO4-': 1000 }, { reference: 'ClO4-', V: 0 }) } });
  const rest = dev.solve();
  const r = dev.advance({ from: rest, by: 120, V: { left: triangle({ from: -0.3, to: 0.3, period: 120 }) }, record: { every: 0.5 } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.rerun, undefined, 'no rerun');
  assert.ok(r.diagnostics.accepted < 800, `${r.diagnostics.accepted} steps`);
  const t = r.trace.t, { currentError: E, currentScale: S } = r.trace.terminals.left;
  for (let k = 0; k < t.length; k++) if (t[k] > 60 && t[k] <= 62) assert.ok(Math.abs(E[k]) < 0.5 * S[k], `t=${t[k]}: estimate ${Math.abs(E[k]) / S[k]}× its scale`);
});

test('on a smooth decay the first BDF2 step\'s defect keeps the carried error at the true one: the bulk RC of a salt cell under errorEstimate \'halves\'', () => {
  // stress2's cell 8 stepped 0.062 V against its blocking electrode: the bulk's RC decay (τ ≈ 3e-6 s), its
  // estimate against a run at rtol 1e-10. Measured 1.002–1.027 (the Taylor defect before, the same); the halves'
  // Richardson in its place, K(q)·(coarse − fine), read 1.14–1.43 on every step and 1.2–1.35 from the first BDF2
  // step alone in the scalar recursion: coarse and fine take the history's error by different maps
  const sp = { 'Na+': { z: 1, D: 1.3993330231115009e-9, mu0: -261905 }, 'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 }, 'OH-': { z: -1, D: 5.273e-9, mu0: -157244 } };
  const water = { species: Object.entries(sp).map(([name, s]) => ({ name, z: s.z, cRef: 1000 })), materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(sp).map(([n, s]) => [n, { D: s.D, mu0: s.mu0 }])), T: 300, mu0T: 298.15 } } };
  const c = { 'Na+': 691.5191266761378, 'Cl-': 489.89919448202335, 'OH-': 201.61993219411457 };
  const dev = compile({ T: 300, library: [water], regions: [{ name: 'cell', material: 'water', length: 0.0008758290756896417, c0: { ...c } }],
    contacts: { left: { bath: { c: { ...c }, reference: 'Cl-' }, V: 0 }, right: { V: 0, capacitance: { C: 0.03901802932435284, zeroCharge: 0 } } }, grid: { hmin: 1e-9, hmax: 4e-5, ratio: 1.5 } });
  const rest = dev.solve({ V: { right: 0 } }), V = { right: 0.06206241282983683 };
  for (const to of [1e-7, 1e-6]) {
    const a = dev.advance({ from: rest, V, to, numerics: { errorEstimate: 'halves' } }), ref = dev.advance({ from: rest, V, to, rtol: 1e-10 });
    assert.ok(a.ok && ref.ok, `${a.reason} ${ref.reason}`);
    const ratio = a.terminals.right.currentError / (a.terminals.right.current - ref.terminals.right.current);
    assert.ok(ratio > 0.9 && ratio < 1.1, `at ${to} s: estimate ${ratio}× the true error`);
  }
  // and a call of two steps, BE then the first BDF2 (h = τ/10): its carried error 0.965× the true one, as the
  // scalar recursion reads it (the Taylor defect 0.981, none at all 1.004: the step's own error is a small part
  // beside the BE step's carried through it; tripled, 0.885)
  const h = 3e-7, a = dev.advance({ from: rest, V, to: 2 * h, maxStep: h, rtol: 0.1, numerics: { initialStep: h } }), ref = dev.advance({ from: rest, V, to: 2 * h, rtol: 1e-10 });
  assert.ok(a.ok && ref.ok, `${a.reason} ${ref.reason}`);
  assert.deepEqual([a.diagnostics.be, a.diagnostics.bdf2], [1, 1]);
  const ratio = a.terminals.right.currentError / (a.terminals.right.current - ref.terminals.right.current);
  assert.ok(ratio > 0.94 && ratio < 1.06, `two steps: estimate ${ratio}× the true error`);
});
