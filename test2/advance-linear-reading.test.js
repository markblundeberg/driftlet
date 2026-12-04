// A current's carried error read linearly (advance.js errorsAt): currentError = ∇I·E, the reading's
// gradient at the state along its carried error E, in place of the difference I(x) − I(x − E) with the
// Ramo weight λ refreshed at x − E (one factorization and one evaluation more a reading, at every landing
// and every call's end). The two agree to first order exactly where λ doesn't move with the state, which a
// linear dielectric gives: a terminal's charge is a fixed sum of the stored charges and the Gauss rows.
// Here, from each returned state, recomputed independently on a reader of the test's own: λ at x and at
// x − E, and the old difference, against the currentError advance returned. (2.0/speed-build: over test2's
// readings the two forms within 2e-4 of the promise's scale wherever the reading resolves its error.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { compile as compileFacade } from '../src2/index.js';
import { internalsOf } from '../src2/api.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { advance } from '../src2/advance.js';
import { stepEquation } from '../src2/step-equation.js';
import { storagePlan } from '../src2/storage.js';
import { stateCurrent } from '../src2/state-current.js';
import { sample } from '../src2/step-newton.js';
import { evaluate } from '../src2/assemble.js';
import { addToState } from '../src2/kernels/state.js';
import { cvCell, sweep } from './cv-fixtures.js';
import * as fx from './slice-fixtures.js';

const NEWTON = { rtol: 1e-3, atol: 1e-7, rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8, maxIterations: 24 };

// From a returned state: the current at x, the old difference (λ refreshed at x − E, s = 1, as the reading
// took it), and how far λ moved between the two refreshes (relative to its largest entry). vdot: the drive's
// rate per terminal, in V̂ per second, as advance's end reading takes it (null: none moves).
function readings(model, st, t, vdot = null) {
  const eqn = stepEquation(model, model.drive(), storagePlan(model), NEWTON, { iterations: 0, factorizations: 0 });
  try {
    const sc = stateCurrent(model, eqn), x = sample(model), y = sample(model), nT = model.terminals.length;
    x.u.set(st.u); x.uLo.set(st.uLo); x.V.set(st.driveSample);
    evaluate(model, x.u, x.uLo, x.V, x.ws);
    assert.ok(sc.refresh(x).ok, 'λ at x');
    const lambda = Float64Array.from(sc.lambda[t]), I = sc.read(x, new Float64Array(nT), vdot)[t];
    y.u.set(x.u); y.uLo.set(x.uLo); y.V.set(x.V);
    addToState(y.u, y.uLo, st.carried.E, -1);
    evaluate(model, y.u, y.uLo, y.V, y.ws);
    assert.ok(sc.refresh(y).ok, 'λ at x − E');
    let moved = 0, big = 0;
    for (let k = 0; k < lambda.length; k++) { moved = Math.max(moved, Math.abs(sc.lambda[t][k] - lambda[k])); big = Math.max(big, Math.abs(lambda[k])); }
    return { I, difference: I - sc.read(y, new Float64Array(nT), vdot)[t], lambdaMoved: moved / (big || 1) };
  } finally {
    eqn.release();
  }
}

function judge(name, model, r, terminal, vdot) {
  assert.ok(r.ok, `${name}: ${r.reason}`);
  const t = model.terminals.findIndex((q) => q.name === terminal), T = r.state.terminals[terminal];
  const { I, difference, lambdaMoved } = readings(model, r.state, t, vdot);
  assert.ok(Math.abs(I - T.current) <= 1e-9 * Math.abs(T.current), `${name}: the same reading, ${I} against ${T.current}`);
  assert.ok(lambdaMoved <= 1e-10, `${name}: λ moved ${lambdaMoved} of itself between x and x − E`);
  const scale = 1e-3 * Math.abs(T.current) + 1e-10 + T.currentResolution;
  // (within 1e-3 of the error itself, or 1e-3 of the promise's scale where the error is far under it)
  const off = Math.abs(T.currentError - difference);
  assert.ok(off <= 1e-3 * Math.max(Math.abs(difference), scale), `${name}: ∇I·E ${T.currentError} against the difference ${difference} (scale ${scale})`);
  assert.ok(Math.abs(difference) > 1e-3 * scale, `${name}: an error the comparison resolves (${difference} against ${scale})`);
  return { error: T.currentError, difference, scale };
}

test('∇I·E is the refreshed difference, λ the same at x and x − E: a ramped CV past its vertex, a diode in its decay, a blocking salt cell', () => {
  // the Fe CV a step past its vertex (6 s), the drive ramping back at 0.1 V/s: the reading's drive-rate term
  // in both (its x-derivative is the storage's second derivative in the drive: zero here)
  const cv = compile(cvCell()), sw = sweep(), start = solve(cv, null, { V: { left: sw.from } });
  assert.ok(start.ok, start.reason);
  const r = advance(cv, start.state, sw.drive, { breakpoints: sw.breakpoints, linearDrive: true, t1: 6.5 });
  const VT = cv.VT, vdot = Float64Array.from(cv.terminals, (q) => (q.name === 'left' ? -0.1 / VT : 0));
  judge('the Fe CV at 6.5 s', cv, r, 'left', vdot);
  // the forward diode stepped 0.3 → 0.32 V, ended inside its decay (a dielectric: λ the Ramo weight)
  const d = compile(fx.diode({ Va: 0.3 })), hold = solve(d, null, { V: { left: 0.3 } });
  assert.ok(hold.ok, hold.reason);
  for (const t1 of [1e-10, 1e-9]) judge(`the diode at ${t1} s`, d, advance(d, hold.state, { V: { left: 0.32 } }, { t1 }), 'left');
  // the salt cell against its blocking plate, stepped 0.1 → 0.11 V (a capacitor's charge in the reading)
  const s = compile(fx.salt({ V: 0.1 })), rest = solve(s, null, { V: { right: 0.1 } });
  assert.ok(rest.ok, rest.reason);
  judge('the salt cell at 1e-8 s', s, advance(s, rest.state, { V: { right: 0.11 } }, { t1: 1e-8 }), 'right');
});

test('where ∇I·E\'s own rounding is over a hundredth of the scale, the difference is taken: a held current\'s Kirchhoff twin reads 0, a junction\'s rounding stays under its resolution', () => {
  // A diode held at a reverse current: its other contact's Ramo reading is Kirchhoff's −I to the bit at any
  // state, so its error is 0. ∇I's entry on the held V is an ulp of two partials of ~1e4 a thermal unit that
  // cancel, and E's 0.017 RT there read 3e-9 A/m², 1.4–1.7× the scale (drives.test.js's step deep in reverse)
  const drive = (def, side, c) => ({ ...def, contacts: { ...def.contacts, [side]: { ...def.contacts[side], V: undefined, ...c } } });
  const def = fx.diode(), vm = compile(def), vs = solve(vm, null, { V: { left: -1 } });
  assert.ok(vs.ok, vs.reason);
  const I = solution(vm, vs.state).terminals.left.current, im = compile(drive(def, 'left', { I })), is = solve(im, null);
  assert.ok(is.ok, is.reason);
  let s = { ...is.state, time: 0 };
  for (let k = 1; k <= 3; k++) {
    const r = advance(im, s, { I: { left: 1.01 * I } }, { t1: k * 100, step: 100 });
    assert.ok(r.ok, r.reason);
    assert.equal(r.state.terminals.right.currentError, 0, `step ${k}: the right contact's error, Kirchhoff's`);
    assert.ok(r.diagnostics.readingDifferences >= 1, 'taken as the difference');
    s = r.state;
  }
  // stress2's junction 18 (advance-gauss-floor), its right contact at a held I = 0: the left current is 0 by
  // Kirchhoff and reads ~1e-9 A/m², rounding under its resolution of ~2e-6; its error, the difference, reads
  // that rounding (I(x − s·E) wandering by ±2e-9 at any s), far under the resolution the scale counts
  const ions = { 'K+': { z: 1, D: 2.052844622360725e-9, mu0: -283270 }, 'Zn2+': { z: 2, D: 7.374296216247264e-10, mu0: -147060 }, 'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 }, 'NO3-': { z: -1, D: 1.995150981977567e-9, mu0: -111250 } };
  const water = { species: Object.entries(ions).map(([name, q]) => ({ name, z: q.z, cRef: 1000 })), materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(ions).map(([n, q]) => [n, { D: q.D, mu0: q.mu0 }])), T: 300, mu0T: 298.15 } } };
  const left = { 'K+': 0.026663502129836616, 'Zn2+': 33.16272192857738, 'NO3-': 35.27483167251197, 'Cl-': 31.07727568677263 };
  const right = { 'K+': 684.0823310531177, 'Zn2+': 29.67847055647269, 'NO3-': 509.74282014115687, 'Cl-': 233.6964520249063 };
  const half = 0.00022354101850776916;
  const dev = compileFacade({ T: 300, library: [water], regions: [{ name: 'a', material: 'water', length: half, c0: { ...left } }, { name: 'b', material: 'water', length: half, c0: { ...right } }],
    contacts: { left: { bath: { c: { ...left }, reference: 'NO3-' }, V: 0 }, right: { bath: { c: { ...right }, reference: 'NO3-' }, I: 0 } }, grid: { hmin: 3.22e-10, hmax: 4e-5, ratio: 1.2 } });
  const a = dev.advance({ by: 1e-9 });
  assert.ok(a.ok, a.reason);
  const model = internalsOf(dev).model, T = a.terminals.left, { difference, lambdaMoved } = readings(model, a.state, 0);
  assert.ok(lambdaMoved <= 1e-10, `λ moved ${lambdaMoved}`);
  assert.ok(a.diagnostics.readingDifferences >= 1, 'taken as the difference');
  assert.ok(Math.abs(T.currentError - difference) <= 1e-12 * Math.abs(difference), `its error ${T.currentError}, the difference ${difference}`);
  assert.ok(Math.abs(T.currentError) < 0.01 * T.currentResolution, `${T.currentError} far under the resolution ${T.currentResolution}`);
});
