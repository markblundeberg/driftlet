// What the assembly and the step equation keep per layout (flat copies of the records, read at every
// evaluation instead of the records themselves: 2.0/speed-b) answers as the records do, and follows a
// record changed in place.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { evaluate, workspace, inputConstantsChanged } from '../src2/assemble.js';
import { linear } from '../src2/constitutive.js';
import { thinCell } from './electrode-fixtures.js';

// Pt | a redox couple in salt | Pt, each face capacitive (electrode-fixtures.js): each face's zero charge
// an input constant of a linear store (the charge homotopy's offsets: steady.js chargeHomotopy)
const cell = (zc) => thinCell(0.05, { zc, grid: { hmin: 2e-10, hmax: 5e-9, ratio: 1.2 } });
const offsets = (model) => model.layout.stores.filter((st) => st.law === linear).flatMap((st) => st.inputs.filter((x) => x.constant !== 0));
const same = (a, b, what) => {
  for (const k of ['Fhi', 'Flo', 'amount', 'rate', 'slopes', 'coefJ']) {
    for (let i = 0; i < a[k].length; i++) if (!Object.is(a[k][i], b[k][i])) assert.fail(`${what}: ${k}[${i}] ${a[k][i]} against ${b[k][i]}`);
  }
};

test('an input constant changed in place reaches the next evaluation, as a model compiled with it evaluates', () => {
  const A = compile(cell(0.1)), B = compile(cell(0.3));
  const xa = offsets(A), xb = offsets(B);
  assert.ok(xa.length >= 2 && xa.length === xb.length, `the plates' zero charges are input constants (${xa.length})`);
  const s = solve(B, null);
  assert.ok(s.ok, s.reason);
  const V = B.driveSample(), wa = workspace(A), wb = workspace(B);
  evaluate(A, s.state.u, s.state.uLo, V, wa); // (A's kernel made, at its own constants)
  evaluate(B, s.state.u, s.state.uLo, V, wb);
  assert.throws(() => same(wa, wb, 'before'), /before/, 'the two models differ before the change');
  const kept = xa.map((x) => x.constant);
  try {
    xa.forEach((x, k) => { x.constant = xb[k].constant; });
    inputConstantsChanged(A);
    evaluate(A, s.state.u, s.state.uLo, V, wa);
    same(wa, wb, 'after the change');
  } finally {
    xa.forEach((x, k) => { x.constant = kept[k]; });
    inputConstantsChanged(A);
  }
  evaluate(A, s.state.u, s.state.uLo, V, wa);
  const fresh = workspace(A), C = compile(cell(0.1));
  evaluate(C, s.state.u, s.state.uLo, V, fresh);
  same(wa, fresh, 'restored');
});
