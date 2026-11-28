import { test } from 'node:test';
import assert from 'node:assert/strict';
import { addTerm } from '../src2/kernels/sum.js';
import { solveDense } from '../src2/kernels/dense.js';
import { addToState } from '../src2/kernels/state.js';

test('addTerm: an affinity summed exactly, in any order (round 4, B6)', () => {
  // Exact sums of doubles as integers in units of 2^-200 (every term here is a multiple of that).
  const big = (x) => BigInt(x * Number(1n << 200n));
  // large terms that nearly cancel, as A's and B's μ°/RT do, the last leaving a ~ 1e-9
  const terms = [[1, 40.123456789], [-1, 39.98765432101], [3, 0.30000000000000004], [-2, 0.1], [0.5, 7.77]];
  terms.push([-1, terms.reduce((s, [nu, x]) => s + nu * x, 0) - 1e-9]);
  const want = terms.reduce((s, [nu, x]) => s + big(nu * 2) * big(x), 0n); // ν·2 keeps ½ an integer
  const scale = Number(1n << 200n), wantA = Number(want) / (2 * scale * scale);
  let plainSpread = 0;
  for (let k = 0; k < 720; k++) {
    // every order (6! of them)
    const order = [], rest = [...terms];
    for (let m = k, j = rest.length; j > 0; j--) order.push(rest.splice(m % j, 1)[0]), (m = Math.floor(m / j));
    const acc = new Float64Array(2);
    let plain = 0;
    for (const [nu, x] of order) addTerm(acc, nu, x, 0), (plain += nu * x);
    const a = acc[0] + acc[1];
    assert.ok(Math.abs(a - wantA) <= Math.abs(wantA) * Number.EPSILON + 1e-28, `order ${k}: ${a} vs ${wantA}`);
    plainSpread = Math.max(plainSpread, Math.abs(plain - wantA) / Math.abs(wantA));
  }
  assert.ok(plainSpread > 1e-8, `a plain sum loses a's digits here (${plainSpread})`); // the test's teeth
  // an ∞ passes through (a participant at c = 0)
  const acc = new Float64Array([2, 0]);
  addTerm(acc, -1, Infinity, 0);
  addTerm(acc, 3, 0.1, 0);
  assert.equal(acc[0] + acc[1], -Infinity);
});

test('compact increments preserve a sub-ulp step through cancellation', () => {
  const u = Float64Array.of(40, -40), lo = new Float64Array(2);
  addToState(u, lo, [2e-18, -6e-18], 0.5);
  addToState(u, lo, [-40, 40]);
  assert.deepEqual(Array.from(u), [1e-18, -3e-18]);
});

test('dense pivoting and column convention', () => {
  assert.deepEqual(solveDense([[0, 3], [2, 1]], [6, 4]), [1, 2]);
  assert.deepEqual(solveDense([[0, 2], [3, 1]], [6, 4], { byColumns: true }), [1, 2]);
});
