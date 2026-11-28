// Two additions to the operator for the slice's Newton (src2/operator.js head):
//   factor() equilibrates rows before pivoting, and solve() takes one atol per row.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compileOperator } from '../src2/operator.js';
import { form } from '../src2/forms.js';

const unit = (k) => form([k], [1]);
const entry = (r, c) => ({ scatter: unit(r), form: unit(c) });

test('row equilibration: a pivot row with a huge partner entry no longer wipes out the other row', () => {
  // [[1, 1e12], [0.5, 1]]: unscaled partial pivoting takes the first row's 1 and grows the second
  // row's 1 into 1 − 5e11, losing x0's digits (1e-4 here); scaled, the second row pivots.
  const plan = compileOperator({ sizes: [2], J: [entry(0, 0), entry(0, 1), entry(1, 0), entry(1, 1)] });
  const op = plan.bind({ J: [1, 1e12, 0.5, 1] });
  const x = new Float64Array([1, 1]);
  const b = op.apply(x, new Float64Array(2));
  const out = op.solve(b, new Float64Array(2), { maxSteps: 0 });
  assert.ok(Math.abs(out[0] - 1) < 1e-15 && Math.abs(out[1] - 1) < 1e-15, `${out}`);
  // the action and the residual stay in physical rows
  assert.deepEqual(Array.from(op.apply(out, new Float64Array(2))), Array.from(b));
});

test('per-row atol: a row whose RHS lies below the solution\'s resolution passes on its own floor', () => {
  // x0 − x1 = 1e-30 beside x0 + x1 = 2: in doubles x0 = x1 = 1, so the first row's terms cancel to
  // exactly 0 and its residual is its RHS, which no relative test passes (the slice's Newton meets
  // this at a neutrality hold whose RHS is round-off, and at ties an ulp off). A floor in that
  // row's own units does, while the second row keeps a relative test.
  const plan = compileOperator({ sizes: [2], J: [{ scatter: unit(0), form: form([0, 1], [1, -1]) }, { scatter: unit(1), form: form([0, 1], [1, 1]) }] });
  const op = plan.bind();
  const rhs = new Float64Array([1e-30, 2]);
  assert.throws(() => op.solve(rhs, new Float64Array(2)), /refinement failed/);
  assert.throws(() => op.solve(rhs, new Float64Array(2), { atol: 1e-31 }), /refinement failed/);
  const x = op.solve(rhs, new Float64Array(2), { atol: new Float64Array([1e-20, 0]) });
  assert.deepEqual(Array.from(x), [1, 1]);
  assert.throws(() => op.solve(rhs, new Float64Array(2), { atol: new Float64Array(3) }), /invalid refinement options/);
  assert.throws(() => op.solve(rhs, new Float64Array(2), { atol: new Float64Array([NaN, 0]) }), /invalid refinement options/);
});

test('a local law is written into its row: the same solution as the bordered law, no border', () => {
  // three blocks of one slot; row 1's balance replaced by x0 + 2x1 + x2 = 7
  const J = [entry(0, 0), entry(0, 1), entry(1, 0), entry(1, 1), entry(1, 2), entry(2, 1), entry(2, 2)];
  const slopes = [3, 1, 1, -2, 1, 1, 4];
  const forms = [form([0, 1], [1, 2]), unit(2)];
  const rhs = (plan, n) => plan.packRhs(new Float64Array([1, 999, 2]), [7], new Float64Array(n));
  const bordered = compileOperator({ sizes: [1, 1, 1], J, laws: [{ row: 1, forms }] });
  const local = compileOperator({ sizes: [1, 1, 1], J, laws: [{ row: 1, forms, local: true }] });
  assert.equal(bordered.size, 4);
  assert.equal(local.size, 3);
  const a = bordered.bind({ J: slopes, laws: [1, 1] }).solve(rhs(bordered, 4), new Float64Array(4));
  const opL = local.bind({ J: slopes, laws: [1, 1] });
  const b = opL.solve(rhs(local, 3), new Float64Array(3));
  for (let k = 0; k < 3; k++) assert.ok(Math.abs(a[k] - b[k]) < 1e-14, `${a} vs ${b}`);
  assert.ok(Math.abs(b[0] + 2 * b[1] + b[2] - 7) < 1e-14);
  assert.equal(opL.diagnostics.borderWidth, 0);
  // a local law must read its row's neighbours only
  assert.throws(() => compileOperator({ sizes: [1, 1, 1, 1], J, laws: [{ row: 0, forms: [unit(3)], local: true }] }), /local law reads beyond/);
});
