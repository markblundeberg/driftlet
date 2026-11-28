// Three additions to the operator for the slice's Newton (src2/operator.js head): factor()
// equilibrates rows before pivoting, solve() takes one atol per row, and a local law takes its
// row in place. (Ported to the solve that returns a report: solve-fix.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compileOperator } from '../src2/operator.js';
import { form } from '../src2/forms.js';

const unit = (k) => form([k], [1]);
const entry = (r, c) => ({ scatter: unit(r), form: unit(c) });

test('row equilibration: a pivot row with a huge partner entry no longer wipes out the other row', () => {
  // [[1, 1e12], [0.5, 1]] x = b for x = (0.3, 0.7): unscaled partial pivoting takes the first row's
  // 1, and x₀ then comes from cancelling 7e11 against 7e11 (0.29993 here, 7e-5 off); scaled, the
  // second row pivots. (With x = (1, 1) every number is exact and no pivoting can lose a digit.)
  const plan = compileOperator({ sizes: [2], J: [entry(0, 0), entry(0, 1), entry(1, 0), entry(1, 1)] });
  const op = plan.bind({ J: [1, 1e12, 0.5, 1] });
  const x = new Float64Array([0.3, 0.7]);
  const b = op.apply(x, new Float64Array(2));
  op.factor({ probe: false });
  const out = op.solve(b, new Float64Array(2), { maxSteps: 0 }).x;
  assert.ok(Math.abs(out[0] - 0.3) < 1e-15 && Math.abs(out[1] - 0.7) < 1e-15, `${out}`);
  // the action, the residual and the snapshot stay in physical rows
  assert.deepEqual(Array.from(op.apply(x, new Float64Array(2))), Array.from(b));
  assert.deepEqual(Array.from(op.expand().A.B), [1, 1e12, 0.5, 1]);
});

test('per-row atol: a row accepted at its own floor, in its own units, without refining', () => {
  // x₀ = 0 alone in row 0, beside 40.3·x₀ + 6.1·x₁ = 1: partial pivoting takes row 1 for x₀'s
  // column, so the factor leaves x₀ as rounding dust, which row 0 (its residual its own scale)
  // passes on no relative test. Refinement would reach the exact 0; a caller that won't refine
  // (Newton, whose own convergence test has a floor per row) gives that row a floor instead.
  const plan = compileOperator({ sizes: [2], J: [entry(0, 0), entry(1, 0), entry(1, 1)] });
  const rhs = new Float64Array([0, 1]), once = { maxSteps: 0, xtol: Infinity };
  const bare = plan.bind({ J: [1, 40.3, 6.1] }).solve(rhs, new Float64Array(2), once);
  assert.equal(bare.ok, false);
  assert.notEqual(bare.x[0], 0);
  assert.equal(plan.bind({ J: [1, 40.3, 6.1] }).solve(rhs, new Float64Array(2), { ...once, atol: 1e-40 }).ok, false);
  // (the dust is about ε·|x₁|: 2.8e-18 here)
  const floored = plan.bind({ J: [1, 40.3, 6.1] }).solve(rhs, new Float64Array(2), { ...once, atol: new Float64Array([1e-16, 0]) });
  assert.equal(floored.ok, true);
  assert.ok(Math.abs(floored.x[0]) < 1e-16 && Math.abs(floored.x[1] - 1 / 6.1) < 1e-16);
  assert.equal(plan.bind({ J: [1, 40.3, 6.1] }).solve(rhs, new Float64Array(2)).ok, true, 'refined, it needs none');
  // the slice's first case, x₀ − x₁ = 1e-30 beside x₀ + x₁ = 2: a double cannot hold that
  // difference, and the double floor (2ε of |x₀| + |x₁|) now passes it with no atol at all
  const tie = compileOperator({ sizes: [2], J: [{ scatter: unit(0), form: form([0, 1], [1, -1]) }, { scatter: unit(1), form: form([0, 1], [1, 1]) }] });
  const report = tie.bind().solve(new Float64Array([1e-30, 2]), new Float64Array(2));
  assert.deepEqual([report.ok, ...report.x], [true, 1, 1]);
  const op = tie.bind();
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
  const a = bordered.bind({ J: slopes, laws: [1, 1] }).solve(rhs(bordered, 4), new Float64Array(4)).x;
  const opL = local.bind({ J: slopes, laws: [1, 1] });
  const b = opL.solve(rhs(local, 3), new Float64Array(3)).x;
  for (let k = 0; k < 3; k++) assert.ok(Math.abs(a[k] - b[k]) < 1e-14, `${a} vs ${b}`);
  assert.ok(Math.abs(b[0] + 2 * b[1] + b[2] - 7) < 1e-14);
  assert.equal(opL.diagnostics.borderWidth, 0);
  // a local law must read its row's neighbours only
  assert.throws(() => compileOperator({ sizes: [1, 1, 1, 1], J, laws: [{ row: 0, forms: [unit(3)], local: true }] }), /local law reads beyond/);
});
