import { test } from 'node:test';
import assert from 'node:assert/strict';
import { form, evaluateForm } from '../src2/forms.js';
import * as dual from '../src2/dual.js';
import { bernoulliDerivative } from '../src2/kernels/bernoulli.js';

test('indexed affinity includes low words and product rounding', () => {
  const affinity = form([2, 1, 0], [3, -1, -2]);
  // 3*0.1 rounds upward by one low word, whereas 2*0.1 is exact.
  const acc = new Float64Array(2);
  const low = Number.EPSILON / 1024;
  assert.equal(evaluateForm(affinity, [0.1, 0.1, 0.1], [0, 0, low], acc), 3 * low);
});

test('dual lanes compose in-place in two independent local inputs', () => {
  const x = new Float64Array(3), y = new Float64Array(3);
  dual.seed(x, 1e-20, 0);
  dual.seed(y, 2, 1);
  dual.expm1(x, x);
  assert.equal(x[0], 1e-20);
  dual.log(y, y);
  dual.multiply(x, x, y);
  dual.exp(y, y);
  dual.add(y, y, x);
  assert.deepEqual([...x], [Math.LN2 * 1e-20, Math.LN2, 0.5e-20]);
  assert.deepEqual([...y], [2, Math.LN2, 1]);
});

test('dual Bernoulli and its slope at zero, across the switch, and in the tails', () => {
  const x = new Float64Array(2), y = new Float64Array(2);
  for (const t of [0, 0.01, -0.24, 0.25, -1, 2, -20, 501, 800]) {
    dual.seed(x, t, 0);
    dual.bernoulli(y, x);
    assert.equal(y[1], bernoulliDerivative(t));
    dual.bernoulliDerivative(y, x);
    const h = 1e-5, fd = (bernoulliDerivative(t + h) - bernoulliDerivative(t - h)) / (2 * h);
    assert.ok(Math.abs(y[1] - fd) < 1e-10);
    if (t === 0) assert.equal(y[1], 1 / 6);
  }
});
