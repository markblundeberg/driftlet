import test from 'node:test';
import assert from 'node:assert/strict';
import { evaluate, workspace } from '../src2/assemble.js';
import { compile } from '../src2/compile.js';
import { addTerm } from '../src2/kernels/sum.js';
import { compileOperator } from '../src2/operator.js';
import { stability } from '../src2/stability.js';
import { solve } from '../src2/steady.js';
import { diode, isomers, salt } from './slice-fixtures.js';
import { linearChemistry, openBase } from './stability-fixtures.js';

const split = n => ({ re: new Float64Array(n), im: new Float64Array(n) });

function project(y, amount) {
  const re = new Float64Array(2), im = new Float64Array(2);
  for (let i = 0; i < y.re.length; i++) {
    addTerm(re, amount.re[i], y.re[i], y.lo.re[i]);
    addTerm(re, -amount.im[i], y.im[i], y.lo.im[i]);
    addTerm(im, amount.im[i], y.re[i], y.lo.re[i]);
    addTerm(im, amount.re[i], y.im[i], y.lo.im[i]);
  }
  return [re[0] + re[1], im[0] + im[1]];
}

// Independently bound each column's roundoff on the original, unbordered
// pencil, including terms that cancel when the left vector is applied.
function columnSums(stencils, coefficients, n) {
  const out = new Float64Array(n);
  stencils.forEach(({ scatter, form }, j) => {
    let weight = 0;
    for (const w of scatter.weights) weight += Math.abs(w);
    form.slots.forEach((i, k) => { out[i] += Math.abs(coefficients[j] * form.weights[k]) * weight; });
  });
  return out;
}

function verify(def, records, options = {}, island = false) {
  const model = compile(def, { records });
  const s = solve(model, null);
  assert.ok(s.ok, s.reason);
  const result = stability(model, s.state, { modes: 2, ...options });
  assert.ok(result.ok, result.reason);
  if (island) assert.ok(result.diagnostics.islands.length > 0, 'exercise the island row lift');
  const { n, sizes, stencils: { J, M } } = model.layout;
  const ws = evaluate(model, s.state.u, s.state.uLo, s.state.driveSample, workspace(model));
  const pencil = compileOperator({ sizes, J, M });
  const storage = pencil.storage().bind({ M: ws.coefM });
  const amount = result.modes.map(({ profile }) => storage.apply(profile.slots, split(n), profile.lo));
  assert.equal(result.modes.length, 2);
  const jj = columnSums(J, ws.coefJ, n), mm = columnSums(M, ws.coefM, n);
  for (const [i, { left: y, lambda, error, residual }] of result.modes.entries()) {
    assert.ok(y, 'physical left mode');
    assert.equal(y.re.length, n);
    assert.equal(y.constrained, false);
    const op = pencil.bind({ J: ws.coefJ, M: ws.coefM, b: [lambda.re, lambda.im] });
    const defect = op.applyT(y, split(n), y.lo);
    const my = storage.applyT(y, split(n), y.lo);
    const norm = y.re.reduce((max, re, k) => Math.max(max, Math.hypot(re, y.im[k])), 0);
    const rate = Math.hypot(lambda.re, lambda.im);
    for (let k = 0; k < n; k++) {
      const got = Math.hypot(defect.re[k], defect.im[k]);
      // The reported left residual is a relative resolvent residual. Convert
      // it back to pencil units with the column scale. Include rate uncertainty
      // separately and allow for rounding in forming the transpose product.
      const bar = 10 * error * Math.hypot(my.re[k], my.im[k]) +
        (4 * residual.left + 64 * Number.EPSILON) * norm * (jj[k] + 2 * rate * mm[k]);
      assert.ok(got <= bar, `transpose defect at ${model.layout.keys[k]}: ${got} exceeds ${bar}`);
    }
    const [real, imag] = project(y, amount[i]);
    assert.ok(Math.hypot(real - 1, imag) < 1e-10, `own mode gives ${real} + ${imag}i`);
    const cross = Math.hypot(...project(y, amount[1 - i]));
    assert.ok(cross < 1e-7, `different mode gives ${cross}`);
  }
}

test('physical adjoints restore the isomer conservation law', () => verify(isomers({ V: 0 })));
test('physical adjoints restore both blocking salt inventories', () => verify(salt({ V: 0 })));
test('physical adjoints distinguish the forward diode modes', () => verify(diode({ Va: 0.3 })));
test('physical adjoints restore the open-base island rows', () => verify(openBase(), undefined, {}, true));

test('complex physical adjoints use the transpose pairing', () => {
  const { def, records } = linearChemistry([[2, -17], [17, 2]]);
  verify(def, records, { shifts: [{ re: 1, im: 17 }, { re: 1, im: -17 }] });
});
