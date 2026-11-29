import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { isomers, resistor, diode } from './slice-fixtures.js';
import { bistable } from './stability-fixtures.js';
import { brusselator, brusselatorWindow } from './branch-fixtures.js';

// Leave the result assertions active when running these tests against the
// predecessor, which had stability but no contour implementation.
const { stability } = await import('../src2/stability.js');
const phaseStep = (await import('../src2/stability-contour.js').catch(error => {
  if (error.code !== 'ERR_MODULE_NOT_FOUND' || !error.url?.endsWith('/src2/stability-contour.js')) throw error;
  return {};
})).phaseStep;

function analyze(def, { records, V, ...options } = {}) {
  const model = compile(def, { records });
  const ctrl = V === undefined ? {} : { V: { left: 0, right: V } };
  const steady = solve(model, null, ctrl);
  assert.ok(steady.ok, steady.reason);
  return stability(model, steady.state, { contour: true, ...options });
}

function counted(result, count) {
  assert.equal(result.diagnostics?.contour?.unstable, count, result.diagnostics?.contour?.reason ?? result.reason);
  assert.equal(result.verdict, count ? 'unstable' : 'stable');
}

test('a single certified segment can carry several determinant turns', () => {
  // Each of 40 identical factors rotates by atan(1/2). A principal
  // argument of the product erases three turns although all pivots are benign.
  const entries = Array.from({ length: 40 }, (_, i) => [[i, 1, 1, 0, 0]]);
  assert.ok(phaseStep);
  const result = phaseStep(entries, 0, 0.5, { mid: 0.25, rad: 0.25 });
  assert.ok(result);
  assert.ok(Math.abs(result.angle - 40 * Math.atan(0.5)) <= result.uncertainty);
});

test('the contour counts the bistable middle root after amount deflation', () => {
  const { def, records } = bistable(10, 0.5);
  // The uniform rate is 2.5 s⁻¹. The next spatial rate subtracts the
  // Neumann ladder's first nonzero rung, which is more than 9000 s⁻¹.
  const result = analyze(def, { records });
  counted(result, 1);
  assert.equal(result.diagnostics.deflation.length, 1);
  assert.equal(result.diagnostics.contour.degree, 21);
});

test('the contour counts the Brusselator pair on either side of a Hopf', () => {
  const { def, records, hopf } = brusselator();
  counted(analyze(def, { records, V: hopf - 0.2 }), 0);
  counted(analyze(def, { records, V: hopf + 0.2 }), 2);
  const axial = analyze(def, { records, V: hopf });
  assert.equal(axial.diagnostics?.contour?.unstable, null);
  assert.equal(axial.verdict, 'undecided');
  assert.match(axial.reason, /imaginary axis/);
});

test('the contour sees both crossings of an unstable window', () => {
  const { def, records, hopfs } = brusselatorWindow();
  counted(analyze(def, { records, V: hopfs[0].V - 0.01 }), 0);
  counted(analyze(def, { records, V: (hopfs[0].V + hopfs[1].V) / 2 }), 2);
  counted(analyze(def, { records, V: hopfs[1].V + 0.01 }), 0);
});

test('the contour agrees with detailed balance for an equilibrium device', () => {
  const result = analyze(isomers({ V: 0, kf: 7 }));
  counted(result, 0);
  assert.equal(result.diagnostics.detailedBalance, true);
});

test('the contour certifies a driven resistor and a junction with multiplier ties', () => {
  for (const [def, degree] of [[resistor({ V: 0.01 }), 53], [diode({ Va: 0.3 }), 214]]) {
    const result = analyze(def);
    counted(result, 0);
    assert.equal(result.diagnostics.contour.degree, degree);
    assert.equal(result.diagnostics.detailedBalance, false);
    assert.equal(result.window.rightmost, false);
  }
});

test('an exhausted contour budget leaves the verdict undecided', () => {
  const result = analyze(resistor({ V: 0.01 }), { contourBudget: 1 });
  assert.equal(result.diagnostics?.contour?.unstable, null);
  assert.equal(result.verdict, 'undecided');
  assert.match(result.reason, /contour budget/);
});
