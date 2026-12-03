import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { isomers, resistor, diode, salt, chargedWell } from './slice-fixtures.js';
import { bistable, linearChemistry, nearBistableFold, openBase } from './stability-fixtures.js';
import { brusselator, brusselatorWindow } from './branch-fixtures.js';

// Leave the result assertions active when running these tests against the
// predecessor, which had stability but no contour implementation.
const { stability } = await import('../src2/stability.js');
const { appendPhase, assessContour, phaseStep } = await import('../src2/stability-contour.js').catch(error => {
  if (error.code !== 'ERR_MODULE_NOT_FOUND' || !error.url?.endsWith('/src2/stability-contour.js')) throw error;
  return {};
});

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
  for (const V of [hopf, hopf + 1e-15]) {
    const axial = analyze(def, { records, V });
    assert.equal(axial.diagnostics?.contour?.unstable, null);
    assert.equal(axial.verdict, 'undecided');
    assert.match(axial.reason, /imaginary axis/);
  }
});

test('the contour sees both crossings of an unstable window', () => {
  const { def, records, hopfs } = brusselatorWindow();
  counted(analyze(def, { records, V: hopfs[0].V - 0.01 }), 0);
  counted(analyze(def, { records, V: (hopfs[0].V + hopfs[1].V) / 2 }), 2);
  counted(analyze(def, { records, V: hopfs[1].V + 0.01 }), 0);
});

test('the contour agrees with detailed balance for equilibrium devices', () => {
  for (const def of [isomers({ V: 0, kf: 7 }), salt({ V: 0, grid: { minCells: 12 } })]) {
    const result = analyze(def);
    counted(result, 0);
    assert.equal(result.diagnostics.detailedBalance, true);
  }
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

test('the driven slice counts agree with the independent small-grid reference', () => {
  // The review's 60-digit dense solve uses the same grids but reconstructs
  // and differentiates the physical box scheme independently. These are
  // its total finite degrees and open-right-half-plane counts.
  const cases = [
    ...[0.01, 0.1, 0.5, 1, 1.5].map(V => [resistor({ V }), 5]),
    ...[0.1, 0.3, 0.5, -0.5, -1, -3].map(Va => [diode({ Va }), 22]),
    ...[0.1, 0.3, 0.6, 1].map(V => {
      const def = openBase();
      def.contacts.right.V = V;
      return [def, 34];
    }),
  ];
  for (const [def, degree] of cases) {
    def.grid = { minCells: 6, hmax: def.regions[0].length / 3 };
    const result = analyze(def);
    const contour = result.diagnostics?.contour;
    assert.equal(contour?.unstable ?? contour?.nominalUnstable, 0, contour?.reason ?? result.reason);
    if (contour.unstable === null) {
      // (the count withheld leaves the verdict to the other certificates: here the dissipation's)
      assert.match(contour.reason, /verified mode is within its reported error/);
      assert.equal(result.verdict, result.diagnostics.dissipation?.ok ? 'stable' : 'undecided', result.reason);
    } else {
      assert.equal(result.verdict, 'stable');
    }
    assert.equal(result.diagnostics.contour.degree, degree);
    if (degree === 34) assert.ok(result.diagnostics.islands.length);
  }
});

test('an exhausted contour budget leaves the verdict undecided', () => {
  // (a device the dissipation certificate can't decide either: the charged well, its form one
  // direction short of definite; the resistor it decides, the exhausted count withheld beside it)
  const result = analyze(chargedWell(12), { contourBudget: 1 });
  assert.equal(result.diagnostics?.contour?.unstable, null);
  assert.equal(result.diagnostics.dissipation.ok, false);
  assert.equal(result.verdict, 'undecided');
  assert.match(result.reason, /contour budget of 1 attempts ended at .* s⁻¹/);
  const decided = analyze(resistor({ V: 0.01 }), { contourBudget: 1 });
  assert.equal(decided.diagnostics?.contour?.unstable, null);
  assert.match(decided.diagnostics.contour.reason, /contour budget of 1 attempts ended at .* s⁻¹/);
  assert.equal(decided.verdict, 'stable');
  assert.ok(decided.diagnostics.dissipation.ok);
});

test('a refused contour preserves independently decided decay and growth', () => {
  const decay = analyze(isomers({ V: 0 }), { contourBudget: 1 });
  const { def, records, hopf } = brusselator();
  const growth = analyze(def, { records, V: hopf + 0.2, contourBudget: 1 });
  for (const [result, verdict] of [[decay, 'stable'], [growth, 'unstable']]) {
    assert.equal(result.diagnostics.contour.unstable, null);
    assert.equal(result.verdict, verdict);
  }
  assert.equal(decay.diagnostics.detailedBalance, true);
});

test('a contour verdict succeeds even if the requested mode list is unresolved', () => {
  const result = analyze(resistor({ V: 1.5 }));
  counted(result, 0);
  assert.equal(result.ok, true);
  assert.equal(result.window.modesResolved, false);
  assert.match(result.window.modeReason, /cluster/);
  assert.match(result.reason, /verdict is stable.*Mode search:.*cluster/);
});

test('the nominal count can be withheld when a verified mode overlaps the axis', () => {
  const contour = { unstable: 0 };
  assert.equal(assessContour('undecided', contour, { growing: 0, axisUncertain: true }), 'undecided');
  assert.equal(contour.nominalUnstable, 0);
  assert.equal(contour.unstable, null);
  assert.match(contour.reason, /verified mode is within its reported error/);
  // the pair resolved off the axis, the count decides it
  const { def, records } = linearChemistry([[-1e-3, -1e6], [1e6, -1e-3]]);
  const result = analyze(def, { records });
  assert.ok(result.modes.every((m) => m.lambda.re < -10 * m.error), JSON.stringify(result.modes.map((m) => [m.lambda, m.error])));
  counted(result, 0);
  assert.equal(result.verdict, 'stable');
});

test('near a fold the contour withholds its nominal count for a verified mode whose bar overlaps zero', () => {
  const { def, records, exact } = nearBistableFold(1e-8, 1);
  const r = analyze(def, { records, modes: 2 });
  const [mode] = r.modes;
  assert.ok(mode, r.reason);
  assert.ok(Math.hypot(mode.lambda.re - exact, mode.lambda.im) <= mode.error);
  assert.ok(Math.abs(mode.lambda.re) <= mode.error);
  assert.equal(r.diagnostics.contour.nominalUnstable, 0);
  assert.equal(r.diagnostics.contour.unstable, null);
  assert.equal(r.verdict, 'undecided');
  assert.match(r.diagnostics.contour.reason, /verified mode is within its reported error/);
});

test('a count in contradiction to a verified mode or complete decay is refused', () => {
  assert.ok(assessContour);
  for (const [prior, unstable, evidence] of [
    ['unstable', 0, { growing: 1 }], ['stable', 1, { growing: 0, completeDecay: true }],
  ]) {
    const contour = { unstable };
    assert.equal(assessContour(prior, contour, evidence), null);
    assert.equal(contour.unstable, null);
    assert.match(contour.reason, /disagrees/);
  }
});

test('phase joins telescope endpoint errors across pivot permutations', () => {
  const phase = { angle: 0, uncertainty: 0, absoluteAngle: 0, endpoint: 0 };
  const wrap = v => v - Math.PI * Math.round(v / Math.PI);
  for (let j = 0; j < 32; j++) {
    // Exact change 1/4 rad. Beginning and ending approximations have
    // opposite errors, and adjacent segments may reverse row parity.
    const first = j / 4 + 0.1 + (j % 2) * Math.PI;
    const last = (j + 1) / 4 - 0.1 + (j % 2) * Math.PI;
    appendPhase(phase, { angle: last - first, beginPhase: wrap(first), endPhase: wrap(last), roundoff: 0 });
  }
  assert.ok(Math.abs(phase.angle + 0.1 - 8) < 1e-12);
});
