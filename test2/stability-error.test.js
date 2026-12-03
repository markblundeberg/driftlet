// stability's error bar (src2/stability-error.js): the state term reads the state's distance from its
// root as measured (Newton's next correction and the residual's evaluation noise), not the distance
// steady.js promises (errorBound, 2·stepTol). Measured over test2's and stress2's stability calls
// (the stability-bar helper's report, 3 Dec 2026), the states sat a median 2e7 times closer than the
// promise, and the bar was that much wider than λ's resolution.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { stability } from '../src2/stability.js';
import * as fx from './slice-fixtures.js';
import { factoredBistable, linearChemistry, nearBistableFold, openBase } from './stability-fixtures.js';

const solved = (def) => {
  const model = compile(def), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  return { model, state: s.state };
};
const leading = (model, state) => {
  const r = stability(model, state, { modes: 1 });
  assert.ok(r.modes.length, r.reason);
  return r.modes[0];
};

test('the state term reads the state\'s measured distance, not its promise: the forward diode\'s λ to 2e-13 of itself', () => {
  const { model, state } = solved(fx.diode({ Va: 0.3 }));
  const mode = leading(model, state), lam = Math.abs(mode.lambda.re);
  // (with the promise as the radius, 2e-8 RT, the bar was 1194 s⁻¹ on 3.49e9, 3.4e-7 of λ, nearly all
  // state term; measured, 7.8e-4, its state term 2.7e-4)
  assert.ok(mode.error < 1e-12 * lam && mode.uncertainty.state < 1e-13 * lam, JSON.stringify(mode.uncertainty));
  // the same state promising ten or a hundred times less: the same bar
  for (const errorBound of [2e-9, 2e-10]) {
    const m = leading(model, { ...state, errorBound });
    assert.equal(m.error, mode.error, `errorBound ${errorBound}`);
  }
  // λ at the state re-converged to stepTol 1e-13 is λ within the bar
  const tight = newton(model, state, state.controls, { stepTol: 1e-13 });
  assert.ok(tight.ok, tight.reason);
  assert.ok(Math.abs(leading(model, tight.state).lambda.re - mode.lambda.re) <= mode.error);
  // a state that promises nothing keeps an unbounded state term (a correction measures distance only
  // after the fast finish errorBound certifies)
  const { errorBound, ...unbounded } = state;
  assert.equal(errorBound, 2e-8);
  assert.equal(leading(model, unbounded).uncertainty.state, Infinity);
});

// The converse: a state worse than it claims. stability's residual check accepts a state off its root
// along a slow mode by as much as its rows' floors allow there: the open base (a floating base, λ
// −0.038 s⁻¹ against rates to 1e12) takes 1e-6 RT along its leading mode, which moves λ by 3.7e-8.
// With the promise as the radius, a state claiming 2e-9 RT got a bar of 1.07e-8 and λ was outside
// it 3.5 times over; measured, the radius is the correction's 1e-6 and the bar contains it.
test('a state off its root by more than it promises: the bar contains the λ it moved, whatever the promise', () => {
  const { model, state } = solved(openBase());
  const tight = newton(model, state, state.controls, { stepTol: 1e-13 });
  assert.ok(tight.ok, tight.reason);
  const root = leading(model, tight.state), x = root.profile.slots.re;
  for (const delta of [1e-8, 1e-6]) {
    for (const errorBound of [2e-8, 2e-9]) {
      const off = { ...tight.state, u: Float64Array.from(tight.state.u, (v, k) => v + delta * x[k]), errorBound };
      const m = leading(model, off), moved = Math.abs(m.lambda.re - root.lambda.re);
      assert.ok(moved > 1e-3 * delta * Math.abs(root.lambda.re), `δ ${delta}: λ moved ${moved}`);
      assert.ok(moved <= m.error, `δ ${delta}, errorBound ${errorBound}: λ moved ${moved.toExponential(2)}, bar ${m.error.toExponential(2)}`);
    }
  }
});

function checkFold(fixture) {
  const { def, records, exact, y, rootRadius } = fixture;
  const model = compile(def, { records }), s = solve(model, null);
  assert.ok(s.ok, s.reason);
  // The single uniform kinetic mode stays near zero. The total amount is deflated and the
  // next spatial mode decays thousands of times per second.
  const mode = leading(model, s.state);
  const slot = model.layout.slotOf.get('eta@0:0');
  const actualY = Math.exp(s.state.u[slot] + s.state.uLo[slot] + Math.log(1000)) - 1;
  assert.ok(Math.abs(actualY - y) < rootRadius, `state ${actualY} vs root ${y}`);
  const error = Math.hypot(mode.lambda.re - exact, mode.lambda.im);
  const detail = `λ ${mode.lambda.re}, exact ${exact}, error ${error}, bar ${mode.error}`;
  assert.ok(Number.isFinite(mode.error) && error <= mode.error, detail);
  return error / mode.error;
}

test('the state bar encloses exact cubic rates on both sides of a near fold', (t) => {
  for (const side of [-1, 1]) {
    for (const d of [1e-4, 1e-6, 1e-7, 1e-8]) {
      const ratio = checkFold(nearBistableFold(d, side));
      t.diagnostic(`side ${side}, seed distance ${d}: error/bar ${ratio.toPrecision(4)}`);
    }
  }
  // The factored law keeps distinct real roots even below the expanded cubic's resolution.
  for (const side of [-1, 1]) {
    for (const bits of [24, 30, 36, 40]) {
      const gap = 2 ** -bits, ratio = checkFold(factoredBistable(gap, side));
      t.diagnostic(`side ${side}, root gap ${gap}: error/bar ${ratio.toPrecision(4)}`);
    }
  }
});

test('the expanded cubic also fits within one bar at the known near-fold underestimate', {
  todo: 'the measured radius can underestimate the distance to this root',
}, () => {
  checkFold(nearBistableFold(1.2115276586285884e-6, 1));
});

test('the uniform rates of coupled linear kinetics agree with the closed form within narrow bars', (t) => {
  // Both species diffuse with the same D in a sealed film. The uniform block is exactly A,
  // and nonuniform blocks subtract positive diffusion rates from its two eigenvalues.
  for (const [matrix, exact] of [
    [[[-7, 3], [2, -11]], -9 + Math.sqrt(10)],
    [[[-11, 12], [2, -9]], -5],
  ]) {
    const { def, records } = linearChemistry(matrix, { diffusivity: 1e-12 });
    const model = compile(def, { records }), s = solve(model, null);
    assert.ok(s.ok, s.reason);
    const r = stability(model, s.state, { modes: 1 });
    assert.ok(r.window.modesResolved, r.reason);
    const [mode] = r.modes;
    const error = Math.hypot(mode.lambda.re - exact, mode.lambda.im);
    const detail = `λ ${mode.lambda.re}, exact ${exact}, error ${error}, bar ${mode.error}`;
    assert.ok(mode.error < 1e-12 * Math.abs(exact), detail);
    assert.ok(error <= mode.error, detail);
    t.diagnostic(detail);
  }
});
