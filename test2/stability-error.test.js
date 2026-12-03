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

// The state the floor's first form under-read (the test-teeth audit's worst of 185): three overlapping
// sixth differences of a line whose signs split this uniform film's cells read its noise as 0.09 of
// the cubic's rounding error, the radius 1.70e-12 where the state sat 8.13e-12 from its root, and λ
// was 3.72 bars off (2.8e-10 s⁻¹ against 7.6e-11).
test('the expanded cubic fits within one bar at the state three noise samples under-read', (t) => {
  t.diagnostic(`error/bar ${checkFold(nearBistableFold(1.2115276586285884e-6, 1)).toPrecision(4)}`);
});

// The rounding error of the fixture's cubic as the law evaluates it, y·(¼ − y·y) − K in binary64
// against the same in integers, over doubles y near y0: its root mean square.
function cubicNoise(y0, K) {
  const big = (x, bits) => {
    const scaled = x * 2 ** bits;
    assert.ok(Number.isInteger(scaled), `${x} is a multiple of 2^-${bits}`);
    return BigInt(scaled);
  };
  const K57 = big(K, 57);
  let square = 0, seed = 0x2545f491;
  const N = 4096;
  for (let i = 0; i < N; i++) {
    seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5;
    const y = 1 + y0 + ((seed >>> 0) / 4294967296 - 0.5) * 2e-8 - 1, m = big(y, 52);
    // (·2^156: y = m·2⁻⁵², K = K57·2⁻⁵⁷; the last subtraction is exact, its result a multiple of 2⁻⁵⁷)
    const exact = m * ((1n << 102n) - m * m) - (K57 << 99n), computed = big(y * (0.25 - y * y) - K, 57) << 99n;
    square += (Number(computed - exact) / 2 ** 156) ** 2;
  }
  return Math.sqrt(square / N);
}

// Near the fold the state term is the noise floor, and the fixture gives its parts in closed form:
// λ = rate·(¼ − 3y²) moves by 6·rate·y·(1 + y) per unit of A's potential, the radius is three times
// the floor, and the floor is the conserved partner B's potential (its concentration 1), so the
// law's rounding as the floor read it is radius/3 × |¼ − 3y²|. Against the cubic's own rounding
// error σ, 3.6e-18, over 2143 such states (the fold-bar helper's report, 3 Dec 2026) that read
// σ̂/σ 0.78 to 1.20 (10% to 90%), a χ on 16, and no λ outside one bar (the worst 0.88); three
// samples had read 0.06 to 2.4, and 131 of the 2143 were outside, the worst 5.9 bars.
test('near a fold the noise floor reads the cubic\'s own rounding error, and every rate is within one bar', (t) => {
  const read = [];
  let worst = 0;
  for (const side of [-1, 1]) {
    for (let k = 0; k < 24; k++) {
      const fixture = nearBistableFold(10 ** (-4 - k / 6), side);
      const model = compile(fixture.def, { records: fixture.records }), s = solve(model, null);
      assert.ok(s.ok, s.reason);
      const mode = leading(model, s.state), slot = model.layout.slotOf.get('eta@0:0');
      const y = Math.exp(s.state.u[slot] + s.state.uLo[slot] + Math.log(1000)) - 1;
      const where = `side ${side}, seed distance ${10 ** (-4 - k / 6)}`;
      const error = Math.hypot(mode.lambda.re - fixture.exact, mode.lambda.im);
      assert.ok(error <= mode.error, `${where}: λ ${mode.lambda.re}, exact ${fixture.exact}, error ${error}, bar ${mode.error}`);
      worst = Math.max(worst, error / mode.error);
      const radius = mode.uncertainty.state / (6 * fixture.rate * y * (1 + y));
      const ratio = radius / 3 * Math.abs(0.25 - 3 * y * y) / cubicNoise(y, fixture.constant);
      // (Newton's correction can be the radius instead, and then this over-reads: no upper bound a state)
      assert.ok(ratio > 0.4, `${where}: the floor read ${ratio} of the cubic's rounding error`);
      read.push(ratio);
    }
  }
  read.sort((a, b) => a - b);
  const median = (read[23] + read[24]) / 2;
  t.diagnostic(`floor/σ: least ${read[0].toPrecision(3)}, fifth ${read[4].toPrecision(3)}, median ${median.toPrecision(3)}, eighth from the top ${read[40].toPrecision(3)}, greatest ${read.at(-1).toPrecision(3)}; worst error/bar ${worst.toPrecision(3)}`);
  assert.ok(median > 0.85 && median < 1.2, `the floor's median reading, ${median} of the cubic's rounding error`);
  // and its spread sixteen samples' (a χ on 16 is 0.76 to 1.21, 10% to 90%; on 3, 0.44 to 1.44)
  assert.ok(read[4] > 0.65 && read[40] < 1.4, `the floor's readings: the fifth least ${read[4]}, the eighth greatest ${read[40]}`);
});

// Newton's linear regime at a fold (Decker and Kelley; Griewank): a state left further from its
// root than the roots are apart, where each correction halves the distance. Twice the correction is
// then the distance and no more (radius/distance 1.000 measured, where at a simple root it is 2),
// so λ's error is the bar less only the propagation's slack: here 0.800, 1/(1 + y), A's potential
// moving 1/(1 + y) of the radius B's does.
test('a state left in Newton\'s linear regime at a fold: twice the correction is the distance, and the bar holds', (t) => {
  for (const side of [-1, 1]) {
    const fixture = factoredBistable(2 ** -40, side);
    const model = compile(fixture.def, { records: fixture.records }), s = solve(model, null), L = model.layout;
    assert.ok(s.ok, s.reason);
    for (const delta of [1e-8, -1e-8, 1e-6, -1e-6]) {
      // every node's A moved by δ in concentration and its B back by as much: 1e4 gaps and more
      const u = Float64Array.from(s.state.u);
      for (let node = 0; L.slotOf.has(`eta@${node}:0`); node++) {
        for (const [species, sign] of [[0, 1], [1, -1]]) {
          const k = L.slotOf.get(`eta@${node}:${species}`);
          u[k] = Math.log((Math.exp(u[k] + Math.log(1000)) + sign * delta) / 1000);
        }
      }
      const mode = leading(model, { ...s.state, u, uLo: new Float64Array(u.length) });
      const error = Math.abs(mode.lambda.re - fixture.exact), ratio = error / mode.error;
      t.diagnostic(`side ${side}, δ ${delta}: error/bar ${ratio.toPrecision(4)}`);
      assert.ok(error > 1e3 * Math.abs(fixture.exact), `δ ${delta}: λ moved ${error}`);
      assert.ok(ratio <= 1 && ratio > 0.75, `side ${side}, δ ${delta}: λ ${mode.lambda.re}, exact ${fixture.exact}, bar ${mode.error}`);
    }
  }
});

test('the noise contrasts: orthogonal, blind to every polynomial below their degree, and sums of the differences', async () => {
  // (imported here, so the tests above run against a tree without it)
  const { contrasts } = await import('../src2/stability-error.js');
  const N = 22, from = 6, list = contrasts(N, from);
  assert.equal(list.length, N - from);
  const dot = (a, b) => a.reduce((s, x, i) => s + BigInt(x) * BigInt(b[i]), 0n);
  const stencil = [1, -6, 15, -20, 15, -6, 1];
  for (const [i, c] of list.entries()) {
    for (let degree = 0; degree < from; degree++) assert.equal(dot(c.weights, c.weights.map((_, q) => q ** degree)), 0n, `contrast ${i}, degree ${degree}`);
    for (let j = 0; j < i; j++) assert.equal(dot(c.weights, list[j].weights), 0n, `contrasts ${i} and ${j}`);
    assert.ok(Math.abs(c.scale * c.scale * Number(dot(c.weights, c.weights)) - 1) < 1e-15);
    const back = new Array(N).fill(0);
    c.differences.forEach((w, j) => stencil.forEach((x, k) => { back[j + k] += w * x; }));
    assert.deepEqual(back, c.weights, `contrast ${i} from its sixth differences`);
  }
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
