import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compileOperator } from '../src2/operator.js';
import { form } from '../src2/forms.js';
import { solveFlat } from '../src2/kernels/dense.js';

const unit = k => form([k], [1]);
const term = (scatter, input) => ({ scatter, form: input });
const entry = (r, c) => term(unit(r), unit(c));
const floats = a => Float64Array.from(a);
const zeros = n => new Float64Array(n);
const pair = n => ({ re: zeros(n), im: zeros(n) });
function near(actual, expected, tol = 1e-12) {
  assert.equal(actual.length, expected.length);
  for (let i = 0; i < actual.length; i++) {
    assert.ok(Math.abs(actual[i] - expected[i]) <= tol * Math.max(1, Math.abs(expected[i])),
      `slot ${i}: ${actual[i]} versus ${expected[i]}`);
  }
}

// Read blocks independently of assembly, including the two border orientations.
function dense({ A, B, C, D, n, h }, imaginary = false) {
  const N = n + h, result = zeros(N * N);
  const part = imaginary ? 'im' : 're';
  const lower = imaginary ? A.Ai : (A.Ar ?? A.A);
  const diag = imaginary ? A.Bi : (A.Br ?? A.B);
  const upper = imaginary ? A.Ci : (A.Cr ?? A.C);
  for (let i = 0; i < A.n; i++) {
    for (let j = Math.max(i - 1, 0); j <= Math.min(i + 1, A.n - 1); j++) {
      const values = j === i ? diag : j < i ? lower : upper;
      const off = (j === i ? A.offB : j < i ? A.offA : A.offC)[i];
      for (let r = 0; r < A.sizes[i]; r++) for (let c = 0; c < A.sizes[j]; c++) {
        result[(A.offX[i] + r) * N + A.offX[j] + c] = values[off + r * A.sizes[j] + c];
      }
    }
  }
  for (let r = 0; r < h; r++) {
    for (let c = 0; c < n; c++) {
      result[(n + r) * N + c] = C[part][r * n + c];
      result[c * N + n + r] = B[part][r * n + c];
    }
    for (let c = 0; c < h; c++) result[(n + r) * N + n + c] = D[part][r * h + c];
  }
  return result;
}

function product(A, v) {
  return v.map((_, r) => v.reduce((s, x, c) => s + A[r * v.length + c] * x, 0));
}

function random(seed) {
  return () => {
    seed = (1664525 * seed + 1013904223) >>> 0;
    return seed / 4294967296 - 0.5;
  };
}

// Random amplitudes and states, nonlinear local and terminal channels. The
// residual oracle works directly on coordinates, without a form or row plan.
function fixture(seed) {
  const rand = random(seed), N = 6;
  const state = Float64Array.from({ length: N }, rand);
  const weights = Float64Array.from({ length: N }, () => 3 + rand());
  const rates = Float64Array.from({ length: 5 }, () => 0.5 + rand());
  const ends = [[0, 2], [1, 2], [2, 3], [3, 5], [4, 5]];
  const J = [], slopes = [], M = [], storage = [];
  for (let i = 0; i < N; i++) {
    J.push(entry(i, i));
    slopes.push(weights[i]);
    M.push(entry(i, i));
    storage.push(1 + state[i]);
  }
  for (let i = 0; i < ends.length; i++) {
    const [l, r] = ends[i];
    J.push(term(form([r, l], [1, -0.7]), form([r, l], [1, -1])));
    slopes.push(rates[i] * Math.exp(state[r] - state[l]));
  }
  M.push(entry(5, 1));
  storage.push(-0.4);

  function residual(x, a, b) {
    const f = x.map((v, i) => a * weights[i] * v + b * v * (1 + v / 2));
    f[5] -= b * 0.4 * x[1];
    for (let i = 0; i < ends.length; i++) {
      const [l, r] = ends[i], rate = a * rates[i] * Math.expm1(x[r] - x[l]);
      f[l] -= 0.7 * rate;
      f[r] += rate;
    }
    return f;
  }
  function difference(a, b) {
    const matrix = zeros(N * N), h = 1e-5;
    for (let c = 0; c < N; c++) {
      const hi = state.slice(), lo = state.slice();
      hi[c] += h;
      lo[c] -= h;
      const plus = residual(hi, a, b), minus = residual(lo, a, b);
      for (let r = 0; r < N; r++) matrix[r * N + c] = (plus[r] - minus[r]) / (2 * h);
    }
    return matrix;
  }
  return { plan: compileOperator({ sizes: [2, 1, 1, 0], border: 2, J, M }), J: slopes, M: storage, difference };
}

test('dense equivalence to independent residual finite differences', () => {
  for (let seed = 1; seed <= 32; seed++) {
    const { plan, J, M, difference } = fixture(seed);
    const a = -0.8, b = 1.3;
    const op = plan.bind({ J, M, a, b }), oracle = difference(a, b);
    const v = floats([1, -2, 7, 5, -4, 8]);
    near(dense(op.expand()), oracle, 2e-10);
    near(op.apply(v, zeros(6)), product(oracle, v), 4e-10);
    const report = op.solve(product(oracle, v), zeros(6));
    near(report.x, v, 4e-10);
    // a well-conditioned fixture needs no refinement: a broken factor would hide behind it
    assert.equal(report.steps, 0, `seed ${seed}`);
    assert.equal(report.ok, true);
  }
});

function inner(w, v) {
  let re = 0, im = 0;
  for (let k = 0; k < w.re.length; k++) {
    re += w.re[k] * v.re[k] + w.im[k] * v.im[k];
    im += w.re[k] * v.im[k] - w.im[k] * v.re[k];
  }
  return [re, im];
}

test('adjoint identity for real and complex weights over all rows', () => {
  const { plan, J, M } = fixture(72), rand = random(253);
  const draw = () => Float64Array.from({ length: 6 }, rand);
  for (const b of [0.5, [0.1, 1.7]]) {
    const op = plan.bind({ J, M, a: typeof b === 'number' ? 1 : [-0.8, 0.6], b });
    const v = { re: draw(), im: draw() }, w = { re: draw(), im: draw() };
    const hw = op.applyH(w, pair(6));
    near(inner(hw, v), inner(w, op.apply(v, pair(6))), 3e-15);
    const solvedH = op.solveH(hw, pair(6)), recovered = solvedH.x;
    near(recovered.re, w.re);
    near(recovered.im, w.im);
    const solvedT = op.solveT(op.applyT(v, pair(6)), pair(6)), transposed = solvedT.x;
    near(transposed.re, v.re);
    near(transposed.im, v.im);
    assert.deepEqual([solvedH.steps, solvedT.steps], [0, 0]);
    assert.equal(op.solve(op.apply(v, pair(6)), pair(6)).steps, 0);
    assert.equal(op.diagnostics.factorizations, 1);
  }
});

test('cancellation in a stiff chain: difference action and refinement recover the physical levels', () => {
  const n = 9, g = 1e12 + 0.1, leak = 0.0333;
  const J = [], slopes = [];
  for (let i = 0; i < n; i++) {
    J.push(entry(i, i));
    slopes.push(leak);
    if (i === 0) continue;
    const drop = form([i, i - 1], [1, -1]);
    J.push(term(drop, drop));
    slopes.push(g);
  }
  const op = compileOperator({ sizes: Array(n).fill(1), J }).bind({ J: slopes });
  const unitStep = Number.EPSILON * 128;
  const x = Float64Array.from({ length: n }, (_, k) => 40 + k * k * unitStep);
  // Exact integer second differences of k²; each edge drop is representable.
  const rhs = x.map((v, k) => leak * v + g * unitStep * (k === 0 ? -1 : k === n - 1 ? 2 * k - 1 : -2));
  near(op.apply(x, zeros(n)), rhs, 4e-16);
  const expanded = product(dense(op.expand()), x);
  assert.ok(expanded.some((v, k) => Math.abs(v - rhs[k]) > 1e-3));
  // the factor alone is 0.144 off in the level, which the rows cannot see but the forward estimate does
  const raw = op.solve(rhs, zeros(n), { maxSteps: 0 });
  assert.equal(raw.ok, false);
  assert.ok(raw.forward > 1e-3);
  near(op.solve(rhs, zeros(n), { xtol: 1e-15 }).x, x, 2e-15);
  assert.ok(op.diagnostics.refinementSteps > 0);
  // Move the chain entirely into D. An interior-only refinement check
  // would now accept the uncorrected answer with a reported zero residual.
  const bordered = compileOperator({ sizes: [0], border: n, J }).bind({ J: slopes });
  assert.equal(bordered.solve(rhs, zeros(n), { maxSteps: 0 }).ok, false);
  near(bordered.solve(rhs, zeros(n), { xtol: 1e-15 }).x, x, 2e-15);
});

test('fold x²-p at the origin exchanges x and solves the tangent system', () => {
  const plan = compileOperator({ sizes: [1], border: 1, J: [entry(0, 0), entry(0, 1)], fixed: [entry(1, 0)] });
  const op = plan.bind({ J: [0, -1] });
  assert.throws(() => op.factor({ maxExchanges: 0 }), /interior factorization/);
  near(op.factor().solve(floats([-3, 7]), zeros(2)).x, [7, 3], 0);
  near(op.solveH(floats([7, -3]), zeros(2)).x, [3, 7], 0);
  assert.deepEqual(op.diagnostics.exchanges, [0]);
  assert.equal(op.diagnostics.borderWidth, 2);
});

test('law replacement moves the constraint and its RHS, preserves the physical border', () => {
  const plan = compileOperator({
    sizes: [1, 1, 1], border: 1,
    J: [entry(0, 0), term(form([0, 1], [2, -3]), unit(1)), entry(1, 3),
      entry(2, 2), entry(2, 3), entry(3, 0), entry(3, 3)],
    M: [entry(1, 1)],
    laws: [{ row: 1, forms: [form([0, 1], [1, 2]), unit(2), unit(3)] }],
  });
  const op = plan.bind({ b: 20, laws: [1, 3, -1] });
  const rhs = floats([3, 7, -1, 4]);
  const expected = solveFlat(floats([1, 2, 0, 0, 1, 2, 3, -1, 0, 0, 1, 1, 1, 0, 0, 1]), rhs, zeros(4), 4);
  const forcing = plan.packRhs([3, 12345, -1, 4], [7], zeros(5));
  near(forcing, [3, 0, -1, 4, 7], 0);
  const report = op.solve(forcing, zeros(5)), actual = report.x;
  near(actual, [...expected, expected[1]]);
  assert.equal(report.steps, 0);
});

test('complex weights J+iωM match an independent real embedding of the dense complex solve', () => {
  const { plan, J, M, difference } = fixture(91), n = plan.size;
  const ar = difference(1, 0), ai = difference(0, 3);
  const op = plan.bind({ J, M, b: [0, 3] }), blocks = op.expand();
  near(dense(blocks), ar, 2e-10);
  near(dense(blocks, true), ai, 2e-10);
  const N = 2 * n, A = zeros(N * N);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const k = i * n + j;
    A[i * N + j] = A[(i + n) * N + j + n] = ar[k];
    A[i * N + n + j] = -ai[k];
    A[(i + n) * N + j] = ai[k];
  }
  const rhs = Float64Array.from({ length: N }, random(35));
  const expected = solveFlat(A, rhs, zeros(N), N);
  const report = op.solve({ re: rhs.subarray(0, n), im: rhs.subarray(n) }, pair(n)), out = report.x;
  near(out.re, expected.subarray(0, n), 1e-10);
  near(out.im, expected.subarray(n), 1e-10);
  assert.equal(report.steps, 0);
});

test('snapshots, output aliasing, singular failures and locality checks', () => {
  const { plan, J, M } = fixture(3);
  const op = plan.bind({ J, M }), v = floats([1, 2, 3, 4, 5, 6]), orig = v.slice();
  op.apply(v, v);
  J.fill(0);
  op.expand().A.B.fill(0);
  near(op.solve(v, v).x, orig);
  assert.throws(() => compileOperator({ sizes: [1, 0, 1], J: [entry(0, 1)] }), /nonlocal/);
  assert.throws(() => compileOperator({ sizes: [1], border: 1 }).bind().factor(), /singular Schur/);
});

test('operator action accepts sub-ulp differences in the optional low words', () => {
  const op = compileOperator({ sizes: [2], J: [term(unit(0), form([1, 0], [1, -1]))] }).bind({ J: [1e18] });
  near(op.apply(floats([40, 40]), zeros(2), floats([0, 1e-18])), [1, 0], 0);
});

test('log determinant includes pivot parity, row scales and the complex Schur complement', () => {
  // The indices 0, 1, 3 have determinant −50. The remaining diagonal
  // contributes 5 + 2i. The leading block exchanges its two rows.
  const terms = [[0, 1], [1, 0], [1, 1], [2, 2], [0, 3], [3, 0], [3, 3]];
  const op = compileOperator({ sizes: [2, 1], border: 1,
    J: terms.map(([r, c]) => entry(r, c)), M: [entry(2, 2)] })
    .bind({ J: [2, 3, 4, 5, 1, 2, 7], b: [0, 2] }).factor();
  const det = op.logDeterminant();
  near([det.logAbs, Math.cos(det.phase), Math.sin(det.phase)],
    [Math.log(Math.hypot(250, 100)), -5 / Math.sqrt(29), -2 / Math.sqrt(29)]);
});

test('complex exchange inside a ragged block preserves row and column ordering', () => {
  // The zero column within block 1 forces promotion of slot 2. The terminal
  // constrains that slot and is itself constrained by the displaced equation.
  const plan = compileOperator({
    sizes: [1, 2], border: 1,
    J: [entry(0, 0), entry(0, 1), entry(1, 0), entry(1, 1), entry(1, 3),
      entry(2, 3), entry(3, 2), entry(3, 0)],
    M: [entry(0, 0), entry(1, 3), entry(2, 3), entry(3, 2)],
  });
  const op = plan.bind({ J: [4, 1, 2, 5, 1, -1, 3, -4], b: [0, 0.75] });
  const v = { re: floats([1, 2, 4, 8]), im: floats([0.4, -1, 0, 1]) };
  const rhs = op.apply(v, pair(4)), solved = op.solve(rhs, pair(4)), recovered = solved.x;
  near(recovered.re, v.re);
  near(recovered.im, v.im);
  const solvedH = op.solveH(op.applyH(v, pair(4)), pair(4)), dual = solvedH.x;
  near(dual.re, v.re);
  near(dual.im, v.im);
  assert.deepEqual([solved.steps, solvedH.steps], [0, 0]);
  assert.deepEqual(op.diagnostics.exchanges, [2]);
  // det = −(18 + 3.75i)(−1 + 0.75i)(3 + 0.75i), even after the symmetric promotion.
  const det = op.logDeterminant();
  const re = 18 * 3.5625 + 3.75 * 1.5, im = 3.75 * 3.5625 - 18 * 1.5;
  near([det.logAbs, Math.cos(det.phase), Math.sin(det.phase)],
    [Math.log(Math.hypot(re, im)), re / Math.hypot(re, im), im / Math.hypot(re, im)]);
});

test('failed solve preserves its output and labels a nonfinite RHS', () => {
  const op = compileOperator({ sizes: [1], J: [entry(0, 0)] }).bind();
  const out = floats([17]);
  assert.throws(() => op.solve(floats([NaN]), out), /nonfinite/);
  near(out, [17], 0);
});

test('a small storage slope survives cancellation between steady and fixed contributions', () => {
  const diagonal = entry(0, 0);
  const op = compileOperator({ sizes: [1], J: [diagonal], M: [diagonal], fixed: [diagonal] })
    .bind({ J: [1e18], M: [3], fixed: [-1e18], b: 2 });
  near(op.apply(floats([1]), zeros(1)), [6], 0);
  near(op.applyH(floats([1]), zeros(1)), [6], 0);
});

// A first answer whose error is past its own size: |d|/|x| stays near 1 as the error falls, so the
// forward estimate can't halve while the correction itself does. A depleted carrier's rows (a column
// of K scaled by its density) gave a MOS's transposed solve a first answer 2^34 off a λ of 1, its
// corrections 1.7e10, 31, 2.4e-4, 0, and the solve said "stalled" after the first, publishing the
// garbage (stress2's MOS transients, 2.0/ramo-mos). Planted here (answered: refinement starts from out).
test('a first answer far past its solution refines to it: the correction halving is progress', () => {
  const J = [], slopes = [];
  for (let i = 0; i < 3; i++) {
    J.push(entry(i, i)); slopes.push(2 + i);
    if (i) { const drop = form([i, i - 1], [1, -1]); J.push(term(drop, drop)); slopes.push(0.5); }
  }
  const op = compileOperator({ sizes: [1, 1, 1], J }).bind({ J: slopes }).factor();
  const truth = floats([1, -2, 3]), rhs = op.applyT(truth, zeros(3));
  for (const G of [1e20, 1e30]) {
    const out = floats([truth[0] + G, truth[1] - G, truth[2] + 0.5 * G]), r = op.solveT(rhs, out, { answered: true });
    assert.ok(r.ok && r.reason === 'converged' && r.forward <= 1e-12, `${G}: ${r.reason}, forward ${r.forward}`);
    near(out, truth, 1e-15);
  }
});
