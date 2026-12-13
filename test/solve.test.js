// solve's contract (src/operator.js): a (hi, lo) iterate refined against the exact action, a
// forward estimate beside the componentwise backward error, the best iterate returned with a
// reason, singular factors refused, and the structure (laws, pencil weights, reverse sweep,
// exchanges) checked against routes written independently of the operator.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compileOperator } from '../src/operator.js';
import { form } from '../src/forms.js';
import { solveFlat } from '../src/kernels/dense.js';
import * as X from './exact.js';
import { readFileSync } from 'node:fs';

const unit = k => form([k], [1]);
const term = (scatter, input) => ({ scatter, form: input });
const entry = (r, c) => term(unit(r), unit(c));
const floats = a => Float64Array.from(a);
const zeros = n => new Float64Array(n);
const pair = n => ({ re: zeros(n), im: zeros(n) });
const maxAbs = a => a.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
function random(seed) {
  return () => {
    seed = (1664525 * seed + 1013904223) >>> 0;
    return seed / 4294967296 - 0.5;
  };
}

// A dense matrix from stencils, written without the operator: rows[r][c] += c·w_scatter·w_form.
function denseOf(N, stencils, coefficients, matrix = Array.from({ length: N }, () => zeros(N))) {
  stencils.forEach((s, t) => {
    for (let j = 0; j < s.scatter.slots.length; j++) {
      for (let k = 0; k < s.form.slots.length; k++) {
        matrix[s.scatter.slots[j]][s.form.slots[k]] += coefficients[t] * s.scatter.weights[j] * s.form.weights[k];
      }
    }
  });
  return matrix;
}
const flat = rows => Float64Array.from(rows.flatMap(r => Array.from(r)));
function denseSolve(rows, rhs) {
  const N = rhs.length;
  return solveFlat(flat(rows), Float64Array.from(rhs), zeros(N), N);
}

// A stiff chain: leak on every node, conductance g on every edge, as difference forms. Its exact
// matrix as rationals, from the same doubles.
function stiffChain(n, g, leak) {
  const J = [], slopes = [], A = X.zeros(n), G = X.fromDouble(g), L = X.fromDouble(leak);
  for (let i = 0; i < n; i++) {
    J.push(entry(i, i));
    slopes.push(leak);
    A[i][i] = X.add(A[i][i], L);
    if (i === 0) continue;
    const drop = form([i, i - 1], [1, -1]);
    J.push(term(drop, drop));
    slopes.push(g);
    A[i][i] = X.add(A[i][i], G);
    A[i - 1][i - 1] = X.add(A[i - 1][i - 1], G);
    A[i][i - 1] = X.sub(A[i][i - 1], G);
    A[i - 1][i] = X.sub(A[i - 1][i], G);
  }
  return { plan: compileOperator({ sizes: Array(n).fill(1), J }), slopes, A };
}
// max |(hi + lo) − exact|, computed exactly
function pairError(hi, lo, exact) {
  let worst = 0;
  for (let k = 0; k < hi.length; k++) {
    const v = X.add(X.fromDouble(hi[k]), X.fromDouble(lo ? lo[k] : 0));
    worst = Math.max(worst, Math.abs(X.toDouble(X.sub(v, exact[k]))));
  }
  return worst;
}

test('a stiff chain carrying a flux, with a generic solution: the forward stop finds the level', () => {
  // The review's item 1: the expanded matrix holds the leak beside 2e12 to 2e-4, so the factor's
  // own answer is 0.144 off for every flux, and a componentwise residual passes it from I = 1e11.
  const n = 9, g = 1e12 + 0.1, leak = 0.0333, { plan, slopes, A } = stiffChain(n, g, leak);
  for (const I of [0, 1, 1e6, 1e11, 1e13]) {
    const rhs = Float64Array.from({ length: n }, (_, i) => leak * 40 + (i === 0 ? -I : i === n - 1 ? I : 0));
    const exact = X.solve(A, Array.from(rhs, X.fromDouble));
    for (const xtol of [1e-12, 1e-15]) {
      const op = plan.bind({ J: slopes }), lo = zeros(n), report = op.solve(rhs, zeros(n), { xtol, lo });
      assert.equal(report.ok, true, `I ${I}, xtol ${xtol}: ${report.reason}`);
      const err = pairError(report.x, lo, exact);
      assert.ok(err <= xtol * 40, `I ${I}, xtol ${xtol}: error ${err}, forward ${report.forward}`);
      assert.ok(report.forward <= xtol && report.backward <= 1e-13);
      assert.ok(report.steps >= 1, 'the factor alone is 0.144 off');
      // the drops, which only the pair can hold: g·(x_i − x_{i−1}) is the flux through edge i
      for (let i = 1; i < n; i++) {
        const drop = X.sub(X.add(X.fromDouble(report.x[i]), X.fromDouble(lo[i])), X.add(X.fromDouble(report.x[i - 1]), X.fromDouble(lo[i - 1])));
        // (the rows certify each edge's flux g·drop to rtol of the row's terms, leak·40 + |flux|)
        const want = X.sub(exact[i], exact[i - 1]), w = Math.abs(X.toDouble(want));
        assert.ok(Math.abs(X.toDouble(X.sub(drop, want))) <= 1e-11 * w + 1e-12 * (leak * 40 + g * w) / g, `I ${I}: drop ${i}`);
      }
    }
  }
});

test('the same chain with xtol: Infinity checks the rows alone, and reports no forward estimate', () => {
  const n = 9, g = 1e12 + 0.1, leak = 0.0333, { plan, slopes } = stiffChain(n, g, leak);
  const rhs = Float64Array.from({ length: n }, (_, i) => leak * 40 + (i === 0 ? -1e11 : i === n - 1 ? 1e11 : 0));
  const report = plan.bind({ J: slopes }).solve(rhs, zeros(n), { xtol: Infinity });
  assert.equal(report.ok, true);
  assert.equal(report.steps, 0);
  assert.ok(Number.isNaN(report.forward));
  assert.ok(report.backward <= 1e-13);
});

test('correction: the factor\'s last correction at the returned iterate, its error component by component; NaN where none was measured', () => {
  // The stiff chain with a leak 1e-12 of its edges: the factor alone is off, refinement fixes it.
  // At every step budget the correction handed back is the iterate's error, exact − x, to the
  // factor's own contraction (its next iterate's error), component by component: a caller can
  // bound a functional of x by the same functional of |d| (src/impedance.js reads each current so).
  const n = 9, g = 1e12 + 0.1, leak = 0.0333, { plan, slopes, A } = stiffChain(n, g, leak);
  const rhs = Float64Array.from({ length: n }, (_, i) => leak * 40 + (i === 0 ? -1 : i === n - 1 ? 1 : 0));
  const exact = X.solve(A, Array.from(rhs, X.fromDouble));
  for (const maxSteps of [0, 1, 2]) {
    const op = plan.bind({ J: slopes }), d = zeros(n);
    const report = op.solve(rhs, zeros(n), { maxSteps, correction: d });
    const error = Array.from(report.x, (v, k) => X.toDouble(X.sub(exact[k], X.fromDouble(v))));
    const big = maxAbs(error);
    for (let k = 0; k < n; k++) assert.ok(Math.abs(d[k] - error[k]) <= 0.2 * big + 1e-300, `${maxSteps} steps, slot ${k}: correction ${d[k]} for an error ${error[k]}`);
    assert.ok(maxAbs(d) > 0 || big === 0);
  }
  // a complex right-hand side on a real operator: both parts
  const op = plan.bind({ J: slopes }), d = pair(n), x = pair(n);
  op.solve({ re: rhs, im: rhs.map((v) => -2 * v) }, x, { correction: d });
  assert.ok(d.im.every((v, k) => Math.abs(v + 2 * d.re[k]) <= 1e-12 * Math.abs(v)) && maxAbs(d.im) > 0, 'the imaginary part is the real part\'s, doubled and negated');
  // with xtol: Infinity and the rows passing, no correction was computed: NaN, not a stale vector
  const none = zeros(n).fill(7);
  const r = plan.bind({ J: slopes }).solve(rhs, zeros(n), { xtol: Infinity, rtol: 1e-10, correction: none });
  assert.equal(r.ok, true);
  assert.ok(none.every(Number.isNaN), 'NaN where nothing was measured');
});

test('generic drops of a few ulps at a level of 40 (no double vector satisfies the rows)', () => {
  // the suite's chain with drops k²·u/3: its correctly rounded solution fails the rows by 3e-3,
  // so only a (hi, lo) iterate meets rtol 1e-13
  const n = 9, g = 1e12 + 0.1, leak = 0.0333, u = Number.EPSILON * 128, { plan, slopes, A } = stiffChain(n, g, leak);
  const want = Array.from({ length: n }, (_, k) => X.add(X.fromDouble(40), X.div(X.fromDouble(k * k * u), X.fromDouble(3))));
  const rhs = Float64Array.from(A.map(row => X.toDouble(row.reduce((s, a, c) => X.add(s, X.mul(a, want[c])), X.fromDouble(0)))));
  const exact = X.solve(A, Array.from(rhs, X.fromDouble)), lo = zeros(n);
  const report = plan.bind({ J: slopes }).solve(rhs, zeros(n), { lo, xtol: 1e-15 });
  assert.equal(report.ok, true, report.reason);
  assert.ok(pairError(report.x, lo, exact) <= 4e-14);
  assert.ok(report.backward <= 1e-13, 'rows that the nearest doubles miss by 3e-3 of their terms');
});

test('rows whose terms cancel are solved, not only applied: 262·x and 256 + 6i', () => {
  const d = entry(0, 0), def = { sizes: [1], J: [d], M: [d], fixed: [d] };
  for (const [fixedC, rhs, want] of [[-1e18 + 256, 262, 1], [-1e18, 6, 1], [-1e18 + 256, 524, 2]]) {
    const op = compileOperator(def).bind({ J: [1e18], M: [3], fixed: [fixedC], b: 2 });
    assert.equal(op.expand().A.B[0], fixedC === -1e18 ? 6 : 262, 'expand keeps the low word');
    const report = op.solve(floats([rhs]), zeros(1));
    assert.equal(report.x[0], want);
    assert.equal(report.steps, 0);
  }
  // the imaginary part cancels the same way: 1e18 − (1e18 − 256) + 3·2i
  const op = compileOperator(def).bind({ J: [1e18], M: [3], fixed: [-1e18 + 256], b: [0, 2] });
  const report = op.solve({ re: floats([256]), im: floats([6]) }, pair(1));
  assert.deepEqual([report.x.re[0], report.x.im[0], report.steps], [1, 0, 0]);
  // imaginary weights on both sides of the cancellation, through the imaginary scatter
  const both = compileOperator(def).bind({ J: [1e18], M: [-1e18 + 256], fixed: [0], a: [0, 1], b: [0, 1] });
  const solved = both.solve({ re: floats([0]), im: floats([512]) }, pair(1));
  assert.deepEqual([solved.x.re[0], solved.x.im[0], solved.steps], [2, 0, 0]);
});

test('a singular operator with a consistent right-hand side is refused, a nearly singular one solved', () => {
  // the review's item 2: floating chains (uneven and uniform), and a closed A ⇌ B stretch with no
  // law; each with a right-hand side summing to zero, so the residual alone looks clean
  const floating = (n, g, leak = 0) => {
    const J = [], c = [];
    for (let i = 0; i < n; i++) {
      if (leak) { J.push(entry(i, i)); c.push(leak); }
      if (i === 0) continue;
      const drop = form([i, i - 1], [1, -1]);
      J.push(term(drop, drop));
      c.push(g(i));
    }
    const rhs = zeros(n);
    rhs[0] = -1;
    rhs[n - 1] = 1;
    return { op: compileOperator({ sizes: Array(n).fill(1), J }).bind({ J: c }), rhs };
  };
  for (const g of [i => 0.1 * (1 + 0.37 * Math.sin(i)), () => 1, i => 1e12 * (1 + 0.37 * Math.sin(i))]) {
    for (const n of [9, 40]) {
      const { op, rhs } = floating(n, g);
      assert.throws(() => op.solve(rhs, zeros(n)), /singular|interior factorization failed/, `n ${n}`);
    }
  }
  {
    const n = 12, J = [], c = [];
    for (let i = 0; i < n; i++) {
      const react = form([2 * i, 2 * i + 1], [1, -1]);
      J.push(term(react, react));
      c.push(0.7 + 0.1 * i);
      if (i === 0) continue;
      for (const s of [0, 1]) {
        const drop = form([2 * i + s, 2 * i - 2 + s], [1, -1]);
        J.push(term(drop, drop));
        c.push(3.3 * (1 + s) + 0.01 * i);
      }
    }
    const rhs = zeros(2 * n);
    rhs[0] = 1e-3;
    rhs[2 * n - 1] = -1e-3;
    const op = compileOperator({ sizes: Array(n).fill(2), J }).bind({ J: c });
    assert.throws(() => op.solve(rhs, zeros(2 * n)), /singular|interior factorization failed/);
  }
  // held by a leak of 1e-11 of its conductances: about 12 digits lost, solved to its tolerance
  const n = 9, g = i => 0.1 * (1 + 0.37 * Math.sin(i)), leak = 1e-12;
  const { op, rhs } = floating(n, g, leak);
  const A = X.zeros(n);
  for (let i = 0; i < n; i++) {
    A[i][i] = X.add(A[i][i], X.fromDouble(leak));
    if (i === 0) continue;
    const G = X.fromDouble(g(i));
    A[i][i] = X.add(A[i][i], G);
    A[i - 1][i - 1] = X.add(A[i - 1][i - 1], G);
    A[i][i - 1] = X.sub(A[i][i - 1], G);
    A[i - 1][i] = X.sub(A[i - 1][i], G);
  }
  rhs[4] = 0.5; // (a level for the leak to hold)
  const exact = X.solve(A, Array.from(rhs, X.fromDouble)), lo = zeros(n);
  const report = op.solve(rhs, zeros(n), { lo });
  assert.equal(report.ok, true, report.reason);
  assert.ok(report.digitsLost > 10 && report.digitsLost < 14, `digits ${report.digitsLost}`);
  const level = Math.abs(X.toDouble(exact[0]));
  assert.ok(pairError(report.x, lo, exact) <= 1e-12 * level);
});

// A Stage-1.2-like chain: blocks of `width` (φ̂ and species), Poisson and SG-like stencils with
// random slopes, storage, two terminals tied to the end nodes, one law over every node.
function deviceChain(nb, width, seed) {
  const rand = random(seed), z = [0, 1, -1, 1], slot = (i, s) => i * width + s;
  const interior = nb * width, V0 = interior, V1 = interior + 1;
  const J = [], Jc = [], M = [], Mc = [], fixed = [];
  for (let i = 0; i < nb; i++) {
    for (let s = 1; s < width; s++) {
      const local = form([slot(i, s), slot(i, 0)], [1, -z[s]]);
      J.push(term(form([slot(i, 0)], [-z[s]]), local));
      Jc.push(1 + rand());
      M.push(term(unit(slot(i, s)), local));
      Mc.push(1 + rand());
    }
    if (i === nb - 1) continue;
    const dphi = form([slot(i + 1, 0), slot(i, 0)], [1, -1]);
    J.push(term(form([slot(i, 0), slot(i + 1, 0)], [1, -1]), dphi));
    Jc.push(-(1 + rand()));
    for (let s = 1; s < width; s++) {
      const scatter = form([slot(i, s), slot(i + 1, s)], [1, -1]);
      J.push(term(scatter, form([slot(i, s), slot(i, 0)], [1, -z[s]])));
      Jc.push(0.01 * rand());
      J.push(term(scatter, form([slot(i + 1, s), slot(i, s)], [1, -1])));
      Jc.push(-(10 + 5 * rand()));
    }
  }
  for (const [node, V] of [[0, V0], [nb - 1, V1]]) {
    for (let s = 0; s < width; s++) {
      J.push(term(unit(slot(node, s)), form([slot(node, s), V], [1, -(s ? z[s] : 1)])));
      Jc.push(50);
    }
    fixed.push(entry(V, V));
  }
  const row = slot(nb >> 1, 1), lawForms = Array.from({ length: nb }, (_, i) => form([slot(i, 1), slot(i, 0)], [1, -1]));
  const lawC = Array.from({ length: nb }, () => 1 + rand());
  return { def: { sizes: Array(nb).fill(width), border: 2, J, M, fixed, laws: [{ row, forms: lawForms }] }, Jc, Mc, lawC, row };
}
// the same operator dense, the law row replaced by hand: drop row `row`, pin x_row − y, law row for y
function deviceDense(chain, a, b) {
  const { def, Jc, Mc, lawC, row } = chain, physical = def.sizes.reduce((s, m) => s + m, 0) + def.border, N = physical + 1;
  const rows = denseOf(N, def.J, Jc.map(c => a * c));
  denseOf(N, def.M, Mc.map(c => b * c), rows);
  denseOf(N, def.fixed, def.fixed.map(() => 1), rows);
  rows[row].fill(0);
  rows[row][row] = 1;
  rows[row][physical] = -1;
  def.laws[0].forms.forEach((f, i) => { for (let k = 0; k < f.slots.length; k++) rows[physical][f.slots[k]] += lawC[i] * f.weights[k]; });
  return rows;
}

test('a few hundred blocks against a dense solve, real and transposed', () => {
  const chain = deviceChain(200, 3, 17), plan = compileOperator(chain.def), N = plan.size;
  const rows = deviceDense(chain, 1, 3), rand = random(5);
  const balance = Float64Array.from({ length: N - 1 }, rand);
  const rhs = plan.packRhs(balance, [rand()], zeros(N));
  const op = plan.bind({ J: chain.Jc, M: chain.Mc, laws: chain.lawC, b: 3 });
  const report = op.solve(rhs, zeros(N));
  const want = denseSolve(rows, rhs), scale = maxAbs(want);
  assert.equal(report.ok, true, report.reason);
  assert.ok(report.steps <= 1, `${report.steps} steps`);
  assert.ok(maxAbs(report.x.map((v, k) => v - want[k])) <= 1e-11 * scale);
  assert.equal(report.x[N - 1], report.x[chain.row], 'y is x[row] exactly');
  const transposed = rows.map((_, r) => rows.map(row => row[r]));
  const t = op.solveT(rhs, zeros(N)), wantT = denseSolve(transposed, rhs);
  assert.equal(t.ok, true);
  assert.ok(maxAbs(t.x.map((v, k) => v - wantT[k])) <= 1e-11 * maxAbs(wantT));
});

test('two laws: each row replaced by its own law, targets in declaration order', () => {
  const rand = random(77), J = [], c = [];
  for (let r = 0; r < 5; r++) {
    for (let k = 0; k < 6; k++) {
      if (k < 5 && Math.abs(r - k) > 1) continue;
      J.push(entry(r, k));
      c.push(r === k ? 4 + rand() : rand());
    }
  }
  J.push(entry(5, 5), entry(5, 0));
  c.push(2, 0.5);
  const laws = [{ row: 3, forms: [form([0, 1], [1, 2]), unit(4)] }, { row: 1, form: form([2, 3], [1, -1]) }];
  const plan = compileOperator({ sizes: Array(5).fill(1), border: 1, J, laws }), lawC = [1.5, -0.7, 2.5];
  const op = plan.bind({ J: c, laws: lawC });
  const rows = denseOf(6, J, c);
  rows[3] = floats([1.5, 3, 0, 0, -0.7, 0]); // law 0 written in place of row 3
  rows[1] = floats([0, 0, 2.5, -2.5, 0, 0]); // law 1 in place of row 1
  const balance = floats([1, 99, -2, 99, 0.5, 3]), targets = [7, -2];
  const rhsDense = floats([1, targets[1], -2, targets[0], 0.5, 3]);
  const want = denseSolve(rows, rhsDense);
  const report = op.solve(plan.packRhs(balance, targets, zeros(8)), zeros(8));
  assert.equal(report.steps, 0);
  for (let k = 0; k < 6; k++) assert.ok(Math.abs(report.x[k] - want[k]) <= 1e-13 * maxAbs(want), `slot ${k}`);
  assert.deepEqual([report.x[6], report.x[7]], [report.x[3], report.x[1]]);
  // a bordered law may take a border row (a port's V held at a current: its law on the port's own
  // row), against the same dense solve; past the physical rows, or a local law there, refused
  const borderPlan = compileOperator({ sizes: Array(5).fill(1), border: 1, J, laws: [laws[0], { row: 5, form: form([2, 5], [1, -1]) }] });
  const borderOp = borderPlan.bind({ J: c, laws: lawC });
  const borderRows = denseOf(6, J, c);
  borderRows[3] = floats([1.5, 3, 0, 0, -0.7, 0]);
  borderRows[5] = floats([0, 0, 2.5, 0, 0, -2.5]); // law 1 now in place of the border row
  const borderWant = denseSolve(borderRows, floats([1, 99, -2, targets[0], 0.5, targets[1]]));
  const borderReport = borderOp.solve(borderPlan.packRhs(floats([1, 99, -2, 99, 0.5, 3]), targets, zeros(8)), zeros(8));
  for (let k = 0; k < 6; k++) assert.ok(Math.abs(borderReport.x[k] - borderWant[k]) <= 1e-13 * maxAbs(borderWant), `border law: slot ${k}`);
  assert.throws(() => compileOperator({ sizes: [1, 1], border: 1, laws: [{ row: 3, form: unit(0) }] }), /law row/);
  assert.throws(() => compileOperator({ sizes: [1, 1], border: 1, laws: [{ row: 2, local: true, forms: [unit(0)] }] }), /law row/);
  assert.throws(() => compileOperator({ sizes: [1, 1], laws: [{ row: 1, form: unit(0) }, { row: 1, form: unit(1) }] }), /law row/);
  assert.throws(() => op.solve(floats([1, 1, 0, 0, 0, 0, 0, 0]), zeros(8)), /law-pinned row 1/);
});

test('pencil weights other than a = 1: J and M take them, fixed terms and laws do not', () => {
  const chain = deviceChain(4, 2, 3), plan = compileOperator(chain.def), N = plan.size, rand = random(9);
  const rhs = plan.packRhs(Float64Array.from({ length: N - 1 }, rand), [0.4], zeros(N));
  for (const [a, b] of [[0.7, 1.3], [-2, 0]]) {
    const op = plan.bind({ J: chain.Jc, M: chain.Mc, laws: chain.lawC, a, b });
    const want = denseSolve(deviceDense(chain, a, b), rhs), report = op.solve(rhs, zeros(N));
    assert.equal(report.steps, 0);
    assert.ok(maxAbs(report.x.map((v, k) => v - want[k])) <= 1e-13 * maxAbs(want), `a ${a}, b ${b}`);
  }
  // complex weights: the dense complex system as a real embedding of twice the size
  const a = [0.3, -0.2], b = [0.1, 1.7];
  const re = deviceDense(chain, a[0], b[0]), im = deviceDense(chain, a[1], b[1]);
  // (fixed terms and laws have unit weight: no imaginary part, and the pin and law rows are real)
  denseOf(N, chain.def.fixed, chain.def.fixed.map(() => -1), im);
  im[chain.row].fill(0);
  im[N - 1].fill(0);
  const big = Array.from({ length: 2 * N }, () => zeros(2 * N));
  for (let r = 0; r < N; r++) for (let k = 0; k < N; k++) {
    big[r][k] = big[r + N][k + N] = re[r][k];
    big[r][k + N] = -im[r][k];
    big[r + N][k] = im[r][k];
  }
  const rhsIm = plan.packRhs(Float64Array.from({ length: N - 1 }, rand), [-0.3], zeros(N));
  const want = denseSolve(big, [...rhs, ...rhsIm]);
  const op = plan.bind({ J: chain.Jc, M: chain.Mc, laws: chain.lawC, a, b });
  const report = op.solve({ re: rhs, im: rhsIm }, pair(N));
  assert.equal(report.steps, 0);
  for (let k = 0; k < N; k++) {
    assert.ok(Math.abs(report.x.re[k] - want[k]) <= 1e-13 && Math.abs(report.x.im[k] - want[k + N]) <= 1e-13, `slot ${k}`);
  }
});

// Blocks of sizes [2, 3, 1, 2] whose first block is singular alone (its second unknown in no row of
// its own block, its second row in no column): held through block 1, so the left sweep loses that
// column and the right one doesn't.
function heldThrough() {
  const sizes = [2, 3, 1, 2], offX = [0, 2, 5, 6], N = 8, rand = random(123), rows = Array.from({ length: N }, () => zeros(N));
  for (let i = 0; i < 4; i++) {
    for (let j = Math.max(0, i - 1); j <= Math.min(3, i + 1); j++) {
      for (let r = 0; r < sizes[i]; r++) for (let c = 0; c < sizes[j]; c++) {
        let v = rand();
        if (i === j && r === c) v += 3 * sizes[i];
        if (i === 0 && j === 0 && (r === 1 || c === 1)) v = 0;
        rows[offX[i] + r][offX[j] + c] = v;
      }
    }
  }
  const J = [], c = [];
  for (let r = 0; r < N; r++) for (let k = 0; k < N; k++) if (rows[r][k] !== 0) { J.push(entry(r, k)); c.push(rows[r][k]); }
  return { op: compileOperator({ sizes, J }).bind({ J: c }), rows, N };
}

test('the reverse sweep is reached through the operator, for solve, solveT and solveH', () => {
  const { op, rows, N } = heldThrough(), rhs = Float64Array.from({ length: N }, random(4));
  const report = op.solve(rhs, zeros(N));
  const d = op.diagnostics;
  assert.equal(d.fromRight, true);
  assert.deepEqual(d.exchanges, []);
  assert.equal(report.steps, 0);
  const want = denseSolve(rows, rhs);
  assert.ok(maxAbs(report.x.map((v, k) => v - want[k])) <= 1e-13);
  const transposed = rows.map((_, r) => rows.map(row => row[r])), wantT = denseSolve(transposed, rhs);
  for (const method of ['solveT', 'solveH']) {
    const t = op[method](rhs, zeros(N));
    assert.equal(t.steps, 0, method);
    assert.ok(maxAbs(t.x.map((v, k) => v - wantT[k])) <= 1e-13, method);
  }
});

test('T is the transpose and H the conjugate transpose, apart', () => {
  const chain = deviceChain(3, 2, 8), plan = compileOperator(chain.def), N = plan.size, rand = random(21);
  const op = plan.bind({ J: chain.Jc, M: chain.Mc, laws: chain.lawC, b: [0.2, 0.9] });
  const draw = () => ({ re: Float64Array.from({ length: N }, rand), im: Float64Array.from({ length: N }, rand) });
  const v = draw(), w = draw(), Av = op.apply(v, pair(N)), Tw = op.applyT(w, pair(N)), Hw = op.applyH(w, pair(N));
  // bilinear: Σ w·(A v) = Σ (Aᵀ w)·v, with no conjugation
  const bilinear = (p, q) => {
    let re = 0, im = 0;
    for (let k = 0; k < N; k++) {
      re += p.re[k] * q.re[k] - p.im[k] * q.im[k];
      im += p.re[k] * q.im[k] + p.im[k] * q.re[k];
    }
    return [re, im];
  };
  const [lr, li] = bilinear(w, Av), [rr, ri] = bilinear(Tw, v);
  assert.ok(Math.abs(lr - rr) < 1e-12 && Math.abs(li - ri) < 1e-12);
  assert.ok(maxAbs(Tw.im.map((x, k) => x - Hw.im[k])) > 0.1, 'H conjugates, T does not');
  const back = op.solveT(Tw, pair(N));
  assert.equal(back.steps, 0);
  assert.ok(maxAbs(back.x.re.map((x, k) => x - w.re[k])) < 1e-12 && maxAbs(back.x.im.map((x, k) => x - w.im[k])) < 1e-12);
});

test('imaginary low words of v reach the action', () => {
  const op = compileOperator({ sizes: [2], J: [term(unit(0), form([1, 0], [1, -1]))] }).bind({ J: [1e18], b: [0, 1] });
  const out = op.apply({ re: floats([40, 40]), im: floats([40, 40]) }, pair(2), { re: floats([0, 1e-18]), im: floats([0, 2e-18]) });
  assert.deepEqual([out.re[0], out.im[0]], [1, 2]);
});

test('the row scale: scatter weights count, and a row carrying a flux with no forcing passes at once', () => {
  // (each asks for the low word, so the floor is the pair's and rtol·Σ|terms| decides)
  // a scatter weight of 1e6 on a well-conditioned system: that row's terms are 1e6 larger
  const J = [term(form([0], [1e6]), form([0, 1], [1, 0.5])), entry(1, 1), entry(1, 0)];
  const op = compileOperator({ sizes: [1, 1], J }).bind({ J: [0.37, 2.1, 0.4] });
  const report = op.solve(floats([1e6 / 3, -2 / 7]), zeros(2), { lo: zeros(2) });
  assert.deepEqual([report.ok, report.steps], [true, 0]);
  // a well-held chain carrying a flux: interior rows have zero forcing and large terms
  const n = 30, { plan, slopes } = stiffChain(n, 1, 1);
  const rhs = zeros(n);
  rhs[0] = -1e3;
  rhs[n - 1] = 1e3;
  const flux = plan.bind({ J: slopes }).solve(rhs, zeros(n), { lo: zeros(n) });
  assert.deepEqual([flux.ok, flux.steps], [true, 0]);
});

test('reasons: budget, stalled, and the best iterate handed back with its numbers', () => {
  const n = 9, g = 1e12 + 0.1, leak = 0.0333, { plan, slopes, A } = stiffChain(n, g, leak);
  const rhs = Float64Array.from({ length: n }, (_, i) => leak * 40 + (i === 0 ? -1 : i === n - 1 ? 1 : 0));
  const budget = plan.bind({ J: slopes }).solve(rhs, zeros(n), { maxSteps: 0 });
  assert.deepEqual([budget.ok, budget.reason, budget.steps], [false, 'budget', 0]);
  // the rows pass at a double's floor (they cannot see the level), and the forward estimate says how far off it is
  assert.ok(budget.backward <= 1e-13 && budget.forward > 1e-4, `backward ${budget.backward}, forward ${budget.forward}`);
  // xtol 0 cannot be met: the corrections stop halving at the floor, and that ends it early
  const stalled = plan.bind({ J: slopes }).solve(rhs, zeros(n), { xtol: 0, maxSteps: 40 });
  assert.deepEqual([stalled.ok, stalled.reason], [false, 'stalled']);
  assert.ok(stalled.steps < 40);
  const exact = X.solve(A, Array.from(rhs, X.fromDouble));
  assert.ok(pairError(stalled.x, null, exact) < 1e-12, 'the best iterate is still the answer');
  // an unstable split (a pivot of 1e-300 beside unit border entries), probe skipped: refinement
  // cannot recover it, and the best iterate comes back finite, labelled, with its backward error
  const fold = compileOperator({ sizes: [1], border: 1, J: [entry(0, 0), entry(0, 1)], fixed: [entry(1, 0), entry(1, 1)] });
  const out = floats([NaN, NaN]), lo = zeros(2);
  const failed = fold.bind({ J: [2e-300, -1], fixed: [1, 0.5] }).factor({ probe: false, maxExchanges: 0 }).solve(floats([-3, 7]), out, { lo });
  assert.equal(failed.ok, false);
  assert.ok(Number.isFinite(out[0]) && Number.isFinite(out[1]) && failed.backward > 1e-13);
});

test('exchanges: two singular blocks need two, and a budget of one refuses', () => {
  // K = [[0,0,0,1,0],[0,1,0,0,0],[0,0,0,0,1],[1,0,0,0,0],[0,0,1,0,0]]: blocks 0 and 2 are zero
  const J = [entry(0, 3), entry(1, 1), entry(2, 4), entry(3, 0), entry(4, 2)];
  const plan = compileOperator({ sizes: [1, 1, 1], border: 2, J });
  const op = plan.bind();
  const report = op.solve(floats([1, 2, 3, 4, 5]), zeros(5));
  assert.deepEqual(Array.from(report.x), [4, 2, 5, 1, 3]);
  assert.deepEqual(op.diagnostics.exchanges, [0, 2]);
  assert.throws(() => plan.bind().factor({ maxExchanges: 1 }), /interior factorization failed/);
});

test('an interior within 1e-16 of singular, regular once bordered, is exchanged and solved', () => {
  // the review's §7: T − λI, T the 12-point Laplacian, λ its fifth eigenvalue plus δ, two border
  // rows and columns
  const n = 12, lam = 2 - 2 * Math.cos(5 * Math.PI / (n + 1)), rand = random(7);
  const bc = Array.from({ length: 4 * n + 4 }, rand);
  for (const [delta, exchanged] of [[0, true], [1e-16, true], [1e-2, false]]) {
    const J = [], c = [], rows = Array.from({ length: n + 2 }, () => zeros(n + 2));
    const put = (r, k, v) => { J.push(entry(r, k)); c.push(v); rows[r][k] += v; };
    for (let i = 0; i < n; i++) {
      put(i, i, 2 - (lam + delta));
      if (i) { put(i, i - 1, -1); put(i - 1, i, -1); }
      for (let j = 0; j < 2; j++) { put(i, n + j, bc[2 * i + j]); put(n + j, i, bc[2 * n + 2 * i + j]); }
    }
    for (let j = 0; j < 2; j++) for (let l = 0; l < 2; l++) put(n + j, n + l, bc[4 * n + 2 * j + l]);
    const rhs = Float64Array.from({ length: n + 2 }, rand);
    const op = compileOperator({ sizes: Array(n).fill(1), border: 2, J }).bind({ J: c });
    const report = op.solve(rhs, zeros(n + 2)), want = denseSolve(rows, rhs);
    assert.equal(report.ok, true, `δ ${delta}`);
    assert.equal(op.diagnostics.exchanges.length > 0, exchanged, `δ ${delta}`);
    assert.ok(maxAbs(report.x.map((v, k) => v - want[k])) <= 1e-12 * maxAbs(want), `δ ${delta}`);
  }
});

test('zero coefficients skip their terms, whatever their inputs hold', () => {
  const op = compileOperator({ sizes: [2], J: [entry(0, 0), entry(0, 1), entry(1, 1)] }).bind({ J: [2, 0, 0] });
  const out = op.apply(floats([1, Infinity]), zeros(2));
  assert.deepEqual(Array.from(out), [2, 0]);
});

test('a later bind expires the operator before it; the storage plan is M alone', () => {
  const chain = deviceChain(3, 2, 11), plan = compileOperator(chain.def), N = plan.size;
  const first = plan.bind({ J: chain.Jc, M: chain.Mc, laws: chain.lawC });
  const second = plan.bind({ J: chain.Jc, M: chain.Mc, laws: chain.lawC });
  assert.throws(() => first.apply(zeros(N), zeros(N)), /expired/);
  assert.throws(() => first.diagnostics, /expired/);
  second.apply(zeros(N), zeros(N));
  // M·v: storage terms only, no fixed terms, laws or pins, and nothing in the law-pinned row
  const storage = plan.storage().bind({ M: chain.Mc }), rand = random(2), v = Float64Array.from({ length: N }, rand);
  const rows = denseOf(N, chain.def.M, chain.Mc);
  rows[chain.row].fill(0);
  const Mv = storage.apply(v, zeros(N));
  for (let r = 0; r < N; r++) {
    const want = rows[r].reduce((s, a, k) => s + a * v[k], 0);
    assert.ok(Math.abs(Mv[r] - want) <= 1e-14 * (1 + Math.abs(want)), `row ${r}`);
  }
  assert.equal(Mv[chain.row], 0);
  assert.equal(Mv[N - 1], 0);
  const MTv = storage.applyT(v, zeros(N));
  for (let k = 0; k < N; k++) {
    const want = rows.reduce((s, row, r) => s + row[k] * v[r], 0);
    assert.ok(Math.abs(MTv[k] - want) <= 1e-14 * (1 + Math.abs(want)), `column ${k}`);
  }
  second.apply(v, zeros(N)); // (the storage plan has storage of its own)
  assert.equal(storage.solve, undefined);
});

test('expand is a snapshot: no factor or solve is reachable from it', () => {
  const { op } = heldThrough(), snapshot = op.expand();
  for (const key of ['solve', 'factor', 'factorBorder', 'solveReverse']) {
    assert.equal(snapshot[key], undefined, key);
    assert.equal(snapshot.A[key], undefined, `A.${key}`);
  }
  snapshot.A.B.fill(0);
  assert.equal(op.solve(floats([1, 2, 3, 4, 5, 6, 7, 8]), zeros(8)).ok, true);
});

test('diagnostics are in scaled units and defined for complex operators', () => {
  const { plan, slopes } = stiffChain(9, 1e12 + 0.1, 0.0333);
  const op = plan.bind({ J: slopes, b: [0, 1] }), rhs = { re: zeros(9).fill(1.332), im: zeros(9) };
  const report = op.solve(rhs, pair(9)), d = op.diagnostics;
  assert.equal(d.backward, report.backward);
  assert.equal(d.forward, report.forward);
  assert.ok(d.backward <= 1e-13 && d.forward <= 1e-12);
  assert.ok(d.digitsLost > 0 && d.digitsLost < 14);
  assert.equal(d.minPivotRatio, 1);
  assert.equal(d.fromRight, false);
  assert.equal('lastResidual' in d, false);
});

test('the action keeps every rounding: the term product, the form product, both scatters, and expand', () => {
  const d = entry(0, 0);
  // 1e18 + 128, minus 1e18, plus 3·2: the operator is 134·x, at an x whose products round
  const op = compileOperator({ sizes: [1], J: [d], M: [d], fixed: [d] }).bind({ J: [1e18 + 128], M: [3], fixed: [-1e18], b: 2 });
  const want = X.toDouble(X.mul(X.fromDouble(134), X.fromDouble(0.1)));
  assert.equal(op.apply(floats([0.1]), zeros(1))[0], want);
  assert.equal(op.expand().A.B[0], 134);
  // a form whose weights round: 0.1·x₀ − 0.1·x₁ at two levels an ulp apart
  const x = floats([40, 40 + 8 * Number.EPSILON * 4]);
  const tenth = compileOperator({ sizes: [2], J: [term(unit(0), form([0, 1], [0.1, -0.1]))] }).bind({ J: [1e15] });
  const exact = X.mul(X.fromDouble(1e15), X.mul(X.fromDouble(0.1), X.sub(X.fromDouble(x[0]), X.fromDouble(x[1]))));
  assert.equal(tenth.apply(x, zeros(2))[0], X.toDouble(exact));
  // an entry formed with weights that round: (1e18 + 128)·0.1 − 1e18·0.1 = 128·0.1
  const w = form([0], [0.1]);
  const expanded = compileOperator({ sizes: [1], J: [term(unit(0), w)], fixed: [term(unit(0), w)] })
    .bind({ J: [1e18 + 128], fixed: [-1e18] }).expand().A.B[0];
  const entryWant = X.toDouble(X.mul(X.fromDouble(128), X.fromDouble(0.1)));
  assert.ok(Math.abs(expanded - entryWant) <= Number.EPSILON * entryWant, `${expanded} against ${entryWant}`);
  // three imaginary terms in one row: 2e18 + 6 − (2e18 − 512), the 6 kept by the imaginary scatter
  const im = compileOperator({ sizes: [1], J: [d], M: [d, d] }).bind({ J: [1e18], M: [3, -1e18 + 256], a: [0, 2], b: [0, 2] });
  const out = im.apply({ re: floats([1]), im: floats([0]) }, pair(1));
  assert.deepEqual([out.re[0], out.im[0]], [0, 518]);
});

test('a constraint row of one difference (rhs 0) in a stiff chain passes at the pair\'s floor', () => {
  // node 9 tied to node 8 by x₉ − x₈ = 0 alone: its only term is its residual, so it can pass only
  // at the floor of a (hi, lo) iterate, 64ε² of its undifferenced terms
  const n = 9, g = 1e12 + 0.1, leak = 0.0333, J = [], c = [];
  for (let i = 0; i < n; i++) {
    J.push(entry(i, i));
    c.push(leak);
    if (i === 0) continue;
    const drop = form([i, i - 1], [1, -1]);
    J.push(term(drop, drop));
    c.push(g);
  }
  J.push(term(unit(9), form([9, 8], [1, -1])));
  c.push(1);
  const op = compileOperator({ sizes: Array(10).fill(1), J }).bind({ J: c });
  const rhs = Float64Array.from({ length: 10 }, (_, i) => (i === 9 ? 0 : leak * 40 + (i === 0 ? -1e6 : i === n - 1 ? 1e6 : 0)));
  const report = op.solve(rhs, zeros(10));
  assert.equal(report.ok, true, report.reason);
  assert.ok(report.steps >= 1);
});

test('random law systems: y is x[row] exactly, without a refinement step for it', () => {
  // the review's e8: a pin x_row − y = 0 is one term, so a factor's x_row and y differing by an ulp
  // fail it; y is set from x_row instead (it occurs nowhere else)
  const rand = random(4242);
  let steps = 0;
  for (let trial = 0; trial < 200; trial++) {
    const N = 6, row = 2, J = [], c = [];
    for (let r = 0; r < N; r++) for (let k = 0; k < N; k++) {
      if (Math.abs((r >> 1) - (k >> 1)) > 1) continue;
      J.push(entry(r, k));
      c.push(r === k ? 6 + rand() : r === 3 && k === row ? 40 + rand() : rand());
    }
    const laws = [{ row, forms: Array.from({ length: N }, (_, k) => unit(k)) }];
    const plan = compileOperator({ sizes: [2, 2, 2], J, laws });
    const rhs = plan.packRhs(Float64Array.from({ length: N }, rand), [rand()], zeros(N + 1));
    const report = plan.bind({ J: c, laws: Array.from({ length: N }, () => 1 + rand()) }).solve(rhs, zeros(N + 1), { xtol: Infinity });
    assert.equal(report.x[N], report.x[row]);
    steps += report.steps;
  }
  assert.equal(steps, 0);
});

test('an interior that has lost all its digits: refused by the probe, reported in report mode, kept with it off', () => {
  const n = 9, J = [], c = [];
  for (let i = 1; i < n; i++) {
    const drop = form([i, i - 1], [1, -1]);
    J.push(term(drop, drop));
    c.push(0.1 * (1 + 0.37 * Math.sin(i)));
  }
  const plan = compileOperator({ sizes: Array(n).fill(1), J });
  // the probe refuses it; reporting, it says so and keeps the factor; off, nothing refuses it
  assert.throws(() => plan.bind({ J: c }).factor({ maxExchanges: 0 }), /singular to working precision.*1[5-9]\.\d digits lost/);
  const reported = plan.bind({ J: c }).factor({ maxExchanges: 0, probe: 'report' });
  assert.equal(reported.diagnostics.probed, 'failed');
  assert.ok(reported.diagnostics.digitsLost >= 15);
  assert.equal(plan.bind({ J: c }).factor({ maxExchanges: 0, probe: false }).diagnostics.probed, 'skipped');
  assert.throws(() => plan.bind({ J: c }).factor({ probe: 'yes' }), /probe is true, false or 'report'/);
});

test('a stalled refinement hands back its best iterate, with that iterate\'s own numbers', () => {
  // the fold beside a pivot of 1e-300, its probe skipped and no exchange allowed: an unstable
  // split, whose corrections do not help, so the 0-step iterate comes back, its forward unknown
  const fold = compileOperator({ sizes: [1], border: 1, J: [entry(0, 0), entry(0, 1)], fixed: [entry(1, 0), entry(1, 1)] });
  const values = { J: [2e-300, -1], fixed: [1, 0.5] }, rhs = floats([-3, 7]);
  const first = fold.bind(values).factor({ probe: false, maxExchanges: 0 }).solve(rhs, zeros(2), { maxSteps: 0 });
  const stalledOp = fold.bind(values).factor({ probe: false, maxExchanges: 0 });
  const stalled = stalledOp.solve(rhs, zeros(2));
  assert.equal(stalled.reason, 'stalled');
  assert.ok(stalledOp.diagnostics.refinementSteps >= 1, 'it tried');
  assert.equal(stalled.forward, Infinity, 'no forward estimate from a factor that stopped helping');
  assert.ok(stalled.backward <= first.backward);
  // the corrections made it worse: the iterate handed back is the 0-step one, and steps says so
  assert.equal(stalled.steps, 0);
  assert.deepEqual(Array.from(stalled.x), Array.from(first.x));
  // with the defaults, the stalled solve moves the slot W amplifies most into the border,
  // refactors and refines again: solved exactly
  const probed = fold.bind(values), report = probed.solve(rhs, zeros(2));
  assert.equal(report.ok, true);
  assert.deepEqual(Array.from(report.x), [5.5, 3]);
  assert.deepEqual(probed.diagnostics.exchanges, [0]);
  assert.equal(probed.diagnostics.probed, 'passed');
});

test('a tie x₂ − x₃ = 0 whose column another row pivots on: each floor is what the iterate can hold', () => {
  // e8's systems with the law's pin written as a physical tie: the other row of the block holds
  // the larger entry in x₂'s column, so x₂ and x₃ come out of different eliminations and agree
  // only to an ulp. Handed back as doubles, that is all they can do (the floor 2ε of |x₂| + |x₃|),
  // and the factor's answer passes; asked for the pair, they agree to its rounding (64ε²) after
  // one correction, never needing two
  const rand = random(99);
  let doubles = 0, pairs = 0, worst = 0;
  for (let trial = 0; trial < 200; trial++) {
    const N = 6, J = [], c = [];
    for (let r = 0; r < N; r++) for (let k = 0; k < N; k++) {
      if (r === 2 || Math.abs((r >> 1) - (k >> 1)) > 1) continue;
      J.push(entry(r, k));
      c.push(r === k ? 6 + rand() : r === 3 && k === 2 ? 40 + rand() : rand());
    }
    J.push(term(unit(2), form([2, 3], [1, -1])));
    c.push(1);
    const rhs = Float64Array.from({ length: N }, rand);
    rhs[2] = 0;
    const plan = compileOperator({ sizes: [2, 2, 2], J });
    const asDoubles = plan.bind({ J: c }).solve(rhs, zeros(N), { xtol: Infinity });
    const asPair = plan.bind({ J: c }).solve(rhs, zeros(N), { xtol: Infinity, lo: zeros(N) });
    assert.ok(asDoubles.ok && asPair.ok);
    doubles += asDoubles.steps;
    pairs += asPair.steps > 0;
    worst = Math.max(worst, asPair.steps);
  }
  assert.ok(doubles <= 2, `${doubles} steps for doubles`);
  assert.ok(pairs > 20, 'the pair needs its correction (else this test sees no floor)');
  assert.equal(worst, 1);
});

// The cold review of this solve (28 Nov): singular operators whose pivots each keep some digits.
function floatingChain(n, g, extra = []) {
  const J = [], c = [];
  for (let i = 1; i < n; i++) {
    const drop = form([i, i - 1], [1, -1]);
    J.push(term(drop, drop));
    c.push(g(i));
  }
  for (const [stencil, coefficient] of extra) {
    J.push(stencil);
    c.push(coefficient);
  }
  return { J, c };
}
const suiteG = i => 0.1 * (1 + 0.37 * Math.sin(i));

test('singular operators that per-pivot digits miss are refused by the probe', () => {
  const end = n => { const rhs = zeros(n); rhs[0] = -1; rhs[n - 1] = 1; return rhs; };
  const cases = [];
  // long: rounding accumulates over 2,000 eliminations, the last pivot 1e-15 of its own terms
  { const { J, c } = floatingChain(2000, suiteG); cases.push(['2,000 nodes', { sizes: Array(2000).fill(1), J }, { J: c }, end(2000)]); }
  // graded: the noise is ε of the first conductance, the last pivot's terms 1e-8 of it
  { const { J, c } = floatingChain(9, i => suiteG(i) * Math.exp(-i * Math.LN10)); cases.push(['graded', { sizes: Array(9).fill(1), J }, { J: c }, end(9)]); }
  { const { J, c } = floatingChain(9, i => suiteG(i) * Math.exp(-i * Math.LN10)); cases.push(['graded, complex', { sizes: Array(9).fill(1), J }, { J: c, a: [1, 1] }, end(9)]); }
  // an auxiliary unknown u in the last block, u − 3·x₈ = 0, takes the pivot from the cancelled diagonal
  {
    const { J, c } = floatingChain(9, suiteG, [[term(unit(9), unit(9)), 1], [term(unit(9), unit(8)), -3]]);
    cases.push(['chain + aux', { sizes: [...Array(8).fill(1), 2], J }, { J: c }, end(10)]);
  }
  // regular by its terms, a leak of 1e-33 on every node of the graded chain, but κ near 1e33: its
  // probe spends its budget with a backward error of 4e16, still falling (which stall-only passed)
  {
    const { J, c } = floatingChain(9, i => suiteG(i) * Math.exp(-i * Math.LN10), Array.from({ length: 9 }, (_, i) => [entry(i, i), 1e-33]));
    const rhs = Float64Array.from({ length: 9 }, (_, i) => 40e-33 + (i === 0 ? -1 : i === 1 ? 1 : 0));
    cases.push(['graded, leak 1e-33', { sizes: Array(9).fill(1), J }, { J: c }, rhs]);
  }
  // an unknown in no term at this bind, beside one that is
  cases.push(['[[1, 0], [0, 0]]', { sizes: [2], J: [entry(0, 0), entry(1, 1)] }, { J: [1, 0] }, floats([1, 0])]);
  for (const [label, def, values, rhs] of cases) {
    const plan = compileOperator(def), n = plan.size;
    assert.throws(() => plan.bind(values).solve(rhs, values.a ? pair(n) : zeros(n)), /singular/, label);
  }
  // without the probe, the long chain's factor is accepted: what the probe is for
  const { J, c } = floatingChain(2000, suiteG), op = compileOperator({ sizes: Array(2000).fill(1), J }).bind({ J: c });
  op.factor({ probe: false });
  assert.equal(op.diagnostics.probed, 'skipped');
  assert.ok(op.diagnostics.digitsLost < 15);
});

test('the probe\'s forcing follows the rows\' scale: tiny and huge coefficients are not refused', () => {
  const tiny = compileOperator({ sizes: [1], J: [entry(0, 0)] }).bind({ J: [1e-320] }).solve(floats([3e-320]), zeros(1));
  assert.equal(tiny.ok, true);
  assert.ok(Math.abs(tiny.x[0] - 3) < 1e-3, 'a subnormal coefficient: x within its precision');
  const wide = compileOperator({ sizes: [2], J: [entry(0, 0), entry(0, 1), entry(1, 1)] }).bind({ J: [1, 1e200, 1e-200] });
  const report = wide.solve(floats([1, 1e-200]), zeros(2));
  assert.equal(report.ok, true);
  assert.deepEqual(Array.from(report.x), [1 - 1e200, 1]);
});

test('a law\'s row of the transposed system is solved exactly: −z_row = rhs_y', () => {
  // in Kᵀ and Kᴴ, y's column of K (its pin's −1 alone) is a row of one term: with rhs_y = 0 its
  // solution is an exact zero, which a row-relative test cannot meet as rounding dust
  const rand = random(17);
  let ok = 0;
  for (let trial = 0; trial < 100; trial++) {
    const n = 6, J = [], c = [];
    for (let i = 0; i < n; i++) {
      J.push(entry(i, i));
      c.push(2 + rand());
      if (i) { J.push(entry(i, i - 1), entry(i - 1, i)); c.push(-0.5 + 0.1 * rand(), -0.5 + 0.1 * rand()); }
    }
    const plan = compileOperator({ sizes: Array(n).fill(1), J, laws: [{ row: 2, forms: [unit(0), unit(4)] }] });
    const op = plan.bind({ J: c, laws: [1, 1 + rand()] }), rhs = Float64Array.from({ length: n + 1 }, rand);
    rhs[n] = trial % 2 ? 0 : 0.3;
    for (const method of ['solveT', 'solveH']) {
      const report = op[method](rhs, zeros(n + 1));
      if (report.ok) ok++;
      assert.equal(report.x[2], -rhs[n], method);
    }
  }
  assert.equal(ok, 200);
});

test('a regular system whose Schur complement cancels is split again, not refused (review fuzz seed 3376)', () => {
  // ragged blocks with near-zero diagonals, Skeel condition 18: three exchanges to a stable split
  const c = JSON.parse(readFileSync(new URL('./fixtures/review-fuzz-3376.json', import.meta.url), 'utf8'));
  const inflate = list => list.map(s => term(form(s.scatter.slots, s.scatter.weights), form(s.form.slots, s.form.weights)));
  const plan = compileOperator({ sizes: c.sizes, border: c.border, J: inflate(c.J), M: inflate(c.M), fixed: inflate(c.fixed) });
  const op = plan.bind(c.coefs), n = plan.size, rhs = { re: floats(c.rhs.re), im: floats(c.rhs.im) };
  const report = op[c.method](rhs, pair(n), { xtol: 1e-15, lo: pair(n) });
  assert.equal(report.ok, true, report.reason);
  assert.ok(op.diagnostics.exchanges.length >= 2);
  // against the dense conjugate transpose, by an independent route
  const N = 2 * n, A = zeros(N * N), add = (list, values, w) => list.forEach((s, t) => {
    for (let j = 0; j < s.scatter.slots.length; j++) for (let k = 0; k < s.form.slots.length; k++) {
      const r = s.scatter.slots[j], q = s.form.slots[k], v = values[t] * s.scatter.weights[j] * s.form.weights[k];
      // Kᴴ: entry (q, r) = conj(w·v); as a real embedding of [Re −Im; Im Re]
      A[q * N + r] += w[0] * v; A[(q + n) * N + r + n] += w[0] * v;
      A[q * N + r + n] += w[1] * v; A[(q + n) * N + r] -= w[1] * v;
    }
  });
  const a = typeof c.coefs.a === 'number' ? [c.coefs.a, 0] : c.coefs.a, b = typeof c.coefs.b === 'number' ? [c.coefs.b, 0] : c.coefs.b;
  add(inflate(c.J), c.coefs.J, a);
  if (c.M.length) add(inflate(c.M), c.coefs.M ?? c.M.map(() => 1), b);
  if (c.fixed.length) add(inflate(c.fixed), c.coefs.fixed ?? c.fixed.map(() => 1), [1, 0]);
  const want = solveFlat(A, floats([...c.rhs.re, ...c.rhs.im]), zeros(N), N), scale = maxAbs(want);
  for (let k = 0; k < n; k++) {
    assert.ok(Math.abs(report.x.re[k] - want[k]) <= 1e-10 * scale && Math.abs(report.x.im[k] - want[k + n]) <= 1e-10 * scale, `slot ${k}`);
  }
});

test('a Schur complement that cancels moves a slot into the border, then the probe refuses it', () => {
  // the suite's floating chain: its Schur complement (the exchanged level) cancels to rounding
  const { J, c } = floatingChain(9, suiteG), plan = compileOperator({ sizes: Array(9).fill(1), J });
  assert.throws(() => plan.bind({ J: c }).factor(), /singular to working precision.*1[5-9]\.\d in the Schur complement/);
  const op = plan.bind({ J: c }).factor({ probe: 'report' });
  assert.equal(op.diagnostics.probed, 'failed');
  assert.ok(op.diagnostics.exchanges.length >= 2, 'the Schur complement\'s exchanges are made before the probe');
  const clean = compileOperator({ sizes: [1], J: [entry(0, 0)] }).bind({ J: [2] }).factor({ probe: 'report' });
  assert.equal(clean.diagnostics.probed, 'passed');
});

test('the probe finds a growing split at factor time and moves its slot into the border', () => {
  // the fold beside a pivot of 1e-60 or 1e-200: W = A⁻¹B grows by its inverse, nothing cancels
  const fold = compileOperator({ sizes: [1], border: 1, J: [entry(0, 0), entry(0, 1)], fixed: [entry(1, 0), entry(1, 1)] });
  for (const x of [1e-60, 1e-200]) {
    const op = fold.bind({ J: [2 * x, -1], fixed: [1, 0.5] }).factor();
    assert.deepEqual(op.diagnostics.exchanges, [0], `x ${x}`);
    const report = op.solve(floats([-3, 7]), zeros(2));
    assert.deepEqual([report.ok, report.steps, ...report.x], [true, 0, 5.5, 3]);
  }
});

test('coefficients near the top of the range: products whose split overflows, and sums that do', () => {
  for (const scale of [1.4e300, 1e305]) {
    const report = compileOperator({ sizes: [1], J: [entry(0, 0)] }).bind({ J: [scale] }).solve(floats([scale]), zeros(1));
    assert.deepEqual([report.ok, report.x[0]], [true, 1], `${scale}`);
  }
  const twice = compileOperator({ sizes: [1], J: [entry(0, 0), entry(0, 0)] }).bind({ J: [1e308, 1e308] });
  assert.throws(() => twice.factor(), /nonfinite expanded entry/);
});

test('a warm Newton at a nearby voltage keeps a converged reaction certified (the stretch floor\'s level reach)', async () => {
  // The isomer cell certified at 0.1 V, warm-started at 0.101 V: only φ moves, so the chemistry's
  // correction is 0 and the stretch's floor was 0 with it; 1.7e-32 of 1.7e-32 mol/(m²·s) of
  // same-signed rounding in the reaction (an affinity of 1e-27 RT) was refused as a slow mode.
  const { compile } = await import('../src/compile.js');
  const { solve, newton } = await import('../src/steady.js');
  const fx = await import('./slice-fixtures.js');
  const model = compile(fx.isomers()), base = solve(model, null);
  assert.ok(base.ok, base.reason);
  for (const V of [0.101, 0.2, 0.1 + 1e-9]) {
    const r = newton(model, base.state, { V: { left: 0, right: V } });
    assert.ok(r.ok, `${V} V: ${r.reason}`);
    assert.equal(r.diagnostics.identities.stretches, null);
  }
});

// What one Newton run says from the cold start: the check's own refusal, where solve goes on from the state it refused with
// the part that doesn't balance on a row of its own (steady.js lastParts)
async function refusedAlone(model, match, what) {
  const { newton } = await import('../src/steady.js'), { coldStart } = await import('../src/start.js');
  const r = newton(model, coldStart(model, model.terminals.map(() => 0)), {});
  assert.equal(r.ok, false, `${what}: one Newton run answered`);
  assert.match(r.reason, match, what);
}

test('two slow reactions beside a fast one are judged together (the cold review\'s two-slow cells)', async () => {
  // A held at both contacts (−5 and −7 RT), B and C sealed; A ⇌ B and A ⇌ C at k₁, B ⇌ C at k₂.
  // No combination is either slow reaction's alone, but B + C is the pair's: with k₁ too slow to
  // resolve, B and C stay at the cold start's −5 RT (the truth is −5.566), which passed as ok at
  // (1e-24, 1), (1e-24, 1e3), (1e-18, 1) and six more cells under the fast one's drift and reach.
  const { compile } = await import('../src/compile.js');
  const { solve } = await import('../src/steady.js');
  const { solution } = await import('../src/readout.js');
  const fx = await import('./slice-fixtures.js');
  const RT = 8.31446261815324 * 298.15;
  const held = (mu) => ({ V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } });
  const def = (k1, k2) => ({ T: fx.T298, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })),
    materials: { film: { epsr: 10, species: Object.fromEntries(['A', 'B', 'C'].map((n) => [n, { D: 1e-9, mu0: 0, cRef: 1000 }])) } },
    regions: [{ material: 'film', length: 1e-7, c0: { A: 1, B: 0.5, C: 0.5 } }],
    bulkReactions: [{ equation: 'A = B', kf: { film: k1 } }, { equation: 'A = C', kf: { film: k1 } }, { equation: 'B = C', kf: { film: k2 } }],
    contacts: { left: held(-5), right: held(-7) } });
  const want = Math.log((Math.exp(-5) + Math.exp(-7)) / 2);
  // with B ⇌ C at 1 the island retry's rows can't separate the pair, the slow test refuses, and the pair's balance on
  // a row of its own answers; faster, the retry does. Each at the pair's scalar balance, Σ vol·(a_A − a_B) = 0: want
  for (const [k1, k2, last] of [[1e-24, 1, true], [1e-24, 1e3, false], [1e-18, 1, true], [1e-18, 1e6, false], [1e-14, 1e12, false]]) {
    const model = compile(def(k1, k2)), r = solve(model, null, {});
    assert.ok(r.ok, `(${k1}, ${k2}): ${r.reason}`);
    assert.equal(!!r.diagnostics.mended, last, `(${k1}, ${k2})`);
    if (last) await refusedAlone(model, /don't come to rest together/, `(${k1}, ${k2})`);
    const s = solution(model, r.state);
    for (const sp of ['B', 'C']) assert.ok(s.mu[sp].every(v => Math.abs(v / RT - want) < 1e-8), `(${k1}, ${k2}): ${sp}`);
  }
  // resolvable, it's right: B and C at the mean activity of A
  const m = compile(def(1, 1e3)), r = solve(m, null, {});
  assert.ok(r.ok, r.reason);
  for (const sp of ['B', 'C']) assert.ok(solution(m, r.state).mu[sp].every((v) => Math.abs(v / RT - want) < 2e-3), sp);
});

test('a reaction slow in one film and fast in another: its slow mode judged where it runs (the re-check\'s two-film cell)', async () => {
  // film1 | gap | film3, A held at both contacts and present everywhere, B and C sealed in each
  // film: A ⇌ B and A ⇌ C at k1 in film1 and k3 in film3, B ⇌ C at k2 in both. Ranked as whole
  // processes, the A reactions were fast (film3) and film1's frozen B + C was judged beside
  // B ⇌ C's reach: ok with film1's B 0.157 RT off at (1e-24, 1, 1e4), 34 such of 126 cells.
  const { compile } = await import('../src/compile.js');
  const { solve } = await import('../src/steady.js');
  const { solution } = await import('../src/readout.js');
  const fx = await import('./slice-fixtures.js');
  const RT = 8.31446261815324 * 298.15, sp = { D: 1e-9, mu0: 0, cRef: 1000 };
  const held = (mu) => ({ V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } });
  const dev = (k1, k2, k3) => {
    const full = { epsr: 10, species: { A: sp, B: sp, C: sp } }, c0 = { A: 1, B: 0.5, C: 0.5 };
    return { T: fx.T298, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })),
      materials: { film1: full, gap: { epsr: 10, species: { A: sp } }, film3: full },
      regions: [{ material: 'film1', length: 1e-7, c0 }, { material: 'gap', length: 1e-7, c0: { A: 1 } }, { material: 'film3', length: 1e-7, c0 }],
      interfaces: Array(2).fill({ dipole: 0 }),
      bulkReactions: [['A = B', k1, k3], ['A = C', k1, k3], ['B = C', k2, k2]].map(([equation, a, b]) => ({ equation, kf: { film1: a, film3: b } })),
      contacts: { left: held(-5), right: held(-7) } };
  };
  // (each at film 1's scalar balance, B and C at the film's mean activity of A; the first by the last resort)
  for (const [k1, k2, k3, last] of [[1e-24, 1, 1e4, true], [1e-30, 1e3, 1e8, false], [1e-18, 1e-3, 1e2, false]]) {
    const model = compile(dev(k1, k2, k3)), r = solve(model, null, {});
    assert.ok(r.ok, `(${k1}, ${k2}, ${k3}): ${r.reason}`);
    assert.equal(!!r.diagnostics.mended, last, `(${k1}, ${k2}, ${k3})`);
    if (last) await refusedAlone(model, /don't come to rest together/, `(${k1}, ${k2}, ${k3})`);
    const { regionEnd, vol } = model.spec.grid, s = solution(model, r.state);
    let activity = 0, volume = 0;
    for (let k = 0; k <= regionEnd[0]; k++) {
      activity += vol[k] * Math.exp(s.mu.A[k] / RT);
      volume += vol[k];
    }
    const want = Math.log(activity / volume);
    for (const sp of ['B', 'C']) assert.ok(s.mu[sp].slice(0, regionEnd[0] + 1).every(v => Math.abs(v / RT - want) < 1e-8),
      `(${k1}, ${k2}, ${k3}): film 1 ${sp}`);
  }
  // resolvable: right (film1's B at the film's own mean activity of A, its reactions slow beside
  // its diffusion: Σ vol·(a_A − a_B) = 0 over film1)
  const m = compile(dev(1e-6, 1, 1e4)), r = solve(m, null, {});
  assert.ok(r.ok, r.reason);
  const x = m.spec.grid.x, vol = m.spec.grid.vol, s = solution(m, r.state);
  let num = 0, den = 0;
  for (let i = 0; i < x.length; i++) if (x[i] <= 1e-7 && Number.isFinite(s.mu.B[i])) { num += vol[i] * Math.exp(s.mu.A[i] / RT); den += vol[i]; }
  for (let i = 0; i < x.length; i++) if (x[i] <= 1e-7 && Number.isFinite(s.mu.B[i])) assert.ok(Math.abs(s.mu.B[i] / RT - Math.log(num / den)) < 1e-3, `B at ${x[i]}: ${s.mu.B[i] / RT} for ${Math.log(num / den)}`);
});

// The re-check of round 3 (2.0/branch-recheck3): the slow test's splits and its exact pools.
const recheck3 = async () => {
  const { compile } = await import('../src/compile.js');
  const { solve } = await import('../src/steady.js');
  const { solution } = await import('../src/readout.js');
  const { massAction } = await import('../src/constitutive.js');
  const RT = 8.31446261815324 * 298.15, sp = { D: 1e-9, mu0: 0, cRef: 1000 }, fixed = { D: 0, mu0: 0, cRef: 1000 };
  const held = (mu) => ({ V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } });
  const truthB = Math.log((Math.exp(-5) + Math.exp(-7)) / 2); // B = C = ln of A's mean activity
  return { compile, solve, solution, massAction, RT, sp, fixed, held, truthB };
};

test('a gapless spectrum still splits: twelve unrelated sealed pairs 99× apart don\'t switch the slow test off', async () => {
  // The two-slow cell (A held, A ⇌ B and A ⇌ C at 1e-24, B ⇌ C at 1, B and C sealed) beside
  // twelve pairs D_j ⇌ E_j at rest, their rates 99× apart from 1e-22 up: with splits only at
  // 100× gaps there were none, nothing was judged, and B and C were ok 0.566 RT off; at 101× refused.
  const { compile, solve, solution, RT, sp, held, truthB } = await recheck3();
  const filler = (k1, k2, step, nf) => {
    const names = ['A', 'B', 'C'], rx = [['A = B', k1], ['A = C', k1], ['B = C', k2]];
    for (let j = 0; j < nf; j++) { names.push('D' + j, 'E' + j); rx.push([`D${j} = E${j}`, k1 * step ** (j + 1)]); }
    return { T: 298.15, species: names.map((name) => ({ name, z: 0 })), materials: { film: { epsr: 10, species: Object.fromEntries(names.map((q) => [q, sp])) } },
      regions: [{ material: 'film', length: 1e-7, c0: Object.fromEntries(names.map((q) => [q, q === 'A' ? 1 : 0.5])) }],
      bulkReactions: rx.map(([equation, k]) => ({ equation, kf: { film: k } })), contacts: { left: held(-5), right: held(-7) } };
  };
  for (const step of [99, 101, 50]) {
    const model = compile(filler(1e-24, 1, step, 12)), r = solve(model, null, {});
    await refusedAlone(model, /don't come to rest together/, `step ${step}`);
    // (and solved for on a row of its own: B and C at the film's scalar balance, every filler pair where its c0 put it)
    assert.ok(r.ok, `step ${step}: ${r.reason}`);
    const { mu } = solution(model, r.state);
    for (const [n, v] of Object.entries(mu)) if (n !== 'A') for (const x of v) assert.ok(Math.abs(x / RT - (n === 'B' || n === 'C' ? truthB : Math.log(0.5 / 1000))) < 1e-8, `step ${step}: ${n} at ${x / RT}`);
  }
  // resolvable, with the fillers: right
  const m = compile(filler(1e-6, 1, 10, 5)), r = solve(m, null, {});
  assert.ok(r.ok, r.reason);
  const i = m.x.length >> 1, s = solution(m, r.state);
  assert.ok(Math.abs(s.mu.B[i] / RT - truthB) < 2e-3, `${s.mu.B[i] / RT}`);
});

test('a general pool is judged and solved for, and past the exact basis\'s size refuses, never passes unjudged (61 and 62 cells, and 300)', async () => {
  // the two-slow cell plus B ⇌ 2Z at every node (Z immobile, a record with the massAction law):
  // the fast classes join B, C and every Z into one closed pool with a 1:2 column. Past 64
  // stretches the pool was skipped in silence: ok and 0.566 RT off at 62 cells.
  const { compile, solve, solution, massAction, RT, sp, fixed, held, truthB } = await recheck3();
  const run = (cells, k1) => {
    const h = 1e-7 / cells;
    const def = { T: 298.15, species: ['A', 'B', 'C', 'Z'].map((name) => ({ name, z: 0 })), materials: { film: { epsr: 10, species: { A: sp, B: sp, C: sp, Z: fixed } } },
      regions: [{ material: 'film', length: 1e-7, c0: { A: 1, B: 0.5, C: 0.5, Z: 1000 * Math.exp(-2.5) }, grid: { hmin: h, hmax: h } }],
      bulkReactions: [['A = B', k1], ['A = C', k1], ['B = C', 1]].map(([equation, k]) => ({ equation, kf: { film: k } })), contacts: { left: held(-5), right: held(-7) } };
    const records = (recs, { grid }) => {
      const channels = [];
      for (let g = 0; g < grid.x.length; g++) channels.push({ id: `dimer@${g}`, carries: 'species', secondLaw: 'dissipative', nu: [[`eta@${g}:1`, -1], [`eta@${g}:3`, 2]], support: [[g, grid.vol[g]]], law: massAction, params: [grid.vol[g] * 1000, 1],
        inputs: [{ activities: [[`amount@${g}:1`, 1]] }, { terms: [[`eta@${g}:1`, 1], [`eta@${g}:3`, -2]], constant: 0, drive: [], refs: [] }] });
      recs.push({ id: 'dimer', unknowns: [], channels, stores: [], holds: [], ties: [] });
      return recs;
    };
    const m = compile(def, { records });
    return { m, r: solve(m, null, {}) };
  };
  for (const cells of [61, 62]) {
    const { m: slow, r } = run(cells, 1e-24);
    await refusedAlone(slow, /don't come to rest together/, `${cells} cells`);
    assert.ok(r.ok, `${cells} cells: ${r.reason}`); // (solved for with its rows weighed, at the film's scalar balance)
    assert.ok(Math.abs(solution(slow, r.state).mu.B[slow.x.length >> 1] / RT - truthB) < 1e-8, `${cells} cells: ${solution(slow, r.state).mu.B[slow.x.length >> 1] / RT}`);
    const { m, r: good } = run(cells, 1e-6);
    assert.ok(good.ok, `${cells} cells, resolvable: ${good.reason}`);
    assert.ok(Math.abs(solution(m, good.state).mu.B[m.x.length >> 1] / RT - truthB) < 1e-6);
  }
  // past the exact basis's limit (256 stretches): refused, saying so
  const { r: big } = run(300, 1e-6);
  assert.equal(big.ok, false);
  assert.match(big.reason, /beyond the slow-mode check's exact basis/);
});

test('a slow mode behind a barrier inside one stretch is found and solved for', async () => {
  // film1 | barrier | film3: B and C present in the barrier at μ° + 60 RT, so each is one stretch
  // across the device; A ⇌ B and A ⇌ C at 1e-18 in film 1 and 1 in film 3, B ⇌ C at 1. slowGroups
  // judges per stretch, and a stretch runs through the barrier, so film 1's B and C would stay at the cold
  // start's −5 RT with solve saying ok (slow-cut.js). The level by star elimination of the device's network
  // of conductances (Astra's; test/slow-cut.test.js has it for random stacks).
  const { compile, solve, solution, RT, sp, held } = await recheck3();
  const H = 60, full = { epsr: 10, species: { A: sp, B: sp, C: sp } }, c0 = { A: 1, B: 0.5, C: 0.5 }, up = { ...sp, mu0: H * RT }, cb = 0.5 * Math.exp(-H);
  const def = { T: 298.15, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })), materials: { film1: full, barrier: { epsr: 10, species: { A: sp, B: up, C: up } }, film3: full },
    regions: [{ material: 'film1', length: 1e-7, c0 }, { material: 'barrier', length: 1e-7, c0: { A: 1, B: cb, C: cb } }, { material: 'film3', length: 1e-7, c0 }], interfaces: Array(2).fill({ dipole: 0 }),
    bulkReactions: [['A = B', 1e-18, 1], ['A = C', 1e-18, 1], ['B = C', 1, 1]].map(([equation, a, b]) => ({ equation, kf: { film1: a, film3: b } })), contacts: { left: held(-5), right: held(-7) } };
  const m = compile(def), r = solve(m, null, {});
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.slowParts, 1);
  assert.ok(r.state.errorBound);
  const { mu } = solution(m, r.state);
  for (const n of ['B', 'C']) assert.ok(Math.abs(mu[n][0] / RT - -5.156203838603001) < 1e-7 && Math.abs(mu[n].at(-1) / RT - -6.274946964766303) < 1e-7, `${n} ${mu[n][0] / RT}, ${mu[n].at(-1) / RT}`);
  // both ends at −5: every level there, whatever the barrier, and no part to solve for
  const level = compile({ ...def, contacts: { left: held(-5), right: held(-5) } }), rest = solve(level, null, {});
  assert.ok(rest.ok, rest.reason);
  assert.equal(rest.diagnostics.slowParts, undefined);
  for (const v of Object.values(solution(level, rest.state).mu)) for (const x of v) assert.equal(x / RT, -5);
});
