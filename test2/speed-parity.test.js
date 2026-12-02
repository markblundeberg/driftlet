// What the 2.0 speed-parity work rests on (30 Nov): each loop rewritten to the same bits, pinned against
// the form it replaced, written out here.
//   - a real store's row equilibration: each row times the power of two nearest its largest entry;
//   - the block LU's C′ = W⁻¹C, its columns taken together: luSolve's bits column by column, and a
//     column of zeros left as it was (its zeros keep their signs);
//   - driveDerivative from its kept lists: the walk over every stencil it replaced, to the bit;
//   - an unrefined solve (refine: false) is the factor's answer, which a refined solve returns as it
//     stands wherever its rows pass at its first measure: so Newton, refining only the correction it
//     stops on, gives the bits it gave wherever no correction needed refinement.
import test from 'node:test';
import assert from 'node:assert/strict';
import { Layout, Border, inversePower } from '../src2/border.js';
import { BlockTridiagonal } from '../src2/kernels/blockTridiagonal.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { evaluate, workspace, driveDerivative, assemblyWork, resetAssemblyWork } from '../src2/assemble.js';
import { compileOperator, operatorWork, resetOperatorWork } from '../src2/operator.js';
import { form } from '../src2/forms.js';
import { advance } from '../src2/advance.js';
import * as fx from './slice-fixtures.js';
import { feSpec } from './electrode-fixtures.js';
import { axon } from './hh-fixtures.js';

const same = (a, b) => a.length === b.length && a.every((x, k) => Object.is(x, b[k]));
// a deterministic generator (no Math.random: a failure must replay)
function lcg(seed) {
  let s = seed >>> 0;
  return () => ((s = (Math.imul(s, 1664525) + 1013904223) >>> 0) / 4294967296);
}

test('a real store\'s equilibration: each row times the power of two nearest its largest entry, exactly', () => {
  const rnd = lcg(7);
  for (const [sizes, promoted] of [[[3, 3, 3, 3], []], [[2, 5, 0, 4, 1], []], [[3, 3, 3, 3, 3], [4, 9]]]) {
    const total = sizes.reduce((a, b) => a + b, 0), border = 2, size = total + border;
    const L = new Layout(sizes, size, promoted), F = new Border(L, false);
    // each physical entry's place, so the reference reads rows of the physical operator
    const where = [];
    for (let r = 0; r < size; r++) for (let c = 0; c < size; c++) {
      const ri = L.index[r], ci = L.index[c], ni = L.node[ri], nc = L.node[ci];
      if (ri < L.n && ci < L.n && Math.abs(ni - nc) > 1) continue;
      where.push([r, L.dest(r, c)]);
    }
    // entries over 300 orders, signed, a fifth of them zeros; the padding no row owns (A_0, C_{n−1}) zero, as expansion leaves it
    for (const [, at] of where) F.re[at] = rnd() < 0.2 ? 0 : (rnd() - 0.5) * Math.exp(690 * (rnd() - 0.5));
    const before = Float64Array.from(F.re), scale = new Float64Array(size);
    F.equilibrate(scale);
    const big = new Float64Array(size);
    for (const [r, at] of where) big[r] = Math.max(big[r], Math.abs(before[at]));
    for (let r = 0; r < size; r++) {
      const want = big[r] > 0 ? inversePower(big[r]) : 1;
      assert.ok(Object.is(scale[r], want), `row ${r}: ${scale[r]} against ${want}`);
    }
    for (const [r, at] of where) assert.ok(Object.is(F.re[at], before[at] * scale[r]), `entry ${at} of row ${r}`);
  }
});

// luSolve, column by column, as blockTridiagonal.js wrote C′ before
function referenceColumns(lu, o, piv, p, m, C, oc, mn) {
  const out = new Float64Array(m * mn), v = new Float64Array(m);
  for (let c = 0; c < mn; c++) {
    let any = false;
    for (let r = 0; r < m; r++) if ((v[r] = C[oc + r * mn + c]) !== 0) any = true;
    if (any) {
      for (let k = 0; k < m; k++) { const j = piv[p + k]; if (j !== k) { const t = v[k]; v[k] = v[j]; v[j] = t; } }
      for (let r = 1; r < m; r++) { let s = v[r]; for (let q = 0; q < r; q++) s -= lu[o + r * m + q] * v[q]; v[r] = s; }
      for (let r = m - 1; r >= 0; r--) { let s = v[r]; for (let q = r + 1; q < m; q++) s -= lu[o + r * m + q] * v[q]; v[r] = s / lu[o + r * m + r]; }
    }
    for (let r = 0; r < m; r++) out[r * mn + c] = v[r];
  }
  return out;
}

test('the block LU\'s C′ with its columns together: luSolve\'s bits, and a zero column keeps its signed zeros', () => {
  const rnd = lcg(11);
  for (const sizes of [[4, 4, 4, 4, 4, 4], [3, 5, 2, 5, 1, 4], [6, 6, 6]]) {
    const n = sizes.length, T = new BlockTridiagonal({}, n, sizes);
    for (const a of [T.A, T.B, T.C]) for (let k = 0; k < a.length; k++) a[k] = (rnd() - 0.5) * Math.exp(20 * (rnd() - 0.5));
    // diagonal dominance kept loose, so pivoting moves rows; one block's C with a column of signed zeros
    for (let i = 0; i < n; i++) for (let r = 0; r < sizes[i]; r++) T.B[T.offB[i] + r * sizes[i] + ((r + 1) % sizes[i])] += 3;
    const zi = 1, mn = sizes[zi + 1];
    for (let r = 0; r < sizes[zi]; r++) T.C[T.offC[zi] + r * mn] = r % 2 ? -0 : 0;
    T.factor();
    for (let i = 0; i < n - 1; i++) {
      const want = referenceColumns(T._lu, T.offB[i], T._piv, T.offX[i], sizes[i], T.C, T.offC[i], sizes[i + 1]);
      const got = T._cp.subarray(T.offC[i], T.offC[i] + sizes[i] * sizes[i + 1]);
      assert.ok(same(got, want), `block ${i}`);
    }
    for (let r = 0; r < sizes[zi]; r++) assert.ok(Object.is(T._cp[T.offC[zi] + r * mn], r % 2 ? -0 : 0), `the zero column's row ${r}`);
  }
});

// the walk over every stencil driveDerivative made before its kept lists
const FAMILIES = {
  F: ['J', 'coefJ', 'JV', 'coefJV'], R: ['Jr', 'coefJr', 'JrV', 'coefJrV'], S: ['M', 'coefM', 'MV', 'coefMV'],
  SR: ['Mr', 'coefMr', 'MrV', 'coefMrV'], Q: ['Mq', 'coefMq', 'MqV', 'coefMqV'],
};
function referenceDrive(model, ws, which, t, out) {
  const S = model.layout.stencils, [a, ca, b, cb] = FAMILIES[which];
  out.fill(0);
  for (const [list, coef] of [[S[a], ws[ca]], [S[b], ws[cb]]]) {
    for (let j = 0; j < list.length; j++) {
      const d = list[j].drive;
      if (!d) continue;
      let w = 0;
      for (let k = 0; k < d.slots.length; k++) if (d.slots[k] === t) w += d.weights[k];
      if (w === 0) continue;
      const sc = list[j].scatter, c = coef[j] * w;
      for (let k = 0; k < sc.slots.length; k++) out[sc.slots[k]] += sc.weights[k] * c;
    }
  }
  return out;
}

test('driveDerivative from its kept lists: every family and terminal, the walk\'s bits', () => {
  for (const [name, def] of [['diode', fx.diode({ Va: 0.3 })], ['Fe cell', feSpec({ I: 0 })], ['axon', axon({})]]) {
    const m = compile(def), s = solve(m, null, {});
    assert.ok(s.ok, `${name}: ${s.reason}`);
    const ws = workspace(m), L = m.layout;
    evaluate(m, s.state.u, s.state.uLo, Float64Array.from(s.state.driveSample ?? m.driveSample(s.state.controls ?? {})), ws);
    const sizes = { F: L.n, S: L.n, R: L.readbacks.length, SR: L.readbacks.length, Q: m.terminals.length };
    let moved = 0;
    for (const which of Object.keys(FAMILIES)) {
      for (let t = 0; t < m.terminals.length; t++) {
        // (twice, the second from the kept list)
        for (let pass = 0; pass < 2; pass++) {
          const got = driveDerivative(m, ws, which, t, new Float64Array(sizes[which]).fill(7));
          const want = referenceDrive(m, ws, which, t, new Float64Array(sizes[which]));
          assert.ok(same(got, want), `${name}: ${which}, terminal ${t}, pass ${pass}`);
          if (pass === 0 && got.some((x) => x !== 0)) moved++;
        }
      }
    }
    assert.ok(moved > 0, `${name}: no drive derivative read anything`);
  }
});

test('an unrefined solve is the factor\'s answer: a refined solve\'s bits where its rows pass at once, nothing measured; refined from it, a fresh refined solve\'s', () => {
  const rnd = lcg(5), unit = (k) => form([k], [1]);
  // a bordered block-tridiagonal operator (blocks of 3, two border slots), entries over a few orders
  const sizes = [3, 3, 3, 3], n = 12, size = n + 2, J = [], slopes = [];
  for (let r = 0; r < size; r++) for (let c = 0; c < size; c++) {
    const near = r >= n || c >= n || Math.abs(Math.floor(r / 3) - Math.floor(c / 3)) <= 1;
    if (!near || (r !== c && rnd() < 0.3)) continue;
    J.push({ scatter: unit(r), form: unit(c) });
    slopes.push(r === c ? 4 + rnd() : (rnd() - 0.5) * Math.exp(4 * (rnd() - 0.5)));
  }
  const op = compileOperator({ sizes, border: 2, J }).bind({ J: slopes }).factor();
  const rhs = Float64Array.from({ length: size }, () => rnd() - 0.5);
  let compared = 0;
  for (const verb of ['solve', 'solveT']) {
    const a = new Float64Array(size), b = new Float64Array(size);
    const refined = op[verb](rhs, a, { rtol: 1e-13, atol: 1e-14, xtol: Infinity });
    const before = op.diagnostics.applies;
    const quick = op[verb](rhs, b, { refine: false });
    assert.equal(op.diagnostics.applies, before, `${verb}: an unrefined solve applies nothing`);
    assert.ok(quick.ok && quick.reason === 'unrefined' && Number.isNaN(quick.backward), `${verb}: ${quick.reason}`);
    if (refined.ok && refined.steps === 0) { assert.ok(same(a, b), `${verb}: the factor's answer`); compared++; }
    // refined from the answer in hand (answered): the fresh refined solve's bits and numbers
    const solves = operatorWork.solves;
    const cont = op[verb](rhs, b, { rtol: 1e-13, atol: 1e-14, xtol: Infinity, answered: true });
    assert.equal(operatorWork.solves, solves, `${verb}: one solve counted for the two calls`);
    assert.ok(same(a, b) && cont.ok === refined.ok && cont.steps === refined.steps && Object.is(cont.backward, refined.backward), `${verb}: refined from the answer in hand`);
    // (and with refinement steps: a low word asked for, which one substitution doesn't give)
    const c = new Float64Array(size), d = new Float64Array(size), cLo = new Float64Array(size), dLo = new Float64Array(size);
    const tight = op[verb](rhs, c, { rtol: 1e-17, atol: 0, xtol: Infinity, maxSteps: 3, lo: cLo });
    op[verb](rhs, d, { refine: false });
    const tight2 = op[verb](rhs, d, { rtol: 1e-17, atol: 0, xtol: Infinity, maxSteps: 3, lo: dLo, answered: true });
    assert.ok(tight.steps > 0, `${verb}: no refinement step taken`);
    assert.ok(same(c, d) && same(cLo, dLo) && tight.steps === tight2.steps && tight.reason === tight2.reason, `${verb}: refined from the answer in hand, ${tight.steps} steps`);
  }
  assert.ok(compared > 0, 'no refined solve passed at its first measure');
  // an answer beyond range is refused, as the refined solve's measure refuses it
  const tiny = compileOperator({ sizes: [1], J: [{ scatter: unit(0), form: unit(0) }] }).bind({ J: [1e-300] }).factor({ probe: false });
  assert.throws(() => tiny.solve(Float64Array.of(1e300), new Float64Array(1), { refine: false }), /overflows/);
});

test('Newton measures only the corrections it stops on: fewer measured solves than iterations', () => {
  for (const [name, def, c, step, span] of [['diode', fx.diode({ Va: 0.3 }), { V: { left: 0.3 } }, { V: { left: 0.32 } }, 1e-7],
    ['salt cell', fx.salt({ V: 0.1 }), { V: { right: 0.1 } }, { V: { right: 0.11 } }, 1e-6]]) {
    const m = compile(def), s = solve(m, null, c);
    assert.ok(s.ok, `${name}: ${s.reason}`);
    resetOperatorWork();
    const r = advance(m, { ...s.state, time: 0 }, step, { t1: span });
    assert.ok(r.ok, `${name}: ${r.reason}`);
    // (every measure is an apply: a refined solve's first and each refinement step's, the carried
    // error's back-substitution, one an accepted step, and Milne's gap through the step's factor, one
    // a step tried. Before, every correction was measured: Newton's own measures were ≥ its iterations;
    // now they are its finishing ones, under half: diode 1,526 for 4,536, salt cell 107 for 284)
    const measured = operatorWork.applies - operatorWork.refinementSteps, d = r.diagnostics;
    const newton = measured - d.accepted - (d.accepted + d.rejected);
    assert.ok(newton < d.iterations / 2, `${name}: ${newton} of Newton's measured solves for ${d.iterations} iterations`);
    assert.ok(measured >= r.diagnostics.accepted, `${name}: ${measured} measured solves for ${r.diagnostics.accepted} steps (each step's Newton refines its last)`);
  }
});

// the forward diode's step response, counted (operator and assembly work, and advance's diagnostics)
function counted(options) {
  const m = compile(fx.diode({ Va: 0.3 })), s = solve(m, null, { V: { left: 0.3 } });
  assert.ok(s.ok, s.reason);
  resetOperatorWork(); resetAssemblyWork();
  // (a budget never spent: the call at κ = √rtol from the start, no try (advance.js's head), the run these
  // counts were taken on)
  const r = advance(m, { ...s.state, time: 0 }, { V: { left: 0.32 } }, { t1: 1e-7, budgetMs: 1e9, ...options });
  assert.ok(r.ok, r.reason);
  return { d: r.diagnostics, factorizations: operatorWork.factorizations, evaluations: assemblyWork.evaluations };
}

test('the carried error\'s second perturbed state is the step before\'s first: an evaluation a step fewer', () => {
  // (under step doubling, where no predictor enters: 13.96 evaluations a step on this run before, 13.02
  // with the perturbation a power of two that repeats, so the state older + s·E_prev is last step's probe)
  const { d, evaluations } = counted({ errorEstimate: 'halves' });
  assert.ok(evaluations < 13.5 * d.accepted, `${evaluations} evaluations for ${d.accepted} steps`);
});

test('a landing reads its resolution from the step\'s own last factor: two factorizations a landing beyond the steps\'', () => {
  // (the state's λ at the landing and at its perturbed point; the resolution's matrix was a third: 64
  // factorizations beyond the iterations over 20 landings before, 43 now)
  const { d, factorizations } = counted({ record: { every: 1e-7 / 20 } });
  assert.equal(d.landingReadings, 20);
  assert.ok(factorizations - d.iterations <= 2 * d.landingReadings + 4, `${factorizations - d.iterations} factorizations beyond ${d.iterations} iterations, ${d.landingReadings} landings`);
});
test('Newton starts from Milne\'s predictor where it came closer than the linear start: fewer iterations and evaluations a step', () => {
  // (longer steps once the O(h²) current check dropped κ: 508 steps and 1,375 iterations = 2.71 it/step,
  // 2.55× less total work than the 1,607 steps and 3,506 iterations = 2.18 it/step before; from linear
  // extrapolation under the old estimate: 3.01 it/step and 7.01 eval/step)
  const { d, evaluations } = counted({});
  assert.ok(d.milne > 0.9 * d.accepted, `${d.milne} of ${d.accepted} steps judged by Milne`);
  assert.ok(d.iterations < 2.9 * d.accepted, `${d.iterations} iterations for ${d.accepted} steps`);
  assert.ok(d.iterations < 1600, `${d.iterations} total iterations`);
  assert.ok(evaluations < 6 * d.accepted, `${evaluations} evaluations for ${d.accepted} steps`);
});
