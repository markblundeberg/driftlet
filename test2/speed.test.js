// What the 2.0 speed work rests on (the speed build, 30 Nov): each change kept every result bit for
// bit but one, and these pin the properties that made that so.
//   - evaluate is a pure function of its sample (step-newton adopts a trial's evaluation on that);
//   - the flat assembly kernel is the records' own arithmetic, term for term (a reference walk of the
//     records, as assemble.js read them before, agrees to the bit);
//   - a diffuse layer kept in its ring is the quadrature's value exactly, and −0 is its own key;
//   - leased plans (the step equation's symbolic part, steady's plans) give the bits fresh ones
//     give, released after a refusal, and a call nested in another on the same model makes its own;
//   - the chord finish moves a state by far less than stepTol, and chordFinish: false is the old path.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { evaluate, workspace, EVALUATED, affine } from '../src2/assemble.js';
import { diffuseExcess, diffuseCharge, diffuseLayer, diffuseScratch } from '../src2/diffuse.js';
import * as fx from './slice-fixtures.js';
import { feSpec } from './electrode-fixtures.js';
import { saltCell } from './diffuse-fixtures.js';
import { axon } from './hh-fixtures.js';

const same = (a, b) => a.length === b.length && a.every((x, k) => Object.is(x, b[k]));
const devices = () => [['diode', fx.diode({ Va: 0.3 })], ['salt cell', fx.salt({ V: 0.1 })], ['Fe cell', feSpec({ I: 0 })],
  ['analytic salt cell', saltCell({ V: 0.1 })], ['axon', axon({})]];
// a state off the solution, so no row is at its fixed point
// (low words too, so a pass that dropped them would show)
function nearby(m, s, size = 1e-3) {
  return { u: Float64Array.from(s.u, (x, k) => x + size * Math.sin(1 + k)), uLo: Float64Array.from(s.uLo, (x, k) => x + 1e-3 * size * Number.EPSILON * Math.cos(k)),
    V: Float64Array.from(s.driveSample ?? m.driveSample(s.controls ?? {})) };
}

test('evaluate is a function of its sample alone: two workspaces, any order, the same bits', () => {
  for (const [name, def] of devices()) {
    const m = compile(def), s = solve(m, null, {});
    assert.ok(s.ok, `${name}: ${s.reason}`);
    const a = nearby(m, s.state), b = nearby(m, s.state, 2e-3);
    const w1 = workspace(m), w2 = workspace(m);
    evaluate(m, a.u, a.uLo, a.V, w1);
    evaluate(m, b.u, b.uLo, b.V, w2); // (another point between: nothing carries over)
    evaluate(m, a.u, a.uLo, a.V, w2);
    for (const k of EVALUATED) assert.ok(same(w1[k], w2[k]), `${name}: ${k}`);
  }
});

// the constitutive pass as assemble.js wrote it before its kernel: each record's inputs by affine()
function referenceLaws(model, u, uLo, Vhat, ws) {
  const { channels, stores } = model.layout, { acc, slopes, slope, rate, amount } = ws;
  for (const c of channels) {
    if (!c.law) continue;
    const m = c.inputs.length, x = ws.xs[m];
    for (let k = 0; k < m; k++) x[k] = affine(c.inputs[k], u, uLo, Vhat, acc);
    rate[c.index] = c.law.value(c.params, x, slope);
    for (let k = 0; k < m; k++) slopes[c.offset + k] = slope[k];
  }
  for (const st of stores) {
    const m = st.inputs.length, x = ws.xs[m];
    for (let k = 0; k < m; k++) x[k] = affine(st.inputs[k], u, uLo, Vhat, acc);
    amount[st.index] = st.law.value(st.params, x, slope);
    for (let k = 0; k < m; k++) slopes[st.offset + k] = slope[k];
  }
}

test('the flat assembly kernel is the records\' arithmetic: rates, amounts and slopes to the bit', () => {
  for (const [name, def] of devices()) {
    const m = compile(def), s = solve(m, null, {});
    const p = nearby(m, s.state), w = workspace(m), r = workspace(m);
    evaluate(m, p.u, p.uLo, p.V, w);
    referenceLaws(m, p.u, p.uLo, p.V, r);
    for (const k of ['rate', 'amount', 'slopes']) assert.ok(same(w[k], r[k]), `${name}: ${k}`);
  }
});

test('a diffuse layer kept in its ring is the quadrature\'s value exactly, and −0 is not 0', () => {
  // p = [n, i, A, B, c_ref…, z…] for Γ_i; [n, A, B, F, c_ref…, z…] for −q/F (diffuse.js)
  const n = 2, A = 3e-4, B = 0.06, F = 96485.33212, cref = [100, 100], z = [1, -1];
  const excess = (i) => [n, i, A, B, ...cref, ...z], charge = [n, A, B, F, ...cref, ...z];
  const direct = (s, zeta) => {
    const out = diffuseScratch(n);
    diffuseLayer(Float64Array.from(cref, (c, j) => c * Math.exp(zeta[j])), Float64Array.from(z), n, s, { A, B }, out);
    return out;
  };
  const points = [[0.7, [0.1, -0.2]], [-1.3, [0, 0]], [0.7, [0.1, -0.2]], [2.5, [0.3, 0.3]], [0, [0, 0]], [-0, [0, 0]], [-1.3, [0, 0]]];
  // more points than the ring keeps, interleaved, so kept and evicted layers are both read
  for (let pass = 0; pass < 2; pass++) {
    for (const [s, zeta] of [...points, ...Array.from({ length: 9 }, (_, k) => [0.1 * k, [0.01 * k, 0]]), ...points]) {
      const out = direct(s, zeta), slope = new Float64Array(3);
      for (let i = 0; i < n; i++) {
        const v = diffuseExcess.value(excess(i), Float64Array.of(zeta[i], s, zeta[1 - i]), slope);
        assert.ok(Object.is(v, out.gam[i]), `Γ_${i} at s = ${s}`);
        assert.ok(Object.is(slope[1], out.dgds[i]));
      }
      const q = diffuseCharge.value(charge, Float64Array.of(s, ...zeta), slope);
      assert.ok(Object.is(q, -out.q / F), `−q/F at s = ${Object.is(s, -0) ? '−0' : s}`);
      assert.ok(Object.is(slope[0], -out.dqds / F));
    }
  }
});

test('leased plans give the bits fresh ones give: advance and solve again on one model, after a refusal, nested', () => {
  const def = fx.diode({ Va: 0.3 });
  const fresh = () => { const m = compile(def); return { m, s: solve(m, null, {}).state }; };
  const run = (m, s) => advance(m, { ...s, time: 0 }, { V: { left: 0.32 } }, { t1: 1e-8 });
  const a = fresh(), first = run(a.m, a.s);
  assert.ok(first.ok, first.reason);
  // the same model again (its kept symbolic part), after a refused call (released in its finally)
  assert.equal(advance(a.m, { ...a.s, time: 0 }, { V: { left: 0.32 } }, { t1: 1e-8, maxAttempts: 1 }).ok, false);
  const again = run(a.m, a.s);
  const b = fresh(), other = run(b.m, b.s);
  for (const r of [again, other]) {
    assert.ok(same(r.state.u, first.state.u) && same(r.state.uLo, first.state.uLo));
    assert.equal(r.diagnostics.factorizations, first.diagnostics.factorizations);
  }
  // a call nested in another on the same model (a drive that steps the model itself) makes its own
  let inner = null;
  const nested = advance(a.m, { ...a.s, time: 0 }, (t) => { if (!inner) inner = run(a.m, a.s); return { V: { left: 0.32 } }; }, { t1: 1e-8 });
  assert.ok(nested.ok, nested.reason);
  assert.ok(inner.ok && same(inner.state.u, first.state.u));
  // steady's plans, warm and cold, twice; and a solve nested in another's damped line search (its
  // trace callback runs while the outer operator is live), which must not touch the outer's plans
  const c = compile(def), cold = solve(compile(def), null, { V: { left: 0.6 } });
  const s2 = solve(c, a.s, { V: { left: 0.4 } }), s3 = solve(compile(def), a.s, { V: { left: 0.4 } });
  assert.ok(cold.ok && s2.ok && s3.ok);
  assert.ok(same(s2.state.u, s3.state.u));
  let nestedSolve = null;
  const traced = solve(c, null, { V: { left: 0.6 } }, { trace: () => { nestedSolve ??= solve(c, a.s, { V: { left: 0.4 } }); } });
  assert.ok(nestedSolve, 'the cold solve took no damped step: the nesting was not exercised');
  assert.ok(traced.ok && same(traced.state.u, cold.state.u), 'the outer solve, with a solve nested in it');
  assert.ok(same(nestedSolve.state.u, s3.state.u), 'the nested solve');
});

test('the chord finish: a third fewer factorizations, the state within 1e-9 RT, and chordFinish: false the old path', () => {
  // (bench2's devices and steps: the diode's left contact, the salt cell's right)
  for (const [def, drive] of [[fx.diode({ Va: 0.3 }), { V: { left: 0.32 } }], [fx.salt({ V: 0.1 }), { V: { right: 0.11 } }]]) {
    const m = compile(def), s = solve(m, null, {}).state;
    const chord = advance(m, { ...s, time: 0 }, drive, { t1: 1e-7 });
    const plain = advance(m, { ...s, time: 0 }, drive, { t1: 1e-7, chordFinish: false });
    assert.ok(chord.ok && plain.ok);
    assert.ok(chord.diagnostics.chordFinishes > 0 && plain.diagnostics.chordFinishes === undefined);
    assert.ok(chord.diagnostics.factorizations < 0.8 * plain.diagnostics.factorizations);
    let du = 0;
    for (let k = 0; k < s.u.length; k++) du = Math.max(du, Math.abs((chord.state.u[k] + chord.state.uLo[k]) - (plain.state.u[k] + plain.state.uLo[k])));
    assert.ok(du < 1e-9, `the chord finish moved the state by ${du} RT`);
  }
});
