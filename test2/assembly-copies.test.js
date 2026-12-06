// What the assembly and the step equation keep per layout (flat copies of the records, read at every
// evaluation instead of the records themselves: 2.0/speed-b) answers as the records do, and follows a
// record changed in place.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { evaluate, workspace, inputConstantsChanged } from '../src2/assemble.js';
import { linear } from '../src2/constitutive.js';
import { thinCell } from './electrode-fixtures.js';

// Pt | a redox couple in salt | Pt, each face capacitive (electrode-fixtures.js): each face's zero charge
// an input constant of a linear store (the charge homotopy's offsets: steady.js chargeHomotopy)
const cell = (zc) => thinCell(0.05, { zc, grid: { hmin: 2e-10, hmax: 5e-9, ratio: 1.2 } });
const offsets = (model) => model.layout.stores.filter((st) => st.law === linear).flatMap((st) => st.inputs.filter((x) => x.constant !== 0));
const same = (a, b, what) => {
  for (const k of ['Fhi', 'Flo', 'amount', 'rate', 'slopes', 'coefJ']) {
    for (let i = 0; i < a[k].length; i++) if (!Object.is(a[k][i], b[k][i])) assert.fail(`${what}: ${k}[${i}] ${a[k][i]} against ${b[k][i]}`);
  }
};

test('an input constant changed in place reaches the next evaluation, as a model compiled with it evaluates', () => {
  const A = compile(cell(0.1)), B = compile(cell(0.3));
  const xa = offsets(A), xb = offsets(B);
  assert.ok(xa.length >= 2 && xa.length === xb.length, `the plates' zero charges are input constants (${xa.length})`);
  const s = solve(B, null);
  assert.ok(s.ok, s.reason);
  const V = B.driveSample(), wa = workspace(A), wb = workspace(B);
  evaluate(A, s.state.u, s.state.uLo, V, wa); // (A's kernel made, at its own constants)
  evaluate(B, s.state.u, s.state.uLo, V, wb);
  assert.throws(() => same(wa, wb, 'before'), /before/, 'the two models differ before the change');
  const kept = xa.map((x) => x.constant);
  try {
    xa.forEach((x, k) => { x.constant = xb[k].constant; });
    inputConstantsChanged(A);
    evaluate(A, s.state.u, s.state.uLo, V, wa);
    same(wa, wb, 'after the change');
  } finally {
    xa.forEach((x, k) => { x.constant = kept[k]; });
    inputConstantsChanged(A);
  }
  evaluate(A, s.state.u, s.state.uLo, V, wa);
  const fresh = workspace(A), C = compile(cell(0.1));
  evaluate(C, s.state.u, s.state.uLo, V, fresh);
  same(wa, fresh, 'restored');
});

import { assemblyKernel } from '../src2/assemble.js';
import { compile as compileDevice } from '../src2/index.js';
import { internalsOf } from '../src2/api.js';
import { readFileSync } from 'node:fs';
import { pageTheory } from '../tools/demo-page.js';
test('the assembly kernel, filled by counting loops, is the arrays the pairs and flat() made, on three pages\' devices', async () => {
  // (assemble.js kernelOf as it was, word for word: the reference)
  const before = (L) => {
    const lawful = L.channels.filter((c) => c.law), records = [...lawful, ...L.stores];
    const inputs = records.flatMap((r) => r.inputs);
    const starts = (lists) => { const out = new Int32Array(lists.length + 1); lists.forEach((l, k) => { out[k + 1] = out[k] + l.length; }); return out; };
    const flat = (lists, f, Type) => Type.from(lists.flat(), f);
    const drives = inputs.map((x) => x.drive), slots = inputs.map((x) => Array.from(x.form.slots, (s, j) => [s, x.form.weights[j]]));
    const ends = L.channels.map((c) => c.ends);
    const scatterOf = (list) => list.map((st) => Array.from(st.scatter.slots, (r, k) => [r, Math.abs(st.scatter.weights[k])]));
    const J = scatterOf(L.stencils.J), Jr = scatterOf(L.stencils.Jr);
    return {
      records: records.length, law: records.map((r) => r.law), params: records.map((r) => r.params),
      store: Uint8Array.from(records, (_, k) => Number(k >= lawful.length)), index: Int32Array.from(records, (r) => r.index),
      offset: Int32Array.from(records, (r) => r.offset), inStart: starts(records.map((r) => r.inputs)), input: inputs, constant: Float64Array.from(inputs, (x) => x.constant),
      dStart: starts(drives), dT: flat(drives, ([t]) => t, Int32Array), dW: flat(drives, ([, w]) => w, Float64Array),
      sStart: starts(slots), sS: flat(slots, ([q]) => q, Int32Array), sW: flat(slots, ([, w]) => w, Float64Array),
      channels: L.channels.length, cSlot: Int32Array.from(L.channels, (c) => c.slot), cIndex: Int32Array.from(L.channels, (c) => c.index),
      cLaw: Uint8Array.from(L.channels, (c) => Number(!!c.law)), eStart: starts(ends), eRow: flat(ends, (e) => e.row, Int32Array), eW: flat(ends, (e) => -e.nu, Float64Array),
      stores: L.stores.length, stIndex: Int32Array.from(L.stores, (st) => st.index), stRow: Int32Array.from(L.stores, (st) => st.row),
      stGauss: Int32Array.from(L.stores, (st) => st.gauss), stCharge: Float64Array.from(L.stores, (st) => st.charge), stTerminal: Int32Array.from(L.stores, (st) => st.terminal),
      jStart: starts(J), jRow: flat(J, ([r]) => r, Int32Array), jW: flat(J, ([, w]) => w, Float64Array),
      jrStart: starts(Jr), jrRow: flat(Jr, ([r]) => r, Int32Array), jrW: flat(Jr, ([, w]) => w, Float64Array),
    };
  };
  const page = (name, names) => pageTheory(readFileSync(new URL(`../demos/${name}.html`, import.meta.url), 'utf8'), names);
  const J = await page('junction', ['freeJunction', 'PRESETS']), M = await page('membrane', ['cell']);
  const devices = { 'junction (zinc)': J.freeJunction(J.PRESETS.zinc), membrane: M.cell(10, 1000, 1e-5), 'thin cell': thinCell(0.05, { zc: 0.2, grid: { hmin: 2e-10, hmax: 5e-9, ratio: 1.2 } }) };
  for (const [what, def] of Object.entries(devices)) {
    const L = what === 'thin cell' ? compile(def).layout : internalsOf(compileDevice(def)).model.layout, K = assemblyKernel(L), R = before(L);
    for (const [k, v] of Object.entries(R)) {
      const w = K[k];
      if (ArrayBuffer.isView(v)) {
        assert.equal(w?.constructor, v.constructor, `${what}: ${k}'s type`);
        assert.equal(w.length, v.length, `${what}: ${k}'s length`);
        for (let i = 0; i < v.length; i++) if (!Object.is(w[i], v[i])) assert.fail(`${what}: ${k}[${i}] ${w[i]} against ${v[i]}`);
      } else if (Array.isArray(v)) assert.ok(v.length === w.length && v.every((x, i) => x === w[i]), `${what}: ${k}`);
      else assert.equal(w, v, `${what}: ${k}`);
    }
  }
});

import { stepEquation } from '../src2/step-equation.js';
import { storagePlan } from '../src2/storage.js';
import { sample } from '../src2/step-newton.js';
test('the step residual\'s balance-row sensitivity, its store terms read flat, is the walk through each store\'s inputs, to the bit', async () => {
  const J = await pageTheory(readFileSync(new URL('../demos/junction.html', import.meta.url), 'utf8'), ['freeJunction', 'PRESETS']);
  const dev = compileDevice(J.freeJunction(J.PRESETS.zinc)), model = internalsOf(dev).model, L = model.layout;
  const r1 = dev.advance({ to: 1e-6, promise: false }), r2 = dev.advance({ from: r1, to: 2.5e-6, promise: false });
  assert.ok(r1.ok && r2.ok, r1.reason ?? r2.reason);
  const at = (st) => { const p = sample(model); p.u.set(st.u); p.uLo.set(st.uLo); p.V.set(st.driveSample); evaluate(model, p.u, p.uLo, p.V, p.ws); return p; };
  const older = at(r1.state), old = at(r2.state), x = at(r2.state);
  // (a trial off the state: each potential moved a little, as Newton's would be)
  for (let k = 0; k < L.n; k++) x.u[k] += 1e-3 * Math.sin(k);
  evaluate(model, x.u, x.uLo, x.V, x.ws);
  const opts = { maxIterations: 24, stepTol: 1e-9, levelTol: 2e-14, rowTol: 2e-13, balanceTol: 1e-8 };
  const eqn = stepEquation(model, model.drive(), storagePlan(model), opts, { iterations: 0, factorizations: 0 });
  const dt = 1.5e-6, last = 1.5e-6, q = dt / last, a = 1 + q / (1 + q);
  try {
    eqn.use(old, older, dt, last);
    eqn.residual(x);
    // (the walk as residual had it: the row's h·rowJ, then each store booked on it, input by input, slot by slot)
    const ref = Float64Array.from(L.rowKind, (kind, r) => (kind === 'balance' ? dt * x.ws.rowJ[r] : NaN));
    for (const st of L.stores) {
      if (st.row < 0 || st.row >= L.n || L.rowKind[st.row] !== 'balance') continue;
      for (let k = 0; k < st.inputs.length; k++) {
        const f = st.inputs[k].form;
        for (let i = 0; i < f.slots.length; i++) ref[st.row] += a * Math.abs(x.ws.slopes[st.offset + k] * f.weights[i]);
      }
    }
    let rows = 0;
    for (let r = 0; r < L.n; r++) {
      if (L.rowKind[r] !== 'balance') continue;
      rows++;
      if (!Object.is(eqn.sensitivity[r], ref[r])) assert.fail(`${L.keys[r]}: ${eqn.sensitivity[r]} against the walk's ${ref[r]}`);
    }
    assert.ok(rows > 1000, `junction's balance rows (${rows})`);
  } finally { eqn.release(); }
});
