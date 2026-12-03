// stability on a sealed Maxwell–Stefan liquid (src2/stability.js balanceCheck, src2/storage-inertia.js
// hiddenRows): the claim's cell, Li | Li⁺X⁻ in S | Li with X⁻ exchanged at the right and at a port.
//
// - A coupled group's detailed balance is the group's: its L (∂r_a/∂A_b over the members' affinities)
//   symmetric and positive semidefinite, which the per-channel check could never see (it called the
//   cell at rest off balance for L₊₋). A planted Đ₊₋ ≠ Đ₋₊ breaks Onsager's reciprocity and fails it,
//   as does a symmetric L that isn't semidefinite (a negative Đ₊₋).
// - The dissipation form's zeros, measured on a dense reference before any fix, are the segments'
//   velocities: no algebraic row reads v (its row is its box's closure, of amounts alone), so on A's
//   null space it is free, and H has no diagonal there. The closures' derivative along a mode,
//   Σ (w/t)·(J x)_row = λ·ε̂ (the hidden constraint of an index-2 velocity), pins them; on that space
//   the (H, Q) rates at rest are the verified modes themselves.
// - The verdict is then 'stable', by the certificate, at rest and at 10 mV, its rate inside the leading
//   mode, which a kick carried by advance confirms (consistency.js's decay check).
// - With an exchanged ion that takes room, the store stays convex (the compression's share against
//   the ion's own curvature is its volume fraction), but the closures at the exchanging boxes read
//   what the contact supplies, so they pin no velocity: undecided, named. With the solvent exchanged
//   as well (one end, sealed), the store curves down along the compression ε, which the model gives no
//   energy: named in the reason, and a warning beside an 'unstable' verdict.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, lawsOf } from '../src2/steady.js';
import { stability, balanceCheck } from '../src2/stability.js';
import { steadyLinearization } from '../src2/linear-analysis.js';
import { compileOperator } from '../src2/operator.js';
import { stateFacts } from '../src2/facts.js';
import { GAS_CONSTANT } from '../src2/constants.js';
import { claimDevices } from './equilibrium-devices.js';
import { checkConsistency } from './consistency.js';

const base = claimDevices()['Maxwell–Stefan: a concentrated Li⁺ X⁻ in S, a port on X⁻'].def;
// the cell at a left voltage V, its Li⁺ taking room vLi (0: the claim's), its right contact `right`
function cell({ V = 0, vLi = 0, right } = {}) {
  const mat = base.materials.el;
  return { ...base, materials: { el: { ...mat, maxwellStefan: { ...mat.maxwellStefan, closure: { volumes: { 'Li+': vLi, 'X-': 0, S: 1e-4 } } } } },
    contacts: { ...base.contacts, left: { ...base.contacts.left, V }, ...(right && { right }) } };
}
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s }; };
const linear = (m, s) => steadyLinearization(m, s.state, { stateRtol: 1e-11, stateAtolRT: 1e-13 });
// every Maxwell–Stefan law's Đ_ab (row a, column b) set by f(Đ, a, b): the group's channels and the flow's
function plant(m, f) {
  for (const c of m.layout.channels) {
    if (c.law?.name !== 'maxwell-stefan' && c.law?.name !== 'volume-flux') continue;
    const k = c.params[1], D0 = 5 + 2 * k;
    for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) if (a !== b) c.params[D0 + a * k + b] = f(c.params[D0 + a * k + b], a, b);
  }
}

test('a coupled group\'s detailed balance: the Maxwell–Stefan cell at rest is reciprocal to rounding; a planted Đ₊₋ ≠ Đ₋₊, or an L that is symmetric but not semidefinite, fails', () => {
  const { m, s } = solved(cell());
  const rest = balanceCheck(m, linear(m, s).ws);
  assert.ok(rest.ok, rest.reason);
  // (the members' L₊₋ is 1.26e-2 each way; rounding, measured: 4e-16 of √(L_aa·L_bb), the solvent's
  // row (no member: its J is 0 in the volume frame) against the cluster's largest conductance)
  assert.ok(rest.worst < 1e-14, `worst skew ${rest.worst}`);
  assert.equal(stability(m, s.state, { modes: 2 }).diagnostics.detailedBalance, true);
  // Đ₊₋ one way only: the skew is 0.31 of the relative difference (3.1e-9 for 1e-8), past 1e-10
  for (const f of [1 + 1e-8, 1.5]) {
    const p = compile(cell());
    plant(p, (D, a, b) => (a === 0 && b === 1 ? D * f : D));
    const r = balanceCheck(p, linear(p, solve(p, null)).ws);
    assert.equal(r.ok, false, `Đ₊₋ × ${f} one way`);
    assert.match(r.reason, /ms@\d+ isn't reciprocal: .* of √\(L_aa·L_bb\) apart, past 1e-10 \(Onsager's L_ab = L_ba\)/);
  }
  // below the tolerance (a skew of 3.1e-11) it passes: what the check can't tell from rounding
  {
    const p = compile(cell());
    plant(p, (D, a, b) => (a === 0 && b === 1 ? D * (1 + 1e-10) : D));
    assert.ok(balanceCheck(p, linear(p, solve(p, null)).ws).ok);
  }
  // Đ₊₋ = −1e-11 both ways: L symmetric, its diagonal positive, its determinant negative
  {
    const p = compile(cell());
    plant(p, (D, a, b) => (a + b === 1 ? -1e-11 : D));
    const r = balanceCheck(p, linear(p, solve(p, null)).ws);
    assert.equal(r.ok, false);
    assert.match(r.reason, /L isn't positive semidefinite \(a pivot -7\.\d+e-1 of its unit diagonal\)/);
  }
  // driven, the slopes on the means are no longer rounding: not at detailed balance
  const d = solved(cell({ V: 0.01 }));
  const driven = balanceCheck(d.m, linear(d.m, d.s).ws);
  assert.equal(driven.ok, false);
  assert.match(driven.reason, /has a slope off its cluster's affinities/);
});

// A dense reference, independent of storage-inertia.js's block LDLᵀ: the operator applied to unit
// vectors, H and Q (the storing rows paired with their own slots, symmetrised) on the null space of the
// algebraic rows and the laws, and, with hidden, the closures' derivative along a mode (each closure's
// Σ (w/t)·(J x)_row, differenced between closures of one compression to cancel λ·ε̂).
function denseForms(def, { hidden }) {
  const { m, s } = solved(def), L = m.layout, n = L.n, { ws, drive } = linear(m, s);
  const plan = compileOperator({ sizes: L.sizes, border: L.border, J: L.stencils.J, M: L.stencils.M });
  const dense = (a, b) => {
    const op = plan.bind({ J: ws.coefJ, M: ws.coefM, a, b }), X = Array.from({ length: n }, () => new Float64Array(n)), e = new Float64Array(n), out = new Float64Array(n);
    for (let j = 0; j < n; j++) { e.fill(0); e[j] = 1; op.apply(e, out); for (let i = 0; i < n; i++) X[i][j] = out[i]; }
    return X;
  };
  const J = dense(1, 0), M = dense(0, 1);
  const store = (r) => L.rowKind[r] === 'balance' || L.rowKind[r] === 'terminal';
  const constraint = (r) => ['gauss', 'neutrality', 'algebraic'].includes(L.rowKind[r]);
  const vars = [];
  for (let q = 0; q < n; q++) {
    let read = store(q);
    for (let r = 0; r < n && !read; r++) read = (store(r) && (M[r][q] !== 0 || J[r][q] !== 0)) || (constraint(r) && J[r][q] !== 0);
    if (read) vars.push(q);
  }
  const cons = [];
  for (let r = 0; r < n; r++) if (constraint(r) && vars.some((v) => J[r][v] !== 0)) cons.push(vars.map((v) => J[r][v]));
  for (const law of lawsOf(m, drive, stateFacts(L, m.facts, ws).amounts, ws.amount)) {
    const row = new Map();
    for (const { store: st, weight } of law.terms) for (let k = 0; k < st.inputs.length; k++) {
      const f = st.inputs[k].form, c = weight * ws.slopes[st.offset + k];
      for (let j = 0; j < f.slots.length; j++) if (f.slots[j] < n) row.set(f.slots[j], (row.get(f.slots[j]) ?? 0) + c * f.weights[j]);
    }
    cons.push(vars.map((v) => row.get(v) ?? 0));
  }
  if (hidden) {
    const per = L.closures.filter((cl) => cl.free >= 0).map((cl) => {
      const t = cl.terms.length ? cl.terms[0][1] : 1, row = new Float64Array(n);
      for (const { store: st, w } of cl.stores) for (let j = 0; j < n; j++) row[j] += (w / t) * J[st.row][j];
      return row;
    });
    for (let a = 0; a + 1 < per.length; a++) cons.push(vars.map((v) => per[a][v] - per[a + 1][v]));
  }
  const k0 = vars.length, pairOf = (X) => vars.map((p) => vars.map((q) => ((store(p) ? X[p][q] : 0) + (store(q) ? X[q][p] : 0)) / 2));
  const Q = pairOf(M), H = pairOf(J);
  const d = vars.map((_, i) => 1 / Math.sqrt(Math.abs(Q[i][i]) || Math.abs(H[i][i]) || 1));
  for (const X of [Q, H]) for (let i = 0; i < k0; i++) for (let j = 0; j < k0; j++) X[i][j] *= d[i] * d[j];
  const C = cons.map((row) => { const r = row.map((x, j) => x * d[j]), big = Math.max(...r.map(Math.abs)) || 1; return r.map((x) => x / big); });
  // the null space: CᵀC's eigenvalues below its widest gap (measured: 1e-16 against 1e-4 or more)
  const eig = eigen(Array.from({ length: k0 }, (_, i) => Array.from({ length: k0 }, (_, j) => C.reduce((t, row) => t + row[i] * row[j], 0))));
  const top = eig[eig.length - 1].value;
  let cut = 0, widest = 0;
  for (let i = 0; i + 1 < k0; i++) if (eig[i].value < 1e-10 * top) { const g = Math.log10(Math.max(eig[i + 1].value, 1e-30 * top)) - Math.log10(Math.max(eig[i].value, 1e-30 * top)); if (g > widest) { widest = g; cut = i + 1; } }
  assert.ok(widest > 8, `the null space's gap: ${widest} decades`);
  const Z = eig.slice(0, cut).map((e) => e.vector), k = Z.length;
  const project = (X) => Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => { let t = 0; for (let i = 0; i < k0; i++) for (let j = 0; j < k0; j++) t += Z[a][i] * X[i][j] * Z[b][j]; return t; }));
  const lift = (y) => { const x = new Float64Array(k0); for (let a = 0; a < k; a++) for (let i = 0; i < k0; i++) x[i] += y[a] * Z[a][i]; return x; };
  return { m, s, keys: vars.map((v) => L.keys[v]), ZHZ: project(H), ZQZ: project(Q), lift };
}
// cyclic Jacobi: ascending eigenvalues with their vectors
function eigen(A0) {
  const n = A0.length, a = A0.map((r) => Float64Array.from(r)), v = Array.from({ length: n }, (_, i) => { const r = new Float64Array(n); r[i] = 1; return r; });
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0, diag = 0;
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) if (i === j) diag += a[i][i] * a[i][i]; else off += a[i][j] * a[i][j];
    if (!(off > 1e-32 * diag)) break;
    for (let p = 0; p < n - 1; p++) for (let q = p + 1; q < n; q++) {
      if (a[p][q] === 0) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = (th >= 0 ? 1 : -1) / (Math.abs(th) + Math.hypot(th, 1)), c = 1 / Math.hypot(t, 1), sn = t * c;
      for (let r = 0; r < n; r++) { const x = a[r][p], y = a[r][q]; a[r][p] = c * x - sn * y; a[r][q] = sn * x + c * y; }
      for (let r = 0; r < n; r++) { const x = a[p][r], y = a[q][r]; a[p][r] = c * x - sn * y; a[q][r] = sn * x + c * y; }
      for (let r = 0; r < n; r++) { const x = v[r][p], y = v[r][q]; v[r][p] = c * x - sn * y; v[r][q] = sn * x + c * y; }
    }
  }
  return a.map((r, i) => ({ value: r[i], vector: v.map((row) => row[i]) })).sort((x, y) => x.value - y.value);
}
// the (H, Q) rates on the space, H definite: 1/μ for μ the eigenvalues of H^{-1/2} Q H^{-1/2}
function rates(F) {
  const e = eigen(F.ZHZ), k = e.length, W = Array.from({ length: k }, (_, i) => e.map((x) => x.vector[i] / Math.sqrt(x.value)));
  const T = Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => { let t = 0; for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) t += W[i][a] * F.ZQZ[i][j] * W[j][b]; return t; }));
  const mu = eigen(T).map((x) => x.value), big = mu[mu.length - 1];
  return mu.filter((x) => x > 1e-12 * big).map((x) => 1 / x).sort((a, b) => a - b);
}

test('the dissipation form\'s zeros are the segments\' velocities; the closures\' hidden constraints pin them, and there the (H, Q) rates at rest are the verified modes', () => {
  // at rest, without the hidden constraints: H ≥ 0 with exactly one zero per segment (10), every one of
  // them on the velocities alone, and nothing between the zeros and the rest of the form
  const free = denseForms(cell(), { hidden: false }), e = eigen(free.ZHZ), top = e[e.length - 1].value;
  const zeros = e.filter((x) => Math.abs(x.value) <= 1e-12 * top);
  assert.equal(zeros.length, 10);
  assert.equal(e.filter((x) => x.value < -1e-12 * top).length, 0);
  assert.ok(e[10].value > 1e-5 * top, `the least positive ${e[10].value / top}`);
  for (const z of zeros) {
    const x = free.lift(z.vector);
    let on = 0, all = 0;
    x.forEach((c, i) => { all += c * c; if (free.keys[i].startsWith('vel@')) on += c * c; });
    assert.ok(on / all > 1 - 1e-9, `a zero ${(on / all).toExponential(3)} on the velocities`);
  }
  // at 10 mV the velocities' cross terms (the discrete Gibbs–Duhem residual) make them a saddle
  const drivenFree = eigen(denseForms(cell({ V: 0.01 }), { hidden: false }).ZHZ);
  assert.ok(drivenFree[0].value < -1e-3 * drivenFree[drivenFree.length - 1].value, 'negative at 10 mV');
  // with them: definite, and its rates at rest the verified modes, at 10 mV a bound below them
  for (const V of [0, 0.01]) {
    const F = denseForms(cell({ V }), { hidden: true }), h = eigen(F.ZHZ);
    assert.ok(h[0].value > 1e-5 * h[h.length - 1].value, `V ${V}: least ${h[0].value / h[h.length - 1].value}`);
    const st = stability(F.m, F.s.state, { modes: 6 }), r = rates(F);
    assert.equal(st.modes.length, 6);
    if (V === 0) st.modes.forEach((q, i) => assert.ok(Math.abs(r[i] / -q.lambda.re - 1) < 1e-8, `mode ${i}: ${r[i]} against ${-q.lambda.re}`));
    else assert.ok(r[0] < -st.modes[0].lambda.re && r[0] > 0.99 * -st.modes[0].lambda.re, `${r[0]} against ${-st.modes[0].lambda.re}`);
  }
});

test('the Maxwell–Stefan cell decides \'stable\' by the dissipation certificate, at rest and at 10 mV, inside its leading mode, which a kick carried by advance confirms', () => {
  for (const V of [0, 0.01]) {
    const { m, s } = solved(cell({ V }));
    const st = stability(m, s.state, { modes: 3 });
    assert.equal(st.verdict, 'stable', `${V}: ${st.reason}`);
    assert.ok(st.ok);
    const d = st.diagnostics.dissipation, lead = -st.modes[0].lambda.re;
    assert.ok(d.ok, d.reason);
    // (the grid's 2^(k/8) under the dense bound: 0.2102 of 0.21814 at rest, 0.1928 of 0.20765 at 10 mV)
    assert.ok(d.rate <= lead && d.rate > 0.9 * lead, `${V}: rate ${d.rate} against the leading ${lead}`);
    assert.equal(st.diagnostics.detailedBalance, V === 0);
    // the second route: the leading mode, carried by advance from a kick (consistency.js)
    const decay = checkConsistency(m, s.state, { terminal: 'left' }).checks.find((c) => c.name === 'decay vs advance');
    assert.equal(decay.pass, true, decay.note);
    assert.ok(Math.abs(decay.value - decay.reference) <= decay.tol);
    assert.ok(-decay.value >= d.rate, `advance's ${decay.value} against the certificate's −${d.rate}`);
  }
});

test('a sealed liquid exchanging an ion that takes room: its store stays convex and the certificate names the velocities its contacts leave free; exchanging the solvent too, the store curves down along the compression, said by name', () => {
  // Li⁺ of v̄ 1e-4 (a tenth of the liquid), held at both contacts: ε moves with Li's total, and against
  // Li's own curvature its share is its volume fraction, 0.1: convex
  const roomy = solved(cell({ vLi: 1e-4 }));
  const a = stability(roomy.m, roomy.s.state, { modes: 3 });
  assert.equal(a.diagnostics.storage.negative, 0);
  assert.equal(a.diagnostics.storage.compression, undefined);
  assert.equal(a.verdict, 'undecided');
  assert.match(a.diagnostics.dissipation.reason, /the closures on vel@0 and compress@0 pin no velocity in it: a species that takes room in those boxes is held by a contact/);
  assert.ok(!a.warnings.some((w) => w.code === 'stability.compression'));
  // the solvent held at the right (at its level at rest in that cell) and Li⁺ not: the end stays
  // sealed (Li⁺ takes room and isn't held), and now S's total is free, and with it ε
  const j = roomy.m.layout.slotOf.get('eta@5:2'), muS = GAS_CONSTANT * base.T * (roomy.s.state.u[j] + roomy.s.state.uLo[j]);
  const right = { V: 0, terminal: 'X-', phi: 'bulk', species: { 'X-': { type: 'equilibrium', offset: 0 }, S: { type: 'equilibrium', mu: muS } } };
  const sealed = solved(cell({ vLi: 1e-4, right }));
  const c = stability(sealed.m, sealed.s.state, { modes: 3 });
  assert.equal(c.diagnostics.storage.negative, 1);
  assert.equal(c.diagnostics.storage.compression, 1);
  // its dynamics carry it: a mode grows (+2.2e-3 s⁻¹), true of the model and not of a liquid
  assert.equal(c.verdict, 'unstable', c.reason);
  assert.ok(c.modes[0].lambda.re > 1e-3, JSON.stringify(c.modes[0].lambda));
  const w = c.warnings.find((x) => x.code === 'stability.compression');
  assert.ok(w, JSON.stringify(c.warnings));
  assert.match(w.message, /the verdict is unstable, and the stored amounts' free energy curves down in 1 direction, each along its liquid's compression ε \(held at 0, the form has none\): this model gives ε no energy/);
  assert.match(c.diagnostics.dissipation.reason, /not convex here \(1 direction\), each along its liquid's compression ε/);
});
