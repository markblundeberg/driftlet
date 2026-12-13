// stability's dissipation certificate (src/stability.js, dissipation; the forms in
// src/storage-inertia.js). At a finite mode (J + λM)v = 0, A v = 0 on the algebraic rows, and pairing
// each storing row with its own slot gives Re λ = −H(v)/Q(v): H the symmetric part of that pairing of
// J, Q the storage form. With Q convex and H − τQ positive definite on A's null space, every finite
// mode has Re λ ≤ −τ. Here: the biased devices that came out 'undecided' now decide, their leading
// modes unchanged and inside the bound; a second route (dense null spaces and eigenvalues) for the
// block LDLᵀ's inertia and for the premise that the storage pairing is symmetric there; a device
// built to be unstable never passes; and conserved amounts carried as the border they are.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { stability } from '../src/stability.js';
import { solution } from '../src/readout.js';
import { evaluate, workspace } from '../src/assemble.js';
import { compileOperator } from '../src/operator.js';
import { lawsOf } from '../src/steady.js';
import { stateFacts } from '../src/facts.js';
import { dissipationForms, dissipationInertia, storageInertia } from '../src/storage-inertia.js';
import { isomers, salt as plates, diode, resistor, chargedWell } from './slice-fixtures.js';
import { thyristor } from './recombination-fixtures.js';
import { FARADAY as F, GAS_CONSTANT } from '../src/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;

// light.test.js's absorber, strictly neutral (ε = 0): N_A = 1e-2 mol/m³, a gap of 20 RT, τ = 1 µs,
// an electron-selective contact on the left and a hole-selective one on the right, each 'bulk'
const NA = 1e-2, D = 1e-3, tau = 1e-6, k = 1 / (tau * NA);
function cell({ d = 50e-6, light = [], right = 0, grid = { hmin: d / 400, hmax: d / 40, ratio: 1.1 } } = {}) {
  const e = { terminal: 'e-', species: { 'e-': { type: 'equilibrium' } }, phi: 'bulk' }, h = { terminal: 'h+', species: { 'h+': { type: 'equilibrium' } }, phi: 'bulk' };
  return { T, species: [{ name: 'e-', z: -1, cRef: 1 }, { name: 'h+', z: 1, cRef: 1 }],
    materials: { abs: { epsr: 0, species: { 'e-': { D, mu0: 0 }, 'h+': { D, mu0: 20 * RT } } } },
    regions: [{ name: 'abs', material: 'abs', length: d, fixedCharge: -F * NA, c0: { 'e-': 1e-6, 'h+': NA } }],
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { abs: k } }],
    contacts: { left: { V: 0, ...e }, right: { V: right, ...h } }, light, grid };
}
// flow.test.js's NaCl between Cl⁻-reversible baths at 10 and 100 mol/m³, strictly neutral, flowing
function flowing({ v = 2e-5, Dm = 5e-10, right = 0.01, L = 1e-4 } = {}) {
  const bath = (c) => ({ terminal: 'Cl-', species: { 'Na+': { type: 'equilibrium', offset: 2 * VT * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  return { T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { w: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: L, c0: { 'Na+': Math.sqrt(1000), 'Cl-': Math.sqrt(1000) }, velocity: v, mixing: Dm }],
    contacts: { left: { V: 0, ...bath(10) }, right: { V: right, ...bath(100) } }, grid: { hmin: L / 200, hmax: L / 20, ratio: 1.2 } };
}
// geometry.test.js's KCl between concentric spheres (r₀ = 10 µm, 90 µm of it), ε 78.5
function sphere({ V = 0.002, L = 90e-6, c = 1 } = {}) {
  const held = (V) => ({ V, terminal: 'K+', species: { 'K+': { type: 'equilibrium', offset: VT * Math.log(c / 1000) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(c / 1000) } }, phi: 'bulk' });
  return { T, geometry: { type: 'spherical', r0: 10e-6 }, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 78.5, species: { 'K+': { D: 2e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } },
    regions: [{ material: 'water', length: L, c0: { 'K+': c, 'Cl-': c } }],
    contacts: { left: held(V), right: held(0) }, grid: { hmin: L / 300, hmax: L / 30, ratio: 1.2 } };
}
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s }; };

test('the biased devices that came out undecided decide \'stable\', each by the dissipation certificate, their leading modes inside its bound', () => {
  const ni2 = Math.exp(-20), p0 = NA / 2 + Math.sqrt((NA * NA) / 4 + ni2), n0 = ni2 / p0;
  const cases = [
    ['the lit cell at 20 mV', cell({ light: [{ name: 'sun', material: 'abs', flux: 1e-4, alpha: 3e4 }], right: 0.02 }), -(k * (n0 + p0) + D * (Math.PI / (2 * 50e-6)) ** 2)],
    ['the dark cell at 20 mV', cell({ right: 0.02 })],
    ['the dark cell at 0.5 V forward', cell({ right: 0.5 })],
    ['the flowing salt at 10 mV', flowing()],
    ['the spherical salt cell at 2 mV', sphere()],
  ];
  for (const [label, def, slowest] of cases) {
    const { m, s } = solved(def);
    const st = stability(m, s.state, { modes: 4 });
    assert.equal(st.verdict, 'stable', `${label}: ${st.reason}`);
    assert.ok(st.ok, `${label}: ${st.reason}`);
    const d = st.diagnostics.dissipation;
    assert.ok(d?.ok && d.rate > 0, `${label}: ${JSON.stringify(d)}`);
    assert.equal(st.diagnostics.detailedBalance, false, `${label}: not at detailed balance (the old shortcut)`);
    // every verified mode inside the bound, and the bound not far inside the leading mode (H's
    // slowest rate is the leading mode's at balance, and a small drive skews it little)
    for (const q of st.modes) assert.ok(q.lambda.re <= -d.rate + 10 * q.error, `${label}: ${q.lambda.re} against the bound −${d.rate}`);
    assert.ok(d.rate > 0.5 * -st.modes[0].lambda.re, `${label}: bound ${d.rate} against the leading ${st.modes[0].lambda.re}`);
    if (slowest) assert.ok(Math.abs(st.modes[0].lambda.re / slowest - 1) < 1e-3, `${label}: slowest ${st.modes[0].lambda.re} vs ${slowest}`);
  }
});

test('the spherical cell at 0.6 V, past what the form can certify: undecided, naming each certificate, and the contour count decides it', () => {
  const { m, s } = solved(sphere({ V: 0.6 }));
  const st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'undecided');
  assert.equal(st.diagnostics.dissipation.ok, false);
  assert.match(st.reason, /Not decided: the mode count is incomplete \(\d+ of at most 92 finite modes verified\); the dissipation certificate failed: the dissipation form has \d directions where the drive's skew outweighs the dissipation; contour: true would count/);
  const counted = stability(m, s.state, { modes: 2, contour: true });
  assert.equal(counted.verdict, 'stable', counted.reason);
  assert.equal(counted.diagnostics.contour.unstable, 0);
});

// A negative differential resistance held at a voltage across its fold: the thyristor's middle leg.
// Traced in current the S has no fold (thyristor.test.js), so a held current on (0.0716, 1.25) A/m²
// is a point of the middle leg; held at that point's voltage, one real mode grows.
function ndr(I, scale = 2) {
  const mi = compile(thyristor({ scale, drive: { I } })), si = solve(mi, null);
  assert.ok(si.ok, si.reason);
  const V = solution(mi, si.state).terminals.left.V, mv = compile(thyristor({ scale, drive: { V } }));
  const base = solve(mv, null).state, u = Float64Array.from(base.u);
  for (let r = 0; r < mv.layout.n; r++) {
    const j = mi.layout.slotOf.get(mv.layout.keys[r]);
    if (j !== undefined) u[r] = si.state.u[j] + si.state.uLo[j];
  }
  const sv = solve(mv, { ...base, u, uLo: new Float64Array(mv.layout.n), status: 'start' }, { V: { left: V } });
  assert.ok(sv.ok, sv.reason);
  assert.ok(Math.abs(solution(mv, sv.state).terminals.left.current / I - 1) < 1e-6, 'held at the voltage, the same point of the middle leg');
  return { m: mv, s: sv };
}

test('a device built to be unstable never passes: the thyristor\'s middle leg held at a voltage is found unstable, its form indefinite, and a search that misses the mode is undecided', () => {
  const { m, s } = ndr(0.3);
  const st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'unstable', st.reason);
  assert.ok(st.modes[0].lambda.re > 1e3 && st.modes[0].lambda.im === 0, JSON.stringify(st.modes[0].lambda));
  assert.equal(st.diagnostics.dissipation.ok, false);
  assert.ok(st.diagnostics.dissipation.negative >= 1, JSON.stringify(st.diagnostics.dissipation));
  // a search on a far shift misses the growing mode: only the form stands between it and 'stable'
  const blind = stability(m, s.state, { modes: 1, shifts: [-1e12] });
  assert.ok(blind.modes.every((q) => q.lambda.re < 0), 'the shift sees only decaying modes');
  assert.equal(blind.verdict, 'undecided', blind.reason);
  assert.match(blind.reason, /the dissipation certificate failed/);
});

// --- a second route: dense null spaces and eigenvalues on small devices ---
function dense(m, ws) {
  const L = m.layout, plan = compileOperator({ sizes: L.sizes, border: L.border, J: L.stencils.J, M: L.stencils.M });
  // (with unknowns outside the node blocks, a sealed liquid's compression: the operator applied to
  // each unit vector, its border included)
  if (L.border > 0) {
    const of = (a, b) => {
      const op = plan.bind({ J: ws.coefJ, M: ws.coefM, a, b }), X = Array.from({ length: L.n }, () => new Float64Array(L.n)), e = new Float64Array(L.n), out = new Float64Array(L.n);
      for (let j = 0; j < L.n; j++) { e.fill(0); e[j] = 1; op.apply(e, out); for (let i = 0; i < L.n; i++) X[i][j] = out[i]; }
      return X;
    };
    return { J: of(1, 0), M: of(0, 1) };
  }
  const of = (a, b) => {
    const A = plan.bind({ J: ws.coefJ, M: ws.coefM, a, b }).expand().A, X = Array.from({ length: L.n }, () => new Float64Array(L.n));
    const { sizes, offA, offB, offC, offX } = A;
    for (let i = 0; i < A.n; i++) for (const [j, V, off] of [[i - 1, A.A, offA], [i, A.B, offB], [i + 1, A.C, offC]]) {
      if (j < 0 || j >= A.n) continue;
      for (let r = 0; r < sizes[i]; r++) for (let c = 0; c < sizes[j]; c++) X[offX[i] + r][offX[j] + c] = V[off[i] + r * sizes[j] + c];
    }
    return X;
  };
  return { J: of(1, 0), M: of(0, 1) };
}
// an orthonormal basis of {x : C x = 0}: Householder QR of Cᵀ with column pivoting (backward stable,
// so ‖C Z‖ is rounding of ‖C‖), the rank where the pivots fall below 1e-12 of the first
function nullBasis(C, n) {
  const p = C.length, A = Array.from({ length: n }, (_, i) => Float64Array.from(C, (row) => row[i])), V = [];
  const norms = Array.from({ length: p }, (_, j) => { let t = 0; for (let i = 0; i < n; i++) t += A[i][j] * A[i][j]; return t; });
  let rank = 0, first = 0;
  for (let k = 0; k < Math.min(n, p); k++) {
    let best = k;
    for (let j = k; j < p; j++) if (norms[j] > norms[best]) best = j;
    for (let i = 0; i < n; i++) [A[i][k], A[i][best]] = [A[i][best], A[i][k]];
    [norms[k], norms[best]] = [norms[best], norms[k]];
    let alpha = 0;
    for (let i = k; i < n; i++) alpha += A[i][k] * A[i][k];
    alpha = Math.sqrt(alpha);
    if (k === 0) first = alpha;
    if (!(alpha > 1e-12 * first)) break;
    const v = new Float64Array(n), sign = A[k][k] >= 0 ? 1 : -1;
    for (let i = k; i < n; i++) v[i] = A[i][k];
    v[k] += sign * alpha;
    let vv = 0;
    for (let i = k; i < n; i++) vv += v[i] * v[i];
    for (let j = k; j < p; j++) {
      let t = 0;
      for (let i = k; i < n; i++) t += v[i] * A[i][j];
      t = (2 * t) / vv;
      for (let i = k; i < n; i++) A[i][j] -= t * v[i];
    }
    for (let j = k + 1; j < p; j++) norms[j] -= A[k][j] * A[k][j];
    V.push({ v, vv, k });
    rank++;
  }
  // Q's trailing columns: H_0 ⋯ H_{r−1} e_i for i ≥ rank
  const Z = [];
  for (let c = rank; c < n; c++) {
    const z = new Float64Array(n);
    z[c] = 1;
    for (let q = V.length - 1; q >= 0; q--) {
      const { v, vv, k } = V[q];
      let t = 0;
      for (let i = k; i < n; i++) t += v[i] * z[i];
      t = (2 * t) / vv;
      for (let i = k; i < n; i++) z[i] -= t * v[i];
    }
    Z.push(z);
  }
  return Z;
}
// eigenvalues of a small symmetric matrix (cyclic Jacobi), and with vectors: eigen(S).vectors[k] is the kth's
function eigen(S) {
  const m = S.length, a = S.map((r) => Float64Array.from(r)), v = Array.from({ length: m }, (_, i) => Float64Array.from({ length: m }, (_, j) => (i === j ? 1 : 0)));
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0;
    for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) off += a[i][j] * a[i][j];
    if (off < 1e-30) break;
    for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) {
      if (a[p][q] === 0) continue;
      const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(theta || 1) / (Math.abs(theta) + Math.hypot(1, theta));
      const c = 1 / Math.hypot(1, t), s = t * c;
      for (let k = 0; k < m; k++) { const kp = a[k][p], kq = a[k][q]; a[k][p] = c * kp - s * kq; a[k][q] = s * kp + c * kq; }
      for (let k = 0; k < m; k++) { const pk = a[p][k], qk = a[q][k]; a[p][k] = c * pk - s * qk; a[q][k] = s * pk + c * qk; }
      for (let k = 0; k < m; k++) { const kp = v[k][p], kq = v[k][q]; v[k][p] = c * kp - s * kq; v[k][q] = s * kp + c * kq; }
    }
  }
  return { values: a.map((r, i) => r[i]), vectors: Array.from({ length: m }, (_, k) => Float64Array.from({ length: m }, (_, i) => v[i][k])) };
}
const eigenvalues = (S) => eigen(S).values;
// the skew part's size against the symmetric part, scale-free: κ = ‖Q^{-1/2} S Q^{-1/2}‖₂ on Q's range
// (the error a complex mode's Re λ = −H/Q makes is about κ·|Im λ|). Not max|S|/max|Q|, which a large
// entry of Q elsewhere hides: on the folded Fe cell it read 1.5e-8 where κ is 3e-2.
function kappa(Q, S, cut = 1e-9) {
  const { values, vectors } = eigen(Q), top = Math.max(...values);
  const R = vectors.map((u, k) => (values[k] > cut * top ? u.map((x) => x / Math.sqrt(values[k])) : null)).filter(Boolean);
  const T = R.map((a) => R.map((b) => { let t = 0; for (let i = 0; i < a.length; i++) for (let j = 0; j < a.length; j++) t += a[i] * S[i][j] * b[j]; return t; }));
  const TT = T.map((_, i) => T.map((_, j) => { let t = 0; for (let k = 0; k < T.length; k++) t += T[k][i] * T[k][j]; return t; }));
  return Math.sqrt(Math.max(0, ...eigenvalues(TT)));
}
// the forms on the constraint space, dense: Zᵀ(H − τQ)Z with its eigenvalues, and the skew part of the
// storage pairing there against its symmetric part (κ). folded: pair a terminal's row as built, its
// conductor's folded rows in it (the default unfolds them, as the certificate does: a second route,
// row combinations of the dense matrices)
function denseForms(m, s, { laws = false, tau = 0, folded = false } = {}) {
  const L = m.layout, n = L.n, ws = evaluate(m, s.state.u, s.state.uLo, s.state.driveSample, workspace(m));
  const { J, M } = dense(m, ws);
  const store = (r) => L.rowKind[r] === 'balance' || L.rowKind[r] === 'terminal';
  const C = [...Array(n).keys()].filter((r) => ['gauss', 'neutrality', 'algebraic'].includes(L.rowKind[r])).map((r) => J[r]);
  const lawList = laws ? lawsOf(m, m.drive(), stateFacts(L, m.facts, ws).amounts, ws.amount) : [];
  for (const law of lawList) {
    const g = new Float64Array(n);
    for (const { store: st, weight } of law.terms) for (let q = 0; q < st.inputs.length; q++) {
      const f = st.inputs[q].form;
      for (let j = 0; j < f.slots.length; j++) if (f.slots[j] < n) g[f.slots[j]] += weight * ws.slopes[st.offset + q] * f.weights[j];
    }
    C.push(g);
  }
  // scale each column (a congruence: the inertia is the same) so carriers decades apart weigh alike
  const d = Array.from({ length: n }, (_, i) => { let big = 0; for (let r = 0; r < n; r++) big = Math.max(big, Math.abs(J[r][i]), Math.abs(J[i][r])); return big > 0 ? 1 / Math.sqrt(big) : 1; });
  // the pairing's rows: a terminal's less w × each folded row that stores
  const PJ = J.map((r) => Float64Array.from(r)), PM = M.map((r) => Float64Array.from(r));
  if (!folded) (L.terminalFold ?? []).forEach((fold, t) => {
    const ts = L.terminalSlot[t];
    for (const [k, w] of fold) if (ts >= 0 && M[k].some((v) => v !== 0)) for (let j = 0; j < n; j++) { PJ[ts][j] -= w * J[k][j]; PM[ts][j] -= w * M[k][j]; }
  });
  const pair = (X, i, j) => ((store(i) ? X[i][j] : 0) + (store(j) ? X[j][i] : 0)) / 2 * d[i] * d[j];
  const Z = nullBasis(C.map((r) => r.map((v, j) => v * d[j])), n);
  const project = (f) => {
    const X = Array.from({ length: n }, (_, i) => Float64Array.from({ length: n }, (_, j) => f(i, j)));
    const XZ = Z.map((b) => Float64Array.from({ length: n }, (_, i) => { let t = 0; for (let j = 0; j < n; j++) t += X[i][j] * b[j]; return t; }));
    return Z.map((a) => XZ.map((xb) => { let t = 0; for (let i = 0; i < n; i++) t += a[i] * xb[i]; return t; }));
  };
  const H = project((i, j) => pair(PJ, i, j) - tau * pair(PM, i, j));
  const Q = project((i, j) => pair(PM, i, j));
  const S = project((i, j) => ((store(i) ? PM[i][j] : 0) - (store(j) ? PM[j][i] : 0)) / 2 * d[i] * d[j]);
  const h = eigenvalues(H), big = Math.max(...h.map(Math.abs)), q = eigenvalues(Q), qbig = Math.max(...q.map(Math.abs));
  return { h, big, negative: h.filter((e) => e < -1e-13 * big).length, zero: h.filter((e) => Math.abs(e) <= 1e-13 * big).length,
    curvesDown: q.filter((e) => e < -1e-11 * qbig).length, flat: q.filter((e) => Math.abs(e) <= 1e-11 * qbig).length, q: q.slice().sort((x, y) => Math.abs(x) - Math.abs(y)).map((e) => e / qbig), kappa: kappa(Q, S),
    entries: Math.max(...S.flat().map(Math.abs)) / Math.max(...Q.flat().map(Math.abs)), lawList, ws };
}
const blockForms = (m, ws, lawList, tau = 0, margin = 0) => dissipationInertia(dissipationForms(m, ws, {}, lawList), tau, margin);

test('the block LDLᵀ\'s inertia against dense eigenvalues on the null space, and the storage pairing symmetric there (the premise)', () => {
  const small = { hmin: 50e-6 / 12, hmax: 50e-6 / 12 };
  const cases = [
    ['the dark cell at 20 mV (ε = 0)', solved(cell({ right: 0.02, grid: small })), 0, 0],
    ['the flowing salt (ε = 0, flow)', solved({ ...flowing(), grid: { hmin: 1e-4 / 12, hmax: 1e-4 / 12 } }), 0, 0],
    ['the sphere at 2 mV (ε > 0)', solved({ ...sphere(), grid: { hmin: 90e-6 / 10, hmax: 90e-6 / 10 } }), 0, 0],
    ['a resistor at 0.5 V', solved({ ...resistor({ V: 0.5 }), grid: { minCells: 10 } }), 0, 0],
    ['a diode at 0.4 V (its face)', solved({ ...diode({ Va: 0.4 }), grid: { minCells: 6 } }), 0, 0],
    ['the charged well at 0.2 V (faces)', solved({ ...chargedWell(12), grid: { minCells: 6 } }), 0, 0],
    ['the thyristor\'s middle leg held at a voltage (coarse)', ndr(0.3, 32), 1, 0],
  ];
  for (const [label, { m, s }, negative, zero] of cases) {
    const f = denseForms(m, s);
    assert.ok(f.kappa <= 1e-6, `${label}: the storage pairing's skew part on the null space, κ = ${f.kappa}`);
    const b = blockForms(m, f.ws, []);
    assert.ok(b.ok, `${label}: ${b.reason}`);
    assert.deepEqual([b.negative, b.zero], [f.negative, f.zero], `${label}: block ${b.negative}/${b.zero} vs dense ${f.negative}/${f.zero} (dense eigenvalues ${f.h.slice().sort((x, y) => x - y).slice(0, 3)})`);
    assert.deepEqual([b.negative, b.zero], [negative, zero], label);
  }
});

test('the shift: past the bound the form turns indefinite in both routes, and the bound sits below the leading mode', () => {
  const { m, s } = solved(cell({ right: 0.02, grid: { hmin: 50e-6 / 12, hmax: 50e-6 / 12 } }));
  const st = stability(m, s.state, { modes: 1 });
  assert.equal(st.verdict, 'stable', st.reason);
  const { rate } = st.diagnostics.dissipation, lead = -st.modes[0].lambda.re;
  for (const [tau, indefinite] of [[0.99 * rate, false], [1.2 * lead, true], [2 * lead, true]]) {
    const f = denseForms(m, s, { tau }), b = blockForms(m, f.ws, [], tau);
    assert.equal(b.negative + b.zero > 0, indefinite, `τ ${tau}: block ${b.negative}/${b.zero}`);
    assert.equal(f.negative + f.zero > 0, indefinite, `τ ${tau}: dense ${f.negative}/${f.zero}`);
  }
});

test('conserved amounts: a closed device\'s form has a zero per law without its border, none with it, and the same signs at any shift, in both routes', () => {
  for (const [label, def] of [['closed isomers', { ...isomers({ V: 0 }), grid: { minCells: 8 } }], ['the blocking salt', { ...plates({ V: 0.1 }), grid: { minCells: 8 } }]]) {
    const { m, s } = solved(def);
    const without = denseForms(m, s), withLaws = denseForms(m, s, { laws: true });
    assert.ok(withLaws.lawList.length >= 1, label);
    const b0 = blockForms(m, without.ws, []), b1 = blockForms(m, without.ws, withLaws.lawList);
    assert.ok(b0.ok && b1.ok, `${label}: ${b0.reason ?? b1.reason}`);
    assert.equal(without.negative, 0, label);
    assert.ok(without.zero >= 1, `${label}: dense, without its laws, ${without.zero} zeros`);
    assert.deepEqual([b0.negative, b0.zero], [without.negative, without.zero], `${label}: without the border`);
    assert.deepEqual([withLaws.negative, withLaws.zero], [0, 0], `${label}: dense, with its laws`);
    assert.deepEqual([b1.negative, b1.zero], [0, 0], `${label}: with the border`);
    // and shifted past the slowest rates, where the border's own Schur block decides some signs
    const lead = -stability(m, s.state, { modes: 1 }).modes[0].lambda.re;
    for (const tau of [0.5 * lead, 3 * lead, 30 * lead]) {
      const f = denseForms(m, s, { laws: true, tau }), b = blockForms(m, f.ws, f.lawList, tau);
      assert.deepEqual([b.negative, b.zero], [f.negative, f.zero], `${label} at τ ${tau}: block ${b.negative}/${b.zero} vs dense ${f.negative}/${f.zero}`);
    }
  }
});

test('a form definite only within its rounding is a refusal that says so: Auger alone in a closed p slab (0.1 s⁻¹ beside a 1e10 s⁻¹ relaxation), and a thyristor\'s on state', async () => {
  const { slab, rx } = await import('./recombination-fixtures.js');
  const { perCm3 } = await import('./slice-fixtures.js');
  const { m, s } = solved(slab({ ND: perCm3(-1e15), reactions: [rx.auger()] }).def);
  const st = stability(m, s.state, { modes: 1 });
  assert.notEqual(st.verdict, 'stable');
  assert.notEqual(st.verdict, 'unstable');
  assert.match(st.reason, /the dissipation form is definite only within its rounding/);
  // and off balance: the thyristor's on state held at 10 A/m², its form definite by less than 1e-8 of
  // its scale (at 1e-12 of it, not at 1e-10), is no certificate
  const on = solved(thyristor({ scale: 2, drive: { I: 10 } }));
  const ston = stability(on.m, on.s.state, { modes: 1 });
  assert.equal(ston.verdict, 'undecided', ston.reason);
  assert.match(ston.reason, /the dissipation form is definite only within its rounding/);
});

test('nearly dependent constraint rows (the thin cell\'s, 7e-7 in the scaled variables): the form is decided by its own factorization\'s count, which no rank can move, and dense eigenvalues agree wherever it passes', async () => {
  // The cold review's F2: thinCell(0.1) was refused with "1 direction … and -1 where nothing
  // dissipates": n₋(K) − n₋(K₀) differenced two factorizations that classified one near-dependent
  // constraint pivot differently (K₀'s −σ² at −1.4e-11 a zero, K's resolved); the mirror image would
  // have cancelled a real negative direction. The count is now n₋(K) + n₀(K) − m from K alone; K₀
  // only splits a failure into negatives and zeros, and only when it resolves its constraint pivots.
  const { thinCell } = await import('./electrode-fixtures.js');
  const family = [[0.1, 5e-11, 5e-9], [-0.1, 2e-11, 5e-9], [0.3, 2e-10, 5e-9], [-0.3, 2e-11, 5e-9]];
  for (const [V, hmin, hmax] of family) {
    const label = `thinCell(${V}), hmin ${hmin}`, { m, s } = solved(thinCell(V, { grid: { hmin, hmax, ratio: 1.3 } }));
    const f = denseForms(m, s, { laws: true }), forms = dissipationForms(m, f.ws, {}, f.lawList);
    const at = dissipationInertia(forms, 0, 1e-8), bare = dissipationInertia(forms, 0);
    assert.ok(at.ok && bare.ok, `${label}: ${at.reason ?? bare.reason}`);
    assert.ok(at.nonpositive >= 0 && bare.nonpositive <= at.nonpositive, `${label}: ${at.nonpositive}, ${bare.nonpositive}`);
    if (bare.zero !== undefined) assert.ok(bare.negative >= 0 && bare.zero >= 0 && bare.negative + bare.zero === bare.nonpositive, `${label}: split ${bare.negative}/${bare.zero}`);
    // where it passes, the form is positive definite on the null space by the dense route too
    if (at.nonpositive === 0) assert.ok(Math.min(...f.h) > 0, `${label}: passed, dense minimum ${Math.min(...f.h)} of ${f.big}`);
    const st = stability(m, s.state, { modes: 1 }), d = st.diagnostics.dissipation;
    if (at.nonpositive === 0) {
      assert.equal(st.verdict, 'stable', `${label}: ${st.reason}`);
      assert.ok(d.ok && st.modes[0].lambda.re <= -d.rate, `${label}: ${st.modes[0].lambda.re} against −${d.rate}`);
    } else assert.match(st.reason, /definite only within its rounding/, label);
  }
  // the review's case: K₀ loses the pivot that K resolves, so it gives no split, and the form passes
  const { m, s } = solved(thinCell(0.1, { grid: { hmin: 5e-11, hmax: 5e-9, ratio: 1.3 } }));
  const ws = evaluate(m, s.state.u, s.state.uLo, s.state.driveSample, workspace(m));
  const b = dissipationInertia(dissipationForms(m, ws, {}, lawsOf(m, m.drive(), stateFacts(m.layout, m.facts, ws).amounts, ws.amount)), 0);
  assert.deepEqual([b.nonpositive, b.negative, b.zero], [0, undefined, undefined]);
});

test('a conductor-backed terminal at a held current: its row is paired unfolded, so the store is convex and its pairing symmetric, which κ measures and max|S|/max|Q| could not', async () => {
  // The cold review's F1: behind a conductor the terminal's row has the metal carrier's balance at
  // the face folded in (layout.js terminalRows), so pairing it with V̂ paired the face's electron store
  // with V̂, which stores nothing: the storage form had a negative direction on a convex device, and
  // the certificate said "the stored amounts' free energy is not convex here". The Fe³⁺/Fe²⁺ cell at a
  // held current, on a coarse grid
  const { feSpec } = await import('./electrode-fixtures.js');
  for (const I of [-30, 0]) {
    const def = feSpec({ I });
    def.grid = { hmin: 2e-9, hmax: 4e-7, ratio: 1.5 };
    const { m, s } = solved(def), label = `I = ${I} A/m²`;
    assert.ok(m.layout.terminalFold.some((f) => f.length > 0), `${label}: a folded row`);
    const unfolded = denseForms(m, s, { laws: true }), folded = denseForms(m, s, { laws: true, folded: true });
    assert.equal(unfolded.curvesDown, 0, `${label}: unfolded, the store is convex`);
    assert.ok(unfolded.kappa <= 1e-6, `${label}: unfolded, κ = ${unfolded.kappa}`);
    assert.ok(folded.curvesDown >= 1 && folded.kappa > 1e-5, `${label}: folded, ${folded.curvesDown} negative, κ = ${folded.kappa}`);
    assert.ok(folded.entries < 1e-6, `${label}: the entrywise measure doesn't see it (${folded.entries})`);
    const st = stability(m, s.state, { modes: 1 });
    assert.deepEqual([st.diagnostics.storage.ok, st.diagnostics.storage.negative], [true, 0], `${label}: ${JSON.stringify(st.diagnostics.storage)}`);
    assert.doesNotMatch(st.reason ?? '', /not convex/, label);
    // (the form doesn't certify it: the metal's ohmic link to the terminal is 1e10 times the face's reaction,
    // so its last pivot block, V̂'s, is resolved only to rounding. With V̂ held it does, and the count at the
    // terminal decides: stability-nyquist.js)
    if (I) {
      assert.match(st.diagnostics.dissipation.reason, /^the dissipation form has 1 where it is zero to within its rounding/, label);
      assert.deepEqual([st.verdict, st.diagnostics.nyquist.unstable], ['stable', 0], label);
    }
  }
});

// --- native instabilities, through the shipped gate (the builder's switch and Brusselator were
// compiled with { records }, so model.native was false and the certificate refused them unseen) ---
const blinded = (m, s) => stability(m, s.state, { modes: 1, shifts: [-1e7] });

test('Schlögl\'s cubic autocatalysis, native: the middle root grows and its form is indefinite, down to a growth of 1e-2 s⁻¹ beside its fold; a search that misses it is undecided; the outer roots certify', async () => {
  const { schlogl, schloglRoots } = await import('./instability-fixtures.js');
  const roots = schloglRoots(1);
  assert.equal(roots.length, 3);
  for (const [k, x] of roots.entries()) {
    const { m, s, at } = schlogl(1, x), st = stability(m, s.state, { modes: 2 }), d = st.diagnostics.dissipation;
    assert.ok(m.native, 'native');
    assert.ok(at('X').every((v) => Math.abs(v / x - 1) < 1e-2), `root ${x}: ${at('X')}`);
    if (k === 1) {
      assert.equal(st.verdict, 'unstable', st.reason);
      assert.ok(st.modes[0].lambda.re > 0.5, `${st.modes[0].lambda.re}`);
      assert.ok(!d.ok && d.negative >= 1, JSON.stringify(d));
      const blind = blinded(m, s);
      assert.equal(blind.verdict, 'undecided', blind.reason);
      assert.match(blind.reason, /the dissipation certificate failed/);
    } else {
      assert.equal(st.verdict, 'stable', st.reason);
      assert.ok(d.ok && st.modes[0].lambda.re <= -d.rate, `root ${x}: ${st.modes[0].lambda.re} against −${d.rate}`);
    }
  }
  // beside the fold where the middle and upper roots merge (b* = (x*³ − 6x*² + 11x*)/6, x* = 2 + 1/√3),
  // at 1e-4 of the way to b = 1: the middle root grows at about 1.4e-2 s⁻¹ beside rates of 1e4 and up
  const xs = 2 + 1 / Math.sqrt(3), bs = (xs * xs * xs - 6 * xs * xs + 11 * xs) / 6, b = bs + 1e-4 * (1 - bs);
  const { m, s } = schlogl(b, schloglRoots(b)[1]), st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'unstable', st.reason);
  assert.ok(st.modes[0].lambda.re > 5e-3 && st.modes[0].lambda.re < 5e-2, `${st.modes[0].lambda.re}`);
  assert.equal(st.diagnostics.dissipation.ok, false);
  assert.equal(blinded(m, s).verdict, 'undecided');
});

test('a native Hopf, the Brusselator through an intermediate: past b = 1 + a² a complex pair grows, found and never certified; before it the pair decays and the form is still indefinite (sufficient, not necessary)', async () => {
  const { brusselator } = await import('./instability-fixtures.js');
  for (const b of [1.9, 2.1]) {
    const { m, s, at } = brusselator(b), st = stability(m, s.state, { modes: 2 }), d = st.diagnostics.dissipation;
    assert.ok(m.native && at('X').every((v) => Math.abs(v - 1) < 1e-3), `b ${b}: x ${at('X')}`);
    const [q] = st.modes, ode = (b - 2) / 2;
    // the ODE's pair (b − 2)/2 ± i·√(1 − ((b − 2)/2)²), shifted by W's finite speed
    assert.ok(Math.abs(q.lambda.re - ode) < 0.01 && Math.abs(Math.abs(q.lambda.im) / Math.sqrt(1 - ode * ode) - 1) < 0.01, `b ${b}: ${q.lambda.re} ± ${q.lambda.im}i`);
    assert.equal(st.verdict, b > 2 ? 'unstable' : 'undecided', st.reason);
    assert.ok(!d.ok && d.negative >= 1, `b ${b}: ${JSON.stringify(d)}`);
    assert.equal(blinded(m, s).verdict, 'undecided', `b ${b}`);
  }
});

test('an S-shaped NDR behind a load: the thyristor\'s middle leg through R < |r_d| grows; the form is indefinite at every load, so a growth the search can\'t see (R = 0.99|r_d|, by det J\'s sign) is undecided, not stable', () => {
  const scale = 8, I0 = 0.3;
  const at = (I) => { const m = compile(thyristor({ scale, drive: { I } })), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, V: solution(m, s.state).terminals.left.V }; };
  const a = at(I0), rd = (at(I0 * 1.001).V - at(I0 * 0.999).V) / (0.002 * I0);
  assert.ok(rd < -0.1 && rd > -0.2, `r_d ${rd} Ω·m²`);
  const loaded = (f) => {
    const R = -rd * f, m = compile(thyristor({ scale, drive: { V: a.V + I0 * R, R } })), base = solve(m, null).state, u = Float64Array.from(base.u);
    for (let r = 0; r < m.layout.n; r++) { const j = a.m.layout.slotOf.get(m.layout.keys[r]); if (j !== undefined) u[r] = a.s.state.u[j] + a.s.state.uLo[j]; }
    const s = solve(m, { ...base, u, uLo: new Float64Array(m.layout.n), status: 'start' });
    assert.ok(s.ok && Math.abs(solution(m, s.state).terminals.left.current / I0 - 1) < 1e-4, `R/|r_d| ${f}: on the leg`);
    return { m, s, st: stability(m, s.state, { modes: 2 }), sign: detSign(dense(m, evaluate(m, s.state.u, s.state.uLo, s.state.driveSample, workspace(m))).J) };
  };
  const [half, near, twice] = [0.5, 0.99, 2].map(loaded);
  assert.equal(half.st.verdict, 'unstable', half.st.reason);
  assert.ok(half.st.modes[0].lambda.re > 100 && half.st.modes[0].lambda.im === 0);
  // one real mode crosses zero at R = |r_d|: det J has the growing side's sign at 0.99, the other at 2
  assert.equal(near.sign, half.sign);
  assert.equal(twice.sign, -half.sign);
  assert.equal(near.st.verdict, 'undecided', near.st.reason);
  for (const { st } of [half, near, twice]) assert.ok(!st.diagnostics.dissipation.ok && st.diagnostics.dissipation.negative >= 1, JSON.stringify(st.diagnostics.dissipation));
});
// the sign of a dense determinant (LU with partial pivoting)
function detSign(J) {
  const n = J.length, A = J.map((r) => Float64Array.from(r));
  let sign = 1;
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(A[i][k]) > Math.abs(A[p][k])) p = i;
    if (A[p][k] === 0) return 0;
    if (p !== k) { [A[p], A[k]] = [A[k], A[p]]; sign = -sign; }
    if (A[k][k] < 0) sign = -sign;
    for (let i = k + 1; i < n; i++) { const f = A[i][k] / A[k][k]; if (f) for (let j = k; j < n; j++) A[i][j] -= f * A[k][j]; }
  }
  return sign;
}

test('an active gate: the undecided reason says the form can\'t pass with one (a gate\'s state has no diagonal in H), and the same membrane with fixed conductances certifies', async () => {
  // The cold review's F4: HH at rest (leading pair −120.7 s⁻¹) was 'undecided' with "2 directions …
  // and 1 where nothing dissipates", hiding that no gated device can ever pass.
  const { axon } = await import('./hh-fixtures.js');
  const { m, s } = solved(axon({ I: 0 })), st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'undecided');
  assert.match(st.reason, /the dissipation certificate failed: the dissipation form has .*; 3 gate states enter it with no diagonal of their own \(a gate's row isn't a store\), so a device with an active gate never passes it/);
  const plain = solved(axon({ I: 0.05, gates: null, links: { 'Na+': { type: 'conductance', G: 12 }, 'K+': { type: 'conductance', G: 360 }, 'Cl-': { type: 'conductance', G: 3 }, 'A-': 'blocked' } }));
  const sp = stability(plain.m, plain.s.state, { modes: 1 });
  assert.equal(sp.verdict, 'stable', sp.reason);
  assert.ok(sp.diagnostics.dissipation.ok && sp.modes[0].lambda.re <= -sp.diagnostics.dissipation.rate);
});

test('ok with an unresolved list: the certificate decides, window.modesResolved and the reason say the list may not be the leading one, and the certified rate doesn\'t move with the search', () => {
  // The cold review's F5: the salt flowing at 2 mm/s, 50 mV: 'stable' and ok, with −2106 s⁻¹ listed
  // first while the rightmost mode is −264.598 (its dense shift-invert); the rate read 3.459, 3.201 or
  // 3.427 s⁻¹ as the options changed the list it started from.
  const { m, s } = solved(flowing({ v: 2e-3, right: 0.05 }));
  const rates = [];
  for (const opts of [{ modes: 2 }, { modes: 2, shifts: [-260] }, { modes: 4, dimension: 64 }]) {
    const st = stability(m, s.state, opts), d = st.diagnostics.dissipation;
    assert.equal(st.verdict, 'stable', JSON.stringify(opts));
    assert.ok(st.ok && d.ok, JSON.stringify(opts));
    assert.equal(st.window.modesResolved, false, JSON.stringify(opts));
    assert.match(st.reason, /^the verdict is stable\. Mode search: /);
    assert.ok(d.rate < 264.598, `${d.rate}`);
    rates.push(d.rate);
  }
  assert.ok(rates.every((r) => r === rates[0]), `${rates}`);
});

test('a sealed liquid\'s compression ε, outside the node blocks: the storage form against dense eigenvalues, one direction down on the algebraic rows alone, none with its conserved solvent', () => {
  // Li | Li⁺X⁻ in S | Li (Maxwell–Stefan, ε = 0), X⁻ and S sealed: no end holds every species, so the
  // closure's last box is the region's compression ε's row (Σ v̄c = 1 + ε at every box), ε and that
  // box's solvent level in no node block. With the levels the full potentials (η_i ∋ v̄_i·λ̂, λ̂ the
  // closure's pressure), δη·δn per box is the ideal Hessian less δε·Σ_k δn_k: with ε free, a direction
  // compressing the solvent while adding salt curves down (one box by hand: 2δI²/n − 2δS·δI/n_S on the
  // closure, indefinite). The dynamics keep S's amount, which pins ε (Σ_box v̄_S·δS = Σ vol·δε = 0), and a
  // nonzero mode keeps every conserved amount: there the form is the ideal Hessian, convex. Before,
  // storageInertia refused the device ("unknowns outside its node blocks")
  const L0 = 1e-4, li = (V) => ({ V, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  const def = { T: 298.15, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1e-4 } }, D: { 'Li+|S': 3e-10, 'X-|S': 7e-10, 'Li+|X-': 1e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: L0, c0: { 'Li+': 1000, 'X-': 1000 } }], contacts: { left: li(0), right: li(0.01) }, grid: { hmin: L0 / 8, hmax: L0 / 8 } };
  const { m, s } = solved(def);
  assert.ok(m.layout.border > 0, 'the compression is a border unknown');
  // (the dense null space carries every slot; the block form only those a store or an algebraic row
  // reads: each segment's velocity is neither, a free zero of the dense form alone)
  const L = m.layout, { J, M } = dense(m, denseForms(m, s).ws);
  const storing = (r) => L.rowKind[r] === 'balance' || L.rowKind[r] === 'terminal', algebraic = (r) => ['gauss', 'neutrality', 'algebraic'].includes(L.rowKind[r]);
  const unread = [...Array(L.n).keys()].filter((c) => !storing(c) && ![...Array(L.n).keys()].some((r) => (storing(r) && M[r][c] !== 0) || (algebraic(r) && J[r][c] !== 0)));
  assert.ok(unread.length === 8 && unread.every((c) => L.kind[c] === 'velocity'), `unread: ${unread.map((c) => L.keys[c])}`);
  for (const laws of [false, true]) {
    const f = denseForms(m, s, { laws });
    const b = storageInertia(m, f.ws, {}, f.lawList);
    assert.ok(b.ok, `laws ${laws}: ${b.reason}`);
    assert.deepEqual([b.negative, b.zero], [f.curvesDown, f.flat - unread.length], `laws ${laws}: block ${b.negative}/${b.zero} vs dense ${f.curvesDown}/${f.flat}: ${f.q.slice(0, 18).map((e) => e.toExponential(1))}`);
    assert.equal(b.negative, laws ? 0 : 1, `laws ${laws}`);
  }
});
