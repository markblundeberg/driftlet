// The equilibrium claim, as checks any test (or combos2's random devices) can run on a definition:
// on an admitted mesh, at equilibrium, a discretized driftlet device carries no current and answers
// as a passive, reciprocal network, to rounding (not to the grid's error). Its pieces, each a route of
// its own:
//   current     every terminal's current 0, against the device's own current scale (V_T·|Y_aa|);
//   reciprocity Y(ω) = Y(ω)ᵀ over every pair of held terminals, against √(|Y_aa|·|Y_bb|) (Onsager:
//               three or more for content; with two, Kirchhoff and the gauge force it);
//   passivity   the Hermitian part of Y(ω), (Y + Yᴴ)/2, positive semidefinite (its least eigenvalue,
//               by Jacobi on the real 2n × 2n form, each terminal scaled by its |Y_aa|, ≥ −tol);
//   dissipation each column's Re Y_aa = (F²/RT)·Σ g·|δA|² over the passive channels (the small
//               signal's energy balance, a sum of terms ≥ 0: a second route to Re Y that subtracts
//               nothing, so work a contact does unbooked shows here first);
//   storage     the stored amounts' free energy convex on the algebraic rows' null space with the
//               conserved amounts kept (storageInertia: negative 0), what makes every finite
//               nonzero rate real and ≤ 0 (such a mode keeps every conserved amount);
//   dc          Y(0) against fresh steady solves at V_b ± dV (central differences: their own error
//               ~(dV/V_T)², so this one is to 1e-7, not to rounding).
// equilibriumClaim(def, options) → { model, state, omegas, terminals, Y, checks: [{ name, value, tol,
// pass, at }], ok }. Each check's value is its worst case over ω (and pairs), relative as stated.
import { compile } from '../src2/compile.js';
import { solve, lawsOf } from '../src2/steady.js';
import { stateFacts } from '../src2/facts.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { storageInertia } from '../src2/storage-inertia.js';
import { FARADAY as F } from '../src2/constants.js';
import { dissipation, stateWorkspace } from './impedance-helpers.js';

export const TOL = { current: 1e-12, reciprocity: 1e-12, passivity: 1e-12, dissipation: 1e-11, dc: 1e-7 };
export const decades = (from, to, perDecade) => Array.from({ length: Math.round((to - from) * perDecade) + 1 }, (_, k) => 10 ** (from + k / perDecade));

// eigenvalues of a real symmetric matrix (cyclic Jacobi; n ≤ a dozen here)
export function symmetricEigenvalues(A) {
  const n = A.length, a = A.map((r) => r.slice());
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0, diag = 0;
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) (i === j ? (diag += a[i][i] * a[i][i]) : (off += a[i][j] * a[i][j]));
    if (off <= 1e-34 * diag || off === 0) break;
    for (let p = 0; p < n - 1; p++) {
      for (let q = p + 1; q < n; q++) {
        if (a[p][q] === 0) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) {
          const akp = a[k][p], akq = a[k][q];
          a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
        }
        for (let k = 0; k < n; k++) {
          const apk = a[p][k], aqk = a[q][k];
          a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
        }
      }
    }
  }
  return a.map((r, i) => r[i]).sort((x, y) => x - y);
}

// the least and largest eigenvalues of the Hermitian part of a complex n × n matrix y(a, b) → [re, im]:
// H = X + iZ is PSD iff [[X, −Z], [Z, X]] is (each eigenvalue twice)
export function hermitianRange(n, y) {
  const M = Array.from({ length: 2 * n }, () => new Array(2 * n).fill(0));
  for (let a = 0; a < n; a++) {
    for (let b = 0; b < n; b++) {
      const [ur, ui] = y(a, b), [vr, vi] = y(b, a);
      const X = (ur + vr) / 2, Z = (ui - vi) / 2; // ((Y + Yᴴ)/2)_ab = (Y_ab + conj Y_ba)/2
      M[a][b] = X; M[a + n][b + n] = X; M[a][b + n] = -Z; M[a + n][b] = Z;
    }
  }
  const ev = symmetricEigenvalues(M);
  return { least: ev[0], largest: ev[ev.length - 1] };
}

export function equilibriumClaim(def, { omegas = decades(-2, 14, 1), dV = 1e-6, tol = {}, terminals: only, state: given, model: m0 } = {}) {
  const T = { ...TOL, ...tol };
  const model = m0 ?? compile(def);
  let state = given;
  if (!state) {
    const s = solve(model, null);
    if (!s.ok) return { model, ok: false, reason: `steady: ${s.reason}`, checks: [] };
    state = s.state;
  }
  const VT = model.VT, held = (only ?? model.terminals.map((t) => t.name)), n = held.length;
  const checks = [];
  const add = (name, value, tolerance, at, extra = {}) => checks.push({ name, value, tol: tolerance, pass: value <= tolerance, at, ...extra });
  const ws = stateWorkspace(model, state);
  // Y over the held terminals, each column's dissipation beside it
  const energy = omegas.map(() => new Array(n));
  const z = impedance(model, state, { terminals: held, omegas, response: ({ q, terminal, x, xLo, pins }) => { energy[q][held.indexOf(terminal)] = dissipation(model, ws, x, xLo, pins); } });
  if (!z.points) return { model, state, ok: false, reason: `impedance: ${z.reason}`, checks };
  const bad = z.points.findIndex((p) => !p.ok);
  if (bad >= 0) return { model, state, ok: false, reason: `impedance at ω ${omegas[bad]}: ${z.points[bad].reason}`, checks };
  const y = (q, a, b) => [z.Y.re[(q * n + a) * n + b], z.Y.im[(q * n + a) * n + b]];
  const size = (q) => Math.max(...held.map((_, a) => Math.hypot(...y(q, a, a))));
  // a pair's own scale, √(|Y_aa|·|Y_bb|) (|H_ab| ≤ √(H_aa·H_bb) for a PSD H: a weak coupling between two
  // strong terminals isn't judged against them), never below 1e-9 of the largest
  // (where Y(ω) is 0 throughout by structure, Y(0) of a blocking or pseudo-capacitive device, the
  // reference is the nearest ω's that isn't: a relative test against 0 is no test, 0/0 passed vacuously)
  const ref = (q) => { if (size(q) > 0) return size(q); for (let p = 0; p < omegas.length; p++) if (size(p) > 0) return size(p); return 0; };
  const pair = (q, a, b) => Math.max(Math.sqrt(Math.hypot(...y(q, a, a)) * Math.hypot(...y(q, b, b))), 1e-9 * ref(q));
  // current: against V_T times the largest |Y_aa| over the lowest ω's (a thermal voltage's worth)
  const sol = solution(model, state), Iscale = VT * Math.max(...omegas.map((_, q) => size(q)).slice(0, 3));
  let worst = 0, where = null;
  for (const name of model.terminals.map((t) => t.name)) {
    const I = sol.terminals[name].current, r = Math.abs(I) / Iscale;
    if (r >= worst) { worst = r; where = `${name}: I ${I} A/m² of ${Iscale}`; }
  }
  add('current', worst, T.current, where);
  // reciprocity and passivity, per ω relative to that ω's largest |Y_aa|
  let rec = 0, recAt = null, pas = 0, pasAt = null, dis = 0, disAt = null;
  for (let q = 0; q < omegas.length; q++) {
    for (let a = 0; a < n; a++) {
      for (let b = a + 1; b < n; b++) {
        const u = y(q, a, b), v = y(q, b, a), r = Math.hypot(u[0] - v[0], u[1] - v[1]) / pair(q, a, b);
        if (r >= rec) { rec = r; recAt = `ω ${omegas[q]}: Y_${held[a]},${held[b]} ${u} vs Y_${held[b]},${held[a]} ${v}`; }
      }
      // Re Y_aa against the dissipation of column a (energy[q][a]: x is column a's response)
      const e = energy[q][a];
      if (e) {
        const d = (F * F / model.RT) * e.total, r = Math.abs(y(q, a, a)[0] - d) / Math.max(Math.hypot(...y(q, a, a)), 1e-9 * ref(q));
        if (r >= dis) { dis = r; disAt = `ω ${omegas[q]}, ${held[a]}: Re Y ${y(q, a, a)[0]} vs (F²/RT)·Σ g|δA|² ${d}`; }
      }
    }
    // (on D^(−1/2)·H·D^(−1/2), D the |Y_aa|: each terminal at its own scale, its diagonal ≤ 1)
    const d = held.map((_, a) => Math.max(Math.hypot(...y(q, a, a)), 1e-9 * ref(q)));
    const h = hermitianRange(n, (a, b) => y(q, a, b).map((v) => v / Math.sqrt(d[a] * d[b]))), r = Math.max(0, -h.least);
    if (r >= pas) { pas = r; pasAt = `ω ${omegas[q]}: least eigenvalue of (Y + Yᴴ)/2 ${h.least}, largest ${h.largest}`; }
  }
  if (n > 1) add('reciprocity', rec, T.reciprocity, recAt);
  add('passivity', pas, T.passivity, pasAt);
  if (energy.every((col) => col.every(Boolean))) add('dissipation', dis, T.dissipation, disAt);
  // storage: the free energy's convexity on the states the dynamics reach (its conserved amounts kept:
  // a sealed liquid's compression ε is free on the algebraic rows alone, and pinned by them)
  const st = storageInertia(model, ws, {}, lawsOf(model, model.drive(), stateFacts(model.layout, model.facts, ws).amounts, ws.amount));
  checks.push({ name: 'storage', value: st.ok ? st.negative : Infinity, tol: 0, pass: st.ok && st.negative === 0, at: st.ok ? `${st.negative} negative, ${st.zero} zero of ${st.size}` : st.reason });
  // dc: Y(0) by fresh solves, where ω = 0 is among the omegas
  const q0 = omegas.indexOf(0);
  if (q0 >= 0) {
    let dc = 0, dcAt = null;
    const V0 = state.controls.V;
    const currentsAt = (b, v) => {
      const s = solve(model, state, { V: { ...V0, [held[b]]: V0[held[b]] + v } });
      if (!s.ok) throw new Error(`dc: the solve at ${held[b]} ${v > 0 ? '+' : '−'}${Math.abs(v)} V: ${s.reason}`);
      const t = solution(model, s.state).terminals;
      return held.map((name) => t[name].current);
    };
    for (let b = 0; b < n; b++) {
      const up = currentsAt(b, dV), down = currentsAt(b, -dV);
      for (let a = 0; a < n; a++) {
        const g = (up[a] - down[a]) / (2 * dV), r = Math.abs(y(q0, a, b)[0] - g) / pair(q0, a, b);
        if (r >= dc) { dc = r; dcAt = `Y_${held[a]},${held[b]}(0) ${y(q0, a, b)[0]} vs ${g} from two solves`; }
      }
    }
    add('dc', dc, T.dc, dcAt);
  }
  return { model, state, omegas, terminals: held, Y: z.Y, checks, ok: checks.every((c) => c.pass) };
}

export const show = (r) => (r.reason ? r.reason : r.checks.map((c) => `${c.pass ? 'ok ' : 'BAD'} ${c.name}: ${c.value} (tol ${c.tol}) ${c.at ?? ''}`).join('\n'));
