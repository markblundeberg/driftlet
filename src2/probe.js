// Probes of a compiled model's records at random admissible states, the physics self-checks that
// bind at every stage (the plan's tier one). Each returns a list of violations, empty when the
// records pass; none needs 1.x. They read only roles (channels, stores, inputs, gauge weights),
// so they check an extension's record exactly as a built-in's.
//
//   secondLaw(model)        every passive species channel with a law:
//                           rate·A > 0 wherever its affinity A (−Σν·level over its endpoints,
//                           held levels their holds': the compiled affinity, which compile has
//                           checked is its law's own affinity input) is nonzero, and rate = 0
//                           where A = 0. The incidence a channel declares and the law it computes
//                           must agree on which way is downhill.
//   electricalGauge(model)  φ̂ + s, η_i + z_i·s, every terminal's V̂ + s leaves every rate, amount,
//                           residual row, readback and terminal charge unchanged.
//   chemicalGauge(def, λ)   η_i + λ_i with μ°_i + λ_i·RT in every material and each contact's level
//                           for i moved with it (offset + λ_i·V_T/z_i, or μ + λ_i·RT) leaves them
//                           unchanged, for λ orthogonal to every reaction (a reference shift).
//                           Compile checks the same statically, on each input's declared refs; this
//                           checks that the refs are true of the numbers (the constants move).
//   derivatives(model)      each law's analytic slopes against its dual evaluation, and against
//                           central differences in a well-conditioned regime; the assembled J·v
//                           (the operator's exact action) against central differences of F, M·v
//                           against those of the storage S, and the readbacks' Jr·v, Mr·v and the
//                           terminals' charge Mq·v against those of R, SR and Q.
//   chargeSign(model)       every charge contribution to a Gauss row carries charge down the
//                           potential it reads: a displacement or a plate's charge grows with the
//                           drop it reads (ε > 0, C > 0), a mobile charge store screens (its charge
//                           in the box falls as the box's φ̂ rises).
//
// Static checks moved into compile (layout.js), where a record can't get past them at all: the
// conjugacy of a tie with its multiplier's affinity, a law's affinity input against its own
// endpoints, z declared once (a store's charge, a terminal's charge derived), the chemical gauge
// on declared refs. "Physically wrong" here means breaking a law every device obeys; a record
// contradicting the definition it came from (a seed of the wrong size, B's store with A's μ°) is
// for the analytic device checks.
//
// Random states: levels and φ̂ uniform in ±span thermal units, terminal V̂ likewise, from a fixed
// seed. A violation names the record and channel or row, and the numbers.
import { evaluate, evaluateLaws, workspace, affine } from './assemble.js';
import { compile } from './compile.js';
import { compileOperator } from './operator.js';

export function random(seed = 1) {
  let s = seed >>> 0 || 1;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

function randomState(model, rand, span) {
  const L = model.layout, u = new Float64Array(L.n), uLo = new Float64Array(L.n);
  for (let s = 0; s < L.n; s++) u[s] = (2 * rand() - 1) * (L.kind[s] === 'phi' || L.kind[s] === 'level' ? span : 1e-3);
  const Vhat = Float64Array.from(model.terminals, () => (2 * rand() - 1) * span);
  return { u, uLo, Vhat };
}

// Move slot s so the affine input x reads 0, the low word making it exact: true where it can.
function zero(x, s, u, uLo, Vhat, acc) {
  const k = Array.from(x.form.slots).indexOf(s);
  if (k < 0) return false;
  const w = x.form.weights[k];
  const rest = affine(x, u, uLo, Vhat, acc) - w * (u[s] + uLo[s]);
  u[s] = -rest / w;
  uLo[s] = 0;
  uLo[s] = -affine(x, u, uLo, Vhat, acc) / w;
  return true;
}

export function secondLaw(model, { samples = 64, seed = 1, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), acc = new Float64Array(2), out = [];
  const channels = L.channels.filter((c) => c.carries === 'species' && c.passive && c.law);
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    for (const c of channels) {
      const r = ws.rate[c.index], A = affine(c.A, u, uLo, Vhat, acc);
      if (!(r * A > 0)) out.push({ check: 'rate·A > 0', record: c.record, channel: c.id, rate: r, affinity: A });
      // at zero affinity: move one of its levels onto it (a channel between two held boxes has
      // its affinity from the drive alone, and is tested off zero only)
      const s = c.A.form.slots[0];
      if (s === undefined) continue;
      const keep = u[s], keepLo = uLo[s];
      zero(c.A, s, u, uLo, Vhat, acc);
      evaluateLaws(model, u, uLo, Vhat, ws);
      const r0 = ws.rate[c.index], A1 = affine(c.A, u, uLo, Vhat, acc);
      const slope = Math.abs(r) / Math.max(Math.abs(A), 1);
      if (!(Math.abs(r0) <= 1e-12 * slope + Math.abs(A1) * slope * 4)) {
        out.push({ check: 'rate = 0 at A = 0', record: c.record, channel: c.id, rate: r0, affinity: A1 });
      }
      u[s] = keep; uLo[s] = keepLo;
      evaluateLaws(model, u, uLo, Vhat, ws);
    }
  }
  return out;
}

function compare(model, a, b, ws, what, out, shift) {
  const L = model.layout;
  let M = Math.abs(shift);
  for (const v of a.u) M = Math.max(M, Math.abs(v));
  for (let r = 0; r < L.nRows; r++) {
    const J = r < L.n ? ws.rowJ[r] : ws.rowJr[r - L.n];
    const tol = 1e-12 * ws.scaleAll[r] + 4e-16 * M * J + Number.MIN_VALUE;
    if (!(Math.abs(a.F[r] - b.F[r]) <= tol)) out.push({ check: `${what}: ${r < L.n ? 'residual' : 'readback'}`, row: r < L.n ? L.keys[r] : L.readbacks[r - L.n].key, before: a.F[r], after: b.F[r], tol });
  }
  for (let t = 0; t < a.Q.length; t++) {
    const tol = 1e-12 * Math.abs(a.Q[t]) + 1e-12 * ws.scaleR.reduce((x, y) => x + y, 0) + 4e-16 * M * (ws.coefMq.reduce((x, y) => x + Math.abs(y), 0)) + Number.MIN_VALUE;
    if (!(Math.abs(a.Q[t] - b.Q[t]) <= tol)) out.push({ check: `${what}: terminal charge`, terminal: model.terminals[t].name, before: a.Q[t], after: b.Q[t] });
  }
  for (const st of L.stores) {
    const x = a.amount[st.index], y = b.amount[st.index];
    if (!(Math.abs(x - y) <= 1e-12 * Math.abs(x) + 4e-16 * M * Math.abs(x) + Number.MIN_VALUE)) out.push({ check: `${what}: amount`, record: st.record, store: st.id, before: x, after: y });
  }
  for (const c of L.channels) {
    if (!c.law) continue;
    const ra = a.rate[c.index], rb = b.rate[c.index];
    let size = 0;
    for (let k = 0; k < c.inputs.length; k++) size += Math.abs(a.slopes[c.offset + k]) * 4e-16 * M * c.inputs[k].form.weights.reduce((t, w) => t + Math.abs(w), 1);
    if (!(Math.abs(ra - rb) <= 1e-12 * Math.abs(ra) + size + Number.MIN_VALUE)) out.push({ check: `${what}: rate`, record: c.record, channel: c.id, before: ra, after: rb });
  }
}
const snapshot = (ws, u) => ({ u, F: ws.Fall.slice(), Q: ws.Q.slice(), rate: ws.rate.slice(), amount: ws.amount.slice(), slopes: ws.slopes });

export function electricalGauge(model, { samples = 16, seed = 2, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), out = [];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    const s = (2 * rand() - 1) * span;
    const a = evaluate(model, u, uLo, Vhat, workspace(model));
    const u2 = u.map((v, j) => v + L.gauge[j] * s), V2 = Vhat.map((v) => v + s);
    const b = evaluate(model, u2, uLo, V2, workspace(model));
    compare(model, snapshot(a, u), snapshot(b, u2), a, `shift ${s.toFixed(3)}`, out, s);
  }
  return out;
}

// The definition with species i's reference moved by λ_i (in RT): its μ° in every material, its
// held level at every contact.
export function shiftReferences(def, lambda) {
  const RT = 8.31446261815324 * (def.T ?? 298.15), VT = RT / 96485.33212331001;
  const d = structuredClone(def);
  const index = new Map(d.species.map((sp, i) => [sp.name, i]));
  for (const mat of Object.values(d.materials)) {
    for (const [name, p] of Object.entries(mat.species)) p.mu0 += lambda[index.get(name)] * RT;
  }
  for (const side of ['left', 'right']) {
    const c = d.contacts?.[side];
    if (!c?.species) continue;
    for (const [name, raw] of Object.entries(c.species)) {
      const i = index.get(name), z = d.species[i].z, link = typeof raw === 'string' ? { type: raw } : { ...raw };
      if (link.type !== 'equilibrium') continue;
      if (z === 0) link.mu += lambda[i] * RT;
      else link.offset = (link.offset ?? (c.terminal === name ? 0 : NaN)) + (lambda[i] * VT) / z;
      c.species[name] = link;
    }
  }
  return d;
}

export function chemicalGauge(def, lambda, { samples = 16, seed = 3, span = 20, options = {} } = {}) {
  const A = compile(def, options), B = compile(shiftReferences(def, lambda), options);
  const L = A.layout, rand = random(seed), out = [];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(A, rand, span);
    const a = evaluate(A, u, uLo, Vhat, workspace(A));
    const u2 = u.map((v, j) => v + (L.chem[j] >= 0 ? lambda[L.chem[j]] : 0));
    const b = evaluate(B, u2, uLo, Vhat, workspace(B));
    compare(A, snapshot(a, u), snapshot(b, u2), a, `λ ${lambda}`, out, Math.max(...lambda.map(Math.abs)));
  }
  return out;
}

// Σ coef_j·scatter_j·(form_j·v) over a stencil list, onto `size` rows.
function act(list, coef, v, size) {
  const out = new Float64Array(size);
  list.forEach((j, q) => {
    let f = 0;
    for (let k = 0; k < j.form.slots.length; k++) f += j.form.weights[k] * v[j.form.slots[k]];
    for (let k = 0; k < j.scatter.slots.length; k++) out[j.scatter.slots[k]] += coef[q] * j.scatter.weights[k] * f;
  });
  return out;
}

export function derivatives(model, { samples = 16, seed = 4, span = 4, h = 1e-6 } = {}) {
  const L = model.layout, rand = random(seed), out = [];
  const pieces = [...L.channels.filter((c) => c.law).map((c) => ({ c, kind: 'channel' })), ...L.stores.map((c) => ({ c, kind: 'store' }))];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    const acc = new Float64Array(2);
    for (const { c } of pieces) {
      const m = c.inputs.length;
      if (!m) continue;
      const x = Float64Array.from(c.inputs, (inp) => affine(inp, u, uLo, Vhat, acc)), slope = new Float64Array(m);
      const value = c.law.value(c.params, x, slope);
      const X = Array.from({ length: m }, (_, j) => { const r = new Float64Array(m + 1); r[0] = x[j]; r[j + 1] = 1; return r; });
      const t = Array.from({ length: Math.max(1, c.law.scratch) }, () => new Float64Array(m + 1)), D = new Float64Array(m + 1);
      c.law.dual(c.params, X, D, t);
      const scale = Math.max(Math.abs(value), ...Array.from(slope, Math.abs));
      if (!(Math.abs(D[0] - value) <= 1e-13 * scale)) out.push({ check: 'dual value', record: c.record, piece: c.id, analytic: value, dual: D[0] });
      for (let j = 0; j < m; j++) {
        if (!(Math.abs(D[j + 1] - slope[j]) <= 1e-12 * scale)) out.push({ check: `dual slope ${j}`, record: c.record, piece: c.id, analytic: slope[j], dual: D[j + 1] });
        const xp = x.slice(), xm = x.slice();
        xp[j] += h; xm[j] -= h;
        const fd = (c.law.value(c.params, xp, new Float64Array(m)) - c.law.value(c.params, xm, new Float64Array(m))) / (2 * h);
        if (!(Math.abs(fd - slope[j]) <= 1e-6 * scale)) out.push({ check: `difference slope ${j}`, record: c.record, piece: c.id, analytic: slope[j], difference: fd });
      }
    }
    // the assembled action against central differences of the whole residual
    const ws = evaluate(model, u, uLo, Vhat, workspace(model));
    const op = compileOperator({ sizes: L.sizes, J: L.stencils.J, M: L.stencils.M }).bind({ J: ws.coefJ, M: ws.coefM });
    const v = Float64Array.from({ length: L.n }, () => 2 * rand() - 1);
    const Jv = op.apply(v, new Float64Array(L.n));
    const P = evaluate(model, u.map((y, j) => y + h * v[j]), uLo, Vhat, workspace(model));
    const Mi = evaluate(model, u.map((y, j) => y - h * v[j]), uLo, Vhat, workspace(model));
    for (let r = 0; r < L.n; r++) {
      const fd = (P.F[r] - Mi.F[r]) / (2 * h);
      if (!(Math.abs(fd - Jv[r]) <= 1e-6 * ws.rowJ[r] + 1e-9 * ws.scale[r])) out.push({ check: 'J·v', row: L.keys[r], action: Jv[r], difference: fd, rowJ: ws.rowJ[r] });
    }
    // M = ∂S/∂x, the storage half: M·v (the operator at a = 0, b = 1, less its unit-weight pins,
    // of which there are none without laws) against central differences of S
    const Mop = compileOperator({ sizes: L.sizes, M: L.stencils.M }).bind({ M: ws.coefM, a: 0, b: 1 });
    const Mv = Mop.apply(v, new Float64Array(L.n));
    for (let r = 0; r < L.n; r++) {
      const fd = (P.S[r] - Mi.S[r]) / (2 * h), size = Math.abs(ws.S[r]) * (1 + Math.abs(v[r]) + 1);
      if (!(Math.abs(fd - Mv[r]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'M·v', row: L.keys[r], action: Mv[r], difference: fd });
    }
    // the readbacks and the terminals' charge: their own stencils against differences
    const H = L.readbacks.length, { Jr, Mr, Mq } = L.stencils;
    const Jrv = act(Jr, ws.coefJr, v, H), Mrv = act(Mr, ws.coefMr, v, H), Mqv = act(Mq, ws.coefMq, v, L.terminals.length);
    for (let q = 0; q < H; q++) {
      const fd = (P.R[q] - Mi.R[q]) / (2 * h);
      if (!(Math.abs(fd - Jrv[q]) <= 1e-6 * ws.rowJr[q] + 1e-9 * ws.scaleR[q] + Number.MIN_VALUE)) out.push({ check: 'Jr·v', row: L.readbacks[q].key, action: Jrv[q], difference: fd });
      const fs = (P.SR[q] - Mi.SR[q]) / (2 * h), size = Math.abs(ws.SR[q]) * 3;
      if (!(Math.abs(fs - Mrv[q]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'Mr·v', row: L.readbacks[q].key, action: Mrv[q], difference: fs });
    }
    for (let t = 0; t < L.terminals.length; t++) {
      const fd = (P.Q[t] - Mi.Q[t]) / (2 * h), size = ws.coefMq.reduce((x, y) => x + Math.abs(y), 0) + Math.abs(ws.Q[t]);
      if (!(Math.abs(fd - Mqv[t]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'Mq·v', terminal: model.terminals[t].name, action: Mqv[t], difference: fd });
    }
  }
  return out;
}

export function chargeSign(model, { samples = 4, seed = 5, span = 20 } = {}) {
  // For each Gauss row a charge contribution enters, its share of that row, F_r, must grow with
  // the row's own φ̂: a displacement ε/h·(φ̂_L − φ̂_R) out of L, a plate's C·(V − φ) in the edge
  // box's row the other way, a mobile store's −z·c(η − zφ̂) (its slope z²c ≥ 0). A negative ε or
  // a reversed plate fails. (A held φ̂'s Gauss row is a readback, read here like any other.)
  const L = model.layout, rand = random(seed), ws = workspace(model), out = [];
  const phiOf = (r) => (r < L.n ? r : L.slotOf.get(L.readbacks[r - L.n].key) ?? -1); // a held φ̂ has no slot
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    const slopeOn = (inputs, offset, s) => {
      let slope = 0;
      inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (x.form.slots[q] === s) slope += ws.slopes[offset + j] * x.form.weights[q]; });
      return slope;
    };
    for (const c of L.channels) {
      if (c.carries !== 'charge' || !c.law) continue;
      for (const { row, nu } of c.ends) {
        const s = phiOf(row);
        if (s < 0) continue;
        const share = -nu * slopeOn(c.inputs, c.offset, s);
        if (!(share > 0)) out.push({ check: 'charge carried against its field', record: c.record, channel: c.id, row: L.keys[s], slope: share });
      }
    }
    for (const st of L.stores) {
      if (st.gauss < 0 || !st.inputs.length) continue;
      const s = phiOf(st.gauss);
      if (s < 0) continue;
      const share = -st.charge * slopeOn(st.inputs, st.offset, s);
      if (!(st.terminal >= 0 ? share > 0 : share >= 0)) out.push({ check: 'charge stored against its field', record: st.record, store: st.id, row: L.keys[s], slope: share });
    }
  }
  return out;
}
