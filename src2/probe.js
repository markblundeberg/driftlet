// Probes of a compiled model's records at random admissible states, the physics self-checks that
// bind at every stage (the plan's tier one). Each returns a list of violations, empty when the
// records pass; none needs 1.x. They read only roles (channels, stores, inputs, gauge weights),
// so they check an extension's record exactly as a built-in's.
//
//   secondLaw(model)        every passive channel with a constitutive rate: rate·A > 0 wherever
//                           its affinity A = −Σ ν η (from its own ν, over its endpoints' levels)
//                           is nonzero, and rate = 0 where A = 0. The incidence a channel declares
//                           and the law it computes must agree on which way is downhill.
//   electricalGauge(model)  φ̂ + s, η_i + z_i·s, every terminal's V̂ + s leaves every rate, amount
//                           and residual row unchanged.
//   chemicalGauge(def, λ)   η_i + λ_i with μ°_i + λ_i·RT in every material and each contact's level
//                           for i moved with it (offset + λ_i·V_T/z_i, or μ + λ_i·RT) leaves them
//                           unchanged, for λ orthogonal to every reaction (a reference shift).
//   derivatives(model)      each law's analytic slopes against its dual evaluation, and against
//                           central differences in a well-conditioned regime; the assembled J·v
//                           (the operator's exact action) against central differences of F, and
//                           M·v against central differences of the storage S.
//   conjugacy(model)        static: a channel whose rate is a multiplier (a slot, no law) passes
//                           any flux, so the second law needs its affinity held at zero: its
//                           slot's row must be its own −Σν·level up to a factor, with a constant
//                           or a drive term only where it has a terminal endpoint (the reservoir's
//                           level) or carries charge (a dipole); a neutrality hold must name a box
//                           the channel feeds.
//   chargeWeights(model)    static: a store's charge per amount is its level's gauge weight, an
//                           exchange's terminal charge is Σν·gauge over its endpoints, and every
//                           other species channel moves no charge (z, declared three times, once).
//   chargeSign(model)       every charge channel with a law (a displacement, a capacitor) carries
//                           charge down the potential it reads: ε > 0, C > 0.
//
// (From the slice's cold review: the last three, and amounts in the gauge probes, each catch a
// record the first four passed. "Physically wrong" here means breaking a law every device obeys;
// a record contradicting the definition it came from, or a worse discretisation of the right
// law, is for the analytic device checks.)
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

// Every passive species channel with a constitutive rate, scattered directly or through its slot.
const passive = (L) => L.channels.filter((c) => c.carries === 'species' && c.passive && c.law);

// A channel's affinity −Σ ν η over its endpoints' levels, compensated.
function affinity(c, u, uLo, acc) {
  acc[0] = 0; acc[1] = 0;
  const x = { constant: 0, drive: [], form: { slots: c.rows, weights: c.nu.map((v) => -v) } };
  return affine(x, u, uLo, null, acc);
}

export function secondLaw(model, { samples = 64, seed = 1, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), acc = new Float64Array(2), out = [];
  const channels = passive(L);
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    for (const c of channels) {
      const r = ws.rate[c.index], A = affinity(c, u, uLo, acc);
      if (!(r * A > 0)) out.push({ check: 'rate·A > 0', record: c.record, channel: c.id, rate: r, affinity: A });
      // at zero affinity: move the first endpoint's level onto it (the low word makes A exactly 0)
      const s = c.rows[0], keep = u[s], keepLo = uLo[s];
      const rest = A + c.nu[0] * (u[s] + uLo[s]); // A without the first endpoint's term
      u[s] = rest / c.nu[0];
      uLo[s] = 0;
      const A0 = affinity(c, u, uLo, acc);
      uLo[s] = A0 / c.nu[0];
      evaluateLaws(model, u, uLo, Vhat, ws);
      const r0 = ws.rate[c.index], A1 = affinity(c, u, uLo, acc);
      const slope = c.law ? Math.abs(r) / Math.max(Math.abs(A), 1) : 0;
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
  for (let r = 0; r < L.n; r++) {
    const tol = 1e-12 * ws.scale[r] + 4e-16 * M * ws.rowJ[r] + Number.MIN_VALUE;
    if (!(Math.abs(a.F[r] - b.F[r]) <= tol)) out.push({ check: `${what}: residual`, row: L.keys[r], before: a.F[r], after: b.F[r], tol });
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

export function electricalGauge(model, { samples = 16, seed = 2, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), out = [];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    const s = (2 * rand() - 1) * span;
    const a = evaluate(model, u, uLo, Vhat, workspace(model));
    const snap = { u, F: a.F.slice(), rate: a.rate.slice(), amount: a.amount.slice(), slopes: a.slopes };
    const u2 = u.map((v, j) => v + L.gauge[j] * s), V2 = Vhat.map((v) => v + s);
    const b = evaluate(model, u2, uLo, V2, workspace(model));
    compare(model, snap, { F: b.F, rate: b.rate, amount: b.amount }, a, `shift ${s.toFixed(3)}`, out, s);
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
    const snap = { u, F: a.F.slice(), rate: a.rate.slice(), amount: a.amount.slice(), slopes: a.slopes };
    const u2 = u.map((v, j) => v + (L.chem[j] >= 0 ? lambda[L.chem[j]] : 0));
    const b = evaluate(B, u2, uLo, Vhat, workspace(B));
    compare(A, snap, { F: b.F, rate: b.rate, amount: b.amount }, a, `λ ${lambda}`, out, Math.max(...lambda.map(Math.abs)));
  }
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
    const Fp = evaluate(model, u.map((y, j) => y + h * v[j]), uLo, Vhat, workspace(model)).F;
    const Fm = evaluate(model, u.map((y, j) => y - h * v[j]), uLo, Vhat, workspace(model)).F;
    for (let r = 0; r < L.n; r++) {
      const fd = (Fp[r] - Fm[r]) / (2 * h);
      if (!(Math.abs(fd - Jv[r]) <= 1e-6 * ws.rowJ[r] + 1e-9 * ws.scale[r])) out.push({ check: 'J·v', row: L.keys[r], action: Jv[r], difference: fd, rowJ: ws.rowJ[r] });
    }
    // M = ∂S/∂x, the storage half: M·v (the operator at a = 0, b = 1, less its unit-weight pins,
    // of which there are none without laws) against central differences of S
    const Mop = compileOperator({ sizes: L.sizes, M: L.stencils.M }).bind({ M: ws.coefM, a: 0, b: 1 });
    const Mv = Mop.apply(v, new Float64Array(L.n));
    const Sp = evaluate(model, u.map((y, j) => y + h * v[j]), uLo, Vhat, workspace(model)).S;
    const Sm = evaluate(model, u.map((y, j) => y - h * v[j]), uLo, Vhat, workspace(model)).S;
    for (let r = 0; r < L.n; r++) {
      const fd = (Sp[r] - Sm[r]) / (2 * h), size = Math.abs(ws.S[r]) * (1 + Math.abs(v[r]) + 1);
      if (!(Math.abs(fd - Mv[r]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'M·v', row: L.keys[r], action: Mv[r], difference: fd });
    }
  }
  return out;
}

export function conjugacy(model) {
  const L = model.layout, out = [], owner = new Map();
  for (const t of [...L.holds, ...L.ties]) owner.set(t.slot, t);
  for (const c of L.channels) {
    if (c.slot < 0 || c.law) continue;
    const t = owner.get(c.slot);
    if (!t) { out.push({ check: 'conjugacy: no row', record: c.record, channel: c.id }); continue; }
    if (!t.input) {
      if (!Array.from(c.rows).includes(t.box)) out.push({ check: 'conjugacy: neutrality of a box the channel does not feed', record: c.record, channel: c.id, box: L.keys[t.box] });
      continue;
    }
    const f = t.input.form, want = new Map(Array.from(c.rows, (r, j) => [r, c.nu[j]]));
    let ratio = NaN, ok = f.slots.length === want.size;
    for (let k = 0; ok && k < f.slots.length; k++) {
      if (!want.has(f.slots[k])) { ok = false; break; }
      const q = f.weights[k] / want.get(f.slots[k]);
      if (Number.isNaN(ratio)) ratio = q;
      else if (Math.abs(q - ratio) > 1e-12 * Math.abs(ratio)) ok = false;
    }
    const offset = t.input.constant !== 0 || t.input.drive.length > 0;
    if (ok && offset && !c.terminal && c.carries === 'species') ok = false; // a level step inside the device
    if (!ok) out.push({ check: 'conjugacy: the row is not the channel\'s affinity', record: c.record, channel: c.id, row: L.keys[c.slot] });
  }
  return out;
}

export function chargeWeights(model) {
  const L = model.layout, out = [];
  for (const st of L.stores) {
    if (st.row >= 0 && st.gauss >= 0 && st.charge !== L.gauge[st.row]) out.push({ check: 'a store\'s charge is its level\'s gauge weight', record: st.record, store: st.id, charge: st.charge, gauge: L.gauge[st.row] });
  }
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    let q = 0;
    for (let j = 0; j < c.rows.length; j++) q += c.nu[j] * L.gauge[c.rows[j]];
    if (q !== (c.terminal?.charge ?? 0)) out.push({ check: 'a species channel\'s charge', record: c.record, channel: c.id, moved: q, terminal: c.terminal?.charge ?? 0 });
  }
  return out;
}

export function chargeSign(model, { samples = 4, seed = 5, span = 20 } = {}) {
  // For each row a charge channel feeds, the charge it carries out of that row, −ν_r·rate, grows
  // with the row's own φ̂: a displacement ε/h·(φ̂_L − φ̂_R) out of L, a plate's C·(V − φ) out of the
  // edge box's Gauss row the other way. A negative ε or a reversed plate fails.
  const L = model.layout, rand = random(seed), ws = workspace(model), out = [];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    for (const c of L.channels) {
      if (c.carries !== 'charge' || !c.law) continue;
      c.rows.forEach((r, i) => {
        let slope = 0;
        c.inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (x.form.slots[q] === r) slope += ws.slopes[c.offset + j] * x.form.weights[q]; });
        if (!(-c.nu[i] * slope > 0)) out.push({ check: 'charge carried against its field', record: c.record, channel: c.id, row: L.keys[r], slope: -c.nu[i] * slope });
      });
    }
  }
  return out;
}
