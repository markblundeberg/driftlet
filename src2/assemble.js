// One assembler for every channel, store, hold and tie (rule 3 of the facts report). At a trial
// point (u, uLo) and drive V̂ (terminal voltages over V_T), evaluate(model, u, uLo, Vhat, ws):
//   - evaluates each channel's rate and each store's amount from their affine inputs (sums kept
//     compensated, with the low words: a difference of levels keeps its digits);
//   - scatters each channel's rate by its ν into the physical residual F = −Σ ν·rate, a slot
//     channel's rate being its slot's value;
//   - puts each store's amount into its balance row's storage S (M = ∂S/∂x is its slope) and its
//     charge, with weight −charge, into its box's Gauss row;
//   - writes each algebraic row from its one owner: a hold or tie (its affine input), a neutrality
//     hold (its box's charge stores), or a rate slot (slot − rate);
//   - fills the operator's coefficients from the same slopes.
// No feature writes a residual row. Outputs, in ws: F (n, rounded once from a two-word sum per
// row), S (n), scale (n, Σ|contribution| per row), rowJ (n, Σ|J entry| on the potential columns
// per row: a row's sensitivity to a level or φ̂, in its units per RT), coefJ, coefM, rate (per channel; a slot channel's is in u), amount
// (per store) and slopes.
// Each workspace belongs to one call; evaluate allocates nothing.
import { addTerm } from './kernels/sum.js';

export function affine(x, u, uLo, Vhat, acc) {
  acc[0] = x.constant;
  acc[1] = 0;
  for (let k = 0; k < x.drive.length; k++) addTerm(acc, x.drive[k][1], Vhat[x.drive[k][0]], 0);
  const f = x.form;
  for (let j = 0; j < f.slots.length; j++) {
    const s = f.slots[j];
    addTerm(acc, f.weights[j], u[s], uLo ? uLo[s] : 0);
  }
  return acc[0] + acc[1];
}

export function workspace(model) {
  const { n, slopeCount, stencils, channels, stores, arity } = model.layout;
  const x = new Float64Array(arity), slope = new Float64Array(arity);
  return {
    rate: new Float64Array(channels.length), amount: new Float64Array(stores.length),
    xs: Array.from({ length: arity + 1 }, (_, k) => x.subarray(0, k)), slope,
    Fhi: new Float64Array(n), Flo: new Float64Array(n), F: new Float64Array(n), S: new Float64Array(n),
    scale: new Float64Array(n), rowJ: new Float64Array(n), slopes: new Float64Array(slopeCount),
    coefJ: new Float64Array(stencils.J.length), coefM: new Float64Array(stencils.M.length), acc: new Float64Array(2),
    two: new Float64Array(2),
  };
}

// The physical inputs and the constitutive evaluations alone (no scatter): rates and amounts.
export function evaluateLaws(model, u, uLo, Vhat, ws) {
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

export function evaluate(model, u, uLo, Vhat, ws) {
  const L = model.layout, { channels, stores, holds, ties, chargeBox, stencils } = L;
  const { Fhi, Flo, S, scale, two, rate, amount } = ws;
  evaluateLaws(model, u, uLo, Vhat, ws);
  Fhi.fill(0); Flo.fill(0); S.fill(0); scale.fill(0);
  const add = (r, w, v) => {
    two[0] = Fhi[r]; two[1] = Flo[r];
    addTerm(two, w, v, 0);
    Fhi[r] = two[0]; Flo[r] = two[1];
    scale[r] += Math.abs(w * v);
  };
  for (const c of channels) {
    const r = c.slot >= 0 ? u[c.slot] : rate[c.index];
    for (let j = 0; j < c.rows.length; j++) add(c.rows[j], -c.nu[j], r);
    if (c.slot >= 0 && c.law) {
      add(c.slot, 1, u[c.slot]);
      add(c.slot, -1, rate[c.index]);
    }
  }
  for (const st of stores) {
    if (st.row >= 0) S[st.row] += amount[st.index];
    if (st.gauss >= 0 && st.charge !== 0) add(st.gauss, -st.charge, amount[st.index]);
  }
  for (const t of holds) writeAlgebraic(t, u, uLo, Vhat, add, ws, chargeBox);
  for (const t of ties) writeAlgebraic(t, u, uLo, Vhat, add, ws, chargeBox);
  for (let r = 0; r < Fhi.length; r++) ws.F[r] = Fhi[r] + Flo[r];

  // the operator's coefficients, and each row's sensitivity
  const { srcJ, multJ, srcM, J, normJ } = stencils, slopes = ws.slopes, coefJ = ws.coefJ, rowJ = ws.rowJ;
  rowJ.fill(0);
  for (let j = 0; j < coefJ.length; j++) {
    const c = coefJ[j] = srcJ[j] >= 0 ? multJ[j] * slopes[srcJ[j]] : multJ[j];
    const sc = J[j].scatter, size = Math.abs(c) * normJ[j];
    for (let k = 0; k < sc.slots.length; k++) rowJ[sc.slots[k]] += Math.abs(sc.weights[k]) * size;
  }
  for (let j = 0; j < ws.coefM.length; j++) ws.coefM[j] = slopes[srcM[j]];
  return ws;
}

// The magnitude of an affine input's terms, the scale its rounding is measured against.
export function magnitude(x, u, Vhat) {
  let m = Math.abs(x.constant);
  for (let k = 0; k < x.drive.length; k++) m += Math.abs(x.drive[k][1] * Vhat[x.drive[k][0]]);
  for (let j = 0; j < x.form.slots.length; j++) m += Math.abs(x.form.weights[j] * u[x.form.slots[j]]);
  return m;
}

function writeAlgebraic(t, u, uLo, Vhat, add, ws, chargeBox) {
  if (t.input) {
    add(t.slot, 1, affine(t.input, u, uLo, Vhat, ws.acc));
    ws.scale[t.slot] += magnitude(t.input, u, Vhat);
    return;
  }
  for (const st of chargeBox.get(t.box) ?? []) add(t.slot, st.charge, ws.amount[st.index]);
}
