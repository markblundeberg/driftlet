// One assembler for every channel, store, hold and tie (rule 3 of the facts report). At a trial
// point (u, uLo) and drive V̂ (terminal voltages over V_T), evaluate(model, u, uLo, Vhat, ws):
//   - evaluates each channel's rate and each store's amount from their affine inputs (sums kept
//     compensated, with the low words: a difference of levels keeps its digits; a held level is
//     already its hold's drive term and constant in every input, layout.js);
//   - scatters each channel's rate by its ν into the physical residual F = −Σ ν·rate, a slot
//     channel's rate being its slot's value; an endpoint on a held box into that box's readback;
//   - puts each store's amount into its balance row's storage S (M = ∂S/∂x is its slope; a held
//     box's into its readback's storage SR), its charge, with weight −charge, into its box's
//     Gauss row (or that box's readback), and a terminal's store into that terminal's charge Q;
//   - writes each algebraic row from its one owner: a tie (its affine input), a neutral hold (its
//     box's charge stores), or a rate slot (slot − rate);
//   - fills the operator's coefficients from the same slopes.
// No feature writes a residual row. Outputs, in ws:
//   F (n, the solved rows, each rounded once from a two-word sum) and R (one per hold: the held
//     box's completed balance, its readback: a species' supply into the device in mol/(m²·s) at
//     a steady state, else R + dSR/dt; a plate's charge in mol/m² for a Gauss box), both views of
//     one array Fall (n + holds) in the row space; S and SR likewise of Sall; scale and scaleR
//     (Σ|contribution| per row) of scaleAll;
//   Q (per terminal: its charge in mol/m², its plate stores and its Gauss readbacks; its current's
//     displacement part is F·dQ/dt); a terminal driven by a current or through a resistance has
//     its voltage as an unknown, whose row is Σ z·(its held boxes' supplies) less its source's
//     share, its storage Σ z·SR + Q (layout.js);
//   rowJ (n, Σ|J entry| on the potential columns per row: a row's sensitivity to a level or φ̂, in
//     its units per RT; rowJr the readbacks'), coefJ, coefM, coefJr, coefMr, coefMq, their drive-only
//     twins' coefJV, coefMV, coefJrV, coefMrV, coefMqV (layout.js: with the drive each stencil
//     carries, ∂/∂V̂), rate (per channel; a slot channel's is in u + uLo), amount (per store) and
//     slopes.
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
  const { n, nRows, slopeCount, stencils, channels, stores, arity, terminals } = model.layout;
  const x = new Float64Array(arity), slope = new Float64Array(arity);
  const Fall = new Float64Array(nRows), Sall = new Float64Array(nRows), scaleAll = new Float64Array(nRows);
  return {
    rate: new Float64Array(channels.length), amount: new Float64Array(stores.length),
    xs: Array.from({ length: arity + 1 }, (_, k) => x.subarray(0, k)), slope,
    Fhi: new Float64Array(nRows), Flo: new Float64Array(nRows), Fall, F: Fall.subarray(0, n), R: Fall.subarray(n),
    Sall, S: Sall.subarray(0, n), SR: Sall.subarray(n), scaleAll, scale: scaleAll.subarray(0, n), scaleR: scaleAll.subarray(n),
    Q: new Float64Array(terminals.length),
    rowJ: new Float64Array(n), rowJr: new Float64Array(nRows - n), slopes: new Float64Array(slopeCount),
    coefJ: new Float64Array(stencils.J.length), coefM: new Float64Array(stencils.M.length),
    coefJr: new Float64Array(stencils.Jr.length), coefMr: new Float64Array(stencils.Mr.length), coefMq: new Float64Array(stencils.Mq.length),
    coefJV: new Float64Array(stencils.JV.length), coefMV: new Float64Array(stencils.MV.length), coefJrV: new Float64Array(stencils.JrV.length),
    coefMrV: new Float64Array(stencils.MrV.length), coefMqV: new Float64Array(stencils.MqV.length),
    acc: new Float64Array(2), two: new Float64Array(2),
  };
}
// The arrays a workspace's evaluation fills, for copying one evaluation into another workspace.
export const EVALUATED = ['Fhi', 'Flo', 'Fall', 'Sall', 'scaleAll', 'Q', 'rowJ', 'rowJr', 'slopes', 'coefJ', 'coefM', 'coefJr', 'coefMr', 'coefMq',
  'coefJV', 'coefMV', 'coefJrV', 'coefMrV', 'coefMqV', 'rate', 'amount'];

// Work counters, as operator.js's operatorWork: whole assemblies (evaluate) and constitutive
// passes (evaluateLaws, each evaluate's included). Deterministic; never read to decide anything.
export const assemblyWork = { evaluations: 0, laws: 0 };
export const resetAssemblyWork = () => { assemblyWork.evaluations = 0; assemblyWork.laws = 0; };

// The physical inputs and the constitutive evaluations alone (no scatter): rates and amounts.
export function evaluateLaws(model, u, uLo, Vhat, ws) {
  assemblyWork.laws++;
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

// Accumulate one physical contribution, including a slot's low word when available.
function scatter(ws, r, w, v, lo = 0) {
  const { two, Fhi, Flo, scaleAll } = ws;
  two[0] = Fhi[r]; two[1] = Flo[r];
  addTerm(two, w, v, lo);
  Fhi[r] = two[0]; Flo[r] = two[1];
  scaleAll[r] += Math.abs(w * v);
}

export function evaluate(model, u, uLo, Vhat, ws) {
  const L = model.layout, { channels, stores, holds, ties, chargeBox, chargeReadbacks, stencils } = L;
  const { Fhi, Flo, Fall, Sall, scaleAll, rate, amount, Q } = ws;
  assemblyWork.evaluations++;
  evaluateLaws(model, u, uLo, Vhat, ws);
  Fhi.fill(0); Flo.fill(0); Sall.fill(0); scaleAll.fill(0); Q.fill(0);
  for (const c of channels) {
    const r = c.slot >= 0 ? u[c.slot] : rate[c.index];
    for (const e of c.ends) scatter(ws, e.row, -e.nu, r, c.slot >= 0 && uLo ? uLo[c.slot] : 0);
    if (c.slot >= 0 && c.law) {
      scatter(ws, c.slot, 1, u[c.slot], uLo ? uLo[c.slot] : 0);
      scatter(ws, c.slot, -1, rate[c.index]);
    }
  }
  for (const st of stores) {
    const a = amount[st.index];
    if (st.row >= 0) Sall[st.row] += a;
    if (st.gauss >= 0 && st.charge !== 0) scatter(ws, st.gauss, -st.charge, a);
    if (st.terminal >= 0) Q[st.terminal] += st.charge * a;
  }
  for (const t of ties) {
    scatter(ws, t.slot, 1, affine(t.input, u, uLo, Vhat, ws.acc));
    scaleAll[t.slot] += magnitude(t.input, u, Vhat);
  }
  for (const h of holds) {
    if (!h.neutral) continue;
    for (const st of chargeBox.get(h.box) ?? []) scatter(ws, h.slot, st.charge, amount[st.index]);
  }
  for (let r = 0; r < Fall.length; r++) Fall[r] = Fhi[r] + Flo[r];
  for (const rb of chargeReadbacks) Q[rb.terminal] += Fall[rb.index];
  // a terminal's row, where its voltage is an unknown: its held boxes' supplies with their gauge
  // weights (the current into the device, per F) beside its source's share, already scattered;
  // its storage those supplies' storage and the terminal's charge (layout.js)
  const { terminalSlot, readbacks } = L;
  if (terminalSlot.some((x) => x >= 0)) {
    const two = ws.two;
    for (const rb of readbacks) {
      const ts = terminalSlot[rb.terminal];
      if (ts < 0 || rb.kind !== 'supply') continue;
      two[0] = Fhi[ts]; two[1] = Flo[ts];
      addTerm(two, rb.gauge, Fhi[rb.index], Flo[rb.index]);
      Fhi[ts] = two[0]; Flo[ts] = two[1];
      scaleAll[ts] += Math.abs(rb.gauge) * scaleAll[rb.index];
      Sall[ts] += rb.gauge * Sall[rb.index];
    }
    terminalSlot.forEach((ts, t) => {
      if (ts < 0) return;
      // (rows folded in: a conductor's behind its contact, layout.js terminalRows)
      for (const [r, w] of L.terminalFold[t]) {
        two[0] = Fhi[ts]; two[1] = Flo[ts];
        addTerm(two, w, Fhi[r], Flo[r]);
        Fhi[ts] = two[0]; Flo[ts] = two[1];
        scaleAll[ts] += Math.abs(w) * scaleAll[r];
        Sall[ts] += w * Sall[r];
      }
      Sall[ts] += Q[t]; Fall[ts] = Fhi[ts] + Flo[ts];
    });
  }

  // the operator's coefficients, and each row's sensitivity
  const { srcJ, multJ, srcM, J, normJ } = stencils, slopes = ws.slopes, coefJ = ws.coefJ, rowJ = ws.rowJ;
  rowJ.fill(0);
  for (let j = 0; j < coefJ.length; j++) {
    const c = coefJ[j] = srcJ[j] >= 0 ? multJ[j] * slopes[srcJ[j]] : multJ[j];
    const sc = J[j].scatter, size = Math.abs(c) * normJ[j];
    for (let k = 0; k < sc.slots.length; k++) rowJ[sc.slots[k]] += Math.abs(sc.weights[k]) * size;
  }
  const { multM, multMV } = stencils;
  for (let j = 0; j < ws.coefM.length; j++) ws.coefM[j] = srcM[j] >= 0 ? multM[j] * slopes[srcM[j]] : multM[j];
  const { srcJr, multJr, srcMr, srcMq, multMq, Jr, normJr } = stencils, rowJr = ws.rowJr;
  rowJr.fill(0);
  for (let j = 0; j < ws.coefJr.length; j++) {
    const c = ws.coefJr[j] = srcJr[j] >= 0 ? multJr[j] * slopes[srcJr[j]] : multJr[j];
    const sc = Jr[j].scatter, size = Math.abs(c) * normJr[j];
    for (let k = 0; k < sc.slots.length; k++) rowJr[sc.slots[k]] += Math.abs(sc.weights[k]) * size;
  }
  for (let j = 0; j < ws.coefMr.length; j++) ws.coefMr[j] = slopes[srcMr[j]];
  for (let j = 0; j < ws.coefMq.length; j++) ws.coefMq[j] = srcMq[j] >= 0 ? multMq[j] * slopes[srcMq[j]] : multMq[j];
  // the drive-only twins (an input reading a terminal's voltage and no slot): ∂/∂V̂ alone
  const { srcJV, multJV, srcMV, srcJrV, multJrV, srcMrV, srcMqV, multMqV } = stencils;
  for (let j = 0; j < ws.coefJV.length; j++) ws.coefJV[j] = srcJV[j] >= 0 ? multJV[j] * slopes[srcJV[j]] : multJV[j];
  for (let j = 0; j < ws.coefMV.length; j++) ws.coefMV[j] = srcMV[j] >= 0 ? multMV[j] * slopes[srcMV[j]] : multMV[j];
  for (let j = 0; j < ws.coefJrV.length; j++) ws.coefJrV[j] = srcJrV[j] >= 0 ? multJrV[j] * slopes[srcJrV[j]] : multJrV[j];
  for (let j = 0; j < ws.coefMrV.length; j++) ws.coefMrV[j] = slopes[srcMrV[j]];
  for (let j = 0; j < ws.coefMqV.length; j++) ws.coefMqV[j] = srcMqV[j] >= 0 ? multMqV[j] * slopes[srcMqV[j]] : multMqV[j];
  return ws;
}

// The magnitude of an affine input's terms, the scale its rounding is measured against.
export function magnitude(x, u, Vhat) {
  let m = Math.abs(x.constant);
  for (let k = 0; k < x.drive.length; k++) m += Math.abs(x.drive[k][1] * Vhat[x.drive[k][0]]);
  for (let j = 0; j < x.form.slots.length; j++) m += Math.abs(x.form.weights[j] * u[x.form.slots[j]]);
  return m;
}

// ∂/∂V̂_t of one evaluated quantity, from the stencils' drive parts and their drive-only twins
// (layout.js): of 'F' (the solved rows, J and JV), 'R' (the readbacks, Jr and JrV), 'S' (the
// solved rows' storage, M and MV), 'SR' (the readbacks' storage, Mr and MrV) or 'Q' (each
// terminal's charge, Mq and MqV), into out (zeroed first). V̂ = V/V_T: the drive enters through
// the held levels' values and the plates' voltages, nothing else.
const FAMILIES = {
  F: ['J', 'coefJ', 'JV', 'coefJV'], R: ['Jr', 'coefJr', 'JrV', 'coefJrV'], S: ['M', 'coefM', 'MV', 'coefMV'],
  SR: ['Mr', 'coefMr', 'MrV', 'coefMrV'], Q: ['Mq', 'coefMq', 'MqV', 'coefMqV'],
};
export function driveDerivative(model, ws, which, t, out) {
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
