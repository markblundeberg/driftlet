// One assembler for every channel, store, hold and tie. At a trial
// point (u, uLo) and drive V̂ (the sample model.driveSample makes: each terminal's voltage over V_T or
// current over F, then each light's multiple), evaluate(model, u, uLo, Vhat, ws):
//   - evaluates each channel's rate and each store's amount from their affine inputs (sums kept
//     compensated, with the low words: a difference of levels keeps its digits; a held level is
//     already its hold's drive term and constant in every input, layout.js);
//   - scatters each channel's rate by its ν into the physical residual F = −Σ ν·rate, a slot
//     channel's rate being its slot's value; an endpoint on a held box into that box's readback;
//   - puts each store's amount into its balance row's storage S (M = ∂S/∂x is its slope; a held
//     box's into its readback's storage SR), its charge, with weight −charge, into its box's
//     Gauss row (or that box's readback), and a terminal's store into that terminal's charge Q;
//   - writes each algebraic row from its one owner: a tie (its affine input), a neutral hold (its
//     box's charge stores), a closure (its box's stores, weighted, a constant and its region's
//     compression), or a rate slot
//     (slot − rate);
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

// A state's evaluation, asked again (a solve's or a step's end read by its warnings, its readouts and the
// next call's start): an evaluation is a function of (u, uLo, V̂) and the model alone, so each model keeps
// its last few, their inputs and the arrays EVALUATED, and one asked at the same inputs to the bit is
// copied, not recomputed. (Else a warm solve's state would be evaluated four times more: its warnings,
// solution(), its grid layers and its cautions, a tenth of the solve.)
// What a model's constants are can change in place only under steady's homotopies (the charge homotopy's
// zero-charge offsets, the light homotopy's rates), each of which forgets them at every change.
const RECENT = 4, recent = new WeakMap();
export function rememberEvaluation(model, u, uLo, V, ws) {
  let list = recent.get(model);
  if (!list) recent.set(model, (list = []));
  if (list.some((e) => sameInputs(e, u, uLo, V))) return;
  const e = list.length < RECENT ? { u: null, uLo: null, V: null, arrays: null } : list.shift();
  e.u = Float64Array.from(u); e.uLo = uLo ? Float64Array.from(uLo) : null; e.V = Float64Array.from(V);
  e.arrays = EVALUATED.map((k, j) => (e.arrays?.[j]?.length === ws[k].length ? (e.arrays[j].set(ws[k]), e.arrays[j]) : Float64Array.from(ws[k])));
  list.push(e);
}
export function forgetEvaluations(model) { recent.delete(model); }
function sameInputs(e, u, uLo, V) {
  if (e.u.length !== u.length || e.V.length !== V.length || !e.uLo !== !uLo) return false;
  for (let k = 0; k < u.length; k++) if (!Object.is(e.u[k], u[k])) return false;
  if (uLo) for (let k = 0; k < uLo.length; k++) if (!Object.is(e.uLo[k], uLo[k])) return false;
  for (let k = 0; k < V.length; k++) if (!Object.is(e.V[k], V[k])) return false;
  return true;
}
// evaluate's twin for a state already evaluated: ws filled by copy where the model remembers (u, uLo, V̂),
// else evaluated and remembered
export function evaluateState(model, u, uLo, V, ws) {
  const e = recent.get(model)?.find((x) => sameInputs(x, u, uLo, V));
  if (!e) { evaluate(model, u, uLo, V, ws); rememberEvaluation(model, u, uLo, V, ws); return ws; }
  EVALUATED.forEach((k, j) => ws[k].set(e.arrays[j]));
  return ws;
}

// Work counters, as operator.js's operatorWork: whole assemblies (evaluate) and constitutive
// passes (evaluateLaws, each evaluate's included). Deterministic; never read to decide anything.
export const assemblyWork = { evaluations: 0, laws: 0 };
export const resetAssemblyWork = () => { assemblyWork.evaluations = 0; assemblyWork.laws = 0; };

// The assembly's loops run over flat arrays compiled once per layout (kernelOf): every lawful
// channel's and store's inputs (their drive and slot terms), each channel's ends, each store's rows,
// and the J and Jr stencils' scatters. The arithmetic is the records' own, term for term and in the
// same order (addTerm's, inlined as term below), so an evaluation is the same to the bit; what goes
// is the walk through objects. An input's constant is the kernel's copy, K.constant (read from the
// input objects at every evaluation it would be half of evaluateLaws' time); the one
// writer in place, steady's charge homotopy, calls inputConstantsChanged after each change, which copies
// them again, and test/guards.test.js holds every write of an input's constant to that. (The light
// homotopy scales a channel's params, read by reference.)
const kernels = new WeakMap();
function kernelOf(L) {
  let K = kernels.get(L);
  if (K) return K;
  const lawful = L.channels.filter((c) => c.law), records = [...lawful, ...L.stores];
  const inputs = records.flatMap((r) => r.inputs);
  // (each list's starts and its entries flat, filled by counting loops: the same arrays the pairs and
  // flat() made, without them; a compile and its first solve made them at every point of membrane's sweep)
  const starts = (lists, size) => { const out = new Int32Array(lists.length + 1); for (let k = 0; k < lists.length; k++) out[k + 1] = out[k] + size(lists[k]); return out; };
  const dStart = starts(inputs, (x) => x.drive.length), sStart = starts(inputs, (x) => x.form.slots.length);
  const dT = new Int32Array(dStart[inputs.length]), dW = new Float64Array(dT.length), sS = new Int32Array(sStart[inputs.length]), sW = new Float64Array(sS.length);
  for (let i = 0; i < inputs.length; i++) {
    const { drive, form } = inputs[i];
    for (let d = 0; d < drive.length; d++) { dT[dStart[i] + d] = drive[d][0]; dW[dStart[i] + d] = drive[d][1]; }
    for (let j = 0; j < form.slots.length; j++) { sS[sStart[i] + j] = form.slots[j]; sW[sStart[i] + j] = form.weights[j]; }
  }
  const eStart = starts(L.channels, (c) => c.ends.length), eRow = new Int32Array(eStart[L.channels.length]), eW = new Float64Array(eRow.length);
  L.channels.forEach((c, k) => c.ends.forEach((e, q) => { eRow[eStart[k] + q] = e.row; eW[eStart[k] + q] = -e.nu; }));
  const scatterOf = (list) => {
    const at = starts(list, (st) => st.scatter.slots.length), row = new Int32Array(at[list.length]), w = new Float64Array(row.length);
    list.forEach((st, j) => { const { slots, weights } = st.scatter; for (let k = 0; k < slots.length; k++) { row[at[j] + k] = slots[k]; w[at[j] + k] = Math.abs(weights[k]); } });
    return [at, row, w];
  };
  const [jStart, jRow, jW] = scatterOf(L.stencils.J), [jrStart, jrRow, jrW] = scatterOf(L.stencils.Jr);
  K = {
    records: records.length, law: records.map((r) => r.law), params: records.map((r) => r.params),
    store: Uint8Array.from(records, (_, k) => Number(k >= lawful.length)), index: Int32Array.from(records, (r) => r.index),
    offset: Int32Array.from(records, (r) => r.offset), inStart: starts(records, (r) => r.inputs.length), input: inputs, constant: Float64Array.from(inputs, (x) => x.constant),
    dStart, dT, dW, sStart, sS, sW,
    channels: L.channels.length, cSlot: Int32Array.from(L.channels, (c) => c.slot), cIndex: Int32Array.from(L.channels, (c) => c.index),
    cLaw: Uint8Array.from(L.channels, (c) => Number(!!c.law)), eStart, eRow, eW,
    stores: L.stores.length, stIndex: Int32Array.from(L.stores, (st) => st.index), stRow: Int32Array.from(L.stores, (st) => st.row),
    stGauss: Int32Array.from(L.stores, (st) => st.gauss), stCharge: Float64Array.from(L.stores, (st) => st.charge), stTerminal: Int32Array.from(L.stores, (st) => st.terminal),
    jStart, jRow, jW, jrStart, jrRow, jrW,
    lamps: Int32Array.from(L.channels.filter((c) => c.lamp >= 0 && c.law), (c) => c.index), lampDrive: Int32Array.from(L.channels.filter((c) => c.lamp >= 0 && c.law), (c) => c.lamp),
  };
  kernels.set(L, K);
  return K;
}

// (a layout's kernel, for tests: test/assembly-copies.test.js)
export const assemblyKernel = kernelOf;

// An input's constant written in place (steady.js chargeHomotopy): the kernel's copy follows, whole.
export function inputConstantsChanged(model) {
  const K = kernels.get(model.layout);
  if (!K) return;
  for (let i = 0; i < K.input.length; i++) K.constant[i] = K.input[i].constant;
}

// The running two-word sum HE[0] + HE[1] of an input or a row, and addTerm (kernels/sum.js) on it,
// the same operations in the same order: HE[1] collects the roundings of each product and partial sum.
// (A typed array, not two module variables: V8 boxes every double written to a module variable, and
// that was half of a step's allocation, 0.6 GB in 5% of the CV's sweep.)
const HE = new Float64Array(2);
const SPLIT = 134217729;
function term(nu, x, xLo) {
  const hi = HE[0], p = nu * x, s = hi + p;
  HE[0] = s;
  if (s - s !== 0) return;
  let e = Math.abs(hi) >= Math.abs(p) ? hi - s + p : p - s + hi;
  if (nu !== 1 && nu !== -1) {
    const cx = SPLIT * x, xh = cx - (cx - x), xl = x - xh;
    const cn = SPLIT * nu, nh = cn - (cn - nu), nl = nu - nh;
    e += nh * xh - p + nh * xl + nl * xh + nl * xl;
  }
  HE[1] += e + nu * xLo;
}

// The physical inputs and the constitutive evaluations alone (no scatter): rates and amounts.
export function evaluateLaws(model, u, uLo, Vhat, ws) {
  assemblyWork.laws++;
  const K = kernelOf(model.layout), { slopes, slope, rate, amount, xs } = ws;
  const { law, params, store, index, offset, inStart, constant, dStart, dT, dW, sStart, sS, sW } = K;
  for (let r = 0; r < K.records; r++) {
    const i0 = inStart[r], m = inStart[r + 1] - i0, x = xs[m];
    for (let k = 0; k < m; k++) {
      const i = i0 + k;
      HE[0] = constant[i]; HE[1] = 0;
      for (let d = dStart[i]; d < dStart[i + 1]; d++) term(dW[d], Vhat[dT[d]], 0);
      for (let j = sStart[i]; j < sStart[i + 1]; j++) { const q = sS[j]; term(sW[j], u[q], uLo ? uLo[q] : 0); }
      x[k] = HE[0] + HE[1];
    }
    const v = law[r].value(params[r], x, slope);
    if (store[r]) amount[index[r]] = v; else rate[index[r]] = v;
    const o = offset[r];
    for (let k = 0; k < m; k++) slopes[o + k] = slope[k];
  }
  // (each light's channels at the sample's multiple of the definition's rate)
  for (let j = 0; j < K.lamps.length; j++) rate[K.lamps[j]] *= Vhat[K.lampDrive[j]];
}

// Accumulate one physical contribution, including a slot's low word when available.
function scatter(ws, r, w, v, lo = 0) {
  const { Fhi, Flo, scaleAll } = ws;
  HE[0] = Fhi[r]; HE[1] = Flo[r];
  term(w, v, lo);
  Fhi[r] = HE[0]; Flo[r] = HE[1];
  scaleAll[r] += Math.abs(w * v);
}

export function evaluate(model, u, uLo, Vhat, ws) {
  const L = model.layout, { holds, ties, closures, chargeBox, chargeReadbacks, stencils } = L;
  const { Fhi, Flo, Fall, Sall, scaleAll, rate, amount, Q } = ws;
  assemblyWork.evaluations++;
  evaluateLaws(model, u, uLo, Vhat, ws);
  Fhi.fill(0); Flo.fill(0); Sall.fill(0); scaleAll.fill(0); Q.fill(0);
  const K = kernelOf(L), { cSlot, cIndex, cLaw, eStart, eRow, eW } = K;
  for (let c = 0; c < K.channels; c++) {
    const slot = cSlot[c], r = slot >= 0 ? u[slot] : rate[cIndex[c]], lo = slot >= 0 && uLo ? uLo[slot] : 0;
    for (let e = eStart[c]; e < eStart[c + 1]; e++) {
      const row = eRow[e], w = eW[e];
      HE[0] = Fhi[row]; HE[1] = Flo[row];
      term(w, r, lo);
      Fhi[row] = HE[0]; Flo[row] = HE[1];
      scaleAll[row] += Math.abs(w * r);
    }
    if (slot >= 0 && cLaw[c]) {
      scatter(ws, slot, 1, u[slot], uLo ? uLo[slot] : 0);
      scatter(ws, slot, -1, rate[cIndex[c]]);
    }
  }
  const { stIndex, stRow, stGauss, stCharge, stTerminal } = K;
  for (let k = 0; k < K.stores; k++) {
    const a = amount[stIndex[k]], row = stRow[k], gauss = stGauss[k], charge = stCharge[k];
    if (row >= 0) Sall[row] += a;
    if (gauss >= 0 && charge !== 0) scatter(ws, gauss, -charge, a);
    if (stTerminal[k] >= 0) Q[stTerminal[k]] += charge * a;
  }
  for (const t of ties) {
    scatter(ws, t.slot, 1, affine(t.input, u, uLo, Vhat, ws.acc));
    scaleAll[t.slot] += magnitude(t.input, u, Vhat);
  }
  for (const h of holds) {
    if (!h.neutral) continue;
    for (const st of chargeBox.get(h.box) ?? []) scatter(ws, h.slot, st.charge, amount[st.index]);
  }
  for (const cl of closures) {
    scatter(ws, cl.slot, 1, cl.constant);
    for (const { store, w } of cl.stores) scatter(ws, cl.slot, w, amount[store.index]);
    for (const [t, w] of cl.terms) scatter(ws, cl.slot, w, u[t], uLo ? uLo[t] : 0);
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
  const { srcJ, multJ, srcM, normJ } = stencils, slopes = ws.slopes, coefJ = ws.coefJ, rowJ = ws.rowJ;
  rowJ.fill(0);
  const { jStart, jRow, jW, jrStart, jrRow, jrW } = K;
  for (let j = 0; j < coefJ.length; j++) {
    const c = coefJ[j] = srcJ[j] >= 0 ? multJ[j] * slopes[srcJ[j]] : multJ[j];
    const size = Math.abs(c) * normJ[j];
    for (let k = jStart[j]; k < jStart[j + 1]; k++) rowJ[jRow[k]] += jW[k] * size;
  }
  const { multM, multMV } = stencils;
  for (let j = 0; j < ws.coefM.length; j++) ws.coefM[j] = srcM[j] >= 0 ? multM[j] * slopes[srcM[j]] : multM[j];
  const { srcJr, multJr, srcMr, srcMq, multMq, normJr } = stencils, rowJr = ws.rowJr;
  rowJr.fill(0);
  for (let j = 0; j < ws.coefJr.length; j++) {
    const c = ws.coefJr[j] = srcJr[j] >= 0 ? multJr[j] * slopes[srcJr[j]] : multJr[j];
    const size = Math.abs(c) * normJr[j];
    for (let k = jrStart[j]; k < jrStart[j + 1]; k++) rowJr[jrRow[k]] += jrW[k] * size;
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
// Each family's stencils that read V̂_t, per layout, made once: [list (0: the family's own, 1: its
// drive-only twin), j, w (the stencil's drive weight on t, summed over its slots as below), the
// scatter's slots and weights], in the order the loop below visits them. (A landing's reading took
// eight of these a terminal, each a walk over every stencil: 3.5% of the CV's time.)
const driveLists = new WeakMap();
function driveList(S, which, t) {
  let byKey = driveLists.get(S);
  if (!byKey) driveLists.set(S, byKey = new Map());
  const key = `${which} ${t}`;
  let list = byKey.get(key);
  if (list) return list;
  const [a, , b] = FAMILIES[which];
  list = [];
  [S[a], S[b]].forEach((stencils, family) => {
    for (let j = 0; j < stencils.length; j++) {
      const d = stencils[j].drive;
      if (!d) continue;
      let w = 0;
      for (let k = 0; k < d.slots.length; k++) if (d.slots[k] === t) w += d.weights[k];
      if (w === 0) continue;
      list.push({ family, j, w, slots: stencils[j].scatter.slots, weights: stencils[j].scatter.weights });
    }
  });
  byKey.set(key, list);
  return list;
}
export function driveDerivative(model, ws, which, t, out) {
  const [, ca, , cb] = FAMILIES[which], list = driveList(model.layout.stencils, which, t);
  const coefA = ws[ca], coefB = ws[cb];
  out.fill(0);
  for (let i = 0; i < list.length; i++) {
    const { family, j, w, slots, weights } = list[i], c = (family === 0 ? coefA : coefB)[j] * w;
    for (let k = 0; k < slots.length; k++) out[slots[k]] += weights[k] * c;
  }
  return out;
}
