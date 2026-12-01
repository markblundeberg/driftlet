// Stable changes of the storage primitives between two assembled samples {u, uLo, V, ws}.
// A sample's V is in thermal units and ws is its physical assembly. Finite differences of
// the affine inputs keep sub-ulp potential steps. The constitutive change belongs to the law,
// not to its storage Jacobian. A law that says pathChange: true gets its inputs at the step's start
// too (change(p, dx, before, after, x0)), to integrate its slopes along a small step
// (kernels/path.js). Plate readbacks change by the same Gauss terms as assemble.js.
// All outputs and scratch belong to the caller.
import { addTerm } from './kernels/sum.js';
import { affine } from './assemble.js';

export function affineChange(x, before, after, acc) {
  acc.fill(0);
  for (let k = 0; k < x.drive.length; k++) {
    const t = x.drive[k][0], w = x.drive[k][1];
    addTerm(acc, w, after.V[t], 0);
    addTerm(acc, -w, before.V[t], 0);
  }
  const { slots, weights } = x.form;
  for (let j = 0; j < slots.length; j++) {
    const k = slots[j], w = weights[j];
    addTerm(acc, w, after.u[k], after.uLo[k]);
    addTerm(acc, -w, before.u[k], before.uLo[k]);
  }
  return acc[0] + acc[1];
}

const flats = new WeakMap();
function flatInputs(L) {
  let f = flats.get(L);
  if (f) return f;
  const inputs = L.stores.flatMap((st) => st.inputs);
  const inStart = new Int32Array(L.stores.length + 1);
  L.stores.forEach((st, k) => { inStart[k + 1] = inStart[k] + st.inputs.length; });
  const dStart = new Int32Array(inputs.length + 1), sStart = new Int32Array(inputs.length + 1);
  inputs.forEach((x, i) => { dStart[i + 1] = dStart[i] + x.drive.length; sStart[i + 1] = sStart[i] + x.form.slots.length; });
  f = {
    inStart, dStart, sStart,
    dT: Int32Array.from(inputs.flatMap((x) => x.drive.map(([t]) => t))), dW: Float64Array.from(inputs.flatMap((x) => x.drive.map(([, w]) => w))),
    sS: Int32Array.from(inputs.flatMap((x) => Array.from(x.form.slots))), sW: Float64Array.from(inputs.flatMap((x) => Array.from(x.form.weights))),
    plateOf: Int32Array.from(L.stores, (st) => (st.gauss >= L.n ? L.readbacks[st.gauss - L.n].terminal : -1)),
  };
  flats.set(L, f);
  return f;
}

export function storagePlan(model) {
  const L = model.layout;
  const charges = L.channels.filter((c) => c.carries === 'charge' && c.readback.length);
  for (const rec of [...L.stores, ...charges]) {
    if (rec.law && typeof rec.law.change !== 'function') {
      throw new RangeError(`${rec.record} › ${rec.id}: the law ${rec.law.name} needs a finite change for time stepping`);
    }
  }
  const dx = Array.from({ length: L.arity + 1 }, (_, k) => new Float64Array(k));
  const x0 = Array.from({ length: L.arity + 1 }, (_, k) => new Float64Array(k));
  const acc = new Float64Array(2);
  // (the inputs at the step's start too, for a law whose change integrates its slopes along the
  // step: kernels/path.js)
  const startOf = (inputs, before) => { const x = x0[inputs.length]; for (let k = 0; k < x.length; k++) x[k] = affine(inputs[k], before.u, before.uLo, before.V, acc); return x; };
  // The stores' inputs in flat arrays (their drive and slot terms, in the records' order), so each
  // change is affineChange's terms, the same additions in the same order, without the walk through
  // objects; and each store's plate: its terminal, or its Gauss readback's. (Made once per layout:
  // advance makes a plan each call, and at a landing a step that was 8% of a recorded CV.)
  const { inStart, dStart, sStart, dT, dW, sS, sW, plateOf } = flatInputs(L);
  return function changes(before, after, stores, plates) {
    plates.fill(0);
    const bu = before.u, buLo = before.uLo, bV = before.V, au = after.u, auLo = after.uLo, aV = after.V;
    for (let q = 0; q < L.stores.length; q++) {
      const st = L.stores[q], i0 = inStart[q], x = dx[inStart[q + 1] - i0];
      for (let k = 0; k < x.length; k++) {
        const i = i0 + k;
        acc[0] = 0; acc[1] = 0;
        for (let d = dStart[i]; d < dStart[i + 1]; d++) {
          const t = dT[d], w = dW[d];
          addTerm(acc, w, aV[t], 0);
          addTerm(acc, -w, bV[t], 0);
        }
        for (let j = sStart[i]; j < sStart[i + 1]; j++) {
          const m = sS[j], w = sW[j];
          addTerm(acc, w, au[m], auLo[m]);
          addTerm(acc, -w, bu[m], buLo[m]);
        }
        x[k] = acc[0] + acc[1];
      }
      const j = st.index, d = st.law.change(st.params, x, before.ws.amount[j], after.ws.amount[j], st.law.pathChange ? startOf(st.inputs, before) : null);
      stores[j] = d;
      if (st.terminal >= 0) plates[st.terminal] += st.charge * d;
      if (plateOf[q] >= 0) plates[plateOf[q]] -= st.charge * d;
    }
    for (const c of charges) {
      let d;
      if (c.slot >= 0) {
        const s = c.slot;
        acc.fill(0);
        addTerm(acc, 1, after.u[s], after.uLo[s]);
        addTerm(acc, -1, before.u[s], before.uLo[s]);
        d = acc[0] + acc[1];
      } else {
        const x = dx[c.inputs.length];
        for (let k = 0; k < x.length; k++) x[k] = affineChange(c.inputs[k], before, after, acc);
        const j = c.index;
        d = c.law.change(c.params, x, before.ws.rate[j], after.ws.rate[j], c.law.pathChange ? startOf(c.inputs, before) : null);
      }
      for (const { h, nu } of c.readback) plates[L.readbacks[h].terminal] -= nu * d;
    }
  };
}
