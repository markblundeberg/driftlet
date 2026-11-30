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
  return function changes(before, after, stores, plates) {
    plates.fill(0);
    for (const st of L.stores) {
      const x = dx[st.inputs.length];
      for (let k = 0; k < x.length; k++) x[k] = affineChange(st.inputs[k], before, after, acc);
      const j = st.index, d = st.law.change(st.params, x, before.ws.amount[j], after.ws.amount[j], st.law.pathChange ? startOf(st.inputs, before) : null);
      stores[j] = d;
      if (st.terminal >= 0) plates[st.terminal] += st.charge * d;
      if (st.gauss >= L.n) plates[L.readbacks[st.gauss - L.n].terminal] -= st.charge * d;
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
