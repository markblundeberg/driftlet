// Algebraic projection at the accepted initial controls. Preserve the specified seed in each
// independently storing compartment (otherwise its cold guess's amount). Across an ideal
// link, prescribe the sum and solve the tie. The remaining balance rows in that compartment
// set its link fluxes to zero for this projection. Those fluxes are recomputed in the first
// real step. Gauss, plate stores, neutrality and the non-species algebraic rows are unchanged.
// With a pre-jump sample, constrain finite storage changes instead of imposing cold seeds. A
// terminal driven by a current or through a resistance keeps its storage (its supplies' and its
// charge), the cold start's at t0, the sample's before a jump: it passes no impulse (behind a
// conductor its row is the current through the metal instead, the metal's charge its face node's).
// A compartment whose only stores are a conductor's face charges keeps its level, not its amount:
// the electrolyte behind it would float. A state (a gate's fraction) keeps its amount: a gate
// doesn't jump.
import { evaluate } from './assemble.js';
import { compileOperator } from './operator.js';
import { form } from './forms.js';
import { coldStart } from './start.js';

export function projectStart(model, x, newton, before, changes) {
  const L = model.layout, D = model.facts;
  if (before) {
    x.u.set(before.u);
    x.uLo.set(before.uLo);
  } else {
    const cold = coldStart(model, x.V);
    x.u.set(cold.u);
    x.uLo.set(cold.uLo);
    evaluate(model, x.u, x.uLo, x.V, x.ws);
  }
  const increment = before && new Float64Array(L.stores.length);
  const plate = before && new Float64Array(D.nt);
  // (a state's row, a gate's, is in no compartment: it is one of its own, keeping its amount, a
  // gate's fraction, through the projection, as a closed compartment keeps its inventory)
  const lists = [...D.compartments.lists], id = Int32Array.from(D.compartments.id);
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'state') { id[r] = lists.length; lists.push([r]); }
  const groups = lists.map(() => []);
  for (const st of L.stores) if (st.row >= 0 && st.row < L.n) groups[id[st.row]].push(st);
  const keep = new Uint8Array(L.n).fill(1), owner = new Int32Array(L.n).fill(-1);
  const Drows = [], Prows = [], terms = [], merge = new Uint8Array(L.sizes.length);
  for (let j = 0; j < groups.length; j++) {
    const stores = groups[j];
    if (!stores.length) continue;
    const rows = lists[j];
    for (const row of rows) if (row < L.n) keep[row] = 0;
    if (rows.some((row) => row >= L.n)) continue; // this compartment's level is held
    const row = rows[0];
    const one = form([row], [1]);
    // a conductor's carrier, which stores nothing in its bulk: its compartment's only stores are its
    // faces' surface charges, each booked in the electrolyte edge's Gauss row (straddling two
    // nodes). Its level is kept, not its amount. Behind it the electrolyte would float, its φ̂ fixed
    // only up to a constant once every amount is, its one tie to the contact the metal's ohmic
    // link, a rate (the metal's RC, ~1e-14 s, is the first step's): nothing in it changes at the
    // jump itself. (Straddling as declared, layout's straddles: a face's far-side stores book their
    // charge in the near side's Gauss row across a shared tie of φ̂, and a compartment holding them
    // keeps its amount. Read from the slots' nodes, those had been pinned too, and the traps'
    // inventory at a pn junction's face came out 479 times its seed.)
    if (stores.every((st) => st.straddles)) {
      Prows.push({ row, level: before ? before.u[row] + before.uLo[row] : x.u[row] + x.uLo[row] });
      terms.push({ stencil: { scatter: one, form: one }, unit: true });
      continue;
    }
    const targets = Float64Array.from(stores, (s) => before ? before.ws.amount[s.index] :
      Number.isFinite(s.seed) ? s.seed : x.ws.amount[s.index]);
    const target = targets.reduce((total, a) => total + a, 0);
    Drows.push({ row, stores, targets, target });
    let lo = L.block[row], hi = lo;
    for (const st of stores) {
      for (let k = 0; k < st.inputs.length; k++) {
        const f = st.inputs[k].form;
        if (!f.slots.length) continue;
        terms.push({ stencil: { scatter: one, form: f }, slope: st.offset + k });
        for (const s of f.slots) { if (L.block[s] < 0) continue; lo = Math.min(lo, L.block[s]); hi = Math.max(hi, L.block[s]); }
      }
    }
    for (let b = lo; b < hi; b++) merge[b] = 1;
    owner[row] = j;
  }
  // A terminal driven by a current or through a resistance: its row stores (its held boxes'
  // supplies' storage and its charge Q, both moving with its V), so it keeps its storage, the cold
  // start's (its V at equilibrium's, a plate at that charge) or, at a jump, the sample's before
  // it: a held current charges it from there, through the first steps.
  const Trows = [], { terminalSlot } = L;
  // (a terminal behind a conductor, its row folded: the metal's charge is its face node's store,
  // held there, so the terminal's own row is the unfolded one, the current through the metal, an
  // algebraic row: at a jump its V moves by the metal's ohmic drop alone)
  const unfold = terminalSlot.map((ts, t) => ts >= 0 && L.terminalFold[t].length > 0);
  terminalSlot.forEach((ts, t) => {
    if (ts < 0 || unfold[t]) return;
    keep[ts] = 0;
    const stencils = [];
    L.stencils.M.forEach((st, j) => { if (st.scatter.slots.length === 1 && st.scatter.slots[0] === ts) stencils.push(j); });
    const rows = new Map([...L.readbacks.filter((rb) => rb.kind === 'supply' && rb.terminal === t).map((rb) => [rb.index, rb.gauge]), ...L.terminalFold[t]]);
    const held = L.stores.filter((st) => rows.has(st.row));
    Trows.push({ ts, t, stencils, held, gauge: held.map((st) => rows.get(st.row)), target: x.ws.S[ts] });
    for (const j of stencils) {
      const f = L.stencils.M[j].form;
      terms.push({ stencil: { scatter: L.stencils.M[j].scatter, form: f }, coefM: j });
      // (a global terminal voltage is the border's, in no block)
      for (const s of f.slots) { if (L.block[ts] < 0 || L.block[s] < 0) continue; const lo = Math.min(L.block[ts], L.block[s]), hi = Math.max(L.block[ts], L.block[s]); for (let b = lo; b < hi; b++) merge[b] = 1; }
    }
  });
  const sizes = [];
  for (let b = 0, n = 0; b < L.sizes.length; b++) {
    n += L.sizes[b];
    if (!merge[b]) { sizes.push(n); n = 0; }
  }

  const links = new Map(L.channels.filter((c) => c.join === 'equilibrium' && c.carries === 'species').map((c) => [c.slot, c]));
  const J = [], indices = [], foldJ = new Set(L.stencils.foldJ ?? []);
  for (let j = 0; j < L.stencils.J.length; j++) {
    if (foldJ.has(j)) continue;
    const stencil = L.stencils.J[j], { slots, weights } = stencil.scatter;
    const isLink = L.stencils.srcJ[j] < 0 && stencil.form.slots.length === 1 && links.has(stencil.form.slots[0]);
    const rows = [], w = [];
    for (let k = 0; k < slots.length; k++) {
      const row = slots[k];
      if (keep[row] || (isLink && owner[row] < 0)) { rows.push(row); w.push(weights[k]); }
    }
    if (rows.length) {
      J.push({ form: stencil.form, scatter: form(rows, w) });
      indices.push(j);
    }
  }
  const plan = compileOperator({ sizes, border: L.border, J, fixed: terms.map((t) => t.stencil) });
  const F = new Float64Array(L.n), scale = new Float64Array(L.n), sensitivity = new Float64Array(L.n);
  const coefficients = { J: new Float64Array(J.length), fixed: new Float64Array(terms.length) };
  const equation = {
    F, scale, sensitivity,
    residual(point) {
      const { ws, u, uLo } = point;
      if (before) changes(before, point, increment, plate);
      for (let r = 0; r < L.n; r++) {
        F[r] = keep[r] ? ws.F[r] : 0;
        scale[r] = keep[r] ? ws.scale[r] : 0;
        sensitivity[r] = keep[r] ? ws.rowJ[r] : 0;
      }
      terminalSlot.forEach((ts, t) => { if (unfold[t]) for (const [r, w] of L.terminalFold[t]) F[ts] -= w * ws.F[r]; });
      for (const c of links.values()) {
        const rate = u[c.slot] + uLo[c.slot];
        for (let k = 0; k < c.rows.length; k++) {
          const r = c.rows[k];
          if (keep[r] || owner[r] >= 0) continue;
          F[r] -= c.nu[k] * rate;
          scale[r] += Math.abs(c.nu[k] * rate);
        }
      }
      for (const { row, level } of Prows) {
        F[row] = (u[row] - level) + uLo[row];
        scale[row] = Math.abs(level) + 1;
        sensitivity[row] = 1;
      }
      for (const { ts, t, held, gauge, target } of Trows) {
        if (before) {
          let d = plate[t];
          held.forEach((st, k) => { d += gauge[k] * increment[st.index]; });
          F[ts] = d;
        } else F[ts] = ws.S[ts] - target;
        scale[ts] = Math.abs(target) + Math.abs(ws.S[ts]);
        sensitivity[ts] = Math.abs(ws.S[ts]);
      }
      for (const { row, stores, targets, target } of Drows) {
        scale[row] = target;
        for (let k = 0; k < stores.length; k++) {
          const amount = ws.amount[stores[k].index];
          F[row] += before ? increment[stores[k].index] : amount - targets[k];
          scale[row] += Math.abs(amount);
          sensitivity[row] += Math.abs(amount);
        }
      }
    },
    bind({ ws }) {
      for (let j = 0; j < J.length; j++) coefficients.J[j] = ws.coefJ[indices[j]];
      for (let j = 0; j < terms.length; j++) coefficients.fixed[j] = terms[j].unit ? 1 : terms[j].coefM !== undefined ? ws.coefM[terms[j].coefM] : ws.slopes[terms[j].slope];
      return plan.bind(coefficients);
    },
    check() {
      if (!before) return null;
      for (const { row, target } of Drows) {
        if (Math.abs(F[row]) > 128 * Number.EPSILON * target + Number.MIN_VALUE) {
          return `the jump changes the independent inventory at ${L.keys[row]}`;
        }
      }
      for (const { ts, t } of Trows) {
        if (Math.abs(F[ts]) > 128 * Number.EPSILON * scale[ts] + Number.MIN_VALUE) return `the jump changes terminal ${model.terminals[t].name}'s charge (a held current, or a resistance, passes no impulse)`;
      }
      return null;
    },
  };
  return newton(equation, x);
}
