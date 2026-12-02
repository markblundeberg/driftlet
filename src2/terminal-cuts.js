// A terminal's row read at a cut, for every Newton that solves a current- or resistance-driven
// terminal's row: the steady solve (steady.js), advance's steps (step-equation.js) and branch's
// corrector (branch.js).
//
// Where a terminal's voltage is an unknown (a held current, a source behind R) its row is the
// current at its contact box: Σ z·(the held boxes' supplies), each a rate rounded at its own gross,
// which at an ohmic contact is the majority carriers' drift and diffusion, ~5e10 A/m² cancelling to
// a reverse diode's 1e-6 (the drives' cold review, finding 3: 28 of 90 held currents refused where
// the voltage-held route answered; in advance, a step of 100 s or more stalled at the same currents).
// Summed with z times every balance row on the terminal's side of a cut between two nodes, the row is
// the same equation (a row operation: the rows it adds are all kept) and reads the charge carried
// across the cut: transfers and charge-neutral reactions within the side cancel exactly in the
// stencils' integer weights, and its residual is summed, compensated, from the rates of the channels
// with a net weight alone (and, in a step, the weighted storage changes). The cut is the one whose
// crossing channels have the least conductance (each rate's rounding scale), chosen from a state:
// across a junction's depletion region, not in a majority region. As an island's level, the voltage
// becomes a border unknown s, its slot pinned to it (x_V − s = 0), and the summed row the border's,
// so the blocks stay tridiagonal. Two terminals, one at each end, only (a cut must separate the
// terminal from the rest); a terminal whose row a law takes (a plate's charge at held current) keeps
// it. Rows layout already folds into the terminal's row (a conductor behind its contact:
// terminalRows) keep their fold weight in the residual and add nothing to the stencils' transform.
//
// terminalCuts(model, replaced) → the terminals that take a cut (replaced: the rows laws take);
// chooseCuts(model, terminals, ws, rowBase) → [{ t, ts, terminal, at, row, weights, residualWeight,
//   channels }]: each terminal's cut (between nodes at and at + 1), its border row index rowBase + k,
//   the stencils' row weights (a Map), each row's weight in the residual, and each channel with a net
//   weight W (the charge per unit rate the summed row carries, F's sign: Σ −ν·w);
// cutTransform(cuts) → a stencil scatter's transform; cutPins(cuts) → the pins (x_V − s = 0).
import { form } from './forms.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';

export function terminalCuts(model, replaced = new Set()) {
  const L = model.layout, n = L.n, nt = model.terminals.length;
  if (nt !== 2 || !L.terminalSlot.some((s) => s >= 0)) return [];
  const nodeOf = (row) => (row < n ? L.node[row] : L.readbacks[row - n].node);
  const span = model.terminals.map(() => [Infinity, -Infinity]);
  for (const rb of L.readbacks) { span[rb.terminal][0] = Math.min(span[rb.terminal][0], rb.node); span[rb.terminal][1] = Math.max(span[rb.terminal][1], rb.node); }
  for (const st of L.stores) if (st.terminal >= 0) { span[st.terminal][0] = Math.min(span[st.terminal][0], st.box); span[st.terminal][1] = Math.max(span[st.terminal][1], st.box); }
  const left = span[0][1] < span[1][0] ? 0 : span[1][1] < span[0][0] ? 1 : -1;
  if (left < 0) return [];
  const lo = span[left][1], hi = span[1 - left][0];
  const out = [];
  model.terminals.forEach((_, t) => {
    const ts = L.terminalSlot[t];
    if (ts < 0 || replaced.has(ts) || hi - lo < 2) return;
    // each channel's ends as (row, ν, node), the side test per cut g: t's side is node ≤ g (t at the
    // left end) or node > g (the right)
    const ends = L.channels.map((c) => c.ends.map((e) => ({ row: e.row, nu: e.nu, node: e.row === ts ? -1 : nodeOf(e.row) })));
    const onSide = (node, g) => (t === left ? node <= g : node > g);
    const folded = new Map(L.terminalFold?.[t] ?? []);
    // each row's weight in the summed row: in its residual (what the row reads, rate by rate and
    // store by store), and in its stencils' transform (what layout hasn't already copied onto it)
    const weight = (row, node, g, residual = true) => {
      if (row === ts) return 1;
      if (row >= n) { const rb = L.readbacks[row - n]; return residual && rb.terminal === t && rb.kind === 'supply' ? rb.gauge : 0; }
      if (folded.has(row)) return residual ? folded.get(row) : 0;
      return L.rowKind[row] === 'balance' && onSide(node, g) ? L.gauge[row] : 0;
    };
    // A conservation law has removed its original balance. Adding that balance
    // to the terminal row can cancel the only independent current equation.
    // If no conserved combination involves this terminal, the missing balances
    // already follow from the other balances alone and cannot cancel its row.
    const involved = replaced.size && model.drive().conserved.some((law) => law.some(([s]) => s === model.facts.ns + t));
    const removed = involved ? [...replaced] : [];
    const cuts = Array.from({ length: hi - lo - 1 }, (_, k) => lo + 1 + k)
      .filter((cut) => !removed.some((r) => weight(r, nodeOf(r), cut) !== 0));
    if (cuts.length) out.push({ t, ts, cuts, ends, weight, nodeOf });
  });
  return out;
}

// The conductance of a channel to the levels and φ̂ it reads (its rate's rounding scale per RT).
function conductanceOf(L, c, ws) {
  if (c.slot >= 0 || !c.law) return 0;
  let g = 0;
  c.inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (L.kind[x.form.slots[q]] === 'level' || L.kind[x.form.slots[q]] === 'phi' || L.kind[x.form.slots[q]] === 'V') g += Math.abs(ws.slopes[c.offset + j] * x.form.weights[q]); });
  return g;
}

export function chooseCuts(model, terminals, ws, rowBase) {
  const L = model.layout, n = L.n;
  if (!terminals.length) return [];
  const g = Float64Array.from(L.channels, (c) => conductanceOf(L, c, ws));
  return terminals.map((info, k) => {
    const net = (j, cut) => { let w = 0; for (const e of info.ends[j]) w -= e.nu * info.weight(e.row, e.node, cut); return w; };
    let best = -1, bestScale = Infinity;
    for (const cut of info.cuts) {
      let scale = 0;
      for (let j = 0; j < L.channels.length; j++) { const w = net(j, cut); if (w !== 0) scale += Math.abs(w) * g[j]; }
      if (scale < bestScale) { bestScale = scale; best = cut; }
    }
    const nodeOfRow = (r) => (r === info.ts ? -1 : info.nodeOf(r));
    const weights = new Map();
    for (let r = 0; r < n; r++) { const w = info.weight(r, nodeOfRow(r), best, false); if (w !== 0) weights.set(r, w); }
    const channels = [];
    L.channels.forEach((c, j) => { const w = net(j, best); if (w !== 0) channels.push([c, w]); });
    return { t: info.t, ts: info.ts, terminal: model.terminals[info.t].name, at: best, row: rowBase + k, weights, channels,
      residualWeight: (r) => info.weight(r, nodeOfRow(r), best, true) };
  });
}

// A stencil's scatter on the transformed rows: each cut terminal's row gives its equation to the
// cut's border row, which sums it with its weighted rows (internal transfers cancel exactly).
export function cutTransform(cuts) {
  if (!cuts.length) return (sc) => sc;
  const pinned = new Set(cuts.map((cut) => cut.ts));
  return (sc) => {
    let touched = false;
    const rows = [], weights = [], sums = cuts.map(() => 0);
    for (let k = 0; k < sc.slots.length; k++) {
      const r = sc.slots[k];
      cuts.forEach((cut, i) => { const w = cut.weights.get(r); if (w !== undefined) { sums[i] += w * sc.weights[k]; touched = true; } });
      if (!pinned.has(r)) { rows.push(r); weights.push(sc.weights[k]); }
    }
    if (!touched) return sc;
    cuts.forEach((cut, i) => { if (sums[i] !== 0) { rows.push(cut.row); weights.push(sums[i]); } });
    return form(rows, weights);
  };
}

export const cutPins = (cuts) => cuts.map((cut) => ({ scatter: form([cut.ts], [1]), form: form([cut.ts, cut.row], [1, -1]) }));

// A steady state's terminal current read at a cut. Every cut between neighbouring nodes carries the
// same current at a steady state (two terminals, one at each end), and each reading's rounding is
// that of the rates crossing it: at a contact box the majority carriers' drift and diffusion, which
// cancel there, so a state certified to stepTol by branch's corrector (a located fold's) read 1% off
// at a thyristor's breakover (0.0709891 A/m² for 0.0716207). cutReader(model) → null (not two
// terminals at the ends) or (ws, u, uLo) → terminal 0's current, A/m² positive into the device,
// read at the cut whose crossing channels have the least conductance at that state; terminal 1's is
// minus it.
export function cutReader(model) {
  const L = model.layout, n = L.n;
  if (model.terminals.length !== 2) return null;
  const nodeOf = (row) => (row < n ? L.node[row] : L.readbacks[row - n].node);
  const gaugeOf = (row) => (row < n ? (L.rowKind[row] === 'balance' ? L.gauge[row] : 0) : (L.readbacks[row - n].kind === 'supply' ? L.readbacks[row - n].gauge : 0));
  const span = model.terminals.map(() => [Infinity, -Infinity]);
  for (const rb of L.readbacks) { span[rb.terminal][0] = Math.min(span[rb.terminal][0], rb.node); span[rb.terminal][1] = Math.max(span[rb.terminal][1], rb.node); }
  const left = span[0][1] < span[1][0] ? 0 : span[1][1] < span[0][0] ? 1 : -1;
  if (left < 0) return null;
  const lo = span[left][1], hi = span[1 - left][0];
  // per cut g (left side: nodes ≤ g), each species channel crossing it with its net charge weight
  const byCut = new Map();
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    const nodes = c.ends.map((e) => nodeOf(e.row));
    let first = Infinity, last = -Infinity;
    for (const g of nodes) { first = Math.min(first, g); last = Math.max(last, g); }
    const a = Math.max(lo, first), b = Math.min(hi, last);
    for (let g = a; g < b; g++) {
      let w = 0;
      c.ends.forEach((e, k) => { if (nodes[k] <= g) w -= e.nu * gaugeOf(e.row); });
      if (w === 0) continue;
      if (!byCut.has(g)) byCut.set(g, []);
      byCut.get(g).push([c, w]);
    }
  }
  const cuts = [...byCut.values()], two = new Float64Array(2);
  const conductance = (c, ws) => {
    if (c.slot >= 0 || !c.law) return 0;
    let g = 0;
    c.inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (L.kind[x.form.slots[q]] !== 'flux') g += Math.abs(ws.slopes[c.offset + j] * x.form.weights[q]); });
    return g;
  };
  const sign = left === 0 ? 1 : -1; // (the charge crossing left to right enters at the left end's terminal)
  return (ws, u, uLo) => {
    let best = null, bestScale = Infinity;
    for (const list of cuts) {
      let scale = 0;
      for (const [c, w] of list) scale += Math.abs(w) * conductance(c, ws);
      if (scale < bestScale) { bestScale = scale; best = list; }
    }
    if (!best) return NaN;
    two[0] = two[1] = 0;
    for (const [c, w] of best) addTerm(two, w, c.slot >= 0 ? u[c.slot] : ws.rate[c.index], c.slot >= 0 ? uLo[c.slot] : 0);
    return sign * FARADAY * (two[0] + two[1]);
  };
}
