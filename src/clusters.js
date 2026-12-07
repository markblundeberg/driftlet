// Closed charge clusters, and the one rule for them in time (a jump's projection, h = 0, and every
// step, h > 0).
//
// CONTRACT
//
// closedClusters(L, { eligible, frees, counts, bulk, joins }) → [{ gauss, row, sources, charge, neutral }]: Gauss rows joined
// by charge channels with a law (a membrane, a diffuse layer's charge, an inner gap: a face's, with no
// support over segments), and by a balance row their counted stores share (a shared tie's: the two
// edges of a Donnan face, an equilibrium link's rows summed), into clusters, each closed when none of
// its rows is touched by a bulk displacement (support over segments: a field, its charge free to move
// to its edges), a terminal's readback, a channel leaving the eligible rows, or a store `frees` says lets charge in. With bulk
// true a bulk displacement joins its rows as a face's channel does (the reading at h = 0,
// step-equation.js: a field's charge moves to its edges, and where every edge is a conductor's face
// with no terminal reading it, the Fe³⁺/Fe²⁺ cell's electrolyte between its two metals, the cluster
// is still closed). For each closed cluster with a store `counts` keeps: `gauss`, its rows; `row`,
// the one Gauss row to replace (its last); `sources`, [[balance row, z]] of the counted stores' rows,
// z its gauge (a level's charge); `charge`, the rows its stores book their charge on (its Gauss rows,
// and a neutral box's readback, below); `neutral`, whether one of its rows is a neutral box's. eligible(g): which Gauss rows may join; frees(st), counts(st):
// store predicates. joins(st) (optional): for a store that books charge from a terminal whose V is an
// unknown (a plate of a port held at a current), that terminal's row, else null: such a store neither
// opens its cluster nor counts in it; every Gauss row a terminal's stores book on joins one cluster,
// and the terminal's row is one of its sources at its gauge (its storage the plates' charge, its rate
// the source's: the reading's equation, step-equation.js, for a floating gate over a strictly neutral
// region, loose-ends 3 item 7).
// A box held neutral (a 'bulk' contact's end node: its row the box's charge, its Gauss balance a
// readback, the terminal's charge) is a charge row too: its stores book on that readback, which is
// read here as the neutrality row. Where a species there is held (an equilibrium link), its store sits
// on the hold's readback, so `frees` opens it: the hold supplies whatever charge neutrality needs.
// Where every charged species there is a solved balance (each passed at a rate), neutrality and the
// kept amounts fix one charge twice and nothing sets the box's φ̂: a cluster of one, as a strictly
// neutral node (its continuity row in neutrality's place; Stage 4's B4b, a 'bulk' contact whose
// majority carrier passes by a conductance or a velocity, every step refused before).
//
// Why: a closed cluster's charge Q is its counted stores' z-weighted amounts (its charge channels
// cancel inside it, its Gauss rows summing to −Q), and its Gauss rows fix it while nothing in them
// sets the current through it. A strictly neutral (ε = 0) node is such a cluster alone, a face
// between two such sides (a membrane's, a Donnan face's with its links shared, or a conductor's face
// on an analytic layer) a larger one. Its potential
// φ̂ + λ (every η_i + z_i·λ on it) moves no amount: only the transport through it, h × its flux in a
// step's rows, can set it, so as h → 0 the step's matrix goes singular, and the jump's projection,
// which keeps every amount, is the h = 0 case itself.
//
// The rule (projectStart in step-start.js, stepEquation in step-equation.js): one Gauss row of each
// closed cluster becomes its charge continuity, Σ z·F over its sources' rows (F their net outflow
// rates). The time discretization of the cluster's summed balances is
// a·ΔQ − b·ΔQ_old + h·Σ z·F = 0. With all terminal voltages prescribed, the replacement directly
// enforces Σ z·F = 0. Charge roundoff left in the previous increment follows the homogeneous
// recurrence ΔQ = (b/a)·ΔQ_old. With I or R rows the step keeps its history term b·ΔQ_old/h.
// Pure floating plates whose terminal voltage is a border unknown. For these the
// terminal row can hold continuity across the whole window. Its storage must
// be exactly the charge booked on eligible Gauss boxes: no held ionic storage,
// contact readback, or folded conductor rows.
export function floatingPlateSlots(L) {
  const slots = new Map();
  for (const st of L.stores) {
    const t = st.terminal, slot = L.terminalSlot[t];
    if (t >= 0 && slot >= 0 && L.block[slot] < 0 && !L.terminalFold[t].length) slots.set(t, slot);
  }
  if (slots.size) {
    for (const rb of L.chargeReadbacks) slots.delete(rb.terminal);
    for (const st of L.stores) {
      if (st.row >= L.n && st.charge) slots.delete(L.readbacks[st.row - L.n].terminal);
      if (st.terminal >= 0 && L.rowKind[st.gauss] !== 'gauss') slots.delete(st.terminal);
    }
  }
  return slots;
}

export function closedClusters(L, { eligible, frees, counts, bulk = false, joins = () => null }) {
  const parent = new Map(), find = (x) => { while (parent.get(x) !== x) x = parent.get(x); return x; };
  const open = new Set();
  // (a neutral box's stores book its charge on its Gauss readback: read as its neutrality row)
  const alias = new Map((L.holds ?? []).filter((h) => h.neutral).map((h) => [h.box, h.slot]));
  const gaussOf = (st) => alias.get(st.gauss) ?? st.gauss;
  for (let g = 0; g < L.n; g++) if ((L.rowKind[g] === 'gauss' || L.rowKind[g] === 'neutrality') && eligible(g)) parent.set(g, g);
  for (const c of L.channels) {
    // (a charge channel with a slot and no law, a pinned face's kept displacement D, is skipped: it
    // would join its Gauss rows like any other. No built-in device reaches it, beside an ε = 0 side
    // a pinned face is refused at definition, in either tie mode; a records-level extension would.
    // The 2C review's finding 9.)
    if (c.carries !== 'charge' || !c.law) continue;
    const rows = Array.from(c.rows).filter((r) => parent.has(r));
    if (c.readback.length || rows.length !== c.rows.length || (c.support.length && !bulk)) { for (const r of rows) open.add(r); continue; }
    for (let k = 1; k < rows.length; k++) parent.set(find(rows[k]), find(rows[0]));
  }
  // (Gauss rows whose counted stores share a balance row are one cluster: a shared tie's, an
  // equilibrium link across a Donnan face, sums its two edges' balance rows into one, so only their
  // charges together are a row's to keep. Alone, each edge's continuity read the other's flux through
  // its summed row: every jump across a strictly neutral Donnan face, "singular Schur complement")
  const byRow = new Map();
  for (const st of L.stores) {
    if (!parent.has(st.gauss) || st.charge === 0 || !counts(st)) continue;
    if (byRow.has(st.row)) parent.set(find(st.gauss), find(byRow.get(st.row)));
    else byRow.set(st.row, st.gauss);
  }
  // (a store of no charge, a neutral species' in the box, lets none in, whatever frees says)
  const joined = new Map();
  for (const st of L.stores) {
    const g = gaussOf(st);
    if (!parent.has(g) || st.charge === 0) continue;
    const t = joins(st);
    if (t !== null && t !== undefined) {
      if (joined.has(t)) parent.set(find(g), find(joined.get(t))); else joined.set(t, g);
      continue;
    }
    if (frees(st)) open.add(g);
  }
  const roots = new Map();
  for (const g of parent.keys()) {
    const r = find(g);
    if (!roots.has(r)) roots.set(r, { rows: [], open: false });
    const e = roots.get(r);
    e.rows.push(g);
    if (open.has(g)) e.open = true;
  }
  // (each Gauss row's stores, and each slot's aliases, in their lists' order: a cluster reads its own
  // rows' alone, where a sweep of every store per cluster was O(n²) with a cluster at every node, a
  // strictly neutral electrolyte's: membrane's carry, 2.0/speed-a)
  const storesOf = new Map(), aliasesOf = new Map();
  for (const st of L.stores) { const g = gaussOf(st); if (!storesOf.has(g)) storesOf.set(g, []); storesOf.get(g).push(st); }
  [...alias].forEach(([rb, s], k) => { if (!aliasesOf.has(s)) aliasesOf.set(s, []); aliasesOf.get(s).push([k, rb]); });
  const out = [];
  for (const { rows, open: isOpen } of roots.values()) {
    if (isOpen) continue;
    const inCluster = new Set(rows), weights = new Map();
    const own = rows.flatMap((g) => storesOf.get(g) ?? []).sort((x, y) => x.index - y.index);
    for (const st of own) if (joins(st) === null && counts(st)) weights.set(st.row, L.gauge[st.row]);
    for (const [ts, g] of joined) if (inCluster.has(g)) weights.set(ts, L.gauge[ts]);
    if (!weights.size) continue;
    const charge = [...rows, ...rows.flatMap((g) => aliasesOf.get(g) ?? []).sort((x, y) => x[0] - y[0]).map(([, rb]) => rb)];
    out.push({ gauss: rows, row: rows[rows.length - 1], sources: [...weights], charge, neutral: rows.some((r) => L.rowKind[r] === 'neutrality') });
  }
  return out;
}
