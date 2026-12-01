// Closed charge clusters, and the one rule for them in time (a jump's projection, h = 0, and every
// step, h > 0).
//
// CONTRACT
//
// closedClusters(L, { eligible, frees, counts, bulk }) → [{ gauss, row, sources }]: Gauss rows joined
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
// z its gauge (a level's charge). eligible(g): which Gauss rows may join; frees(st), counts(st):
// store predicates.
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
// rates), in the step less (b/h)·ΔQ_old, the history term, so that with the cluster's balance rows
// it says exactly that Q doesn't change (Σ z·(each balance row) = a·ΔQ − b·ΔQ_old + h·Σ z·F): the
// start's neutrality carried, not repaired, and a row of order one at every h.
export function closedClusters(L, { eligible, frees, counts, bulk = false }) {
  const parent = new Map(), find = (x) => { while (parent.get(x) !== x) x = parent.get(x); return x; };
  const open = new Set();
  for (let g = 0; g < L.n; g++) if (L.rowKind[g] === 'gauss' && eligible(g)) parent.set(g, g);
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
  for (const st of L.stores) if (parent.has(st.gauss) && st.charge !== 0 && frees(st)) open.add(st.gauss);
  const roots = new Map();
  for (const g of parent.keys()) {
    const r = find(g);
    if (!roots.has(r)) roots.set(r, { rows: [], open: false });
    const e = roots.get(r);
    e.rows.push(g);
    if (open.has(g)) e.open = true;
  }
  const out = [];
  for (const { rows, open: isOpen } of roots.values()) {
    if (isOpen) continue;
    const inCluster = new Set(rows), weights = new Map();
    for (const st of L.stores) if (inCluster.has(st.gauss) && counts(st)) weights.set(st.row, L.gauge[st.row]);
    if (!weights.size) continue;
    out.push({ gauss: rows, row: rows[rows.length - 1], sources: [...weights] });
  }
  return out;
}
