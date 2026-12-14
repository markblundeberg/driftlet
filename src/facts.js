// Derived facts, computed once, centrally, from the compiled records (never from a feature's
// kind). Each fact has a cadence, the thing whose change makes it
// stale, and is recomputed at that cadence and no other:
//   'definition'  with the model (compile): node kinds, stretches, compartments, incidence B,
//                 the hold ledger, charge boxes, gauge clusters and their anchoring, chains;
//   'drive'       with the drive kind (driveFacts, per solve's controls): which columns are free,
//                 the conserved combinations (and the rate a current drive prescribes them),
//                 their moieties, reached-by-a-reservoir, and per process (a reaction's
//                 channels, a terminal's exchanges of one species) the combinations only it moves;
//   'state'       with a state (stateFacts, lawRows): the amounts of every stretch and terminal,
//                 the laws' replacement rows.
//
// Definitions, over rows of the compiled layout (the solved rows, then one readback per hold):
//   a transfer is a species channel with two solved endpoints of one species, ν opposite;
//   stretches: solved balance rows joined by transfers (pure transport-connected endpoints
//     collapsed). A held box is not in any: it is its terminal's reservoir;
//   compartments: rows (balance or Gauss, solved or readback) joined by channels whose join is
//     'equilibrium' (an ideal link: a face's tie kept as a multiplier): the sets whose level an
//     ideal link makes one (a shared tie has already made its two sides one row: ties.js);
//   B: rows are the stretches, then one charge row per terminal (its charge Q_t: its plate stores
//     and its boxes' Gauss readbacks, plus the charge of its held species boxes for the inventory); columns are every species channel that isn't a transfer
//     (reactions, and exchanges: a channel with an endpoint on a held box, whose rate leaves its
//     terminal), each the sum of its declared ν (its ends' stoich, integer: a channel's scale, a
//     cross-section, multiplies its rate, not its column) over each stretch, an exchange with −(the charge it carries
//     into the device) on its terminal's charge row; then one current column per terminal, +1 on
//     its charge row (I_t/F = the charge it exchanges + dQ_t/dt). A terminal held at a voltage
//     leaves its current free; a current drive prescribes it, so n + Q/F of a monovalent ion
//     exchanged there changes at I/F;
//   the ledger: each hold supplies its held box (the readback row); no two holds may supply one
//     compartment (two pins on one level, or on one φ̂, joined by a face), refused at compile;
//   charge boxes: per Gauss row (solved or readback), the stores whose charge sits there, and the
//     charge channels in;
//   faces: each face's typed list (layout.js), its tied levels with their stretch and compartment,
//     a kept multiplier with the compartment its link joins; nothing else of a face is read;
//   gauge clusters: solved slots joined by any channel, tie, hold or store whose terms span them;
//     a cluster is anchored where some input's electrical gauge weight Σ w·gauge over its slots is
//     nonzero (it reads a potential against a terminal's V, a held level's drive term), else φ̂
//     floats there, which compile refuses.
import { addTerm } from './kernels/sum.js';
import { conservedBasis, leftNullSpace } from './integer.js';
import { CompileError } from './layout.js';

export const CADENCE = Object.freeze({
  nodeKinds: 'definition', stretches: 'definition', compartments: 'definition', incidence: 'definition',
  ledger: 'definition', chargeBoxes: 'definition', clusters: 'definition', chains: 'definition', faces: 'definition',
  free: 'drive', conserved: 'drive', moieties: 'drive', reached: 'drive', groups: 'drive',
  lawRows: 'state', // (the drive's laws, each taking the row of its largest amount at the solve's start)
  amounts: 'state', lawAmounts: 'state',
});

function unionFind(n) {
  const parent = Int32Array.from({ length: n }, (_, k) => k);
  const find = (a) => {
    while (parent[a] !== a) a = parent[a] = parent[parent[a]];
    return a;
  };
  return { find, join: (a, b) => { parent[find(a)] = find(b); } };
}
// Components as consecutive ids, in order of first appearance among `members`.
function components(uf, members, n) {
  const id = new Int32Array(n).fill(-1), seen = new Map(), lists = [];
  for (const m of members) {
    const root = uf.find(m);
    if (!seen.has(root)) { seen.set(root, lists.length); lists.push([]); }
    id[m] = seen.get(root);
    lists[id[m]].push(m);
  }
  return { id, lists };
}

export const isTransfer = (L, c) => c.carries === 'species' && c.ends.length === 2 && c.rows.length === 2 && c.nu[0] === -c.nu[1] &&
  L.species[c.rows[0]] === L.species[c.rows[1]];

export function definitionFacts(L) {
  const { n, nRows, rowKind, channels, holds, ties, stores, node, readbacks } = L;
  const balances = [], gausses = [];
  for (let s = 0; s < n; s++) (rowKind[s] === 'balance' ? balances : rowKind[s] === 'gauss' ? gausses : null)?.push(s);
  const extGauss = [...gausses, ...readbacks.filter((rb) => rb.kind === 'charge').map((rb) => rb.index)];
  const extBalance = [...balances, ...readbacks.filter((rb) => rb.kind === 'supply').map((rb) => rb.index)];

  // node kinds: where φ̂ is an unknown, a computed displacement into its row makes it a Poisson box
  const nodeOf = (r) => (r < n ? node[r] : readbacks[r - n].node);
  const nodeKinds = new Map();
  for (const g of new Set(Array.from(node).filter((g) => g >= 0))) nodeKinds.set(g, 'phi-free');
  for (const r of extGauss) nodeKinds.set(nodeOf(r), r < n ? 'neutral' : 'held');
  for (const c of channels) if (c.carries === 'charge' && c.law && c.ends.length === 2) for (const { row } of c.ends) if (row < n) nodeKinds.set(nodeOf(row), 'poisson');

  // stretches and compartments
  const sUF = unionFind(n), cUF = unionFind(nRows);
  for (const c of channels) {
    if (isTransfer(L, c)) sUF.join(c.rows[0], c.rows[1]);
    if (c.join === 'equilibrium' && c.ends.length === 2 && c.ends[0].nu === -c.ends[1].nu) cUF.join(c.ends[0].row, c.ends[1].row);
  }
  const stretches = components(sUF, balances, n);
  const compartments = components(cUF, [...extBalance, ...extGauss], nRows);
  const ns = stretches.lists.length, nt = L.terminals.length;

  // incidence B over stretches and terminal charges: one column per non-transfer species channel
  const columns = [];
  for (const c of channels) {
    if (c.carries !== 'species' || isTransfer(L, c)) continue;
    const col = new Map(), terminals = new Set();
    // (its declared stoichiometry, not its scattered ν: a face's reaction scaled by its cross-section)
    c.rows.forEach((r, j) => {
      const s = stretches.id[r];
      col.set(s, (col.get(s) ?? 0) + c.stoich[j]);
    });
    for (const { h, stoich } of c.readback) {
      const rb = readbacks[h];
      terminals.add(rb.terminal);
      col.set(ns + rb.terminal, (col.get(ns + rb.terminal) ?? 0) + stoich * rb.gauge);
    }
    for (const [s, v] of col) if (v === 0) col.delete(s);
    columns.push({ channel: c, col, terminals: [...terminals] });
  }
  for (const { channel, col } of columns) {
    for (const v of col.values()) {
      if (!Number.isInteger(v)) throw new CompileError(`${channel.record} › ${channel.id}: stoichiometry must be integer to find its conserved combinations, got ${v}`);
    }
  }

  // the hold ledger: one supplier per compartment
  const supplier = new Map(), ledger = [];
  for (const h of holds) {
    const r = n + h.readback, comp = compartments.id[r];
    const prior = supplier.get(comp);
    if (prior) {
      const members = new Set(compartments.lists[comp]);
      const links = channels.filter((c) => c.join === 'equilibrium' && c.ends.length === 2 && members.has(c.ends[0].row) && members.has(c.ends[1].row));
      // (a link that is a face's tie is named by its face, from the face list)
      const faceOf = new Map((L.faces ?? []).flatMap((fc) => fc.unknowns.map((e) => [e.slot, fc.name])));
      throw new CompileError(`${h.record}: the hold on ${h.key} supplies a box that ${prior.record}'s hold on ${prior.key} already supplies` +
        (links.length ? ` (one level, joined by ${links.map((c) => `${c.record} › ${c.id}${faceOf.has(c.slot) ? ` at the face '${faceOf.get(c.slot)}'` : ''}`).join(', ')})` : '') +
        ': two holds on one quantity');
    }
    supplier.set(comp, h);
    ledger.push({ compartment: comp, row: r, hold: h });
  }

  // charge boxes
  const chargeBoxes = new Map(extGauss.map((s) => [s, { stores: [], channels: [] }]));
  for (const st of stores) if (st.gauss >= 0 && st.charge !== 0) chargeBoxes.get(st.gauss).stores.push(st);
  // (a channel into a terminal's row, a source or a series resistance, is no charge box's)
  for (const c of channels) if (c.carries === 'charge') for (const { row } of c.ends) chargeBoxes.get(row)?.channels.push(c);

  // gauge clusters, anchoring
  const gUF = unionFind(n);
  const span = (slots) => { for (let k = 1; k < slots.length; k++) gUF.join(slots[0], slots[k]); };
  const anchors = [];
  const visit = (x, rows, where) => {
    const slots = [...rows, ...x.form.slots];
    span(slots);
    let w = 0, size = 0;
    for (let k = 0; k < x.form.slots.length; k++) { w += x.form.weights[k] * L.gauge[x.form.slots[k]]; size += Math.abs(x.form.weights[k] * L.gauge[x.form.slots[k]]); }
    // (the static gauge check's own zero: an input invariant within 1e-12 of its size anchors nothing)
    if (slots.length && Math.abs(w) > 1e-12 * size) anchors.push({ slot: slots[0], where });
  };
  for (const c of channels) {
    span(Array.from(c.rows));
    if (c.slot >= 0) span([c.slot, ...c.rows]);
    for (const x of c.inputs ?? []) visit(x, c.slot >= 0 ? [c.slot] : Array.from(c.rows), c.id);
  }
  for (const t of ties) visit(t.input, [t.slot], L.keys[t.slot]);
  for (const st of stores) {
    const slots = [...(st.row >= 0 && st.row < n ? [st.row] : []), ...(st.gauss >= 0 && st.gauss < n ? [st.gauss] : [])];
    for (const x of st.inputs) visit(x, slots, st.id);
    span([...slots, ...st.inputs.flatMap((x) => Array.from(x.form.slots))]);
  }
  for (const h of holds) {
    if (!h.neutral) continue;
    const slots = [h.slot];
    for (const st of L.chargeBox.get(h.box) ?? []) for (const x of st.inputs) visit(x, slots, h.key);
  }
  for (const cl of L.closures ?? []) for (const { store } of cl.stores) for (const x of store.inputs) visit(x, [cl.slot], L.keys[cl.slot]);
  const charged = [];
  for (let s = 0; s < n; s++) if (L.gauge[s] !== 0) charged.push(s);
  const clusters = components(gUF, charged, n).lists.map((members) => {
    const root = gUF.find(members[0]);
    return { members, anchored: anchors.some((a) => gUF.find(a.slot) === root) };
  });

  // chains: each stretch's balance rows in order along its transfers, with the transfers between
  // consecutive rows (and each one's sign, + where its flux runs down the chain); null where they
  // aren't a path. Between sources a 1D stretch carries one flux, so each transfer is a cut that
  // measures it, each at its own resolution: the steady solve compares them (steady.js, cuts).
  // (each stretch's transfers, in the channels' order: a loop over every channel per stretch was
  // quadratic, a trap's 2,600 immobile stretches by its 10⁴ channels)
  const transfersOf = stretches.lists.map(() => []);
  for (const c of channels) if (isTransfer(L, c)) transfersOf[stretches.id[c.rows[0]]].push(c);
  const chains = stretches.lists.map((members, sid) => {
    const nbr = new Map(members.map((r) => [r, new Map()]));
    for (const c of transfersOf[sid]) {
      const [a, b] = c.rows, flow = c.nu[1]; // flux a → b is ν_b·rate
      for (const [x, y, sign] of [[a, b, flow], [b, a, -flow]]) {
        if (!nbr.get(x).has(y)) nbr.get(x).set(y, []);
        nbr.get(x).get(y).push({ channel: c, sign });
      }
    }
    if (members.length < 2 || [...nbr.values()].some((m) => m.size > 2)) return null;
    const ends = members.filter((r) => nbr.get(r).size === 1);
    if (ends.length !== 2) return null; // (a cycle, or pieces)
    const rows = [ends[0]], edges = [];
    for (let prev = -1, r = ends[0]; ;) {
      const next = [...nbr.get(r).keys()].find((y) => y !== prev);
      if (next === undefined) break;
      edges.push(nbr.get(r).get(next));
      rows.push(next);
      prev = r; r = next;
    }
    return rows.length === members.length ? { rows, edges } : null;
  });

  // the stretches each held level borrows into (a transfer-like channel from the held box): the
  // cold start spreads a hold's level along them
  // (at the held node, or for a reservoir off the grid, at the node it exchanges with)
  const fed = holds.filter((h) => !h.neutral && h.kind === 'level').map((h) => {
    const into = new Map();
    for (const c of channels) {
      if (c.carries !== 'species' || c.ends.length !== 2 || c.rows.length !== 1 || c.readback.length !== 1 || c.readback[0].h !== h.readback) continue;
      if (L.species[c.rows[0]] === readbacks[h.readback].species) into.set(stretches.id[c.rows[0]], h.node >= 0 ? h.node : node[c.rows[0]]);
    }
    return { hold: h, stretches: [...into.keys()], nodes: [...into.values()] };
  });

  // faces, as the layout's typed list says (layout.js): each face's unknowns with the stretch and
  // compartment each tied level sits in, and, for a tie kept as a multiplier, the compartment its
  // link joins (the face is otherwise opaque here: nothing else of it is read)
  const bySlot = new Map(channels.filter((c) => c.slot >= 0).map((c) => [c.slot, c]));
  const faces = (L.faces ?? []).map((fc) => ({
    index: fc.index, name: fc.name,
    unknowns: fc.unknowns.map((e) => {
      const link = e.tie === 'multiplier' ? bySlot.get(e.slot) : null;
      return {
        key: e.key, kind: e.kind, secondLaw: e.secondLaw, tie: e.tie,
        ...(e.kind === 'level' && { stretch: stretches.id[e.slot], compartment: compartments.id[e.slot] }),
        ...(link && { compartment: compartments.id[link.ends[0].row] }),
      };
    }),
  }));
  return { nodeKinds, stretches, compartments, columns, ns, nt, ledger, chargeBoxes, clusters, chains, fed, faces };
}

// The drive's facts. A terminal held at a voltage leaves its current free; one driven by a current
// prescribes it. Each conserved combination w (over the stretches, then the terminals' charges)
// is kept by every free column, and changes at Σ_t w[Q_t]·I_t/F where currents are prescribed:
// prescribed lists those [terminal, weight] pairs (empty for a constant total). Each w (conserved,
// moieties, a group's weights) is its nonzeros, [index, weight] pairs in index order: dense, a trap's
// 1,302 per-node totals were 3.4M numbers, and each reader looped every one over every stretch.
// weightOf(w, s) reads one.
export function weightOf(w, s) {
  let lo = 0, hi = w.length - 1;
  while (lo <= hi) {
    const m = (lo + hi) >> 1, k = w[m][0];
    if (k === s) return w[m][1];
    if (k < s) lo = m + 1; else hi = m - 1;
  }
  return 0;
}

// a conserved combination in words: its stretches' species and regions, and any terminal's charge
export function describeCombination(model, w, D = model.facts) {
  const { spec } = model, L = model.layout, parts = [], coef = (x) => (x === 1 ? '' : `${x}·`);
  for (const [s, x] of w) { // (pairs in index order, driveFacts')
    if (!x) continue;
    if (s >= D.ns) { parts.push(`${coef(x)}the ${model.terminals[s - D.ns].name} terminal's charge`); continue; }
    // (every region the stretch runs through: named by its first node's alone, an amount over three
    // regions would read "K+ in left")
    const rows = D.stretches.lists?.[s] ?? [], row = rows[0];
    const i = row !== undefined ? L.species[row] : -1, name = spec.species[i]?.name ?? `stretch ${s}`;
    const regions = [...new Set(rows.map((r) => L.node[r]).filter((g) => g >= 0).map((g) => spec.regions[spec.grid.nodeRegion[g]]?.name).filter(Boolean))];
    const where = regions.length === 0 ? '' : regions.length === 1 ? ` in ${regions[0]}` : regions.length === spec.regions.length ? ' (the device\'s)' : ` in ${regions.slice(0, -1).join(', ')} and ${regions.at(-1)}`;
    parts.push(`${coef(x)}${name}${where}`);
  }
  return parts.slice(0, 4).join(' + ') + (parts.length > 4 ? ' + …' : '');
}

// A terminal whose steady current a conserved amount fixes: with its current taken as held (the others
// at their drive's kind, a series resistance's as a held voltage's), the conserved combination its
// charge enters, w, or null where none does. At a steady state w's total stands still, so Σ_t w[Q_t]·I_t
// = 0 over the held currents in it; with no other held current in w, this terminal passes none: what it
// would put in has no way out (a blocking plate at the far end, its own plate, a species it exchanges
// blocked inside). Behind a resistance its V is then its source's, nothing dropping across R. (kinds: each
// terminal's 'V' or 'I',
// the drive's; kept per definition facts, which a light off changes: darkFacts)
const forcedKept = new WeakMap();
export function forcedCurrent(L, D, kinds, t) {
  let kept = forcedKept.get(D);
  if (!kept) forcedKept.set(D, (kept = new Map()));
  const key = `${t} ${kinds.join(',')}`;
  if (!kept.has(key)) {
    const asked = Object.fromEntries(L.terminals.map((term, j) => [term.name, j === t ? 'I' : kinds[j] === 'I' ? 'I' : 'V']));
    const w = driveFacts(L, D, { kind: asked }).conserved.find((c) => weightOf(c, D.ns + t) !== 0 && !c.some(([s]) => s >= D.ns && s !== D.ns + t && asked[L.terminals[s - D.ns].name] === 'I'));
    kept.set(key, w ?? null);
  }
  return kept.get(key);
}

export function driveFacts(L, D, drive) {
  const { ns, nt } = D;
  const kinds = L.terminals.map((t) => drive.kind?.[t.name] ?? 'V');
  for (const [t, k] of kinds.entries()) {
    if (k !== 'V' && k !== 'I') throw new CompileError(`contacts.${L.terminals[t].name}: a ${k} drive is not one 2.0 has (V, I, or V behind R)`);
  }
  const free = kinds.map((k, t) => (k === 'V' ? t : -1)).filter((t) => t >= 0);
  // (B by its columns, the sparse form integer.js takes: dense, a trap's at 1,302 nodes would be 6.8M entries)
  const B = { rows: ns + nt, columns: [...D.columns.map(({ col }) => col), ...free.map((t) => [[ns + t, 1]])] };
  const { basis, dimension, nonnegative, moieties: extreme } = conservedBasis(B, { pairs: true });
  const prescribed = basis.map((w) => w.filter(([s]) => s >= ns && kinds[s - ns] === 'I').map(([s, x]) => [s - ns, x]));

  // reached: stretches an exchange with a terminal feeds, and onward along reaction columns
  const reached = new Uint8Array(ns);
  const queue = [];
  for (const { col, terminals } of D.columns) {
    if (!terminals.length) continue;
    for (const s of col.keys()) if (s < ns && !reached[s]) { reached[s] = 1; queue.push(s); }
  }
  // (each stretch's reaction columns, indexed once: a loop over every column per stretch reached was quadratic)
  const reactionsOf = Array.from({ length: ns }, () => []);
  for (const { col, terminals } of D.columns) if (!terminals.length) for (const s of col.keys()) if (s < ns) reactionsOf[s].push(col);
  while (queue.length) {
    const s = queue.pop();
    for (const col of reactionsOf[s]) for (const t of col.keys()) if (t < ns && !reached[t]) { reached[t] = 1; queue.push(t); }
  }
  // (the process groups take a held current's column as one of its own, as a free one: the
  // terminal's row holds it at its value, so no process is the only one moving a combination
  // through it; the identity that would balance a process against the known current is not built)
  const columnsOfTerminals = kinds.map((k, t) => t);
  return { kinds, conserved: basis, dimension, nonnegative, moieties: extreme, prescribed, reached, groups: columnGroups(D, columnsOfTerminals, L) };
}

// The definition's facts with the lights `off` (their entries in the drive sample) dark: without their
// columns, so a species only they make is conserved, as on the device without them. D itself where that
// conserves nothing more under any drive: every light's column a combination of the others'.
export function darkFacts(D, off) {
  const columns = D.columns.filter(({ channel }) => !off.has(channel.lamp));
  if (columns.length === D.columns.length) return D;
  const free = (list) => leftNullSpace({ rows: D.ns + D.nt, columns: list.map(({ col }) => col) }, { pairs: true }).length;
  return free(columns) === free(D.columns) ? D : { ...D, columns };
}

// What the lights `lit` feed that nothing else changes, under a drive: each combination w every other process keeps (every
// reaction, every exchange with a terminal, every free current), that some light's column moves: { w, by: [[channel, w·col]],
// currents: [[terminal, weight]] (the held currents in it) }. Its total goes at Σ a·rate + Σ w[Q_t]·I_t/F whatever the
// state, so that a steady state needs that to be 0. The sparsest first (a species alone before a sum of species).
// → [] where each light's products are a reaction's, or a contact's, to take back.
const fedKept = new WeakMap();
export function fedCombinations(L, D, kinds, lit) {
  let kept = fedKept.get(D);
  if (!kept) fedKept.set(D, (kept = new Map()));
  const key = `${kinds.join()} ${[...lit].join()}`;
  if (!kept.has(key)) {
    const dark = darkFacts(D, lit), out = [], seen = new Set();
    if (dark !== D) {
      const lights = D.columns.filter(({ channel }) => lit.has(channel.lamp));
      const { conserved, moieties } = driveFacts(L, dark, { kind: Object.fromEntries(L.terminals.map((t, k) => [t.name, kinds[k] === 'I' ? 'I' : 'V'])) });
      for (const w of [...(moieties ?? []), ...conserved]) {
        const words = JSON.stringify(w);
        if (seen.has(words)) continue;
        seen.add(words);
        const by = lights.map(({ channel, col }) => [channel, [...col].reduce((a, [s, v]) => a + v * weightOf(w, s), 0)]).filter(([, a]) => a !== 0);
        if (by.length) out.push({ w, by, currents: w.filter(([s]) => s >= D.ns && kinds[s - D.ns] === 'I').map(([s, x]) => [s - D.ns, x]) });
      }
      out.sort((a, b) => a.w.length - b.w.length);
    }
    kept.set(key, out);
  }
  return kept.get(key);
}

// Each conserved combination's total at a state's amounts (stateFacts'): a law's targets.
export function conservedTotals(conserved, amounts, two = new Float64Array(2)) {
  return Float64Array.from(conserved, (w) => {
    two.fill(0);
    for (const [s, x] of w) if (x) addTerm(two, x, amounts[s], 0);
    return two[0] + two[1];
  });
}

// The columns grouped by process: a reaction's channels are one group wherever they run (one net
// change of the species, the same at a held box, where a participant is the reservoir's); a
// terminal's exchanges of one species are one; any other column is its own. For each group, the
// conserved combinations of every other column (the free current columns included): each such w
// changes at exactly Σ (w·col_c)·r_c over the group's own columns, which a steady state must
// make zero. Kept, per group: the weights w and each member's coefficient w·col_c.
function columnGroups(D, free, L) {
  const byKey = new Map();
  D.columns.forEach(({ channel, col, terminals }, j) => {
    const net = new Map();
    for (const { row, stoich } of channel.ends) {
      const sp = row < L.n ? L.species[row] : L.readbacks[row - L.n].species;
      net.set(sp, (net.get(sp) ?? 0) + stoich);
    }
    const sigma = [...net].filter(([, v]) => v !== 0).sort((a, b) => a[0] - b[0]);
    const key = sigma.length ? `reaction ${JSON.stringify(sigma)}` : terminals.length ? `exchange ${terminals.join()} of ${JSON.stringify([...net.keys()].sort())}` : `column ${j}`;
    if (!byKey.has(key)) byKey.set(key, { key, members: [], terminals: terminals.length > 0, combinations: [], weights: [] });
    byKey.get(key).members.push({ channel, col, j });
  });
  const groups = [...byKey.values()], rows = D.ns + D.nt;
  const freeCols = free.map((t) => new Map([[D.ns + t, 1]]));
  for (const group of groups) {
    const out = new Set(group.members.map((m) => m.j));
    const columns = [...D.columns.filter((_, j) => !out.has(j)).map((c) => c.col), ...freeCols];
    // (each member's coefficient w·col through the members on each of w's stretches: every member
    // against every w was quadratic, a trap's reaction group 1,302 by 1,302; integers, so exact in
    // any order)
    const on = new Map();
    group.members.forEach(({ col }, j) => { for (const [s, x] of col) { if (!on.has(s)) on.set(s, []); on.get(s).push([j, x]); } });
    for (const w of leftNullSpace({ rows, columns }, { pairs: true })) {
      let coefficients = null;
      for (const [s, ws] of w) for (const [j, x] of on.get(s) ?? []) { coefficients ??= new Array(group.members.length).fill(0); coefficients[j] += ws * x; }
      if (coefficients?.some((v) => v !== 0)) {
        group.combinations.push(coefficients);
        group.weights.push(w);
      }
    }
  }
  return groups;
}

// The laws' rows: for each conserved combination, one balance row of its support to replace,
// chosen by elimination so the replaced set stays independent, largest amount first (a charge
// row has no balance of its own: a combination takes a stretch's row). Except where a current- or
// resistance-driven terminal's row has its combination's stretches folded into it (a conductor
// behind its contact, layout.js terminalRows) with the combination's own weights: that row is then
// the combination's identity, and the law takes it. (Taking the metal's face row instead, a blocking
// cell held at I = 0 lost the one row tying the terminal's V to its metal: singular at every budget.)
// (w here a Map of its nonzeros, index → weight)
function foldedIdentity(L, D, w) {
  for (let t = 0; t < D.nt; t++) {
    const wt = w.get(D.ns + t) ?? 0, fold = L.terminalFold[t];
    if (wt === 0 || L.terminalSlot[t] < 0 || !fold.length) continue;
    const folded = new Map();
    for (const [r, z] of fold) {
      const s = D.stretches.id[r];
      if (folded.has(s) && folded.get(s) !== z) { folded.set(s, NaN); continue; }
      folded.set(s, z);
    }
    // (each folded stretch whole, at the combination's weight relative to the terminal's)
    const whole = [...folded.keys()].every((s) => D.stretches.lists[s].every((r) => fold.some(([q]) => q === r)));
    // (every stretch w weighs folded, at its weight; every folded stretch in w)
    let same = whole;
    for (const [s, x] of w) if (same && s < D.ns) same = folded.get(s) * wt === x;
    for (const s of folded.keys()) if (same) same = w.has(s);
    for (let k = 0; k < D.nt && same; k++) same = k === t || (w.get(D.ns + k) ?? 0) === 0;
    if (same) return t;
  }
  return -1;
}

export function lawRows(L, D, conserved, amounts, storeAmounts) {
  const rows = [], used = new Set();
  // (each combination's nonzeros as a Map, eliminated in place; holding: for each index, the later
  // combinations nonzero there. The arithmetic is the dense form's, entry by entry: an entry that
  // cancels to 0 leaves the Map, as it read 0 there)
  const reduced = conserved.map((w) => new Map(w)), holding = new Map();
  reduced.forEach((w, k) => { for (const s of w.keys()) { if (!holding.has(s)) holding.set(s, new Set()); holding.get(s).add(k); } });
  // (each stretch's stores, in the stores' order)
  const storesOf = new Map();
  for (const st of L.stores) {
    if (!(st.row >= 0 && st.row < L.n)) continue;
    const s = D.stretches.id[st.row];
    if (!storesOf.has(s)) storesOf.set(s, []);
    storesOf.get(s).push(st);
  }
  for (let j = 0; j < reduced.length; j++) {
    const w = reduced[j];
    const ft = foldedIdentity(L, D, w);
    if (ft >= 0 && !used.has(`t${ft}`)) {
      used.add(`t${ft}`);
      rows.push({ stretch: -1, terminal: ft, row: L.terminalSlot[ft] });
      continue;
    }
    let best = -1, bestSize = -1;
    for (const s of [...w.keys()].filter((s) => s < D.ns).sort((a, b) => a - b)) {
      if (used.has(s)) continue;
      const size = Math.abs(w.get(s)) * Math.abs(amounts[s]);
      if (size > bestSize) { best = s; bestSize = size; }
    }
    if (best < 0) {
      // a terminal's charge alone (a plate behind a held current): the terminal's own row, its
      // current's balance, which the held current makes an identity there
      const t = L.terminals.findIndex((_, k) => (w.get(D.ns + k) ?? 0) !== 0 && L.terminalSlot[k] >= 0 && !used.has(`t${k}`));
      if (t < 0) throw new CompileError('laws: a conserved combination has no stretch, nor a current-driven terminal, left to take a row');
      used.add(`t${t}`);
      rows.push({ stretch: -1, terminal: t, row: L.terminalSlot[t] });
      continue;
    }
    used.add(best);
    for (const k of [...(holding.get(best) ?? [])].sort((a, b) => a - b)) {
      if (k <= j) continue;
      const v = reduced[k], f = v.get(best) / w.get(best);
      if (f === 0) continue;
      for (const [s, x] of w) {
        const y = (v.get(s) ?? 0) - f * x;
        if (y !== 0) { v.set(s, y); if (!holding.has(s)) holding.set(s, new Set()); holding.get(s).add(k); } else { v.delete(s); holding.get(s)?.delete(k); }
      }
    }
    // within the stretch, its largest store's row
    let row = -1, big = -1;
    for (const st of storesOf.get(best) ?? []) if (storeAmounts[st.index] >= big) { big = storeAmounts[st.index]; row = st.row; }
    rows.push({ stretch: best, row });
  }
  return rows;
}

// A state's amounts: every stretch's total, from the stores the assembler evaluated into ws, then
// each terminal's stored charge Q_t plus the charge of the species its held
// boxes store (mol/m²). Both enter its current through their time derivatives.
export function stateFacts(L, D, ws) {
  const amounts = new Float64Array(D.ns + D.nt);
  for (const st of L.stores) if (st.row >= 0 && st.row < L.n) amounts[D.stretches.id[st.row]] += ws.amount[st.index];
  for (let t = 0; t < D.nt; t++) amounts[D.ns + t] = ws.Q[t];
  for (const rb of L.readbacks) if (rb.kind === 'supply' && rb.gauge) amounts[D.ns + rb.terminal] += rb.gauge * ws.Sall[rb.index];
  return { amounts };
}
