// Derived facts, computed once, centrally, from the compiled records (never from a feature's
// kind: rule 2 of the facts report). Each fact has a cadence, the thing whose change makes it
// stale, and is recomputed at that cadence and no other:
//   'definition'  with the model (compile): node kinds, stretches, compartments, incidence B,
//                 the hold ledger, charge boxes, gauge clusters and their anchoring;
//   'drive'       with the drive (driveFacts, per solve's controls): which terminal exchanges are
//                 free, the conserved combinations and their moieties, reached-by-a-reservoir,
//                 the laws' replacement rows;
//   'state'       with a state (stateFacts): the amounts of every stretch and law.
//
// Definitions, over rows of the compiled layout:
//   a transfer is a species channel with two endpoints of one species, ν opposite;
//   stretches: balance rows joined by transfers (pure transport-connected endpoints collapsed);
//   compartments: rows (balance or Gauss) joined by transfers whose join is 'equilibrium': the
//     sets whose level an ideal link makes one;
//   B: rows are stretches, columns every species channel that isn't a transfer (reactions,
//     exchanges with a terminal's outside phase), the column the sum of ν over each stretch;
//   the ledger: each hold supplies the rows of the channel its slot carries; no two holds may
//     supply one compartment (two pins on one level, or on one φ̂), refused at compile;
//   charge boxes: per Gauss row, the stores whose charge sits there, and the charge channels in;
//   gauge clusters: nodes joined by any channel, tie or hold whose terms span them; a cluster is
//     anchored where some input's electrical gauge weight Σ w·gauge is nonzero (it reads a
//     potential against a terminal's V), else φ̂ floats there, which compile refuses.
import { conservedBasis, moieties } from './integer.js';
import { CompileError } from './layout.js';

export const CADENCE = Object.freeze({
  nodeKinds: 'definition', stretches: 'definition', compartments: 'definition', incidence: 'definition',
  ledger: 'definition', chargeBoxes: 'definition', clusters: 'definition', chains: 'definition',
  free: 'drive', conserved: 'drive', moieties: 'drive', reached: 'drive',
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

const isTransfer = (L, c) => c.carries === 'species' && c.rows.length === 2 && c.nu[0] === -c.nu[1] &&
  L.species[c.rows[0]] === L.species[c.rows[1]];

export function definitionFacts(L) {
  const { n, rowKind, channels, holds, ties, stores, node } = L;
  const balances = [], gausses = [];
  for (let s = 0; s < n; s++) (rowKind[s] === 'balance' ? balances : rowKind[s] === 'gauss' ? gausses : null)?.push(s);

  // node kinds: where φ̂ is an unknown, a computed displacement into its row makes it a Poisson box
  const nodes = new Set(Array.from(node).filter((g) => g >= 0));
  const nodeKinds = new Map();
  for (const g of nodes) nodeKinds.set(g, 'phi-free');
  for (const s of gausses) nodeKinds.set(node[s], 'neutral');
  for (const c of channels) if (c.carries === 'charge' && c.law && c.rows.length === 2) for (const r of c.rows) nodeKinds.set(node[r], 'poisson');

  // stretches and compartments
  const sUF = unionFind(n), cUF = unionFind(n);
  for (const c of channels) {
    if (isTransfer(L, c)) sUF.join(c.rows[0], c.rows[1]);
    if (c.join === 'equilibrium' && c.rows.length === 2 && c.nu[0] === -c.nu[1] &&
        (c.carries === 'charge' || isTransfer(L, c))) cUF.join(c.rows[0], c.rows[1]);
  }
  const stretches = components(sUF, balances, n);
  const compartments = components(cUF, [...balances, ...gausses], n);

  // incidence B over stretches: one column per non-transfer species channel
  const columns = [];
  for (const c of channels) {
    if (c.carries !== 'species' || isTransfer(L, c)) continue;
    const col = new Map();
    c.rows.forEach((r, j) => {
      const s = stretches.id[r];
      col.set(s, (col.get(s) ?? 0) + c.nu[j]);
    });
    for (const [s, v] of col) if (v === 0) col.delete(s);
    columns.push({ channel: c, col });
  }
  for (const { channel, col } of columns) {
    for (const v of col.values()) {
      if (!Number.isInteger(v)) throw new CompileError(`${channel.record} › ${channel.id}: stoichiometry must be integer to find its conserved combinations, got ${v}`);
    }
  }

  // the hold ledger: one supplier per compartment
  const supplier = new Map(), ledger = [];
  const bySlot = new Map(channels.filter((c) => c.slot >= 0).map((c) => [c.slot, c]));
  for (const h of holds) {
    const c = bySlot.get(h.slot);
    if (!c) throw new CompileError(`${h.record}: the hold on ${L.keys[h.slot]} supplies nothing: no channel carries its slot`);
    for (const r of c.rows) {
      const comp = compartments.id[r];
      const prior = supplier.get(comp);
      if (prior) {
        const members = new Set(compartments.lists[comp]);
        const links = channels.filter((c) => c.join === 'equilibrium' && c.rows.length === 2 && members.has(c.rows[0]) && members.has(c.rows[1]));
        throw new CompileError(`${h.record}: the hold on ${L.keys[h.slot]} supplies ${L.keys[r]}, which ${prior.record}'s hold on ${L.keys[prior.slot]} already supplies` +
          (links.length ? ` (one level, joined by ${links.map((c) => `${c.record} › ${c.id}`).join(', ')})` : '') +
          ': two holds on one quantity');
      }
      supplier.set(comp, h);
      ledger.push({ compartment: comp, row: r, hold: h });
    }
  }

  // charge boxes
  const chargeBoxes = new Map(gausses.map((s) => [s, { stores: [], channels: [] }]));
  for (const st of stores) if (st.gauss >= 0 && st.charge !== 0) chargeBoxes.get(st.gauss).stores.push(st);
  for (const c of channels) if (c.carries === 'charge') for (const r of c.rows) chargeBoxes.get(r).channels.push(c);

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
    if (Math.abs(w) > 1e-12 * size) anchors.push({ slot: slots[0], where });
  };
  for (const c of channels) {
    span(Array.from(c.rows));
    if (c.slot >= 0) span([c.slot, ...c.rows]);
    for (const x of c.inputs ?? []) visit(x, c.slot >= 0 ? [c.slot] : Array.from(c.rows), c.id);
  }
  for (const t of [...holds, ...ties]) {
    if (t.input) visit(t.input, [t.slot], L.keys[t.slot]);
    else span([t.slot, t.box]);
  }
  for (const st of stores) span([...(st.row >= 0 ? [st.row] : []), ...(st.gauss >= 0 ? [st.gauss] : []), ...st.inputs.flatMap((x) => Array.from(x.form.slots))]);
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
  const chains = stretches.lists.map((members) => {
    const inStretch = new Set(members), nbr = new Map(members.map((r) => [r, new Map()]));
    for (const c of channels) {
      if (!isTransfer(L, c) || !inStretch.has(c.rows[0])) continue;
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

  return { nodeKinds, stretches, compartments, columns, ledger, chargeBoxes, clusters, chains };
}

// The drive's facts. A terminal held at a voltage makes each of its exchanges a free column (its
// rate is whatever the device draws); any other drive kind is outside the slice.
export function driveFacts(L, D, drive) {
  for (const t of L.terminals) {
    if ((drive.kind?.[t.name] ?? 'V') !== 'V') throw new CompileError(`contacts.${t.name}: a ${drive.kind[t.name]} drive is not in the 2.0 slice`);
  }
  const ns = D.stretches.lists.length;
  const B = Array.from({ length: ns }, () => new Array(D.columns.length).fill(0));
  D.columns.forEach(({ col }, j) => { for (const [s, v] of col) B[s][j] = v; });
  const { basis, dimension, nonnegative } = conservedBasis(B);
  const extreme = moieties(B);

  // reached: stretches an exchange with a terminal feeds, and onward along reaction columns
  const reached = new Uint8Array(ns);
  const queue = [];
  for (const { channel, col } of D.columns) {
    if (!channel.terminal) continue;
    for (const s of col.keys()) if (!reached[s]) { reached[s] = 1; queue.push(s); }
  }
  while (queue.length) {
    const s = queue.pop();
    for (const { channel, col } of D.columns) {
      if (channel.terminal || !col.has(s)) continue;
      for (const t of col.keys()) if (!reached[t]) { reached[t] = 1; queue.push(t); }
    }
  }
  return { B, conserved: basis, dimension, nonnegative, moieties: extreme, reached };
}

// The laws' rows: for each conserved combination, one balance row of its support to replace,
// chosen by elimination so the replaced set stays independent, largest amount first.
export function lawRows(L, D, conserved, amounts, storeAmounts) {
  const rows = [], used = new Set();
  const reduced = conserved.map((w) => w.slice());
  for (let j = 0; j < reduced.length; j++) {
    const w = reduced[j];
    let best = -1, bestSize = -1;
    for (let s = 0; s < w.length; s++) {
      if (w[s] === 0 || used.has(s)) continue;
      const size = Math.abs(w[s]) * Math.abs(amounts[s]);
      if (size > bestSize) { best = s; bestSize = size; }
    }
    if (best < 0) throw new CompileError('laws: a conserved combination has no stretch left to take a row');
    used.add(best);
    for (let k = j + 1; k < reduced.length; k++) {
      const f = reduced[k][best] / w[best];
      if (f !== 0) reduced[k] = reduced[k].map((v, s) => v - f * w[s]);
    }
    // within the stretch, its largest store's row
    let row = -1, big = -1;
    for (const st of L.stores) {
      if (st.row >= 0 && D.stretches.id[st.row] === best && storeAmounts[st.index] >= big) { big = storeAmounts[st.index]; row = st.row; }
    }
    rows.push({ stretch: best, row });
  }
  return rows;
}

// A state's amounts: every stretch's total, from the stores the assembler evaluated into ws.
export function stateFacts(L, D, ws) {
  const amounts = new Float64Array(D.stretches.lists.length);
  for (const st of L.stores) if (st.row >= 0) amounts[D.stretches.id[st.row]] += ws.amount[st.index];
  return { amounts };
}
