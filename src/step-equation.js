// Physical rows for one BE or variable-step BDF2 solve. For balance rows, and a current- or
// resistance-driven terminal's row (its storage its supplies' storage and its charge Q), the
// residual is a·(S_new − S_old) − b·(S_old − S_older) + h·F_new. All other rows keep F_new. A
// conserved combination with a terminal's charge in it moves by h·Σ w·I/F where that current is held.
// At convergence audit Kirchhoff, conserved amounts, the individual stretch/process budgets
// and flux cuts with precisely the same time weights. Current readback includes held box
// storage and the terminal's Gauss/plate change; each shared face tie's flux (ties, in
// the face list's order) is read from a side's balance with the same storage change. The
// equation owns reusable work arrays.
// A stalled fixed step or a failed species cut can retry with an equivalent island row. It sums the
// weighted storage increments and the net channel rates, cancelling internal transfers
// before multiplying by the step length. A current- or resistance-driven terminal's row is read at
// a cut the same way (terminal-cuts.js: cutEquation, its cut chosen at the first step's state;
// at the contact box a 1% step of a reverse diode's held current stalls). A
// folded metal terminal with no storage already reads its electrode rates directly. Keep it in Newton:
// moving it to a remote cut adds electrolyte storage, whose rounding can exceed the original
// row's tolerance on a short step even when the cut and all its constituent rows pass. The
// final audit still uses the physical rows.
// Beside a conductor, each Gauss row is read as its change over the step (each displacement's and
// store's a stable difference, storage.js): its round-off is ε of what the step changes, not of the
// charge it holds, and the start's own Gauss residual (within Newton's floor, ~1e-20 mol/m²) is
// carried, not repaired. The electrolyte behind a metal is tied to its contact by the metal's
// conductance alone, h·g in the step's rows: its φ̂ is fixed by the island's charge balance. Summed
// from absolute charges, that balance jitters by ~1e-20 mol/m² from one iterate to the next, and
// at h below ~1e-4 of the metal's RC that is a correction of ~1e-2 V_T Newton never gets under
// stepTol; repairing the start's residual instead pushes it through the metal in one step, a kick of
// the island's φ̂ ∝ 1/h that the error estimate refuses. So is a closed charge cluster's (clusters.js: a
// strictly neutral node, a
// face between two such sides), and in a step too short for its transport to pin its potential one
// of them becomes its charge continuity: the rule the jump's projection follows at h = 0.
// For an ordinary Gauss row that stalls Newton near its root, advance's retry reads it the same way,
// as ΔF from the start of the step, the start's residual carried: Newton then holds the differenced row
// to stepTol, its rounding ε of what the step changes, and check() holds the absolute row F(new), from
// the ordinary assembly, to its own row tolerance (its rounding is ε of the box's charge; a carried
// residual that grew would be refused there; over a thousand fixed steps it stays within about an ε
// of the row's scale). Adding the start's computed residual back instead, F(old) + ΔF, repairs the
// residual to that rounding at every step, and so re-injects one rounding of the absolute row a step:
// twin starts 1e-16 RT apart part by several times the promise at rtol 1e-6, and beside a floating
// gate the kick grows as 1/h and the steps halve to underflow; carried, the twins stay ~1e-8 RT apart.
// The price: the start's residual is the rounding the ordinary step before it put in, and carried it is
// a fixed charge the carriers screen, about one rounding in the stored amounts that no mode's decay
// takes away.
// The reading's equation (useReading, for state-current.js's Ramo weight) is the step's matrix at
// h = 0 with every row the trajectory solves as a rate read as one: a rate row that stores nothing,
// a terminal's row whose own part stores nothing beside a conductor's rows folded in, a closed
// cluster's continuity (a field between conductors' faces joining it too, where its row stays in
// the frame); the symbolic part's reading(), below, says each and why.
import { compileOperator } from './operator.js';
import { affineChange } from './storage.js';
import { islandBorder, islandsOf } from './linear-analysis.js';
import { form } from './forms.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { levelFloor, pairResolution, rowFloor } from './row-floor.js';
import { tieReader } from './ties.js';
import { terminalCuts, chooseCuts, conductances, cutStencils, cutTransform, cutPins } from './terminal-cuts.js';
import { closedClusters, floatingPlateSlots } from './clusters.js';

const EPS = Number.EPSILON, SPLIT = 134217729; // (Dekker's split, kernels/sum.js)
const rateAt = (x, c) => c.slot < 0 ? x.ws.rate[c.index] : x.u[c.slot] + x.uLo[c.slot];

// The selected Gauss rows' contributors: each charge channel's end and each store booked
// there, with its weight in the row. The increment is available when every contributor
// has a stable difference. (Also the jump's projection's, step-start.js: a voltage jump's Gauss rows.)
export function gaussIncrements(L, includes) {
  const out = new Map();
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'gauss' && includes(r)) out.set(r, { row: r, channels: [], stores: [] });
  if (!out.size) return null;
  for (const c of L.channels) {
    for (const e of c.ends) {
      const g = out.get(e.row);
      if (!g) continue;
      if (c.slot < 0 && typeof c.law?.change !== 'function') return null;
      g.channels.push([c, -e.nu]);
    }
  }
  for (const st of L.stores) if (st.charge !== 0 && out.has(st.gauss)) out.get(st.gauss).stores.push([st, -st.charge]);
  return [...out.values()];
}

// A channel's change from before to x, a stable difference: its slot's, or its law's change over its
// inputs' affine changes (acc a two-word accumulator, dxs a buffer per arity).
export function channelChange(c, before, x, acc, dxs) {
  if (c.slot >= 0) {
    acc.fill(0);
    addTerm(acc, 1, x.u[c.slot], x.uLo[c.slot]);
    addTerm(acc, -1, before.u[c.slot], before.uLo[c.slot]);
    return acc[0] + acc[1];
  }
  const dx = dxs[c.inputs.length];
  for (let k = 0; k < dx.length; k++) dx[k] = affineChange(c.inputs[k], before, x, acc);
  return c.law.change(c.params, dx, before.ws.rate[c.index], x.ws.rate[c.index]);
}

// The stores booked on any of rows, in L.stores' order (each row's, indexed once per layout): a sweep of
// every store per closed cluster would be O(n²) where each node is one, a strictly neutral electrolyte's
const storesByRow = new WeakMap();
function storesOn(L, rows) {
  let byRow = storesByRow.get(L);
  if (!byRow) {
    byRow = new Map();
    for (const st of L.stores) { if (!byRow.has(st.row)) byRow.set(st.row, []); byRow.get(st.row).push(st); }
    storesByRow.set(L, byRow);
  }
  const out = [];
  for (const r of new Set(rows)) for (const st of byRow.get(r) ?? []) out.push(st);
  return out.sort((x, y) => x.index - y.index);
}

// Each store's row, index and sensitivity terms flat, per layout (a function of it alone, as assemble.js's
// kernel), since walking each store's inputs and forms per evaluation would take most of the residual's time.
// sRow, sIndex per store in L.stores' order; for the stores booked on a solved row (0 ≤ row < n), in the same
// order, `on` their positions and each one's terms (tStart), each term its slope index (offset + k) and its
// form's weight, input by input, slot by slot: residual's own order, so its sums are the same to the bit.
const storeTables = new WeakMap();
function storeTable(L) {
  let T = storeTables.get(L);
  if (T) return T;
  const on = [], slope = [], weight = [], tStart = [0];
  L.stores.forEach((st, q) => {
    if (st.row < 0 || st.row >= L.n) return;
    on.push(q);
    for (let k = 0; k < st.inputs.length; k++) {
      const f = st.inputs[k].form;
      for (let i = 0; i < f.slots.length; i++) { slope.push(st.offset + k); weight.push(f.weights[i]); }
    }
    tStart.push(slope.length);
  });
  T = {
    sRow: Int32Array.from(L.stores, (st) => st.row), sIndex: Int32Array.from(L.stores, (st) => st.index),
    on: Int32Array.from(on), tStart: Int32Array.from(tStart), tSlope: Int32Array.from(slope), tW: Float64Array.from(weight),
  };
  storeTables.set(L, T);
  return T;
}

// The step equation's symbolic part, a function of the model alone: row kinds, the terminals' rows,
// the closed clusters, and each form of the step's J with its compiled operator plan.
// (each symbolic part built: a work counter, as assemble.js's and operator.js's are)
export const symbolicWork = { built: 0 };
function symbolicPart(model) {
  symbolicWork.built++;
  const L = model.layout, { n, stencils: S } = L;
  // (a terminal's row, where its voltage is an unknown, is a rate row with storage, as a balance; so
  // is a state's, a gate's)
  const balance = Uint8Array.from(L.rowKind, (kind) => Number(kind === 'balance' || kind === 'terminal' || kind === 'state'));
  const terminalRows = [];
  L.terminalSlot.forEach((ts, t) => {
    if (ts < 0) return;
    const supplies = [...L.readbacks.filter((rb) => rb.kind === 'supply' && rb.terminal === t).map((rb) => [rb.index, rb.gauge]), ...L.terminalFold[t]];
    const storing = [];
    S.M.forEach((st, j) => { if (st.scatter.slots.length === 1 && st.scatter.slots[0] === ts) storing.push([j, st.scatter.weights[0] * st.form.weights.reduce((q, w) => q + Math.abs(w), 0)]); });
    terminalRows.push({ ts, t, supplies, storing });
  });
  // A closed charge cluster (clusters.js: a strictly neutral node, a face between two such sides, a
  // conductor's face on an analytic layer): as Gauss, its potential is fixed through h × its flux
  // alone, so as h falls below the cluster's own charging time the step's matrix goes singular
  // (fixed steps under ~1e-12 s on an analytic axon or an uncharged salt cell, and adaptive steps at a
  // held current there). In such a step one of its Gauss rows becomes its charge
  // continuity, Σ z·F over its sources' rows (with a history term for I or R), a row of order one at every h: its J
  // terms copies of its sources' rates' stencils weighted by z, read without h; the Gauss row's own
  // go. Exact as Gauss is, but it leaves the cluster's neutrality to its balance rows' floors, which
  // a slowly decaying state's stretch cut checks are finer than (a leaky adsorbing cell's decay
  // would be refused): so a step takes it only where Gauss loses the potential, h·g < 1e-4·a·C (g the
  // cluster's transport sensitivity, C its stores' capacity; Gauss fails near ε/(h·g/aC) ~ stepTol,
  // 2e-7). (A store reading charge in from a terminal, a plate's or a held box's, opens its cluster,
  // but for a floating plate with a reaction on its terminal (clusters.js floatingPlateSlots), whose
  // terminal row takes the continuity in the Gauss row's place; a blocking gate keeps its own row, its
  // summed ionic fluxes losing a small current to cancellation at a Donnan face. So does a source row
  // with a store booked outside it, whose identity would then not hold.)
  const plateSlots = floatingPlateSlots(L), allPlates = new Map(plateSlots);
  // A blocking gate's own row integrates the entire applied current directly.
  // Summed ionic fluxes there can lose a small current to cancellation (Donnan face).
  for (const t of plateSlots.keys()) {
    if (!model.facts.columns.some(({ col }) => col.has(model.facts.ns + t))) plateSlots.delete(t);
  }
  const frees = (st) => st.terminal >= 0 || ((st.row < 0 || st.row >= n) && st.inputs.length > 0);
  const counts = (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < n;
  // (a blocking gate left out above, over a window its plate would close, a strictly neutral one: no
  // continuity sets its V, only h × the window's ionic current, which a step far below the window's charging
  // time C/g loses; advance's Gauss retry, its start's residual carried, follows such steps down to ~1e-13 s.
  // The jump (step-start.js) puts its continuity on the gate's row: at h = 0 that row, ΔQ = 0, is what the
  // kept amounts and the Gauss rows already say. Named where a step fails, gateNote)
  const blockingGates = allPlates.size === plateSlots.size ? [] : closedClusters(L, { joins: (st) => allPlates.get(st.terminal) ?? null, eligible: () => true, frees, counts })
    .map((c) => ({ sources: c.sources, terminals: [...allPlates].filter(([t, ts]) => !plateSlots.has(t) && c.sources.some(([r]) => r === ts)).map(([t]) => t) }))
    .filter((c) => c.terminals.length);
  const clusters = closedClusters(L, {
    joins: (st) => plateSlots.get(st.terminal) ?? null,
    eligible: () => true,
    frees,
    counts,
  }).filter(({ charge, sources }) => {
    const inside = new Set(charge);
    return storesOn(L, sources.map(([r]) => r)).every((st) => st.charge === 0 || inside.has(st.gauss));
  }).map((c) => {
    const plates = [...plateSlots].filter(([, ts]) => c.sources.some(([r]) => r === ts)).map(([t]) => t);
    return { ...c, row: plates.length ? plateSlots.get(plates[0]) : c.row, plates,
      stores: storesOn(L, c.sources.map(([r]) => r)).filter((st) => st.charge !== 0) };
  });
  // each form of the step's J: its stencils, which compiled stencil each copies (and whether a
  // continuity copy, read without h), whether each is continuity's (h), its plan and its bounds
  function stencilForm(list, source, copy, given = null, maskM = null) {
    // Every compiled J stencil has homogeneous scatter (a particle channel, a charge channel,
    // or a single algebraic row). Continuity alone gets weight h, even when h is tiny.
    // (given: each stencil's weight h or 1, where a form reads a rate row without h; maskM: the M
    // stencils a form drops, by index, their coefficients zeroed)
    const dynamic = given ?? Uint8Array.from(list, (term) => {
      const b = balance[term.scatter.slots[0]];
      if (term.scatter.slots.some((r) => balance[r] !== b)) throw new RangeError('advance: mixed rows in a Jacobian scatter');
      return b;
    });
    return {
      list, dynamic, src: source ? (j) => source[j] : (j) => j, isCopy: copy ? (j) => copy[j] === 1 : () => false,
      srcIndex: Int32Array.from(list, (_, j) => (source ? source[j] : j)),
      plan: compileOperator({ sizes: L.sizes, border: L.border, J: list, M: S.M }), bounds: { J: new Float64Array(list.length), M: null, b: 1 },
      maskM, coefM: maskM && new Float64Array(S.M.length),
      // (a second plan of the same form, made on first use: bindApart's, so that a factor bound there
      // and the step Newton's last factor are live together)
      apart: null, compile: () => compileOperator({ sizes: L.sizes, border: L.border, J: list, M: S.M }),
    };
  }
  const gaussForm = stencilForm(S.J, null, null);
  let continuityForm = null;
  if (clusters.length) {
    const list = [], source = [], copy = [], into = new Map(), clusterRows = new Set(clusters.map((c) => c.row));
    for (const c of clusters) for (const [r, z] of c.sources) { if (!into.has(r)) into.set(r, []); into.get(r).push([c.row, z]); }
    S.J.forEach((term, j) => {
      const { slots, weights } = term.scatter, keep = [];
      for (let k = 0; k < slots.length; k++) if (!clusterRows.has(slots[k])) keep.push(k);
      if (keep.length) {
        list.push(keep.length === slots.length ? term : { ...term, scatter: form(keep.map((k) => slots[k]), keep.map((k) => weights[k])) });
        source.push(j); copy.push(0);
      }
      const onto = new Map();
      for (let k = 0; k < slots.length; k++) for (const [g, z] of into.get(slots[k]) ?? []) onto.set(g, (onto.get(g) ?? 0) + z * weights[k]);
      for (const [g, w] of onto) if (w !== 0) { list.push({ ...term, scatter: form([g], [w]) }); source.push(j); copy.push(1); }
    });
    const replaced = new Set(clusters.filter((c) => c.plates.length).map((c) => c.row));
    const masked = S.M.flatMap((st, j) => replaced.has(st.scatter.slots[0]) ? [j] : []);
    continuityForm = masked.length ? stencilForm(list, source, copy,
      Uint8Array.from(list, (term, j) => copy[j] ? 0 : balance[term.scatter.slots[0]]), masked) : stencilForm(list, source, copy);
  }
  // The reading's form (state-current.js: the step's matrix at h = 0, for the Ramo weight), built at
  // its first use. At h = 0 the step's matrix K = [∂S/∂x; ∂G/∂x] is singular wherever a row's
  // storage can't fix what its rate does, and the trajectory solves that row as a rate: its hidden
  // constraint, H(x) = 0, whose derivative K's row then is, H_x·ẋ = −H_t (the drive's part, read
  // with its sources, `rows`). Three kinds, each the h = 0 case of a rule the step or the jump's
  // projection already has:
  // - a rate row that stores nothing (a conductor's node away from its faces, whose carrier stores
  //   nothing in its bulk; a wire's terminal): H its own rate, read without h (the lattice host's every
  //   e⁻ node, the port's V; a lone metal bar);
  // - a terminal's row with a conductor's rows folded in (layout.js terminalRows) where its own,
  //   unfolded, stores nothing: its storage is the folded rows', so at h = 0 it and they fix one face
  //   charge, and its V, in no storage, has no column (the Fe³⁺/Fe²⁺ cell at a held current). H the
  //   unfolded row's rate, the current through the metal (the fold's J copies and its M copies go),
  //   as the jump's projection reads it (step-start.js);
  // - a closed charge cluster (clusters.js), a field's displacement now joining its rows: the step's
  //   strictly neutral ones, and a field bounded by conductors' faces alone, whose electrolyte and
  //   faces float together with nothing in storage to fix their potential (a redox cell's, at a held
  //   voltage too, where K would factor on a pivot at rounding). H its charge continuity.
  // Exact as K is: each H is zero on the trajectory, and the row it replaces is K's other rows'
  // combination (a storage-free row is zero; the folded row the folded rows' sum; a closed cluster's
  // Gauss rows sum to minus its counted stores' charge).
  let readingPart = null;
  function reading() {
    if (readingPart) return readingPart;
    const stores = new Uint8Array(L.rowKind.length);
    for (const st of S.M) for (const r of st.scatter.slots) stores[r] = 1;
    const asRate = new Uint8Array(L.rowKind.length), rows = [], unfolded = new Set();
    for (let r = 0; r < n; r++) if (balance[r] && !stores[r]) { asRate[r] = 1; rows.push({ row: r, sources: [[r, 1]] }); }
    for (const { ts, t } of terminalRows) {
      const fold = L.terminalFold[t];
      if (!fold.length || asRate[ts]) continue;
      const own = S.Mr.some((st) => st.scatter.slots.some((h) => { const rb = L.readbacks[h]; return rb.kind === 'supply' && rb.gauge && rb.terminal === t; }))
        || S.Mq.some((st) => st.scatter.slots.some((s) => s === t));
      if (own) continue;
      asRate[ts] = 1; unfolded.add(ts);
      rows.push({ row: ts, sources: [[ts, 1], ...fold.map(([r, w]) => [r, -w])] });
    }
    // (a plate of a terminal whose V is an unknown, a port held at a current or behind R, with no
    // conductor folded into its row: its charge comes from that terminal's source alone, so it joins
    // the Gauss rows it books on into one cluster, the terminal's row among its sources. A floating
    // gate over part of a strictly neutral region: its window's nodes and the gate float together at
    // h = 0, their Gauss rows the sum of their storage rows, and K would be singular there, every
    // terminal's current unestimated)
    const plateOf = (st) => {
      const ts = st.terminal >= 0 ? L.terminalSlot[st.terminal] : -1;
      return ts >= 0 && L.rowKind[ts] === 'terminal' && !L.terminalFold[st.terminal].length ? ts : null;
    };
    let floating = closedClusters(L, {
      eligible: () => true, bulk: true, joins: plateOf,
      frees: (st) => st.terminal >= 0 || ((st.row < 0 || st.row >= n) && st.inputs.length > 0),
      counts: (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < n,
    }).filter(({ charge, sources }) => {
      const inside = new Set(charge);
      return storesOn(L, sources.map(([r]) => r)).every((st) => st.charge === 0 || inside.has(st.gauss));
    });
    // (a cluster whose continuity row would read a node beyond its row's neighbours is left out, and
    // named: the Fe cell's electrolyte between its two metals, whose continuity is the current through
    // one metal less that through the other, couples the device's two ends, outside the
    // block-tridiagonal frame; its K at h = 0 stays singular there, and the reading says so where a
    // weight needs it)
    // (each J stencil's copy onto its row, as below: an internal flux's cancels, z·w − z·w, and is none)
    // (a stencil whose scatter misses every source copies nothing: only those that meet one are read,
    // each found by its scatter's rows, once per reading; a sweep of every stencil per cluster would be O(n²))
    const termsOn = new Map();
    S.J.forEach((term, j) => { for (const r of term.scatter.slots) { if (!termsOn.has(r)) termsOn.set(r, []); termsOn.get(r).push(j); } });
    const reaches = (g, sources) => {
      const bg = L.block[g], z = new Map(sources);
      if (bg < 0) return true;
      const meet = new Set();
      for (const [r] of sources) for (const j of termsOn.get(r) ?? []) meet.add(j);
      for (const j of meet) {
        const term = S.J[j];
        let w = 0;
        term.scatter.slots.forEach((r, k) => { if (z.has(r)) w += z.get(r) * term.scatter.weights[k]; });
        if (!(w === 0 || term.form.slots.every((q) => L.block[q] < 0 || Math.abs(L.block[q] - bg) <= 1))) return false;
      }
      return true;
    };
    // (its continuity on the first of its Gauss rows, its last first, whose copies stay in the frame:
    // a gate's window ends where the ungated electrolyte's flux enters, at its first node)
    const singular = [];
    floating = floating.flatMap((c) => {
      const row = [c.row, ...c.gauss.filter((g) => g !== c.row)].find((g) => reaches(g, c.sources));
      if (row === undefined) { singular.push(c.gauss); return []; }
      return [{ ...c, row }];
    });
    for (const c of floating) rows.push({ row: c.row, sources: c.sources });
    const replaced = new Set(floating.map((c) => c.row)), into = new Map(), foldJ = new Set(S.foldJ ?? []);
    for (const c of floating) for (const [r, z] of c.sources) { if (!into.has(r)) into.set(r, []); into.get(r).push([c.row, z]); }
    const list = [], source = [], copy = [], dyn = [];
    S.J.forEach((term, j) => {
      const { slots, weights } = term.scatter, parts = [[], []];
      for (let k = 0; k < slots.length; k++) {
        const r = slots[k];
        if (replaced.has(r) || (unfolded.has(r) && foldJ.has(j))) continue;
        parts[asRate[r] ? 1 : 0].push(k);
      }
      parts.forEach((keep, read) => {
        if (!keep.length) return;
        list.push(keep.length === slots.length ? term : { ...term, scatter: form(keep.map((k) => slots[k]), keep.map((k) => weights[k])) });
        source.push(j); copy.push(read); dyn.push(read ? 0 : balance[slots[keep[0]]]);
      });
      const onto = new Map();
      for (let k = 0; k < slots.length; k++) for (const [g, z] of into.get(slots[k]) ?? []) onto.set(g, (onto.get(g) ?? 0) + z * weights[k]);
      for (const [g, w] of onto) if (w !== 0) { list.push({ ...term, scatter: form([g], [w]) }); source.push(j); copy.push(1); dyn.push(0); }
    });
    for (let j = 0; j < list.length; j++) if (list[j].scatter.slots.some((r) => !replaced.has(r) && !asRate[r] && balance[r] !== dyn[j] && copy[j] === 0)) throw new RangeError('advance: mixed rows in a Jacobian scatter');
    const masked = S.M.flatMap((st, j) => (st.scatter.slots.some((r) => unfolded.has(r)) ? [j] : []));
    readingPart = { form: stencilForm(list, source, copy, Uint8Array.from(dyn), masked.length ? Int32Array.from(masked) : null), rows, asRate, singular };
    return readingPart;
  }
  // each channel's motion terms (motion(), below), indexed by channel index
  const terms = [];
  const start = new Int32Array(L.channels.length + 1);
  const byIndex = [...L.channels].sort((x, y) => x.index - y.index);
  if (!byIndex.every((c, k) => c.index === k)) throw new RangeError('advance: channel indices are not 0 … n−1');
  byIndex.forEach((c, k) => {
    if (c.slot < 0) c.inputs.forEach((x, i) => x.form.slots.forEach((q, j) => terms.push([c.offset + i, q, x.form.weights[j], c.law ? 1 : 0])));
    start[k + 1] = terms.length;
  });
  // (reaches: a motion term that reads a level or φ̂ (what Newton's levelTol is in) through a law,
  // the terms a channel's level reach sums: steady.js's levelReach)
  const potential = Uint8Array.from(L.kind, (k) => Number(k === 'level' || k === 'phi'));
  const motionTerms = { start, slope: Int32Array.from(terms, (t) => t[0]), slot: Int32Array.from(terms, (t) => t[1]), weight: Float64Array.from(terms, (t) => t[2]),
    reaches: Uint8Array.from(terms, (t) => t[3] && potential[t[1]]) };
  // Carry the Gauss residual beside conductors and in closed charge clusters. Prepare the
  // ordinary rows' increments only when a Newton retry needs them.
  const conductor = L.stores.some((st) => st.law.signed && st.row >= 0 && st.row < L.n);
  const clusterRows = new Set(clusters.flatMap((c) => c.gauss));
  const carriesGauss = r => conductor || clusterRows.has(r);
  const gaussIncrement = gaussIncrements(L, carriesGauss);
  let ordinaryGauss;
  const anchorRows = () => {
    if (ordinaryGauss === undefined) ordinaryGauss = gaussIncrements(L, r => !carriesGauss(r));
    return ordinaryGauss;
  };
  // (no floating plate's terminal takes a cut: a plate whose V is a border unknown is a port's, layout.js,
  // and a port is a third terminal, where terminalCuts takes two. Were one to, a dead contact skipped, under
  // the continuity form its row would be the cluster's continuity while the cut's residual reads the
  // terminal's balance, the two inconsistent at short steps)
  const localTerminalRows = new Set(terminalRows.filter(({ t, storing }) => L.terminalFold[t].length && storing.length === 0).map(({ ts }) => ts));
  const cutTerminals = terminalCuts(model, localTerminalRows);
  return { blockingGates, balance, terminalRows, clusters, gaussForm, continuityForm, reading, cutTerminals, rowShapes: new Map(), motionTerms,
    gaussIncrement, anchorRows, ties: tieReader(model) };
}
// Each model's symbolic part, leased (stability.js's pencil cache, the same rule): the kept one when no
// live equation holds it, else (a call nested inside another on the same model, a drive that steps
// the model itself) one of its own, since a plan's bind expires the operator bound before. The
// caller releases its lease once its equation is done (advance, however it returns).
const symbolicParts = new WeakMap();
function symbolicLease(model) {
  const kept = symbolicParts.get(model);
  if (kept && !kept.busy) { kept.busy = true; return kept; }
  if (kept) return { symbolic: symbolicPart(model), release() {} };
  const entry = { symbolic: symbolicPart(model), busy: true, release() { entry.busy = false; } };
  symbolicParts.set(model, entry);
  return entry;
}

// The Gauss rows a step carries (beside a conductor, or a closed cluster's: gaussIncrement, the head),
// as row indices (once per model). Their absolute residual is the start's, carried, never repaired: a
// rounding of the row's terms where it was last set absolutely, not where the state is now. advance's
// restart holds each to the allowance its state brings (advance.js, state.gaussAllowance)
const carriedRows = new WeakMap();
export function carriedGaussRows(model) {
  let rows = carriedRows.get(model);
  if (!rows) {
    const lease = symbolicLease(model);
    try { rows = Int32Array.from(lease.symbolic.gaussIncrement ?? [], (g) => g.row); } finally { lease.release(); }
    carriedRows.set(model, rows);
  }
  return rows;
}

export function stepEquation(model, drive, changes, opts, diagnostics) {
  const L = model.layout, D = model.facts;
  const { n, nRows, stencils: S } = L;
  const lease = symbolicLease(model);
  const { blockingGates, balance, terminalRows, clusters, gaussForm, continuityForm, reading, cutTerminals, rowShapes, motionTerms, gaussIncrement, anchorRows, ties } = lease.symbolic;
  let active = gaussForm;
  const F = new Float64Array(n), scale = new Float64Array(n), sensitivity = new Float64Array(n);
  const amount = new Float64Array(L.stores.length), previousAmount = new Float64Array(amount.length);
  const plate = new Float64Array(D.nt), previousPlate = new Float64Array(D.nt);
  const acc = new Float64Array(2), compensation = new Float64Array(n);
  const rowStorage = new Float64Array(nRows), storageGross = new Float64Array(nRows);
  const rowStorageDrift = new Float64Array(nRows), source = new Float64Array(n), sourceDrift = new Float64Array(n);
  const sourceGross = new Float64Array(n), cutRate = new Float64Array(n), cutDrift = new Float64Array(n);
  const stretchHi = new Float64Array(D.ns), stretchLo = new Float64Array(D.ns);
  const stretchDrift = new Float64Array(D.ns), stretchGross = new Float64Array(D.ns);
  const stretchAmount = new Float64Array(D.ns);
  const channelDrift = new Float64Array(L.channels.length), channelReach = new Float64Array(L.channels.length), plateDrift = new Float64Array(D.nt);
  const rowReach = new Float64Array(n);
  const current = new Float64Array(D.nt), supply = new Float64Array(D.nt), displacement = new Float64Array(D.nt);
  // Terminal-current round-off from the Gauss ledger, in A/m²; and a terminal's own charge over the step,
  // what it is known to (chargeNoise, below), with each terminal's supplies' gross
  let currentFloor = 0, currentResolution = 0, chargeNoise = 0;
  const supplyGross = new Float64Array(D.nt);
  const conserved = drive.conserved, kinds = drive.terminalKinds ?? drive.kinds;
  const clusterOld = kinds.some((kind) => kind !== 'V') ? new Float64Array(clusters.length) : null;
  const processes = [];
  for (const g of drive.groups) {
    for (let k = 0; k < g.combinations.length; k++) {
      processes.push({
        name: g.key, weights: g.weights[k], // (its nonzeros, [stretch, weight] pairs: facts.js)
        // (its coefficients the declared stoichiometry's: its rate acts through its scale, a cross-section)
        channels: g.members.flatMap(({ channel }, j) => g.combinations[k][j] ? [[channel, g.combinations[k][j] * channel.scale]] : []),
      });
    }
  }
  // (the shared ties' reader and the Gauss rows' increments are the model's: in the symbolic part)
  const incrementAcc = new Float64Array(2), incrementAcc2 = new Float64Array(2), storeChange = new Float64Array(L.stores.length);
  const changeInputs = Array.from({ length: L.arity + 1 }, (_, k) => new Float64Array(k));
  let old, h, a, b, anchoredGauss = null;

  // A channel's change under the final Newton correction; scale the correction's rounding
  // against that channel's inputs rather than the fastest process in the block.
  // (its terms flat, motionTerms: each input's slope index, slot and weight, in the record's order;
  // addTerm's arithmetic inlined, the same operations in the same order)
  function motion(c, ws, delta) {
    if (c.slot >= 0) return Math.abs(delta[c.slot]);
    const { start, slope, slot, weight: w } = motionTerms, slopes = ws.slopes;
    let hi = 0, lo = 0, gross = 0, sensitivity = 0;
    for (let q = start[c.index]; q < start[c.index + 1]; q++) {
      const weight = slopes[slope[q]] * w[q], x = delta[slot[q]];
      // addTerm(acc, weight, x, 0)
      const p = weight * x, sum = hi + p;
      if (sum - sum === 0) {
        let e = Math.abs(hi) >= Math.abs(p) ? hi - sum + p : p - sum + hi;
        if (weight !== 1 && weight !== -1) {
          const cx = SPLIT * x, xh = cx - (cx - x), xl = x - xh;
          const cn = SPLIT * weight, nh = cn - (cn - weight), nl = weight - nh;
          e += nh * xh - p + nh * xl + nl * xh + nl * xl;
        }
        lo += e + weight * 0;
      }
      hi = sum;
      gross += Math.abs(weight * x);
      sensitivity += Math.abs(weight);
    }
    return Math.abs(hi + lo) + 8 * EPS * gross + levelFloor(sensitivity, pairResolution);
  }

  // a Gauss row as its change over the step, the start's residual carried (the head)
  function incrementGauss(list, x) {
    for (const { row, channels, stores } of list) {
      incrementAcc[0] = 0;
      incrementAcc[1] = 0;
      for (const [c, w] of channels) addTerm(incrementAcc, w, changeOf(c, x), 0);
      for (const [st, w] of stores) addTerm(incrementAcc, w, storeChange[st.index], 0);
      F[row] = incrementAcc[0];
      compensation[row] = incrementAcc[1];
    }
  }
  function residual(x) {
    changes(old, x, amount, plate);
    if (gaussIncrement || anchoredGauss) storeChange.set(amount);
    compensation.fill(0);
    rowStorage.fill(0);
    storageGross.fill(0);
    const { sRow, sIndex, on, tStart, tSlope, tW } = storeTable(L);
    for (let q = 0; q < sRow.length; q++) {
      const row = sRow[q];
      if (row < 0) continue;
      const j = sIndex[q], next = a * amount[j], past = b * previousAmount[j];
      rowStorage[row] += next - past;
      storageGross[row] += Math.abs(next) + Math.abs(past);
      amount[j] = next - past;
    }
    // a terminal's row: its supplies' storage changes and its charge's, by the same time formula
    for (const { ts, t, supplies } of terminalRows) {
      let d = 0, gross = Math.abs(a * plate[t]) + Math.abs(b * previousPlate[t]);
      for (const pair of supplies) { const r = pair[0], g = pair[1]; d += g * rowStorage[r]; gross += Math.abs(g) * storageGross[r]; }
      rowStorage[ts] = d + (a * plate[t] - b * previousPlate[t]);
      storageGross[ts] = gross;
    }
    const { ws } = x;
    for (let r = 0; r < n; r++) {
      const w = balance[r] ? h : 1;
      F[r] = w * ws.Fhi[r];
      compensation[r] = w * ws.Flo[r];
      scale[r] = w * ws.scale[r] + storageGross[r];
      sensitivity[r] = w * ws.rowJ[r];
    }
    if (gaussIncrement) incrementGauss(gaussIncrement, x);
    if (anchoredGauss) incrementGauss(anchoredGauss, x);
    const slopes = ws.slopes;
    for (let k = 0; k < on.length; k++) {
      const q = on[k], r = sRow[q];
      acc[0] = F[r]; acc[1] = compensation[r];
      // Keep the storage increment's cancellation with F. The identities use it too.
      addTerm(acc, 1, amount[sIndex[q]], 0);
      F[r] = acc[0]; compensation[r] = acc[1];
      for (let t = tStart[k]; t < tStart[k + 1]; t++) sensitivity[r] += a * Math.abs(slopes[tSlope[t]] * tW[t]);
    }
    for (const { ts, storing } of terminalRows) {
      acc[0] = F[ts]; acc[1] = compensation[ts];
      addTerm(acc, 1, rowStorage[ts], 0);
      F[ts] = acc[0]; compensation[ts] = acc[1];
      for (const pair of storing) { const j = pair[0], w = pair[1]; sensitivity[ts] += a * Math.abs(ws.coefM[j] * w); }
    }
    // The previous charge increment is zero in the voltage-driven constraint.
    if (active === continuityForm) clusters.forEach((c, k) => {
      acc[0] = 0; acc[1] = 0;
      let gross = 0, sens = 0;
      for (const pair of c.sources) { const r = pair[0], z = pair[1]; addTerm(acc, z, ws.Fhi[r], ws.Flo[r]); gross += Math.abs(z) * ws.scale[r]; sens += Math.abs(z) * ws.rowJ[r]; }
      if (b !== 0 && clusterOld) { addTerm(acc, -b / h, clusterOld[k], 0); gross += Math.abs((b / h) * clusterOld[k]); }
      F[c.row] = acc[0]; compensation[c.row] = acc[1]; scale[c.row] = gross; sensitivity[c.row] = sens;
    });
    for (let r = 0; r < n; r++) F[r] += compensation[r];
  }

  // a charge channel's change over the step: a slot's compensated difference, a law's own change
  const changeOf = (c, x) => channelChange(c, old, x, incrementAcc2, changeInputs);

  function coefficients(ws) {
    const { list, dynamic, srcIndex, bounds, maskM } = active, coefJ = ws.coefJ, J = bounds.J;
    for (let j = 0; j < list.length; j++) J[j] = coefJ[srcIndex[j]] * (dynamic[j] ? h : 1);
    bounds.M = ws.coefM;
    if (maskM) { const M = active.coefM; M.set(ws.coefM); for (let k = 0; k < maskM.length; k++) M[maskM[k]] = 0; bounds.M = M; }
    bounds.b = a;
    return bounds;
  }

  // Rows transformed for a step: island rows (a stalled fixed step's retry) and each current- or
  // resistance-driven terminal's row read at a cut (terminal-cuts.js), its residual the w-sum of the
  // step's rows: h times the net rates of the channels the sum leaves, and the weighted storage
  // changes (the cut side's stores, the terminal's supplies and its charge), compensated.
  // (its structure, a function of the form, the islands and the cuts alone: the bordered plan and each
  // border row's terms; a cut equation's is kept in the leased symbolic part, keyed by its form and cuts)
  // (Kirchhoff's law by each terminal's V̂ behind a resistance: the current it brings, mol/(m²·s) a RT)
  const behind = Array.from(L.terminalSlot).flatMap((ts, t) => (ts >= 0 && model.terminals[t].drive === 'R' ? [[ts, model.VT / (model.terminals[t].R * FARADAY)]] : [])), grounds = form(behind.map(([ts]) => ts), behind.map(([, g]) => g));
  function rowShape(islands, cuts) {
    const { transform: islandT, pins: islandPins } = islandBorder(n, 0, islands), cutT = cutTransform(cuts);
    const transform = (sc) => islandT(cutT(sc));
    const lift = list => list.map(st => ({ ...st, scatter: transform(st.scatter) }));
    // (the whole device's row, Kirchhoff's law (terminal-cuts.js), holds no storage and no flux, so it is read without h, its coefficients
    // each resistance's own: times h, a step short beside R × the rounding of the rows' ε/Δx would lose the device's level)
    const closed = new Set(cuts.filter(({ whole }) => whole).map(({ row }) => row)), open = (st) => { const { slots, weights } = st.scatter, at = [...slots.keys()].filter((k) => !closed.has(slots[k])); return at.length === slots.length ? st : { ...st, scatter: form(at.map((k) => slots[k]), at.map((k) => weights[k])) }; };
    const { src: srcJ } = active, lifted = (list) => (closed.size ? lift(list).map(open) : lift(list)), read = cuts[0]?.net ? cutStencils(L, cuts, active.list, active.list.map((_, j) => S.srcJ[srcJ(j)])) : null, J = read ? active.list.map((st, j) => ({ ...st, scatter: read[j] })) : lifted(active.list), M = lifted(S.M), nb = islands.length + cuts.length;
    const bordered = compileOperator({ sizes: L.sizes, border: L.border + nb, J, M, fixed: [...islandPins, ...cutPins(cuts), ...cuts.filter(({ whole }) => whole).map(({ row }) => ({ scatter: form([row], [1]), form: grounds }))] });
    const terms = Array.from({ length: nb }, () => ({ channels: [], stores: [], J: [], M: [] }));
    const member = new Int32Array(n).fill(-1);
    islands.forEach(({ rows }, i) => { for (const r of rows) member[r] = i; });
    for (const st of L.stores) if (st.row >= 0 && st.row < n && member[st.row] >= 0) terms[member[st.row]].stores.push(st);
    for (const channel of L.channels) {
      if (channel.carries !== 'species') continue;
      const sc = islandT(form(channel.rows, channel.nu));
      sc.slots.forEach((r, j) => { if (r >= n) terms[r - n].channels.push([channel, -sc.weights[j]]); });
    }
    // a cut's row: its channels' net weights, and its weighted storage rows (each row's stores, the
    // terminal's charge apart)
    cuts.forEach((cut, k) => {
      const t = terms[islands.length + k];
      t.channels = cut.channels;
      t.rows = new Map();
      for (const st of L.stores) {
        if (cut.whole || st.row < 0 || st.row === cut.ts) continue;
        const w = cut.residualWeight(st.row);
        if (w !== 0) { t.stores.push([st, w]); t.rows.set(st.row, w); }
      }
      t.rows = Array.from(t.rows); // (its entries, in order: a Map's iteration made an array an entry)
    });
    function collect(list, part, weight) {
      list.forEach(({ scatter }, j) => scatter.slots.forEach((r, k) => {
        if (r >= n) terms[r - n][part].push([j, Math.abs(scatter.weights[k]) * weight(j)]);
      }));
    }
    collect(J, 'J', j => S.normJ[srcJ(j)]);
    collect(M, 'M', j => M[j].form.weights.reduce((sum, w) => sum + Math.abs(w), 0));
    return { bordered, terms };
  }
  function rowEquation(ws, withIslands, own = null) {
    const islands = withIslands ? islandsOf(L, ws, new Set(), 1e-8) : [];
    const cuts = own ?? chooseCuts(model, cutTerminals, ws, n + islands.length);
    if (!islands.length && !cuts.length) return null;
    let shape;
    if (withIslands) shape = rowShape(islands, cuts);
    else {
      const key = `${active === gaussForm ? 'gauss' : 'continuity'} ${own ? 'host ' : ''}${cuts.map((cut) => `${cut.t}@${cut.at}`).join(';')}`;
      shape = rowShapes.get(key);
      if (!shape) rowShapes.set(key, (shape = rowShape(islands, cuts)));
    }
    const { bordered, terms } = shape, { src: srcJ, isCopy } = active, nb = islands.length + cuts.length;
    // (each cut's terms flat, in their lists' order: its stores, rows, channels, J and M pairs read at every
    // residual, typed arrays rather than [record, weight] pairs; the same products and sums in the same order)
    const flat = cuts.map((cut, k) => {
      const t = terms[islands.length + k];
      return {
        stI: Int32Array.from(t.stores, (p) => p[0].index), stW: Float64Array.from(t.stores, (p) => p[1]),
        rR: Int32Array.from(t.rows, (p) => p[0]), rW: Float64Array.from(t.rows, (p) => p[1]),
        cSlot: Int32Array.from(t.channels, (p) => p[0].slot), cIndex: Int32Array.from(t.channels, (p) => p[0].index), cW: Float64Array.from(t.channels, (p) => p[1]),
        jSrc: Int32Array.from(t.J, (p) => srcJ(p[0])), jCopy: Uint8Array.from(t.J, (p) => (isCopy(p[0]) ? 1 : 0)), jW: Float64Array.from(t.J, (p) => p[1]),
        mJ: Int32Array.from(t.M, (p) => p[0]), mW: Float64Array.from(t.M, (p) => p[1]),
      };
    });
    const finalF = new Float64Array(bordered.size), finalScale = new Float64Array(bordered.size);
    const finalSensitivity = new Float64Array(bordered.size);
    return {
      size: bordered.size, F: finalF, scale: finalScale, sensitivity: finalSensitivity,
      replaced: { rows: [...islands.map(({ pin }) => pin), ...cuts.map((cut) => cut.ts)], F, scale, sensitivity },
      rowName: r => r < n ? L.keys[r] : r < n + islands.length ? `the island of ${L.keys[islands[r - n].pin]}`
        : `${cuts[r - n - islands.length].terminal}'s current at its cut`,
      cuts: cuts.map((cut) => ({ terminal: cut.terminal, between: [cut.at, cut.at + 1] })),
      bind: x => bordered.bind(coefficients(x.ws)),
      check,
      // each row's rate part at a sample, the part its residual multiplies by h (rates, below): a kept
      // row's own, a border row's net channel rates, 0 on a pin
      rates(x, into) {
        rates(x, into);
        for (const r of this.replaced.rows) into[r] = 0;
        for (let i = 0; i < nb; i++) {
          let v = 0;
          if (!cuts[i - islands.length]?.whole) for (const [c, w] of terms[i].channels) v += w * (c.slot < 0 ? x.ws.rate[c.index] : x.u[c.slot] + x.uLo[c.slot]);
          into[n + i] = v;
        }
        return into;
      },
      // each row's storage part for given changes (storageRows, below): a kept row's own, an island's
      // its stores' sum, a cut's its weighted stores and its terminal's charge, 0 on a pin
      storageRows(stores, plates, into) {
        storageRows(stores, plates, into);
        for (const r of this.replaced.rows) into[r] = 0;
        for (let i = 0; i < nb; i++) {
          const t = terms[i];
          let v = 0;
          if (i < islands.length) for (const st of t.stores) v += a * stores[st.index];
          else {
            for (const pair of t.stores) v += pair[1] * a * stores[pair[0].index];
            const { t: own, whole } = cuts[i - islands.length];
            if (!whole) v += a * plates[own];
          }
          into[n + i] = v;
        }
        return into;
      },
      residual(x) {
        residual(x);
        finalF.set(F); finalScale.set(scale); finalSensitivity.set(sensitivity);
        islands.forEach(({ pin, rows }, i) => {
          const t = terms[i], row = n + i;
          let gross = 0, response = 0;
          acc.fill(0);
          for (const st of t.stores) addTerm(acc, 1, amount[st.index], 0);
          for (const r of rows) gross += storageGross[r];
          for (const pair of t.channels) { const c = pair[0], w = pair[1];
            const rate = c.slot < 0 ? x.ws.rate[c.index] : x.u[c.slot];
            const low = c.slot < 0 ? 0 : x.uLo[c.slot];
            addTerm(acc, h * w, rate, low);
            gross += h * Math.abs(w * rate);
          }
          for (const pair of t.J) { const j = pair[0], w = pair[1]; response += (isCopy(j) ? 1 : h) * w * Math.abs(x.ws.coefJ[srcJ(j)]); }
          for (const pair of t.M) { const j = pair[0], w = pair[1]; response += a * w * Math.abs(x.ws.coefM[j]); }
          finalF[pin] = finalScale[pin] = 0; finalSensitivity[pin] = 1;
          finalF[row] = acc[0] + acc[1]; finalScale[row] = gross; finalSensitivity[row] = response;
        });
        const { rate: rateOf, coefJ, coefM } = x.ws, xu = x.u, xLo = x.uLo;
        for (let k = 0; k < cuts.length; k++) {
          const cut = cuts[k], f = flat[k], row = cut.row;
          let gross = 0, response = 0;
          acc.fill(0);
          for (let q = 0; q < f.stI.length; q++) addTerm(acc, f.stW[q], amount[f.stI[q]], 0);
          for (let q = 0; q < f.rR.length; q++) gross += Math.abs(f.rW[q]) * storageGross[f.rR[q]];
          if (cut.whole) response = grounds.weights.reduce((v, w) => v + Math.abs(w), 0);
          else {
            const dq = a * plate[cut.t] - b * previousPlate[cut.t];
            addTerm(acc, 1, dq, 0);
            gross += Math.abs(a * plate[cut.t]) + Math.abs(b * previousPlate[cut.t]);
          }
          for (let q = 0; q < f.cW.length; q++) {
            const slot = f.cSlot[q], w = f.cW[q];
            const rate = slot < 0 ? rateOf[f.cIndex[q]] : xu[slot];
            const low = slot < 0 ? 0 : xLo[slot];
            addTerm(acc, (cut.whole ? 1 : h) * w, rate, low);
            gross += (cut.whole ? 1 : h) * Math.abs(w * rate);
          }
          for (let q = 0; q < f.jW.length; q++) response += (f.jCopy[q] ? 1 : h) * f.jW[q] * Math.abs(coefJ[f.jSrc[q]]);
          for (let q = 0; q < f.mW.length; q++) response += a * f.mW[q] * Math.abs(coefM[f.mJ[q]]);
          finalF[cut.ts] = finalScale[cut.ts] = 0; finalSensitivity[cut.ts] = 1;
          finalF[row] = acc[0] + acc[1]; finalScale[row] = gross; finalSensitivity[row] = response;
        }
      },
    };
  }
  // a stalled fixed step's retry: island rows (with the cuts), where there are islands
  const islandEquation = (ws) => (islandsOf(L, ws, new Set(), 1e-8).length ? rowEquation(ws, true) : null);
  // a battery's particle, its terminal's row read whole (terminal-cuts.js hostCuts), the retry of a step that failed: at its reactions, h times their conductance;
  // or with its lithium's balances summed too, the current then what the lithium stores, a times their stores' slopes; whichever is less, since the
  // other's terms cancel to rounding in it. (null: no such terminal)
  const hosts = L.terminalEnd.some((end) => end) ? terminalCuts(model, new Set(), { hosts: true }) : [], hostEqs = new Map();
  const hostEquation = (ws) => {
    if (!hosts.length) return null;
    const g = conductances(L, ws), cuts = hosts.map(({ t, ts, reads }, k) => {
      const stored = (st) => st.inputs.reduce((sum, _, i) => sum + Math.abs(ws.slopes[st.offset + i]), 0);
      const size = ({ channels, weight }) => h * channels.reduce((sum, [c, w]) => sum + Math.abs(w) * g[c.index], 0) + a * L.stores.reduce((sum, st) => sum + (st.row === ts || !weight.has(st.row) ? 0 : Math.abs(weight.get(st.row)) * stored(st)), 0);
      const best = reads.reduce((x, y) => (size(y) < size(x) ? y : x));
      return { t, ts, terminal: model.terminals[t].name, at: best.at, row: n + k, weights: best.weight, residualWeight: (r) => best.weight.get(r) ?? 0, channels: best.channels, net: best.net, whole: false };
    });
    const key = `${active === gaussForm ? 'gauss' : 'continuity'} ${cuts.map(({ at }) => at).join()}`;
    if (!hostEqs.has(key)) hostEqs.set(key, rowEquation(ws, false, cuts));
    return hostEqs.get(key);
  };
  // the step's rows where a terminal's row is read at a cut: made once, at the first step's state
  // (the terminals' cut candidates are the model's: in the symbolic part)
  // (one per form of the step's J)
  const cutEqs = new Map();
  const cutEquation = (ws) => {
    if (!cutTerminals.length) return null;
    if (!cutEqs.has(active)) cutEqs.set(active, rowEquation(ws, false));
    return cutEqs.get(active);
  };

  function check(x, correction) {
    const { ws } = x;
    if (anchoredGauss) {
      for (const { row } of anchoredGauss) {
        if (!(Math.abs(ws.F[row]) <= Number.MIN_VALUE + rowFloor(ws.scale[row], ws.rowJ[row], opts.rowTol, opts.levelTol))) {
          return `the absolute Gauss balance at ${L.keys[row]} exceeds its row tolerance`;
        }
      }
    }
    stretchHi.fill(0); stretchLo.fill(0); stretchDrift.fill(0); stretchGross.fill(0); stretchAmount.fill(0);
    rowStorageDrift.fill(0); source.fill(0); sourceGross.fill(0); sourceDrift.fill(0); rowReach.fill(0);
    let mobile = 0, bulkCharge = 0, chargeGross = 0, mobileGross = 0, mobileDrift = 0;
    for (const st of L.stores) {
      if (st.row < 0) continue;
      const j = st.index, row = st.row, d = amount[j], s = row < n ? D.stretches.id[row] : -1;
      // The amount can move at the resolution of its compensated activity even
      // when both the increment and the computed correction vanish.
      let drift = levelFloor(a * Math.abs(ws.amount[j]) + (a + b) * Math.abs(old.ws.amount[j]), pairResolution);
      // Its inputs' change under the last correction, and that change's rounding, 8ε of its terms (as a
      // channel's, motion() above): the factor's answer for each slot is good to ε of its size, so where the
      // correction is the mode that moves φ̂ and each level by z·δ at fixed amounts, an input reading η −
      // z·φ̂ moves by an ulp of δ, or by exactly 0. (Without the gross, a quiet box whose last correction
      // cancelled to 0 would be held to the history term's rounding alone, BDF2's b·ΔS_old, ΔS_old an ulp of
      // the step before's δ, and fixed steps at a held current would be refused at a cut on a coin flip of
      // which box's correction cancelled exactly: test/advance-jump-refusals.test.js)
      for (let k = 0; k < st.inputs.length; k++) {
        const f = st.inputs[k].form;
        let dInput = 0, gross = 0;
        for (let i = 0; i < f.slots.length; i++) {
          const v = f.weights[i] * correction[f.slots[i]];
          dInput += v;
          gross += Math.abs(v);
        }
        drift += a * Math.abs(ws.slopes[st.offset + k]) * (Math.abs(dInput) + 8 * EPS * gross);
      }
      rowStorageDrift[row] += drift;
      if (s >= 0) {
        acc[0] = stretchHi[s]; acc[1] = stretchLo[s];
        addTerm(acc, 1, d, 0);
        stretchHi[s] = acc[0]; stretchLo[s] = acc[1];
        stretchGross[s] += Math.abs(d);
        stretchAmount[s] += Math.abs(ws.amount[j]);
        stretchDrift[s] += drift;
        mobile += st.charge * d;
        mobileGross += Math.abs(st.charge * d);
        mobileDrift += Math.abs(st.charge) * drift;
      }
      // All physical species storage, held or solved, enters Gauss.
      bulkCharge += st.charge * d;
      chargeGross += Math.abs(st.charge) * storageGross[row];
    }

    for (const weights of conserved) {
      acc.fill(0);
      let size = 0, floor = 0;
      for (const pair of weights) { const s = pair[0], w = pair[1];
        if (s >= D.ns) {
          // a terminal's charge, where a held current leaves it in the combination: its change, less
          // what the held current brought in over the step (h·I/F, the drive sample)
          const t = s - D.ns, dq = a * plate[t] - b * previousPlate[t];
          addTerm(acc, w, dq, 0);
          for (const rb of L.readbacks) if (rb.kind === 'supply' && rb.terminal === t && rb.gauge) {
            addTerm(acc, w * rb.gauge, rowStorage[rb.index], 0);
            size += Math.abs(w * rb.gauge) * Math.abs(x.ws.Sall[rb.index]);
          }
          if (kinds[t] === 'I') addTerm(acc, -w * h, x.V[t], 0);
          size += Math.abs(w) * (Math.abs(dq) + Math.abs(h * x.V[t]) + Math.abs(x.ws.Q[t]));
          // (held there by the terminal's row, solved to Newton's floor, not by a cancellation)
          const ts = L.terminalSlot[t];
          if (ts >= 0) floor += Math.abs(w) * rowFloor(scale[ts], sensitivity[ts], opts.rowTol, opts.levelTol);
          continue;
        }
        addTerm(acc, w, stretchHi[s], stretchLo[s]);
        size += Math.abs(w) * stretchAmount[s];
      }
      const gap = Math.abs(acc[0] + acc[1]);
      if (!(gap <= 128 * EPS * size + floor + Number.MIN_VALUE)) return 'a conserved combination moved beyond round-off';
      diagnostics.conservationError = Math.max(diagnostics.conservationError, size ? gap / size : 0);
    }
    plateDrift.fill(0);
    for (const c of L.channels) {
      channelDrift[c.index] = c.carries === 'species' ? h * motion(c, ws, correction) : 0;
      // (a field's charge on a plate, its motion under the last correction: the plate's share of what the
      // reading moves when Newton stops, as the supplies' is below)
      if (c.carries === 'charge' && c.readback.length) { const m = a * motion(c, ws, correction); for (const { h: rb, nu } of c.readback) plateDrift[L.readbacks[rb].terminal] += Math.abs(nu) * m; }
      let g = 0;
      for (let q = motionTerms.start[c.index]; q < motionTerms.start[c.index + 1]; q++) if (motionTerms.reaches[q]) g += Math.abs(ws.slopes[motionTerms.slope[q]] * motionTerms.weight[q]);
      channelReach[c.index] = h * levelFloor(g, opts.levelTol);
    }
    for (const { channel: c } of D.columns) {
      const transfer = h * rateAt(x, c);
      for (let j = 0; j < c.rows.length; j++) {
        const r = c.rows[j], weight = c.nu[j];
        source[r] += weight * transfer;
        sourceGross[r] += Math.abs(weight * transfer);
        sourceDrift[r] += Math.abs(weight) * channelDrift[c.index];
        rowReach[r] += Math.abs(weight) * channelReach[c.index];
      }
    }
    for (let r = 0; r < n; r++) {
      source[r] -= rowStorage[r];
      sourceGross[r] += storageGross[r];
      sourceDrift[r] += rowStorageDrift[r];
    }

    for (const chain of D.chains) {
      if (!chain) continue;
      const { rows, edges } = chain, m = edges.length;
      let best = 0;
      for (let k = 0; k < m; k++) {
        let v = 0, drift = 0;
        for (const { channel: c, sign } of edges[k]) {
          const flux = h * rateAt(x, c);
          v += sign * flux;
          drift += Math.abs(sign) * (channelDrift[c.index] + 8 * EPS * Math.abs(flux));
        }
        cutRate[k] = v; cutDrift[k] = drift;
        if (drift < cutDrift[best]) best = k;
      }
      for (let direction = -1; direction <= 1; direction += 2) {
        let sourceSum = 0, gross = 0, drift = 0;
        for (let k = best + direction; k >= -1 && k <= m; k += direction) {
          const r = rows[direction < 0 ? k + 1 : k];
          sourceSum += source[r];
          gross += sourceGross[r];
          drift += sourceDrift[r];
          const endpoint = k < 0 || k === m;
          const flow = endpoint ? 0 : cutRate[k], error = endpoint ? 0 : cutDrift[k];
          const gap = Math.abs(direction * (flow - cutRate[best]) - sourceSum);
          if (!(gap <= opts.balanceTol * (Math.abs(flow) + Math.abs(cutRate[best]) + gross)
            + 10 * (error + cutDrift[best] + drift) + Number.MIN_VALUE)) {
            return `the storage and flux at a cut of ${L.keys[rows[0]]} do not balance`;
          }
        }
      }
    }
    // A stretch's and a process's budget each allow their reactions' level reach (channelReach, summed by row
    // in rowReach): what a level change of levelTol across a reaction moves its rate, h times its conductance
    // to the levels and φ̂ it reads, the unit Newton's row test admits (steady.js's levelReach, the steady
    // audit's). Without it a trap's X⁻ in a neutral region, a one-row stretch whose capture runs ~3e16 times
    // its net each way, would be refused at every h, its imbalance over its own floor and far under its
    // capture's reach. (Its storage's reach, the rest of that floor, isn't added: the reactions' covers the
    // trap's every audit many times over, and a mobile stretch's storage reach would be 2e-14 of its whole
    // stock; test/trap.test.js.)
    for (const rows of D.stretches.lists) {
      acc.fill(0);
      let gross = 0, drift = 0;
      for (const r of rows) {
        addTerm(acc, 1, source[r], 0);
        gross += sourceGross[r]; drift += sourceDrift[r] + rowReach[r];
      }
      if (!(Math.abs(acc[0] + acc[1]) <= opts.balanceTol * gross + 10 * drift + Number.MIN_VALUE)) {
        return `the storage and sources in the stretch of ${L.keys[rows[0]]} do not balance`;
      }
    }
    for (const g of processes) {
      acc.fill(0);
      let gross = 0, drift = 0;
      for (const pair of g.weights) { const s = pair[0], w = pair[1];
        addTerm(acc, w, stretchHi[s], stretchLo[s]);
        gross += Math.abs(w) * stretchGross[s];
        drift += Math.abs(w) * stretchDrift[s];
      }
      for (const pair of g.channels) { const c = pair[0], w = pair[1];
        const v = h * rateAt(x, c);
        addTerm(acc, -w, v, 0);
        gross += Math.abs(w * v); drift += Math.abs(w) * (channelDrift[c.index] + channelReach[c.index]);
      }
      if (!(Math.abs(acc[0] + acc[1]) <= opts.balanceTol * gross + 10 * drift + Number.MIN_VALUE)) {
        return `the storage and sources of ${g.name} do not balance`;
      }
    }
    // Charge continuity for the free device, and the difference of its two Gauss ledgers.
    // Held boxes' mobile storage is part of their terminal supply, including in a contact
    // with a capacitor; it must cancel the held charge in the second identity.
    supply.fill(0); supplyGross.fill(0);
    let supplied = 0, exchangeGross = 0, supplyDrift = 0, sumPlate = 0, net = 0, netGross = 0;
    for (const rb of L.readbacks) {
      if (rb.kind !== 'supply' || !rb.gauge) continue;
      const r = rb.index, f = h * ws.R[r - n], d = rowStorage[r];
      supply[rb.terminal] += rb.gauge * (f + d);
      supplyGross[rb.terminal] += Math.abs(rb.gauge) * (Math.abs(f) + Math.abs(d));
      supplied += rb.gauge * f;
      exchangeGross += Math.abs(rb.gauge * f);
    }
    for (const c of L.channels) {
      for (const { h: rbIndex, nu } of c.readback) {
        const rb = L.readbacks[rbIndex];
        if (rb.kind === 'supply') supplyDrift += Math.abs(rb.gauge * nu) * channelDrift[c.index];
      }
    }
    for (let t = 0; t < D.nt; t++) {
      const dq = a * plate[t] - b * previousPlate[t];
      sumPlate += dq;
      chargeGross += Math.abs(a * plate[t]) + Math.abs(b * previousPlate[t]);
      const through = supply[t] + dq;
      net += through;
      netGross += Math.abs(supply[t]) + Math.abs(dq);
      current[t] = FARADAY * through / h;
      displacement[t] = FARADAY * dq / h;
      supply[t] = FARADAY * supply[t] / h;
      if (!Number.isFinite(current[t]) || !Number.isFinite(displacement[t]) ||
        !Number.isFinite(supply[t])) return 'a terminal current overflows';
    }
    if (!(Math.abs(supplied - mobile) <= opts.balanceTol * (exchangeGross + mobileGross)
      + 10 * (mobileDrift + supplyDrift) + Number.MIN_VALUE)) return 'Kirchhoff does not balance the free boxes and terminal supplies';
    // Difference of near-identical Gauss rows can be smaller than their individual assembly
    // rounding. That floor is in charge units, independent of the step size.
    let gaussRoundoff = 0, gaussDrift = 0;
    for (let r = 0; r < n; r++) {
      if (L.rowKind[r] === 'gauss' || L.rowKind[r] === 'neutrality') {
        gaussRoundoff += EPS * (a * (ws.scale[r] + old.ws.scale[r]) + 2 * b * old.ws.scale[r]);
        gaussDrift += Math.abs(ws.F[r]);
      }
    }
    const chargeFloor = 16 * gaussRoundoff + 2 * (a + b) * gaussDrift + Number.MIN_VALUE;
    // A terminal's own terms over the step, its supplies and its plate's a·Q − b·Q₋₁, rounded, and its
    // supplies' motion under the last Newton correction (an ε = 0 slab's selective contacts, its current all
    // supply, collapsed at 3e-15 s after a jump without it): the largest over the terminals, in the ledger's
    // units (advance.js adds every Gauss row's rounding and residual weighted by the terminal's sensitivity
    // to it, for Milne's charge check)
    let own = 0;
    for (let t = 0; t < D.nt; t++) own = Math.max(own, 16 * EPS * (Math.abs(a * plate[t]) + Math.abs(b * previousPlate[t]) + supplyGross[t]));
    chargeNoise = own + 10 * supplyDrift + Number.MIN_VALUE;
    // (and each plate's motion under the last correction, the largest: a solve that stops on its last
    // correction lands one correction from where the next solve, started there, lands, and a step's
    // displacement reads that motion over h at any h. A slab at 0 V stepped by a fraction of a mV moves its
    // plate by ~1e-24 mol/m² a solve, alternately, the jump's projection and each step stopping one
    // correction apart: without it the half steps' check, doubling the gap, would refuse every short step, as
    // 1/h)
    let plateMoves = 0;
    for (let t = 0; t < D.nt; t++) plateMoves = Math.max(plateMoves, plateDrift[t]);
    currentFloor = FARADAY * (chargeFloor + plateMoves) / h;
    currentResolution = currentFloor + FARADAY * (mobileDrift + supplyDrift) / h;
    if (!Number.isFinite(currentResolution)) return 'the terminal-current resolution overflows';
    if (!(Math.abs(bulkCharge + sumPlate) <= opts.balanceTol * chargeGross + chargeFloor)) {
      return 'Kirchhoff does not balance the plate and bulk charge changes';
    }
    if (!(Math.abs(net) <= opts.balanceTol * (netGross + exchangeGross + mobileGross)
      + 10 * (mobileDrift + supplyDrift) + chargeFloor)) return 'Kirchhoff does not balance the total terminal currents';
    // each shared tie's flux, read from a side's balance with its stores' change (amount: this
    // step's a·ΔS − b·ΔS_prev per store, from the residual at x)
    if (ties.size) ties.read(ws, amount, h);
    return null;
  }

  // Each row's rate part at an evaluated sample x, the term the residual multiplies by h: a balance,
  // terminal or state row's F, 0 on an algebraic row (Gauss, neutrality, a cluster's continuity,
  // which the trajectory solves exactly). On the trajectory a rate row's storage moves as
  // dS/dt = −(its rate part), so BDF2's defect on that row is c₃·h³·d²/dt² of it (advance.js,
  // carried error); a transformed equation's (a cut's, an island's) rows give theirs the same way.
  function rates(x, into) {
    for (let r = 0; r < n; r++) into[r] = balance[r] ? x.ws.F[r] : 0;
    return into;
  }
  // Each row's storage part for given changes of the stores (stores, by store index) and of the
  // terminals' charges (plates), weighted by the time formula's a and with no history term: the linear
  // map the residual applies to a step's changes (a store's own row; a terminal's row, its supplies'
  // rows and its charge), 0 on an algebraic row. advance.js's Milne estimate passes its storage gap
  // through it and the step's factor.
  function storageRows(stores, plates, into) {
    rowStorage.fill(0);
    for (let r = 0; r < n; r++) into[r] = 0;
    for (const st of L.stores) {
      const row = st.row;
      if (row < 0) continue;
      const v = a * stores[st.index];
      rowStorage[row] += v;
      if (row < n) into[row] += v;
    }
    for (const { ts, t, supplies } of terminalRows) {
      let d = a * plates[t];
      for (const pair of supplies) d += pair[1] * rowStorage[pair[0]];
      into[ts] += d;
    }
    return into;
  }

  return {
    F, scale, sensitivity, current, displacement, supply, ties: ties.value, size: n,
    get currentFloor() { return currentFloor; },
    get chargeNoise() { return chargeNoise; },
    get currentResolution() { return currentResolution; },
    residual, check, islandEquation, hostEquation, cutEquation, rates, storageRows,
    // a blocking floating gate's window (blockingGates, above) at the last step's start: its terminals'
    // names and the window's charging time C/g (the gate's capacitance over the window's transport
    // sensitivity), the longest; null where there is none
    gateNote() {
      if (!blockingGates.length || !old) return null;
      let note = null;
      for (const { sources, terminals } of blockingGates) {
        let g = 0, C = 0;
        for (const [r, z] of sources) g += Math.abs(z) * old.ws.rowJ[r];
        for (const st of L.stores) if (terminals.includes(st.terminal)) for (let k = 0; k < st.inputs.length; k++) C += Math.abs(st.charge * old.ws.slopes[st.offset + k]);
        const tau = C / g;
        if (tau > 0 && Number.isFinite(tau) && !(note && note.tau >= tau)) note = { names: terminals.map((t) => model.terminals[t].name), tau };
      }
      return note;
    },
    // the ordinary Gauss rows read as their change over the step (the head), or (on false) as themselves again
    anchorGauss(on = true) {
      anchoredGauss = on ? anchorRows() : null;
      return anchoredGauss !== null;
    },
    // (its lease on the model's symbolic part, symbolicLease: once the caller is done with it)
    release: () => lease.release(),
    use(before, older, dt, last) {
      old = before;
      anchoredGauss = null;
      h = dt;
      const q = older ? dt / last : 0;
      a = 1 + q / (1 + q);
      b = q * (q / (1 + q));
      if (older) changes(older, old, previousAmount, previousPlate);
      else { previousAmount.fill(0); previousPlate.fill(0); }
      // The step uses continuity where some cluster's transport pins its potential by less than
      // 1e-4 of its storage over the step, h·g < 1e-4·a·C (a neutral box's: by less than its storage,
      // h·g < a·C), read at the step's start
      if (clusterOld && b !== 0) clusters.forEach((c, k) => {
        let q = 0;
        for (const st of c.stores) q += st.charge * previousAmount[st.index];
        for (const t of c.plates) q += previousPlate[t];
        clusterOld[k] = q;
      });
      active = continuityForm && clusters.some((c) => {
        let g = 0, cap = 0;
        for (const [r, z] of c.sources) g += Math.abs(z) * before.ws.rowJ[r];
        for (const st of c.stores) for (let k = 0; k < st.inputs.length; k++) cap += Math.abs(st.charge * before.ws.slopes[st.offset + k]);
        // (a neutral box's row is blind to its potential: it reads charge alone, and only h·g pins φ̂
        // there, never ε as beside a Gauss row, so it keeps continuity until the step outlasts the
        // box's own charging time, h·g ≥ a·C: at 1e-4 a 'bulk' contact's conductance link cycled
        // between 7.6e-19 s, continuity converging, and 1.5e-18, Newton failing on the neutral row)
        return h * g < (c.neutral ? 1 : 1e-4) * a * cap;
      }) ? continuityForm : gaussForm;
    },
    bind: x => active.plan.bind(coefficients(x.ws)),
    // the same operator on the form's second plan: it leaves the step Newton's factor live (the current's
    // λ at a landing, state-current.js, while the landing's resolution reads the step's own factor)
    bindApart: x => (active.apart ??= active.compile()).bind(coefficients(x.ws)),
    // The reading's equation at x (state-current.js): the step's matrix at h = 0 with every row the
    // trajectory solves as a rate read as one (the symbolic part's reading(), above). bind(x) then binds
    // it, until the next use: a plan of its own, never a step's, so the step Newton's last factor stays
    // live. Returns { rows: [{ row, sources: [[r, w]] }], each such row and the rows
    // whose rates H sums (its drive part is Σ w·∂F_r/∂V̂), asRate: the rate rows read as rates,
    // singular: each closed cluster left out, its Gauss rows (its continuity beyond the frame) }.
    useReading(x) {
      anchoredGauss = null;
      old = x; h = 0; a = 1; b = 0;
      previousAmount.fill(0); previousPlate.fill(0);
      const part = reading();
      active = part.form;
      return part;
    },
  };
}
