// A terminal's row read at a cut, for every Newton that solves a current- or resistance-driven
// terminal's row: the steady solve (steady.js), advance's steps (step-equation.js) and branch's
// corrector (branch.js).
//
// Where a terminal's voltage is an unknown (a held current, a source behind R) its row is the
// current at its contact box: Σ z·(the held boxes' supplies), each a rate rounded at its own gross,
// which at an ohmic contact is the majority carriers' drift and diffusion, ~5e10 A/m² cancelling to
// a reverse diode's 1e-6 (read there, a third of held currents would be refused where the
// voltage-held route answers, and advance's long steps stall at them).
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
// A battery's particle fed through a port is the exception to all of that (hostCuts). Its conductor runs to an end no contact is
// on, and its terminal's row is folded short of that end (layout.js terminalEnd): it reads the current through the metal's last
// link. Its first cut is the fold made whole, the current read at the reactions, and is taken where those conduct less than the
// link: above a steep drop of a host's voltage curve a reaction is 1e15 times slower, and read through the metal its share is
// rounding, so that a battery at rest came back a tenth of a volt off, or not at all. Where the reactions conduct more they
// cancel in their turn (the species' level follows the electrons'), and the link reads better. Behind a resistance a third is
// least of all: the inserted species' balances summed too, and the resistance alone is left, at a steady state no current to pass it.
// A time step, where a step as it is has failed, takes the second or the third (step-equation.js hostEquation): with the species'
// balances in it, the row says that the current is what the host stores.
//
// Where neither terminal is at a voltage, one behind a resistance alone ties the whole device's level, all its potentials
// together, by 1/R: past the far end that one's row takes the other terminal's too (whole), and what is left is
// Kirchhoff's law, I + (V_s − V)/R = 0, with no flux and, the device's charge being Gauss's, no storage. (Read at the
// contact or a cut, h/R stands against the rounding of every charge stored, and a step too short for it walks the level at random.)
//
// terminalCuts(model, replaced, { hosts }) → the terminals that take a cut (replaced: the rows laws take; hosts: a particle's too,
//   for a caller whose stencils go through cutStencils);
// chooseCuts(model, terminals, ws, rowBase) → [{ t, ts, terminal, at, row, weights, residualWeight,
//   channels, whole }]: each terminal's cut (between nodes at and at + 1), its border row index rowBase + k,
//   the stencils' row weights (a Map), each row's weight in the residual, and each channel with a net
//   weight W (the charge per unit rate the summed row carries, F's sign: Σ −ν·w);
// cutTransform(cuts) → a stencil scatter's transform; cutStencils(L, cuts, J, srcJ) → every J stencil's scatter transformed (the layout's, or a list of them); cutPins(cuts) → the pins (x_V − s = 0).
import { form } from './forms.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';

export function terminalCuts(model, replaced = new Set(), { hosts = false } = {}) {
  const L = model.layout, n = L.n, nt = model.terminals.length;
  if (hosts && L.terminalEnd.some((end) => end)) return hostCuts(L, model.facts.stretches).map((host) => ({ ...host, reads: host.reads.filter(({ rows }) => !rows.some((r) => replaced.has(r))) }));
  if (nt !== 2 || !L.terminalSlot.some((s) => s >= 0)) return [];
  const nodeOf = (row) => (row < n ? L.node[row] : L.readbacks[row - n].node);
  const span = model.terminals.map(() => [Infinity, -Infinity]);
  for (const rb of L.readbacks) { span[rb.terminal][0] = Math.min(span[rb.terminal][0], rb.node); span[rb.terminal][1] = Math.max(span[rb.terminal][1], rb.node); }
  for (const st of L.stores) if (st.terminal >= 0) { span[st.terminal][0] = Math.min(span[st.terminal][0], st.box); span[st.terminal][1] = Math.max(span[st.terminal][1], st.box); }
  const left = span[0][1] < span[1][0] ? 0 : span[1][1] < span[0][0] ? 1 : -1;
  if (left < 0) return [];
  const lo = span[left][1], hi = span[1 - left][0], grounding = L.terminalSlot.every((s) => s >= 0) ? model.terminals.findIndex(({ drive }) => drive === 'R') : -1;
  const out = [];
  // (each terminal's ends, weights and cut candidates are the layout's: kept on it, with what a cut
  // reads, below, for every call that reads a cut there, whichever rows its laws take)
  let kept = layoutCuts.get(L);
  if (!kept) layoutCuts.set(L, (kept = new Map()));
  model.terminals.forEach((_, t) => {
    const ts = L.terminalSlot[t];
    if (ts < 0 || replaced.has(ts) || hi - lo < 2) return;
    if (!kept.has(t)) kept.set(t, layoutCut(t, ts));
    const { ends, weight, all, byCut, atCut, past } = kept.get(t);
    // A conservation law has removed its original balance. Adding that balance
    // to the terminal row can cancel the only independent current equation.
    // If no conserved combination involves this terminal, the missing balances
    // already follow from the other balances alone and cannot cancel its row.
    const involved = replaced.size && model.drive().conserved.some((law) => law.some(([s]) => s === model.facts.ns + t));
    const removed = involved ? [...replaced] : [];
    const cuts = all.filter((cut) => !removed.some((r) => weight(r, nodeOf(r), cut) !== 0));
    if (cuts.length) out.push({ t, ts, cuts, ends, weight, nodeOf, byCut, atCut, past });
  });
  return out;
  function layoutCut(t, ts) {
    // each channel's ends as (row, ν, node), the side test per cut g: t's side is node ≤ g (t at the
    // left end) or node > g (the right)
    const ends = L.channels.map((c) => c.ends.map((e) => ({ row: e.row, nu: e.nu, node: e.row === ts ? -1 : nodeOf(e.row) })));
    const onSide = (node, g) => (t === left ? node <= g : node > g);
    const folded = new Map(L.terminalFold?.[t] ?? []);
    let top = 0;
    for (let r = 0; r < n; r++) top = Math.max(top, L.node[r]);
    for (const rb of L.readbacks) top = Math.max(top, rb.node);
    // (past the far end, where the row of the terminal that ties the level takes the other's: the cut's g, or none)
    const other = 1 - t, past = t === grounding ? (t === left ? top : -1) : null, far = new Map(L.terminalFold?.[other] ?? []);
    // each row's weight in the summed row: in its residual (what the row reads, rate by rate and
    // store by store), and in its stencils' transform (what layout hasn't already copied onto it)
    const weight = (row, node, g, residual = true) => {
      if (row === ts) return 1;
      if (g === past) {
        if (row === L.terminalSlot[other]) return 1;
        if (row >= n && residual && L.readbacks[row - n].terminal === other && L.readbacks[row - n].kind === 'supply') return L.readbacks[row - n].gauge;
        if (far.has(row)) return residual ? far.get(row) : 0;
      }
      if (row >= n) { const rb = L.readbacks[row - n]; return residual && rb.terminal === t && rb.kind === 'supply' ? rb.gauge : 0; }
      if (folded.has(row)) return residual ? folded.get(row) : 0;
      return L.rowKind[row] === 'balance' && onSide(node, g) ? L.gauge[row] : 0;
    };
    // (byCut: each candidate's crossing channels, made at a first choice, crossingsOf; atCut: what a
    // chosen cut reads, chooseCuts)
    // (and the two ends, every balance row added or none: past the far terminal, the whole device, whose
    // crossing channels are only the far contact's; before the terminal's own box, its row as it is.
    // Where nothing passes the far end at a steady state (a blocking plate, a species blocked inside),
    // the whole device's row reads the series resistance alone, (V_s − V)/R, and the blocks then solve
    // the device at the terminal's V; read between nodes, it would be the cut's ion fluxes cancelling,
    // ~1e4 mol/(m²·s) per RT rounding to ~1e-12 against 1/R's 2.7e-13 at 1e6 Ω·m², and Newton would
    // stall on a 0.5 RT correction that is that rounding)
    const all = [-1, ...Array.from({ length: hi - lo - 1 }, (_, k) => lo + 1 + k), top];
    return { ends, weight, all, byCut: { all, lists: null }, atCut: new Map(), past };
  }
}
const layoutCuts = new WeakMap();

// A particle's cuts, per terminal that has any: { t, ts, short (the row as it is), reads: [{ at, rows (those it sums), channels, net }, …] }, channels each with the
// weight its rate has in the sum, net each channel input's by its slope's index. at: −1, the fold made whole; or past the last node, its reactions' other
// species' balances in it too, every reaction gone: what is left is the terminal's supply.
const kept = new WeakMap();
function hostCuts(L, stretches) {
  if (kept.has(L)) return kept.get(L);
  const out = [];
  L.terminalEnd.forEach((end, t) => {
    const ts = L.terminalSlot[t];
    if (!end || ts < 0) return;
    const supplies = L.readbacks.filter((rb) => rb.kind === 'supply' && rb.terminal === t).map((rb) => [rb.index, rb.gauge]), net = (c, weight) => c.ends.reduce((sum, { row, nu }) => sum - nu * (weight.get(row) ?? 0), 0);
    const read = (at, rows) => {
      const weight = new Map([[ts, 1], ...rows, ...supplies]), channels = L.channels.map((c) => [c, net(c, weight)]).filter(([, w]) => w !== 0);
      return { at, rows: [ts, ...rows.map(([r]) => r)], weight, channels, net: new Map(channels.flatMap(([c, w]) => c.inputs.map((_, k) => [c.offset + k, w]))) };
    };
    const whole = read(-1, [...L.terminalFold[t], end]), beside = new Map();
    for (const [c, w] of whole.channels) {
      const others = c.ends.filter(({ row }) => row < L.n && !whole.weight.has(row) && L.rowKind[row] === 'balance');
      if (others.length === 1) for (const r of stretches.lists[stretches.id[others[0].row]]) if (r < L.n) beside.set(r, w / others[0].nu);
    }
    out.push({ t, ts, short: read(-1, L.terminalFold[t]).channels, reads: [whole, ...(beside.size ? [read(L.node.reduce((last, g) => Math.max(last, g), 0), [...L.terminalFold[t], end, ...beside])] : [])] });
  });
  kept.set(L, out);
  return out;
}

// The conductance of each channel to the levels and φ̂ it reads (its rate's rounding scale per RT):
// Σ |slope·w| over its inputs' terms on a level, φ̂ or V slot, in the inputs' order. The terms are the
// layout's, flattened once (each channel's from start[c] to start[c + 1]: its slope's index and w), so a
// choice reads the slopes alone; the same products summed in the same order.
const conductanceTerms = new WeakMap();
export function conductances(L, ws) {
  let T = conductanceTerms.get(L);
  if (!T) {
    const start = new Int32Array(L.channels.length + 1), slope = [], weight = [];
    L.channels.forEach((c, k) => {
      if (!(c.slot >= 0 || !c.law)) c.inputs.forEach((x, j) => {
        for (let q = 0; q < x.form.slots.length; q++) {
          const kind = L.kind[x.form.slots[q]];
          if (kind === 'level' || kind === 'phi' || kind === 'V') { slope.push(c.offset + j); weight.push(x.form.weights[q]); }
        }
      });
      start[k + 1] = slope.length;
    });
    T = { start, slope: Int32Array.from(slope), weight: Float64Array.from(weight) };
    conductanceTerms.set(L, T);
  }
  const { start, slope, weight } = T, slopes = ws.slopes, g = new Float64Array(L.channels.length);
  for (let k = 0; k < g.length; k++) {
    let s = 0;
    for (let q = start[k]; q < start[k + 1]; q++) s += Math.abs(slopes[slope[q]] * weight[q]);
    g[k] = s;
  }
  return g;
}

// Each candidate cut's crossing channels, those with a net weight there: per cut (cuts' order, ascending) the
// channel indices, ascending, and their weights. A channel's net weight changes with the cut only where
// the cut passes one of its ends' nodes (a balance row's side test, node ≤ g or node > g, flips between
// g = node − 1 and g = node; every other row's weight is the cut's alone), so it is evaluated once per
// stretch of cuts between its ends' nodes, by the same sum: each cut's list is the one a sweep of every
// channel at that cut would make, entry for entry, in O(channels + crossings) where a sweep would
// take O(cuts × channels), most of a one-step advance call. It depends
// on the layout alone, so it is made over every candidate the terminal has and kept per layout
// (terminalCuts' layoutCut): each steady run and each step equation reads a cut there.
function crossingsOf(L, info, cuts) {
  const n = L.n, nc = cuts.length;
  const js = cuts.map(() => []), ws = cuts.map(() => []);
  const firstAtLeast = (g) => { let lo = 0, hi = nc; while (lo < hi) { const m = (lo + hi) >> 1; if (cuts[m] < g) lo = m + 1; else hi = m; } return lo; };
  const net = (ends, cut) => { let w = 0; for (const e of ends) w -= e.nu * info.weight(e.row, e.node, cut); return w; };
  for (let j = 0; j < L.channels.length; j++) {
    const ends = info.ends[j], breaks = [];
    for (const e of ends) if (e.row !== info.ts && e.row < n) breaks.push(e.node);
    breaks.sort((p, q) => p - q);
    // the stretches of cuts g in [breaks[s − 1], breaks[s] − 1], open at each end
    for (let s = 0, from = 0; s <= breaks.length; s++) {
      const to = s < breaks.length ? firstAtLeast(breaks[s]) : nc;
      if (from < to) {
        const w = net(ends, cuts[from]);
        if (w !== 0) for (let i = from; i < to; i++) { js[i].push(j); ws[i].push(w); }
      }
      from = to;
    }
  }
  // (past the far end, with that end's own row, which every other cut leaves out)
  const i = info.past === null ? -1 : cuts.indexOf(info.past);
  if (i >= 0) { js[i] = []; ws[i] = []; info.ends.forEach((ends, j) => { const w = net(ends, cuts[i]); if (w !== 0) { js[i].push(j); ws[i].push(w); } }); }
  return cuts.map((_, i) => ({ js: Int32Array.from(js[i]), ws: Float64Array.from(ws[i]) }));
}

export function chooseCuts(model, terminals, ws, rowBase) {
  const L = model.layout, n = L.n;
  if (!terminals.length) return [];
  const g = conductances(L, ws);
  if (terminals[0].reads) {
    const scale = (channels) => channels.reduce((sum, [c, w]) => sum + Math.abs(w) * g[c.index], 0), out = [];
    for (const { t, ts, short, reads } of terminals) {
      let best = null, least = scale(short);
      for (const read of reads) if (scale(read.channels) < least) { best = read; least = scale(read.channels); }
      if (best) out.push({ t, ts, terminal: model.terminals[t].name, at: best.at, row: rowBase + out.length, channels: best.channels, net: best.net, whole: false });
    }
    return out;
  }
  return terminals.map((info, k) => {
    // (each candidate's list, made over every candidate the terminal has, once per layout, and read at
    // this call's)
    const kept = info.byCut;
    if (!kept.lists) kept.lists = new Map(crossingsOf(L, info, kept.all).map((list, i) => [kept.all[i], list]));
    const crossing = (info.crossing ??= info.cuts.map((cut) => kept.lists.get(cut)));
    let best = -1, bestAt = -1, bestScale = Infinity;
    for (let i = 0; i < info.cuts.length; i++) {
      const { js, ws: w } = crossing[i];
      let scale = 0;
      for (let q = 0; q < js.length; q++) scale += Math.abs(w[q]) * g[js[q]];
      // (past the far end there is the resistance alone, which every cut reads: none is less)
      if (scale < bestScale || info.cuts[i] === info.past) { bestScale = info.cuts[i] === info.past ? 0 : scale; best = info.cuts[i]; bestAt = i; }
    }
    // (what a cut reads, its rows' weights and its channels, is the layout's at that cut: kept per cut)
    const atCut = info.atCut;
    let read = atCut.get(best);
    if (!read) {
      const nodeOfRow = (r) => (r === info.ts ? -1 : info.nodeOf(r));
      const weights = new Map();
      for (let r = 0; r < n; r++) { const w = info.weight(r, nodeOfRow(r), best, false); if (w !== 0) weights.set(r, w); }
      const channels = [];
      if (bestAt >= 0) { const { js, ws: w } = crossing[bestAt]; for (let q = 0; q < js.length; q++) channels.push([L.channels[js[q]], w[q]]); }
      else L.channels.forEach((c, j) => { // (no cut scored, every scale NaN: the sweep's own reading at cut −1)
        let w = 0; for (const e of info.ends[j]) w -= e.nu * info.weight(e.row, e.node, best);
        if (w !== 0) channels.push([c, w]);
      });
      read = { weights, channels, residualWeight: (r) => info.weight(r, nodeOfRow(r), best, true), whole: best === info.past };
      atCut.set(best, read);
    }
    const { weights, channels, residualWeight, whole } = read;
    return { t: info.t, ts: info.ts, terminal: model.terminals[info.t].name, at: best, row: rowBase + k, weights, channels, residualWeight, whole };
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

// Every J stencil's scatter on the transformed rows. A particle's cut takes each channel input's net weight once, with the first stencil that reads it, not
// from the copies layout made for the fold and the supplies: the metal's links are then absent, where a link's two copies
// on either side of the reaction's small term in one entry would round it away.
export function cutStencils(L, cuts, J = L.stencils.J, srcJ = L.stencils.srcJ) {
  if (!cuts[0]?.net) { const transform = cutTransform(cuts); return J.map(({ scatter }) => transform(scatter)); }
  const seen = new Set(), pinned = new Set(cuts.map(({ ts }) => ts));
  return J.map(({ scatter }, j) => {
    const rows = [], weights = [], src = srcJ[j];
    scatter.slots.forEach((r, k) => { if (!pinned.has(r)) { rows.push(r); weights.push(scatter.weights[k]); } });
    if (src >= 0 && !seen.has(src)) { seen.add(src); for (const { row, net } of cuts) if (net.has(src)) { rows.push(row); weights.push(net.get(src)); } }
    return form(rows, weights);
  });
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
