// Shared linear-analysis row transformations and factor policy. islandsOf finds weakly
// connected sets of balances, excluding any row already taken by a conservation law.
// islandBorder transforms every stencil's scatter by the same elementary row operations,
// saving the sum of the island's physical rows in the border and pinning the vacated slot
// to its border coordinate. Transform both J and M, and any inhomogeneous forcing. Left
// vectors of the transformed pencil are in the new row basis. The island does not change
// finite eigenvalues, and internal exchange cancels before a coefficient is multiplied.
// factorPencil retries the same pencil with other exchange budgets if a probe or
// factor fails. Different promotions can leave an ideal face's zero diagonal exposed, or, with
// no face at all, a fold's corrector pencil singular (with the faces' ties shared, 437 of
// test's pencils are factored at a later budget, 425 of them branch's on faceless devices).
import { evaluate, workspace } from './assemble.js';
import { floors } from './row-floor.js';
import { form } from './forms.js';
import { ladders, countFactor } from './ladders.js';

// Islands: sets of balance rows coupled strongly among themselves and only weakly to the rest (a
// transistor's open base, an inversion layer fed by minority carriers through the bulk, a well
// behind barriers, two species a fast reaction joins beside a slow one). Rows joined by any species
// channel form groups; within a group, the channels weaker than ratio·(its strongest) are cut, and
// the strong channels left join its rows into pieces. A piece of two rows or more that isn't its
// whole group, that holds no law's row (the law's amount fixes that mode) and that no exchange
// holds as strongly as ratio·(its weakest internal channel) is an island. Its pin is its row of
// strongest channels. A channel's strength is its conductance |∂rate/∂affinity| (an ideal link's
// is infinite, and a piece joined by ideal links alone is no island: nothing large cancels in it).
// fed: a whole group of an uncharged species too, where a supply feeds it (as weakly as the rest of the rule asks): a
// battery's lithium at a held voltage, its one way in a reaction 1e-15 of its own hops. (Unfed, a whole group is closed,
// and a law has it. A charged species' is held by its neighbours' charge besides, and where its supply is as small it has
// mostly run out: no row makes that a state.)
// (its four row arrays are the layout's scratch, made once: islandsOf runs at each evaluation of
// branch's corrector and each island-mode Newton iteration)
const islandScratch = new WeakMap();
export function islandsOf(L, ws, lawRows, ratio, { fed = false } = {}) {
  const n = L.n;
  let scratch = islandScratch.get(L);
  if (!scratch) islandScratch.set(L, (scratch = { group: new Int32Array(n), piece: new Int32Array(n), gmax: new Float64Array(n), around: new Float64Array(n) }));
  // (each in the rows' own units: its slopes times its scale, a cross-section; per area they would judge
  // weak and strong by the wrong numbers across a profile spanning decades of A: conditioning only,
  // the row operations being exact either way)
  function conductance(c) {
    if (c.slot >= 0) return Infinity;
    if (c.affinity) return Math.abs(ws.slopes[c.offset + c.affinity.input]) * c.scale;
    // A powered record need not declare an affinity. Its level derivatives
    // still connect groups; without this a weak reaction looks like no path.
    let strength = 0;
    for (let k = 0; k < c.inputs.length; k++) strength = Math.max(strength, Math.abs(ws.slopes[c.offset + k]));
    return strength * c.scale;
  }
  const find = (parent, a) => { while (parent[a] !== a) a = parent[a] = parent[parent[a]]; return a; };
  const internal = L.channels.filter((c) => c.carries === 'species' && c.rows.length >= 2 && c.readback.length === 0 && conductance(c) > 0).map((c) => ({ c, g: conductance(c) }));
  const { group, piece, gmax, around } = scratch;
  for (let k = 0; k < n; k++) { group[k] = k; piece[k] = k; }
  gmax.fill(0); around.fill(0);
  for (const { c } of internal) for (let j = 1; j < c.rows.length; j++) group[find(group, c.rows[j])] = find(group, c.rows[0]);
  for (const { c, g } of internal) { const r = find(group, c.rows[0]); if (g < Infinity && g > gmax[r]) gmax[r] = g; }
  const strong = internal.filter(({ c, g }) => g >= ratio * gmax[find(group, c.rows[0])]);
  for (const { c } of strong) for (let j = 1; j < c.rows.length; j++) piece[find(piece, c.rows[j])] = find(piece, c.rows[0]);
  const members = new Map(), weakest = new Map();
  for (let r = 0; r < n; r++) {
    if (L.rowKind[r] !== 'balance') continue;
    const p = find(piece, r);
    if (!members.has(p)) members.set(p, []);
    members.get(p).push(r);
  }
  for (const { c, g } of strong) {
    const p = find(piece, c.rows[0]);
    if (g < Infinity) weakest.set(p, Math.min(weakest.get(p) ?? Infinity, g));
    for (const r of c.rows) around[r] += g < Infinity ? g : 0;
  }
  const groupSize = new Map();
  for (let r = 0; r < n; r++) if (L.rowKind[r] === 'balance') { const gr = find(group, r); groupSize.set(gr, (groupSize.get(gr) ?? 0) + 1); }
  const out = [];
  for (const [p, rows] of members) {
    if (rows.length < 2 || rows.some((r) => lawRows.has(r))) continue;
    if (rows.length === groupSize.get(find(group, rows[0])) && !(fed && rows.every((r) => L.gauge[r] === 0) && L.channels.some((c) => c.carries === 'species' && c.readback.length && c.rows.some((r) => find(piece, r) === p) && conductance(c) > 0))) continue;
    // (a piece joined only by ideal links, a face's two edge rows in a weak region, holds no large
    // conductance to cancel: not an island)
    if (!weakest.has(p)) continue;
    const set = new Set(rows), wk = weakest.get(p);
    if (L.channels.some((c) => c.readback.length && c.rows.some((r) => set.has(r)) && conductance(c) >= ratio * wk)) continue;
    let pin = rows[0];
    for (const r of rows) if (around[r] > around[pin]) pin = r;
    out.push({ rows, pin });
  }
  return out;
}

// (An island may weigh its rows, weights beside rows, integers that cancel its fast reactions' stoichiometry: 1 where
// there are none. And islands may share rows, where each one's pin is in no island before it: withCutIslands.)
export function islandBorder(n, borderStart, islands) {
  const pinned = new Map(islands.map((isl, i) => [isl.pin, i]));
  const member = new Map();
  islands.forEach((isl, i) => isl.rows.forEach((r, k) => { if (!member.has(r)) member.set(r, []); member.get(r).push([i, isl.weights ? isl.weights[k] : 1]); }));
  // a stencil's scatter on the transformed rows: an island's pinned row gives its equation to the
  // island's border row, which sums every row of the island (internal transfers cancel exactly:
  // their weights are ±1 on two of its rows)
  const sums = new Float64Array(islands.length);
  const transform = (sc) => {
    if (!islands.length) return sc;
    sums.fill(0);
    let touched = false;
    const rows = [], weights = [];
    for (let k = 0; k < sc.slots.length; k++) {
      const r = sc.slots[k], of = member.get(r);
      if (of !== undefined) { for (const [i, w] of of) sums[i] += w * sc.weights[k]; touched = true; }
      if (!pinned.has(r)) { rows.push(r); weights.push(sc.weights[k]); }
    }
    if (!touched) return sc;
    for (let i = 0; i < islands.length; i++) if (sums[i] !== 0) { rows.push(n + borderStart + i); weights.push(sums[i]); }
    return form(rows, weights);
  };
  const pins = islands.map(({ pin }, i) => ({
    scatter: form([pin], [1]), form: form([pin, n + borderStart + i], [1, -1]),
  }));
  return { transform, pins };
}

// The islands a steady solve's witnesses found (slow-cut.js: { rows, weights }), each given a pin, with those of found
// (islandsOf's) that still fit beside them. The sums stay independent of the rows kept where each island's pin is in none
// of the islands before it: taken smallest first, a film's species apart before the film's together, so that a larger
// one's pin is a row only it has. strength: each row's, for the strongest pin. → the islands, or null where one of the
// witnesses' has no row of its own
export function withCutIslands(cuts, found, strength) {
  const pinned = (islands) => {
    const taken = new Set(), out = [];
    for (const isl of [...islands].sort((a, b) => a.rows.length - b.rows.length)) {
      let pin = -1;
      for (const r of isl.rows) if (!taken.has(r) && (pin < 0 || strength[r] > strength[pin])) pin = r;
      if (pin < 0) return null;
      for (const r of isl.rows) taken.add(r);
      out.push({ ...isl, pin });
    }
    return out;
  };
  let all = cuts, out = pinned(all);
  if (!out) return null;
  for (const isl of found) {
    const more = pinned([...all, isl]);
    if (more) { all = [...all, isl]; out = more; }
  }
  return out;
}

export function factorPencil(bind, { probe, maxExchanges }) {
  let first;
  for (const budget of new Set([maxExchanges, 1, 8, 16])) {
    try {
      if (budget !== maxExchanges) ladders.pencilRetry++;
      const op = bind().factor({ probe, maxExchanges: budget });
      countFactor(op);
      return op;
    } catch (error) {
      first ??= error;
    }
  }
  throw first;
}

// Recheck the steady rows at the stored, frozen drive sample before using their slopes.
export function steadyLinearization(model, state, opts) {
  const L = model.layout, D = model.facts, { n } = L, nt = model.terminals.length;
  const refuse = (reason) => ({ reason });
  if (!state || state.modelKey !== model.key) return refuse('the state is not this model\'s');
  if (state.status !== 'steady') return refuse(`the state must be a steady state Newton certified (status 'steady'; this one is ${JSON.stringify(state.status)})`);
  if (!(state.u instanceof Float64Array && state.uLo instanceof Float64Array && state.u.length === n && state.uLo.length === n)) return refuse('the state\'s unknowns don\'t match the model');
  if (!(state.driveSample instanceof Float64Array) || state.driveSample.length !== L.drives || !state.driveSample.every(Number.isFinite)) return refuse('the state has no drive sample');
  const ws = evaluate(model, state.u, state.uLo, Float64Array.from(state.driveSample), workspace(model));
  for (const a of [ws.F, ws.amount, ws.rate, ws.slopes]) if (!a.every(Number.isFinite)) return refuse('the state overflows a rate or an amount');
  const drive = model.drive();
  const conservedStretch = new Uint8Array(D.ns);
  for (const w of drive.conserved) for (const [s, x] of w) if (s < D.ns && x !== 0) conservedStretch[s] = 1;
  {
    const limit = floors(L, ws, { rtol: opts.stateRtol, atolRT: opts.stateAtolRT }, new Float64Array(n));
    const stretchLimit = new Float64Array(D.ns);
    for (let r = 0; r < n; r++) if (L.rowKind[r] === 'balance') stretchLimit[D.stretches.id[r]] += limit[r];
    for (let r = 0; r < n; r++) {
      const s = L.rowKind[r] === 'balance' ? D.stretches.id[r] : -1;
      const allowed = s >= 0 && conservedStretch[s] ? stretchLimit[s] : limit[r];
      if (!(Math.abs(ws.F[r]) <= allowed)) {
        return refuse(`the state is not steady at ${L.keys[r]} (residual ${ws.F[r].toExponential(3)}, Newton's floor ${allowed.toExponential(3)}): solve it first`);
      }
    }
  }

  return { ws, drive };
}
