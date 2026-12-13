// The slow part a converged state hides: a set of species balances, each inside its own row's tolerance, whose sum
// the channels left crossing it can't explain.
//
// At a steady state N·R = 0, N the solved boxes' integer stoichiometry (a column a species channel) and R the rates. The
// state knows each rate to a width d (steady.js slowPart: its rounding, what the last correction and a level change of
// stepTol would move it by). So the state stands only if some δR with |δR_j| ≤ d_j makes N·(R + δR) = 0, and by
// separation there is none exactly where some integer weighting w of the boxes has
//     |Σ a_j R_j| > Σ |a_j| d_j,   a = wᵀN.
// Such a w is a witness: a film behind a barrier, the species a fast reaction joins there taken together, whose slow
// feeds don't add to what leaks out. In a (exact, integer) every fast channel inside the film has cancelled before any
// rate is summed, so neither its size nor its width covers the gap. It is a statement about the rates alone: passing it
// says neither that the state is the only one nor that a transient gets there.
//
// slowCut(L, u, ws, { relative, level, velocity, more, sharp, spare }) → { status, … }, at the evaluated state ws. A rate's
// width is relative·|R|, + level·(its conductance to the levels and φ̂ it reads), + what each velocity it reads is known
// to (velocity: slot → its resolution), + more()'s entry; a multiplier's is infinite, as it takes whatever its rows
// leave it. more() → an array over incidence(L).channels, called only where the widths without it don't already do:
// they are the narrower, so what they pass stands. spare: the rows whose balance the others' imply (a conservation
// law's, its combination over the boxes alone), which are left out. status:
//   'covered'    such a δR was found, so no weighting whatever fails. blurred, beside it: a witness against far narrower
//                widths, sharp's ({ relative, level, velocity }), its levels off RT or more from where its balance
//                closes, off past sharp.off: too little for the caller's widths, and too much for a promise;
//   'fail'       the witness: rows and weights (coprime integers, the first positive), cut [[j, a_j]], gap = Σ a_j R_j
//                and allowed = Σ |a_j| d_j;
//   'undecided'  neither (why): the correction tried doesn't fit, which proves nothing, the elimination filled in past
//                FILL, or the gap is at the bottom of the doubles, where a rate has no digits left to judge.
//
// Two routes to a δR. The first carries each row's residual to ground (a held level, by a channel with one solved end;
// or a spare row) along the widest paths: a maximum spanning forest by width, taken leaf by leaf, linear in the
// channels and in the layout's own scratch, and enough for a device with nothing slow in it. Where a path is too narrow,
// the elimination: the channels widest first, each used once as a pivot to clear its column from the other rows in
// integers, so that each pivot row is a combination of balances the wider channels can't touch, tested as it stands; and
// where every one passes, their corrections solved backwards.

const BOTTOM = 1e-290; // (a witness's gap under it is undecided: a rate there may be a product that lost digits to underflow)
const FILL = 1e6, PASSED = 32;

// The layout's incidence, made once: the species channels with a solved end, their columns (start, row, nu), and the
// forest's scratch.
const kept = new WeakMap();
export function incidence(L) {
  let s = kept.get(L);
  if (s) return s;
  // (plain loops: a page that compiles a device for each solve builds this each time)
  const channels = [], n = L.n, kind = L.kind;
  let entries = 0, count = 0, integer = true;
  for (const c of L.channels) {
    if (c.carries !== 'species' || !c.rows.length) continue;
    channels.push(c);
    entries += c.rows.length;
    if (!(c.slot >= 0) && c.law) for (const x of c.inputs) count += x.form.slots.length;
  }
  // (terms: each channel's on a level or φ̂ slot, its conductance Σ |slope·weight|, then those on a velocity's)
  const m = channels.length, start = new Int32Array(m + 1), row = new Int32Array(entries), nu = new Float64Array(entries);
  const terms = new Int32Array(2 * m + 1), slope = new Int32Array(count), weight = new Float64Array(count), on = new Int32Array(count);
  const index = new Int32Array(m), scale = new Float64Array(m), slot = new Int32Array(m), free = new Uint8Array(m);
  let e = 0, q = 0;
  for (let j = 0; j < m; j++) {
    const c = channels[j], { rows, stoich, inputs } = c;
    for (let k = 0; k < rows.length; k++, e++) { row[e] = rows[k]; nu[e] = stoich[k]; if (!Number.isSafeInteger(stoich[k])) integer = false; }
    start[j + 1] = e;
    index[j] = c.index; scale[j] = c.scale; slot[j] = c.slot >= 0 ? c.slot : -1; free[j] = c.slot >= 0 || !c.law ? 1 : 0;
    for (let part = 1; part <= 2; part++) {
      if (!free[j]) for (let k = 0; k < inputs.length; k++) {
        const { slots, weights } = inputs[k].form;
        for (let i = 0; i < slots.length; i++) {
          const of = kind[slots[i]];
          if (part === 1 ? of === 'level' || of === 'phi' : of === 'velocity') { slope[q] = c.offset + k; weight[q] = weights[i]; on[q++] = slots[i]; }
        }
      }
      terms[2 * j + part] = q;
    }
  }
  s = {
    channels, start, row, nu, integer, n, terms, slope, weight, on, index, scale, slot, free,
    rate: new Float64Array(m), width: new Float64Array(m), conductance: new Float64Array(m), resolved: new Float64Array(m),
    parent: new Int32Array(n + 1), order: new Int32Array(m), bucket: new Int32Array(2049), sum: new Float64Array(n + 1), low: new Float64Array(n + 1),
    degree: new Int32Array(n + 1), edges: new Int32Array(n + 1), queue: new Int32Array(n + 1), grounded: new Uint8Array(n + 1),
  };
  kept.set(L, s);
  return s;
}
const find = (parent, a) => { while (parent[a] !== a) a = parent[a] = parent[parent[a]]; return a; };

export function slowCut(L, u, ws, { relative, level, velocity, more, sharp, spare = [] }) {
  const s = incidence(L), { channels: { length: m }, rate, width, conductance, resolved, terms, slope, weight, on, index, scale, slot, free } = s, slopes = ws.slopes;
  if (!s.integer) return { status: 'undecided', why: 'a reaction\'s stoichiometry isn\'t in integers' };
  let finite = true;
  for (let j = 0; j < m; j++) {
    const r = (slot[j] >= 0 ? u[slot[j]] : ws.rate[index[j]]) * scale[j];
    let g = free[j] ? Infinity : 0, v = 0;
    for (let q = terms[2 * j]; q < terms[2 * j + 1]; q++) g += Math.abs(slopes[slope[q]] * weight[q]);
    if (velocity.size) for (let q = terms[2 * j + 1]; q < terms[2 * j + 2]; q++) v += Math.abs(slopes[slope[q]] * weight[q]) * (velocity.get(on[q]) ?? 0);
    rate[j] = r; conductance[j] = g * scale[j]; resolved[j] = v * scale[j];
    if (!(Math.abs(r) < Infinity && conductance[j] + resolved[j] >= 0)) finite = false;
  }
  const within = (w) => { for (let j = 0; j < m; j++) width[j] = w.relative * Math.abs(rate[j]) + w.level * conductance[j] + w.velocity * resolved[j]; };
  if (!finite) return { status: 'undecided', why: 'a rate overflows' };
  within(sharp);
  if (alongForest(s, spare)) return { status: 'covered', by: 'forest' };
  within({ relative, level, velocity: 1 });
  let found = alongForest(s, spare) ? { status: 'covered', by: 'forest' } : null;
  if (!found) {
    const extra = more();
    for (let j = 0; j < m; j++) width[j] += extra[j];
    found = alongForest(s, spare) ? { status: 'covered', by: 'forest' } : eliminate(s, spare);
  }
  if (found.status !== 'covered') return found;
  within(sharp);
  const far = eliminate(s, spare, (w) => { w.off = offBy(s, slopes, w); return w.off <= sharp.off; });
  return far.status === 'fail' ? { ...found, blurred: far } : found;
}

// How far a witness's levels are from where its balance closes, at least: its gap over what moving them all as one (each by
// its weight: what its fast reactions leave free) does to it, to first order. (At least: a part that reaches through a
// barrier moves less than as one, and a film's own distance can be tens of times this.) Infinity where nothing in the cut reads them.
function offBy({ terms, slope, weight, on, scale }, slopes, { rows, weights, cut, gap }) {
  const of = new Map(rows.map((r, k) => [r, weights[k]]));
  let pull = 0;
  for (const [j, a] of cut) for (let q = terms[2 * j]; q < terms[2 * j + 1]; q++) if (of.has(on[q])) pull += a * scale[j] * slopes[slope[q]] * weight[q] * of.get(on[q]);
  return Math.abs(gap / pull);
}

// Each row's summed conductance, its ideal links' aside, at the last state judged: an island's pin is its strongest row.
export function rowStrength(L) {
  const { channels: { length: m }, start, row, nu, n, conductance } = incidence(L), out = new Float64Array(n);
  for (let j = 0; j < m; j++) if (conductance[j] < Infinity) for (let k = start[j]; k < start[j + 1]; k++) out[row[k]] += Math.abs(nu[k]) * conductance[j];
  return out;
}

// A witness as an island: its rows' weighted sum, with every channel inside it cancelled, can stand for one of its rows
// (linear-analysis.js islandBorder). null where it can't: a row a law has taken (laws: their rows), or a channel whose
// scaled stoichiometry rounds so that its weighted sum, 0 in integers, isn't 0.
export function asIsland(L, { rows, weights, cut }, laws) {
  if (rows.some((r) => laws.has(r))) return null;
  const of = new Map(rows.map((r, k) => [r, weights[k]])), crossing = new Set(cut.map(([j]) => j)), { channels } = incidence(L);
  for (let j = 0; j < channels.length; j++) {
    if (crossing.has(j)) continue;
    let sum = 0;
    channels[j].rows.forEach((r, k) => { sum += (of.get(r) ?? 0) * channels[j].nu[k]; });
    if (sum !== 0) return null;
  }
  return { rows, weights: weights.every((w) => w === 1) ? undefined : weights };
}

// Whether the residuals can be carried to ground along the widest paths, within every width on the way.
const bits = new Float64Array(1), high = new Uint32Array(bits.buffer), HIGH = new Uint8Array(new Uint16Array([1]).buffer)[0] ? 1 : 0;
function alongForest({ channels: { length: m }, start, row, nu, n, parent, order, bucket, sum, low, degree, edges, queue, grounded, rate, width }, spare) {
  // the residual of each row, in two words
  sum.fill(0); low.fill(0);
  const add = (r, x) => { const t = sum[r] + x, v = t - sum[r]; low[r] += (sum[r] - (t - v)) + (x - v); sum[r] = t; };
  for (let j = 0; j < m; j++) for (let k = start[j]; k < start[j + 1]; k++) add(row[k], nu[k] * rate[j]);
  // the channels by their widths' powers of two, widest first (a counting sort)
  bucket.fill(0);
  const exponent = (w) => { bits[0] = w; return 2047 - ((high[HIGH] >>> 20) & 2047); };
  for (let j = 0; j < m; j++) bucket[exponent(width[j]) + 1]++;
  for (let b = 0; b < 2048; b++) bucket[b + 1] += bucket[b];
  for (let j = 0; j < m; j++) order[bucket[exponent(width[j])]++] = j;
  // the forest of the channels with one or two ends (ground is node n, and each spare row with it): each node's degree,
  // and its edges' indices combined by xor, so that a leaf reads its one edge
  for (let r = 0; r <= n; r++) { parent[r] = r; degree[r] = 0; edges[r] = 0; grounded[r] = 0; }
  for (const r of spare) parent[r] = n;
  const touch = (r, j) => { degree[r]++; edges[r] ^= j; };
  let many = 0;
  for (let q = 0; q < m; q++) {
    const j = order[q], ends = start[j + 1] - start[j], a = row[start[j]], b = ends === 2 ? row[start[j] + 1] : n;
    if (ends > 2) { order[many++] = j; continue; } // (kept, widest first, in the places already read)
    const p = find(parent, a), t = find(parent, b);
    if (p === t) continue;
    parent[p] = t;
    touch(a, j); touch(b, j);
  }
  // then each tree left ungrounded, by the widest channel of three ends or more whose others are all grounded: that tree
  // is taken first, and its channel passes what it carries on to them (so no channel waits on itself)
  if (many) {
    grounded[find(parent, n)] = 1;
    for (let more = true; more;) {
      more = false;
      for (let q = 0; q < many; q++) {
        const j = order[q];
        let own = -1;
        for (let k = start[j]; k < start[j + 1]; k++) if (!grounded[find(parent, row[k])]) own = own === -1 ? row[k] : -2;
        if (own < 0) continue;
        grounded[find(parent, own)] = 1;
        for (let k = start[j]; k < start[j + 1]; k++) touch(row[k], j);
        more = true;
      }
    }
  }
  // each leaf's residual taken by its edge, which passes it on
  let end = 0;
  for (const r of spare) degree[r] += 2; // (never a leaf: what reaches it stays)
  for (let r = 0; r < n; r++) if (degree[r] === 1) queue[end++] = r;
  for (let q = 0; q < end; q++) {
    const r = queue[q];
    if (degree[r] !== 1) continue; // (the last of an ungrounded tree: below)
    const j = edges[r];
    let at = start[j];
    while (row[at] !== r) at++;
    const d = -(sum[r] + low[r]) / nu[at];
    if (!(Math.abs(d) <= width[j])) return false;
    degree[r] = 0; sum[r] = low[r] = 0;
    for (let k = start[j]; k < start[j + 1]; k++) {
      const other = row[k];
      if (other === r) continue;
      add(other, nu[k] * d);
      edges[other] ^= j;
      if (--degree[other] === 1) queue[end++] = other;
    }
  }
  // (every row closed, but the spare ones)
  for (const r of spare) sum[r] = low[r] = 0;
  for (let r = 0; r < n; r++) if (sum[r] + low[r] !== 0) return false;
  return true;
}

const gcd = (a, b) => { a = Math.abs(a); b = Math.abs(b); while (b) { const t = a % b; a = b; b = t; } return a; };
class Grown extends Error {}
const exact = (x) => { if (!Number.isSafeInteger(x)) throw new Grown('its integer weights grow past the exact ones'); return x; };
// Σ a_j R_j over a row, compensated, and what its widths allow it (null: a free channel in it, which takes anything)
function test(entries, rate, width) {
  let sum = 0, low = 0, allowed = 0;
  for (const [j, a] of entries) {
    if (width[j] === Infinity) return null;
    const x = a * rate[j], t = sum + x;
    low += Math.abs(sum) >= Math.abs(x) ? (sum - t) + x : (x - t) + sum;
    sum = t;
    allowed += Math.abs(a) * width[j];
  }
  return { gap: sum + low, allowed };
}
// (passes(witness): one to pass by, the search going on: at most PASSED of them)
function eliminate({ channels: { length: m }, start, row, nu, rate, width }, spare, passes = null) {
  const without = new Set(spare), rows = new Map(), touching = Array.from({ length: m }, () => new Set());
  for (let j = 0; j < m; j++) for (let k = start[j]; k < start[j + 1]; k++) {
    if (without.has(row[k])) continue;
    if (!rows.has(row[k])) rows.set(row[k], new Map());
    rows.get(row[k]).set(j, nu[k]);
    touching[j].add(row[k]);
  }
  const order = Array.from({ length: m }, (_, j) => j).sort((a, b) => width[b] - width[a] || a - b), stack = [], steps = [];
  let work = 0, bottom = false, passed = 0;
  const spend = (w) => { work += w; if (work > FILL) throw new Grown('its channels are coupled too densely for the exact elimination'); };
  // (a witness's weights, the row operations undone: only for a row that fails)
  const weightsOf = (i) => {
    const w = new Map([[i, 1]]);
    for (let t = steps.length - 1; t >= 0; t--) {
      const [r, p, x, y] = steps[t], h = w.get(r);
      if (!h) continue;
      w.set(r, exact(x * h));
      w.set(p, exact((w.get(p) ?? 0) - exact(y * h)));
    }
    const held = [...w].filter(([, v]) => v).sort((a, b) => a[0] - b[0]);
    let g = 0;
    for (const [, v] of held) g = gcd(g, v);
    if (held[0][1] < 0) g = -g;
    return { rows: held.map(([r]) => r), weights: held.map(([, v]) => v / g), g };
  };
  try {
    for (const j of order) {
      if (!touching[j].size) continue;
      let i = -1;
      for (const r of touching[j]) if (i < 0 || rows.get(r).size < rows.get(i).size) i = r;
      const p = rows.get(i), tested = test(p, rate, width);
      if (tested && Math.abs(tested.gap) > tested.allowed) {
        if (Math.abs(tested.gap) > BOTTOM * p.size) {
          const { rows: held, weights, g } = weightsOf(i);
          const witness = { status: 'fail', rows: held, weights, cut: [...p].map(([k, a]) => [k, a / g]), gap: tested.gap / g, allowed: tested.allowed / Math.abs(g) };
          if (!passes?.(witness)) return witness;
          if (++passed > PASSED) return { status: 'undecided', why: 'too many combinations of its balances are near the widths' };
        } else bottom = true;
      }
      spend(p.size);
      stack.push([j, p, tested]);
      for (const k of p.keys()) touching[k].delete(i);
      rows.delete(i);
      const a = p.get(j);
      for (const r of [...touching[j]]) {
        const q = rows.get(r), b = q.get(j), g = Math.sign(a) * gcd(a, b), x = a / g, y = b / g;
        steps.push([r, i, x, y]);
        if (x !== 1) { spend(q.size); for (const [k, v] of q) q.set(k, exact(x * v)); }
        spend(p.size);
        for (const [k, v] of p) {
          const z = exact((q.get(k) ?? 0) - exact(y * v));
          if (z === 0) { q.delete(k); touching[k].delete(r); } else { q.set(k, z); touching[k].add(r); }
        }
        if (!q.size) rows.delete(r);
      }
    }
  } catch (error) {
    if (!(error instanceof Grown)) throw error;
    return { status: 'undecided', why: error.message };
  }
  if (bottom) return { status: 'undecided', why: 'its rates are at the bottom of what a double holds' };
  // the corrections, the last pivot's row first: where every one fits its width, together they are a δR. Each row's is
  // taken by its pivot alone, or spread by width over the channels no later row has (theirs to set: a later row doesn't
  // read them)
  const fits = (spread) => {
    const delta = new Float64Array(m).fill(NaN);
    for (let k = stack.length - 1; k >= 0; k--) {
      const [j, p, tested] = stack[k];
      if (!tested) continue;
      let sum = tested.gap, low = 0, room = 0;
      const ours = [];
      for (const [l, a] of p) {
        if (Number.isNaN(delta[l])) { if (spread || l === j) { ours.push(l); room += Math.abs(a) * width[l]; } else delta[l] = 0; continue; }
        const x = a * delta[l], t = sum + x;
        low += Math.abs(sum) >= Math.abs(x) ? (sum - t) + x : (x - t) + sum;
        sum = t;
      }
      const share = -(sum + low) / room;
      if (sum + low !== 0 && !(Math.abs(share) <= 1)) return false;
      for (const l of ours) delta[l] = sum + low === 0 ? 0 : Math.sign(p.get(l)) * share * width[l];
    }
    return true;
  };
  if (!fits(false) && !fits(true)) return { status: 'undecided', why: 'the balances pass one by one, and no correction tried closes them together' };
  return { status: 'covered', by: 'elimination' };
}
