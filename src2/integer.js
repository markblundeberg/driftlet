// Exact integer linear algebra for the conservation laws. Stoichiometric coefficients and charge
// numbers are integers, so the conserved combinations of an incidence B (rows: amounts, columns:
// processes) are found exactly, with no floating tolerance deciding a rank.
//
//   leftNullSpace(B)   an integer basis of { w : wᵀB = 0 }, fraction-free (BigInt inside);
//   moieties(B)        every minimal-support w ≥ 0 with wᵀB = 0 (the extreme rays of that cone,
//                      by double description), each scaled to coprime integers;
//   conservedBasis(B)  a basis of the left null space made of moieties where they span it,
//                      completed by signed null-space vectors where they don't; with its rank
//                      and every moiety (moieties(B), in its order).
//   rank(vectors)      the exact rank of a list of integer vectors.
//
// B is an array of rows of integers (Numbers, |entries| < 2^53), or its sparse form { rows, columns }:
// the row count and each column's entries as [row, value] pairs (an array or a Map), which facts.js
// passes (a trap's incidence at 1,302 nodes is 2,608 stretches by 2,606 processes: 6.8M entries
// dense, ~8,000 nonzero). Results are arrays of Numbers, each vector dense over the rows, or with
// { pairs: true } its nonzeros as [row, value] pairs in row order (facts.js's conserved combinations:
// dense, the trap's 1,302 per-node totals were 3.4M numbers, each read over every stretch).
// Cost: sparse throughout, each vector a sorted list of its nonzeros. The null space is Gauss–Jordan
// in the pivot-column order the dense form took, so its reduced rows, and the basis read from them,
// are the dense form's to the bit (a row space's reduced row echelon form is unique, each row here
// primitive with a positive pivot); each pivot is the candidate row with the fewest nonzeros, which
// changes only the work: by the first row in a trap's order, elimination filled every process with
// the first node's amounts and reduced them all again at each node (the dense form, its BigInt
// matrix and its garbage took 25 s of a 28 s solve at 1,302 nodes, against 0.64 s at 120: C1's
// builder). Double description reads each column's few rows alone and tests minimality only against
// rays that share a row with the new one. The rays themselves can still grow combinatorially; the
// slice's incidences, each column a node-local process, don't approach it.

const abs = (x) => (x < 0n ? -x : x);
function gcd(a, b) {
  a = abs(a); b = abs(b);
  while (b) [a, b] = [b, a % b];
  return a;
}

// A sparse integer vector: { i: [indices, ascending], v: [BigInt values, none 0n] }.
function primitive(x) {
  let g = 0n;
  for (const y of x.v) { g = gcd(g, y); if (g === 1n) return x; }
  if (g > 1n) for (let k = 0; k < x.v.length; k++) x.v[k] /= g;
  return x;
}
// a·x − b·y (a, b BigInt), its zeros dropped
function combine(a, x, b, y) {
  const i = [], v = [];
  let p = 0, q = 0;
  while (p < x.i.length || q < y.i.length) {
    const kx = p < x.i.length ? x.i[p] : Infinity, ky = q < y.i.length ? y.i[q] : Infinity;
    let s, k;
    if (kx < ky) { s = a * x.v[p++]; k = kx; } else if (ky < kx) { s = -b * y.v[q++]; k = ky; } else { s = a * x.v[p++] - b * y.v[q++]; k = kx; }
    if (s !== 0n) { i.push(k); v.push(s); }
  }
  return { i, v };
}
// the value at index k (binary search), 0n where absent
function at(x, k) {
  let lo = 0, hi = x.i.length - 1;
  while (lo <= hi) {
    const m = (lo + hi) >> 1, km = x.i[m];
    if (km === k) return x.v[m];
    if (km < k) lo = m + 1; else hi = m - 1;
  }
  return 0n;
}
function dense(x, n) {
  const w = new Array(n).fill(0);
  for (let k = 0; k < x.i.length; k++) w[x.i[k]] = Number(x.v[k]);
  return w;
}
const output = (pairs, n) => (pairs ? (x) => x.i.map((k, q) => [k, Number(x.v[q])]) : (x) => dense(x, n));
function sparseOf(row) {
  const i = [], v = [];
  for (let k = 0; k < row.length; k++) if (row[k] !== 0) { i.push(k); v.push(BigInt(row[k])); }
  return { i, v };
}

// B's columns as sparse vectors over its rows: { rows, cols: [{ i, v }] }
function columnsOf(B) {
  if (Array.isArray(B)) {
    const rows = B.length, n = rows ? B[0].length : 0;
    const cols = Array.from({ length: n }, () => ({ i: [], v: [] }));
    for (let r = 0; r < rows; r++) {
      const row = B[r];
      for (let j = 0; j < n; j++) if (row[j] !== 0) { cols[j].i.push(r); cols[j].v.push(BigInt(row[j])); }
    }
    return { rows, cols };
  }
  const cols = B.columns.map((c) => {
    const sum = new Map();
    for (const [r, x] of c) if (x !== 0) sum.set(r, (sum.get(r) ?? 0n) + BigInt(x));
    const i = [...sum.keys()].filter((r) => sum.get(r) !== 0n).sort((a, b) => a - b);
    return { i, v: i.map((r) => sum.get(r)) };
  });
  return { rows: B.rows, cols };
}

// Gauss–Jordan on a list of sparse rows over n columns, in place: each pivot row primitive with a
// positive pivot, every other row 0 in its pivot column, the pivots in ascending column order (the
// reduced row echelon form). Returns the pivots, [{ row, col }], and byCol: for each column, the
// rows nonzero there.
function reduce(A, n) {
  const byCol = Array.from({ length: n }, () => new Set()), isPivot = new Uint8Array(A.length);
  A.forEach((x, r) => { for (const k of x.i) byCol[k].add(r); });
  const replace = (r, y) => {
    for (const k of A[r].i) byCol[k].delete(r);
    A[r] = y;
    for (const k of y.i) byCol[k].add(r);
  };
  const pivots = [];
  for (let c = 0; c < n; c++) {
    let p = -1;
    // (the candidate with the fewest nonzeros, then the first: the form doesn't depend on it, the fill does)
    for (const r of byCol[c]) if (!isPivot[r] && (p < 0 || A[r].i.length < A[p].i.length || (A[r].i.length === A[p].i.length && r < p))) p = r;
    if (p < 0) continue;
    const x = A[p];
    if (at(x, c) < 0n) for (let k = 0; k < x.v.length; k++) x.v[k] = -x.v[k];
    primitive(x);
    const a = at(x, c);
    for (const r of [...byCol[c]]) {
      if (r === p) continue;
      const b = at(A[r], c), g = gcd(a, b);
      replace(r, primitive(combine(a / g, A[r], b / g, x)));
    }
    isPivot[p] = 1;
    pivots.push({ row: p, col: c });
  }
  return { pivots, byCol };
}

// the null space's basis, sparse, over the rows
function nullSpace({ rows, cols }) {
  // wᵀB = 0 ⇔ Bᵀ w = 0: reduce Bᵀ, whose rows are B's columns (copied: reduce works in place)
  const A = cols.map((x) => ({ i: x.i.slice(), v: x.v.slice() }));
  const { pivots, byCol } = reduce(A, rows);
  const pivotOf = new Map(pivots.map(({ row, col }) => [row, col])), isPivot = new Set(pivots.map(({ col }) => col));
  const basis = [];
  for (let f = 0; f < rows; f++) {
    if (isPivot.has(f)) continue;
    // w_f = L, w_p = −A[j][f]·L/A[j][p] for each pivot row j; L the lcm of the pivots involved
    // (every row nonzero at f is a pivot row: the others are 0 once reduced)
    const entries = [];
    let L = 1n;
    for (const j of byCol[f]) { const ap = at(A[j], pivotOf.get(j)); L = (L * ap) / gcd(L, ap); }
    entries.push([f, L]);
    for (const j of byCol[f]) { const p = pivotOf.get(j); entries.push([p, (-at(A[j], f) * L) / at(A[j], p)]); }
    entries.sort((x, y) => x[0] - y[0]);
    basis.push(primitive({ i: entries.map((e) => e[0]), v: entries.map((e) => e[1]) }));
  }
  return basis;
}

export function leftNullSpace(B, { pairs = false } = {}) {
  const C = columnsOf(B);
  return nullSpace(C).map(output(pairs, C.rows));
}

export function rank(vectors) {
  if (!vectors.length) return 0;
  return reduce(vectors.map(sparseOf), vectors[0].length).pivots.length;
}

// whether a's indices are all among b's (both ascending)
function subset(a, b) {
  if (a.length > b.length) return false;
  let q = 0;
  for (const k of a) {
    while (q < b.length && b[q] < k) q++;
    if (q === b.length || b[q] !== k) return false;
    q++;
  }
  return true;
}

// Double description, column by column: the rays w ≥ 0 with wᵀ(columns so far) = 0. A column touches
// few rows (a process its few stretches), so only the rays with a row in it have a nonzero dot (the
// rest are its zero rays, kept as they are), and the minimal-support filter compares only pairs with
// a new ray in them: two rays that survived the last column are still both minimal (their supports
// haven't changed). The result, rays and order, is the dense filter's: an old ray falls only to a
// new one of strictly smaller support (new rays come after it), a new one to any ray, old or new,
// whose support is in its own (an earlier one's of equal support too). So an old ray is tested only
// against the new ones whose rarest row it has, and a new one only against the old rays whose first
// row is in its support. (Dense, its dots and its filter cost rows³ on the cable fixture, whose
// immobile anion is one stretch per node that no process touches: solve at 400 nodes spent 9 s here,
// at 0 Newton iterations; the ports review's cable helper, finding 5.)
function rays({ rows, cols }) {
  // (a Map keeps insertion order: a dropped ray keeps the others' order, a new one goes last)
  const live = new Map(), byRow = Array.from({ length: rows }, () => new Set()), byFirst = Array.from({ length: rows }, () => new Set());
  let next = 0;
  const add = (x) => { live.set(next, x); for (const k of x.i) byRow[k].add(next); byFirst[x.i[0]].add(next); next++; };
  const drop = (id) => { const x = live.get(id); for (const k of x.i) byRow[k].delete(id); byFirst[x.i[0]].delete(id); live.delete(id); };
  for (let k = 0; k < rows; k++) add({ i: [k], v: [1n] });
  for (const col of cols) {
    if (!col.i.length) continue;
    const touched = new Set();
    for (const k of col.i) for (const id of byRow[k]) touched.add(id);
    const plus = [], minus = [];
    for (const id of [...touched].sort((a, b) => a - b)) {
      const x = live.get(id);
      let d = 0n;
      for (let q = 0; q < col.i.length; q++) d += at(x, col.i[q]) * col.v[q];
      if (d !== 0n) (d > 0n ? plus : minus).push([id, d]);
    }
    if (!plus.length || !minus.length) { for (const [id] of [...plus, ...minus]) drop(id); continue; }
    const fresh = [];
    for (const [p, dp] of plus) for (const [q, dq] of minus) fresh.push(primitive(combine(dp, live.get(q), dq, live.get(p))));
    for (const [id] of [...plus, ...minus]) drop(id);
    // the old (zero) rays that a new one of strictly smaller support lies in
    const fall = new Set();
    for (const n of fresh) {
      let pool = byRow[n.i[0]];
      for (const k of n.i) if (byRow[k].size < pool.size) pool = byRow[k];
      for (const id of pool) { const o = live.get(id); if (o.i.length > n.i.length && subset(n.i, o.i)) fall.add(id); }
    }
    // the new ones that stay: no old ray's support (before the fall) in theirs, nor another new one's
    // of smaller support, or of equal support and earlier
    const keep = fresh.filter((r, a) => {
      for (const k of r.i) for (const id of byFirst[k]) if (subset(live.get(id).i, r.i)) return false;
      return !fresh.some((n, c) => c !== a && subset(n.i, r.i) && (n.i.length < r.i.length || c < a));
    });
    for (const id of fall) drop(id);
    for (const x of keep) add(x);
  }
  return [...live.values()];
}

export function moieties(B) {
  const C = columnsOf(B);
  return rays(C).map((w) => dense(w, C.rows));
}

// An echelon basis grown one vector at a time: add(x) reduces x against the rows kept so far (each
// with its pivot, its first nonzero) and keeps it if anything is left, so a greedy choice of
// independent vectors costs the rows it meets, not a rank recomputed per candidate. (A kept row is 0
// at every earlier row's pivot, so reducing by the rows in the order they were kept never stirs a
// pivot already cleared: the rows to reduce by are met in that order, from a heap of the pivots
// x has.)
function echelonBasis() {
  const rows = [], owner = new Map();
  return {
    add(x) {
      let w = x;
      const heap = [], queued = new Set();
      const push = (j) => {
        if (queued.has(j)) return;
        queued.add(j); heap.push(j);
        for (let c = heap.length - 1; c > 0;) { const p = (c - 1) >> 1; if (heap[p] <= heap[c]) break; [heap[p], heap[c]] = [heap[c], heap[p]]; c = p; }
      };
      const pop = () => {
        const top = heap[0], last = heap.pop();
        if (heap.length) {
          heap[0] = last;
          for (let c = 0; ;) {
            const l = 2 * c + 1, r = l + 1;
            let m = c;
            if (l < heap.length && heap[l] < heap[m]) m = l;
            if (r < heap.length && heap[r] < heap[m]) m = r;
            if (m === c) break;
            [heap[m], heap[c]] = [heap[c], heap[m]]; c = m;
          }
        }
        return top;
      };
      for (const k of w.i) if (owner.has(k)) push(owner.get(k));
      while (heap.length) {
        const j = pop(), row = rows[j], b = at(w, row.i[0]);
        if (b === 0n) continue;
        const a = row.v[0], g = gcd(a, b);
        w = combine(a / g, w, b / g, row);
        for (const k of w.i) if (owner.has(k) && owner.get(k) > j) push(owner.get(k));
      }
      if (!w.i.length) return false;
      owner.set(w.i[0], rows.length);
      rows.push(primitive(w === x ? { i: x.i.slice(), v: x.v.slice() } : w));
      return true;
    },
  };
}

export function conservedBasis(B, { pairs = false } = {}) {
  const C = columnsOf(B), null_ = nullSpace(C), dim = null_.length;
  const chosen = [], basis = echelonBasis(), all = rays(C);
  // (by support size, stably: within a size, the moieties' order)
  const ms = all.map((m, k) => [m, k]).sort((a, b) => a[0].i.length - b[0].i.length || a[1] - b[1]).map(([m]) => m);
  for (const m of ms) {
    if (chosen.length === dim) break;
    if (basis.add(m)) chosen.push(m);
  }
  const nonnegative = chosen.length;
  for (const v of null_) {
    if (chosen.length === dim) break;
    if (basis.add(v)) chosen.push(v);
  }
  const out = output(pairs, C.rows);
  return { basis: chosen.map(out), dimension: dim, nonnegative, moieties: all.map(out) };
}
