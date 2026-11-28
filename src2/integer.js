// Exact integer linear algebra for the conservation laws. Stoichiometric coefficients and charge
// numbers are integers, so the conserved combinations of an incidence B (rows: amounts, columns:
// processes) are found exactly, with no floating tolerance deciding a rank.
//
//   leftNullSpace(B)   an integer basis of { w : wᵀB = 0 }, fraction-free (BigInt inside);
//   moieties(B)        every minimal-support w ≥ 0 with wᵀB = 0 (the extreme rays of that cone,
//                      by double description), each scaled to coprime integers;
//   conservedBasis(B)  a basis of the left null space made of moieties where they span it,
//                      completed by signed null-space vectors where they don't; with its rank.
//   rank(vectors)      the exact rank of a list of integer vectors.
//
// B is an array of rows of integers (Numbers, |entries| < 2^53). Results are arrays of Numbers.
// Cost: the null space is O(r·c·min(r, c)) big-integer operations; double description can grow
// combinatorially, which the slice's small, sparse incidences don't approach (each column of a
// node-local reaction touches its own node's amounts only).

const abs = (x) => (x < 0n ? -x : x);
function gcd(a, b) {
  a = abs(a); b = abs(b);
  while (b) [a, b] = [b, a % b];
  return a;
}
function primitive(v) {
  let g = 0n;
  for (const x of v) g = gcd(g, x);
  if (g > 1n) for (let k = 0; k < v.length; k++) v[k] /= g;
  return v;
}

// Reduced row echelon form of an integer matrix (rows of BigInt), fraction-free: each pivot row
// is primitive and every other row has 0 in its pivot column. Returns the pivot columns.
function echelon(A, cols) {
  const pivots = [];
  let r = 0;
  for (let c = 0; c < cols && r < A.length; c++) {
    let p = -1;
    for (let i = r; i < A.length; i++) if (A[i][c] !== 0n) { p = i; break; }
    if (p < 0) continue;
    [A[r], A[p]] = [A[p], A[r]];
    if (A[r][c] < 0n) A[r] = A[r].map((x) => -x);
    primitive(A[r]);
    for (let i = 0; i < A.length; i++) {
      if (i === r || A[i][c] === 0n) continue;
      const a = A[r][c], b = A[i][c], g = gcd(a, b);
      A[i] = A[i].map((x, k) => (a / g) * x - (b / g) * A[r][k]);
      primitive(A[i]);
    }
    pivots.push(c);
    r++;
  }
  return pivots;
}

export function leftNullSpace(B) {
  const rows = B.length, cols = rows ? B[0].length : 0;
  // wᵀB = 0 ⇔ Bᵀ w = 0: reduce Bᵀ (cols × rows).
  const A = Array.from({ length: cols }, (_, j) => Array.from({ length: rows }, (_, i) => BigInt(B[i][j])));
  const pivots = echelon(A, rows), isPivot = new Set(pivots);
  const basis = [];
  for (let f = 0; f < rows; f++) {
    if (isPivot.has(f)) continue;
    // w_f = L, w_p = −A[j][f]·L/A[j][p] for each pivot row j; L the lcm of the pivots involved
    let L = 1n;
    pivots.forEach((p, j) => {
      if (A[j][f] !== 0n) L = (L * A[j][p]) / gcd(L, A[j][p]);
    });
    const w = new Array(rows).fill(0n);
    w[f] = L;
    pivots.forEach((p, j) => {
      if (A[j][f] !== 0n) w[p] = (-A[j][f] * L) / A[j][p];
    });
    basis.push(primitive(w));
  }
  return basis.map((w) => w.map(Number));
}

export function rank(vectors) {
  if (!vectors.length) return 0;
  const A = vectors.map((v) => v.map((x) => BigInt(x)));
  return echelon(A, A[0].length).length;
}

const support = (v) => v.reduce((s, x, k) => (x !== 0n ? [...s, k] : s), []);
const subset = (a, b) => a.every((k) => b.includes(k));

export function moieties(B) {
  const rows = B.length, cols = rows ? B[0].length : 0;
  let rays = Array.from({ length: rows }, (_, i) => Array.from({ length: rows }, (_, k) => (k === i ? 1n : 0n)));
  for (let j = 0; j < cols; j++) {
    const b = B.map((row) => BigInt(row[j]));
    const dot = (w) => w.reduce((s, x, k) => s + x * b[k], 0n);
    const zero = [], plus = [], minus = [];
    for (const w of rays) {
      const d = dot(w);
      (d === 0n ? zero : d > 0n ? plus : minus).push([w, d]);
    }
    const next = zero.map(([w]) => w);
    for (const [p, dp] of plus) {
      for (const [q, dq] of minus) {
        const w = primitive(p.map((x, k) => dp * q[k] - dq * x));
        next.push(w);
      }
    }
    // keep the minimal supports (the extreme rays), one per support
    const supports = next.map(support);
    rays = next.filter((w, a) => !supports.some((s, c) => c !== a && subset(s, supports[a]) &&
      (s.length < supports[a].length || c < a)));
  }
  return rays.map((w) => w.map(Number));
}

// An echelon basis grown one vector at a time: add(v) reduces v against the rows kept so far
// (each with its pivot column) and keeps it if anything is left, so a greedy choice of
// independent vectors costs O(k·k·n), not a rank recomputed per candidate.
function echelonBasis() {
  const rows = [], pivots = [];
  return {
    add(v) {
      let w = v.map((x) => BigInt(x));
      for (let j = 0; j < rows.length; j++) {
        const p = pivots[j], b = w[p];
        if (b === 0n) continue;
        const a = rows[j][p], g = gcd(a, b);
        w = w.map((x, k) => (a / g) * x - (b / g) * rows[j][k]);
      }
      const p = w.findIndex((x) => x !== 0n);
      if (p < 0) return false;
      rows.push(primitive(w));
      pivots.push(p);
      return true;
    },
  };
}

export function conservedBasis(B) {
  const null_ = leftNullSpace(B), dim = null_.length;
  const chosen = [], basis = echelonBasis();
  const ms = moieties(B).sort((a, b) => a.filter(Boolean).length - b.filter(Boolean).length);
  for (const m of ms) {
    if (chosen.length === dim) break;
    if (basis.add(m)) chosen.push(m);
  }
  const nonnegative = chosen.length;
  for (const v of null_) {
    if (chosen.length === dim) break;
    if (basis.add(v)) chosen.push(v);
  }
  return { basis: chosen, dimension: dim, nonnegative };
}
