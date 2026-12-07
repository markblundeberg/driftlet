// Each instance belongs to the supplied workspace owner, including its reverse-sweep LU.
// Block-tridiagonal linear solver (block Thomas algorithm).
//
// Solves, for node i = 0 … n−1 with blocks of size m_i,
//     A_i x_{i−1} + B_i x_i + C_i x_{i+1} = d_i
// where B_i is m_i × m_i, A_i is m_i × m_{i−1} and C_i is m_i × m_{i+1}. Blocks are stored
// row-major, one after another, in flat Float64Arrays; `offA[i]`, `offB[i]`, `offC[i]` give
// where each starts and `offX[i]` where node i's entries start in a vector. A_0 and C_{n−1} are
// ignored, but stored as if the end blocks repeated (m_{−1} = m_0, m_n = m_{n−1}), so with a
// single size m every block i sits at i·m², as for a uniform array of blocks. A size may be 0
// (the chain then splits there). All storage is allocated once; factor() and solve() allocate
// nothing.
//
// Within each diagonal block, LU uses partial pivoting, so zero diagonal entries (such as a
// slot that carries an interface flux instead of a value) are fine. There is no pivoting
// *between* blocks: that is the usual block Thomas trade-off, safe for the diagonally
// dominant-ish systems that finite-volume assembly produces. What it can't survive is a mode
// held only by the blocks after it: eliminated from the left, a closed strictly neutral region's
// φ is free until the face beyond it (the face's unknowns are fluxes, so the blocks before it
// alone leave the level undetermined), and a whole pivot column cancels to round-off there. With
// `bothWays`, a factorisation from the left that loses a column that way is done from the right
// too (a copy of the system with its blocks in reverse order), and that one kept where it loses
// nothing: a device and its mirror image are then factorised the same way round (see factor).
//
// Digits lost (src): every factorisation carries, beside each entry of W_i and of its LU, the
// sum of the magnitudes it was formed from, and records the worst pivot's log₁₀(Σ|terms|/|pivot|)
// in `digitsLost`, with its block and column (`worstBlock`, `worstColumn`). A pivot that has lost
// about 15.6 digits is rounding alone, whatever the blocks' own sizes: a floating chain's last
// pivot is 1e-16 of what formed it while its in-block ratio (minPivotRatio) reads 1. The lost-
// column test, the static pivots and the reverse sweep all read these magnitudes, in every block.
// `Bmag`, when set, gives the magnitudes B itself was formed from (the bordered Schur complement
// D − C·A⁻¹B passes them; not reversed by bothWays). The optional `storage` argument supplies A,
// B, C (complex: Ar, Ai, Br, Bi, Cr, Ci) as views the caller fills, of the lengths layout() gives.

/** Offsets of every block and vector segment for n blocks of sizes m (a number or one per block). */
export function blockLayout(n, m) {
  return layout(n, m, 'blockLayout');
}

function storageArray(storage, key, length) {
  if (!storage) return new Float64Array(length);
  const a = storage[key];
  if (!(a instanceof Float64Array) || a.length !== length) throw new RangeError(`storage.${key} must be a Float64Array of ${length}`);
  return a;
}

// |re + i·im| without overflow or underflow, and without Math.hypot (which allocates in V8).
export function modulus(re, im) {
  const a = Math.abs(re), b = Math.abs(im), m = a > b ? a : b;
  if (m > 1e150 || m < 1e-150) {
    if (!(m > 0) || m === Infinity) return a + b;
    const r = (a > b ? b : a) / m;
    return m * Math.sqrt(1 + r * r);
  }
  return Math.sqrt(a * a + b * b);
}

function copyRange(src, from, to, dst, at) {
  for (let k = from; k < to; k++) dst[at + k - from] = src[k];
}

// Offsets of every block and vector segment for block sizes `sizes`.
function layout(n, m, name) {
  if (!(Number.isInteger(n) && n >= 1)) throw new RangeError(`n must be a positive integer, got ${n}`);
  let sizes;
  if (typeof m === 'number') {
    if (!(Number.isInteger(m) && m >= 1)) throw new RangeError(`m must be a positive integer, got ${m}`);
    sizes = new Int32Array(n).fill(m);
  } else {
    if (!(m && m.length === n)) throw new RangeError(`${name}: give one block size per node (${n})`);
    for (let i = 0; i < n; i++) {
      const v = m[i];
      if (!(Number.isInteger(v) && v >= 0 && v <= 0x7fffffff)) throw new RangeError(`invalid block size ${v}`);
    }
    sizes = Int32Array.from(m);
  }
  const offA = new Int32Array(n + 1), offB = new Int32Array(n + 1), offC = new Int32Array(n + 1), offX = new Int32Array(n + 1);
  for (let i = 0; i < n; i++) {
    const mi = sizes[i], mp = i > 0 ? sizes[i - 1] : mi, mn = i < n - 1 ? sizes[i + 1] : mi;
    offA[i + 1] = offA[i] + mi * mp;
    offB[i + 1] = offB[i] + mi * mi;
    offC[i + 1] = offC[i] + mi * mn;
    offX[i + 1] = offX[i] + mi;
  }
  const maxM = sizes.reduce((a, v) => Math.max(a, v), 0);
  return { sizes, offA, offB, offC, offX, maxM, uniform: typeof m === 'number' ? m : null };
}

export class BlockTridiagonal {
  /**
   * @param {object} owner workspace holding this mutable factor
   * @param {number} n number of block rows (nodes)
   * @param {number | ArrayLike<number>} m block size (unknowns per node), or one size per node
   * @param {{A: Float64Array, B: Float64Array, C: Float64Array}} [storage] views to use for A, B, C
   */
  constructor(owner, n, m, storage) {
    if (!owner || typeof owner !== 'object') throw new TypeError('LU requires a workspace owner');
    this.owner = owner;
    const L = layout(n, m, 'BlockTridiagonal');
    this.n = n;
    /** The block size if every block has the same size, else null. */
    this.m = L.uniform;
    /** Block size of each node. */
    this.sizes = L.sizes;
    this.offA = L.offA;
    this.offB = L.offB;
    this.offC = L.offC;
    this.offX = L.offX;
    /** Total number of unknowns. */
    this.size = L.offX[n];
    /** Sub-diagonal blocks A_i (coupling to node i−1). */
    this.A = storageArray(storage, 'A', L.offA[n]);
    /** Diagonal blocks B_i. */
    this.B = storageArray(storage, 'B', L.offB[n]);
    /** Super-diagonal blocks C_i (coupling to node i+1). */
    this.C = storageArray(storage, 'C', L.offC[n]);
    /** Optional magnitudes B was formed from (see the head of this file). */
    this.Bmag = null;

    this._lu = new Float64Array(L.offB[n]); // LU factors of W_i = B_i − A_i C'_{i−1}
    this._piv = new Int32Array(this.size);
    this._cp = new Float64Array(L.offC[n]); // C'_i = W_i⁻¹ C_i
    this._y = new Float64Array(this.size);
    this._tmp = new Float64Array(L.maxM);
    this._mag = new Float64Array(L.maxM * L.maxM); // the magnitudes beside one block's W and LU
    this.factored = false;
    /** Smallest |pivot| / (largest |entry| of its block) seen in the last factor(). */
    this.minPivotRatio = Infinity;
    /** Worst log₁₀(Σ|terms| / |pivot|) of the last factor(), before any pivot was perturbed. */
    this.digitsLost = 0;
    /** Block and column of that pivot (−1 when no pivot lost any digit). */
    this.worstBlock = -1;
    this.worstColumn = -1;
    /** The block found exactly singular by the last factor(), or −1, and its column. */
    this.singularBlock = -1;
    this.singularColumn = -1;
    /**
     * Static pivoting: a pivot that cancelled to nothing, or to 1e-18 of the magnitudes it was
     * formed from, is replaced by 1e-15 of them (of its block's largest entry, if they are 0)
     * rather than thrown on, for a caller that refines its solves (and counted in
     * `perturbedPivots`). A block that is all zeros still throws. digitsLost is read before.
     */
    this.staticPivots = false;
    /** How many pivots the last factor() replaced. */
    this.perturbedPivots = 0;
    /**
     * Where the factorisation from the left loses a column to round-off (or a block is
     * singular), factorise from the right as well, and keep that one where it loses nothing (see
     * factor).
     */
    this.bothWays = false;
    /** How many of the last factor()'s pivot columns cancelled to round-off (see factor). */
    this.lostColumns = 0;
    /** Whether the last factor() kept the factorisation from the right (solve() then uses it). */
    this.fromRight = false;
    this._rev = null; // (the system with its blocks in reverse order, made when first needed)
  }

  /** Zero all of A, B, C (ready for fresh assembly). */
  clear() {
    this.A.fill(0);
    this.B.fill(0);
    this.C.fill(0);
    this.factored = false;
  }

  /**
   * Factorise the current A, B, C. A, B, C are left untouched.
   * Throws if a diagonal block is exactly singular (unless `staticPivots`).
   * With `bothWays`, where the factorisation from the left lost a column (lostColumns: a
   * pivot's every candidate cancelled to 1e-15 of the magnitudes it was formed from, so that the
   * blocks up to it are singular to working precision) or met a singular block, the system is
   * factorised from the right too, and that one kept (fromRight) where it loses nothing: no
   * column, no perturbed pivot, every pivot ratio at least 1e-12 (or the other failed).
   * minPivotRatio, perturbedPivots, lostColumns and singularBlock are then the kept one's (its
   * blocks numbered as here). A pivot that's small but formed from small entries (a population
   * held weakly, which no direction holds better) leaves the left one standing, its perturbed
   * pivots turning on the refined solves (1.x's src/newton.js) such a population needs: kept by pivot
   * ratio alone, the right one had a floating MOS gate's inversion layer drift 9e-8 V from rest
   * over 1e7 s.
   */
  factor() {
    this.fromRight = false;
    let failed = null;
    try {
      this._factorFromLeft();
    } catch (err) {
      if (!this.bothWays) throw err;
      failed = err;
    }
    if (!this.bothWays || (!failed && !(this.lostColumns > 0))) return;
    // Eliminated from the left, a mode that only the blocks after it hold (a closed region's
    // level behind a face, whose unknowns are fluxes) leaves a pivot of round-off, which then
    // scales all that follows: a device solved, its mirror image
    // refused (round 9's mirror property: a reacting solution with its bath on the right, pivot
    // ratio 3e-40 where the other way round has 7e-4, and Newton's first update 1e29 thermal
    // units).
    const rev = this._reversed(), n = this.n;
    try {
      rev.factor();
    } catch (err) {
      if (failed) throw failed;
      return;
    }
    if (!failed && !(rev.lostColumns === 0 && rev.perturbedPivots === 0 && rev.minPivotRatio >= 1e-12)) return;
    this.fromRight = true;
    this.factored = true;
    this.minPivotRatio = rev.minPivotRatio;
    this.perturbedPivots = rev.perturbedPivots;
    this.lostColumns = rev.lostColumns;
    this.digitsLost = rev.digitsLost;
    this.worstBlock = rev.worstBlock < 0 ? -1 : n - 1 - rev.worstBlock; // (columns are not reordered)
    this.worstColumn = rev.worstColumn;
    this.singularBlock = -1;
    this.singularColumn = -1;
  }

  // The same system with its blocks in reverse order (block i as n − 1 − i: B as it is, A and C
  // swapped), copied in; its storage made on first use.
  _reversed() {
    const { n, A, B, C, sizes, offA, offB, offC } = this;
    const rev = (this._rev ??= new BlockTridiagonal(this.owner, n, this.m ?? Array.from(sizes).reverse()));
    rev.staticPivots = this.staticPivots;
    for (let i = 0; i < n; i++) {
      const j = n - 1 - i;
      // (element by element: a subarray view is an allocation)
      copyRange(B, offB[i], offB[i + 1], rev.B, rev.offB[j]);
      copyRange(C, offC[i], offC[i + 1], rev.A, rev.offA[j]); // (m_i × m_{i+1}: rev's A at j)
      copyRange(A, offA[i], offA[i + 1], rev.C, rev.offC[j]); // (m_i × m_{i−1}: rev's C at j)
    }
    return rev;
  }

  // From the left: the block Thomas factorisation itself, the magnitudes carried beside it.
  _factorFromLeft() {
    const { n, A, B, C, sizes, offA, offB, offC, offX, Bmag } = this;
    const lu = this._lu, piv = this._piv, cp = this._cp, tmp = this._tmp, S = this._mag;
    let minRatio = Infinity, worst = 1;
    this.singularBlock = this.singularColumn = this.worstBlock = this.worstColumn = -1;
    this.perturbedPivots = 0;
    this.lostColumns = 0;
    this.digitsLost = 0;
    this.factored = false;

    for (let i = 0; i < n; i++) {
      const m = sizes[i], o = offB[i];
      if (m === 0) continue;
      // W_i = B_i − A_i C'_{i−1}, and S the sum of the magnitudes each entry is formed from
      for (let k = 0; k < m * m; k++) {
        lu[o + k] = B[o + k];
        S[k] = Bmag ? Bmag[o + k] : Math.abs(B[o + k]);
      }
      if (i > 0 && sizes[i - 1] > 0) {
        // Row by row, skipping A's zeros (a gate or a local unknown has none to its neighbours):
        // the same sums, subtracted in the same order.
        const mp = sizes[i - 1], oa = offA[i], op = offC[i - 1]; // C'_{i−1}: mp × m
        for (let r = 0; r < m; r++) {
          const or = o + r * m, sr = r * m;
          for (let k = 0; k < mp; k++) {
            const a = A[oa + r * mp + k];
            if (a === 0) continue;
            const ok = op + k * m;
            for (let c = 0; c < m; c++) {
              const t = a * cp[ok + c];
              lu[or + c] -= t;
              S[sr + c] += Math.abs(t);
            }
          }
        }
      }
      let maxEntry = 0;
      for (let k = 0; k < m * m; k++) maxEntry = Math.max(maxEntry, Math.abs(lu[o + k]));
      if (!(maxEntry > 0)) {
        this.singularBlock = this.worstBlock = i;
        this.singularColumn = this.worstColumn = 0;
        this.digitsLost = Infinity;
        throw new Error(`BlockTridiagonal: diagonal block ${i} is singular`);
      }
      // LU with partial pivoting, the magnitudes following each row exchange and elimination
      let minPivot = Infinity;
      for (let k = 0; k < m; k++) {
        let best = k, bestVal = Math.abs(lu[o + k * m + k]), col = S[k * m + k];
        for (let r = k + 1; r < m; r++) {
          const v = Math.abs(lu[o + r * m + k]);
          if (v > bestVal) { best = r; bestVal = v; }
          if (S[r * m + k] > col) col = S[r * m + k];
        }
        piv[offX[i] + k] = best;
        if (best !== k) {
          for (let c = 0; c < m; c++) {
            let t = lu[o + k * m + c];
            lu[o + k * m + c] = lu[o + best * m + c];
            lu[o + best * m + c] = t;
            t = S[k * m + c];
            S[k * m + c] = S[best * m + c];
            S[best * m + c] = t;
          }
        }
        // (a pivot of exactly 0 has lost every digit, whatever formed it: an unknown in no term at
        // this bind reads 0 against 0)
        const sum = S[k * m + k];
        if (bestVal === 0 ? worst !== Infinity : sum > worst * bestVal) {
          worst = bestVal === 0 ? Infinity : sum / bestVal;
          this.worstBlock = i;
          this.worstColumn = k;
        }
        // (every candidate round-off against what the column was formed from: the blocks so far
        // singular, whichever row the pivot is taken from; see factor. Counted from 1e-15, not the
        // 1e-18 below which a pivot is perturbed: a closed compartment's level lost to round-off
        // left pivots 2e-17 to 6e-15 of their terms, solves of backward error up to 0.24, and the
        // other way round was never tried, a mirrored membrane cell taking 112 factorisations for
        // the 104 written the other way (Neon's review, 3.1). Not higher: from 1e-14 a floating MOS
        // gate's inversion layer, a population held weakly, counts as lost, and the right one kept
        // lets it drift; see factor.)
        if (bestVal <= 1e-15 * col) this.lostColumns++;
        // A pivot far below the entries it's formed from may be round-off alone (the level of a
        // region that only the blocks after it hold): its value, 7e-32 or 3e-16 or 0 as the
        // unknowns happen to be listed, then scales all that follows (by 1e31, and the next block
        // lost its own pivot outright). With static pivots, a pivot 1e-18 of its magnitudes, all
        // its digits lost, is perturbed like one that cancelled to exactly nothing. (At 1e-15 it
        // can still hold a digit Newton needs: a port's steady solve wandered instead of
        // converging.)
        if (bestVal === 0 || (this.staticPivots && bestVal <= 1e-18 * sum)) {
          if (!this.staticPivots) {
            this.singularBlock = i;
            this.singularColumn = k;
            this.digitsLost = Infinity;
            throw new Error(`BlockTridiagonal: diagonal block ${i} is singular`);
          }
          const size = sum > 0 ? 1e-15 * sum : 1e-15 * maxEntry;
          lu[o + k * m + k] = lu[o + k * m + k] < 0 ? -size : size;
          bestVal = size;
          this.perturbedPivots++;
        }
        if (bestVal < minPivot) minPivot = bestVal;
        // A multiplier f = l/pivot is formed from l's magnitudes over |pivot|, which is what its
        // product carries on, not |f|: where l itself cancelled (a floating chain's last diagonal,
        // with the pivot taken from another row), |f| would hand the next pivot a clean record.
        const inv = 1 / lu[o + k * m + k];
        for (let r = k + 1; r < m; r++) {
          const f = (lu[o + r * m + k] *= inv), sf = S[r * m + k] / bestVal;
          if (f !== 0) for (let c = k + 1; c < m; c++) lu[o + r * m + c] -= f * lu[o + k * m + c];
          if (sf !== 0) for (let c = k + 1; c < m; c++) S[r * m + c] += sf * S[k * m + c];
        }
      }
      this.digitsLost = Math.log10(worst);
      const ratio = minPivot / maxEntry;
      if (ratio < minRatio) minRatio = ratio;
      // C'_i = W_i⁻¹ C_i, column by column
      if (i < n - 1) {
        const mn = sizes[i + 1], oc = offC[i];
        if (luSolveColumns(lu, o, piv, offX[i], m, C, cp, oc, mn)) continue;
        for (let c = 0; c < mn; c++) {
          let any = false;
          for (let r = 0; r < m; r++) if ((tmp[r] = C[oc + r * mn + c]) !== 0) any = true;
          if (any) luSolve(lu, o, piv, offX[i], m, tmp); // (a zero column stays zero)
          for (let r = 0; r < m; r++) cp[oc + r * mn + c] = tmp[r];
        }
      }
    }
    this.digitsLost = Math.log10(worst);
    this.minPivotRatio = minRatio;
    this.factored = true;
  }

  /**
   * Solve with the current factorisation. `rhs` and `out` are Float64Arrays of length `size`
   * (node-major); they may be the same array.
   */
  solve(rhs, out = new Float64Array(this.size)) {
    if (!this.factored) throw new Error('BlockTridiagonal: call factor() before solve()');
    if (this.fromRight) {
      // (through the reversed copy: rhs into its order, its solution back into ours)
      const rev = this._rev, { n, offX } = this, v = (this._revVec ??= new Float64Array(this.size));
      for (let i = 0; i < n; i++) copyRange(rhs, offX[i], offX[i + 1], v, rev.offX[n - 1 - i]);
      rev.solve(v, v);
      for (let i = 0; i < n; i++) copyRange(v, rev.offX[n - 1 - i], rev.offX[n - i], out, offX[i]);
      return out;
    }
    const { n, A, sizes, offA, offB, offC, offX } = this;
    const lu = this._lu, piv = this._piv, cp = this._cp, y = this._y;

    // Forward: y_i = W_i⁻¹ (d_i − A_i y_{i−1})
    for (let i = 0; i < n; i++) {
      const m = sizes[i], v = offX[i];
      if (m === 0) continue;
      const mp = i > 0 ? sizes[i - 1] : 0, oa = offA[i], vp = v - mp;
      for (let r = 0; r < m; r++) {
        let s = rhs[v + r];
        for (let k = 0; k < mp; k++) s -= A[oa + r * mp + k] * y[vp + k];
        y[v + r] = s;
      }
      luSolveAt(lu, offB[i], piv, v, m, y, v);
    }
    // Backward: x_i = y_i − C'_i x_{i+1}
    for (let i = n - 1; i >= 0; i--) {
      const m = sizes[i], v = offX[i];
      const mn = i < n - 1 ? sizes[i + 1] : 0, oc = offC[i], vn = v + m;
      for (let r = 0; r < m; r++) {
        let s = y[v + r];
        for (let k = 0; k < mn; k++) s -= cp[oc + r * mn + k] * out[vn + k];
        out[v + r] = s;
      }
    }
    return out;
  }

  /**
   * Solve the transposed system Tᵀ x = rhs using the current factorisation.
   * `rhs` and `out` are Float64Arrays of length `size`; they may be the same array.
   */
  solveT(rhs, out = new Float64Array(this.size)) {
    if (!this.factored) throw new Error('BlockTridiagonal: call factor() before solveT()');
    if (this.fromRight) {
      const rev = this._rev, { n, offX } = this, v = (this._revVec ??= new Float64Array(this.size));
      for (let i = 0; i < n; i++) copyRange(rhs, offX[i], offX[i + 1], v, rev.offX[n - 1 - i]);
      rev.solveT(v, v);
      for (let i = 0; i < n; i++) copyRange(v, rev.offX[n - 1 - i], rev.offX[n - i], out, offX[i]);
      return out;
    }
    const { n, A, sizes, offA, offB, offC, offX } = this;
    const lu = this._lu, piv = this._piv, cp = this._cp, y = this._y;

    // Forward: U_blockᵀ y = rhs → y_i = rhs_i − (C'_{i−1})ᵀ y_{i−1}
    for (let i = 0; i < n; i++) {
      const m = sizes[i], v = offX[i];
      if (m === 0) continue;
      const mp = i > 0 ? sizes[i - 1] : 0, op = i > 0 ? offC[i - 1] : 0, vp = v - mp;
      for (let r = 0; r < m; r++) {
        let s = rhs[v + r];
        for (let k = 0; k < mp; k++) s -= cp[op + k * m + r] * y[vp + k];
        y[v + r] = s;
      }
    }
    // Backward: L_blockᵀ out = y → out_i = W_i⁻ᵀ (y_i − A_{i+1}ᵀ out_{i+1})
    for (let i = n - 1; i >= 0; i--) {
      const m = sizes[i], v = offX[i];
      if (m === 0) continue;
      const mn = i < n - 1 ? sizes[i + 1] : 0, oa = i < n - 1 ? offA[i + 1] : 0, vn = v + m;
      for (let r = 0; r < m; r++) {
        let s = y[v + r];
        for (let k = 0; k < mn; k++) s -= A[oa + k * m + r] * out[vn + k];
        out[v + r] = s;
      }
      luSolveTAt(lu, offB[i], piv, v, m, out, v);
    }
    return out;
  }

  /**
   * After factor(): the digits lost to cancellation in the factorisation, at worst, and the block
   * where that happens. A running error bound: alongside each entry of W_i = B_i − A_i C′_{i−1}
   * and of its LU (with the same partial pivoting), the sum of the magnitudes it was formed from
   * is carried, and each pivot is compared with its sum: log₁₀(Σ|terms| / |pivot|). Many digits
   * lost means a nearly singular system, such as a stiff chain held only weakly at its ends,
   * whose level then rests on the lost digits. The factorisation itself carries them (src), so
   * this only reads them back: the kept factorisation's, in this system's block numbering. After a
   * factorisation that failed on a singular block, it covers the blocks up to that one.
   * @returns {{ digits: number, block: number }}
   */
  cancellation() {
    if (!this.factored && !(this.singularBlock >= 0)) throw new Error('BlockTridiagonal: call factor() before cancellation()');
    return { digits: this.digitsLost, block: this.worstBlock };
  }

  /** out = M·x using the stored (unfactored) blocks. For residual checks and tests. */
  multiply(x, out = new Float64Array(this.size)) {
    const { n, A, B, C, sizes, offA, offB, offC, offX } = this;
    for (let i = 0; i < n; i++) {
      const m = sizes[i], v = offX[i];
      const mp = i > 0 ? sizes[i - 1] : 0, mn = i < n - 1 ? sizes[i + 1] : 0;
      for (let r = 0; r < m; r++) {
        let s = 0;
        for (let k = 0; k < m; k++) s += B[offB[i] + r * m + k] * x[v + k];
        for (let k = 0; k < mp; k++) s += A[offA[i] + r * mp + k] * x[v - mp + k];
        for (let k = 0; k < mn; k++) s += C[offC[i] + r * mn + k] * x[v + m + k];
        out[v + r] = s;
      }
    }
    return out;
  }
}

// C' = (LU)⁻¹ C for an m × mn block C (row-major at oc) whose every column has a nonzero entry, into cp
// at oc: each column's operations exactly as luSolveAt's on it, in the same order, but the columns
// taken together row by row, so that one column's divisions don't wait on another's. Returns false,
// writing nothing, where a column is all zeros (the caller then goes column by column, leaving such a
// column as it is: its zeros keep their signs).
function luSolveColumns(a, o, piv, p, m, C, cp, oc, mn) {
  for (let c = 0; c < mn; c++) {
    let any = false;
    for (let r = 0; r < m; r++) if (C[oc + r * mn + c] !== 0) { any = true; break; }
    if (!any) return false;
  }
  for (let k = 0, end = m * mn; k < end; k++) cp[oc + k] = C[oc + k];
  for (let k = 0; k < m; k++) {
    const j = piv[p + k];
    if (j !== k) {
      for (let c = 0; c < mn; c++) {
        const t = cp[oc + k * mn + c];
        cp[oc + k * mn + c] = cp[oc + j * mn + c];
        cp[oc + j * mn + c] = t;
      }
    }
  }
  for (let r = 1; r < m; r++) {
    const row = oc + r * mn, lr = o + r * m;
    for (let c = 0; c < mn; c++) {
      let v = cp[row + c];
      for (let q = 0; q < r; q++) v -= a[lr + q] * cp[oc + q * mn + c];
      cp[row + c] = v;
    }
  }
  for (let r = m - 1; r >= 0; r--) {
    const row = oc + r * mn, ur = o + r * m, d = a[ur + r];
    for (let c = 0; c < mn; c++) {
      let v = cp[row + c];
      for (let q = r + 1; q < m; q++) v -= a[ur + q] * cp[oc + q * mn + c];
      cp[row + c] = v / d;
    }
  }
  return true;
}

// Solve (LU) x = b in place, b in vec[0…m).
function luSolve(a, o, piv, p, m, vec) {
  luSolveAt(a, o, piv, p, m, vec, 0);
}

// Solve (LU) x = b in place, b in vec[s…s+m).
function luSolveAt(a, o, piv, p, m, vec, s) {
  for (let k = 0; k < m; k++) {
    const j = piv[p + k];
    if (j !== k) {
      const t = vec[s + k];
      vec[s + k] = vec[s + j];
      vec[s + j] = t;
    }
  }
  for (let r = 1; r < m; r++) {
    let v = vec[s + r];
    for (let c = 0; c < r; c++) v -= a[o + r * m + c] * vec[s + c];
    vec[s + r] = v;
  }
  for (let r = m - 1; r >= 0; r--) {
    let v = vec[s + r];
    for (let c = r + 1; c < m; c++) v -= a[o + r * m + c] * vec[s + c];
    vec[s + r] = v / a[o + r * m + r];
  }
}

// Solve (P⁻¹LU)ᵀ x = b in place, b in vec[s…s+m).
function luSolveTAt(a, o, piv, p, m, vec, s) {
  for (let r = 0; r < m; r++) {
    let v = vec[s + r];
    for (let c = 0; c < r; c++) v -= a[o + c * m + r] * vec[s + c];
    vec[s + r] = v / a[o + r * m + r];
  }
  for (let r = m - 2; r >= 0; r--) {
    let v = vec[s + r];
    for (let c = r + 1; c < m; c++) v -= a[o + c * m + r] * vec[s + c];
    vec[s + r] = v;
  }
  for (let k = m - 1; k >= 0; k--) {
    const j = piv[p + k];
    if (j !== k) {
      const t = vec[s + k];
      vec[s + k] = vec[s + j];
      vec[s + j] = t;
    }
  }
}

/**
 * Complex block-tridiagonal solver, for small-signal (frequency-domain) problems. Same layout
 * and algorithm as BlockTridiagonal (including per-node block sizes), with real and imaginary
 * parts in separate arrays (Ar/Ai, Br/Bi, Cr/Ci; right-hand sides and solutions as re/im
 * pairs).
 */
export class ComplexBlockTridiagonal {
  /**
   * @param {object} owner workspace holding this mutable factor
   * @param {number} n number of block rows (nodes)
   * @param {number | ArrayLike<number>} m block size, or one size per node
   * @param {object} [storage] views to use for Ar, Ai, Br, Bi, Cr, Ci
   */
  constructor(owner, n, m, storage) {
    if (!owner || typeof owner !== 'object') throw new TypeError('LU requires a workspace owner');
    this.owner = owner;
    const L = layout(n, m, 'ComplexBlockTridiagonal');
    this.n = n;
    this.m = L.uniform;
    this.sizes = L.sizes;
    this.offA = L.offA;
    this.offB = L.offB;
    this.offC = L.offC;
    this.offX = L.offX;
    this.size = L.offX[n];
    for (const k of ['Ar', 'Ai']) this[k] = storageArray(storage, k, L.offA[n]);
    for (const k of ['Br', 'Bi']) this[k] = storageArray(storage, k, L.offB[n]);
    for (const k of ['Cr', 'Ci']) this[k] = storageArray(storage, k, L.offC[n]);
    for (const k of ['_lr', '_li']) this[k] = new Float64Array(L.offB[n]);
    for (const k of ['_cr', '_ci']) this[k] = new Float64Array(L.offC[n]);
    /** Optional magnitudes B was formed from (see the head of this file). */
    this.Bmag = null;
    this._mag = new Float64Array(L.maxM * L.maxM);
    this._piv = new Int32Array(this.size);
    this._yr = new Float64Array(this.size);
    this._yi = new Float64Array(this.size);
    this._tr = new Float64Array(L.maxM);
    this._ti = new Float64Array(L.maxM);
    this.factored = false;
    /** As for BlockTridiagonal; magnitudes are |re| + |im| (at most √2 of the modulus). */
    this.minPivotRatio = Infinity;
    this.digitsLost = 0;
    this.worstBlock = this.worstColumn = -1;
    this.singularBlock = this.singularColumn = -1;
    /** (no reverse sweep or static pivots here: an exactly zero pivot throws) */
    this.fromRight = false;
  }

  clear() {
    for (const k of ['Ar', 'Ai', 'Br', 'Bi', 'Cr', 'Ci']) this[k].fill(0);
    this.factored = false;
  }

  factor() {
    const { n, Ar, Ai, Br, Bi, Cr, Ci, _lr: lr, _li: li, _cr: cr, _ci: ci, _piv: piv, _tr: tr, _ti: ti } = this;
    const { sizes, offA, offB, offC, offX, Bmag } = this, S = this._mag;
    let minRatio = Infinity, worst = 1;
    this.singularBlock = this.singularColumn = this.worstBlock = this.worstColumn = -1;
    this.digitsLost = 0;
    this.factored = false;
    for (let i = 0; i < n; i++) {
      const m = sizes[i], o = offB[i];
      if (m === 0) continue;
      const mp = i > 0 ? sizes[i - 1] : 0, oa = offA[i], op = i > 0 ? offC[i - 1] : 0;
      let maxEntry = 0;
      for (let r = 0; r < m; r++) {
        for (let c = 0; c < m; c++) {
          let sr = Br[o + r * m + c], si = Bi[o + r * m + c];
          let sm = Bmag ? Bmag[o + r * m + c] : Math.abs(sr) + Math.abs(si);
          for (let k = 0; k < mp; k++) {
            const ar = Ar[oa + r * mp + k], ai = Ai[oa + r * mp + k];
            if (ar === 0 && ai === 0) continue;
            const pr = cr[op + k * m + c], pi = ci[op + k * m + c];
            const tr = ar * pr - ai * pi, ti = ar * pi + ai * pr;
            sr -= tr;
            si -= ti;
            sm += Math.abs(tr) + Math.abs(ti);
          }
          lr[o + r * m + c] = sr;
          li[o + r * m + c] = si;
          S[r * m + c] = sm;
          maxEntry = Math.max(maxEntry, modulus(sr, si));
        }
      }
      let minPivot = Infinity;
      for (let k = 0; k < m; k++) {
        let best = k, bestVal = modulus(lr[o + k * m + k], li[o + k * m + k]);
        for (let r = k + 1; r < m; r++) {
          const v = modulus(lr[o + r * m + k], li[o + r * m + k]);
          if (v > bestVal) { best = r; bestVal = v; }
        }
        piv[offX[i] + k] = best;
        if (best !== k) {
          for (let c = 0; c < m; c++) {
            const a = o + k * m + c, b = o + best * m + c;
            let t = lr[a]; lr[a] = lr[b]; lr[b] = t;
            t = li[a]; li[a] = li[b]; li[b] = t;
            t = S[k * m + c]; S[k * m + c] = S[best * m + c]; S[best * m + c] = t;
          }
        }
        // (a pivot of exactly 0 has lost every digit, whatever formed it: an unknown in no term at
        // this bind reads 0 against 0)
        const sum = S[k * m + k];
        if (bestVal === 0 ? worst !== Infinity : sum > worst * bestVal) {
          worst = bestVal === 0 ? Infinity : sum / bestVal;
          this.worstBlock = i;
          this.worstColumn = k;
        }
        if (bestVal === 0) {
          this.singularBlock = i;
          this.singularColumn = k;
          this.digitsLost = Infinity;
          throw new Error(`ComplexBlockTridiagonal: diagonal block ${i} is singular`);
        }
        if (bestVal < minPivot) minPivot = bestVal;
        // 1/d by Smith's method (no |d|², which overflows or underflows far from unit scale)
        const dr = lr[o + k * m + k], di = li[o + k * m + k];
        let invr, invi;
        if (Math.abs(dr) >= Math.abs(di)) {
          const q = di / dr, den = dr + di * q;
          invr = 1 / den;
          invi = -q / den;
        } else {
          const q = dr / di, den = di + dr * q;
          invr = q / den;
          invi = -1 / den;
        }
        for (let r = k + 1; r < m; r++) {
          const xr = lr[o + r * m + k], xi = li[o + r * m + k];
          const fr = xr * invr - xi * invi, fi = xr * invi + xi * invr, sf = S[r * m + k] / bestVal;
          lr[o + r * m + k] = fr;
          li[o + r * m + k] = fi;
          if (sf !== 0) for (let c = k + 1; c < m; c++) S[r * m + c] += sf * S[k * m + c];
          if (fr === 0 && fi === 0) continue;
          for (let c = k + 1; c < m; c++) {
            const ur = lr[o + k * m + c], ui = li[o + k * m + c];
            lr[o + r * m + c] -= fr * ur - fi * ui;
            li[o + r * m + c] -= fr * ui + fi * ur;
          }
        }
      }
      this.digitsLost = Math.log10(worst);
      if (minPivot / maxEntry < minRatio) minRatio = minPivot / maxEntry;
      if (i < n - 1) {
        const mn = sizes[i + 1], oc = offC[i];
        for (let c = 0; c < mn; c++) {
          for (let r = 0; r < m; r++) {
            tr[r] = Cr[oc + r * mn + c];
            ti[r] = Ci[oc + r * mn + c];
          }
          cluSolve(lr, li, o, piv, offX[i], m, tr, ti, 0);
          for (let r = 0; r < m; r++) {
            cr[oc + r * mn + c] = tr[r];
            ci[oc + r * mn + c] = ti[r];
          }
        }
      }
    }
    this.digitsLost = Math.log10(worst);
    this.minPivotRatio = minRatio;
    this.factored = true;
  }

  /** As BlockTridiagonal.cancellation(), read back from the last factor(). */
  cancellation() {
    if (!this.factored && !(this.singularBlock >= 0)) throw new Error('ComplexBlockTridiagonal: call factor() before cancellation()');
    return { digits: this.digitsLost, block: this.worstBlock };
  }

  /** Solve for (re, im) right-hand sides; results written to outRe/outIm. */
  solve(bRe, bIm, outRe, outIm) {
    const { n, Ar, Ai, _lr: lr, _li: li, _cr: cr, _ci: ci, _piv: piv, _yr: yr, _yi: yi } = this;
    const { sizes, offA, offB, offC, offX } = this;
    for (let i = 0; i < n; i++) {
      const m = sizes[i], v = offX[i];
      if (m === 0) continue;
      const mp = i > 0 ? sizes[i - 1] : 0, oa = offA[i], vp = v - mp;
      for (let r = 0; r < m; r++) {
        let sr = bRe[v + r], si = bIm[v + r];
        for (let k = 0; k < mp; k++) {
          const ar = Ar[oa + r * mp + k], ai = Ai[oa + r * mp + k];
          sr -= ar * yr[vp + k] - ai * yi[vp + k];
          si -= ar * yi[vp + k] + ai * yr[vp + k];
        }
        yr[v + r] = sr;
        yi[v + r] = si;
      }
      cluSolve(lr, li, offB[i], piv, v, m, yr, yi, v);
    }
    for (let i = n - 1; i >= 0; i--) {
      const m = sizes[i], v = offX[i];
      const mn = i < n - 1 ? sizes[i + 1] : 0, oc = offC[i], vn = v + m;
      for (let r = 0; r < m; r++) {
        let sr = yr[v + r], si = yi[v + r];
        for (let k = 0; k < mn; k++) {
          const pr = cr[oc + r * mn + k], pi = ci[oc + r * mn + k];
          const xr = outRe[vn + k], xi = outIm[vn + k];
          sr -= pr * xr - pi * xi;
          si -= pr * xi + pi * xr;
        }
        outRe[v + r] = sr;
        outIm[v + r] = si;
      }
    }
  }

  /** Solve the algebraic transpose Tᵀ x = b; results written to outRe/outIm (allocated if omitted). */
  solveT(bRe, bIm, outRe = new Float64Array(this.size), outIm = new Float64Array(this.size)) {
    const { n, Ar, Ai, _lr: lr, _li: li, _cr: cr, _ci: ci, _piv: piv, _yr: yr, _yi: yi } = this;
    const { sizes, offA, offB, offC, offX } = this;
    for (let i = 0; i < n; i++) {
      const m = sizes[i], v = offX[i];
      if (m === 0) continue;
      const mp = i > 0 ? sizes[i - 1] : 0, op = i > 0 ? offC[i - 1] : 0, vp = v - mp;
      for (let r = 0; r < m; r++) {
        let sr = bRe[v + r], si = bIm[v + r];
        for (let k = 0; k < mp; k++) {
          const pr = cr[op + k * m + r], pi = ci[op + k * m + r];
          sr -= pr * yr[vp + k] - pi * yi[vp + k];
          si -= pr * yi[vp + k] + pi * yr[vp + k];
        }
        yr[v + r] = sr;
        yi[v + r] = si;
      }
    }
    for (let i = n - 1; i >= 0; i--) {
      const m = sizes[i], v = offX[i];
      if (m === 0) continue;
      const mn = i < n - 1 ? sizes[i + 1] : 0, oa = i < n - 1 ? offA[i + 1] : 0, vn = v + m;
      for (let r = 0; r < m; r++) {
        let sr = yr[v + r], si = yi[v + r];
        for (let k = 0; k < mn; k++) {
          const ar = Ar[oa + k * m + r], ai = Ai[oa + k * m + r];
          const xr = outRe[vn + k], xi = outIm[vn + k];
          sr -= ar * xr - ai * xi;
          si -= ar * xi + ai * xr;
        }
        outRe[v + r] = sr;
        outIm[v + r] = si;
      }
      cluSolveT(lr, li, offB[i], piv, v, m, outRe, outIm, v);
    }
    return [outRe, outIm];
  }

  /** Solve the conjugate transpose Tᴴ x = b; results written to outRe/outIm (allocated if omitted). */
  solveH(bRe, bIm, outRe = new Float64Array(this.size), outIm = new Float64Array(this.size)) {
    const N = this.size;
    const nIm = new Float64Array(N);
    for (let j = 0; j < N; j++) nIm[j] = -bIm[j];
    this.solveT(bRe, nIm, outRe, outIm);
    for (let j = 0; j < N; j++) outIm[j] = -outIm[j];
    return [outRe, outIm];
  }
}

// (vr, vi)[at] = (xr + i·xi) / (dr + i·di), by Smith's method.
function divide(xr, xi, dr, di, vr, vi, at) {
  if (Math.abs(dr) >= Math.abs(di)) {
    const q = di / dr, den = dr + di * q;
    vr[at] = (xr + xi * q) / den;
    vi[at] = (xi - xr * q) / den;
  } else {
    const q = dr / di, den = di + dr * q;
    vr[at] = (xr * q + xi) / den;
    vi[at] = (xi * q - xr) / den;
  }
}

function cluSolve(ar, ai, o, piv, p, m, vr, vi, s) {
  for (let k = 0; k < m; k++) {
    const j = piv[p + k];
    if (j !== k) {
      let t = vr[s + k];
      vr[s + k] = vr[s + j];
      vr[s + j] = t;
      t = vi[s + k];
      vi[s + k] = vi[s + j];
      vi[s + j] = t;
    }
  }
  for (let r = 1; r < m; r++) {
    let xr = vr[s + r], xi = vi[s + r];
    for (let c = 0; c < r; c++) {
      const lr = ar[o + r * m + c], li = ai[o + r * m + c];
      xr -= lr * vr[s + c] - li * vi[s + c];
      xi -= lr * vi[s + c] + li * vr[s + c];
    }
    vr[s + r] = xr;
    vi[s + r] = xi;
  }
  for (let r = m - 1; r >= 0; r--) {
    let xr = vr[s + r], xi = vi[s + r];
    for (let c = r + 1; c < m; c++) {
      const ur = ar[o + r * m + c], ui = ai[o + r * m + c];
      xr -= ur * vr[s + c] - ui * vi[s + c];
      xi -= ur * vi[s + c] + ui * vr[s + c];
    }
    divide(xr, xi, ar[o + r * m + r], ai[o + r * m + r], vr, vi, s + r);
  }
}

function cluSolveT(ar, ai, o, piv, p, m, vr, vi, s) {
  for (let r = 0; r < m; r++) {
    let xr = vr[s + r], xi = vi[s + r];
    for (let c = 0; c < r; c++) {
      const ur = ar[o + c * m + r], ui = ai[o + c * m + r];
      xr -= ur * vr[s + c] - ui * vi[s + c];
      xi -= ur * vi[s + c] + ui * vr[s + c];
    }
    divide(xr, xi, ar[o + r * m + r], ai[o + r * m + r], vr, vi, s + r);
  }
  for (let r = m - 2; r >= 0; r--) {
    let xr = vr[s + r], xi = vi[s + r];
    for (let c = r + 1; c < m; c++) {
      const lr = ar[o + c * m + r], li = ai[o + c * m + r];
      xr -= lr * vr[s + c] - li * vi[s + c];
      xi -= lr * vi[s + c] + li * vr[s + c];
    }
    vr[s + r] = xr;
    vi[s + r] = xi;
  }
  for (let k = m - 1; k >= 0; k--) {
    const j = piv[p + k];
    if (j !== k) {
      let t = vr[s + k];
      vr[s + k] = vr[s + j];
      vr[s + j] = t;
      t = vi[s + k];
      vi[s + k] = vi[s + j];
      vi[s + j] = t;
    }
  }
}
