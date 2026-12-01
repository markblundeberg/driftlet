// Internal factor storage for the bordered operator.
//
// Layout(sizes, size, promoted) orders the compact slots for factoring: the interior slots not
// promoted, node by node, then the border (terminals, laws' y) and then the promoted slots, in
// promotion order. dest(row, col) is where entry (row, col) of the physical operator lives in a
// Border's flat store, which holds [A's sub, diagonal and super blocks | B | C | D]: B is
// column-major (h columns of n), C and D are row-major. The physical operator keeps its own
// ordering; a layout is a symmetric permutation of it.
//
// Border(layout, complex) owns, for one layout, the store (re, and im only for a complex
// operator), its low words for compensated expansion, the block-tridiagonal LU of A (whose A, B, C
// are views into the store), W = A⁻¹B, the Schur complement's LU and the solve buffers. It is made
// once and refilled by every expansion: factor, factorBorder, solve and solveReverse allocate
// nothing. A real Border solves the real and imaginary parts of a right-hand side one after the
// other with its real LU.
//
// factorBorder() forms S = D − C·W with, beside it, the magnitudes |D| + Σ|C·W| it is formed from,
// so the Schur LU's digitsLost sees the cancellation of the subtraction itself (a floating chain's
// promoted level cancels to rounding there). schurDigits is that LU's digitsLost (0 without border).
// logDeterminant uses the retained interior and Schur pivots, correcting for row equilibration
// and LU row exchanges. A static replacement pivot invalidates this determinant estimate.
import { BlockTridiagonal, ComplexBlockTridiagonal, blockLayout, modulus } from './kernels/blockTridiagonal.js';

export class Layout {
  constructor(sizes, size, promoted) {
    this.size = size;
    this.promoted = Int32Array.from(promoted);
    this.index = new Int32Array(size);
    this.order = new Int32Array(size);
    this.node = new Int32Array(size);
    const isPromoted = new Uint8Array(size);
    for (const slot of promoted) isPromoted[slot] = 1;
    const widths = Int32Array.from(sizes);
    let k = 0, n = 0;
    for (let j = 0; j < sizes.length; j++) {
      for (let c = 0; c < sizes[j]; c++, k++) {
        if (isPromoted[k]) widths[j]--;
        else {
          this.node[n] = j;
          this.order[n++] = k;
        }
      }
    }
    this.n = n;
    this.h = size - n;
    for (; k < size; k++) this.order[n++] = k;
    for (const slot of promoted) this.order[n++] = slot;
    for (let i = 0; i < size; i++) this.index[this.order[i]] = i;
    this.widths = widths;
    this.blocks = blockLayout(widths.length, widths);
    const b = this.blocks, nodes = widths.length, h = this.h;
    this.kA = 0;
    this.kB = b.offA[nodes];
    this.kC = this.kB + b.offB[nodes];
    this.bB = this.kC + b.offC[nodes];
    this.bC = this.bB + h * n;
    this.bD = this.bC + h * n;
    this.total = this.bD + h * h;
  }

  /** Offset in a Border's store of physical entry (row, col). */
  dest(row, col) {
    const r = this.index[row], c = this.index[col], { n, h, blocks } = this;
    if (r >= n) return c >= n ? this.bD + (r - n) * h + c - n : this.bC + (r - n) * n + c;
    if (c >= n) return this.bB + (c - n) * n + r;
    const i = this.node[r], j = this.node[c];
    const base = i === j ? this.kB + blocks.offB[i] : i > j ? this.kA + blocks.offA[i] : this.kC + blocks.offC[i];
    return base + (r - blocks.offX[i]) * blocks.sizes[j] + c - blocks.offX[j];
  }
}

function part(store, from, to) {
  return store ? store.subarray(from, to) : null;
}

// A power of two near 1/v (v > 0, finite), within the normal range: an exact scaling, so the
// equilibrated entries carry no rounding of their own (and 1e-320's row does not scale to ∞).
// (Math.log2 may be an ulp off at a boundary, which moves the power by one: still exact.) The
// powers come from a table made once by doubling, which is exact; BigInt bit tricks allocate.
const POWERS = new Float64Array(2046); // POWERS[k + 1022] = 2^k, k in [-1022, 1023]
POWERS[1022] = 1;
for (let k = 1; k <= 1023; k++) POWERS[1022 + k] = 2 * POWERS[1021 + k];
for (let k = 1; k <= 1022; k++) POWERS[1022 - k] = 0.5 * POWERS[1023 - k];
export function inversePower(v) {
  const k = Math.max(-1022, Math.min(1023, -Math.floor(Math.log2(v))));
  return POWERS[k + 1022];
}

export class Border {
  constructor(layout, complex) {
    const L = layout, { n, h } = L;
    this.layout = L;
    this.complex = complex;
    this.n = n;
    this.h = h;
    this.order = L.order;
    this.re = new Float64Array(L.total);
    this.reLo = new Float64Array(L.total);
    this.im = complex ? new Float64Array(L.total) : null;
    this.imLo = complex ? new Float64Array(L.total) : null;
    const { re, im } = this, nodes = L.widths.length;
    if (complex) {
      this.A = new ComplexBlockTridiagonal(this, nodes, L.widths, {
        Ar: re.subarray(L.kA, L.kB), Ai: im.subarray(L.kA, L.kB),
        Br: re.subarray(L.kB, L.kC), Bi: im.subarray(L.kB, L.kC),
        Cr: re.subarray(L.kC, L.bB), Ci: im.subarray(L.kC, L.bB),
      });
    } else {
      this.A = new BlockTridiagonal(this, nodes, L.widths, {
        A: re.subarray(L.kA, L.kB), B: re.subarray(L.kB, L.kC), C: re.subarray(L.kC, L.bB),
      });
      // as 1.x does: static pivots (a pivot of rounding perturbed, not thrown on) with the
      // reverse sweep, which then runs wherever the left one loses a column
      this.A.staticPivots = true;
      this.A.bothWays = true;
    }
    this.B = { re: re.subarray(L.bB, L.bC), im: part(im, L.bB, L.bC) };
    this.C = { re: re.subarray(L.bC, L.bD), im: part(im, L.bC, L.bD) };
    this.D = { re: re.subarray(L.bD, L.total), im: part(im, L.bD, L.total) };
    this.W = { re: new Float64Array(n * h), im: complex ? new Float64Array(n * h) : null };
    // one view per border column, made once (a subarray is an allocation)
    const columns = (a, length) => Array.from({ length: h }, (_, j) => a.subarray(j * length, (j + 1) * length));
    this.columns = {
      Wr: columns(this.W.re, n), Wi: complex ? columns(this.W.im, n) : null,
      Br: columns(this.B.re, n), Bi: complex ? columns(this.B.im, n) : null,
    };
    this.inner = { re: new Float64Array(n), im: complex ? new Float64Array(n) : null };
    this.outer = { re: new Float64Array(h), im: complex ? new Float64Array(h) : null };
    if (h) {
      this.schur = complex ? new ComplexBlockTridiagonal(this, 1, h) : new BlockTridiagonal(this, 1, h);
      this.schur.Bmag = new Float64Array(h * h);
    }
    this.schurDigits = 0;
  }

  /** Zero the store and its low words before an expansion. */
  clear() {
    this.re.fill(0);
    this.reLo.fill(0);
    if (this.complex) {
      this.im.fill(0);
      this.imLo.fill(0);
    }
  }

  /** Round each compensated entry once: store = store + low word. Refuses a non-finite entry. */
  fold() {
    const { re, reLo, im, imLo } = this;
    let finite = true;
    for (let k = 0; k < re.length; k++) {
      const v = (re[k] += reLo[k]);
      if (v - v !== 0) finite = false;
    }
    if (im) {
      for (let k = 0; k < im.length; k++) {
        const v = (im[k] += imLo[k]);
        if (v - v !== 0) finite = false;
      }
    }
    if (!finite) throw new RangeError('operator: nonfinite expanded entry (the terms overflow)');
  }

  /**
   * Row equilibration: each stored row divided by its largest entry (|re| for a real store, the
   * modulus for a complex one), for the factorization only; scale[physical row] gets the factor.
   */
  equilibrate(scale) {
    if (!this.im) return this.equilibrateReal(scale);
    const L = this.layout, b = L.blocks, nodes = L.widths.length, { n, h, re, im, order } = this;
    const big = (this.rowBig ??= new Float64Array(L.size));
    // (two passes over the store, row by row, in straight loops: no closures, no calls per row)
    for (let pass = 0; pass < 2; pass++) {
      if (pass === 0) big.fill(0);
      for (let i = 0; i < nodes; i++) {
        const m = b.sizes[i];
        if (m === 0) continue;
        const wa = (b.offA[i + 1] - b.offA[i]) / m, wc = (b.offC[i + 1] - b.offC[i]) / m;
        for (let r = 0; r < m; r++) {
          const row = b.offX[i] + r;
          let v = big[row];
          for (let seg = 0; seg < 3; seg++) {
            const from = seg === 0 ? L.kA + b.offA[i] + r * wa : seg === 1 ? L.kB + b.offB[i] + r * m : L.kC + b.offC[i] + r * wc;
            const to = from + (seg === 0 ? wa : seg === 1 ? m : wc);
            if (pass === 0) {
              for (let k = from; k < to; k++) {
                const e = im ? modulus(re[k], im[k]) : Math.abs(re[k]);
                if (e > v) v = e;
              }
            } else {
              for (let k = from; k < to; k++) re[k] *= v;
              if (im) for (let k = from; k < to; k++) im[k] *= v;
            }
          }
          if (pass === 0) big[row] = v;
        }
      }
      for (let j = 0; j < h; j++) {
        const col = L.bB + j * n;
        for (let k = 0; k < n; k++) {
          if (pass === 0) {
            const e = im ? modulus(re[col + k], im[col + k]) : Math.abs(re[col + k]);
            if (e > big[k]) big[k] = e;
          } else {
            re[col + k] *= big[k];
            if (im) im[col + k] *= big[k];
          }
        }
      }
      for (let j = 0; j < h; j++) {
        const row = n + j;
        for (let part = 0; part < 2; part++) {
          const from = part ? L.bD + j * h : L.bC + j * n, to = part ? L.bD + (j + 1) * h : L.bC + (j + 1) * n;
          for (let k = from; k < to; k++) {
            if (pass === 0) {
              const e = im ? modulus(re[k], im[k]) : Math.abs(re[k]);
              if (e > big[row]) big[row] = e;
            } else {
              re[k] *= big[row];
              if (im) im[k] *= big[row];
            }
          }
        }
      }
      if (pass === 0) for (let f = 0; f < L.size; f++) big[f] = big[f] > 0 && big[f] < Infinity ? inversePower(big[f]) : 1;
    }
    for (let f = 0; f < L.size; f++) scale[order[f]] = big[f];
  }

  // The same for a real store, each row's three blocks in one straight run: its largest |entry| (a
  // maximum, whatever order the entries are read in; the store is finite, fold saw to that), then each
  // entry times the row's power of two (exact). (The general form's per-entry branches made it 4% of
  // the CV's time.)
  equilibrateReal(scale) {
    const L = this.layout, b = L.blocks, nodes = L.widths.length, { n, h, re, order } = this;
    const big = (this.rowBig ??= new Float64Array(L.size));
    const { sizes, offA, offB, offC, offX } = b, kA = L.kA, kB = L.kB, kC = L.kC, bB = L.bB, bC = L.bC, bD = L.bD;
    for (let i = 0; i < nodes; i++) {
      const m = sizes[i];
      if (m === 0) continue;
      const wa = (offA[i + 1] - offA[i]) / m, wc = (offC[i + 1] - offC[i]) / m;
      const a0 = kA + offA[i], b0 = kB + offB[i], c0 = kC + offC[i], x0 = offX[i];
      for (let r = 0; r < m; r++) {
        let v = 0;
        for (let k = a0 + r * wa, end = k + wa; k < end; k++) { const e = Math.abs(re[k]); if (e > v) v = e; }
        for (let k = b0 + r * m, end = k + m; k < end; k++) { const e = Math.abs(re[k]); if (e > v) v = e; }
        for (let k = c0 + r * wc, end = k + wc; k < end; k++) { const e = Math.abs(re[k]); if (e > v) v = e; }
        big[x0 + r] = v;
      }
    }
    for (let j = 0; j < h; j++) {
      for (let k = 0, col = bB + j * n; k < n; k++) { const e = Math.abs(re[col + k]); if (e > big[k]) big[k] = e; }
    }
    for (let j = 0; j < h; j++) {
      let v = 0;
      for (let k = bC + j * n, end = k + n; k < end; k++) { const e = Math.abs(re[k]); if (e > v) v = e; }
      for (let k = bD + j * h, end = k + h; k < end; k++) { const e = Math.abs(re[k]); if (e > v) v = e; }
      big[n + j] = v;
    }
    for (let f = 0; f < L.size; f++) { const v = big[f]; big[f] = v > 0 && v < Infinity ? inversePower(v) : 1; }
    for (let i = 0; i < nodes; i++) {
      const m = sizes[i];
      if (m === 0) continue;
      const wa = (offA[i + 1] - offA[i]) / m, wc = (offC[i + 1] - offC[i]) / m;
      const a0 = kA + offA[i], b0 = kB + offB[i], c0 = kC + offC[i], x0 = offX[i];
      for (let r = 0; r < m; r++) {
        const v = big[x0 + r];
        for (let k = a0 + r * wa, end = k + wa; k < end; k++) re[k] *= v;
        for (let k = b0 + r * m, end = k + m; k < end; k++) re[k] *= v;
        for (let k = c0 + r * wc, end = k + wc; k < end; k++) re[k] *= v;
      }
    }
    for (let j = 0; j < h; j++) {
      for (let k = 0, col = bB + j * n; k < n; k++) re[col + k] *= big[k];
    }
    for (let j = 0; j < h; j++) {
      const v = big[n + j];
      for (let k = bC + j * n, end = k + n; k < end; k++) re[k] *= v;
      for (let k = bD + j * h, end = k + h; k < end; k++) re[k] *= v;
    }
    for (let f = 0; f < L.size; f++) scale[order[f]] = big[f];
  }

  logDeterminant(rowScale) {
    let logAbs = 0, phase = 0, odd = false;
    for (const k of rowScale) logAbs -= Math.log(k);
    for (const factor of [this.A, this.schur]) {
      if (!factor) continue;
      const lu = factor.fromRight ? factor._rev : factor;
      if (lu.perturbedPivots) return null;
      const re = lu._lu ?? lu._lr, im = lu._li;
      for (let i = 0; i < lu.n; i++) {
        const m = lu.sizes[i];
        for (let k = 0; k < m; k++) {
          const j = lu.offB[i] + k * (m + 1), a = re[j], b = im?.[j] ?? 0;
          logAbs += Math.log(Math.hypot(a, b));
          phase += Math.atan2(b, a);
          if (lu._piv[lu.offX[i] + k] !== k) odd = !odd;
        }
      }
    }
    if (!Number.isFinite(logAbs) || !Number.isFinite(phase)) return null;
    if (odd) phase += Math.PI;
    phase -= 2 * Math.PI * Math.round(phase / (2 * Math.PI));
    return { logAbs, phase };
  }

  factorBorder() {
    const { n, h, A, B, C, D, W, complex } = this;
    this.schurDigits = 0;
    if (!h) return;
    // One column of W = A⁻¹B at a time; S = D − C·W with the magnitudes it is formed from.
    const S = this.schur, mag = S.Bmag, sr = complex ? S.Br : S.B, si = complex ? S.Bi : null;
    const views = this.columns;
    for (let j = 0; j < h; j++) {
      const wr = views.Wr[j];
      wr.set(views.Br[j]);
      if (complex) {
        const wi = views.Wi[j];
        wi.set(views.Bi[j]);
        A.solve(wr, wi, wr, wi);
      } else A.solve(wr, wr);
    }
    for (let i = 0; i < h; i++) {
      for (let j = 0; j < h; j++) {
        const at = i * h + j, row = i * n, col = j * n;
        let re = D.re[at], m = Math.abs(re);
        if (!complex) {
          for (let k = 0; k < n; k++) {
            const t = C.re[row + k] * W.re[col + k];
            re -= t;
            m += Math.abs(t);
          }
          sr[at] = re;
        } else {
          let im = D.im[at];
          m += Math.abs(im);
          for (let k = 0; k < n; k++) {
            const cr = C.re[row + k], ci = C.im[row + k], wr = W.re[col + k], wi = W.im[col + k];
            const tr = cr * wr - ci * wi, ti = cr * wi + ci * wr;
            re -= tr;
            im -= ti;
            m += Math.abs(tr) + Math.abs(ti);
          }
          sr[at] = re;
          si[at] = im;
        }
        mag[at] = m;
      }
    }
    S.factor();
    this.schurDigits = S.digitsLost;
  }

  /** The physical slot of the interior unknown with the largest Σ_j |W_jk| (−1 without border). */
  largestW() {
    const { n, h, W, order } = this;
    let best = -1, size = -1;
    for (let k = 0; k < n; k++) {
      let s = 0;
      for (let j = 0; j < h; j++) s += Math.abs(W.re[j * n + k]) + (W.im ? Math.abs(W.im[j * n + k]) : 0);
      if (s > size) {
        size = s;
        best = k;
      }
    }
    return best < 0 ? -1 : order[best];
  }

  // x = K⁻¹ rhs for one real component (src, dst Float64Arrays in physical order; may alias).
  _solveReal(src, dst) {
    const { n, h, C, W, order } = this, inner = this.inner.re, outer = this.outer.re;
    for (let k = 0; k < n; k++) inner[k] = src[order[k]];
    this.A.solve(inner, inner);
    for (let j = 0; j < h; j++) {
      let s = src[order[n + j]];
      const row = j * n;
      for (let k = 0; k < n; k++) s -= C.re[row + k] * inner[k];
      outer[j] = s;
    }
    if (h) this.schur.solve(outer, outer);
    for (let j = 0; j < h; j++) {
      const y = outer[j], col = j * n;
      if (y !== 0) for (let k = 0; k < n; k++) inner[k] -= W.re[col + k] * y;
      dst[order[n + j]] = y;
    }
    for (let k = 0; k < n; k++) dst[order[k]] = inner[k];
  }

  // x = K⁻ᵀ rhs for one real component.
  _solveRealT(src, dst) {
    const { n, h, C, W, order } = this, inner = this.inner.re, outer = this.outer.re;
    // y = S⁻ᵀ (rhs_border − Wᵀ rhs_interior)
    for (let j = 0; j < h; j++) {
      let s = src[order[n + j]];
      const col = j * n;
      for (let k = 0; k < n; k++) s -= W.re[col + k] * src[order[k]];
      outer[j] = s;
    }
    if (h) this.schur.solveT(outer, outer);
    // x = A⁻ᵀ (rhs_interior − Cᵀ y)
    for (let k = 0; k < n; k++) inner[k] = src[order[k]];
    for (let j = 0; j < h; j++) {
      const y = outer[j], row = j * n;
      if (y !== 0) for (let k = 0; k < n; k++) inner[k] -= C.re[row + k] * y;
    }
    this.A.solveT(inner, inner);
    for (let k = 0; k < n; k++) dst[order[k]] = inner[k];
    for (let j = 0; j < h; j++) dst[order[n + j]] = outer[j];
  }

  /** out = K⁻¹ rhs; rhs and out are {re, im} in physical order. imaginary: rhs.im is present. */
  solve(rhs, out, imaginary) {
    if (!this.complex) {
      this._solveReal(rhs.re, out.re);
      if (imaginary) this._solveReal(rhs.im, out.im);
      return;
    }
    const { n, h, C, W, order, inner, outer } = this;
    for (let k = 0; k < n; k++) {
      inner.re[k] = rhs.re[order[k]];
      inner.im[k] = rhs.im[order[k]];
    }
    this.A.solve(inner.re, inner.im, inner.re, inner.im);
    for (let j = 0; j < h; j++) {
      let re = rhs.re[order[n + j]], im = rhs.im[order[n + j]];
      for (let k = 0; k < n; k++) {
        const cr = C.re[j * n + k], ci = C.im[j * n + k];
        re -= cr * inner.re[k] - ci * inner.im[k];
        im -= cr * inner.im[k] + ci * inner.re[k];
      }
      outer.re[j] = re;
      outer.im[j] = im;
    }
    if (h) this.schur.solve(outer.re, outer.im, outer.re, outer.im);
    for (let j = 0; j < h; j++) {
      out.re[order[n + j]] = outer.re[j];
      out.im[order[n + j]] = outer.im[j];
      for (let k = 0; k < n; k++) {
        const wr = W.re[j * n + k], wi = W.im[j * n + k];
        inner.re[k] -= wr * outer.re[j] - wi * outer.im[j];
        inner.im[k] -= wr * outer.im[j] + wi * outer.re[j];
      }
    }
    for (let k = 0; k < n; k++) {
      out.re[order[k]] = inner.re[k];
      out.im[order[k]] = inner.im[k];
    }
  }

  /**
   * out = K⁻ᵀ rhs, or K⁻ᴴ rhs with conjugate. Conjugating the RHS and result gives the Hermitian
   * solve from the algebraic transpose, reusing both LUs and their workspace.
   */
  solveReverse(rhs, out, conjugate, imaginary) {
    if (!this.complex) {
      // (a real K: Kᴴ = Kᵀ, and the two parts solve apart)
      this._solveRealT(rhs.re, out.re);
      if (imaginary) this._solveRealT(rhs.im, out.im);
      return;
    }
    const { n, h, C, W, order, inner, outer } = this;
    const sign = conjugate ? -1 : 1;
    // y = S⁻ᵀ (rhs_border − Wᵀ rhs_interior), conjugated throughout for H
    for (let j = 0; j < h; j++) {
      let re = rhs.re[order[n + j]], im = sign * rhs.im[order[n + j]];
      for (let k = 0; k < n; k++) {
        const wr = W.re[j * n + k], wi = W.im[j * n + k];
        const vr = rhs.re[order[k]], vi = sign * rhs.im[order[k]];
        re -= wr * vr - wi * vi;
        im -= wr * vi + wi * vr;
      }
      outer.re[j] = re;
      outer.im[j] = im;
    }
    if (h) this.schur.solveT(outer.re, outer.im, outer.re, outer.im);
    // x = A⁻ᵀ (rhs_interior − Cᵀ y)
    for (let k = 0; k < n; k++) {
      let re = rhs.re[order[k]], im = sign * rhs.im[order[k]];
      for (let j = 0; j < h; j++) {
        const cr = C.re[j * n + k], ci = C.im[j * n + k];
        re -= cr * outer.re[j] - ci * outer.im[j];
        im -= cr * outer.im[j] + ci * outer.re[j];
      }
      inner.re[k] = re;
      inner.im[k] = im;
    }
    this.A.solveT(inner.re, inner.im, inner.re, inner.im);
    for (let k = 0; k < n; k++) {
      out.re[order[k]] = inner.re[k];
      out.im[order[k]] = sign * inner.im[k];
    }
    for (let j = 0; j < h; j++) {
      out.re[order[n + j]] = outer.re[j];
      out.im[order[n + j]] = sign * outer.im[j];
    }
  }
}
