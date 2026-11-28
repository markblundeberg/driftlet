// Internal factor storage. Given a compact ordering and promoted coordinates,
// allocate [A B; C D] in factor order. B is column-major; C and D are row-major.
// A and the dense Schur LU are owned by this split. Its solve gathers and
// scatters through the same permutation. The physical operator stays in its
// original ordering, including when every interior coordinate is promoted.
import { BlockTridiagonal, ComplexBlockTridiagonal } from './kernels/blockTridiagonal.js';

export function pair(length) {
  return { re: new Float64Array(length), im: new Float64Array(length) };
}

function solveLU(lu, complex, rhs, out, imaginary) {
  if (complex) lu.solve(rhs.re, rhs.im, out.re, out.im);
  else {
    lu.solve(rhs.re, out.re);
    if (imaginary) lu.solve(rhs.im, out.im);
    else out.im.fill(0);
  }
}

// Solve an algebraic transpose in place. Conjugating the RHS and result
// gives the Hermitian solve while reusing both the LU and its workspace.
function solveReverse(lu, complex, v, conjugate, imaginary) {
  if (!complex) {
    lu.solveT(v.re, v.re);
    if (imaginary) lu.solveT(v.im, v.im);
    else v.im.fill(0);
    return;
  }
  if (conjugate) for (let k = 0; k < v.im.length; k++) v.im[k] = -v.im[k];
  lu.solveT(v.re, v.im, v.re, v.im);
  if (conjugate) for (let k = 0; k < v.im.length; k++) v.im[k] = -v.im[k];
}

export class Border {
  constructor(sizes, size, promoted, complex) {
    const Kernel = complex ? ComplexBlockTridiagonal : BlockTridiagonal;
    this.complex = complex;
    this.index = new Int32Array(size);
    this.order = new Int32Array(size);
    this.node = new Int32Array(size);
    const widths = Int32Array.from(sizes);
    let k = 0, n = 0;
    for (let j = 0; j < sizes.length; j++) {
      for (let c = 0; c < sizes[j]; c++, k++) {
        if (promoted.has(k)) widths[j]--;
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
    this.A = new Kernel(this, widths.length, widths);
    this.A.bothWays = !complex;
    this.B = pair(this.h * this.n);
    this.C = pair(this.h * this.n);
    this.D = pair(this.h * this.h);
  }

  add(row, col, re, im) {
    const r = this.index[row], c = this.index[col];
    const { n, h, A } = this;
    let block, offset;
    if (r >= n) {
      block = c >= n ? this.D : this.C;
      offset = c >= n ? (r - n) * h + c - n : (r - n) * n + c;
    } else if (c >= n) {
      block = this.B;
      offset = (c - n) * n + r;
    } else {
      const i = this.node[r], j = this.node[c];
      const base = i === j ? A.offB[i] : i > j ? A.offA[i] : A.offC[i];
      offset = base + (r - A.offX[i]) * A.sizes[j] + c - A.offX[j];
      if (this.complex) {
        (i === j ? A.Br : i > j ? A.Ar : A.Cr)[offset] += re;
        (i === j ? A.Bi : i > j ? A.Ai : A.Ci)[offset] += im;
      } else {
        (i === j ? A.B : i > j ? A.A : A.C)[offset] += re;
      }
      return;
    }
    block.re[offset] += re;
    block.im[offset] += im;
  }

  factorBorder() {
    const { n, h, A, B, C, D, complex } = this;
    this.inner = pair(n);
    this.outer = pair(h);
    if (!h) return;
    // One column of W = A^-1 B at a time. The Schur matrix is a single
    // pivoted block, so the same real/complex pivot rules cover the border.
    const Kernel = complex ? ComplexBlockTridiagonal : BlockTridiagonal;
    const S = this.schur = new Kernel(this, 1, h);
    const sr = complex ? S.Br : S.B;
    sr.set(D.re);
    if (complex) S.Bi.set(D.im);
    this.W = pair(n * h);
    for (let j = 0; j < h; j++) {
      const col = j * n;
      this.inner.re.set(B.re.subarray(col, col + n));
      this.inner.im.set(B.im.subarray(col, col + n));
      solveLU(A, complex, this.inner, this.inner, complex);
      this.W.re.set(this.inner.re, col);
      this.W.im.set(this.inner.im, col);
      for (let i = 0; i < h; i++) {
        let re = sr[i * h + j], im = D.im[i * h + j];
        for (let k = 0; k < n; k++) {
          const cr = C.re[i * n + k], ci = C.im[i * n + k];
          const wr = this.inner.re[k], wi = this.inner.im[k];
          re -= cr * wr - ci * wi;
          im -= cr * wi + ci * wr;
        }
        sr[i * h + j] = re;
        if (complex) S.Bi[i * h + j] = im;
      }
    }
    S.factor();
  }

  solveReverse(rhs, out, conjugate, imaginary) {
    const { n, h, inner, outer, C, W, order, complex } = this;
    const sign = conjugate ? -1 : 1;
    // y = S^-H (rhs_border - W^H rhs_interior).
    for (let j = 0; j < h; j++) {
      let re = rhs.re[order[n + j]], im = rhs.im[order[n + j]];
      for (let k = 0; k < n; k++) {
        const wr = W.re[j * n + k], wi = sign * W.im[j * n + k];
        re -= wr * rhs.re[order[k]] - wi * rhs.im[order[k]];
        im -= wr * rhs.im[order[k]] + wi * rhs.re[order[k]];
      }
      outer.re[j] = re;
      outer.im[j] = im;
    }
    if (h) solveReverse(this.schur, complex, outer, conjugate, imaginary);
    // x = A^-H (rhs_interior - C^H y).
    for (let k = 0; k < n; k++) {
      let re = rhs.re[order[k]], im = rhs.im[order[k]];
      for (let j = 0; j < h; j++) {
        const cr = C.re[j * n + k], ci = sign * C.im[j * n + k];
        re -= cr * outer.re[j] - ci * outer.im[j];
        im -= cr * outer.im[j] + ci * outer.re[j];
      }
      inner.re[k] = re;
      inner.im[k] = im;
    }
    solveReverse(this.A, complex, inner, conjugate, imaginary);
    for (let k = 0; k < n; k++) {
      out.re[order[k]] = inner.re[k];
      out.im[order[k]] = inner.im[k];
    }
    for (let j = 0; j < h; j++) {
      out.re[order[n + j]] = outer.re[j];
      out.im[order[n + j]] = outer.im[j];
    }
  }

  solve(rhs, out, imaginary) {
    const { n, h, inner, outer, C, W, order } = this;
    for (let k = 0; k < n; k++) {
      inner.re[k] = rhs.re[order[k]];
      inner.im[k] = rhs.im[order[k]];
    }
    solveLU(this.A, this.complex, inner, inner, imaginary);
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
    if (h) solveLU(this.schur, this.complex, outer, outer, imaginary);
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
}
