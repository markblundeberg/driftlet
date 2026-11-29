// A bounded Arnoldi projection in preallocated split-complex work vectors. prepare(out)
// seeds the search, and apply(v, out) writes one action of an unchanged linear map. For
// real actions im is absent. The double modified Gram–Schmidt loop makes no allocations.
// The projection stores the action divided by a scale read from its first column.
// The optional real two-vector start can resolve multiple directions at a repeated rate.
import { realHessenbergEig, complexHessenbergEig } from './hessenberg.js';

export function norm(x) {
  const { re, im } = x;
  let max = 0;
  for (let i = 0; i < re.length; i++) max = Math.max(max, Math.abs(re[i]), im ? Math.abs(im[i]) : 0);
  if (!(max > 0) || !Number.isFinite(max)) return max;
  let sum = 0;
  for (let i = 0; i < re.length; i++) {
    const a = re[i] / max, b = im ? im[i] / max : 0;
    sum += a * a + b * b;
  }
  return max * Math.sqrt(sum);
}

export function vector(n, complex) {
  const re = new Float64Array(n);
  return complex ? { re, im: new Float64Array(n) } : { re };
}

// inner product uᴴv, or uᵀv when not conjugated
export function dot(u, v, out, conjugate) {
  let re = 0, im = 0;
  for (let i = 0; i < u.re.length; i++) {
    const a = u.re[i], b = (u.im?.[i] ?? 0) * (conjugate ? -1 : 1);
    const c = v.re[i], d = v.im?.[i] ?? 0;
    re += a * c - b * d;
    im += b * c + a * d;
  }
  out[0] = re;
  out[1] = im;
}

function axpy(out, u, a, b) {
  const { re, im } = out;
  for (let i = 0; i < re.length; i++) {
    const x = u.re[i], y = u.im?.[i] ?? 0;
    re[i] += a * x - b * y;
    if (im) im[i] += b * x + a * y;
  }
}

function divide(out, u, value) {
  for (let i = 0; i < out.re.length; i++) {
    out.re[i] = u.re[i] / value;
    if (out.im) out.im[i] = u.im[i] / value;
  }
}

// Similarity rotations reduce a real block projection to Hessenberg form.
// Keep the rotations so eigenvectors can be lifted in the original basis.
function blockEigen(H, k) {
  const R = H.slice(0, k).map(row => row.slice(0, k)), rotations = [];
  for (let j = 0; j + 2 < k; j++) {
    for (let i = k - 1; i > j + 1; i--) {
      const a = R[i - 1][j], b = R[i][j];
      if (b === 0) continue;
      const r = Math.hypot(a, b), c = a / r, s = b / r;
      for (let q = j; q < k; q++) {
        const x = R[i - 1][q], y = R[i][q];
        R[i - 1][q] = c * x + s * y;
        R[i][q] = c * y - s * x;
      }
      R[i][j] = 0;
      for (let q = 0; q < k; q++) {
        const x = R[q][i - 1], y = R[q][i];
        R[q][i - 1] = c * x + s * y;
        R[q][i] = c * y - s * x;
      }
      rotations.push({ i, c, s });
    }
  }
  const qr = realHessenbergEig(R, k);
  for (const { zr, zi } of qr.eigs) {
    for (let q = rotations.length - 1; q >= 0; q--) {
      const { i, c, s } = rotations[q];
      for (const v of [zr, zi]) {
        const x = v[i - 1], y = v[i];
        v[i - 1] = c * x - s * y;
        v[i] = s * x + c * y;
      }
    }
  }
  return qr;
}

export function arnoldi(n, m, complex, prepare, apply, trace, block = false) {
  const V = Array.from({ length: m }, () => vector(n, complex));
  const H = Array.from({ length: m }, () => new Float64Array(m));
  const I = complex ? Array.from({ length: m }, () => new Float64Array(m)) : null;
  const w = vector(n, complex), h = new Float64Array(2);
  prepare(V[0]);
  const initial = norm(V[0]);
  if (!(initial > 0 && Number.isFinite(initial))) throw new Error('the finite-mode starting vector vanished or overflowed');
  divide(V[0], V[0], initial);
  let filled = 1;
  if (block) {
    prepare(V[1], 1);
    for (let pass = 0; pass < 2; pass++) {
      dot(V[0], V[1], h, true);
      axpy(V[1], V[0], -h[0], -h[1]);
    }
    const next = norm(V[1]);
    if (next > 64 * Number.EPSILON * initial && Number.isFinite(next)) {
      divide(V[1], V[1], next);
      filled++;
    }
  }
  const tails = new Float64Array(m);
  let k = 0, scale = 0;
  trace?.({ phase: 'start' });
  for (; k < filled; k++) {
    apply(V[k], w);
    if (k === 0) {
      scale = norm(w);
      if (!(scale > 0 && Number.isFinite(scale))) throw new Error('the finite-mode action vanished or overflowed');
    }
    divide(w, w, scale);
    const before = norm(w);
    if (!Number.isFinite(before)) throw new Error('the scaled Krylov action overflowed');
    for (let pass = 0; pass < 2; pass++) {
      for (let j = 0; j < filled; j++) {
        dot(V[j], w, h, true);
        H[j][k] += h[0];
        if (I) I[j][k] += h[1];
        axpy(w, V[j], -h[0], -h[1]);
      }
    }
    const tail = norm(w);
    if (filled < m && tail > 64 * Number.EPSILON * before) {
      H[filled][k] = tail;
      divide(V[filled++], w, tail);
    } else tails[k] = tail;
  }
  trace?.({ phase: 'end', steps: k });
  const qr = I ? complexHessenbergEig(H, I, k) : block ? blockEigen(H, k) : realHessenbergEig(H, k);
  for (const eig of qr.eigs) {
    const { re, im, zr, zi } = eig;
    let defect = 0;
    for (let i = 0; i < k; i++) defect += tails[i] * Math.hypot(zr[i], zi[i]);
    for (let i = 0; i < k; i++) {
      let a = -re * zr[i] + im * zi[i], b = -re * zi[i] - im * zr[i];
      for (let j = Math.max(0, i - (block ? 2 : 1)); j < k; j++) {
        const hr = H[i][j], hi = I?.[i][j] ?? 0;
        a += hr * zr[j] - hi * zi[j];
        b += hr * zi[j] + hi * zr[j];
      }
      defect = Math.hypot(defect, a, b);
    }
    eig.defect = defect / Math.hypot(re, im);
  }
  return {
    ...qr, scale, steps: k, block,
    lift({ zr, zi }, out) {
      out.re.fill(0); out.im.fill(0);
      for (let j = 0; j < k; j++) axpy(out, V[j], zr[j], zi[j]);
    },
  };
}
