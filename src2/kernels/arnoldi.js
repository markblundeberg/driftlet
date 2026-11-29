// A bounded Arnoldi projection in preallocated split-complex work vectors. prepare(out)
// seeds the search, and apply(v, out) writes one action of an unchanged linear map. For
// real actions im is absent. The double modified Gram–Schmidt loop makes no allocations.
// The Hessenberg stores the action divided by a scale read from its first column.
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

export function arnoldi(n, m, complex, prepare, apply, trace) {
  const V = Array.from({ length: m }, () => vector(n, complex));
  const H = Array.from({ length: m }, () => new Float64Array(m));
  const I = complex ? Array.from({ length: m }, () => new Float64Array(m)) : null;
  const w = vector(n, complex), h = new Float64Array(2);
  prepare(V[0]);
  const initial = norm(V[0]);
  if (!(initial > 0 && Number.isFinite(initial))) throw new Error('the finite-mode starting vector vanished or overflowed');
  divide(V[0], V[0], initial);
  let k = 0, scale = 0, tail = 0;
  trace?.({ phase: 'start' });
  for (; k < m; k++) {
    apply(V[k], w);
    if (k === 0) {
      scale = norm(w);
      if (!(scale > 0 && Number.isFinite(scale))) throw new Error('the finite-mode action vanished or overflowed');
    }
    divide(w, w, scale);
    const before = norm(w);
    if (!Number.isFinite(before)) throw new Error('the scaled Krylov action overflowed');
    for (let pass = 0; pass < 2; pass++) {
      for (let j = 0; j <= k; j++) {
        dot(V[j], w, h, true);
        H[j][k] += h[0];
        if (I) I[j][k] += h[1];
        axpy(w, V[j], -h[0], -h[1]);
      }
    }
    tail = norm(w);
    if (k + 1 === m || !(tail > 64 * Number.EPSILON * before)) { k++; break; }
    H[k + 1][k] = tail;
    divide(V[k + 1], w, tail);
  }
  trace?.({ phase: 'end', steps: k });
  const qr = I ? complexHessenbergEig(H, I, k) : realHessenbergEig(H, k);
  for (const eig of qr.eigs) {
    const { re, im, zr, zi } = eig;
    let defect = tail * Math.hypot(zr[k - 1], zi[k - 1]);
    for (let i = 0; i < k; i++) {
      let a = -re * zr[i] + im * zi[i], b = -re * zi[i] - im * zr[i];
      for (let j = Math.max(0, i - 1); j < k; j++) {
        const hr = H[i][j], hi = I?.[i][j] ?? 0;
        a += hr * zr[j] - hi * zi[j];
        b += hr * zi[j] + hi * zr[j];
      }
      defect = Math.hypot(defect, a, b);
    }
    eig.defect = defect / Math.hypot(re, im);
  }
  return {
    ...qr, scale, steps: k,
    lift({ zr, zi }, out) {
      out.re.fill(0); out.im.fill(0);
      for (let j = 0; j < k; j++) axpy(out, V[j], zr[j], zi[j]);
    },
  };
}
