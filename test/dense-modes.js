// A device's whole linear spectrum by a route that shares none of stability's: the assembled J and M written out dense,
// W = σM(J + σM)⁻¹ solved in double-double arithmetic at shifts σ a decade and a half apart, and W's eigenvalues
// θ = σ/(σ − λ) by the QR algorithm, each rate λ read at the shift nearest its size. For small devices (n up to a hundred).
import { evaluate, workspace } from '../src/assemble.js';
import { compileOperator } from '../src/operator.js';
import { lawsOf } from '../src/steady.js';
import { stateFacts } from '../src/facts.js';
import { realHessenbergEig } from '../src/kernels/hessenberg.js';

// J and M over the physical rows, each conserved amount's row replaced by its law (wᵀM v = 0)
export function densePencil(m, state) {
  const L = m.layout, n = L.n, ws = evaluate(m, state.u, state.uLo, state.driveSample, workspace(m));
  const plan = compileOperator({ sizes: L.sizes, border: L.border, J: L.stencils.J, M: L.stencils.M }), e = new Float64Array(n), out = new Float64Array(n);
  const of = (a, b) => {
    const op = plan.bind({ J: ws.coefJ, M: ws.coefM, a, b }), X = Array.from({ length: n }, () => new Float64Array(n));
    for (let j = 0; j < n; j++) { e.fill(0); e[j] = 1; op.apply(e, out); for (let i = 0; i < n; i++) X[i][j] = out[i]; }
    return X;
  };
  const J = of(1, 0), M = of(0, 1);
  for (const law of lawsOf(m, m.drive(), stateFacts(L, m.facts, ws).amounts, ws.amount)) {
    J[law.row].fill(0); M[law.row].fill(0);
    for (const { store, weight } of law.terms) store.inputs.forEach((x, q) => x.form.slots.forEach((s, k) => { if (s < n) J[law.row][s] += weight * ws.slopes[store.offset + q] * x.form.weights[k]; }));
  }
  return { J, M };
}

// (a, a1) − (f, f1)·(b, b1) and (a, a1)/(b, b1), in double-double
const split = 134217729, two = (a, b) => { const p = a * b, x = split * a, y = split * b, ah = x - (x - a), bh = y - (y - b), al = a - ah, bl = b - bh; return [p, ((ah * bh - p) + ah * bl + al * bh) + al * bl]; };
const add = (a, a1, b, b1) => { const s = a + b, t = s - a, e = (a - (s - t)) + (b - t) + a1 + b1, r = s + e; return [r, e - (r - s)]; };
const times = (a, a1, b, b1) => { const [p, e] = two(a, b), q = e + a * b1 + a1 * b, r = p + q; return [r, q - (r - p)]; };
const over = (a, a1, b, b1) => { const q = a / b, [p, p1] = times(q, 0, b, b1), [r, r1] = add(a, a1, -p, -p1), q1 = (r + r1) / b, s = q + q1; return [s, q1 - (s - q)]; };

// W = σM(J + σM)⁻¹ on the rows that store
function shifted(J, M, sigma, stores) {
  const n = J.length, w = n + stores.length, K = [], K1 = [];
  for (let i = 0; i < n; i++) {
    const row = new Float64Array(w), low = new Float64Array(w);
    for (let j = 0; j < n; j++) { const [p, e] = two(sigma, M[i][j]); [row[j], low[j]] = add(J[i][j], 0, p, e); }
    const s = stores.indexOf(i);
    if (s >= 0) row[n + s] = 1;
    const big = row.subarray(0, n).reduce((a, v) => Math.max(a, Math.abs(v)), 0), scale = 2 ** -Math.round(Math.log2(big));
    for (let j = 0; j < w; j++) { row[j] *= scale; low[j] *= scale; }
    K.push(row); K1.push(low);
  }
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(K[i][k]) > Math.abs(K[p][k])) p = i;
    if (K[p][k] === 0) return null;
    [K[p], K[k]] = [K[k], K[p]]; [K1[p], K1[k]] = [K1[k], K1[p]];
    for (let i = k + 1; i < n; i++) {
      if (K[i][k] === 0) continue;
      const [f, f1] = over(K[i][k], K1[i][k], K[k][k], K1[k][k]);
      for (let j = k + 1; j < w; j++) if (K[k][j] !== 0) { const [q, q1] = times(f, f1, K[k][j], K1[k][j]); [K[i][j], K1[i][j]] = add(K[i][j], K1[i][j], -q, -q1); }
    }
  }
  for (let c = n; c < w; c++) for (let i = n - 1; i >= 0; i--) {
    let v = K[i][c], v1 = K1[i][c];
    for (let j = i + 1; j < n; j++) if (K[i][j] !== 0) { const [q, q1] = times(K[i][j], K1[i][j], K[j][c], K1[j][c]); [v, v1] = add(v, v1, -q, -q1); }
    [K[i][c], K1[i][c]] = over(v, v1, K[i][i], K1[i][i]);
  }
  return stores.map((r) => stores.map((_, c) => {
    let v = 0, v1 = 0;
    for (let k = 0; k < n; k++) if (M[r][k] !== 0) { const [p, e] = two(sigma, M[r][k]), [q, q1] = times(p, e, K[k][n + c], K1[k][n + c]); [v, v1] = add(v, v1, q, q1); }
    return v + v1;
  }));
}

// eigenvalues of a dense real matrix: balanced by powers of two, reduced to Hessenberg form by elimination, then QR
function eigenvalues(A) {
  const n = A.length, a = A.map((r) => Float64Array.from(r));
  for (let moved = true; moved;) {
    moved = false;
    for (let i = 0; i < n; i++) {
      let r = 0, c = 0;
      for (let j = 0; j < n; j++) if (j !== i) { r += Math.abs(a[i][j]); c += Math.abs(a[j][i]); }
      if (!(r > 0 && c > 0)) continue;
      const f = 2 ** Math.round(Math.log2(r / c) / 2);
      if (!(c * f + r / f < 0.95 * (c + r))) continue;
      moved = true;
      for (let j = 0; j < n; j++) { a[i][j] /= f; }
      for (let j = 0; j < n; j++) { a[j][i] *= f; }
    }
  }
  for (let k = 1; k < n - 1; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(a[i][k - 1]) > Math.abs(a[p][k - 1])) p = i;
    if (a[p][k - 1] === 0) continue;
    if (p !== k) { [a[p], a[k]] = [a[k], a[p]]; for (let i = 0; i < n; i++) [a[i][p], a[i][k]] = [a[i][k], a[i][p]]; }
    for (let i = k + 1; i < n; i++) {
      const f = a[i][k - 1] / a[k][k - 1];
      if (f === 0) continue;
      for (let j = k - 1; j < n; j++) a[i][j] -= f * a[k][j];
      a[i][k - 1] = 0;
      for (let r = 0; r < n; r++) a[r][k] += f * a[r][i];
    }
  }
  return realHessenbergEig(a, n).eigs;
}

const BAND = 1.5;
// every finite rate with |λ| from 1e-4 to 1e12 s⁻¹, rightmost first: [{ re, im }]
export function denseModes(m, state, from = -3, to = 11.5) {
  const { J, M } = densePencil(m, state), stores = M.flatMap((r, i) => (r.some((v) => v !== 0) ? [i] : [])), half = 10 ** (BAND / 2), out = [];
  for (let e = from; e <= to; e += BAND) {
    const s = 10 ** e, W = shifted(J, M, s, stores);
    if (!W) continue;
    for (const { re, im } of eigenvalues(W)) {
      const size = re * re + im * im, rate = { re: s * (1 - re / size), im: (s * im) / size }, mag = Math.hypot(rate.re, rate.im);
      if (Math.sqrt(size) > 1e-9 && mag >= s / half && mag < s * half) out.push(rate);
    }
  }
  return out.sort((a, b) => b.re - a.re);
}
