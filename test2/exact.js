// Exact rational arithmetic on doubles (BigInt numerator and denominator), for references a
// double-precision solver cannot give: the exact solution of the stored doubles, and the error of
// a (hi, lo) pair beyond what a double can hold. Small dense systems only.
const ZERO = { n: 0n, d: 1n };

function gcd(a, b) {
  if (a < 0n) a = -a;
  if (b < 0n) b = -b;
  while (b) [a, b] = [b, a % b];
  return a;
}

function q(n, d = 1n) {
  if (d < 0n) {
    n = -n;
    d = -d;
  }
  const g = gcd(n, d) || 1n;
  return { n: n / g, d: d / g };
}

/** The double x, exactly. */
export function fromDouble(x) {
  if (!Number.isFinite(x)) throw new RangeError('exact: nonfinite double');
  if (x === 0) return ZERO;
  const view = new DataView(new ArrayBuffer(8));
  view.setFloat64(0, x);
  const bits = view.getBigUint64(0), sign = bits >> 63n ? -1n : 1n;
  const e = Number((bits >> 52n) & 0x7ffn), f = bits & ((1n << 52n) - 1n);
  const m = e === 0 ? f : f | (1n << 52n), p = (e === 0 ? 1 : e) - 1075;
  return p >= 0 ? q(sign * (m << BigInt(p))) : q(sign * m, 1n << BigInt(-p));
}

export const add = (a, b) => q(a.n * b.d + b.n * a.d, a.d * b.d);
export const sub = (a, b) => q(a.n * b.d - b.n * a.d, a.d * b.d);
export const mul = (a, b) => q(a.n * b.n, a.d * b.d);
export const div = (a, b) => q(a.n * b.d, a.d * b.n);

// 2^k as a double, for |k| within the normal range in two factors
function pow2(k) {
  const view = new DataView(new ArrayBuffer(8)), half = k > 0 ? Math.min(k, 1023) : Math.max(k, -1022);
  view.setBigUint64(0, BigInt(half + 1023) << 52n);
  const first = view.getFloat64(0);
  return k === half ? first : first * pow2(k - half);
}

/** The nearest double, to within one rounding of a 64-bit quotient. */
export function toDouble(a) {
  if (a.n === 0n) return 0;
  const negative = a.n < 0n, n = negative ? -a.n : a.n;
  const s = 64 - (n.toString(2).length - a.d.toString(2).length);
  const quotient = s >= 0 ? (n << BigInt(s)) / a.d : n / (a.d << BigInt(-s));
  // (in two factors where 2^−s alone would underflow though the value doesn't: a denormal)
  const value = s > 1000 ? Number(quotient) * pow2(600 - s) * pow2(-600) : Number(quotient) * pow2(-s);
  return negative ? -value : value;
}

/** e^a for a rational a (|a| ≲ 1000), to within 2^−bits absolutely (fixed point, then reduced):
 * a reference for a law's exponentials past where a double's e^x and its products round or
 * underflow. Halves a 40 times, sums Taylor to 2^−bits, and squares back. */
export function exp(a, bits = 1600) {
  const P = BigInt(bits), k = 40n, one = 1n << P;
  const y = (a.n << P) / (a.d << k); // a/2^40 in fixed point (|y| < 1e-9 of one)
  let sum = one, term = one;
  for (let i = 1n; term !== 0n; i++) {
    term = (term * y) / (one * i);
    sum += term;
  }
  for (let j = 0n; j < k; j++) sum = (sum * sum) >> P;
  return q(sum, one);
}

/** x with A x = b, A given as rows of rationals; throws on a singular A. */
export function solve(A, b) {
  const N = b.length, M = A.map((row, i) => [...row, b[i]]);
  for (let k = 0; k < N; k++) {
    let p = k;
    while (p < N && M[p][k].n === 0n) p++;
    if (p === N) throw new Error('exact: singular');
    [M[k], M[p]] = [M[p], M[k]];
    for (let r = k + 1; r < N; r++) {
      if (M[r][k].n === 0n) continue;
      const f = div(M[r][k], M[k][k]);
      for (let c = k; c <= N; c++) M[r][c] = sub(M[r][c], mul(f, M[k][c]));
    }
  }
  const x = Array(N);
  for (let r = N - 1; r >= 0; r--) {
    let s = M[r][N];
    for (let c = r + 1; c < N; c++) s = sub(s, mul(M[r][c], x[c]));
    x[r] = div(s, M[r][r]);
  }
  return x;
}

/** An N × N matrix of rational zeros. */
export function zeros(N) {
  return Array.from({ length: N }, () => Array.from({ length: N }, () => ZERO));
}
