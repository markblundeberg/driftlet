// A longer arithmetic for bench/laws.js: numbers of 240 bits (a BigInt times a power of two, exponents unbounded), so a law's textbook formula can be written as it reads,
// its cancellations, overflows and underflows and all, and still say the double nearest the truth.
//
// { m, e } is m·2^e, m held to BITS bits. big(x) is a double exactly; num(a) the nearest double (to an ulp). Operators take doubles too.
const BITS = 240, GUARD = 24;
const lengthOf = (m) => { const h = (m < 0n ? -m : m).toString(16); return 4 * (h.length - 1) + (32 - Math.clz32(parseInt(h[0], 16))); };
const make = (m, e) => {
  if (m === 0n) return { m: 0n, e: 0 };
  const over = lengthOf(m) - BITS;
  return over > 0 ? { m: m >> BigInt(over), e: e + over } : { m, e };
};
const view = new DataView(new ArrayBuffer(8));
export function big(x) {
  if (typeof x !== 'number') return x;
  if (x === 0) return { m: 0n, e: 0 };
  if (!Number.isFinite(x)) throw new RangeError(`big: ${x}`);
  view.setFloat64(0, x);
  const bits = view.getBigUint64(0), e = Number((bits >> 52n) & 0x7ffn), f = bits & ((1n << 52n) - 1n), m = e === 0 ? f : f | (1n << 52n);
  return { m: bits >> 63n ? -m : m, e: (e === 0 ? 1 : e) - 1075 };
}
export function num(a) {
  a = big(a);
  if (a.m === 0n) return 0;
  const cut = lengthOf(a.m) - 60, m = Number(cut > 0 ? a.m >> BigInt(cut) : a.m), e = a.e + Math.max(cut, 0);
  // (2^e in steps, so that a number at either end of a double's range comes out)
  if (e > 1100) return m > 0 ? Infinity : -Infinity;
  if (e < -1200) return 0;
  return e > 900 ? m * 2 ** 900 * 2 ** (e - 900) : e < -900 ? m * 2 ** (e + 600) * 2 ** -600 : m * 2 ** e;
}
export const neg = (a) => { a = big(a); return { m: -a.m, e: a.e }; };
export const abs = (a) => { a = big(a); return a.m < 0n ? neg(a) : a; };
export const sign = (a) => { const { m } = big(a); return m > 0n ? 1 : m < 0n ? -1 : 0; };
export function add(a, b) {
  a = big(a); b = big(b);
  if (a.m === 0n) return b;
  if (b.m === 0n) return a;
  if (a.e < b.e) [a, b] = [b, a];
  const apart = a.e - b.e;
  if (apart > 3 * BITS) return a;
  return make((a.m << BigInt(apart)) + b.m, b.e);
}
export const sub = (a, b) => add(a, neg(b));
export const mul = (a, b) => { a = big(a); b = big(b); return make(a.m * b.m, a.e + b.e); };
export function div(a, b) {
  a = big(a); b = big(b);
  if (b.m === 0n) throw new RangeError('big: a division by zero');
  const up = Math.max(0, BITS + GUARD + lengthOf(b.m) - lengthOf(a.m || 1n));
  return make((a.m << BigInt(up)) / b.m, a.e - up - b.e);
}
export const sum = (...xs) => xs.reduce((t, x) => add(t, x), big(0));
export const prod = (...xs) => xs.reduce((t, x) => mul(t, x), big(1));
export const cmp = (a, b) => sign(sub(a, b));
export function sqrt(a) {
  a = big(a);
  if (a.m === 0n) return a;
  let up = 2 * BITS + 2 - lengthOf(a.m);
  if ((a.e - up) % 2) up++;
  const n = up > 0 ? a.m << BigInt(up) : a.m >> BigInt(-up);
  let x = 1n << BigInt((lengthOf(n) >> 1) + 1);
  for (;;) { const y = (x + n / x) >> 1n; if (y >= x) break; x = y; }
  return make(x, (a.e - up) / 2);
}

// fixed point, FP bits after the point, for the series
const FP = BITS + GUARD, ONE = 1n << BigInt(FP);
const fixed = (a) => (a.e + FP >= 0 ? a.m << BigInt(a.e + FP) : a.m >> BigInt(-a.e - FP));
// ln 2 = Σ 1/(k·2^k)
const LN2 = (() => { let t = 0n; for (let k = 1; k <= FP + 8; k++) t += (ONE << 8n) / (BigInt(k) << BigInt(k)); return { m: t, e: -FP - 8 }; })();
export function exp(a) {
  a = big(a);
  if (a.m === 0n) return big(1);
  const x = num(a);
  if (Math.abs(x) > 1e7) return x < 0 ? big(0) : { m: 1n, e: 2 ** 40 };
  // e^a = 2^n·(e^{r/256})^256, |r| ≤ ln 2/2
  const n = Math.round(x / Math.LN2), r = fixed({ m: a.m, e: a.e }) - fixed(mul(LN2, n)), y = r >> 8n;
  let t = ONE, s = ONE;
  for (let k = 1n; ; k++) { t = (t * y) >> BigInt(FP); t /= k; if (t === 0n || t === -1n) break; s += t; }
  for (let k = 0; k < 8; k++) s = (s * s) >> BigInt(FP);
  return make(s, n - FP);
}
// e^a − 1, its digits kept where a is small (a tiny a's own series; else the difference, with digits to spare)
export function expm1(a) {
  a = big(a);
  if (a.m === 0n) return a;
  if (Math.abs(num(a)) > 2 ** -60) return sub(exp(a), 1);
  let t = a, s = a;
  for (let k = 2; k < 8; k++) { t = div(mul(t, a), k); s = add(s, t); }
  return s;
}
export function ln(a) {
  a = big(a);
  if (sign(a) <= 0) throw new RangeError('big: a logarithm of nothing');
  const up = lengthOf(a.m) + a.e, f = { m: a.m, e: a.e - up }; // a = f·2^up, f in [½, 1)
  // (y ← y + 2(f − e^y)/(f + e^y), which triples its digits)
  let y = big(Math.log(num(f)));
  for (let k = 0; k < 2; k++) { const E = exp(y); y = add(y, mul(2, div(sub(f, E), add(f, E)))); }
  return add(y, mul(LN2, up));
}
/** B(x) = x/(eˣ − 1) */
export const bernoulli = (x) => (sign(x) === 0 ? big(1) : div(x, expm1(x)));
/** f's slope at x, f a function of a list of big numbers, in its k-th: a central difference over 2⁻⁷⁰ of a unit, good to 2⁻¹⁴⁰ of f's scale */
export function slope(f, x, k) {
  const h = { m: 1n, e: -70 }, at = (d) => f(x.map((v, j) => (j === k ? add(v, d) : big(v))));
  return mul(sub(at(h), at(neg(h))), { m: 1n, e: 69 });
}
