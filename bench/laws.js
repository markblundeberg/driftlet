// laws: every constitutive law alone, at random points over the range a definition allows, its ends and stiff corners among them, against its textbook formula in a
// longer arithmetic (bench/big.js), or a plain bisection of it. stress and the rest judge whole devices, which meet a law at the few levels they pass through.
//
//   explicit laws   the value, and each slope (the formula's own difference over 2⁻⁷⁰, in 240 bits)
//   inversions      an occupancy at a level: Frumkin's, Redlich–Kister's, a measured curve's, Debye–Hückel's κ, 𝓕½'s inverse: the composition drawn, its level said
//                   exactly, and the law asked for the composition back
//   finite changes  a store's, against the formula's difference
//   what a definition takes: a table or an excess let through has one composition at each level; one refused hasn't
//
// An error is judged against what rounding its inputs by an ulp would do: |got − true| over |true| + Σ|x_k·∂f/∂x_k|.
//
//   npm run laws                       every law, 2,000 points each
//   npm run laws -- --n 100000         the many (an hour on four cores: --jobs 4)
//   npm run laws -- frumkin            one law
//   npm run laws -- frumkin --case 17  one point of it: its parameters, its inputs, what it said and what is so
//   npm run laws -- --from 100000      points no run so far has seen
// Fails (exit 1) on any point out of its law's bound.
import { spawn } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { resolve } from 'node:path';
import { rng, hash } from './families.js';
import { TABLES, tableOf } from './curves.js';
import * as B from './big.js';

const argv = process.argv.slice(2), flag = (name, d) => { const k = argv.indexOf(`--${name}`); return k < 0 ? d : argv[k + 1]; };
const tree = pathToFileURL(resolve(flag('tree', fileURLToPath(new URL('..', import.meta.url))), 'src') + '/').href, from = (name) => import(`${tree}${name}.js`);
const C = await from('constitutive'), S = await from('statistics'), A = await from('adsorption'), H = await from('host'), O = await from('ocv'), M = await from('stefan'), D = await from('diffuse'), W = await from('draw'), FD = await from('fermi'), MH = await from('kernels/marcus'), BE = await from('kernels/bernoulli');

const { big, num, add, sub, mul, div, neg, exp, expm1, ln, sqrt, bernoulli, sum, prod, sign } = B;
const F = 96485.33212331001, RT = 8.31446261815324 * 298.15, VT = RT / F, EPS = Number.EPSILON;

// --- draws
// a number of [lo, hi]: mostly even, now and then an end, 0, or a hair off 0 or off the last one
const wide = (r, lo, hi) => { const u = r.u(0, 1); return u < 0.75 ? r.u(lo, hi) : u < 0.82 ? lo : u < 0.89 ? hi : u < 0.91 ? 0 : Math.max(lo, Math.min(hi, (r.chance(0.5) ? 1 : -1) * r.log(-18, 0))); };
const zeta = (r) => wide(r, -60, 12), affinity = (r) => (r.chance(0.8) ? wide(r, -40, 40) : wide(r, -600, 600));
// ln(θ/(1 − θ)): the middle mostly, and out to fillings of 1e-17
const logit = (r) => (r.chance(0.6) ? r.u(-6, 6) : r.u(-40, 40));
// a segment's two ends: ζ_R = ζ_L + e − d, each a concentration there can be (e^ζ within a double's range)
const ends = (r) => { for (;;) { const zl = zeta(r), e = affinity(r), d = affinity(r), zr = zl + e - d; if (zr < 60 && zr > -600) return { zl, zr, e, d }; } };
const arr = (...xs) => Float64Array.from(xs.flat());

// --- the formulas, as they read
const sig = (y) => div(1, add(1, exp(neg(y))));
const one = (a) => neg(expm1(neg(a))); // 1 − e^{−a}
// Redlich–Kister's g(x) = d/dx of x(1 − x)Σ A_k(1 − 2x)^k
const rkg = (As, x) => { const u = sub(1, mul(2, x)); let t = big(0), up = big(1); As.forEach((a, k) => { t = add(t, mul(a, mul(up, u))); if (k) t = sub(t, mul(prod(2 * k, a, x, sub(1, x)), div(up, sign(u) ? u : 1))); up = mul(up, u); }); return t; };
// (a term k·u^{k−1} at u = 0 is the k = 1 one's alone: kept apart from the division above)
const rkExcess = (As, x) => { const u = sub(1, mul(2, x)); if (sign(u)) return rkg(As, x); return neg(prod(2, As[1] ?? 0, x, sub(1, x))); };
// the curve through a table's residuals: p = [N, x…, r…, r′…] (Hermite's cubic, straight past the end knots)
const hermite = (p, x) => {
  const N = p[0], X = (k) => p[1 + k], R = (k) => p[1 + N + k], dR = (k) => p[1 + 2 * N + k], v = num(x);
  if (v <= X(0)) return add(R(0), mul(dR(0), sub(x, X(0))));
  if (v >= X(N - 1)) return add(R(N - 1), mul(dR(N - 1), sub(x, X(N - 1))));
  let k = 0;
  while (X(k + 1) < v) k++;
  const h = sub(X(k + 1), X(k)), t = div(sub(x, X(k)), h), s = sub(1, t);
  return sum(prod(add(1, mul(2, t)), s, s, R(k)), prod(t, s, s, h, dR(k)), prod(t, t, sub(3, mul(2, t)), R(k + 1)), neg(prod(t, t, s, h, dR(k + 1))));
};
// what each kind of lattice adds to ln(θ/(1 − θ)), and its filling at a level by plain bisection, then Newton's in 240 bits
const lattices = {
  frumkin: (g) => ({ r: (x) => mul(g, x), d: () => g, lo: Math.min(g, 0), hi: Math.max(g, 0) }),
  rk: (As) => { const g0 = rkExcess(As, big(0)), most = As.reduce((t, a, k) => t + Math.abs(a) * (2 * k + 2), 0); return { r: (x) => sub(rkExcess(As, x), g0), lo: -2 * most, hi: 2 * most }; },
  table: (p) => { const R = Array.from(p.slice(1 + p[0], 1 + 2 * p[0])), end = [R[0] - p[1 + 2 * p[0]] * p[1], R.at(-1) + p[3 * p[0]] * (1 - p[p[0]])]; return { r: (x) => hermite(p, x), lo: Math.min(...R, ...end) - 5, hi: Math.max(...R, ...end) + 5 }; },
};
const level = (L, y) => add(y, L.r(sig(y)));
function fill(L, z) {
  let lo = num(z) - L.hi - 1, hi = num(z) - L.lo + 1;
  if (!(num(sub(level(L, lo), z)) <= 0 && num(sub(level(L, hi), z)) >= 0)) throw new Error('a level outside its bracket');
  while (hi - lo > 1e-9 * Math.max(1, Math.abs(lo))) { const m = (lo + hi) / 2; if (num(sub(level(L, m), z)) > 0) hi = m; else lo = m; }
  let y = big((lo + hi) / 2);
  const h = { m: 1n, e: -70 };
  for (let k = 0; k < 4; k++) { const f = sub(level(L, y), z), d = mul(sub(level(L, add(y, h)), level(L, sub(y, h))), { m: 1n, e: 69 }); y = sub(y, div(f, d)); }
  return y;
}
// 𝓕_j(x), its trapezoid over u = √t in 240 bits (geometric in the poles' distance, π/(2√x): e^{−2π·that/h} < 1e-30 at h = 0.015 to x = 50)
const FH = 0.015, SQUARES = []; // e^{u²}
const fermi = (half) => (x) => {
  const E = exp(neg(x)); let t = big(0);
  for (let k = 0; ; k++) {
    SQUARES[k] ??= exp(mul(mul(FH, k), mul(FH, k)));
    const v = div(half ? mul(mul(2, mul(FH, k)), mul(FH, k)) : 2, add(1, mul(SQUARES[k], E)));
    t = add(t, k ? v : div(v, 2));
    if (k > 10 && num(v) < 1e-32 * num(t)) break;
  }
  return div(mul(t, FH), half ? div(PI2, 2) : PI2);
};
const PI2 = sqrt((() => { // √π, π by Machin
  const at = (n) => { let t = div(1, n), s = t; for (let k = 1; k < 200; k++) { t = div(t, n * n); const v = div(t, 2 * k + 1); if (v.m === 0n) break; s = k % 2 ? sub(s, v) : add(s, v); } return s; };
  return mul(4, sub(mul(4, at(5)), at(239)));
})());
// Chidsey's integral, by its trapezoid in 240 bits
const chidsey = (lam, a) => {
  // (the integrand falls from its peak at least as its Gaussian does: the Fermi function's logarithm is concave)
  const x0 = num(sub(lam, a)), peak = x0 < 0 ? x0 : Math.max(0, x0 - 2 * lam), W2 = 2 * Math.sqrt(lam * 75) + 4, h = Math.min(0.2, Math.sqrt(lam) / 5), lo = peak - W2, n = Math.ceil((2 * W2) / h);
  let t = big(0);
  for (let k = 0; k <= n; k++) { const x = add(lo, mul(k, h)), d = add(sub(x, lam), a); t = add(t, div(exp(neg(div(mul(d, d), mul(4, lam)))), add(1, exp(x)))); }
  return mul(t, h);
};

// --- a law's statistics models, drawn: { M, at(c's logits) → levels, conc(levels) → { c, ex } } in 240 bits, zs a drawn state's levels
const rkDraw = (r) => { for (;;) { const As = r.chance(0.3) ? [r.u(-30, 1.99)] : Array.from({ length: 2 + Math.floor(r.u(0, 3)) }, () => r.u(-0.75, 0.25) * r.log(0, 1.7)); if (S.rkConvex(As).least > 1e-9) return As; } };
const models = {
  lattice: (r) => {
    const m = r.pick([1, 2, 2, 3]), cMax = r.log(2, 4.7), refs = Array.from({ length: m }, () => r.log(0, 4));
    const conc = (z) => { const w = z.map((v, a) => mul(div(refs[a], cMax), exp(v))), s = add(1, sum(...w)); return { c: w.map((v) => div(mul(cMax, v), s)), ex: z.map(() => ln(s)) }; };
    return { M: arr(3, m, cMax, refs), m, refs, conc, zs: refs.map((c) => wide(r, -40, 20) + Math.log(cMax / c)) };
  },
  rk: (r) => {
    const As = rkDraw(r), cMax = r.log(2, 4.7), ref = r.chance(0.5) ? cMax : r.log(0, 4), L = lattices.rk(As);
    const conc = ([z]) => { const x = sig(fill(L, sub(z, ln(div(cMax, ref))))), c = mul(cMax, x); return { c: [c], ex: [sub(z, ln(div(c, ref)))] }; };
    return { M: arr(4, 1, cMax, ref, As.length, As), m: 1, refs: [ref], conc, zs: [num(add(level(L, logit(r)), ln(div(cMax, ref))))] };
  },
  fermi: (r) => {
    const ref = r.log(0, 2.5), two = r.chance(0.3), f = fermi(true);
    const conc = ([z]) => { const y = two ? ln(add(1, exp(z))) : f(z); return { c: [mul(ref, y)], ex: [sub(z, ln(y))] }; };
    return { M: arr(two ? 2 : 1, 1, ref), m: 1, refs: [ref], conc, zs: [wide(r, two ? -60 : -25, two ? 60 : 30)], slow: !two };
  },
  debye: (r) => {
    for (;;) {
      const er = r.u(5, 90), Q = (F * F) / (er * 8.8541878128e-12 * RT), lB = Q / (4 * Math.PI * 6.02214076e23), a = r.pick([0, r.log(-10, -9.2)]), m = r.pick([1, 2, 2, 3, 4]), z = Array.from({ length: m }, () => r.pick([1, -1, 2, -2, 3])), refs = z.map(() => r.log(0, 3)), c = z.map(() => r.log(-6, 3.5)), MM = arr(5, m, Q, lB, a, refs, z);
      const margin = (k) => { let s4 = 0; c.forEach((v, i) => { s4 += z[i] ** 4 * v; }); return 1 - (Q * lB * s4) / (4 * k * (1 + k * a) ** 2); }, k0 = Math.sqrt(Q * c.reduce((t, v, i) => t + z[i] * z[i] * v, 0));
      if (!(margin(k0) > (r.chance(0.7) ? 0.02 : 1e-5))) continue;
      const f = (k) => div(mul(lB, k), mul(2, add(1, mul(k, a)))), e = c.map((v, i) => mul(v, exp(neg(mul(z[i] * z[i], f(k0))))));
      // (the branch a state is on is the least root's: looked for from 0, and bisected)
      const first = (zs, e0 = zs.map((v, i) => refs[i] * Math.exp(num(v)))) => {
        const g = (q) => q * q - Q * e0.reduce((t, v, i) => t + z[i] * z[i] * v * Math.exp(z[i] * z[i] * ((lB * q) / (2 * (1 + q * a)))), 0), top = 2 * k0;
        for (let j = 1; j <= 2000; j++) if (g((top * j) / 2000) >= 0) { let lo = (top * (j - 1)) / 2000, hi = (top * j) / 2000; for (let i = 0; i < 60; i++) { const q = (lo + hi) / 2; if (g(q) >= 0) hi = q; else lo = q; } return hi; }
        return NaN;
      }, zs0 = e.map((v, i) => num(ln(div(v, refs[i]))));
      if (!(Math.abs(first(zs0) / k0 - 1) < 1e-6)) continue;
      const kappa = (zs) => { let k = big(first(zs)); const g = (q) => sub(mul(q, q), mul(Q, sum(...zs.map((v, i) => prod(z[i] * z[i], refs[i], exp(add(v, mul(z[i] * z[i], f(q))))))))), d = { m: 1n, e: Math.round(Math.log2(k0)) - 80 }; for (let j = 0; j < 6; j++) k = sub(k, div(g(k), div(sub(g(add(k, d)), g(sub(k, d))), mul(2, d)))); return k; };
      const conc = (zs) => { const fk = f(kappa(zs)); return { c: zs.map((v, i) => mul(refs[i], exp(add(v, mul(z[i] * z[i], fk))))), ex: zs.map((v, i) => neg(mul(z[i] * z[i], fk))) }; };
      const stiffAt = (zs) => { const k = first(zs.map(big)); return Number.isFinite(k) ? 1 / S.dhMargin(MM, zs) : Infinity; };
      return { M: MM, m, refs, conc, zs: zs0, stiff: 1 / margin(k0), stiffAt };
    }
  },
};
const model = (r) => models[r.pick(['lattice', 'lattice', 'rk', 'rk', 'debye', 'debye', 'fermi'])](r);

// --- the explicit laws: draw → { law, p, x, f (x in 240 bits → the value) }; stiff, how much an input's rounding is magnified past its own slope; loose, a bound of its own;
// floor, the size of the terms a slope is a sum of, where they cancel
const explicit = {
  sg(r, law = C.sg, Pe = 0) {
    const c = r.log(-12, 2), { zl, zr, e, d } = ends(r), fit = (e0, d0) => ([zL, zR, ee, dd]) => (e0 <= 0 ? neg(prod(c, exp(zL), bernoulli(sub(dd, Pe)), expm1(sub(ee, Pe)))) : neg(prod(c, exp(zR), bernoulli(sub(Pe, dd)), expm1(sub(Pe, ee)), -1)));
    return { law, p: arr(c, Pe), x: arr(zl, zr, e, d), f: fit(e - Pe) };
  },
  'sg-flow': (r) => explicit.sg(r, C.sgFlow, (r.chance(0.5) ? 1 : -1) * r.log(-4, 2.5)),
  'sg-excess'(r) {
    const c = r.log(-12, 2), { zl: xl, zr: xr, e, d: own } = ends(r), exs = [r.u(-3, 3), r.u(-3, 3)], d = own - (exs[1] - exs[0]);
    return { law: S.sgExcess, p: arr(c), x: arr(xl, xr, d, e, exs), f: ([a, b, dd, ee, l, q]) => { const t = sub(add(dd, q), l); return e <= 0 ? neg(prod(c, exp(a), bernoulli(t), expm1(ee))) : prod(c, exp(b), bernoulli(neg(t)), expm1(neg(ee))); } };
  },
  ideal: (r) => { const c = r.log(-12, 4); return { law: C.ideal, p: arr(c), x: arr(wide(r, -600, 60)), f: ([z]) => mul(c, exp(z)) }; },
  'mass-action'(r) {
    const m = Math.floor(r.u(0, 4)), p = [r.log(-12, 12), ...Array.from({ length: m }, () => r.pick([1, 1, 2, 3]))];
    return { law: C.massAction, p: arr(p), x: arr(Array.from({ length: m }, () => zeta(r)), affinity(r)), f: (x) => prod(p[0], exp(sum(...x.slice(0, m).map((v, k) => mul(p[1 + k], v)))), one(x[m])) };
  },
  srh(r) {
    const p = [r.log(-9, 0), r.log(0, 2), r.log(0, 2), r.log(-10, -4), r.log(-10, -4), r.log(-30, -4)];
    return { law: C.srh, p: arr(p), x: arr(zeta(r), zeta(r), affinity(r)), f: ([a, b, c]) => { const n = mul(p[1], exp(a)), q = mul(p[2], exp(b)); return div(prod(p[0], n, q, one(c)), sum(mul(p[3], n), mul(p[4], q), p[5])); } };
  },
  'srh-statistics'(r) {
    const p = [r.log(-9, 0), r.log(0, 2), r.log(0, 2), r.log(-10, -4), r.log(-10, -4), r.log(-30, -4), r.log(-30, -4)];
    return { law: C.srhStat, p: arr(p), x: arr(zeta(r), zeta(r), affinity(r), r.u(-2, 20), r.u(-2, 20)), f: ([a, b, c, u, v]) => { const n = mul(p[1], exp(a)), q = mul(p[2], exp(b)); return div(prod(p[0], n, q, one(c)), sum(mul(p[3], n), mul(p[4], q), mul(p[5], exp(neg(u))), mul(p[6], exp(neg(v))))); } };
  },
  auger(r) {
    const p = [r.log(-9, 0), r.log(0, 2), r.log(0, 2), r.log(-9, -3), r.chance(0.2) ? 0 : r.log(-9, -3)];
    return { law: C.auger, p: arr(p), x: arr(zeta(r), zeta(r), affinity(r)), f: ([a, b, c]) => { const n = mul(p[1], exp(a)), q = mul(p[2], exp(b)); return prod(p[0], add(mul(p[3], n), mul(p[4], q)), n, q, one(c)); } };
  },
  'butler-volmer'(r) {
    const m = Math.floor(r.u(0, 4)), p = [r.log(-14, 3), r.pick([0, 1, 0.5, r.u(0, 1)]), ...Array.from({ length: m }, () => r.u(0, 2))];
    return { law: C.butlerVolmer, p: arr(p), x: arr(Array.from({ length: m }, () => zeta(r)), affinity(r)), f: (x) => prod(p[0], exp(sum(...x.slice(0, m).map((v, k) => mul(p[2 + k], v)))), sub(exp(mul(p[1], x[m])), exp(neg(mul(sub(1, p[1]), x[m]))))) };
  },
  marcus(r) {
    const m = Math.floor(r.u(0, 4)), lam = r.pick([r.u(4, 80), r.log(-1, 2.3)]), nu = Array.from({ length: m }, () => r.pick([-1, -1, 1, 1, -2, 2])), k0 = r.log(-12, 3), I0 = MH.mhcIntegral(lam, 0).I;
    return { slow: 30, law: C.marcus, p: arr(k0, lam, I0, nu), x: arr(Array.from({ length: m }, () => wide(r, -30, 5)), affinity(r)), f: (x) => { const part = (s) => exp(sum(...nu.map((v, k) => (v * s > 0 ? mul(Math.abs(v), x[k]) : big(0))))), a0 = sum(x[m], ...nu.map((v, k) => mul(v, x[k]))); return prod(div(k0, I0), part(-1), chidsey(lam, a0), one(x[m])); } };
  },
  saturating(r) {
    const m = Math.floor(r.u(0, 4)), p = [r.log(-12, 3), r.log(-12, 3), r.u(-20, 20), ...Array.from({ length: m }, () => r.pick([0, 1, 1, 2, 3]))];
    return { law: C.saturating, p: arr(p), x: arr(Array.from({ length: m }, () => zeta(r)), affinity(r)), f: (x) => { const X = exp(sum(p[2], ...x.slice(0, m).map((v, k) => mul(p[3 + k], v)))); return div(prod(p[0], X, one(x[m])), sum(1, X, prod(div(p[0], p[1]), X, exp(neg(x[m]))))); } };
  },
  gate(r) {
    const rate = () => [r.pick([0, 1, 2]), r.log(0, 4.5), r.u(-0.1, 0.05), (r.chance(0.5) ? 1 : -1) * r.log(-2.5, -1)], al = rate(), be = rate();
    const at = ([t, k, mid, s], V) => { const y = div(sub(V, mid), s); return mul(k, t === 0 ? exp(y) : t === 1 ? sig(y) : bernoulli(neg(y))); };
    return { law: C.hhGate, p: arr(VT, al, be), x: arr(wide(r, 0, 1), wide(r, -20, 20)), f: ([x, v]) => { const V = mul(VT, v); return sub(mul(at(al, V), sub(1, x)), mul(at(be, V), x)); } };
  },
  gated(r) {
    const m = 1 + Math.floor(r.u(0, 3)), pow = Array.from({ length: m }, () => r.pick([1, 2, 3, 4])), onSg = r.chance(0.5), base = onSg ? explicit.sg(r) : { law: C.linear, p: arr(r.log(-6, 2)), x: arr(affinity(r)) }, nb = base.x.length, f = base.f ?? ((x) => mul(base.p[0], x[0]));
    const np = onSg ? 1 : base.p.length;
    return { law: C.gated(base.law, np, m), p: arr([...base.p.slice(0, np)], pow), x: arr([...base.x], Array.from({ length: m }, () => wide(r, 0, 1))), f: (x) => prod(f(x.slice(0, nb)), ...pow.flatMap((q, k) => Array(q).fill(x[nb + k]))) };
  },
  mixing(r) {
    const m = 1 + Math.floor(r.u(0, 4)), k0 = r.log(-8, 0), z = Array.from({ length: m }, () => r.pick([0, 1, -1, 2, -2])), cl = z.map(() => r.log(0, 3)), cr = cl.map((c) => (r.chance(0.7) ? c : r.log(0, 3)));
    const x = z.flatMap(() => { const a = wide(r, -30, 5); return [a, a + (r.chance(0.6) ? r.u(-2, 2) : r.u(-30, 30)), wide(r, -5, 5)]; });
    const f = (v) => {
      const c = z.map((_, k) => { const L = mul(cl[k], exp(v[3 * k])), R = mul(cr[k], exp(v[3 * k + 1])), l = ln(div(R, L)); return Math.abs(num(l)) < 1e-30 ? L : div(sub(R, L), l); });
      const S2 = sum(...z.map((q, k) => mul(q * q, c[k]))), q = sign(S2) ? div(sum(...z.map((zk, k) => prod(zk, c[k], v[3 * k + 2]))), S2) : big(0);
      return neg(prod(k0, c[0], sub(v[2], mul(z[0], q))));
    };
    return { law: C.mixing, p: arr(k0, m, cl, cr, z), x: arr(x), f };
  },
  // (Frumkin's) an adsorbed or inserted amount, what meets the plane, and the hop between two nodes
  coverage(r) { const g = wide(r, -3.99, 60), L = lattices.frumkin(g), s = r.log(-8, 3); return { law: A.coverageStore, p: arr(s, g), x: arr(num(level(L, logit(r)))), f: ([z]) => mul(s, sig(fill(L, z))) }; },
  adsorption(r) { const g = wide(r, -3.99, 60), L = lattices.frumkin(g), k = r.log(-12, 3); return { law: A.adsorptionRate, p: arr(k, g), x: arr(zeta(r), num(level(L, logit(r))), affinity(r)), f: ([c, z, a]) => prod(k, exp(c), sig(neg(fill(L, z))), one(a)) }; },
  hop: (r) => { const g = wide(r, -3.99, 60); return hop(r, H.hopRate, lattices.frumkin(g), [g]); },
  'hop-table': (r) => { const { p } = tableOf(r, O.ocvTable, RT, F); return hop(r, H.hopTable, lattices.table(p), [...p]); },
  'table-amount'(r) { const { p } = tableOf(r, O.ocvTable, RT, F), L = lattices.table(p), s = r.log(-12, 3); return { law: H.tableStore, p: arr(s, [...p]), x: arr(num(level(L, logit(r)))), f: ([z]) => mul(s, sig(fill(L, z))) }; },
  // under a model: an amount, a flux, a rate in concentrations
  'model-amount'(r) {
    const q = model(r), a = Math.floor(r.u(0, q.m)), s = r.log(-12, 0), turn = (x) => { const z = Array(q.m); x.forEach((v, k) => { z[(a + k) % q.m] = v; }); return z; };
    return { slow: q.slow ? 10 : 0, stiff: q.stiff, law: S.statStore, p: arr(s, a, [...q.M]), x: arr(q.zs.map((_, k) => q.zs[(a + k) % q.m])), f: (x) => mul(s, q.conc(turn(x)).c[a]) };
  },
  'model-flux'(r) {
    const q = model(r), a = Math.floor(r.u(0, q.m)), g = r.log(-9, 0), rho = q.M[0] < 3 && r.chance(0.5) ? r.log(-1, 1) : 1, zL = q.zs, e = affinity(r);
    // (the other end: a step away, its drift what the two ends' levels leave)
    const zR = zL.map((v) => (r.chance(0.5) ? v : v + r.u(-2, 0))), stiff = q.stiffAt ? Math.max(q.stiff, q.stiffAt(zR)) : 1;
    if (!(stiff < 1e4)) return explicit['model-flux'](r);
    const cL = q.conc(zL.map(big)), cR = q.conc(zR.map(big)), d = num(sub(sub(add(e, sub(cL.c.length ? ln(div(cL.c[a], cR.c[a])) : 0, 0)), ln(rho)), sub(cR.ex[a], cL.ex[a])));
    return { slow: q.slow ? 10 : 0, stiff, law: S.sgStat, p: arr(g, a, rho, [...q.M]), x: arr(zL, zR, e, d), f: (x) => {
      const L = q.conc(x.slice(0, q.m)), R = q.conc(x.slice(q.m, 2 * q.m)), dd = sum(x[2 * q.m + 1], R.ex[a], neg(L.ex[a])), ee = x[2 * q.m];
      return e <= 0 ? neg(prod(g, L.c[a], bernoulli(dd), expm1(ee))) : prod(g, rho, R.c[a], bernoulli(neg(dd)), expm1(neg(ee)));
    } };
  },
  'model-rate'(r) {
    // participants, each ideal (its ζ) or of a model (its model's ζs): mass action, SRH, Butler–Volmer or Marcus
    const kind = r.pick(['massAction', 'srhStat', 'butlerVolmer', 'marcus']), G = kind === 'srhStat' ? 2 : 1 + Math.floor(r.u(0, 2)), parts = Array.from({ length: G }, () => (r.chance(0.3) ? null : model(r))), own = parts.map((q) => (q ? Math.floor(r.u(0, q.m)) : 0));
    const base = kind === 'srhStat' ? [r.log(-9, 0), r.log(0, 2), r.log(0, 2), r.log(-10, -4), r.log(-10, -4), r.log(-30, -4), r.log(-30, -4)] : kind === 'massAction' ? [r.log(-9, 3), ...parts.map(() => r.pick([1, 2]))] : kind === 'marcus' ? (() => { const lam = r.u(4, 60); return [r.log(-9, 0), lam, MH.mhcIntegral(lam, 0).I, ...parts.map(() => r.pick([-1, 1]))]; })() : [r.log(-9, 0), r.u(0.2, 0.8), ...parts.map(() => r.u(0, 1.5))];
    const a = affinity(r), x = arr(parts.flatMap((q) => (q ? q.zs : [wide(r, -30, 5)])), a), blocks = parts.flatMap((q, k) => (q ? [own[k], ...q.M] : []));
    const f = (v) => {
      let at = 0;
      const lnc = [], exs = [];
      parts.forEach((q, k) => { if (!q) { lnc.push(v[at++]); exs.push(big(0)); return; } const s = q.conc(v.slice(at, at + q.m)); at += q.m; exs.push(s.ex[own[k]]); lnc.push(ln(div(s.c[own[k]], q.refs[own[k]]))); });
      const aa = v[at];
      if (kind === 'massAction') return prod(base[0], exp(sum(...lnc.map((l, k) => mul(base[1 + k], l)))), one(aa));
      if (kind === 'butlerVolmer') return prod(base[0], exp(sum(...lnc.map((l, k) => mul(base[2 + k], l)))), sub(exp(mul(base[1], aa)), exp(neg(mul(sub(1, base[1]), aa)))));
      if (kind === 'marcus') { const nu = base.slice(3); return prod(div(base[0], base[2]), exp(sum(...nu.map((w, k) => (w < 0 ? lnc[k] : big(0))))), chidsey(base[1], sum(aa, ...nu.map((w, k) => mul(w, lnc[k])))), one(aa)); }
      const n = mul(base[1], exp(lnc[0])), q = mul(base[2], exp(lnc[1]));
      return div(prod(base[0], n, q, one(aa)), sum(mul(base[3], n), mul(base[4], q), mul(base[5], exp(neg(exs[0]))), mul(base[6], exp(neg(exs[1])))));
    };
    return { slow: kind === 'marcus' ? 40 : parts.some((q) => q?.slow) ? 15 : 0, stiff: parts.reduce((t, q) => Math.max(t, q?.stiff ?? 1), 1), law: S.inConcentrations(C[kind], base.length, G + 1, parts.map((q) => (q ? q.M.length : 0)), kind === 'srhStat'), p: arr(base, blocks), x, f };
  },
  // a rate on a surface's sites, and on a host's
  sited(r) {
    const b = explicit['butler-volmer'](r), nb = b.x.length, m = 1 + Math.floor(r.u(0, 3)), K = r.pick([0, 0.5, 1, 1.5, 2, 3]);
    return { law: A.sited(b.law, nb, m), p: arr([...b.p], K), x: arr([...b.x], Array.from({ length: m }, () => wide(r, -30, 30))), f: (x) => mul(b.f(x.slice(0, nb)), exp(neg(mul(K, ln(add(1, sum(...x.slice(nb).map(exp)))))))) };
  },
  vacant(r) {
    const b = explicit['butler-volmer'](r), nb = b.x.length, hosts = Array.from({ length: 1 + Math.floor(r.u(0, 2)) }, () => { const K = r.pick([1, 1, 2]); if (r.chance(0.5)) { const g = wide(r, -3.99, 60); return { K, own: [1, g], L: lattices.frumkin(g) }; } const { p } = tableOf(r, O.ocvTable, RT, F); return { K, own: [p.length, ...p], L: lattices.table(p) }; });
    return { law: H.vacant(b.law, nb, hosts.length, b.p.length), p: arr([...b.p], hosts.flatMap((h) => [h.K, ...h.own])), x: arr([...b.x], hosts.map((h) => num(level(h.L, logit(r))))), f: (x) => prod(b.f(x.slice(0, nb)), ...hosts.flatMap((h, k) => Array(h.K).fill(sig(neg(fill(h.L, x[nb + k])))))) };
  },
  'maxwell-stefan': (r) => mixture(r, false),
  'volume-flux': (r) => mixture(r, true),
};
const hop = (r, law, L, own) => {
  const k = r.log(-9, 0), y = logit(r), a = wide(r, -5, 5), zl = num(level(L, y)), root = (z) => { const x = fill(L, z); return sqrt(mul(sig(x), sig(neg(x)))); };
  return { law, loose: 1e-10, p: arr(k, own), x: arr(zl, zl - a, a), f: ([u, v, d]) => prod(k, root(u), root(v), sub(exp(div(d, 2)), exp(neg(div(d, 2))))) };
};
// Maxwell and Stefan's equations solved as written: x_j N_i − x_i N_j over Đ_ij summed, its frame Σ w_i J_i = 0
function mixture(r, carried) {
  const m = r.pick([2, 3, 3, 4]), frame = r.chance(0.5) ? 1 : 0, solvent = 0, w = Array.from({ length: m }, () => r.log(-5, -4)), refs = w.map(() => r.log(1, 4)), Dm = Array.from({ length: m }, () => Array(m).fill(0)), h1 = r.log(4, 9);
  for (let i = 0; i < m; i++) for (let j = 0; j < i; j++) Dm[i][j] = Dm[j][i] = r.log(-12, -4.5);
  // (the species of no volume: never all but the flux's own, whose flux is then nothing, and its slopes the sum's rounding)
  const own = Math.floor(r.u(0, m));
  if (frame) for (let k = 0, left = m; k < m; k++) if (k !== own && left > 2 && r.chance(0.3)) { w[k] = 0; left--; }
  const x = w.flatMap(() => { const a = r.chance(0.8) ? r.u(-12, 2) : r.u(-30, 2), e = wide(r, -3, 3), d = wide(r, -3, 3); return [a, a + e - d, e, d]; }), es = w.map((_, k) => x[4 * k + 2]);
  const f = (v) => {
    const L = w.map((_, k) => mul(refs[k], exp(v[4 * k]))), R = w.map((_, k) => mul(refs[k], exp(v[4 * k + 1]))), phi = (e) => (sign(e) ? div(expm1(e), e) : big(1));
    const c = w.map((_, k) => (es[k] <= 0 ? prod(L[k], bernoulli(v[4 * k + 3]), phi(v[4 * k + 2])) : prod(R[k], bernoulli(neg(v[4 * k + 3])), phi(neg(v[4 * k + 2]))))), cT = div(sum(...L, ...R), 2);
    const a = c.map((ck, k) => (frame ? mul(w[k], ck) : k === solvent ? ck : big(0))), aT = sum(...a), q = c.map((ck, k) => neg(prod(h1, ck, v[4 * k + 2]))), qT = sum(...q);
    // (M + a·aᵀ/scale)·u = q − a·Σq/Σa: the frame's condition aᵀu = 0 folded in
    const A2 = w.map((_, i) => w.map((__, j) => { let t = mul(div(mul(a[i], a[j]), aT), 1e9); if (i !== j) t = sub(t, div(mul(c[i], c[j]), mul(cT, Dm[i][j]))); else for (let k = 0; k < m; k++) if (k !== i) t = add(t, div(mul(c[i], c[k]), mul(cT, Dm[i][k]))); return t; })), b = q.map((qk, k) => sub(qk, div(mul(a[k], qT), aT)));
    for (let k = 0; k < m; k++) for (let i = k + 1; i < m; i++) { const t = div(A2[i][k], A2[k][k]); for (let j = k; j < m; j++) A2[i][j] = sub(A2[i][j], mul(t, A2[k][j])); b[i] = sub(b[i], mul(t, b[k])); }
    const u = Array(m);
    for (let i = m - 1; i >= 0; i--) { let t = b[i]; for (let j = i + 1; j < m; j++) t = sub(t, mul(A2[i][j], u[j])); u[i] = div(t, A2[i][i]); }
    if (!carried) return mul(c[own], u[own]);
    const V = sum(...c.map((ck, k) => mul(w[k], ck))), J = sum(...c.map((ck, k) => prod(w[k], ck, u[k])));
    return div(mul(c[own], sub(v[4 * m], J)), V);
  };
  // (the matrix's frame: Σ w̄ J isn't 0 there; the volume's, it is by construction)
  return { law: carried ? M.volumeFlux : M.maxwellStefan, loose: 1e-9, floor: 1e-5 * h1 * Math.max(...w.map((_, k) => refs[k] * Math.exp(Math.max(x[4 * k], x[4 * k + 1])))), p: arr(h1, m, own, frame, solvent, w, refs, Dm.flat()), x: arr(x, carried ? [wide(r, -1e-4, 1e-4)] : []), f };
}

// --- what isn't a law's value and slopes: each → [[what, got, true, size], …], an error |got − true| over size, 0 at best; bound its own
const special = {
  // an occupancy at a level, to its y = ln(θ/(1 − θ)): both θ and 1 − θ
  frumkin: (r) => { const g = wide(r, -3.999, r.chance(0.8) ? 60 : 1000), L = lattices.frumkin(g), y = logit(r); return inverted(L, y, (z, out) => A.coverage(z, g, out), { g, y }, r, (x) => g * x); },
  'redlich-kister': (r) => { const As = rkDraw(r), L = lattices.rk(As), y = logit(r); return inverted(L, y, (z, out) => S.rkOccupancy(z, [4, 1, 1, 1, As.length, ...As], out), { As, y }, r, (x) => excess(As, x) - excess(As, 0)); },
  table: (r) => { const t = tableOf(r, O.ocvTable, RT, F), y = logit(r); return inverted(lattices.table(t.p), y, (z, out) => O.tableCoverage(t.p, 0, z, out), { table: t.name, knots: t.x.length, y }, r, (x) => cubic(t.p, x)); },
  // the curve itself: through its points, and its slopes Fritsch and Carlson's (written again here)
  'table-curve': (r) => {
    const t = tableOf(r, O.ocvTable, RT, F), { p, x, E, mu0 } = t, N = x.length, out = new Float64Array(2), k = Math.floor(r.u(0, N)), z = O.tableZeta(p, 0, x[k], out)[0], Ek = -(z * RT + mu0) / F, rs = x.map((v, q) => (-F * E[q] - mu0) / RT - Math.log(v / (1 - v))), del = x.slice(1).map((v, q) => (rs[q + 1] - rs[q]) / (v - x[q])), h = x.slice(1).map((v, q) => v - x[q]);
    const j = 1 + Math.floor(r.u(0, N - 2)), mean = del[j - 1] * del[j] > 0 ? (3 * (h[j] + h[j - 1])) / ((2 * h[j] + h[j - 1]) / del[j - 1] + (h[j] + 2 * h[j - 1]) / del[j]) : 0;
    return { at: { table: t.name, N, k, j }, bound: 1e-9, said: [['E at a knot', Ek, E[k], 1], ...(N > 2 ? [['slope at a knot', p[1 + 2 * N + j], mean, Math.abs(mean) + 1e-3]] : [])] };
  },
  // a table the definition takes has one filling at each level, and one it refuses hasn't
  'table-taken': (r) => {
    let said = null;
    const t = TABLES[r.pick(Object.keys(TABLES))](r), p = (() => { try { return O.ocvTable({ x: t.x, E: t.E }, 0, RT, 'ocv', (m) => { throw new Error(m); }); } catch (e) { said = e.message; return null; } })();
    if (!p) { if (!/flat or turns back/.test(said)) return { at: { table: t.name, N: t.x.length }, said: [], skipped: true }; }
    // (its least slope, dζ/dy, sampled in each interval and past the ends, the curve made here where the definition made none)
    const c = p ?? curveOf(t), N = c[0], least = leastSlope(c, N);
    return { at: { table: t.name, N, least, said }, bound: 0.5, said: [[p ? 'taken' : 'refused', (p ? least > 0 : least < 1e-6) ? 0 : 1, 0, 1]] };
  },
  'excess-taken': (r) => {
    const As = Array.from({ length: 1 + Math.floor(r.u(0, 5)) }, () => r.u(-1, 1) * r.log(-1, 1.7)), q = S.rkConvex(As), g1 = (x) => { const u = 1 - 2 * x; let a = 0, b = 0, c = 0; for (let k = 0; k < As.length; k++) { a += As[k] * u ** k; if (k > 0) b += k * As[k] * u ** (k - 1); if (k > 1) c += k * (k - 1) * As[k] * u ** (k - 2); } return 1 + x * (1 - x) * (-2 * a - 4 * u * b + (1 - u * u) * c); };
    let least = Infinity;
    for (let k = 1; k < 40000; k++) least = Math.min(least, g1(k / 40000));
    return { at: { As, least, q }, bound: 1e-5, said: [['least slope', Math.min(q.least, 1), Math.min(least, 1), 1 + Math.abs(least)]] };
  },
  'debye-huckel': (r) => {
    const q = models.debye(r), c = new Float64Array(q.m), K = new Float64Array(q.m * q.m), { c: so } = q.conc(q.zs.map(big)), z4 = q.stiff * (1 + Math.max(...q.zs.map(Math.abs)));
    S.evaluate(q.M, q.zs, c, K);
    return { at: { M: [...q.M], zs: q.zs, stiff: q.stiff }, said: Array.from(c, (v, i) => [`c${i}`, v, num(so[i]), num(so[i]) * (1 + z4)]) };
  },
  'fermi-integral': (r) => {
    const x = r.pick([r.u(-40, 60), r.u(-3, 52), r.u(45, 600)]), half = r.chance(0.5), got = half ? FD.fermiHalf(x) : FD.fermiMinusHalf(x);
    // (past 50 the poles close in on the axis: the trapezoid in doubles with as fine a step as they ask)
    const so = x <= 50 ? num(fermi(half)(big(x))) : (() => { const h = 0.02 * Math.sqrt(50 / x) * 0.7, top = Math.sqrt(x + 45); let t = 0; for (let k = 0; k * h <= top; k++) { const u = k * h, e = u * u - x, v = (half ? 2 * u * u : 2) / (1 + Math.exp(e)); t += k ? v : v / 2; } return (t * h) / (half ? Math.sqrt(Math.PI) / 2 : Math.sqrt(Math.PI)); })();
    return { slow: 3, at: { x, half }, bound: 1e-12, said: [['𝓕', got, so, so]] };
  },
  'fermi-inverse': (r) => { const x = wide(r, -60, 600), y = FD.fermiHalf(x), back = FD.fermiHalfInverse(y); return { at: { x, y }, bound: 1e-12, said: [['x', back, x, Math.max(1, Math.abs(x))]] }; },
  bernoulli: (r) => { const x = r.pick([r.u(-1, 1), r.u(-700, 700), r.u(0.09, 0.11), wide(r, -40, 40)]), b = num(bernoulli(x)), d = num(B.slope(([v]) => bernoulli(v), [x], 0)); return { at: { x }, bound: 1e-12, said: [['B', BE.bernoulli(x), b, b * (1 + Math.max(0, x))], ['B′', BE.bernoulliDerivative(x), d, Math.abs(d) * (1 + Math.max(0, x))]] }; },
  chidsey: (r) => {
    const lam = r.log(-2, 2.6), a = wide(r, -150, 150), q = MH.mhcIntegral(lam, a), L = MH.mhcLog(lam, a), so = chidsey(lam, big(a)), d = num(B.slope(([v]) => chidsey(lam, v), [a], 0)), I = num(so);
    return { slow: 40, at: { lam, a }, bound: 1e-11, said: [...(I > 1e-290 ? [['I', q.I, I, I * (1 + Math.abs(a))], ['∂I/∂a', q.dI, d, Math.abs(d) + 1e-3 * I]] : []), ['ln I', L.L, num(ln(so)), 1 + Math.abs(a)]] };
  },
  // a store's finite change over a step
  change: (r) => {
    const kind = r.pick(['ideal', 'coverage', 'table-amount', 'model-amount']), q = kind === 'ideal' ? (() => { const s = r.log(-12, 0); return { law: C.ideal, p: arr(s), x: arr(zeta(r)), f: ([z]) => mul(s, exp(z)) }; })() : explicit[kind](r), n = q.x.length, size = r.log(-17, r.chance(0.2) ? 1 : -1), dx = Float64Array.from(q.x, () => r.u(-1, 1) * size), s = new Float64Array(n), x1 = q.x.map((v, k) => v + dx[k]);
    if (q.slow || q.stiff > 10 || (q.stiff && size > 1e-3) || (kind === 'coverage' && q.p[1] < -3.5)) return { at: { kind }, said: [], skipped: true };
    const before = q.law.value(q.p, q.x, s), slopes = Float64Array.from(s), after = q.law.value(q.p, x1, s), got = q.law.change(q.p, dx, before, after, q.x), X = Array.from(q.x, big), so = num(sub(q.f(X.map((v, k) => add(v, dx[k]))), q.f(X)));
    const gross = dx.reduce((t, d, k) => t + Math.abs(d) * Math.max(Math.abs(slopes[k]), Math.abs(s[k])), 0);
    return { at: { kind, p: [...q.p], x: [...q.x], dx: [...dx] }, bound: 1e-7, said: [['change', got, so, gross * (1 + Math.max(...q.x.map(Math.abs))) * (q.stiff ?? 1) + 1e-6 * Math.abs(before) + 1e-300]] }; // (and the amounts' own rounding, past a step of 3e-3)
  },
  // an amount's level, the cold start's seed
  'model-inverse': (r) => {
    const q = r.chance(0.5) ? models.rk(r) : r.chance(0.5) ? models.fermi(r) : models.lattice(r);
    if (q.m > 1) return { at: {}, said: [], skipped: true };
    const s = r.log(-12, 0), slope = new Float64Array(1), c = S.statStore.value(arr(s, 0, [...q.M]), arr(q.zs), slope), z = S.statStore.inverse(arr(s, 0, [...q.M]), c), ex = S.excessAt(q.M, 0, [c / s]), lnc = Math.log(c / s / q.refs[0]);
    const size = 1 + Math.abs(q.zs[0]) + c / slope[0]; // (a full lattice's amount hardly says its level)
    return { at: { M: [...q.M], z: q.zs[0] }, bound: 1e-11, said: c > 0 && slope[0] / c > 1e-9 ? [['ζ', z, q.zs[0], size], ['excess', ex + lnc, q.zs[0], size]] : [] };
  },
  // the analytic diffuse layer: its charge's first integral, each excess and the resistance by a quadrature of their own, and Gauss's law
  layer: (r) => {
    const salt = layerDraw(r), { n, z, c, s } = salt, u = D.diffuseUnits(78 * 8.8541878128e-12, RT, F), out = D.diffuseLayer(c, z, n, s, u, D.diffuseScratch(n)), G = (t) => sum(...Array.from(c, (v, j) => mul(v, sub(add(expm1(neg(mul(z[j], t))), mul(z[j], t)), 0)))), q = num(neg(prod(u.B, Math.sign(s), sqrt(G(s)))));
    const res = D.layerResistance(c, z, n, s, u.A, z[0], { dKdc: new Float64Array(n) }), panel = layerBy(c, z, n, s, u);
    const said = [['q', out.q, q, Math.abs(q)], ['K', res.K, panel.K, Math.abs(panel.K)], ['Gauss', F * Array.from(out.gam).reduce((t, g, i) => t + z[i] * g, 0), q, Array.from(out.gam).reduce((t, g, i) => t + Math.abs(F * z[i] * g), 0)]];
    for (let i = 0; i < n; i++) said.push([`Γ${i}`, out.gam[i], panel.gam[i], Math.abs(panel.gam[i])], [`∂Γ${i}/∂s`, out.dgds[i], panel.dgds[i], Math.abs(panel.dgds[i])]);
    return { at: { z: [...z], c: [...c], s }, bound: 1e-9, said };
  },
  // a drawn rate is the root of its own equation, g in 240 bits changing sign across it
  drawn: (r) => {
    const { n, z, c, s } = layerDraw(r), u = D.diffuseUnits(78 * 8.8541878128e-12, RT, F), mhc = r.chance(0.3), m = r.pick([1, 2, 2]), nu = m === 1 ? [r.pick([-1, 1, -2])] : [-1, r.pick([1, 1, 2])], Ds = nu.map(() => r.log(-11, -8)), ion = nu.map((_, k) => (k < n && r.chance(0.8) ? k : -1)), refs = Array.from(c, () => 1000), k0 = r.log(-12, 1), alpha = mhc ? r.u(8, 60) : r.u(0.2, 0.8), a = r.chance(0.7) ? wide(r, -25, 25) : wide(r, -120, 120);
    const e = nu.map((v) => (v < 0 ? -v * (1 - alpha) : v * alpha)), head = mhc ? [MH.mhcIntegral(alpha, 0).I] : e, p = arr(k0, alpha, m, head, nu, Ds, ion, n, u.A, refs, [...z]), zp = nu.map((_, k) => (ion[k] < 0 ? r.u(-12, 0) : Math.log(c[ion[k]] / 1000) - z[ion[k]] * s)), x = arr(zp, a, s, Array.from(c, (v) => Math.log(v / 1000)));
    const X = Array.from(x, big), sl = new Float64Array(x.length), got = (mhc ? W.marcusDrawn : W.butlerVolmerDrawn).value(p, x, sl), kap = nu.map((_, k) => (ion[k] < 0 ? 0 : Math.max(0, D.layerResistance(Float64Array.from(c), z, n, s, u.A, z[ion[k]], { dKdc: new Float64Array(n) }).K) / (Ds[k] * 1000 * Math.exp(x[m + 2 + ion[k]]))));
    // its root by bisection in 240 bits, between 0, the undrawn rate and where a factor runs out
    const root = (y) => {
      const part = (w) => exp(sum(...nu.map((v, k) => (v * w > 0 ? mul(Math.abs(v), y[k]) : big(0))))), aa = y[m], f = mhc ? prod(div(k0, head[0]), part(-1), chidsey(alpha, sum(aa, ...nu.map((v, k) => mul(v, y[k]))))) : prod(k0, exp(sum(...nu.map((_, k) => mul(e[k], y[k])))), exp(mul(alpha, aa))), b = mul(f, exp(neg(aa))), bare = sub(f, b);
      let lo = sign(bare) < 0 ? bare : big(0), hi = sign(bare) > 0 ? bare : big(0);
      nu.forEach((v, k) => { if (!kap[k]) return; const edge = div(-1, mul(v, kap[k])); if (v > 0) { if (B.cmp(edge, lo) > 0) lo = edge; } else if (B.cmp(edge, hi) < 0) hi = edge; });
      const g = (R) => { const side = (w) => prod(...nu.flatMap((v, k) => (v * w > 0 ? Array(Math.abs(v)).fill(add(1, prod(v, kap[k], R))) : []))); return sum(R, neg(mul(f, side(-1))), mul(b, side(1))); };
      for (let j = 0; j < 230; j++) { const mid = div(add(lo, hi), 2); if (sign(g(mid)) > 0) hi = mid; else lo = mid; }
      return div(add(lo, hi), 2);
    };
    const so = num(root(X)), out = [];
    if (!(Math.abs(so) < 1e250)) return { at: {}, said: [], skipped: true };
    const near = X.slice(0, m + 1).map((_, j) => num(B.slope((y) => root(y), X.slice(0, m + 1), j))), size = Math.abs(so) + near.reduce((t, q, j) => t + Math.abs(q * x[j]), 0) + 1e-290, most = Math.max(...near.map(Math.abs));
    out.push(['rate', got, so, size * 1e2], ...near.map((q, j) => [`slope ${j}`, sl[j], q, (Math.abs(q) * (1 + Math.abs(x[j])) + 1e-3 * most + 1e-3 * Math.abs(so)) * 1e2 + 1e-290]));
    // (the rest by its own differences, off s = 0, where a layer that gathers starts to repel: a corner, K read as no less than 0)
    const j = m + 1 + Math.floor(r.u(0, n + 1)), slope = () => { const h = 1e-5, at = (d) => { const y = Float64Array.from(x); y[j] += d; return (mhc ? W.marcusDrawn : W.butlerVolmerDrawn).value(p, y, new Float64Array(x.length)); }; return (8 * (at(h) - at(-h)) - (at(2 * h) - at(-2 * h))) / (12 * h); };
    if (Math.abs(s) > 1e-3 && Math.abs(so) > 1e-280) out.push([`slope ${j}, by differences`, sl[j], slope(), (Math.abs(so) + most + Math.abs(sl[j])) * 1e6]);
    return { slow: mhc ? 8 : 0, at: { mhc, p: [...p], x: [...x], got }, bound: 1e-12, said: out };
  },
};
// (the same formulas in doubles)
const excess = (As, x) => { const u = 1 - 2 * x; return As.reduce((t, a, k) => t + a * (u ** (k + 1) - (k ? 2 * k * x * (1 - x) * u ** (k - 1) : 0)), 0); };
const cubic = (p, x) => {
  const N = p[0];
  if (x <= p[1]) return p[1 + N] + p[1 + 2 * N] * (x - p[1]);
  if (x >= p[N]) return p[2 * N] + p[3 * N] * (x - p[N]);
  let k = 1;
  while (p[k + 1] < x) k++;
  const h = p[k + 1] - p[k], t = (x - p[k]) / h, s = 1 - t;
  return (1 + 2 * t) * s * s * p[k + N] + t * s * s * h * p[k + 2 * N] + t * t * (3 - 2 * t) * p[k + N + 1] - t * t * s * h * p[k + 2 * N + 1];
};
// An inversion at one drawn filling to its last digits, and at ROUNDS more in doubles (r(x) what the law adds to ln(x/(1 − x))): Newton's two-cycles sit at a level in
// thousands, where its steps overshoot the bend of one curve in ten.
const ROUNDS = 400;
function inverted(L, y, law, at, r, rest) {
  const z = num(level(L, y)), out = new Float64Array(3), so = fill(L, big(z));
  law(z, out);
  const th = num(sig(so)), bare = num(sig(neg(so))), h = { m: 1n, e: -70 }, rise = num(mul(sub(level(L, add(so, h)), level(L, sub(so, h))), { m: 1n, e: 69 })), per = th * bare; // dζ/dy, and dθ/dy
  // (an ulp of the level moves y by that over dζ/dy; the size of what it adds up)
  const amid = 1 + (Math.abs(z) + Math.abs(L.hi) + Math.abs(L.lo)) / rise, size = (v) => v + per * amid;
  const got = [...out];
  let far = 0, where = 0.5, back = 0.5;
  for (let k = 0; k < ROUNDS; k++) { const x = r.u(0.0005, 0.9995), v = rest(x); law(Math.log(x / (1 - x)) + v, out); const err = Math.abs(out[0] - x) / (1 + Math.abs(v)); if (!(err <= far)) { far = err; where = x; back = out[0]; } }
  return { at: { ...at, z, got, so: [th, bare, per / rise], where }, bound: 1e-12, said: [['θ, in doubles', back, where, (1 + Math.abs(rest(where))) * 1e2], ['θ', got[0], th, size(th)], ['1 − θ', got[1], bare, size(bare)], ['dθ/dζ', got[2], per / rise, ((per / rise) * amid * (1 + (Math.abs(L.hi) + Math.abs(L.lo)) / rise)) * 100]] };
}
const curveOf = ({ x, E }) => { const rs = x.map((v, k) => (-F * E[k]) / RT - Math.log(v / (1 - v))), N = x.length, h = x.slice(1).map((v, k) => v - x[k]), del = h.map((v, k) => (rs[k + 1] - rs[k]) / v), end = (a, b, p, q) => { if (N === 2) return a; const s = ((2 * p + q) * a - p * b) / (p + q); return s * a <= 0 ? 0 : a * b <= 0 && Math.abs(s) > 3 * Math.abs(a) ? 3 * a : s; }; return [N, ...x, ...rs, end(del[0], del[1], h[0], h[1]), ...x.slice(1, -1).map((_, q) => { const k = q + 1; return del[k - 1] * del[k] > 0 ? (3 * (h[k] + h[k - 1])) / ((2 * h[k] + h[k - 1]) / del[k - 1] + (h[k] + 2 * h[k - 1]) / del[k]) : 0; }), end(del[N - 2], del[N - 3], h[N - 2], h[N - 3])]; };
function leastSlope(p, N) {
  const out = new Float64Array(2), at = (x) => O.tableZeta(p, 0, x, out)[1] * x * (1 - x), knots = [0, ...p.slice(1, 1 + N), 1];
  let least = Infinity;
  for (let k = 0; k + 1 < knots.length; k++) for (let j = k ? 0 : 1; j < 60; j++) least = Math.min(least, at(knots[k] + ((knots[k + 1] - knots[k]) * j) / 60));
  return least;
}
// (a neutral bulk of two to four ions, and the layer's drop)
function layerDraw(r) {
  const n = r.pick([2, 2, 3, 4]), z = Float64Array.from({ length: n }, (_, k) => (k % 2 ? -1 : 1) * r.pick([1, 1, 2, 3])), c = Float64Array.from({ length: n }, () => r.log(-2, 3)), q = [0, 0];
  for (let k = 0; k < n; k++) q[k % 2] += Math.abs(z[k]) * c[k];
  for (let k = 1; k < n; k += 2) c[k] *= q[0] / q[1];
  return { n, z, c, s: wide(r, -20, 20) || 1e-9 };
}
// its integrals over t = s·v² (1600 of Simpson's, and 800, extrapolated), each integrand from expm1
function layerBy(c, z, n, s, { A: a }) {
  const N = 1600, gam = new Float64Array(n), dgds = new Float64Array(n), R = (t) => { let v = 0; for (let j = 0; j < n; j++) { const x = z[j] * t; v += Math.abs(x) < 1e-2 ? c[j] * z[j] * z[j] * (0.5 - x / 6 + (x * x) / 24 - (x * x * x) / 120 + x ** 4 / 720) : (c[j] * (Math.expm1(-x) + x)) / (t * t); } return Math.sqrt(v); }, E = (x, t) => (t === 0 ? -x : Math.expm1(-x * t) / t);
  let K = 0;
  const simpson = (k, all) => (k % 1 ? 0 : (k === 0 || k === all ? 1 : k % 2 ? 4 : 2) / (3 * all));
  for (let k = 0; k <= N; k++) { const v = k / N, t = s * v * v, w = ((16 * simpson(k, N) - simpson(k / 2, N / 2)) / 15) * 2 * s * v, root = R(t); for (let i = 0; i < n; i++) gam[i] += (w * c[i] * a * E(z[i], t)) / root; K += (w * a * E(-z[0], t)) / root; }
  for (let i = 0; i < n; i++) dgds[i] = (c[i] * a * E(z[i], s)) / R(s);
  return { gam, dgds, K };
}

// --- one point of a law: { at, worst: [what, error over its size, got, true], bound } (null where it can't be judged)
const BOUND = 1e-12; // (some 4,000 ulps of the law's own conditioning)
export const NAMES = [...Object.keys(explicit), ...Object.keys(special)];
export function point(name, k) {
  const r = rng(hash(`law ${name}`) + k);
  if (special[name]) {
    const { at, said, bound = BOUND, skipped } = special[name](r);
    if (skipped) return null;
    let worst = ['nothing', 0, 0, 0];
    for (const [what, got, so, size] of said) { const err = Object.is(got, so) ? 0 : Math.abs(got - so) / size; if (!(err <= worst[1])) worst = [what, err, got, so]; }
    return { at, worst, bound };
  }
  const { law, p, x, f, stiff = 1, loose = BOUND, floor = 0 } = explicit[name](r), n = x.length, slopes = new Float64Array(n).fill(NaN), got = law.value(p, x, slopes), X = Array.from(x, big), v = num(f(X)), so = X.map((_, j) => num(B.slope(f, X, j)));
  const at = { law: law.name, p: [...p], x: [...x] };
  // (past a double's range the law may say ±∞, or 0)
  if (!(Math.abs(v) < 1e280) || so.some((q) => !(Math.abs(q) < 1e280))) return Number.isNaN(got) && !Number.isNaN(v) ? { at, worst: ['value', Infinity, got, v], bound: loose } : null;
  const amid = X.reduce((t, _, j) => t + Math.abs(x[j] * so[j]), 0), most = 1 + Math.max(...x.map(Math.abs), 0), near = so.reduce((t, q) => Math.max(t, Math.abs(q)), Math.abs(v)), tiny = 1e-27 * (1 + Math.max(...p.map(Math.abs), 0)) ** 2 * Math.exp(Math.min(60, Math.max(0, ...x))); // (the differences' own rounding, where a slope is 0)
  let worst = ['value', Math.abs(got - v) / ((Math.abs(v) + amid) * stiff + floor + tiny), got, v];
  if (Number.isNaN(got)) worst[1] = Infinity;
  so.forEach((q, j) => { const err = Math.abs(slopes[j] - q) / ((Math.abs(q) + 1e-3 * near) * most * stiff * stiff + floor + tiny); if (!(err <= worst[1])) worst = [`slope ${j}`, Number.isNaN(err) ? Infinity : err, slopes[j], q]; });
  return { at, worst, bound: loose };
}
// what a law's points cost, in an explicit law's (its formula's quadratures): this many times fewer are drawn
const COST = { marcus: 40, 'model-rate': 10, 'model-flux': 5, 'model-amount': 4, chidsey: 40, 'fermi-integral': 5, 'model-inverse': 4, 'excess-taken': 10, layer: 4, drawn: 2, 'hop-table': 3, vacant: 3, 'debye-huckel': 1, 'maxwell-stefan': 5, 'volume-flux': 5, 'table-taken': 3 };
export function sweep(name, n, start = 0, part = [0, 1]) {
  const count = Math.ceil(n / (COST[name] ?? 1)), bad = [];
  let judged = 0, skipped = 0, worst = { k: -1, err: 0, what: '' };
  for (let k = start + part[0]; k < start + count; k += part[1]) {
    const q = point(name, k);
    if (!q) { skipped++; continue; }
    judged++;
    const [what, err, got, so] = q.worst;
    if (!(err <= worst.err)) worst = { k, err, what };
    if (!(err <= q.bound)) bad.push({ k, what, err, got, so });
  }
  return { name, judged, skipped, worst, bad };
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const valued = ['--n', '--jobs', '--case', '--from', '--tree', '--part'], only = argv.filter((a, k) => !a.startsWith('--') && !valued.includes(argv[k - 1])), names = only.length ? only : NAMES, n = +flag('n', 2000), start = +flag('from', 0), jobs = +flag('jobs', 1);
  for (const name of names) if (!NAMES.includes(name)) throw new Error(`no law '${name}' (${NAMES.join(', ')})`);
  if (flag('case')) console.log(JSON.stringify(point(names[0], +flag('case')), null, 1));
  else if (flag('part')) { const part = flag('part').split('/').map(Number); for (const name of names) console.log(JSON.stringify(sweep(name, n, start, part), (_, v) => (typeof v === 'number' && !Number.isFinite(v) ? (v === Infinity ? 1e308 : String(v)) : v))); } else {
    const t0 = performance.now(), parts = jobs === 1 ? [names.map((name) => sweep(name, n, start))] : await Promise.all(Array.from({ length: jobs }, (_, a) => new Promise((done, fail) => { let out = ''; const p = spawn(process.execPath, [fileURLToPath(import.meta.url), ...argv, '--part', `${a}/${jobs}`], { stdio: ['ignore', 'pipe', 'inherit'] }); p.stdout.on('data', (d) => { out += d; }); p.on('close', (code) => (code ? fail(new Error(`a worker ended with ${code}`)) : done(out.trim().split('\n').map((l) => JSON.parse(l))))); })));
    let total = 0, wrong = 0;
    for (const name of names) {
      const of = parts.map((p) => p.find((q) => q.name === name)), judged = of.reduce((t, q) => t + q.judged, 0), skipped = of.reduce((t, q) => t + q.skipped, 0), bad = of.flatMap((q) => q.bad).sort((a, b) => b.err - a.err), worst = of.map((q) => q.worst).reduce((a, b) => (b.err > a.err ? b : a));
      total += judged; wrong += bad.length;
      console.log(`${name.padEnd(17)} ${String(bad.length).padStart(6)} out of bound of ${judged} judged${skipped ? ` (${skipped} not)` : ''}; the worst ${Number(worst.err).toExponential(1)}, its ${worst.what} (--case ${worst.k})`);
      for (const b of bad.slice(0, 5)) console.log(`    case ${b.k}: ${b.what} ${b.got}, and it is ${b.so} (${Number(b.err).toExponential(1)})`);
    }
    console.log(`\n${wrong} of ${total} points out of bound, ${names.length} laws, ${((performance.now() - t0) / 1000).toFixed(0)} s`);
    if (wrong) process.exitCode = 1;
  }
}
