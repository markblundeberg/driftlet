// An insertion host's open-circuit-voltage table (1.x's statistics ocv, src/statistics.js
// tableOccupancy): a host's inserted species given by its measured OCV E(θ) in place of Frumkin's
// isotherm (host.js). Plain numbers throughout, so a definition with a table posts to a Worker, and
// its compiled laws carry the table in their params.
//
// CONTRACT
//
// The table: { x, E, muRef = 0, z = 1 }, x the site fraction θ (strictly increasing in (0, 1)), E the
// host's potential (V) against a reference in which the inserted species has μ = muRef (J/mol): μ(θ) =
// muRef − z·F·E(θ), z the charge of the ion that brings it in (Li⁺: 1, E against Li/Li⁺ with muRef 0
// on the usual convention). Read as ζ = (μ − μ°)/RT = ln(θ/(1 − θ)) + r(θ): the residual r (the host's
// non-ideality) is Fritsch–Carlson's shape-preserving cubic (PCHIP) through the knots' residuals,
// continued linearly beyond the end knots, so θ ∈ (0, 1) at any ζ and an ideal or regular-solution
// (Frumkin) table is reproduced exactly (a linear residual is PCHIP's own). μ° (the species' mu0) then
// shapes nothing: it is the reference a reaction's rate reads the species' activity e^ζ against.
//
// ocvTable(table, mu0, RT, path, fail) → p, a Float64Array [N, x…, r…, d…, r_min, r_max] (d the knots'
//   slopes of r): refused (fail(message)) where ζ(θ) is not strictly increasing, dζ/dy = 1 + θ(1 − θ)·
//   r′(θ) ≤ 1e-9 anywhere on (0, 1) (y = ln(θ/(1 − θ))): exactly rather than sampled, at its least in
//   each interval (a quartic in the interval's t), through both linear ends, and at every knot. A
//   two-phase plateau (E flat) fails it, and is planned.
// tableZeta(p, o, θ, out) → out [ζ, dζ/dθ], its table at p[o…].
// tableRise(p, o, x, d, out) → out [r(x + d) − r(x), r′(x + d)], each interval's cubic differenced as the polynomial it
//   is, so that a small d keeps its digits (kernels/path.js occupancyChange: a store's finite change).
// tableCoverage(p, o, ζ, out) → out [θ, 1 − θ, dθ/dζ]: Newton in y on y + r(θ(y)) = ζ, kept strictly
//   inside the bracket y ∈ [ζ − r_max, ζ − r_min] (r_min, r_max r's least and most over [0, 1]: the
//   knots', the linear ends' at 0 and 1, and a fine sampling), bisecting where a step leaves it or the
//   bracket stops shrinking, to the last bit. dθ/dζ = θ(1 − θ)/(1 + θ(1 − θ)·r′(θ)) > 0.
import { FARADAY } from './constants.js';

const sig = (y) => (y >= 0 ? 1 / (1 + Math.exp(-y)) : Math.exp(y) / (1 + Math.exp(y)));
const logit = (x) => Math.log(x / (1 - x));

// r(θ) and r′(θ) of the table at p[o…], into out [r, r′]
function residual(p, o, x, out) {
  const N = p[o], X = o + 1, R = X + N, D = R + N;
  if (x <= p[X]) { out[0] = p[R] + p[D] * (x - p[X]); out[1] = p[D]; return out; }
  if (x >= p[X + N - 1]) { out[0] = p[R + N - 1] + p[D + N - 1] * (x - p[X + N - 1]); out[1] = p[D + N - 1]; return out; }
  let lo = 0, hi = N - 2;
  while (lo < hi) {
    const m = (lo + hi + 1) >> 1;
    if (p[X + m] <= x) lo = m; else hi = m - 1;
  }
  const k = lo, h = p[X + k + 1] - p[X + k], t = (x - p[X + k]) / h, t2 = t * t, t3 = t2 * t;
  const r0 = p[R + k], r1 = p[R + k + 1], d0 = p[D + k], d1 = p[D + k + 1];
  out[0] = (2 * t3 - 3 * t2 + 1) * r0 + (t3 - 2 * t2 + t) * h * d0 + (-2 * t3 + 3 * t2) * r1 + (t3 - t2) * h * d1;
  out[1] = ((6 * t2 - 6 * t) * r0 + (3 * t2 - 4 * t + 1) * h * d0 + (-6 * t2 + 6 * t) * r1 + (3 * t2 - 2 * t) * h * d1) / h;
  return out;
}

const rq = new Float64Array(2);
export function tableZeta(p, o, x, out = new Float64Array(2)) {
  residual(p, o, x, rq);
  out[0] = logit(x) + rq[0];
  out[1] = 1 / (x * (1 - x)) + rq[1];
  return out;
}

export function tableCoverage(p, o, zeta, out) {
  const N = p[o], lo0 = zeta - p[o + 1 + 3 * N + 1], hi0 = zeta - p[o + 1 + 3 * N];
  let lo = lo0, hi = hi0, width = hi - lo, y = Math.min(Math.max(zeta - residual(p, o, 0.5, rq)[0], lo), hi);
  for (let k = 0; k < 200; k++) {
    const th = sig(y), u = sig(-y);
    residual(p, o, th, rq);
    const f = y + rq[0] - zeta, d = 1 + th * u * rq[1];
    if (f > 0) hi = Math.min(hi, y); else if (f < 0) lo = Math.max(lo, y); else break;
    const dy = f / d, next = y - dy;
    if (Math.abs(dy) <= 1e-15 * Math.max(1, Math.abs(next)) && next >= lo && next <= hi) { y = next; break; }
    // (a step inside the bracket can still be a two-cycle's, its ends creeping: statistics.js regularOccupancy. Past 12
    // rounds the bracket halves every four, or it's halved here; past 100 every round, so that the cap is never an answer)
    const stalled = k >= 100 || (k >= 12 && k % 4 === 3 && hi - lo > 0.5 * width);
    if (k % 4 === 3) width = hi - lo;
    y = next > lo && next < hi && !stalled ? next : 0.5 * (lo + hi);
    if (hi - lo <= 2 * Number.EPSILON * Math.max(1, Math.abs(y))) break;
  }
  const th = sig(y), u = sig(-y);
  residual(p, o, th, rq);
  out[0] = th; out[1] = u; out[2] = (th * u) / (1 + th * u * rq[1]);
  return out;
}

export function tableRise(p, o, x, d, out) {
  const N = p[o], X = o + 1, R = X + N, D = R + N, up = d > 0 ? 1 : -1;
  // (k the interval x is in, its knots k and k + 1: −1 and N − 1 the straight ends. At a knot, the one d goes into)
  let k = -1;
  for (let hi = N - 1; k < hi;) { const m = (k + hi + 1) >> 1; if (p[X + m] < x || (up > 0 && p[X + m] === x)) k = m; else hi = m - 1; }
  let a = x, left = d, sum = 0;
  for (;;) {
    const end = k < 0 ? 0 : N - 1, wall = up > 0 ? (k < N - 1 ? p[X + k + 1] : Infinity) : k >= 0 ? p[X + k] : -Infinity;
    const here = up * (wall - a - left) >= 0, e = here ? left : wall - a;
    let slope = p[D + end];
    if (k < 0 || k === N - 1) sum += e * slope;
    else {
      const h = p[X + k + 1] - p[X + k], s = a - p[X + k], d0 = p[D + k], d1 = p[D + k + 1], m = (p[R + k + 1] - p[R + k]) / h, c2 = (3 * m - 2 * d0 - d1) / h, c3 = (d0 + d1 - 2 * m) / (h * h);
      sum += e * (d0 + c2 * (2 * s + e) + c3 * (3 * s * (s + e) + e * e));
      slope = d0 + (s + e) * (2 * c2 + 3 * c3 * (s + e));
    }
    if (here) { out[0] = sum; out[1] = slope; return out; }
    left -= e; a = wall; k += up;
  }
}

// The real roots of A t² + B t + C (A or B may be 0), without cancellation.
function quadraticRoots(A, B, C) {
  if (A === 0) return B === 0 ? [] : [-C / B];
  const disc = B * B - 4 * A * C;
  if (disc < 0) return [];
  const q = -0.5 * (B + (B < 0 ? -1 : 1) * Math.sqrt(disc));
  return q === 0 ? [0] : [q / A, C / q];
}

export function ocvTable(table, mu0, RT, path, fail) {
  const need = (ok, message) => { if (!ok) fail(message); };
  const isObj = table !== null && typeof table === 'object' && !Array.isArray(table);
  need(isObj && Array.isArray(table.x) && Array.isArray(table.E), `${path} must be { x: [...], E: [...], muRef, z }: site fractions and the host's OCV (V) against a reference where the species' μ is muRef (J/mol, default 0), z the charge of the ion that brings it in (default 1)`);
  for (const k of Object.keys(table)) need(['x', 'E', 'muRef', 'z'].includes(k) || table[k] === undefined, `${path}.${k}: not a field here (x, E, muRef, z)`);
  const { x, E } = table, N = x.length;
  need(N >= 2 && E.length === N, `${path}: x and E need the same length, at least 2 (got ${x.length} and ${E.length})`);
  const muRef = table.muRef ?? 0, z = table.z ?? 1;
  need(Number.isFinite(muRef), `${path}.muRef (J/mol) must be a finite number`);
  need(Number.isInteger(z) && z !== 0, `${path}.z must be a nonzero integer (the charge of the ion that brings the species in), got ${z}`);
  for (let k = 0; k < N; k++) {
    need(typeof x[k] === 'number' && x[k] > 0 && x[k] < 1, `${path}.x[${k}] must be a site fraction in (0, 1), got ${x[k]}`);
    need(k === 0 || x[k] > x[k - 1], `${path}.x must be strictly increasing (x[${k}] = ${x[k]} after ${x[k - 1]})`);
    need(typeof E[k] === 'number' && Number.isFinite(E[k]), `${path}.E[${k}] must be a finite number (V), got ${E[k]}`);
    // (ζ = (muRef − zFE − μ°)/RT rises with θ: −zE does, E falling for a cation's host and rising for an anion's)
    need(k === 0 || z * E[k] < z * E[k - 1], `${path}.E must be strictly ${z > 0 ? 'decreasing' : 'increasing'} with x for an ion of charge ${z} (E[${k}] = ${E[k]} after ${E[k - 1]}; a plateau is two phases, planned)`);
  }
  const rs = x.map((v, k) => (muRef - z * FARADAY * E[k] - mu0) / RT - logit(v));
  const h = [], del = [];
  for (let k = 0; k < N - 1; k++) { h.push(x[k + 1] - x[k]); del.push((rs[k + 1] - rs[k]) / h[k]); }
  // Fritsch–Carlson: the interior knots' weighted harmonic means (flat at a local extremum), the
  // ends' three-point slopes kept shape-preserving
  const d = new Float64Array(N);
  for (let k = 1; k < N - 1; k++) {
    if (del[k - 1] * del[k] <= 0) continue;
    const w1 = 2 * h[k] + h[k - 1], w2 = h[k] + 2 * h[k - 1];
    d[k] = (w1 + w2) / (w1 / del[k - 1] + w2 / del[k]);
  }
  const end = (dl, dn, hl, hn) => {
    if (N === 2) return dl;
    const s = ((2 * hl + hn) * dl - hl * dn) / (hl + hn);
    if (s * dl <= 0) return 0;
    if (dl * dn <= 0 && Math.abs(s) > 3 * Math.abs(dl)) return 3 * dl;
    return s;
  };
  d[0] = end(del[0], del[1], h[0], h[1]);
  d[N - 1] = end(del[N - 2], del[N - 3], h[N - 2], h[N - 3]);
  const p = new Float64Array(1 + 3 * N + 2);
  p[0] = N;
  for (let k = 0; k < N; k++) { p[1 + k] = x[k]; p[1 + N + k] = rs[k]; p[1 + 2 * N + k] = d[k]; }
  // r's range over [0, 1], for the inversion's bracket: the knots', the linear ends' at 0 and 1, and
  // a fine sampling (PCHIP keeps within its knots' hull where monotone; the sampling the rest)
  const out = new Float64Array(2);
  // (by a loop: a table's length spread into a call's arguments overflows the stack past ~1e5)
  let rmin = Infinity, rmax = -Infinity;
  for (const v of rs) { rmin = Math.min(rmin, v); rmax = Math.max(rmax, v); }
  for (let k = 0; k <= 4000; k++) { residual(p, 0, k / 4000, out); rmin = Math.min(rmin, out[0]); rmax = Math.max(rmax, out[0]); }
  p[1 + 3 * N] = rmin - 1; p[2 + 3 * N] = rmax + 1;
  // dζ/dy = 1 + θ(1 − θ)·r′(θ) > 0 everywhere, at its least, exactly (1.x's check): beyond the ends r′ is
  // constant, so the least is at the end's knot or at
  // θ = ½ where that's beyond it; within an interval θ(1 − θ)·h·r′ is a quartic P(t), least at t = 0, 1
  // or a root of the cubic P′ (between P″'s roots P′ is monotone: one root at most, by bisection)
  const g = (v) => 1 + v * (1 - v) * residual(p, 0, v, out)[1];
  const slopeText = z === 1 ? '(RT/F)' : `(RT/(${z}F))`;
  const check = (v) => need(g(v) > 1e-9, `${path}: near x = ${v.toPrecision(6)} the curve is flat or turns back against the ideal-solution slope, ${slopeText}·ln(x/(1 − x)), as on a two-phase plateau (planned): more points alone won't help; give it some of that slope, adding −a·${slopeText}·ln(x/(1 − x)) to E (a = 0.1 passes at points 0.01 apart, less with points closer near the ends)`);
  check(Math.min(x[0], 0.5));
  check(Math.max(x[N - 1], 0.5));
  for (let k = 0; k < N - 1; k++) {
    const a = x[k], b = h[k];
    const W0 = a * (1 - a), W1 = b * (1 - 2 * a), W2 = -b * b;
    const Q0 = b * d[k], Q1 = -6 * rs[k] - 4 * b * d[k] + 6 * rs[k + 1] - 2 * b * d[k + 1], Q2 = 3 * (2 * rs[k] + b * d[k] - 2 * rs[k + 1] + b * d[k + 1]);
    const p1 = W0 * Q1 + W1 * Q0, p2 = W0 * Q2 + W1 * Q1 + W2 * Q0, p3 = W1 * Q2 + W2 * Q1, p4 = W2 * Q2;
    const dP = (t) => p1 + t * (2 * p2 + t * (3 * p3 + t * 4 * p4));
    const ts = [0, ...quadraticRoots(12 * p4, 6 * p3, 2 * p2).filter((t) => t > 0 && t < 1).sort((u, v) => u - v), 1];
    const at = [...ts.slice(1, -1).map((t) => a + t * b), a, x[k + 1]];
    for (let j = 0; j + 1 < ts.length; j++) {
      let lo = ts[j], hi = ts[j + 1], flo = dP(lo);
      if (!(flo * dP(hi) < 0)) continue;
      for (let it = 0; it < 60; it++) {
        const m = 0.5 * (lo + hi), fm = dP(m);
        if (fm * flo > 0) { lo = m; flo = fm; } else hi = m;
      }
      at.push(a + 0.5 * (lo + hi) * b);
    }
    check(at.reduce((m, v) => (g(v) < g(m) ? v : m)));
  }
  return p;
}
