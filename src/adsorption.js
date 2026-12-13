// Specific adsorption on a face's inner plane: a species bound to the
// plane's sites, its coverage θ ∈ (0, 1) on a site density Γ_s, its μ̄ the plane's,
//     μ̄ = μ° + RT·(ln(θ/(1 − θ)) + g·θ) + zFφ_plane      (Frumkin; g = 0 Langmuir),
// in η = μ̄/RT: ζ = η − zφ̂_plane − μ°/RT = ln(θ/(1 − θ)) + gθ. One adsorbate on a plane (its bare
// fraction 1 − θ); g > −4, where the isotherm is single-valued.
//
// CONTRACT
//
// coverage(ζ, g) → θ, and dθ/dζ = θ(1 − θ)/(1 + gθ(1 − θ)): Redlich–Kister's regular solution
//   (statistics.js regularOccupancy, Ω = −g·RT/2 on its own sites), Newton in
//   y = ln(θ/(1 − θ)) on y + gθ = ζ (its slope 1 + gθ(1 − θ) > 0 for g > −4), safeguarded by a
//   bracket, to the problem's conditioning: y within a few ulps of max(|ζ|, g), θ and 1 − θ that
//   times dθ/dζ. Single-valued for every g > −4 (g > 0 a repulsion).
// The laws (constitutive.js's form):
//   coverageStore    the adsorbed amount Γ_s·θ(ζ) (mol/m²), a store on the adsorbate's balance row
//                    with its charge in the plane's Gauss row: input ζ; p = [Γ_s, g]. Convex in ζ at
//                    any edge cell (a positive coverage). An insertion host's
//                    lattice too (host.js): Γ_s = c_max·vol per node, its species neutral.
//   adsorptionRate   its exchange with its own species beside the plane, r = k·(c/c_ref)·(1 − θ)·
//                    (1 − e^{−a}) (mol/(m²·s), toward the plane), a dissipative channel: inputs (ζ_s of
//                    the species at the outer plane, the adsorbate's ζ, a = η_species − η_adsorbate);
//                    p = [k, g]. On at the plane's concentration onto bare sites, off from the
//                    covered ones (detailed balance by its affinity, exact). For a < 0 written from
//                    its backward rate (constitutive.js's massAction: no underflow against e^{−a}).
//   sited(base, nb, m)  a base law's rate on an electrode's sites (a port's surface): times θ₀^K,
//                    θ₀ = 1/(1 + Σ e^{ζ_s}) over its last m inputs, K its last param; a positive
//                    factor, so the base's second law and affinity input are its own.
// Their duals are first order, from the analytic gradient.

import { regularOccupancy } from './statistics.js';
import { occupancyChange } from './kernels/path.js';

/** θ and dθ/dζ at ζ, for Frumkin's g (> −4), into out [θ, 1 − θ, dθ/dζ]: Redlich–Kister's regular
 * solution on its own sites (statistics.js regularOccupancy, one solver), A = [Ω], Ω = −g·RT/2, c_ref = c_max. */
export function coverage(zeta, g, out = new Float64Array(3)) {
  return regularOccupancy(zeta, g, out);
}

const cv = new Float64Array(3);
function dualOf(value, grad, X, out) {
  out.fill(0);
  out[0] = value;
  for (let k = 0; k < grad.length; k++) for (let q = 1; q < out.length; q++) out[q] += grad[k] * X[k][q];
  return out;
}

/** g·θ's rise over d from any θ, and its slope (kernels/path.js occupancyChange), g at p[o]. */
export function frumkinRise(p, o, x, d, out) {
  out[0] = p[o] * d; out[1] = p[o];
  return out;
}

export const coverageStore = Object.freeze({
  name: 'coverage', version: 1, arity: 1, scratch: 0,
  value(p, x, slope) {
    coverage(x[0], p[1], cv);
    slope[0] = p[0] * cv[2];
    return p[0] * cv[0];
  },
  dual(p, X, out) {
    coverage(X[0][0], p[1], cv);
    return dualOf(p[0] * cv[0], [p[0] * cv[2]], X, out);
  },
  // (its inverse, the cold start's seed relation: ζ at an amount)
  inverse(p, amount) {
    const t = amount / p[0];
    return Math.log(t / (1 - t)) + p[1] * t;
  },
  pathChange: true,
  change(p, dx, before, after, x0) {
    return x0 ? p[0] * occupancyChange(frumkinRise, p, 1, coverage(x0[0], p[1], cv), dx[0], (after - before) / p[0]) : after - before;
  },
});

const rg = new Float64Array(3);
function rateValue(p, x, slope) {
  const k = p[0], g = p[1], a = x[2];
  coverage(x[1], g, cv);
  const bare = cv[1], dbare = -cv[2];
  if (a < 0) {
    const back = k * Math.exp(x[0] - a), r = back * bare * Math.expm1(a);
    slope[0] = r; slope[1] = back * dbare * Math.expm1(a); slope[2] = back * bare;
    return r;
  }
  const fwd = k * Math.exp(x[0]), E = -Math.expm1(-a), r = fwd * bare * E;
  slope[0] = r; slope[1] = fwd * dbare * E; slope[2] = k * Math.exp(x[0] - a) * bare;
  return r;
}
export const adsorptionRate = Object.freeze({
  name: 'adsorption', version: 1, arity: 3, scratch: 0, affinity: Object.freeze({ input: 2, sign: 1 }),
  value: rateValue,
  dual(p, X, out) {
    const x = [X[0][0], X[1][0], X[2][0]];
    const v = rateValue(p, x, rg);
    return dualOf(v, rg, X, out);
  },
});

// A rate on an electrode's sites (a port's surface, definition.js portsOf; 1.x's Langmuir kinetics):
// a base law's rate times θ₀^K, θ₀ = 1/(1 + Σ e^{ζ_s}) the bare fraction of a Langmuir lattice whose
// species' ζ_s = ln(θ_s/θ₀) are its last m inputs, K ≥ 0 its last param. A positive factor, so the
// base's second law is its own (r·A ≥ 0, zero only at A = 0), and its affinity input the base's.
// sited(base, nb, m): inputs (the base's nb, then the m ζ_s), p = [the base's …, K]. Memoised, so one
// (base, nb, m) is one law. Its dual is first order, from the analytic gradient. On a port's surface
// the base reads its prefactor at the coverages (inConcentrations) and K = m − αΔ (features.js).
// (memoised by the base law itself: inConcentrations's laws share a name across their shapes)
const sitedLaws = new WeakMap();
export function sited(base, nb, m) {
  const id = `${nb}/${m}`;
  if (!sitedLaws.has(base)) sitedLaws.set(base, new Map());
  const known = sitedLaws.get(base);
  if (known.has(id)) return known.get(id);
  const xs = new Float64Array(nb), bs = new Float64Array(nb), grad = new Float64Array(nb + m), xv = new Float64Array(nb + m);
  function value(p, x, slope) {
    for (let k = 0; k < nb; k++) xs[k] = x[k];
    const r0 = base.value(p, xs, bs), K = p[p.length - 1];
    // L = ln(1 + Σ e^ζ) = −ln θ₀, without overflow
    let top = 0;
    for (let s = 0; s < m; s++) top = Math.max(top, x[nb + s]);
    let S = Math.exp(-top);
    for (let s = 0; s < m; s++) S += Math.exp(x[nb + s] - top);
    const L = top + Math.log(S), f = Math.exp(-K * L), r = r0 * f;
    for (let k = 0; k < nb; k++) slope[k] = bs[k] * f;
    for (let s = 0; s < m; s++) slope[nb + s] = -K * Math.exp(x[nb + s] - L) * r;
    return r;
  }
  const aff = base.affinity && base.affinity.input < 0 ? Object.freeze({ input: nb + base.affinity.input, sign: base.affinity.sign }) : base.affinity;
  const law = Object.freeze({
    name: `sited-${base.name}-${nb}-${m}`, ...(base.version !== undefined && { version: `1.${base.version}` }), arity: nb + m, scratch: 0, ...(aff && { affinity: aff }),
    value,
    dual(p, X, out) {
      for (let k = 0; k < nb + m; k++) xv[k] = X[k][0];
      return dualOf(value(p, xv, grad), grad, X, out);
    },
  });
  known.set(id, law);
  return law;
}
