// Specific adsorption on a face's inner plane (Wave 2B, a0-face-design §1): a species bound to the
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
//                    any edge cell (a positive coverage: design §2's last point). An insertion host's
//                    lattice too (host.js): Γ_s = c_max·vol per node, its species neutral.
//   adsorptionRate   its exchange with its own species beside the plane, r = k·(c/c_ref)·(1 − θ)·
//                    (1 − e^{−a}) (mol/(m²·s), toward the plane), a dissipative channel: inputs (ζ_s of
//                    the species at the outer plane, the adsorbate's ζ, a = η_species − η_adsorbate);
//                    p = [k, g]. On at the plane's concentration onto bare sites, off from the
//                    covered ones (detailed balance by its affinity, exact). For a < 0 written from
//                    its backward rate (constitutive.js's massAction: no underflow against e^{−a}).
// Their duals are first order, from the analytic gradient.

import { regularOccupancy } from './statistics.js';
import { pathChange } from './kernels/path.js';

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

export const coverageStore = Object.freeze({
  name: 'coverage', arity: 1, scratch: 0,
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
    return pathChange(coverageStore.value, p, x0, dx, before, after);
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
  name: 'adsorption', arity: 3, scratch: 0, affinity: Object.freeze({ input: 2, sign: 1 }),
  value: rateValue,
  dual(p, X, out) {
    const x = [X[0][0], X[1][0], X[2][0]];
    const v = rateValue(p, x, rg);
    return dualOf(v, rg, X, out);
  },
});
