// An insertion host (Wave 2B; φ-free): a conductor (its carrier ohmic, no φ) that also holds an
// inserted neutral species, Li⁰ = Li⁺ + e⁻ in the solid, on a lattice of c_max sites per volume,
// its statistics Frumkin's (adsorption.js coverage): μ = μ° + RT·ζ, ζ = ln(θ/(1 − θ)) + gθ, its
// amount per node c_max·vol·θ(ζ) (adsorption.js coverageStore, measure the box).
//
// CONTRACT
//
// hopRate: Li⁰'s exchange between neighbouring nodes, a lattice gas hopping onto free sites,
//   r = k·√(θ_L(1 − θ_L)·θ_R(1 − θ_R))·2·sinh(a/2),  a = η_L − η_R (= ζ_L − ζ_R, one material),
//   k = D·c_max/h (mol/(m²·s)), rightward. It is
//   - Fick's flux exactly at g = 0: the prefactor is (1 − θ_L)(1 − θ_R)·e^{(y_L + y_R)/2}, and
//     with ζ = y that times 2 sinh((y_L − y_R)/2) is θ_L − θ_R, so r = D·c_max·(θ_L − θ_R)/h;
//   - dissipative, r·a ≥ 0, zero only at a = 0, and antisymmetric under L ↔ R;
//   - in the continuum, J = −D·c_max·θ(1 − θ)·∂ζ/∂x, a chemical diffusivity D(1 + gθ(1 − θ)): a
//     mean-field lattice-gas mobility, θ(1 − θ) the excluded-site transition state's (a hop needs an
//     occupied site and a free one). The thermodynamics doesn't imply it at g ≠ 0: another transition
//     state (one that feels the interaction g) gives another D_chem(θ). (Darken's relation is the
//     general D_chem = D*·(the thermodynamic factor), here D* = D(1 − θ), correlation ignored.)
//   inputs (ζ_L, ζ_R, a), each ζ borrowed from its node's store; p = [k, g]. Its dual is first
//   order, from the analytic gradient.
// vacant(base, nb, m, np): a port reaction's rate on the host's sites (features.js port): the base law's
//   (Butler–Volmer's or Marcus–Hush–Chidsey's, its prefactor at each inserted species' activity
//   e^ζ, ζ = ln(θ/(1 − θ)) + gθ) times Π_s (1 − θ_s)^{K_s}, θ_s = coverage(ζ_s, g_s): the transition
//   state takes a site of the lattice, an excluded-site activity coefficient γ‡ = 1/(1 − θ) per
//   inserted Li (Bazant's lattice-gas kinetics, Acc. Chem. Res. 2013; from memory, not opened), so
//   K_s = |ν_s| whichever way the reaction is written. At g = 0 and α = 1/2 the exchange current is
//   F·k0·√(θ(1 − θ)), vanishing at both ends of the lattice (the dilute insertion's √(c(c_max − c))
//   in Doyle–Fuller–Newman's form, from memory), where the activity alone gave √(θ/(1 − θ)),
//   870 times that at θ = 0.999 (the Neon review's §5.3); at g ≠ 0 the occupied state's interaction
//   enters Butler–Volmer's split of the affinity as before, the vacancy factor the transition
//   state's alone. A positive factor, so the base's second law and affinity input are its own.
//   inputs (the base's nb, then the m inserted species' ζ_s), p = [the base's np, g_1, K_1, …, g_m,
//   K_m, then anything an outer law appends (sited's K)]. Memoised per (base, nb, m, np); its dual
//   first order, from the analytic gradient.
import { coverage } from './adsorption.js';

const cL = new Float64Array(3), cR = new Float64Array(3), gr = new Float64Array(3);
function hopValue(p, x, slope) {
  const k = p[0], g = p[1], a = x[2];
  coverage(x[0], g, cL);
  coverage(x[1], g, cR);
  const sL = Math.sqrt(cL[0] * cL[1]), sR = Math.sqrt(cR[0] * cR[1]);
  const sh = 2 * Math.sinh(a / 2), r = k * sL * sR * sh;
  // d√(θ(1 − θ))/dζ = (1 − 2θ)/(2√(θ(1 − θ)))·dθ/dζ
  slope[0] = k * sR * sh * ((cL[1] - cL[0]) * cL[2]) / (2 * sL);
  slope[1] = k * sL * sh * ((cR[1] - cR[0]) * cR[2]) / (2 * sR);
  slope[2] = k * sL * sR * Math.cosh(a / 2);
  return r;
}
export const hopRate = Object.freeze({
  name: 'hop', version: 1, arity: 3, scratch: 0, affinity: Object.freeze({ input: 2, sign: 1 }),
  value: hopValue,
  dual(p, X, out) {
    const v = hopValue(p, [X[0][0], X[1][0], X[2][0]], gr);
    out.fill(0);
    out[0] = v;
    for (let j = 0; j < 3; j++) for (let q = 1; q < out.length; q++) out[q] += gr[j] * X[j][q];
    return out;
  },
});

const vacantLaws = new WeakMap();
export function vacant(base, nb, m, np) {
  const id = `${nb}/${m}/${np}`;
  if (!vacantLaws.has(base)) vacantLaws.set(base, new Map());
  const known = vacantLaws.get(base);
  if (known.has(id)) return known.get(id);
  const xs = new Float64Array(nb), bs = new Float64Array(nb), grad = new Float64Array(nb + m), xv = new Float64Array(nb + m), cv = new Float64Array(3), dl = new Float64Array(m);
  function value(p, x, slope) {
    for (let k = 0; k < nb; k++) xs[k] = x[k];
    const r0 = base.value(p, xs, bs), o = np;
    // ln Π (1 − θ_s)^{K_s}, each 1 − θ from coverage's own (no cancellation near θ = 1), and its slopes
    let L = 0;
    for (let s = 0; s < m; s++) {
      const K = p[o + 2 * s + 1];
      coverage(x[nb + s], p[o + 2 * s], cv);
      L += K * Math.log(cv[1]);
      dl[s] = (-K * cv[2]) / cv[1]; // K·d ln(1 − θ)/dζ
    }
    const f = Math.exp(L), r = r0 * f;
    for (let k = 0; k < nb; k++) slope[k] = bs[k] * f;
    for (let s = 0; s < m; s++) slope[nb + s] = dl[s] * r;
    return r;
  }
  const aff = base.affinity && base.affinity.input < 0 ? Object.freeze({ input: nb + base.affinity.input, sign: base.affinity.sign }) : base.affinity;
  const law = Object.freeze({
    name: `vacant-${base.name}-${nb}-${m}`, ...(base.version !== undefined && { version: `1.${base.version}` }), arity: nb + m, scratch: 0, ...(aff && { affinity: aff }),
    value,
    dual(p, X, out) {
      for (let k = 0; k < nb + m; k++) xv[k] = X[k][0];
      const v = value(p, xv, grad);
      out.fill(0);
      out[0] = v;
      for (let k = 0; k < nb + m; k++) for (let q = 1; q < out.length; q++) out[q] += grad[k] * X[k][q];
      return out;
    },
  });
  known.set(id, law);
  return law;
}
