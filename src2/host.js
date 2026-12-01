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
