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
// hopTable: the same on a host given by its OCV table (ocv.js), its θ(ζ) the table's: p = [k, the
//   table…]. Fick's flux exactly where the table is ideal (its residual constant); dissipative,
//   antisymmetric, J = −D·c_max·θ(1 − θ)·∂ζ/∂x in the continuum, as hopRate.
// tableStore: the host's lattice amount c_max·vol·θ(ζ) on its OCV table (adsorption.js
//   coverageStore's, its θ(ζ) the table's): input ζ; p = [c_max·vol, the table…]; its inverse the
//   table's ζ(θ), the cold start's seed relation. Convex: dθ/dζ > 0, ocvTable's check.
import { coverage } from './adsorption.js';
import { tableCoverage, tableZeta } from './ocv.js';
import { pathChange } from './kernels/path.js';

const cL = new Float64Array(3), cR = new Float64Array(3), gr = new Float64Array(3);
const frumkin = (p, zeta, out) => coverage(zeta, p[1], out), table = (p, zeta, out) => tableCoverage(p, 1, zeta, out);
const hopValue = (p, x, slope) => hopWith(frumkin, p, x, slope), hopTableValue = (p, x, slope) => hopWith(table, p, x, slope);
function hopWith(cov, p, x, slope) {
  const k = p[0], a = x[2];
  cov(p, x[0], cL);
  cov(p, x[1], cR);
  const sL = Math.sqrt(cL[0] * cL[1]), sR = Math.sqrt(cR[0] * cR[1]);
  const sh = 2 * Math.sinh(a / 2), r = k * sL * sR * sh;
  // d√(θ(1 − θ))/dζ = (1 − 2θ)/(2√(θ(1 − θ)))·dθ/dζ
  slope[0] = k * sR * sh * ((cL[1] - cL[0]) * cL[2]) / (2 * sL);
  slope[1] = k * sL * sh * ((cR[1] - cR[0]) * cR[2]) / (2 * sR);
  slope[2] = k * sL * sR * Math.cosh(a / 2);
  return r;
}
const firstOrder = (v, grad, X, out) => {
  out.fill(0);
  out[0] = v;
  for (let j = 0; j < grad.length; j++) for (let q = 1; q < out.length; q++) out[q] += grad[j] * X[j][q];
  return out;
};
export const hopRate = Object.freeze({
  name: 'hop', version: 1, arity: 3, scratch: 0, affinity: Object.freeze({ input: 2, sign: 1 }),
  value: hopValue,
  dual(p, X, out) {
    return firstOrder(hopValue(p, [X[0][0], X[1][0], X[2][0]], gr), gr, X, out);
  },
});
export const hopTable = Object.freeze({
  name: 'hop-ocv', version: 1, arity: 3, scratch: 0, affinity: Object.freeze({ input: 2, sign: 1 }),
  value: hopTableValue,
  dual(p, X, out) {
    return firstOrder(hopTableValue(p, [X[0][0], X[1][0], X[2][0]], gr), gr, X, out);
  },
});

const tv = new Float64Array(3), ts = new Float64Array(1);
export const tableStore = Object.freeze({
  name: 'ocv-coverage', version: 1, arity: 1, scratch: 0,
  value(p, x, slope) {
    tableCoverage(p, 1, x[0], tv);
    slope[0] = p[0] * tv[2];
    return p[0] * tv[0];
  },
  dual(p, X, out) {
    const v = tableStore.value(p, [X[0][0]], ts);
    return firstOrder(v, ts, X, out);
  },
  // (its inverse, the cold start's seed relation: ζ at an amount)
  inverse(p, amount) {
    return tableZeta(p, 1, amount / p[0])[0];
  },
  pathChange: true,
  change(p, dx, before, after, x0) {
    return pathChange(tableStore.value, p, x0, dx, before, after);
  },
});
