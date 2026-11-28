// Constitutive laws: a channel's rate or a store's amount as a function of its local physical
// inputs x[0..arity−1] (each an affine form of the unknowns, built by the feature that declares
// it) and fixed parameters p. Each law has two evaluations of one function:
//   value(p, x, slope) → the value, with slope[k] = ∂value/∂x[k] (analytic, stable kernels);
//   dual(p, X, out, t) → the same function on dual registers X[k] into out (t: scratch
//     registers, at least `scratch` of them, each as wide as out), for the probes.
// Neither allocates. A law knows nothing of nodes, slots or rows: the assembler composes its
// slopes with the input forms, and scatters its value by the channel's ν (rule 3).
//
// The laws and their inputs (η = μ̄/RT, φ̂ = Fφ/RT, ζ = η − zφ̂ − μ°/RT):
//   sg          N = −g·c_ref·e^{ζ_L}·B(d)·expm1(e), inputs (ζ_L, e = η_R − η_L, d = z(φ̂_R − φ̂_L) +
//               Δ(μ°/RT − ln c_ref)), p = [g·c_ref]: the Scharfetter–Gummel flux L → R (mol/(m²·s));
//               past SG_FAR, the same flux from the downstream end (kernels/bernoulli.js sgFlux).
//   linear      p[0]·x[0]: a displacement or a capacitor's charge.
//   massAction  r = p[0]·Π_k e^{p[1+k]·ζ_k}·(1 − e^{−a}), inputs (ζ_1 … ζ_m of the reactants, a),
//               p = [k_f·Π c_ref^{|ν|}·measure, |ν_1| … |ν_m|]: mass action, a = −Σν η the
//               affinity in RT.
//   ideal       amount = p[0]·e^{ζ}, p = [measure·c_ref]: a dilute species' stored amount;
//               inverse(p, amount) → ζ, the seed relation the cold start uses.
//   constant    amount = p[0], no inputs: a fixed charge.
import * as dual from './dual.js';
import { sgFlux, SG_FAR } from './kernels/bernoulli.js';

const sgOut = new Float64Array(5);

export const sg = Object.freeze({
  name: 'sg', arity: 3, scratch: 3,
  value(p, x, slope) {
    const zL = x[0], e = x[1], d = x[2];
    const cL = p[0] * Math.exp(zL), cR = p[0] * Math.exp(zL + e - d);
    sgFlux(1, d, e, cL, cR, sgOut);
    const N = sgOut[0];
    slope[0] = N; // through c_L
    slope[1] = -sgOut[3]; // −g·B(d)·c_L·e^{e}
    slope[2] = sgOut[1];
    return N;
  },
  dual(p, X, out, t) {
    const [a, b, c] = t;
    const d = X[2][0];
    if (d < SG_FAR) {
      dual.exp(a, X[0]);
      dual.bernoulli(b, X[2]);
      dual.multiply(a, a, b);
      dual.expm1(c, X[1]);
      dual.multiply(a, a, c);
      return dual.scale(out, a, -p[0]);
    }
    // g·B(−d)·c_R·expm1(−e), c_R = c_ref·e^{ζ_L + e − d}
    dual.add(a, X[0], X[1]);
    dual.subtract(a, a, X[2]);
    dual.exp(a, a);
    dual.scale(b, X[2], -1);
    dual.bernoulli(b, b);
    dual.multiply(a, a, b);
    dual.scale(c, X[1], -1);
    dual.expm1(c, c);
    dual.multiply(a, a, c);
    return dual.scale(out, a, p[0]);
  },
});

export const linear = Object.freeze({
  name: 'linear', arity: 1, scratch: 0,
  value(p, x, slope) {
    slope[0] = p[0];
    return p[0] * x[0];
  },
  dual(p, X, out) {
    return dual.scale(out, X[0], p[0]);
  },
});

export const massAction = Object.freeze({
  name: 'massAction', arity: -1, scratch: 2,
  value(p, x, slope) {
    const m = x.length - 1, a = x[m];
    let log = 0;
    for (let k = 0; k < m; k++) log += p[1 + k] * x[k];
    const forward = p[0] * Math.exp(log);
    const r = forward * -Math.expm1(-a);
    for (let k = 0; k < m; k++) slope[k] = p[1 + k] * r;
    slope[m] = forward * Math.exp(-a);
    return r;
  },
  dual(p, X, out, t) {
    const [s, q] = t, m = X.length - 1;
    s.fill(0);
    for (let k = 0; k < m; k++) {
      dual.scale(q, X[k], p[1 + k]);
      dual.add(s, s, q);
    }
    dual.exp(s, s);
    dual.scale(q, X[m], -1);
    dual.expm1(q, q);
    dual.multiply(s, s, q);
    return dual.scale(out, s, -p[0]);
  },
});

export const ideal = Object.freeze({
  name: 'ideal', arity: 1, scratch: 0,
  value(p, x, slope) {
    const amount = p[0] * Math.exp(x[0]);
    slope[0] = amount;
    return amount;
  },
  dual(p, X, out) {
    dual.exp(out, X[0]);
    return dual.scale(out, out, p[0]);
  },
  inverse(p, amount) {
    return Math.log(amount / p[0]);
  },
});

export const constant = Object.freeze({
  name: 'constant', arity: 0, scratch: 0,
  value(p) {
    return p[0];
  },
  dual(p, X, out) {
    out.fill(0);
    out[0] = p[0];
    return out;
  },
});

export const LAWS = Object.freeze({ sg, linear, massAction, ideal, constant });
