// Constitutive laws: a channel's rate or a store's amount as a function of its local physical
// inputs x[0..arity−1] (each an affine form of the unknowns, built by the feature that declares
// it) and fixed parameters p. Each law has two evaluations of one function:
//   value(p, x, slope) → the value, with slope[k] = ∂value/∂x[k] (analytic, stable kernels);
//   dual(p, X, out, t) → the same function on dual registers X[k] into out (t: scratch
//     registers, at least `scratch` of them, each as wide as out), for the probes.
// A store, or a calculated displacement channel, also supplies
//   change(p, dx, before, after) → finite change, with dx the difference of affine inputs
//   formed before rounding either endpoint. before and after are the evaluated amounts/rates.
// None allocates. A law knows nothing of nodes, slots or rows: the assembler composes its
// slopes with the input forms, and scatters its value by the channel's ν (rule 3).
// A channel's law names its affinity input, affinity: { input: k, sign } (k < 0 counts from the
// end), so that sign·x[k] is the channel's affinity −Σν·η over its endpoints in RT (−Σν·φ̂ for a
// charge channel): compile checks the channel's input k against its own endpoints' levels
// (layout.js), and the second-law probe reads the affinity from it. A transport law that claims to
// be exact for dilute drift–diffusion says patch: true, and probe.js's patch test holds it to that.
// A law whose value takes either sign (a capacitor's charge) says signed: true: as a store, its
// amount is no scale of its own (near zero charge it is ~0), so advance reads its slope instead,
// for a starting step and an error floor.
//
// The laws and their inputs (η = μ̄/RT, φ̂ = Fφ/RT, ζ = η − zφ̂ − μ°/RT):
//   sg          N = −g·c_ref·e^{ζ_L}·B(d)·expm1(e) = g·c_ref·e^{ζ_R}·B(−d)·expm1(−e), inputs (ζ_L,
//               ζ_R, e = η_R − η_L, d = z(φ̂_R − φ̂_L) + Δ(μ°/RT)), p = [g·c_ref]: the
//               Scharfetter–Gummel flux L → R (mol/(m²·s)) within one material, evaluated and
//               differentiated from the end it comes from.
//   linear      p[0]·x[0]: a displacement or a capacitor's charge.
//   massAction  r = p[0]·Π_k e^{p[1+k]·ζ_k}·(1 − e^{−a}), inputs (ζ_1 … ζ_m of the reactants, a),
//               p = [k_f·Π c_ref^{|ν|}·measure, |ν_1| … |ν_m|]: mass action, a = −Σν η the
//               affinity in RT.
//   ideal       amount = p[0]·e^{ζ}, p = [measure·c_ref]: a dilute species' stored amount;
//               inverse(p, amount) → ζ, the seed relation the cold start uses.
//   constant    amount = p[0], no inputs: a fixed charge.
import * as dual from './dual.js';
import { bernoulli, bernoulliDerivative } from './kernels/bernoulli.js';

// SG with its N(δη − zδφ̂) term on the end the flux comes from. The flux is the same either way,
// N = −g·c_L·B(d)·expm1(e) = g·c_R·B(−d)·expm1(−e), but the slopes are not: anchored on the
// downstream end, ∂N/∂η_upstream is the difference of two terms of size g·c·B·e^{|e|} and cancels
// to 0 from |e| ≈ 37 (the foundation review, §8). Upstream, each slope is one term, and the
// expm1 factor stays in [−1, 0], so neither factor overflows and no far-drift branch is needed
// (B underflows gracefully against a barrier).
export const sg = Object.freeze({
  name: 'sg', arity: 4, scratch: 3, affinity: Object.freeze({ input: 2, sign: -1 }), // e = η_R − η_L = −A
  patch: true, // exact for drift–diffusion: probe.js's patch test asks it
  // inputs (ζ_L, ζ_R, e = η_R − η_L, d = z(φ̂_R − φ̂_L) + Δ(μ°/RT)), p = [g·c_ref]
  value(p, x, slope) {
    const e = x[2], d = x[3];
    if (e <= 0) { // from the left
      const c = p[0] * Math.exp(x[0]), b = bernoulli(d), E = Math.expm1(e), N = -c * b * E;
      slope[0] = N; slope[1] = 0; slope[2] = -c * b * Math.exp(e); slope[3] = -c * bernoulliDerivative(d) * E;
      return N;
    }
    const c = p[0] * Math.exp(x[1]), b = bernoulli(-d), E = Math.expm1(-e), N = c * b * E;
    slope[0] = 0; slope[1] = N; slope[2] = -c * b * Math.exp(-e); slope[3] = -c * bernoulliDerivative(-d) * E;
    return N;
  },
  dual(p, X, out, t) {
    const [a, b, c] = t;
    if (X[2][0] <= 0) {
      dual.exp(a, X[0]);
      dual.bernoulli(b, X[3]);
      dual.multiply(a, a, b);
      dual.expm1(c, X[2]);
      dual.multiply(a, a, c);
      return dual.scale(out, a, -p[0]);
    }
    dual.exp(a, X[1]);
    dual.scale(b, X[3], -1);
    dual.bernoulli(b, b);
    dual.multiply(a, a, b);
    dual.scale(c, X[2], -1);
    dual.expm1(c, c);
    dual.multiply(a, a, c);
    return dual.scale(out, a, p[0]);
  },
});

export const linear = Object.freeze({
  name: 'linear', arity: 1, scratch: 0, signed: true, affinity: Object.freeze({ input: 0, sign: 1 }), // a displacement's drop
  value(p, x, slope) {
    slope[0] = p[0];
    return p[0] * x[0];
  },
  dual(p, X, out) {
    return dual.scale(out, X[0], p[0]);
  },
  change(p, dx) {
    return p[0] * dx[0];
  },
});

export const massAction = Object.freeze({
  name: 'massAction', arity: -1, scratch: 2, affinity: Object.freeze({ input: -1, sign: 1 }), // a, the last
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
  change(p, dx, before, after) {
    // Use the larger endpoint when the input changes appreciably: expm1's argument then
    // stays nonpositive even when the smaller population has underflowed.
    return dx[0] <= 1 ? before * Math.expm1(dx[0]) : -after * Math.expm1(-dx[0]);
  },
});

export const constant = Object.freeze({
  name: 'constant', arity: 0, scratch: 0,
  value(p) {
    return p[0];
  },
  change() {
    return 0;
  },
  dual(p, X, out) {
    out.fill(0);
    out[0] = p[0];
    return out;
  },
});

export const LAWS = Object.freeze({ sg, linear, massAction, ideal, constant });

// A source: its rate is its one input, what's applied (a terminal's current over F, read from the
// drive): no affinity, its work the drive's (a 'driven' channel).
export const source = Object.freeze({
  name: 'source', arity: 1, scratch: 0,
  value(p, x, slope) {
    slope[0] = p[0];
    return p[0] * x[0];
  },
  change(p, dx) {
    return p[0] * dx[0];
  },
  dual(p, X, out) {
    return dual.scale(out, X[0], p[0]);
  },
});

// Butler–Volmer (1.x's): r = k0·Π (c/c_ref)^e_k · (e^{αa} − e^{−(1−α)a}), a = A/RT its affinity,
// inputs (ζ_0 … ζ_{m−1}, a), ζ_k = ln(c_k/c_ref) of each participant with an activity (a conductor's
// carrier has none: activity 1), p = [k0, α, e_0 … e_{m−1}], e_k = |ν|(1−α) for a reactant and να
// for a product. The kinetic factor is written e^{−(1−α)a}·expm1(a), exact near a = 0: r·a ≥ 0 with
// equality only at a = 0, whatever k0 and α (a dissipative channel). Where that product isn't
// finite (|a| ≳ 700 against an underflowing prefactor: 0·∞), or is 0 off a = 0 (the prefactor
// underflowed alone), the exponents are summed first,
// r = ±e^{ln k0 + Σe_k·ζ_k + αa or −(1−α)a}·(1 − e^{−|a|}): the true rate wherever it is a double,
// ±∞ where it isn't, never NaN (the value's dual is unchanged, the probes' moderate range).
export const butlerVolmer = Object.freeze({
  name: 'butler-volmer', arity: -1, scratch: 3, affinity: Object.freeze({ input: -1, sign: 1 }),
  value(p, x, slope) {
    const m = x.length - 1, a = x[m], alpha = p[1];
    let s = 0;
    for (let k = 0; k < m; k++) s += p[2 + k] * x[k];
    const pre = p[0] * Math.exp(s), back = Math.exp(-(1 - alpha) * a), em = Math.expm1(a);
    let r = pre * back * em, ra = pre * back * (1 + alpha * em);
    if ((!(Number.isFinite(r) && Number.isFinite(ra)) || (r === 0 && a !== 0)) && !Number.isNaN(s + a)) {
      // (a > 0: e^{αa}·(1 − e^{−a}); a < 0: −e^{−(1−α)a}·(1 − e^{a}); its a-slope likewise)
      const lead = Math.log(p[0]) + s + (a > 0 ? alpha * a : -(1 - alpha) * a), e = Math.exp(lead), tail = Math.exp(-Math.abs(a));
      r = a === 0 ? 0 : Math.sign(a) * e * -Math.expm1(-Math.abs(a));
      ra = e * (a > 0 ? alpha + (1 - alpha) * tail : 1 - alpha + alpha * tail);
    }
    for (let k = 0; k < m; k++) slope[k] = p[2 + k] * r;
    slope[m] = ra;
    return r;
  },
  dual(p, X, out, t) {
    const m = X.length - 1, alpha = p[1];
    t[0].fill(0);
    for (let k = 0; k < m; k++) { dual.scale(t[1], X[k], p[2 + k]); dual.add(t[0], t[0], t[1]); }
    dual.exp(t[0], t[0]);
    dual.scale(t[0], t[0], p[0]);
    dual.scale(t[1], X[m], -(1 - alpha));
    dual.exp(t[1], t[1]);
    dual.expm1(t[2], X[m]);
    dual.multiply(t[1], t[1], t[2]);
    return dual.multiply(out, t[0], t[1]);
  },
});
