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
// for a starting step and an error floor. One that says excess: true (a diffuse layer's, diffuse.js) also
// takes either sign, beside an amount on its own row that doesn't: its slopes are its error's floor alone.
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
//               For a < 0 written p[0]·Π e^{p[1+k]ζ_k − a}·expm1(a), the backward rate times
//               expm1(a) ∈ (−1, 0): the forward rate alone underflows while e^{−a} overflows
//               against it long before 1.x's switch at −700 (a forward rate ~1e-300 at −690 with
//               n p e^{−a} = n_i²), and the backward form has no cancellation anywhere below 0.
//   srh         r = p[0]·n p (1 − e^{−a}) / (τ_p n + τ_n p + K), n = p[1]·e^{ζ_n}, p = p[2]·e^{ζ_p},
//               inputs (ζ_n, ζ_p, a), p = [measure, c_ref,n, c_ref,p, τ_p, τ_n, K = τ_p n₁ + τ_n p₁]:
//               trap-assisted recombination of a negative and a positive carrier (mol/(m²·s)).
//   auger       r = p[0]·(C_n n + C_p p)·n p (1 − e^{−a}), inputs (ζ_n, ζ_p, a), p = [measure,
//               c_ref,n, c_ref,p, C_n, C_p]: Auger recombination.
//               Under a statistics model each reads its participants' ln(c/c_ref) in place of ζ
//               (statistics.js inConcentrations; SRH as srhStat, its emission scaled by γ).
//               Both are dissipative whatever their parameters (r·a ≥ 0, zero only at a = 0), and
//               both take the backward form, n p e^{−a}·expm1(a), for every a < 0 (as mass action).
//   sgFlow      sg with a flow: inputs as sg's, p = [g·c_ref, Pe = v·h/D]; driven (by the flow), its
//               r·A split exactly into the pump's power and the fitted profile's dissipation (below).
//   mixing      eddy mixing, one species' share of a segment's coupled group (below).
//   (Maxwell–Stefan's law, a concentrated mixture's coupled group, is stefan.js's.)
//   ideal       amount = p[0]·e^{ζ}, p = [measure·c_ref]: a dilute species' stored amount;
//               inverse(p, amount) → ζ, the seed relation the cold start uses.
//   constant    amount = p[0], no inputs: a fixed charge.
//   marcus      Marcus–Hush–Chidsey, one electron between a metal and a couple: r = k0·P·F(a°)·
//               (1 − e^{−a}), inputs butlerVolmer's, p = [k0, λ/RT, I(λ, 0), ν…] (below).
//   saturating  a reversible two-state law (Haldane's reversible Michaelis–Menten): r = v_f·X·(1 − e^{−a})/
//               (1 + X + (v_f/v_r)·X·e^{−a}), X = Π_reactants (c/K)^{|ν|}, inputs butlerVolmer's,
//               p = [v_f, v_r, ln X's constant, the exponents] (below).
//   hhGate      a gate's relaxation α(V)(1 − x) − β(V)x, inputs (x, v), v the face's gap drop in
//               thermal units (below): a modulating channel, no affinity.
//   gated(base, nParams, m)  a base law's rate times Π x_k^{p_k} over m gates (below).
import * as dual from './dual.js';
import { bernoulli, bernoulliDerivative } from './kernels/bernoulli.js';
import { mhcIntegral, mhcLog } from './kernels/marcus.js';
import { powr } from './pow.js';

// SG with its N(δη − zδφ̂) term on the end the flux comes from. The flux is the same either way,
// N = −g·c_L·B(d)·expm1(e) = g·c_R·B(−d)·expm1(−e), but the slopes are not: anchored on the
// downstream end, ∂N/∂η_upstream is the difference of two terms of size g·c·B·e^{|e|} and cancels
// to 0 from |e| ≈ 37. Upstream, each slope is one term, and the
// expm1 factor stays in [−1, 0], so neither factor overflows and no far-drift branch is needed
// (B underflows gracefully against a barrier).
export const sg = Object.freeze({
  name: 'sg', version: 1, arity: 4, scratch: 3, affinity: Object.freeze({ input: 2, sign: -1 }), // e = η_R − η_L = −A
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

// Scharfetter–Gummel with a flow (advection by an imposed velocity v): exponential fitting with the
// flow's Péclet number Pe = v·h/D in the drift, N = (D/h)·(B(w)·c_L − B(−w)·c_R), w = d − Pe, which
// is sg's law at its inputs e − Pe and d − Pe (c_R/c_L = e^{e−d} either way): exact for steady
// convection–diffusion between the nodes at any Pe, inputs (ζ_L, ζ_R, e = η_R − η_L, d) as sg's,
// p = [g·c_ref, Pe]. Not passive: at A = 0 it carries what the flow carries. Its split
// (carriedPower), exact for the fitted profile: along the segment (s ∈ [0, 1]) the profile solves
// N = −(D/h)(c′ + w·c), w = d − Pe, and its level is η(s) = ln c + d·s, so N − v·c = −(D/h)·c·η′ and
// the profile's dissipation per RT is −∫(N − v·c)·η′ ds = (D/h)∫c·η′² ds ≥ 0, = N·A + v·I with A =
// −e and I = ∫c dη = Δc + d·∫c ds, ∫c ds = c_L·g(w) + c_R·g(−w), g(w) = (1 − B(w))/w. So the pump
// puts in v·I (carriedPower, per RT: what the flow carries times the levels it carries it through),
// and N·A + v·I is dissipated, nonnegative at every state for any species, charged or not, without
// dividing by e (where η isn't monotone across a cell a carried flux v·I/e would be unbounded). For a
// neutral species I = Δc: the flow carries at the ends' logarithmic mean. (A split at the mean
// level's concentration is second order: on 8 cells at Pe 40 it books 1.131 and 0.430 of the exact
// dissipation.) Mirror-symmetric. probe.js byKind reads it.
// In doubles: near rest (c_L = c_R, d = 0) N·A and v·I are first order in the departure and their sum
// second, so the booked dissipation is ≥ 0 only to the rounding of the terms it sums: within 16ε of
// |N·A| + carriedScale (|v|·(|Δc| + |d|·∫c ds), per RT), Δc formed as c·expm1 of the ζ difference
// from the larger end. (As e^{ζ_R} − e^{ζ_L} its rounding would be ulp(v·c), not of the terms: at e ≈
// 1e-11 and Pe 19, −1.5e-12 where the true value is ~1e-18.) A sign-
// keeping closed form exists, (Pe·∫c − n)²/∫c + n·(Δc − l·∫c)/∫c (n = N/g, l = ζ_R − ζ_L), but its last
// factor is third order in l and wants a two-variable series.
const flowShift = new Float64Array(4), flowRegs = [null, null, null, null];
// g(w) = (1 − B(w))/w = (expm1(w) − w)/(w·expm1(w)), the fitted profile's mean over the segment per
// unit of c_L (its series below |w| = 1e-2, where the difference cancels)
function oneLessB(w) {
  if (Math.abs(w) < 1e-2) return 0.5 + w * (-1 / 12 + w * w * (1 / 720 - (w * w) / 30240));
  const E = Math.expm1(w);
  return Number.isFinite(E) ? (E - w) / (w * E) : 1 / w;
}
export const sgFlow = Object.freeze({
  name: 'sg-flow', version: 1, arity: 4, scratch: 5, affinity: Object.freeze({ input: 2, sign: -1 }),
  value(p, x, slope) {
    flowShift[0] = x[0]; flowShift[1] = x[1]; flowShift[2] = x[2] - p[1]; flowShift[3] = x[3] - p[1];
    return sg.value(p, flowShift, slope);
  },
  dual(p, X, out, t) {
    const e = t[3], d = t[4];
    e.set(X[2]); e[0] -= p[1];
    d.set(X[3]); d[0] -= p[1];
    flowRegs[0] = X[0]; flowRegs[1] = X[1]; flowRegs[2] = e; flowRegs[3] = d;
    return sg.dual(p, flowRegs, out, t);
  },
  // what the pump puts in, per RT: v·I = Pe·g·c_ref·Ĩ (the probe's and the ledger's split)
  carriedPower(p, x) {
    const cL = Math.exp(x[0]), cR = Math.exp(x[1]), d = x[3], w = d - p[1], l = x[1] - x[0];
    return p[1] * p[0] * ((l <= 0 ? cL * Math.expm1(l) : -cR * Math.expm1(-l)) + d * (cL * oneLessB(w) + cR * oneLessB(-w)));
  },
  // the size of what carriedPower sums, per RT, for its rounding: |v|·(|Δc| + |d|·∫c ds)
  carriedScale(p, x) {
    const cL = Math.exp(x[0]), cR = Math.exp(x[1]), d = x[3], w = d - p[1], l = x[1] - x[0];
    return Math.abs(p[1] * p[0]) * (Math.abs(l <= 0 ? cL * Math.expm1(l) : cR * Math.expm1(-l)) + Math.abs(d) * (cL * oneLessB(w) + cR * oneLessB(-w)));
  },
});

// Eddy mixing (1.x's _segmentMixing, dilute): N_i = −k0·c̄_i·(e_i − z_i·q), q = Σ z_k c̄_k e_k / Σ z_k² c̄_k,
// c̄ each mobile species' logarithmic mean of its two ends' concentrations, e_k = η_R − η_L its level
// difference: −(D_mix/RT)·P·∇μ̄, P = C − (Cz)(Cz)ᵀ/(zᵀCz), symmetric, positive semidefinite, carrying no
// current (zᵀP = 0) and zero at a level μ̄. One channel per species of a segment's coupled group (its
// rates pass the second law together: Σ N_i·(−e_i) = k0·[Σ c̄ e² − (Σ z c̄ e)²/Σ z² c̄] ≥ 0). Inputs,
// rotated so the channel's own species comes first: (ζ_L, ζ_R, e) per species, m of them; p = [k0, m,
// c_ref,L…, c_ref,R…, z…] in the same rotation. c̄ = c_L/B(l), l = ln(c_R/c_L), from the larger end
// (c_R/B(−l) where l > 0): no overflow, its slope one term. The projected drive a_i = e_i − z_i·q is
// written Σ_{k≠i} z_k c̄_k (z_k e_i − z_i e_k)/S (S = Σ z_k² c̄_k), its own term exactly 0: e_i − z_i q
// cancelled where the projection takes most of e_i (a salt's two ions, a₊ = c̄₋(e₊ + e₋)/S), and its
// rounding was the value's (1.5e-13 between two orders, probe.js derivatives).
const mixScratch = new Map();
function mixWork(m) {
  if (!mixScratch.has(m)) mixScratch.set(m, { c: new Float64Array(m), dL: new Float64Array(m), dR: new Float64Array(m), a: new Float64Array(m) });
  return mixScratch.get(m);
}
export const mixing = Object.freeze({
  name: 'mixing', version: 1, arity: -1, scratch: 6, affinity: Object.freeze({ input: 2, sign: -1 }),
  value(p, x, slope) {
    const k0 = p[0], m = p[1], W = mixWork(m), { c, dL, dR, a } = W;
    let S = 0;
    for (let k = 0; k < m; k++) {
      const zL = x[3 * k], zR = x[3 * k + 1], cl = p[2 + k] * Math.exp(zL), cr = p[2 + m + k] * Math.exp(zR), l = zR - zL + Math.log(p[2 + m + k] / p[2 + k]);
      if (l <= 0) { const b = bernoulli(l), db = bernoulliDerivative(l); c[k] = cl / b; dR[k] = (-cl * db) / (b * b); dL[k] = c[k] - dR[k]; }
      else { const b = bernoulli(-l), db = bernoulliDerivative(-l); c[k] = cr / b; dL[k] = (-cr * db) / (b * b); dR[k] = c[k] - dL[k]; }
      const z = p[2 + 2 * m + k];
      S += z * z * c[k];
    }
    // a_i = Σ_{k≠i} z_k c̄_k (z_k e_i − z_i e_k)/S, without cancelling (a_i = e_i where nothing is charged)
    for (let i = 0; i < m; i++) {
      if (!(S > 0)) { a[i] = x[3 * i + 2]; continue; }
      const zi = p[2 + 2 * m + i], ei = x[3 * i + 2];
      let t = 0;
      for (let k = 0; k < m; k++) { if (k === i) continue; const zk = p[2 + 2 * m + k]; t += zk * c[k] * (zk * ei - zi * x[3 * k + 2]); }
      a[i] = t / S;
    }
    // N_0 (its own species, rotated first), and its slopes
    const z0 = p[2 + 2 * m], N = -k0 * c[0] * a[0];
    // (1 − z_0² c̄_0/S, written as the others' share Σ_{k≠0} z_k² c̄_k/S: no cancellation where it is small)
    let others = 0;
    for (let k = 1; k < m; k++) { const zk = p[2 + 2 * m + k]; others += zk * zk * c[k]; }
    const rest = S > 0 ? others / S : 1;
    for (let j = 0; j < m; j++) {
      const zj = p[2 + 2 * m + j];
      // ∂N_0/∂e_j = −k0 c̄_0 (δ_0j − z_0 z_j c̄_j / S); ∂N_0/∂c̄_j = −k0 (δ_0j a_0 − c̄_0 z_0 z_j a_j / S)
      const de = -k0 * c[0] * (j === 0 ? rest : S > 0 ? -(z0 * zj * c[j]) / S : 0);
      const dc = -k0 * (j === 0 ? a[0] * rest : S > 0 ? -(c[0] * z0 * zj * a[j]) / S : 0);
      slope[3 * j] = dc * dL[j]; slope[3 * j + 1] = dc * dR[j]; slope[3 * j + 2] = de;
    }
    return N;
  },
  dual(p, X, out, t) {
    // by its definition, on dual registers: c̄_k and S, then a_0 = Σ_{k≠0} z_k c̄_k (z_k e_0 − z_0 e_k)/S, then N_0
    const k0 = p[0], m = p[1], [cb, S, P, w, v, a0] = t;
    S.fill(0);
    const cbs = mixDual(m, out.length);
    for (let k = 0; k < m; k++) {
      const z = p[2 + 2 * m + k], ck = cbs[k];
      // l = ζ_R − ζ_L + ln(c_ref,R/c_ref,L)
      dual.subtract(w, X[3 * k + 1], X[3 * k]); w[0] += Math.log(p[2 + m + k] / p[2 + k]);
      if (w[0] <= 0) { dual.exp(v, X[3 * k]); dual.scale(v, v, p[2 + k]); dual.bernoulli(cb, w); }
      else { dual.exp(v, X[3 * k + 1]); dual.scale(v, v, p[2 + m + k]); dual.scale(w, w, -1); dual.bernoulli(cb, w); }
      dual.reciprocal(cb, cb); dual.multiply(ck, v, cb);
      dual.scale(v, ck, z * z); dual.add(S, S, v);
    }
    if (!(S[0] > 0)) a0.set(X[2]);
    else {
      const z0 = p[2 + 2 * m];
      P.fill(0);
      for (let k = 1; k < m; k++) {
        const zk = p[2 + 2 * m + k];
        dual.scale(w, X[2], zk); dual.scale(v, X[3 * k + 2], z0); dual.subtract(w, w, v);
        dual.multiply(w, cbs[k], w); dual.scale(w, w, zk); dual.add(P, P, w);
      }
      dual.reciprocal(w, S); dual.multiply(a0, P, w);
    }
    dual.multiply(out, cbs[0], a0);
    return dual.scale(out, out, -k0);
  },
});
const mixDuals = new Map();
function mixDual(m, width) {
  const key = m * 4096 + width;
  if (!mixDuals.has(key)) mixDuals.set(key, Array.from({ length: m }, () => new Float64Array(width)));
  return mixDuals.get(key);
}

export const linear = Object.freeze({
  name: 'linear', version: 1, arity: 1, scratch: 0, signed: true, affinity: Object.freeze({ input: 0, sign: 1 }), // a displacement's drop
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

// Below a = 0 a reaction's net rate is written from its backward one-way rate, f_b·expm1(a), and
// above it from its forward one, f·(−expm1(−a)): each factor then stays in (−1, 1) and the one-way
// rate it multiplies is the larger, so neither underflows against the other's overflow (1.x
// switched at −700, where the forward rate had long since gone denormal: 11% off, then 0, between
// −700 and −690 in silicon). The slopes come from the same one-way rate, so value and slopes are
// exact (to rounding of the inputs' sum) over the whole range, and continuous at 0.

export const massAction = Object.freeze({
  name: 'massAction', version: 1, arity: -1, scratch: 2, affinity: Object.freeze({ input: -1, sign: 1 }), // a, the last
  value(p, x, slope) {
    const m = x.length - 1, a = x[m];
    let log = 0;
    for (let k = 0; k < m; k++) log += p[1 + k] * x[k];
    if (a < 0) { // from the backward rate, its e^{−a} folded in
      const back = p[0] * Math.exp(log - a), r = back * Math.expm1(a);
      for (let k = 0; k < m; k++) slope[k] = p[1 + k] * r;
      slope[m] = back; // (∂r/∂a = the backward rate, k_f·Π e^{ζ}·e^{−a})
      return r;
    }
    const forward = p[0] * Math.exp(log);
    const r = forward * -Math.expm1(-a);
    for (let k = 0; k < m; k++) slope[k] = p[1 + k] * r;
    slope[m] = p[0] * Math.exp(log - a); // the backward rate, from its own exponent (forward·e^{−a} would go denormal first)
    return r;
  },
  dual(p, X, out, t) {
    const [s, q] = t, m = X.length - 1;
    s.fill(0);
    for (let k = 0; k < m; k++) {
      dual.scale(q, X[k], p[1 + k]);
      dual.add(s, s, q);
    }
    if (X[m][0] < 0) {
      dual.subtract(s, s, X[m]);
      dual.exp(s, s);
      dual.expm1(q, X[m]);
      dual.multiply(s, s, q);
      return dual.scale(out, s, p[0]);
    }
    dual.exp(s, s);
    dual.scale(q, X[m], -1);
    dual.expm1(q, q);
    dual.multiply(s, s, q);
    return dual.scale(out, s, -p[0]);
  },
});

// n p (1 − e^{−a}) from ζ_n + ζ_p = s (n p = c·e^{s}, c = c_ref,n·c_ref,p), and its slopes in s and a:
// into out [value, ∂/∂s, ∂/∂a].
function excess(c, s, a, out) {
  if (a < 0) {
    const back = c * Math.exp(s - a);
    out[0] = back * Math.expm1(a); out[1] = out[0]; out[2] = back;
    return out;
  }
  out[0] = c * Math.exp(s) * -Math.expm1(-a); out[1] = out[0]; out[2] = c * Math.exp(s - a); // (not np·e^{−a}: that goes denormal first)
  return out;
}
// the same on dual registers: out = n p (1 − e^{−a}), with s, q scratch
function excessDual(c, Xn, Xp, Xa, out, s, q) {
  dual.add(s, Xn, Xp);
  if (Xa[0] < 0) {
    dual.subtract(s, s, Xa);
    dual.exp(s, s);
    dual.expm1(q, Xa);
    dual.multiply(s, s, q);
    return dual.scale(out, s, c);
  }
  dual.exp(s, s);
  dual.scale(q, Xa, -1);
  dual.expm1(q, q);
  dual.multiply(s, s, q);
  return dual.scale(out, s, -c);
}
const pair = new Float64Array(3);

// Shockley–Read–Hall (1.x's srhLaw, ideal statistics): see the head. The trap's n₁ and p₁ are in
// K, constant: n₁ the law's (or n_i), p₁ = n_i²/n₁, n_i² = c_ref,n c_ref,p e^{−(μ°_n + μ°_p)/RT}.
export const srh = Object.freeze({
  name: 'srh', version: 1, arity: 3, scratch: 4, affinity: Object.freeze({ input: 2, sign: 1 }),
  value(p, x, slope) {
    const n = p[1] * Math.exp(x[0]), q = p[2] * Math.exp(x[1]);
    const tn = p[3] * n, tq = p[4] * q, den = tn + tq + p[5];
    excess(p[1] * p[2], x[0] + x[1], x[2], pair);
    const r = (p[0] * pair[0]) / den;
    slope[0] = (r * (tq + p[5])) / den; // r·(1 − τ_p n/den), without its cancellation where n dominates
    slope[1] = (r * (tn + p[5])) / den;
    slope[2] = (p[0] * pair[2]) / den;
    return r;
  },
  dual(p, X, out, t) {
    const [s, q, d, e] = t;
    excessDual(p[1] * p[2], X[0], X[1], X[2], out, s, q);
    dual.exp(d, X[0]);
    dual.scale(d, d, p[3] * p[1]);
    dual.exp(e, X[1]);
    dual.scale(e, e, p[4] * p[2]);
    dual.add(d, d, e);
    d[0] += p[5];
    dual.log(d, d);
    dual.scale(d, d, -1);
    dual.exp(d, d); // 1/den
    dual.multiply(out, out, d);
    return dual.scale(out, out, p[0]);
  },
});

// SRH under a statistics model (statistics.js inConcentrations, never a channel's law alone): srh's
// rate at concentrations n = c_ref,n·e^{x_n}, p = c_ref,p·e^{x_p} (x = ln(c/c_ref)), its emission terms
// scaled by each carrier's own γ = e^{−ex} (1.x's n₁ = γ_n n₁₀, p₁ = γ_p p₁₀, src/regions.js _srhRate):
// inputs (x_n, x_p, a, ex_n, ex_p), p = [measure, c_ref,n, c_ref,p, τ_p, τ_n, τ_p n₁₀, τ_n p₁₀]. Then
// n₁p₁ = γ_nγ_p n_i² = n p e^{−a} at a = 0, so it vanishes at equilibrium, as srh; with ex = 0 it is srh.
export const srhStat = Object.freeze({
  name: 'srh-statistics', version: 1, arity: 5, scratch: 0, affinity: Object.freeze({ input: 2, sign: 1 }),
  value(p, x, slope) {
    const n = p[1] * Math.exp(x[0]), q = p[2] * Math.exp(x[1]);
    const tn = p[3] * n, tq = p[4] * q, en = p[5] * Math.exp(-x[3]), ep = p[6] * Math.exp(-x[4]), den = tn + tq + en + ep;
    excess(p[1] * p[2], x[0] + x[1], x[2], pair);
    const r = (p[0] * pair[0]) / den;
    slope[0] = (r * (tq + en + ep)) / den;
    slope[1] = (r * (tn + en + ep)) / den;
    slope[2] = (p[0] * pair[2]) / den;
    slope[3] = (r * en) / den;
    slope[4] = (r * ep) / den;
    return r;
  },
});

// Auger (1.x's augerLaw): see the head.
export const auger = Object.freeze({
  name: 'auger', version: 1, arity: 3, scratch: 4, affinity: Object.freeze({ input: 2, sign: 1 }),
  value(p, x, slope) {
    const cn = p[3] * p[1] * Math.exp(x[0]), cp = p[4] * p[2] * Math.exp(x[1]), f = cn + cp;
    excess(p[1] * p[2], x[0] + x[1], x[2], pair);
    const r = p[0] * f * pair[0];
    slope[0] = p[0] * (f + cn) * pair[0];
    slope[1] = p[0] * (f + cp) * pair[0];
    slope[2] = p[0] * f * pair[2];
    return r;
  },
  dual(p, X, out, t) {
    const [s, q, d, e] = t;
    excessDual(p[1] * p[2], X[0], X[1], X[2], out, s, q);
    dual.exp(d, X[0]);
    dual.scale(d, d, p[3] * p[1]);
    dual.exp(e, X[1]);
    dual.scale(e, e, p[4] * p[2]);
    dual.add(d, d, e);
    dual.multiply(out, out, d);
    return dual.scale(out, out, p[0]);
  },
});

export const ideal = Object.freeze({
  name: 'ideal', version: 1, arity: 1, scratch: 0,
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
  name: 'constant', version: 1, arity: 0, scratch: 0,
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
  name: 'source', version: 1, arity: 1, scratch: 0,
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
  name: 'butler-volmer', version: 1, arity: -1, scratch: 3, affinity: Object.freeze({ input: -1, sign: 1 }),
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

// Marcus–Hush–Chidsey (1.x's src/boundaries.js mhcRate; Chidsey, Science 251, 919 (1991)): one
// electron between a metal's Fermi sea and a couple, r = k0·P·F(a°)·(1 − e^{−a}), F = I(λ, a°)/I(λ, 0)
// (kernels/marcus.js), P = Π_{ν<0} e^{|ν|ζ} and Q = Π_{ν>0} e^{νζ} Butler–Volmer's prefactors at α = 0
// and 1, a° = a − ln P + ln Q = a + Σν·ζ the affinity with each participant at its reference (the
// metal's Fermi level and any fixed participant's μ in it, as in a). Inputs (ζ_0 … ζ_{m−1}, a) as
// butlerVolmer's; p = [k0, λ/RT, I(λ, 0), ν_0 … ν_{m−1}]. Written for a ≥ 0 as above, and for a < 0
// as its backward form k0·Q·F(−a°)·expm1(a), the same by detailed balance (Q·F(−a°) = P·F(a°)·e^{−a}):
// neither cancels near equilibrium, r·a ≥ 0 with equality only at a = 0 (a dissipative channel),
// and near a° = 0 it is Butler–Volmer's α = ½. Where that product isn't finite, or is 0 off a = 0, it
// is summed in logarithms (mhcLog), as butlerVolmer's: the true rate wherever it is a double, ±∞
// where it isn't, never NaN.
const mhcSlopes = (p, x, slope, m, rp, rq, ra) => {
  for (let k = 0; k < m; k++) { const v = p[3 + k]; slope[k] = v < 0 ? (rp === 0 ? 0 : -v * rp) : (rq === 0 ? 0 : v * rq); }
  slope[m] = ra;
};
export const marcus = Object.freeze({
  name: 'marcus', version: 1, arity: -1, scratch: 4, affinity: Object.freeze({ input: -1, sign: 1 }),
  value(p, x, slope) {
    const m = x.length - 1, a = x[m], lam = p[1], I0 = p[2];
    let lnP = 0, lnQ = 0;
    for (let k = 0; k < m; k++) { const v = p[3 + k]; if (v < 0) lnP -= v * x[k]; else lnQ += v * x[k]; }
    const a0 = a - lnP + lnQ, fwd = a >= 0, s = fwd ? 1 : -1;
    // the side it runs: forward from P at I(λ, a°), backward from Q at I(λ, −a°); h its (1 − e^{−a}) or expm1(a)
    const lnX = fwd ? lnP : lnQ, h = fwd ? -Math.expm1(-a) : Math.expm1(a), back = Math.exp(fwd ? -a : a);
    const { I, dI } = mhcIntegral(lam, s * a0), X = (p[0] * Math.exp(lnX)) / I0;
    let rate = X * I * h, rd = s * X * dI * h; // rd = ∂rate/∂a°
    let ra = rd + X * I * back, rp = fwd ? rate - rd : -rd, rq = fwd ? rd : rate + rd;
    if ((!(Number.isFinite(rate) && Number.isFinite(ra) && Number.isFinite(rp) && Number.isFinite(rq)) || (rate === 0 && a !== 0)) && !Number.isNaN(lnP + lnQ + a)) {
      // the one-way rate e^{lead}, and each slope as a multiple of it (a zero multiple a zero slope)
      const { L, dL } = mhcLog(lam, s * a0), lead = Math.log(p[0]) + lnX - Math.log(I0) + L;
      const mul = (c, q) => (c === 0 ? 0 : c * q);
      rate = a === 0 ? 0 : s * Math.exp(lead + Math.log(Math.abs(h)));
      rd = mul(s * dL, rate);
      ra = rd + Math.exp(lead + (fwd ? -a : a));
      rp = fwd ? mul(1 - dL, rate) : -rd;
      rq = fwd ? rd : mul(1 - dL, rate);
    }
    mhcSlopes(p, x, slope, m, rp, rq, ra);
    return rate;
  },
  dual(p, X, out, t) {
    const m = X.length - 1, fwd = X[m][0] >= 0;
    t[0].fill(0); t[1].fill(0); // ln P, ln Q
    for (let k = 0; k < m; k++) { const v = p[3 + k]; dual.scale(t[2], X[k], Math.abs(v)); dual.add(t[v < 0 ? 0 : 1], t[v < 0 ? 0 : 1], t[2]); }
    dual.subtract(t[2], X[m], t[0]);
    dual.add(t[2], t[2], t[1]); // a°
    if (!fwd) dual.scale(t[2], t[2], -1);
    dual.mhc(t[2], t[2], p[1]); // I(λ, ±a°)
    dual.exp(t[3], fwd ? t[0] : t[1]); // P or Q
    dual.multiply(t[2], t[2], t[3]);
    if (fwd) { dual.scale(t[3], X[m], -1); dual.expm1(t[3], t[3]); dual.scale(t[3], t[3], -1); } else dual.expm1(t[3], X[m]);
    dual.multiply(out, t[2], t[3]);
    return dual.scale(out, out, p[0] / p[2]);
  },
});

// A reversible two-state saturating law (Haldane's reversible Michaelis–Menten: a transporter's or an
// enzyme's cycle between two states, its substrates bound in one step and its products in the
// other): r = (v_f·X − v_r·Y)/(1 + X + Y), X = Π_reactants (c/K)^{|ν|} the forward step's saturation
// and Y the backward one's, which Haldane's relation fixes, v_f·X/(v_r·Y) = e^{a} (detailed balance:
// a product's K is v_r·K_S/v_f·K_eq's, not a parameter). So
//     r = v_f·X·(1 − e^{−a})/(1 + X + ρ·X·e^{−a}),  ρ = v_f/v_r:
// the sign of a (r·a ≥ 0, zero only at a = 0, whatever v_f, v_r and K: a dissipative channel),
// bounded at every state, −v_r < r < v_f·X/(1 + X) < v_f (−v_r its limit as a → −∞), and mass
// action v_f·X·(1 − e^{−a}) where X and Y are small. The affinity's electrical part all moves the
// backward step (Y), so driven forward the rate is the substrates' alone. Inputs (ζ_0 … ζ_{m−1}, a)
// as butlerVolmer's; p = [v_f, v_r, L0, e_0 … e_{m−1}], ln X = L0 + Σ e_k·ζ_k, e_k = |ν| for a
// reactant with a K and 0 for the rest, L0 = Σ e_k·ln(c_ref/K). Written v_f·(1 − e^{−a})·e^{−s} for
// a ≥ 0, s = ln(e^{−ln X} + 1 + ρe^{−a}), and v_f·expm1(a)·e^{−s} for a < 0, s = ln(e^{a}·(e^{−ln X}
// + 1) + ρ), each s a sum of logarithms (logAddExp) and each slope a multiple of e^{−s}: no overflow
// at any X or a, no cancellation near a = 0, the true rate wherever it is a double. Its dual is
// the direct form, v_f·(−expm1(−a))/(e^{−ln X} + 1 + ρe^{−a}), for the probes' moderate range.
const logAddExp = (x, y) => { const m = Math.max(x, y); return m === -Infinity ? m : m + Math.log1p(Math.exp(-Math.abs(x - y))); };
export const saturating = Object.freeze({
  name: 'saturating', version: 1, arity: -1, scratch: 3, affinity: Object.freeze({ input: -1, sign: 1 }),
  value(p, x, slope) {
    const m = x.length - 1, a = x[m], vf = p[0], rho = p[0] / p[1];
    let L = p[2];
    for (let k = 0; k < m; k++) L += p[3 + k] * x[k];
    // (ln(e^{−ln X} + 1 + ρ), the a-slope's numerator in logarithms)
    const top = logAddExp(-L, Math.log1p(rho));
    let r, rL, ra;
    if (a >= 0) {
      const s = logAddExp(-L, Math.log1p(rho * Math.exp(-a)));
      r = vf * -Math.expm1(-a) * Math.exp(-s);
      rL = r * Math.exp(-L - s);
      ra = vf * Math.exp(-a + top - 2 * s);
    } else {
      const s = logAddExp(a + logAddExp(-L, 0), Math.log(rho));
      r = vf * Math.expm1(a) * Math.exp(-s);
      rL = r * Math.exp(a - L - s);
      ra = vf * Math.exp(a + top - 2 * s);
    }
    for (let k = 0; k < m; k++) slope[k] = p[3 + k] === 0 ? 0 : p[3 + k] * rL;
    slope[m] = ra;
    return r;
  },
  dual(p, X, out, t) {
    const m = X.length - 1, rho = p[0] / p[1];
    t[0].fill(0);
    t[0][0] = p[2];
    for (let k = 0; k < m; k++) { dual.scale(t[1], X[k], p[3 + k]); dual.add(t[0], t[0], t[1]); }
    dual.scale(t[0], t[0], -1);
    dual.exp(t[0], t[0]); // e^{−ln X}
    dual.scale(t[1], X[m], -1);
    dual.exp(t[1], t[1]);
    dual.scale(t[1], t[1], rho); // ρ·e^{−a}
    dual.add(t[0], t[0], t[1]);
    t[0][0] += 1;
    dual.reciprocal(t[0], t[0]);
    dual.scale(t[2], X[m], -1);
    dual.expm1(t[2], t[2]);
    dual.scale(t[2], t[2], -p[0]); // v_f·(1 − e^{−a})
    return dual.multiply(out, t[2], t[0]);
  },
});

// A gate (Hodgkin–Huxley's): dx/dt = α(V)(1 − x) − β(V)x, inputs (x, v), v = (φ̂_R − φ̂_L) − dipole/V_T
// its face's gap drop in thermal units (V = V_T·v, volts), p = [V_T, α's (type, rate, midpoint,
// scale), β's], each rate one of NeuroML's forms (type 0 'exp' rate·e^{(V−m)/s}, 1 'sigmoid'
// rate/(1 + e^{(m−V)/s}), 2 'expLinear' rate·y/(1 − e^{−y}) = rate·B(−y), y = (V − m)/s, B(x) =
// x/(eˣ − 1)). No affinity: a modulating channel, holding [0, 1] (at x = 0 its rate is α ≥ 0, at
// x = 1 −β ≤ 0) with a negative slope −(α + β) in x.
function rateOf(type, rate, m, s, V, out) {
  if (type === 0) { const e = Math.exp((V - m) / s); out[0] = rate * e; out[1] = (rate * e) / s; return out; }
  if (type === 1) { const q = Math.exp((m - V) / s), d = 1 + q; out[0] = rate / d; out[1] = (rate * q) / (s * d * d); return out; }
  const y = (V - m) / s;
  out[0] = rate * bernoulli(-y); out[1] = (-rate * bernoulliDerivative(-y)) / s;
  return out;
}
function rateDual(type, rate, m, s, Vd, out, t) {
  // Vd: V on dual registers; t: one scratch register
  dual.scale(t, Vd, 1 / s);
  t[0] -= m / s;
  if (type === 0) { dual.exp(out, t); return dual.scale(out, out, rate); }
  if (type === 1) {
    dual.scale(t, t, -1); dual.exp(t, t); t[0] += 1; // 1 + e^{(m − V)/s}
    dual.log(t, t); dual.scale(t, t, -1); dual.exp(out, t); // 1/(1 + q)
    return dual.scale(out, out, rate);
  }
  dual.scale(t, t, -1); dual.bernoulli(out, t);
  return dual.scale(out, out, rate);
}
const ab = new Float64Array(2), bb = new Float64Array(2);
export const hhGate = Object.freeze({
  name: 'hh-gate', version: 1, arity: 2, scratch: 4,
  value(p, x, slope) {
    const V = p[0] * x[1], g = x[0];
    rateOf(p[1], p[2], p[3], p[4], V, ab);
    rateOf(p[5], p[6], p[7], p[8], V, bb);
    slope[0] = -(ab[0] + bb[0]);
    slope[1] = p[0] * (ab[1] * (1 - g) - bb[1] * g);
    return ab[0] * (1 - g) - bb[0] * g;
  },
  dual(p, X, out, t) {
    const [V, a, b, w] = t;
    dual.scale(V, X[1], p[0]);
    rateDual(p[1], p[2], p[3], p[4], V, a, w);
    rateDual(p[5], p[6], p[7], p[8], V, b, w);
    // α(1 − x) − βx = α − (α + β)x
    dual.add(w, a, b);
    dual.multiply(w, w, X[0]);
    return dual.subtract(out, a, w);
  },
});

// Gated rates: a base law's rate times Π x_k^{p_k}, the gates' fractions its last inputs (a
// gate is in [0, 1], so the factor is a nonnegative conductance and the second law is the base
// law's). gated(base, nParams, m): inputs (the base's arity, then m gates), p = [the base's
// nParams…, p_1 … p_m]; the base reads only its own inputs and params (linear, sg). Memoised, so
// one (base, nParams, m) is one law.
const gatedLaws = new Map();
export function gated(base, nParams, m) {
  const id = `${base.name}/${nParams}/${m}`;
  if (gatedLaws.has(id)) return gatedLaws.get(id);
  const nb = base.arity, baseSlope = new Float64Array(nb);
  const law = Object.freeze({
    name: `gated-${base.name}-${m}`, ...(base.version !== undefined && { version: `1.${base.version}` }), arity: nb + m, scratch: base.scratch + 2, affinity: base.affinity,
    value(p, x, slope) {
      const r0 = base.value(p, x, baseSlope);
      let f = 1;
      for (let k = 0; k < m; k++) f *= powr(x[nb + k], p[nParams + k]);
      for (let k = 0; k < nb; k++) slope[k] = baseSlope[k] * f;
      for (let k = 0; k < m; k++) {
        const pk = p[nParams + k];
        let rest = 1;
        for (let j = 0; j < m; j++) if (j !== k) rest *= powr(x[nb + j], p[nParams + j]);
        slope[nb + k] = r0 * rest * pk * powr(x[nb + k], pk - 1);
      }
      return r0 * f;
    },
    dual(p, X, out, t) {
      const q = t[base.scratch + 1];
      base.dual(p, X, out, t);
      for (let k = 0; k < m; k++) {
        for (let e = 0; e < p[nParams + k]; e++) {
          dual.multiply(q, out, X[nb + k]);
          out.set(q);
        }
      }
      return out;
    },
  });
  gatedLaws.set(id, law);
  return law;
}
