// Statistics (1.x's docs/statistics.md): how a material's concentrations follow from its
// species' reduced chemical potentials ζ_i = η_i − z_iφ̂ − μ°_i/RT. A model covers m species and
// gives c(ζ) (mol/m³) and K = ∂c/∂ζ, the Hessian of a pressure P(ζ) (c = ∂P/∂ζ), so K is symmetric;
// where P is convex it is positive definite, and F²K/RT is the chemical capacitance per volume.
// Every model tends to the ideal c_ref·e^ζ as its species go dilute together, so μ° and c_ref keep
// their dilute (Henry's-law) meaning.
//
// CONTRACT
//
// A model is a parameter block M = [kind, m, …] (modelBlock builds it from a definition's model);
// evaluate(M, zeta, c, K) fills c (m) and K (m×m, row-major) at ζ, or NaN where the state has no
// composition on the model's dilute branch:
//   fermi-dirac  c = c_ref·𝓕_{1/2}(ζ) (3D band), or c_ref·ln(1 + e^ζ) (order 0, 2D), each species on
//                its own; M = [1 | 2, 1, c_ref].
//   lattice      species sharing c_max sites: c_a = c_max·w_a/(1 + Σw), w_a = (c_ref,a/c_max)·e^{ζ_a};
//                K_ab = c_a δ_ab − c_a c_b/c_max; M = [3, m, c_max, c_ref,1 … c_ref,m].
//   redlich-kister  one species on its own c_max sites, ζ = ln(x/(1 − x)) + ln(c_max/c_ref) +
//                (g(x) − g(0))/RT, x = c/c_max, g the excess chemical potential of the excess
//                Gibbs energy per site x(1 − x)·Σ A_k (1 − 2x)^k; M = [4, 1, c_max, c_ref, n, A_0/RT
//                … A_{n−1}/RT]. Convex iff 1 + x(1 − x)·g′(x)/RT > 0 on (0, 1) (Ω < 2RT for the
//                regular solution, A = [Ω]): checked at construction (rkConvex), since with μ̄ the
//                unknown a non-convex isotherm has no single composition at a level (three, inside
//                its loop), so no state can sit on its unstable branch. The Frumkin isotherm of
//                adsorption.js and a host's lattice is its regular case: ζ = y + gθ with c_ref =
//                c_max is A = [Ω], g = −2Ω/RT.
//   debye-huckel  ions with c_i = c_ref,i·e^{ζ_i}/γ_i, ln γ_i = −z_i²·f(κ), f = ℓ_B κ/(2(1 + κa)),
//                κ² = (F²/(εRT))·Σ z_i² c_i, the sum over the model's species; κ solves its fixed
//                point on the dilute branch (the least root). K_ab = c_a δ_ab + c_a z_a² f′ ∂κ/∂ζ_b,
//                ∂κ/∂ζ_b = Q z_b² c_b/Δ, Δ = 2κ − Q f′ Σ z_i⁴ c_i, Q = F²/(εRT): positive definite
//                while Δ > 0, the branch's fold at Δ = 0 (dhMargin reads Δ/2κ at ζ;
//                dhCompositionAdmissible checks the margin at c and that it gives the least root;
//                states and bath compositions below DH_MARGIN are refused, and
//                conditions.js reports states past the law's range, dhState). M = [5, m, Q, ℓ_B, a, c_ref,1 … , z_1 …].
// The laws (constitutive.js's form; their duals first order, from the analytic gradient):
//   statStore   a species' amount measure·c_a(ζ_1 … ζ_m) on its balance row: inputs the model's ζ
//               at its node from its own (input q species (a + q) mod m's), p = [measure, a, …M]; slopes measure·K_ab, jointly symmetric over the
//               model's stores (probe.js byKind). inverse (a one-species model): ζ at an amount.
//               change over a step: a lattice's in closed form (latticeChange, every term a fraction
//               times an expm1: no cancellation near saturation), the others' by their path's slopes.
//   sgStat      species a's flux L → R, Scharfetter–Gummel in μ̄ (1.x's "transport with non-ideal
//               statistics"): N = −g·c_a,L·B(d′)·expm1(e) = g·c_a,R·B(−d′)·expm1(−e), d′ = d +
//               ex_a,R − ex_a,L, ex = ζ − ln(c/c_ref) the excess; inputs (ζ_L (m), ζ_R (m), e = η_R −
//               η_L, d = z Δφ̂ + Δμ°/RT − ln ρ), p = [g = D/h, a, ρ, …M_L], ρ = c_ref,R/c_ref,L (a graded
//               Fermi–Dirac species'; 1 else), c_R = ρ·c(M_L, ζ_R). Zero at e = 0 exactly, r·A ≥ 0, and
//               in the continuum N = −(D c/RT)·∂μ̄/∂x: the generalised Einstein relation by
//               construction (D the dilute coefficient). Ideal statistics give sg's flux.
import { fermiHalf, fermiMinusHalf, fermiHalfInverse } from './fermi.js';
import { bernoulli, bernoulliDerivative } from './kernels/bernoulli.js';
import { occupancyChange, pathChange } from './kernels/path.js';

export const KIND = Object.freeze({ fermiHalf: 1, fermiZero: 2, lattice: 3, redlichKister: 4, debyeHuckel: 5 });
export const DH_MARGIN = 1e-6;
const MAX = 16; // species per model (a scratch bound)
const sig = (y) => (y >= 0 ? 1 / (1 + Math.exp(-y)) : Math.exp(y) / (1 + Math.exp(y)));

// --- Redlich–Kister on its sites: g(x) and g′(x) from Σ A_k u^k, u = 1 − 2x (A in RT units)
function rkPoly(M, off, n, u, d) {
  let s = 0;
  for (let k = n - 1; k >= d; k--) {
    let coef = M[off + k];
    for (let q = 0; q < d; q++) coef *= k - q;
    s = s * u + coef;
  }
  return s;
}
const rkG = (M, off, n, x) => { const u = 1 - 2 * x; return u * rkPoly(M, off, n, u, 0) - ((1 - u * u) / 2) * rkPoly(M, off, n, u, 1); };
const rkGp = (M, off, n, x) => { const u = 1 - 2 * x; return -2 * rkPoly(M, off, n, u, 0) - 4 * u * rkPoly(M, off, n, u, 1) + (1 - u * u) * rkPoly(M, off, n, u, 2); };

// g(x + d) − g(x), and g′(x + d), into out (M at p[o…]: kernels/path.js occupancyChange): g is a polynomial in u, its
// coefficient of u^j (1 + (j − 1)/2)·A_{j−1} − (j + 1)/2·A_{j+1}, differenced as Horner's rule sums it, nothing cancelled
function rkRise(p, o, x, d, out) {
  const n = p[o + 4], A = o + 5, u = 1 - 2 * x, e = -2 * d;
  let value = 0, per = 0;
  for (let j = n; j >= 0; j--) {
    per = per * (u + e) + value;
    value = value * u + (j > 0 ? ((1 + j) / 2) * p[A + j - 1] : 0) - (j + 1 < n ? ((j + 1) / 2) * p[A + j + 1] : 0);
  }
  out[0] = e * per; out[1] = rkGp(p, A, n, x + d);
  return out;
}

// x(ζ) on the sites, into out [x, 1 − x, dx/dζ]: Newton in y = ln(x/(1 − x)) on y + (g(x) − g(0)) = t,
// t = ζ − ln(c_max/c_ref), its slope 1 + x(1 − x)g′ > 0 (convex), safeguarded by bisection. M is a
// Redlich–Kister block [4, 1, c_max, c_ref, n, A_0/RT …].
export function rkOccupancy(zeta, M, out) {
  const off = 5, n = M[4], t = zeta - Math.log(M[2] / M[3]);
  // (one coefficient: the regular solution, g(x) − g(0) = −2Ωx written as Frumkin's gx, uncancelled)
  if (n === 1) return regularOccupancy(t, -2 * M[off], out);
  const g0 = rkG(M, off, n, 0);
  let y = t;
  if (n > 0) {
    let lo = -Infinity, hi = Infinity, width = Infinity;
    for (let k = 0; k < 300; k++) {
      const x = sig(y), w = sig(-y), f = y + rkG(M, off, n, x) - g0 - t, d = 1 + x * w * rkGp(M, off, n, x);
      if (f > 0) hi = y; else lo = y;
      let next = y - f / d;
      // (a two-cycle inside the bracket: regularOccupancy, below; past 200 rounds every one bisects, so that the cap is never an answer)
      const stalled = k >= 200 || (k >= 12 && k % 4 === 3 && hi - lo > 0.5 * width);
      if (k % 4 === 3) width = hi - lo;
      if (stalled || !(next > lo && next < hi)) next = Number.isFinite(lo) && Number.isFinite(hi) ? 0.5 * (lo + hi) : y - Math.sign(f) * Math.max(1, Math.abs(f));
      if (Math.abs(next - y) <= 2 * Number.EPSILON * Math.max(1, Math.abs(y))) { y = next; break; }
      y = next;
    }
  }
  const x = sig(y), w = sig(-y);
  out[0] = x; out[1] = w; out[2] = (x * w) / (1 + x * w * rkGp(M, off, n, x));
  return out;
}

// The regular solution's (Frumkin's) occupancy: y + gθ = t, y = ln(θ/(1 − θ)), g = −2Ω/RT > −4, into
// out [θ, 1 − θ, dθ/dζ]: safeguarded Newton, its slope 1 + gθ(1 − θ) > 0, to |dy| ≤ 1e-15·max(1, |y|).
// (ζ(θ) rises monotonically for every g > −4, since 1/(θ(1 − θ)) ≥ 4: θ(ζ) is single-valued there, g > 0 a
// repulsion, so the definition's g > −4 is the whole of it.)
// (Newton alone, from y = t, falls into a two-cycle for a strong repulsion, g ≳ 11.5, and returns a
// wrong θ after its rounds: coverage(6, 12) = 0.9952 for 0.5.
// The root lies in the bracket y ∈ [t − max(g, 0), t − min(g, 0)], since 0 < θ < 1; each Newton step
// is kept strictly inside it (a step that isn't bisects instead: a two-cycle lands on its ends), and
// the bracket shrinks with every evaluation: right to the last bit for every g > −4. Where Newton stays
// inside and converges, its iterates are the unguarded ones, bit for bit.)
export function regularOccupancy(t, g, out) {
  let y = t;
  if (g !== 0) {
    let lo = t - Math.max(g, 0), hi = t - Math.min(g, 0), width = hi - lo, sides = 0;
    for (let k = 0; k < 200; k++) {
      const th = sig(y), f = y + g * th - t, d = 1 + g * th * (1 - th);
      if (f > 0) { hi = Math.min(hi, y); sides |= 1; } else if (f < 0) { lo = Math.max(lo, y); sides |= 2; } else break;
      const dy = f / d, next = y - dy;
      // (Newton's step converged: taken, as unguarded; else only a step strictly inside the bracket
      // is Newton's (a two-cycle lands on its ends); and past 60 rounds, once both ends have moved,
      // every fourth round it must have halved since the last check, or it bisects (a slow spiral)
      if (Math.abs(dy) <= 1e-15 * Math.max(1, Math.abs(next))) { y = next; break; }
      // (past the unguarded's 60 rounds only, where it had returned a wrong θ: within them the
      // iterates are its own; past 120 every round bisects, so that the cap is never an answer)
      const stalled = k >= 120 || (k >= 60 && sides === 3 && k % 4 === 3 && hi - lo > 0.5 * width);
      if (k % 4 === 3) width = hi - lo;
      y = next > lo && next < hi && !stalled ? next : 0.5 * (lo + hi);
      if (hi - lo <= 2 * Number.EPSILON * Math.max(1, Math.abs(y))) break;
    }
  }
  const th = sig(y), u = sig(-y);
  out[0] = th; out[1] = u; out[2] = (th * u) / (1 + g * th * u);
  return out;
}

// Convexity of a Redlich–Kister excess (A in RT units): 1 + x(1 − x)g′(x) > 0 on (0, 1), sampled
// at 4001 points and exact for the regular solution (Ω < 2RT); returns the least slope and where.
export function rkConvex(A) {
  const M = [0, 0, 0, ...A], n = A.length;
  let least = Infinity, at = 0;
  for (let k = 1; k < 4000; k++) {
    const x = k / 4000, s = 1 + x * (1 - x) * rkGp(M, 3, n, x);
    if (s < least) { least = s; at = x; }
  }
  if (n === 1) { least = Math.min(least, 1 - A[0] / 2); }
  return { least, at };
}

// --- Debye–Hückel: κ on the dilute branch, by the monotone fixed point κ ← √(Q Σ z² c(κ)) from 0
// (the least root: its right side rises with κ), then Newton; NaN past the fold
const dh = { c: new Float64Array(MAX), e: new Float64Array(MAX) };
function dhKappa(M, zeta, m) {
  const Q = M[2], lB = M[3], a = M[4];
  const f = (k) => (lB * k) / (2 * (1 + k * a)), fp = (k) => lB / (2 * (1 + k * a) * (1 + k * a));
  for (let i = 0; i < m; i++) dh.e[i] = M[5 + i] * Math.exp(zeta[i]); // c_ref e^ζ
  const rhs = (k) => { let s = 0; for (let i = 0; i < m; i++) { const z2 = M[5 + m + i] * M[5 + m + i]; s += z2 * dh.e[i] * Math.exp(z2 * f(k)); } return Q * s; };
  let k = Math.sqrt(rhs(0));
  for (let it = 0; it < 400; it++) {
    const next = Math.sqrt(rhs(k));
    if (!(next < 1e30)) return NaN;
    if (Math.abs(next - k) <= 1e-6 * next) { k = next; break; }
    k = next;
    if (it === 399) return dhNearFold(k, Q, f, fp, m, M);
  }
  // (no ions at all, every c_ref·e^ζ underflowed: κ = 0 is the root, where Newton's slope is 0)
  if (k === 0) return 0;
  // Newton on h(κ) = κ² − rhs(κ), h′ = 2κ − rhs′ (= Δ at the root)
  for (let it = 0; it < 50; it++) {
    let s = 0, s4 = 0;
    for (let i = 0; i < m; i++) { const z2 = M[5 + m + i] * M[5 + m + i], ci = dh.e[i] * Math.exp(z2 * f(k)); s += z2 * ci; s4 += z2 * z2 * ci; }
    const h = k * k - Q * s, dh_ = 2 * k - Q * fp(k) * s4;
    if (!(dh_ > 0)) return NaN; // past the fold: no dilute-branch root
    const step = h / dh_;
    k -= step;
    if (Math.abs(step) <= 2 * Number.EPSILON * k) break;
  }
  return k;
}

// Near the fold the fixed point crawls, like (1 − 2·margin)^n, and alone its 400 rounds would leave
// every state with a margin below about 0.01 unconverged, refused as past the fold though it has a
// composition (a 1:1 salt at a = 0: from 2825 mol/m³, the fold at 2883). From where
// it stopped (below the least root, h < 0), Newton on h(κ) = κ² − rhs(κ) from below: a step is taken
// where it lands still below the root on h's rising side (h ≤ 0, h′ > 0; h is concave near the fold,
// where the root is double, so Newton lands short of it and climbs), else the fixed point's; a step
// past the root (h > 0) brackets it, and safeguarded Newton finishes in the bracket. No root (past
// the fold): neither converges, NaN.
const hdOut = new Float64Array(2);
function dhNearFold(k, Q, f, fp, m, M) {
  const hd = (x) => {
    let s = 0, s4 = 0;
    for (let i = 0; i < m; i++) { const z = M[5 + m + i], z2 = z * z, ci = dh.e[i] * Math.exp(z2 * f(x)); s += z2 * ci; s4 += z2 * z2 * ci; }
    hdOut[0] = x * x - Q * s; hdOut[1] = 2 * x - Q * fp(x) * s4;
    return hdOut;
  };
  let lo = k, hi = NaN;
  for (let it = 0; it < 400; it++) {
    const [h, d] = hd(k);
    if (!(h < 0)) return h === 0 ? k : NaN;
    const climb = Math.sqrt(k * k - h); // the fixed point's step, √rhs(κ): below the root
    let next = climb;
    if (d > 0) {
      const kn = k - h / d, [hn, dn] = hd(kn);
      if (hn > 0) { hi = kn; lo = k; break; }
      if (hn <= 0 && dn > 0 && kn > next) next = kn;
    }
    if (!(next < 1e30)) return NaN;
    if (next - k <= 2 * Number.EPSILON * next) return next;
    k = next;
    if (it === 399) return NaN;
  }
  // the root in [lo, hi], h(lo) < 0 < h(hi): Newton kept inside, else bisection
  let x = 0.5 * (lo + hi);
  for (let it = 0; it < 200 && hi - lo > 4 * Number.EPSILON * hi; it++) {
    const [h, d] = hd(x);
    if (h === 0) return x;
    if (h < 0) lo = x; else hi = x;
    const xn = d > 0 ? x - h / d : NaN;
    x = xn > lo && xn < hi ? xn : 0.5 * (lo + hi);
  }
  return x;
}

const tmp = new Float64Array(3), lw = new Float64Array(MAX);
/** c and K of a model at ζ (per volume). */
export function evaluate(M, zeta, c, K) {
  const kind = M[0], m = M[1];
  if (kind === KIND.fermiHalf) {
    c[0] = M[2] * fermiHalf(zeta[0]); K[0] = M[2] * fermiMinusHalf(zeta[0]);
  } else if (kind === KIND.fermiZero) {
    // ln(1 + e^ζ), its slope the logistic
    c[0] = M[2] * (zeta[0] > 0 ? zeta[0] + Math.log1p(Math.exp(-zeta[0])) : Math.log1p(Math.exp(zeta[0]))); K[0] = M[2] * sig(zeta[0]);
  } else if (kind === KIND.lattice) {
    const cMax = M[2];
    // w_a = e^{v_a}, v_a = ζ_a + ln(c_ref,a/c_max), each written against top = max(0, v) so that no
    // exponential overflows: c_a = c_max·e^{v_a − top}/(e^{−top} + Σ e^{v − top})
    let top = 0;
    for (let a = 0; a < m; a++) top = Math.max(top, zeta[a] + Math.log(M[3 + a] / cMax));
    let s = Math.exp(-top);
    for (let a = 0; a < m; a++) { lw[a] = Math.exp(zeta[a] + Math.log(M[3 + a] / cMax) - top); s += lw[a]; }
    for (let a = 0; a < m; a++) c[a] = (cMax * lw[a]) / s;
    // (K_aa = c_a·(1 − θ_a), 1 − θ_a summed from the others and the bare sites: c_a − c_a²/c_max
    // lost ε/(1 − θ_a) of itself near saturation, 1e-7 at a bare fraction of 1e-9)
    // (summed, not s − w_a: past a bare fraction of 1e-16 that subtraction was 0, the capacitance of a
    // saturated surface exactly 0 and the probe's convexity check failing on it; 1e-3 off at 1e-13)
    for (let a = 0; a < m; a++) {
      let rest = Math.exp(-top);
      for (let b = 0; b < m; b++) if (b !== a) rest += lw[b];
      for (let b = 0; b < m; b++) K[a * m + b] = a === b ? (c[a] * rest) / s : -(c[a] * c[b]) / cMax;
    }
  } else if (kind === KIND.redlichKister) {
    rkOccupancy(zeta[0], M, tmp);
    c[0] = M[2] * tmp[0]; K[0] = M[2] * tmp[2];
  } else if (kind === KIND.debyeHuckel) {
    const k = dhKappa(M, zeta, m), Q = M[2], lB = M[3], a = M[4];
    if (!Number.isFinite(k)) { c.fill(NaN, 0, m); K.fill(NaN, 0, m * m); return; }
    const f = (lB * k) / (2 * (1 + k * a)), fp = lB / (2 * (1 + k * a) * (1 + k * a));
    let s4 = 0;
    for (let i = 0; i < m; i++) { const z2 = M[5 + m + i] * M[5 + m + i]; c[i] = M[5 + i] * Math.exp(zeta[i] + z2 * f); s4 += z2 * z2 * c[i]; }
    const D = 2 * k - Q * fp * s4;
    for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
      const zi2 = M[5 + m + i] * M[5 + m + i], zj2 = M[5 + m + j] * M[5 + m + j];
      K[i * m + j] = (i === j ? c[i] : 0) + (k > 0 ? (c[i] * zi2 * fp * Q * zj2 * c[j]) / D : 0);
    }
  } else throw new RangeError(`statistics: no model of kind ${kind}`);
}

/** Debye–Hückel's distance from its fold at ζ: Δ/(2κ) ∈ (0, 1], 1 dilute, 0 at the fold (NaN past it). */
export function dhMargin(M, zeta) {
  const m = M[1], k = dhKappa(M, zeta, m);
  if (!Number.isFinite(k)) return NaN;
  if (k === 0) return 1;
  const lB = M[3], a = M[4], f = (lB * k) / (2 * (1 + k * a)), fp = lB / (2 * (1 + k * a) * (1 + k * a));
  let s4 = 0;
  for (let i = 0; i < m; i++) { const z2 = M[5 + m + i] * M[5 + m + i]; s4 += z2 * z2 * M[5 + i] * Math.exp(zeta[i] + z2 * f); }
  return (2 * k - M[2] * fp * s4) / (2 * k);
}

// At given concentrations, check the margin at their κ. With a > 0 the margin can become
// positive again at very high concentration, so also check which κ the levels select.
export function dhCompositionAdmissible(M, c) {
  const m = M[1], Q = M[2], lB = M[3], a = M[4];
  let s2 = 0, s4 = 0;
  for (let i = 0; i < m; i++) {
    const z = M[5 + m + i], z2 = z * z;
    s2 += z2 * c[i];
    s4 += z2 * z2 * c[i];
  }
  const k = Math.sqrt(Q * s2);
  if (k === 0) return s2 === 0;
  const size = 1 + k * a;
  const margin = 1 - (Q * lB * s4) / (4 * k * size * size);
  if (!(margin >= DH_MARGIN)) return false;
  const f = (lB * k) / (2 * size);
  const zeta = c.map((v, i) => {
    const z = M[5 + m + i];
    return Math.log(v / M[5 + i]) - z * z * f;
  });
  // The inverse's relative roundoff is amplified near the fold by 1/margin.
  return Math.abs(dhKappa(M, zeta, m) - k) <= 1e-7 * k;
}

/** Debye–Hückel at ζ: { kappa (1/m), ionic (I = ½Σz²c, mol/m³), lnGamma (the largest |ln γ_i|), kappaA }, NaN past its fold (conditions.js's range). */
export function dhState(M, zeta) {
  const m = M[1], k = dhKappa(M, zeta, m), lB = M[3], a = M[4];
  if (!Number.isFinite(k)) return { kappa: NaN, ionic: NaN, lnGamma: NaN, kappaA: NaN };
  const f = (lB * k) / (2 * (1 + k * a));
  let z2max = 0;
  for (let i = 0; i < m; i++) z2max = Math.max(z2max, M[5 + m + i] * M[5 + m + i]);
  return { kappa: k, ionic: (k * k) / (2 * M[2]), lnGamma: z2max * f, kappaA: k * a };
}

// --- the laws
const sc = new Float64Array(MAX), sK = new Float64Array(MAX * MAX), sc2 = new Float64Array(MAX), sK2 = new Float64Array(MAX * MAX), gr = new Float64Array(2 * MAX + 2);
const block = (p, off) => p.subarray ? p.subarray(off) : p.slice(off);
function firstOrder(v, grad, X, out, n) {
  out.fill(0);
  out[0] = v;
  for (let k = 0; k < n; k++) for (let q = 1; q < out.length; q++) out[q] += grad[k] * X[k][q];
  return out;
}

// (its inputs rotated to start at its own species: input q is species (a + q) mod m's ζ)
const zr = new Float64Array(MAX);
function storeValue(p, x, slope) {
  const measure = p[0], a = p[1], M = block(p, 2), m = M[1];
  for (let q = 0; q < m; q++) zr[(a + q) % m] = x[q];
  evaluate(M, zr, sc, sK);
  for (let q = 0; q < m; q++) slope[q] = measure * sK[a * m + ((a + q) % m)];
  return measure * sc[a];
}
export const statStore = Object.freeze({
  name: 'statistics', version: 2, arity: -1, scratch: 0,
  value: storeValue,
  dual(p, X, out) {
    const m = p[3], x = new Float64Array(m);
    for (let b = 0; b < m; b++) x[b] = X[b][0];
    const v = storeValue(p, x, gr);
    return firstOrder(v, gr, X, out, m);
  },
  // (a one-species model's: ζ at an amount, the cold start's seed relation)
  inverse(p, amount) {
    const measure = p[0], M = block(p, 2), y = amount / measure;
    if (M[0] === KIND.fermiHalf) return fermiHalfInverse(y / M[2]);
    if (M[0] === KIND.fermiZero) { const r = y / M[2]; return r > 30 ? r + Math.log(-Math.expm1(-r)) : Math.log(Math.expm1(r)); }
    if (M[0] === KIND.lattice && M[1] === 1) return Math.log(y / (M[2] - y)) + Math.log(M[2] / M[3]); // (Langmuir: w = c/(c_max − c))
    if (M[0] === KIND.redlichKister) {
      const xx = y / M[2], n = M[4];
      return Math.log(xx / (1 - xx)) + Math.log(M[2] / M[3]) + rkG(M, 5, n, xx) - rkG(M, 5, n, 0);
    }
    return NaN;
  },
  pathChange: true,
  change(p, dx, before, after, x0) {
    if (p[2] === KIND.lattice && x0) return latticeChange(p, x0, dx);
    if (p[2] === KIND.redlichKister && x0) return p[0] * p[4] * occupancyChange(rkRise, p, 2, rkOccupancy(x0[0], block(p, 2), tmp), dx[0], (after - before) / (p[0] * p[4]));
    return pathChange(storeValue, p, x0, dx, before, after);
  },
});

// A lattice store's change over a step, in closed form without cancellation: with θ_b = w_b·θ₀ and
// w_b′ = w_b·e^{dx_b}, θ_a′ − θ_a = θ_a·[θ₀′·expm1(dx_a) + Σ_{b≠a} θ_b′·expm1(dx_a − dx_b)], every term
// a fraction in [0, 1] times a well-conditioned expm1. (after − before loses ε·|amount|, and near
// saturation the amount barely moves with its level, (1 − θ)·amount per RT: a port's surface at a
// bare fraction of 1e-3 jittered 1e-13 RT, above Newton's floor, and every step stalled in it.)
const lt0 = new Float64Array(MAX), lt1 = new Float64Array(MAX);
function latticeFractions(M, zeta, out) {
  const m = M[1], cMax = M[2];
  let top = 0;
  for (let b = 0; b < m; b++) top = Math.max(top, zeta[b] + Math.log(M[3 + b] / cMax));
  let s = Math.exp(-top);
  for (let b = 0; b < m; b++) { out[b] = Math.exp(zeta[b] + Math.log(M[3 + b] / cMax) - top); s += out[b]; }
  for (let b = 0; b < m; b++) out[b] /= s;
  return Math.exp(-top) / s; // θ₀
}
const zEnd = new Float64Array(MAX);
function latticeChange(p, x0, dx) {
  const measure = p[0], a = p[1], M = block(p, 2), m = M[1];
  // the inputs are rotated to start at a's own ζ (storeValue)
  for (let q = 0; q < m; q++) { zr[(a + q) % m] = x0[q]; zEnd[(a + q) % m] = x0[q] + dx[q]; }
  latticeFractions(M, zr, lt0);
  const bare1 = latticeFractions(M, zEnd, lt1);
  const da = dx[0];
  let bracket = bare1 * Math.expm1(da);
  for (let q = 1; q < m; q++) bracket += lt1[(a + q) % m] * Math.expm1(da - dx[q]);
  return measure * M[2] * lt0[a] * bracket;
}

// The excess of species a, ex_a = ζ_a − ln(c_a/c_ref,a), and dex[b] = ∂ex_a/∂ζ_b = δ_ab − K_ab/c_a,
// each from the model in the log domain, never through ln c: finite where c underflows (ex → 0 as
// the species goes dilute, the model's ideal limit), so a flux or a rate on it tends to the ideal
// law's instead of 0/0. NaN past Debye–Hückel's fold.
const SQRT8 = Math.sqrt(8), rkOut = new Float64Array(3);
export function excessOf(M, a, zeta, dex) {
  const kind = M[0], m = M[1];
  if (kind === KIND.fermiHalf || kind === KIND.fermiZero) {
    const z = zeta[0];
    // (below −30, the series' first term: 𝓕_{1/2}e^{−ζ} = 1 − e^ζ/√8 + …, ln(1 + e^ζ)e^{−ζ} = 1 − e^ζ/2 + …,
    // so ex and its slope are e^ζ/√8 or e^ζ/2 to a relative e^ζ)
    if (z < -30) { const u = kind === KIND.fermiHalf ? Math.exp(z) / SQRT8 : 0.5 * Math.exp(z); dex[0] = u; return u; }
    if (kind === KIND.fermiHalf) { const f = fermiHalf(z); dex[0] = 1 - fermiMinusHalf(z) / f; return z - Math.log(f); }
    const c = z > 0 ? z + Math.log1p(Math.exp(-z)) : Math.log1p(Math.exp(z));
    dex[0] = 1 - sig(z) / c;
    return z - Math.log(c);
  }
  if (kind === KIND.lattice) {
    // ex_a = ln(1 + Σw) for every a, ∂/∂ζ_b = w_b/(1 + Σw) = c_b/c_max
    const cMax = M[2];
    let top = 0;
    for (let b = 0; b < m; b++) top = Math.max(top, zeta[b] + Math.log(M[3 + b] / cMax));
    let s = Math.exp(-top), w = 0;
    for (let b = 0; b < m; b++) { lw[b] = Math.exp(zeta[b] + Math.log(M[3 + b] / cMax) - top); s += lw[b]; w += lw[b]; }
    for (let b = 0; b < m; b++) dex[b] = lw[b] / s;
    return top === 0 ? Math.log1p(w) : top + Math.log(s);
  }
  if (kind === KIND.redlichKister) {
    // ζ = ln(x/(1 − x)) + ln(c_max/c_ref) + g(x) − g(0), c = c_max·x: ex = −ln(1 − x) + g(x) − g(0), and
    // 1 − K/c = 1 − (1 − x)/(1 + x(1 − x)g′) = x(1 + (1 − x)g′)/(1 + x(1 − x)g′)
    rkOccupancy(zeta[0], M, rkOut);
    const x = rkOut[0], w = rkOut[1], n = M[4], gp = rkGp(M, 5, n, x);
    dex[0] = (x * (1 + w * gp)) / (1 + x * w * gp);
    return (x < 0.5 ? -Math.log1p(-x) : -Math.log(w)) + rkG(M, 5, n, x) - rkG(M, 5, n, 0);
  }
  if (kind === KIND.debyeHuckel) {
    // ex_a = ln γ_a = −z_a²f(κ), ∂ex_a/∂ζ_b = −z_a² f′ Q z_b² c_b/Δ
    const k = dhKappa(M, zeta, m);
    if (!Number.isFinite(k)) { dex.fill(NaN, 0, m); return NaN; }
    const Q = M[2], lB = M[3], ra = M[4], f = (lB * k) / (2 * (1 + k * ra)), fp = lB / (2 * (1 + k * ra) * (1 + k * ra));
    const za2 = M[5 + m + a] * M[5 + m + a];
    let s4 = 0;
    for (let b = 0; b < m; b++) { const z2 = M[5 + m + b] * M[5 + m + b]; lw[b] = z2 * M[5 + b] * Math.exp(zeta[b] + z2 * f); s4 += z2 * lw[b]; }
    const D = 2 * k - Q * fp * s4;
    for (let b = 0; b < m; b++) dex[b] = k > 0 ? (-za2 * fp * Q * lw[b]) / D : 0;
    return -za2 * f;
  }
  throw new RangeError(`statistics: no model of kind ${kind}`);
}

// The excess of species a at given concentrations c (mol/m³, the model's order): explicit in every
// model, the inverse of evaluate's c(ζ), ζ_a = ln(c_a/c_ref,a) + ex_a (a reference couple's level in a
// named solution, definition.js zeroChargeOf). NaN where c isn't a composition of the model (a lattice
// past c_max).
export function excessAt(M, a, c) {
  const kind = M[0], m = M[1];
  if (kind === KIND.fermiHalf) { const y = c[0] / M[2]; return fermiHalfInverse(y) - Math.log(y); }
  if (kind === KIND.fermiZero) { const y = c[0] / M[2]; return (y > 30 ? y + Math.log(-Math.expm1(-y)) : Math.log(Math.expm1(y))) - Math.log(y); }
  if (kind === KIND.lattice) { let s = 0; for (let b = 0; b < m; b++) s += c[b]; return s < M[2] ? -Math.log1p(-s / M[2]) : NaN; }
  if (kind === KIND.redlichKister) { const x = c[0] / M[2], n = M[4]; return x < 1 ? -Math.log1p(-x) + rkG(M, 5, n, x) - rkG(M, 5, n, 0) : NaN; }
  if (kind === KIND.debyeHuckel) {
    let s = 0;
    for (let b = 0; b < m; b++) s += M[5 + m + b] * M[5 + m + b] * c[b];
    const k = Math.sqrt(M[2] * s), za = M[5 + m + a];
    return (-za * za * M[3] * k) / (2 * (1 + k * M[4]));
  }
  throw new RangeError(`statistics: no model of kind ${kind}`);
}

const exL = new Float64Array(MAX), exR = new Float64Array(MAX), zl = new Float64Array(MAX), zrr = new Float64Array(MAX);
function sgValue(p, x, slope) {
  const g = p[0], a = p[1], rho = p[2], M = block(p, 3), m = M[1];
  for (let b = 0; b < m; b++) { zl[b] = x[b]; zrr[b] = x[m + b]; }
  const e = x[2 * m], d = x[2 * m + 1];
  // (ln(c/c_ref) = ζ − ex at each end, from the model's own excess: the right end's c at its own
  // c_ref, ρ·c_ref,L, a graded Fermi–Dirac species'; ex is c_ref's free)
  const xL = excessOf(M, a, zl, exL), xR = excessOf(M, a, zrr, exR), dd = d + xR - xL;
  const cref = crefOf(M, a);
  let N, nL = 0, nR = 0, dNdd, dNde;
  if (e <= 0) {
    const cL = cref * Math.exp(zl[a] - xL), b = bernoulli(dd), E = Math.expm1(e);
    N = -g * cL * b * E; nL = N; dNdd = -g * cL * bernoulliDerivative(dd) * E; dNde = -g * cL * b * Math.exp(e);
  } else {
    const cR = rho * cref * Math.exp(zrr[a] - xR), b = bernoulli(-dd), E = Math.expm1(-e);
    N = g * cR * b * E; nR = N; dNdd = -g * cR * bernoulliDerivative(-dd) * E; dNde = -g * cR * b * Math.exp(-e);
  }
  // through ln c_a and ex_a at each end: ∂ln c_a/∂ζ_b = δ_ab − ∂ex_a/∂ζ_b
  for (let b = 0; b < m; b++) {
    const own = a === b ? 1 : 0;
    slope[b] = nL * (own - exL[b]) - dNdd * exL[b];
    slope[m + b] = nR * (own - exR[b]) + dNdd * exR[b];
  }
  slope[2 * m] = dNde; slope[2 * m + 1] = dNdd;
  return N;
}
function crefOf(M, a) {
  const kind = M[0];
  return kind === KIND.lattice ? M[3 + a] : kind === KIND.debyeHuckel ? M[5 + a] : kind === KIND.redlichKister ? M[3] : M[2];
}
export const sgStat = Object.freeze({
  name: 'sg-statistics', version: 1, arity: -1, scratch: 0, affinity: Object.freeze({ input: -2, sign: -1 }), // e = η_R − η_L = −A
  value: sgValue,
  dual(p, X, out) {
    const n = X.length, x = new Float64Array(n);
    for (let k = 0; k < n; k++) x[k] = X[k][0];
    const v = sgValue(p, x, gr);
    return firstOrder(v, gr, X, out, n);
  },
});

// Scharfetter–Gummel between two ends each of which may be under a model (a membrane's permeability,
// features.js membraneFace): inConcentrations's base in its excess mode, inputs (x_L, x_R, d, e, ex_L,
// ex_R), x = ln(c/c_ref) at each end, d = z·Δφ̂ + Δ(μ°/RT) the ideal drift, e = η_R − η_L = −A;
// p = [g·c_ref]. The drift takes the ends' excesses, dd = d + ex_R − ex_L, so the two ends' forms
// agree (c_R = c_L·e^{e − dd}) and the flux g·(c_L·B(dd) − c_R·B(−dd)) vanishes with e: GHK at the
// ends' concentrations, as sgStat is within one model.
export const sgExcess = Object.freeze({
  name: 'sg-excess', version: 1, arity: 6, scratch: 0, affinity: Object.freeze({ input: 3, sign: -1 }),
  value(p, x, slope) {
    const e = x[3], dd = x[2] + x[5] - x[4];
    let N, dNdd;
    if (e <= 0) {
      const c = p[0] * Math.exp(x[0]), b = bernoulli(dd), E = Math.expm1(e);
      N = -c * b * E; slope[0] = N; slope[1] = 0; slope[3] = -c * b * Math.exp(e); dNdd = -c * bernoulliDerivative(dd) * E;
    } else {
      const c = p[0] * Math.exp(x[1]), b = bernoulli(-dd), E = Math.expm1(-e);
      N = c * b * E; slope[0] = 0; slope[1] = N; slope[3] = -c * b * Math.exp(-e); dNdd = -c * bernoulliDerivative(-dd) * E;
    }
    slope[2] = dNdd; slope[4] = -dNdd; slope[5] = dNdd;
    return N;
  },
});

// Kinetics in concentrations (inConcentrations): a rate law whose first G inputs are its
// participants' ζ in its kinetic prefactor (massAction, srh, auger, butlerVolmer, adsorptionRate,
// butlerVolmerDrawn, sgExcess: each forms c_ref·e^{x}), and whose affinity input is its last (or,
// butlerVolmerDrawn's, named by its channel). Under a model, x = ln(c/c_ref) = ζ − ex: the
// prefactor is a rate of encounters, so it reads concentrations; the affinity stays −Σν·η, so the
// (1 − e^{−a}) factor, detailed balance and the second-law kind are the base law's. (1.x's choice,
// src/regions.js, and the textbooks'; the alternative, generalised Planck's e^{Δμ/kT} at fixed
// absorptivity, is the activity form, docs/definition.md.) inConcentrations(base, nb, nIn, shape,
// excess): base's nb params and nIn inputs; shape[k] for each of its first G inputs: 0 for one passed
// through (an ideal participant's ζ), or the length of its model's block, whose m ζ inputs (in the
// model's order) stand in its place; p = [the base's nb params…, then per model participant: a (its
// slot), M…]. excess: the base takes each participant's ex after its own inputs (srhStat's emission
// terms). Memoised by shape. Its dual is first order, from the analytic gradient (as the stores').
const kineticLaws = new Map();
export function inConcentrations(base, nb, nIn, shape, excess = false) {
  const id = `${base.name}/${nb}/${nIn}/${shape.join(',')}/${excess}`;
  if (kineticLaws.has(id)) return kineticLaws.get(id);
  const G = shape.length, nb2 = excess ? nIn + G : nIn;
  const xb = new Float64Array(nb2), sb = new Float64Array(nb2), ex = new Float64Array(G), z = new Float64Array(MAX);
  const dex = shape.map(() => new Float64Array(MAX)), own = new Int32Array(G), width = new Int32Array(G), grad = new Float64Array(G * MAX + nIn);
  const law = Object.freeze({
    // (a base that names no affinity of its own, butler-volmer-drawn's, has its channel name it)
    name: `concentrations-${base.name}`, ...(base.version !== undefined && { version: `1.${base.version}` }), arity: -1, scratch: 0, ...(base.affinity && { affinity: Object.freeze({ input: -1, sign: base.affinity.sign }) }),
    value(p, x, slope) {
      let xi = 0, po = nb;
      for (let k = 0; k < G; k++) {
        if (shape[k] === 0) { xb[k] = x[xi]; ex[k] = 0; width[k] = 1; xi++; continue; }
        const a = p[po], M = block(p, po + 1), m = M[1];
        for (let b = 0; b < m; b++) z[b] = x[xi + b];
        ex[k] = excessOf(M, a, z, dex[k]);
        xb[k] = z[a] - ex[k]; own[k] = a; width[k] = m;
        xi += m; po += 1 + shape[k];
      }
      for (let k = G; k < nIn; k++) xb[k] = x[xi + k - G];
      if (excess) for (let k = 0; k < G; k++) xb[nIn + k] = ex[k];
      const r = base.value(p, xb, sb);
      xi = 0;
      for (let k = 0; k < G; k++) {
        if (shape[k] === 0) { slope[xi++] = sb[k]; continue; }
        const d = dex[k], se = excess ? sb[nIn + k] : 0;
        for (let b = 0; b < width[k]; b++) slope[xi + b] = sb[k] * ((b === own[k] ? 1 : 0) - d[b]) + se * d[b];
        xi += width[k];
      }
      for (let k = G; k < nIn; k++) slope[xi + k - G] = sb[k];
      return r;
    },
    dual(p, X, out) {
      const n = X.length, x = new Float64Array(n);
      for (let k = 0; k < n; k++) x[k] = X[k][0];
      const v = law.value(p, x, grad);
      return firstOrder(v, grad, X, out, n);
    },
  });
  kineticLaws.set(id, law);
  return law;
}
