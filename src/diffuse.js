// A diffuse (Gouy–Chapman) layer as an isotherm: the Boltzmann layer
// of an electroneutral (ε = 0) bulk beside a face's outermost plane, held as its surface excesses
// and its charge, functions of the layer's drop and the edge node's bulk composition. 1.x's
// src/diffuse.js (its dilute case), for src's laws.
//
// CONTRACT
//
// diffuseLayer(c, z, n, s, units, out) is a pure function of its arguments.
//   c (mol/m³): the bulk concentrations at the edge node, n of them; z their charges; s = Fψ/RT, the
//   drop ψ = φ(plane) − φ(edge) in thermal units; units = { A: √(εRT/2)/F, B: √(2εRT) }, ε the
//   layer's permittivity (diffuseUnits). It fills out (diffuseScratch(n)):
//   q    the layer's charge per area (C/m²), −B·s·√R(s), R(t)·t² = Σ c_j (e^{−z_j t} − 1 + z_j t), the
//        first integral of Poisson–Boltzmann: exact where the bulk is neutral (Σ z c = 0); its linear
//        term keeps it ≥ 0 off neutrality, as Newton's iterates are;
//   gam  each species' surface excess ∫ (c_i(x) − c_i) dx (mol/m²), c_i·A ∫₀ˢ E_i(t)/√R(t) dt,
//        E_i(t) = (e^{−z_i t} − 1)/t, by Gauss–Legendre (8 points a panel, a panel per unit of
//        z_max·|s|): smooth through s = 0, where everything vanishes;
//   and their derivatives: dqds, dqdc[j] = ∂q/∂c_j, dgds[i] = ∂Γ_i/∂s (the fundamental theorem),
//   dgdc[i·n + j] = ∂Γ_i/∂c_j (under the integral).
// Invariants (each checked in test/diffuse.test.js):
//   1. F Σ z_i Γ_i = q at a neutral bulk (Gauss's law across the layer), to the quadrature's error;
//   2. a z:z salt's closed forms, q = −√(8εRTc)·sinh(zs/2), Γ_± = (2c/κ)(e^{∓zs/2} − 1);
//   3. Gibbs adsorption, dω = +(q/F)·RT ds − Σ Γ_i dμ_i (q the layer's charge, the plane's −q:
//      Lippmann's dγ = −σ dψ − ΣΓ dμ with σ = −q): at a neutral bulk along neutral changes
//      of composition, ∂Γ_i/∂s = −∂(q/F)/∂ln c_i and ∂Γ_i/∂ln c_j = ∂Γ_j/∂ln c_i (the linear term,
//      zero there, is what breaks them off it);
//   4. the derivatives are the functions' (central differences).
// Arguments past |z s| = 600 are held there (e^600 is the end of double precision).
//
// The laws (src's constitutive form; each a pure function of its inputs, value and dual):
//   diffuseExcess  a species' Γ_i, a store on the edge's balance row: inputs (ζ_i, s, ζ_j for j ≠ i
//                  in order), ζ = ln(c/c_ref); p = [n, i, A, B, c_ref…, z…], value Γ_i·measure (1);
//   diffuseCharge  the layer's displacement from its plane to its edge, −q/F (mol/m² of charge), a
//                  store channel: inputs (s, ζ_0 … ζ_{n−1}); p = [n, A, B, F, c_ref…, z…]; its affinity s.
// Their duals are first order, from the analytic gradient; Γ_i's and −q/F's finite change over a step
// is the two evaluated values' difference.

// Gauss–Legendre, 8 points on [0, 1].
import { pathChange } from './kernels/path.js';
const GL_X = [0.019855071751231856, 0.10166676129318664, 0.2372337950418355, 0.4082826787521751, 0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681];
const GL_W = [0.05061426814518813, 0.11119051722668724, 0.15685332293894363, 0.18134189168918100, 0.18134189168918100, 0.15685332293894363, 0.11119051722668724, 0.05061426814518813];
const CAP = 600;

// ρ(x) = (e^{−x} − 1 + x)/x² (1/2 at 0), by its series where the difference would cancel
function rho(x) {
  if (x > CAP) x = CAP;
  else if (x < -CAP) x = -CAP;
  if (Math.abs(x) < 0.5) {
    let term = 0.5, sum = 0.5;
    for (let k = 1; k < 18; k++) {
      term *= -x / (k + 2);
      sum += term;
    }
    return sum;
  }
  return (Math.expm1(-x) + x) / (x * x);
}
// e(x) = (1 − e^{−x})/x (1 at 0): E_i(t) = −z_i e(z_i t)
function eps1(x) {
  if (x > CAP) x = CAP;
  else if (x < -CAP) x = -CAP;
  return x === 0 ? 1 : -Math.expm1(-x) / x;
}

// R(t) and, per species, R_j = ∂R/∂c_j = z_j² ρ(z_j t) and E_j(t)
function functionsAt(c, z, n, t, at) {
  let R = 0;
  for (let j = 0; j < n; j++) {
    at.Rj[j] = z[j] !== 0 ? z[j] * z[j] * rho(z[j] * t) : 0;
    if (c[j] > 0) R += c[j] * at.Rj[j];
    at.E[j] = z[j] !== 0 ? -z[j] * eps1(z[j] * t) : 0;
  }
  at.R = R;
  return at;
}

/** The diffuse layer's charge, excesses and their derivatives (the contract above). */
export function diffuseLayer(c, z, n, s, { A, B }, out) {
  const { dqdc, gam, dgds, dgdc, at, I } = out;
  let zmax = 0;
  for (let i = 0; i < n; i++) if (c[i] > 0) zmax = Math.max(zmax, Math.abs(z[i]));
  gam.fill(0); dgds.fill(0); dgdc.fill(0); dqdc.fill(0);
  if (zmax === 0) { out.q = 0; out.dqds = 0; return out; }
  functionsAt(c, z, n, s, at);
  const sqR = Math.sqrt(at.R);
  out.q = -B * s * sqR;
  let dq = 0;
  for (let i = 0; i < n; i++) {
    if (!(c[i] > 0) || z[i] === 0) continue;
    dgds[i] = (c[i] * A * at.E[i]) / sqR;
    dq += c[i] * z[i] * at.E[i];
  }
  // ∂q/∂s = −B·sign(s)·G'/(2√G), G = R s², G' = −s Σ c z E: B·Σ c z E/(2√R) (1.x's)
  out.dqds = (B * dq) / (2 * sqR);
  for (let j = 0; j < n; j++) dqdc[j] = (-B * s * at.Rj[j]) / (2 * sqR);
  if (s === 0) return out;
  const panels = Math.max(1, Math.ceil(Math.min(Math.abs(s), CAP) * zmax)), h = s / panels;
  I.fill(0);
  for (let p = 0; p < panels; p++) {
    for (let k = 0; k < 8; k++) {
      const t = (p + GL_X[k]) * h, w = GL_W[k] * h;
      functionsAt(c, z, n, t, at);
      const r12 = 1 / Math.sqrt(at.R), r32 = r12 / at.R;
      for (let i = 0; i < n; i++) {
        if (z[i] === 0) continue;
        I[i] += w * at.E[i] * r12;
        if (!(c[i] > 0)) continue;
        const f = -0.5 * w * at.E[i] * r32 * c[i];
        for (let j = 0; j < n; j++) dgdc[i * n + j] += f * at.Rj[j];
      }
    }
  }
  for (let i = 0; i < n; i++) {
    if (z[i] === 0) continue;
    gam[i] = (c[i] > 0 ? c[i] : 0) * A * I[i];
    for (let j = 0; j < n; j++) dgdc[i * n + j] *= A;
    dgdc[i * n + i] += A * I[i];
  }
  return out;
}

/**
 * The layer's resistance to a trace species of charge zi crossing it, K = ∫ (c_i/c_i(x) − 1) dx (m),
 * the length of bulk the layer adds to its path (c_i(x) = c_i·e^{−zi·ψ(x)}): A·∫₀ˢ H(t)/√R(t) dt,
 * H(t) = (e^{zi·t} − 1)/t, by the excesses' quadrature. Its flux N toward the plane leaves the plane's
 * activity a_edge·(1 − N·K/(D·c)) (1.x's src/diffuse.js draw). K > 0 where the layer repels it (it
 * grows as c/c_plane), K < 0 where it gathers it, bounded by the layer's width (−2/κ for a z:z
 * salt's counter-ion). Fills out { K, dKds, dKdc[j] } (out.dKdc of length n); a z:z salt's closed
 * form K_± = (2/κ)(e^{±z s/2} − 1) (test/electrode-draw.test.js).
 */
export function layerResistance(c, z, n, s, A, zi, out) {
  const at = out.at ?? (out.at = { R: 0, Rj: new Float64Array(n), E: new Float64Array(n) });
  out.K = 0; out.dKds = 0; out.dKdc.fill(0);
  if (zi === 0 || s === 0) {
    if (zi !== 0) { functionsAt(c, z, n, 0, at); out.dKds = (A * zi) / Math.sqrt(at.R); }
    return out;
  }
  let zmax = Math.abs(zi);
  for (let i = 0; i < n; i++) if (c[i] > 0) zmax = Math.max(zmax, Math.abs(z[i]));
  const H = (t) => zi * eps1(-zi * t);
  functionsAt(c, z, n, s, at);
  out.dKds = (A * H(s)) / Math.sqrt(at.R);
  const panels = Math.max(1, Math.ceil(Math.min(Math.abs(s), CAP) * zmax)), h = s / panels;
  let K = 0;
  for (let p = 0; p < panels; p++) {
    for (let k = 0; k < 8; k++) {
      const t = (p + GL_X[k]) * h, w = GL_W[k] * h;
      functionsAt(c, z, n, t, at);
      const r12 = 1 / Math.sqrt(at.R), Ht = H(t);
      K += w * Ht * r12;
      const f = -0.5 * w * Ht * r12 / at.R;
      for (let j = 0; j < n; j++) out.dKdc[j] += f * at.Rj[j];
    }
  }
  out.K = A * K;
  for (let j = 0; j < n; j++) out.dKdc[j] *= A;
  return out;
}

/**
 * The draw's feedback on the layer, for the trace-species test (readout.js electrodes' draw): with
 * K(x) the resistance of the layer beyond x (K(plane) = K above), J = ∫ (c_i(x)/c_i)·K(x) dx (m²),
 * A·∫₀ˢ e^{−zi·t}·K(t)/(t·√R(t)) dt, K(t) = A·∫₀ᵗ H(u)/√R(u) du accumulated along the same panels
 * (8 points within each panel to each point). A flux N toward the plane depletes the layer's c_i(x)
 * by (N/(D·c_i))·c_i(x)·K(x) (Nernst–Planck at a fixed ψ), so its content by θ·c_i·J/K, θ = N·K/(D·c_i):
 * what the trace draw leaves out of the layer's charge. A z:z salt's closed form, u = ±z·s/2 for an
 * ion of charge ±z: J = (4/κ²)·(1 − ln 2 − e^{−u} + ln(1 + e^{−u})) (test/electrode-draw.test.js).
 * Returns { K, J }.
 */
export function layerDraw(c, z, n, s, A, zi) {
  const at = { R: 0, Rj: new Float64Array(n), E: new Float64Array(n) };
  if (zi === 0 || s === 0) return { K: 0, J: 0 };
  let zmax = Math.abs(zi);
  for (let i = 0; i < n; i++) if (c[i] > 0) zmax = Math.max(zmax, Math.abs(z[i]));
  const H = (t) => zi * eps1(-zi * t), g = (t) => (functionsAt(c, z, n, t, at), H(t) / Math.sqrt(at.R));
  const panels = Math.max(1, Math.ceil(Math.min(Math.abs(s), CAP) * zmax)), h = s / panels;
  let K = 0, J = 0;
  for (let p = 0; p < panels; p++) {
    const ta = p * h;
    for (let k = 0; k < 8; k++) {
      const t = ta + GL_X[k] * h, w = GL_W[k] * h;
      // K(t): the panels before, and this one's part to t
      let Kt = K;
      for (let q = 0; q < 8; q++) Kt += GL_W[q] * (t - ta) * g(ta + GL_X[q] * (t - ta));
      functionsAt(c, z, n, t, at);
      J += (w * Math.exp(-zi * t) * Kt) / (t * Math.sqrt(at.R));
    }
    for (let q = 0; q < 8; q++) K += GL_W[q] * h * g(ta + GL_X[q] * h);
  }
  return { K: A * K, J: A * A * J };
}

/** A scratch object for diffuseLayer over n species. */
export function diffuseScratch(n) {
  return {
    q: 0, dqds: 0, dqdc: new Float64Array(n), gam: new Float64Array(n), dgds: new Float64Array(n), dgdc: new Float64Array(n * n),
    at: { R: 0, Rj: new Float64Array(n), E: new Float64Array(n) }, I: new Float64Array(n),
  };
}

/** The constants A = √(εRT/2)/F and B = √(2εRT) for a layer of permittivity eps (F/m) at RT (J/mol). */
export function diffuseUnits(eps, RT, F) {
  return { A: Math.sqrt((eps * RT) / 2) / F, B: Math.sqrt(2 * eps * RT) };
}

// --- the laws (constitutive.js's form) ---
// the layer at the inputs' composition: c_j = c_ref,j·e^{ζ_j}. A layer is one function of (c, z, s,
// A, B), read by each of its species' excesses and by its charge, at each evaluated point and along
// each step's path (kernels/path.js): 82% of the axon's quadratures were repeats. So the last RING
// layers are kept, each in its own scratch, and a call whose arguments match one bit for bit
// (Object.is: −0 is not 0) returns it. diffuseLayer is pure and fills every output its callers read,
// so a kept layer is the recomputation's value exactly. (A caller reads its layer before the next
// call: a ring slot is overwritten only after RING misses.)
const RING = 8;
const rings = new Map();
function ringFor(n) {
  let R = rings.get(n);
  if (!R) {
    const slot = () => ({ out: diffuseScratch(n), c: new Float64Array(n), z: new Float64Array(n), s: NaN, A: NaN, B: NaN });
    R = { next: 0, used: 0, slots: Array.from({ length: RING }, slot), c: new Float64Array(n), z: new Float64Array(n) };
    rings.set(n, R);
  }
  return R;
}
// the layer at R.c, R.z (the probe, filled by the caller), s, A, B: kept or computed
function layerOf(R, n, s, A, B) {
  const { c, z } = R;
  for (let q = 0; q < R.used; q++) {
    const S = R.slots[q];
    if (!Object.is(S.s, s) || !Object.is(S.A, A) || !Object.is(S.B, B)) continue;
    let same = true;
    for (let j = 0; j < n && same; j++) same = Object.is(S.c[j], c[j]) && Object.is(S.z[j], z[j]);
    if (same) return S;
  }
  const S = R.slots[R.next];
  R.next = (R.next + 1) % RING;
  if (R.used < RING) R.used++;
  S.c.set(c); S.z.set(z); S.s = s; S.A = A; S.B = B;
  diffuseLayer(S.c, S.z, n, s, { A, B }, S.out);
  return S;
}
function layerAt(p, base, s, zetaOf) {
  const n = p[0], R = ringFor(n);
  for (let j = 0; j < n; j++) { R.c[j] = p[base + j] * Math.exp(zetaOf(j)); R.z[j] = p[base + n + j]; }
  return layerOf(R, n, s, p[base - 2], p[base - 1]);
}
// a first-order dual from a value and its gradient over the inputs
function dualOf(value, grad, X, out) {
  out.fill(0);
  out[0] = value;
  for (let k = 0; k < grad.length; k++) { const x = X[k]; for (let q = 1; q < out.length; q++) out[q] += grad[k] * x[q]; }
  return out;
}

// Γ_i: inputs (ζ_i, s, ζ_j for j ≠ i); p = [n, i, A, B, c_ref…, z…]
const excessGrad = new Map();
function excessValue(p, x, slope) {
  const n = p[0], i = p[1];
  const zetaOf = (j) => (j === i ? x[0] : x[2 + (j < i ? j : j - 1)]);
  const S = layerAt(p, 4, x[1], zetaOf), { out, c } = S;
  slope[0] = out.dgdc[i * n + i] * c[i];
  slope[1] = out.dgds[i];
  for (let j = 0; j < n; j++) if (j !== i) slope[2 + (j < i ? j : j - 1)] = out.dgdc[i * n + j] * c[j];
  return out.gam[i];
}
export const diffuseExcess = Object.freeze({
  name: 'diffuse-excess', version: 1, arity: -1, scratch: 0, excess: true, // (of either sign, 0 on an uncharged plane)
  value: excessValue,
  // (a step's finite change: along a small step the path integral of its slopes, kernels/path.js;
  // after − before, two values of the layer's size, lost the change at tiny steps)
  pathChange: true,
  change(p, dx, before, after, x0) { return pathChange(excessValue, p, x0, dx, before, after); },
  dual(p, X, out) {
    const m = X.length;
    if (!excessGrad.has(m)) excessGrad.set(m, { x: new Float64Array(m), g: new Float64Array(m) });
    const { x, g } = excessGrad.get(m);
    for (let k = 0; k < m; k++) x[k] = X[k][0];
    return dualOf(excessValue(p, x, g), g, X, out);
  },
});

// −q/F: inputs (s, ζ_0 … ζ_{n−1}); p = [n, A, B, F, c_ref…, z…]
function chargeValue(p, x, slope) {
  const n = p[0], F = p[3];
  // (layerAt reads A, B just before its base: here p[1], p[2], so base 4 with F between: copy)
  const R = ringFor(n);
  for (let j = 0; j < n; j++) { R.c[j] = p[4 + j] * Math.exp(x[1 + j]); R.z[j] = p[4 + n + j]; }
  const S = layerOf(R, n, x[0], p[1], p[2]);
  slope[0] = -S.out.dqds / F;
  for (let j = 0; j < n; j++) slope[1 + j] = (-S.out.dqdc[j] * S.c[j]) / F;
  return -S.out.q / F;
}
const chargeGrad = new Map();
export const diffuseCharge = Object.freeze({
  name: 'diffuse-charge', version: 1, arity: -1, scratch: 0, affinity: Object.freeze({ input: 0, sign: 1 }),
  value: chargeValue,
  // (a step's finite change, as Γ_i's, kernels/path.js; advance reads Gauss rows beside a conductor
  // as their change, step-equation.js, and needs one from each contributor)
  pathChange: true,
  change(p, dx, before, after, x0) { return pathChange(chargeValue, p, x0, dx, before, after); },
  dual(p, X, out) {
    const m = X.length;
    if (!chargeGrad.has(m)) chargeGrad.set(m, { x: new Float64Array(m), g: new Float64Array(m) });
    const { x, g } = chargeGrad.get(m);
    for (let k = 0; k < m; k++) x[k] = X[k][0];
    return dualOf(chargeValue(p, x, g), g, X, out);
  },
});
