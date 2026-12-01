// Butler–Volmer at an analytic diffuse layer's plane, its participants drawn across the layer
// (Frumkin/Levich; 1.x's F7, src/boundaries.js _diffuseDraws): one law, the reaction's rate with the
// layer's transport resistance in series, so no unknown of its own.
//
// CONTRACT
//
// A species a face reaction takes or makes at the plane crosses the layer against its resistance
// K_i = ∫ (c_i/c_i(x) − 1) dx (diffuse.js layerResistance): with N_i its flux toward the plane, its
// activity there is the undrawn one times d_i = 1 − N_i·K_i/(D_i·c_i), exact for a trace species
// (too dilute to shape the layer). A reaction's forward rate goes as Π over its reactants of
// c^|ν| and its backward one as Π over its products of c^ν (mass action, so Butler–Volmer's
// exponents sum to |ν| and 0), and N_i = −ν_i·r, so with κ_i = K_i/(D_i·c_i) the drawn rate is the
// root of
//     g(r) = r − r̄_f·Π_reactants (1 − |ν|κ·r)^|ν| + r̄_b·Π_products (1 + νκ·r)^ν = 0,
// r̄_f, r̄_b the undrawn forward and backward rates (r̄_f − r̄_b Butler–Volmer's). For κ ≥ 0, g rises
// strictly (g' ≥ 1), g(0) = −(r̄_f − r̄_b), so the root is unique and has the sign of the affinity:
// the law is dissipative (r·a > 0 off a = 0), exactly. Where the layer gathers a participant, K < 0
// (bounded by about its width, −2/κ_D for a z:z salt's counter-ion), a negative resistance: the
// factor 1 + νκr can then fall through zero and the dissipation turn negative, so a gathered
// participant is read undrawn (κ = 0): an error in its plane activity of |N·K/(D·c)| ≤ 2λ_D·N/(D·c),
// of the order of the layer's own thickness, which the analytic layer leaves out (its bulk resistor
// spans the cell, ~3λ_D/L in Y: test2/electrode-diffuse.test.js).
// Under Maxwell–Stefan (stefan.js) D_i is the participant's Đ with the solvent (definition.js
// maxwellStefanOf): the draw is the dilute limit of the mixture's transport across the layer, as the
// layer's isotherm is dilute Poisson–Boltzmann, exact as c_S → ∞ (a Fe³⁺/Fe²⁺ cell against Nernst–
// Planck: 5e-15 at c_S = 1e8; test2/stefan.test.js), off at first order in the solutes' fraction and
// in their mutual friction (−1.4e-4 of the current at −0.2 V with 1.6 mol/m³ of ions in 30 of
// solvent and ion–ion Đ 1e-9, bulk and layer together; the MS review's finding 7, run).
// Exact past the trace limit: no. A participant concentrated enough to shape the layer is drawn as if
// it didn't (its draw moves the layer's charge too), and past the limiting current a repelled one's
// plane runs out (d → 0: r → the layer's transport limit D·c/K).
//
// What it leaves out, as an indicator at a state (drawReport, readout.js electrodes' draw): each
// electrolyte participant's θ = N·K/(D·c), its plane activity's deficit (1 − d; a gathered one's
// N·K/(D·c) too, its error read undrawn), and the shift of the layer's drop its draw would make
// were the layer's charge to feel it: its content falls by θ·c·J/K (diffuse.js layerDraw), a charge
// δq = −z·F·θ·c·J/K, the drop moving by −δq/(∂q/∂s) (thermal units, the plane's charge held: an
// upper bound, the Stern gap in series taking part). A repelled participant's J/K goes as e^{−u}
// (u = |z·s|/2), so the feedback is small wherever θ is large: θ near 1 needs K ≳ the bulk's
// length, a strong repulsion.
//
// butlerVolmerDrawn, inputs (ζ_0 … ζ_{m−1} of the electrolyte participants at the plane, a the
// affinity, s the layer's drop, ζ_0 … ζ_{n−1} of the layer's ions at the edge); p = [k0, α, m, e…(m),
// ν…(m), D…(m), ion…(m) (each participant's index among the layer's ions, −1 for a neutral one), n,
// A, c_ref…(n), z…(n)]. Its affinity input is a (input m). Dual: first order, from the analytic
// gradient (implicit in r).
import { layerResistance, layerDraw, diffuseLayer, diffuseScratch } from './diffuse.js';
import { FARADAY } from './constants.js';
import { butlerVolmer } from './constitutive.js';

// d^q for a stoichiometric (integer) q ≥ 1
function ipow(d, q) { let v = d; for (let k = 1; k < q; k++) v *= d; return v; }

const scratch = new Map();
function scratchFor(m, n) {
  const key = `${m}:${n}`;
  if (!scratch.has(key)) {
    scratch.set(key, {
      c: new Float64Array(n), z: new Float64Array(n), res: { dKdc: new Float64Array(n) }, kap: new Float64Array(m),
      dkds: new Float64Array(m), dkdz: new Float64Array(m * n), plain: new Float64Array(m + 1), x: new Float64Array(m + 1),
    });
  }
  return scratch.get(key);
}

function unpack(p) {
  const m = p[2], e = 3, nu = e + m, D = nu + m, ion = D + m, n = p[ion + m], A = p[ion + m + 1], cref = ion + m + 2, zi = cref + n;
  return { k0: p[0], alpha: p[1], m, e, nu, D, ion, n, A, cref, zi };
}

function value(p, x, slope) {
  const u = unpack(p), { m, n, alpha } = u, S = scratchFor(m, n), a = x[m], s = x[m + 1];
  // the undrawn law, its value and slopes (Butler–Volmer's own, saturation included)
  for (let k = 0; k <= m; k++) S.x[k] = x[k];
  const bvp = [u.k0, alpha, ...Array.from({ length: m }, (_, k) => p[u.e + k])];
  const rbar = butlerVolmer.value(bvp, S.x, S.plain);
  // each participant's κ = max(K, 0)/(D·c_edge), and its slopes in s and the edge ζ's
  for (let j = 0; j < n; j++) { S.c[j] = p[u.cref + j] * Math.exp(x[m + 2 + j]); S.z[j] = p[u.zi + j]; }
  let any = false;
  S.dkdz.fill(0);
  for (let k = 0; k < m; k++) {
    S.kap[k] = 0; S.dkds[k] = 0;
    const i = p[u.ion + k];
    if (i < 0) continue;
    layerResistance(S.c, S.z, n, s, u.A, S.z[i], S.res);
    if (!(S.res.K > 0)) continue;
    const Dc = p[u.D + k] * S.c[i];
    S.kap[k] = S.res.K / Dc;
    S.dkds[k] = S.res.dKds / Dc;
    for (let j = 0; j < n; j++) S.dkdz[k * n + j] = (S.res.dKdc[j] * S.c[j]) / Dc - (j === i ? S.kap[k] : 0);
    any = true;
  }
  slope.fill(0);
  if (!any || rbar === 0 || !Number.isFinite(rbar)) {
    for (let k = 0; k <= m; k++) slope[k] = S.plain[k];
    return rbar;
  }
  // forward and backward rates apart: r̄ = r̄_f − r̄_b, r̄_f = pre·e^{αa}, r̄_b = pre·e^{−(1−α)a}
  let sum = 0;
  for (let k = 0; k < m; k++) sum += p[u.e + k] * x[k];
  const pre = u.k0 * Math.exp(sum), rf = pre * Math.exp(alpha * a), rb = pre * Math.exp(-(1 - alpha) * a);
  if (!Number.isFinite(rf) || !Number.isFinite(rb)) {
    for (let k = 0; k <= m; k++) slope[k] = S.plain[k];
    return rbar;
  }
  const nu = (k) => p[u.nu + k];
  const parts = (r) => {
    let Ff = 1, Fb = 1, sf = 0, sb = 0;
    for (let k = 0; k < m; k++) {
      if (S.kap[k] === 0) continue;
      const v = nu(k), d = 1 + v * S.kap[k] * r, q = Math.abs(v);
      if (v < 0) { Ff *= ipow(d, q); sf += (q * v * S.kap[k]) / d; } else { Fb *= ipow(d, q); sb += (q * v * S.kap[k]) / d; }
    }
    return { Ff, Fb, sf, sb, g: r - rf * Ff + rb * Fb, dg: 1 - rf * Ff * sf + rb * Fb * sb };
  };
  // the root lies between 0 and r̄ (g(0) = −r̄, g(r̄) has r̄'s sign), and where every drawn factor
  // 1 + νκr stays positive: at a product's edge of that (its factor 0) g < 0, at a reactant's g > 0,
  // so the root is inside it (an even power there would otherwise give g a spurious root past it, a
  // heavily drawn product's r̄ far outside): safeguarded Newton from inside
  let lo = Math.min(0, rbar), hi = Math.max(0, rbar);
  for (let k = 0; k < m; k++) {
    if (S.kap[k] === 0) continue;
    const edge = -1 / (nu(k) * S.kap[k]);
    if (nu(k) > 0) lo = Math.max(lo, edge); else hi = Math.min(hi, edge);
  }
  let r = rbar > lo && rbar < hi ? rbar : (lo + hi) / 2;
  for (let it = 0; it < 200; it++) {
    const q = parts(r);
    if (q.g > 0) hi = r; else if (q.g < 0) lo = r; else break;
    let next = r - q.g / q.dg;
    if (!(next > lo && next < hi)) next = (lo + hi) / 2;
    if (Math.abs(next - r) <= 4 * Number.EPSILON * Math.abs(r) || hi - lo <= 4 * Number.EPSILON * Math.abs(r)) { r = next; break; }
    r = next;
  }
  // slopes by the implicit function: ∂r/∂x = −(∂g/∂x)/(∂g/∂r)
  const q = parts(r), inv = 1 / q.dg;
  for (let k = 0; k < m; k++) slope[k] = -(-q.Ff * p[u.e + k] * rf + q.Fb * p[u.e + k] * rb) * inv;
  slope[m] = -(-q.Ff * alpha * rf - q.Fb * (1 - alpha) * rb) * inv;
  // through κ: ∂g/∂κ_k = −r̄_f F_f·|ν|ν r/d (reactant) or r̄_b F_b·|ν|ν r/d (product)
  for (let k = 0; k < m; k++) {
    if (S.kap[k] === 0) continue;
    const v = nu(k), d = 1 + v * S.kap[k] * r, dgk = (v < 0 ? -rf * q.Ff : rb * q.Fb) * ((Math.abs(v) * v * r) / d);
    slope[m + 1] += -dgk * S.dkds[k] * inv;
    for (let j = 0; j < n; j++) slope[m + 2 + j] += -dgk * S.dkdz[k * n + j] * inv;
  }
  return r;
}

const grads = new Map();
export const butlerVolmerDrawn = Object.freeze({
  name: 'butler-volmer-drawn', version: 1, arity: -1, scratch: 0,
  // (its affinity input: a, after the m participants' ζ; layout reads it by index from the end, so
  // given per channel: features.js sets the channel's affinity)
  value,
  dual(p, X, out) {
    const k = X.length;
    if (!grads.has(k)) grads.set(k, { x: new Float64Array(k), g: new Float64Array(k) });
    const { x, g } = grads.get(k);
    for (let q = 0; q < k; q++) x[q] = X[q][0];
    const v = value(p, x, g);
    out.fill(0);
    out[0] = v;
    for (let q = 0; q < k; q++) for (let l = 1; l < out.length; l++) out[l] += g[q] * X[q][l];
    return out;
  },
});

/** The draw at a state, per electrolyte participant k: { k, theta, drawn, shift } (above). */
export function drawReport(p, x, r) {
  const u = unpack(p), { m, n } = u, c = new Float64Array(n), z = new Float64Array(n), s = x[m + 1];
  for (let j = 0; j < n; j++) { c[j] = p[u.cref + j] * Math.exp(x[m + 2 + j]); z[j] = p[u.zi + j]; }
  const out = diffuseScratch(n), B = 2 * FARADAY * u.A;
  diffuseLayer(c, z, n, s, { A: u.A, B }, out);
  const res = { dKdc: new Float64Array(n) }, list = [];
  for (let k = 0; k < m; k++) {
    const i = p[u.ion + k];
    if (i < 0) { list.push({ k, theta: 0, drawn: false, shift: 0 }); continue; }
    layerResistance(c, z, n, s, u.A, z[i], res);
    const theta = (-p[u.nu + k] * r * res.K) / (p[u.D + k] * c[i]);
    const { J } = layerDraw(c, z, n, s, u.A, z[i]);
    const dq = res.K !== 0 ? (-z[i] * FARADAY * theta * c[i] * J) / res.K : 0;
    list.push({ k, theta, drawn: res.K > 0, shift: out.dqds !== 0 ? -dq / out.dqds : 0 });
  }
  return list;
}
