// Butler–Volmer (or Marcus–Hush–Chidsey) at an analytic diffuse layer's plane, its participants drawn across the layer
// (Frumkin/Levich; 1.x's src/boundaries.js _diffuseDraws): one law, the reaction's rate with the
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
// participant is read undrawn (κ = 0): the layer no resistance to it. That is its physics, to the
// layer's width: across a gathering layer ĉ (c e^{zψ}, whose log is the level) moves as dĉ/dx =
// −N·e^{zψ}/D with e^{zψ} ≪ 1, so the level is nearly flat there, and the face node shows the plane's
// level. What K < 0 measures is the bulk's span the layer short-cuts: the bulk outside it is high by
// N·|K|/D in concentration (the same at every distance, relative ≤ |K|/x at x from the face), and the
// rate and the current are off by about |K|/L, L the cell (~3λ_D/L in Y: test/electrode-diffuse.test.js).
// θ = N·K/(D·c), c the face node's, is that offset against the face's own concentration: large where a
// drained reactant's face concentration is under it, which moves neither the face's level nor the
// current. steps.html's Fe³⁺ at η = −0.5 V, θ = −25, against a resolved layer: the face's level the
// plane's to 0.004 RT, the current to 6e-6, the bulk 5.7e-6 mol/m³ high (0.33 RT at 2 nm, 0.03 at 16
// nm: test/gathered-draw.test.js). 1.x's bounded row (src/boundaries.js, w = −X/√(1 + X²)) put the
// face's level up to 1 RT under the plane's, below every level the resolved profile has; the linear
// draw itself (κ < 0) has no steady state there, its face concentration a bulk extrapolation under 0.
// Under Maxwell–Stefan (stefan.js) D_i is the participant's Đ with the solvent (definition.js
// maxwellStefanOf): the draw is the dilute limit of the mixture's transport across the layer, as the
// layer's isotherm is dilute Poisson–Boltzmann, exact as c_S → ∞ (a Fe³⁺/Fe²⁺ cell against Nernst–
// Planck: 5e-15 at c_S = 1e8; test/stefan.test.js), off at first order in the solutes' fraction and
// in their mutual friction (−1.4e-4 of the current at −0.2 V with 1.6 mol/m³ of ions in 30 of
// solvent and ion–ion Đ 1e-9, bulk and layer together).
// Exact past the trace limit: no. A participant concentrated enough to shape the layer is drawn as if
// it didn't (its draw moves the layer's charge too), and past the limiting current a repelled one's
// plane runs out (d → 0: r → the layer's transport limit D·c/K).
//
// What it leaves out, as an indicator at a state (drawReport, readout.js electrodes' draw): each
// electrolyte participant's θ = N·K/(D·c), its plane activity's deficit (1 − d; a gathered one's
// N·K/(D·c) too, the bulk's offset beside the face against the face's concentration, above), and the shift of the layer's drop its draw would make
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
// marcusDrawn, Marcus–Hush–Chidsey's (constitutive.js marcus) drawn the same way: its inputs
// butlerVolmerDrawn's, p = [k0, λ/RT, m, I(λ, 0), ν…(m), D…(m), ion…(m), n, A, c_ref…(n), z…(n)].
import { layerResistance, layerDraw, diffuseLayer, diffuseScratch } from './diffuse.js';
import { FARADAY } from './constants.js';
import { butlerVolmer, marcus } from './constitutive.js';
import { mhcIntegral } from './kernels/marcus.js';

// where a drawn rate's slopes are read from what its draw leaves: a participant's factor under its rounding, and a side drawn to this share of itself
const NEAR_EDGE = 1e-6, FAR_DRAWN = 1e-3;
const scratch = new Map();
function scratchFor(m, n) {
  const key = `${m}:${n}`;
  if (!scratch.has(key)) {
    scratch.set(key, {
      c: new Float64Array(n), z: new Float64Array(n), res: { dKdc: new Float64Array(n) }, kap: new Float64Array(m),
      dkds: new Float64Array(m), dkdz: new Float64Array(m * n), plain: new Float64Array(m + 1), x: new Float64Array(m + 1),
      dF: new Float64Array(m + 1), dB: new Float64Array(m + 1), base: new Float64Array(3 + m),
    });
  }
  return scratch.get(key);
}

// (head: the width of the kinetics' own params after [k0, α or λ, m]: Butler–Volmer's e…(m), or
// Marcus–Hush–Chidsey's I(λ, 0))
function unpack(p, head) {
  const m = p[2], e = 3, nu = e + head(m), D = nu + m, ion = D + m, n = p[ion + m], A = p[ion + m + 1], cref = ion + m + 2, zi = cref + n;
  return { k0: p[0], alpha: p[1], m, e, nu, D, ion, n, A, cref, zi };
}

// The two kinetics a drawn law takes: each gives the undrawn law (its value and slopes, through
// S.plain), and its forward and backward rates apart, r̄ = r̄_f − r̄_b, with their slopes in the
// participants' ζ and a (S.dF, S.dB; false where either isn't finite).
const BV = {
  head: (m) => m,
  undrawn(p, u, S) {
    const b = S.base.subarray(0, 2 + u.m);
    b[0] = u.k0; b[1] = u.alpha;
    for (let k = 0; k < u.m; k++) b[2 + k] = p[u.e + k];
    return butlerVolmer.value(b, S.x, S.plain);
  },
  // r̄_f = pre·e^{αa}, r̄_b = pre·e^{−(1−α)a}
  split(p, u, x, S) {
    const { m, alpha } = u, a = x[m];
    let sum = 0;
    for (let k = 0; k < m; k++) sum += p[u.e + k] * x[k];
    const pre = u.k0 * Math.exp(sum), rf = pre * Math.exp(alpha * a), rb = pre * Math.exp(-(1 - alpha) * a);
    if (!Number.isFinite(rf) || !Number.isFinite(rb)) return false;
    for (let k = 0; k < m; k++) { S.dF[k] = p[u.e + k] * rf; S.dB[k] = p[u.e + k] * rb; }
    S.dF[m] = alpha * rf; S.dB[m] = -(1 - alpha) * rb;
    S.rf = rf; S.rb = rb;
    return true;
  },
};
// r̄_f = k0·P·F(a°), r̄_b = k0·Q·F(−a°) (constitutive.js marcus): each reactant's activity in P to its
// |ν|, each product's in Q, a° = a + Σν·ζ independent of them at a held Fermi level, so the forward
// rate goes as Π reactants c^|ν| and the backward as Π products c^ν, as Butler–Volmer's: the draw
// above is exact for it too
const MHC = {
  head: () => 1,
  undrawn(p, u, S) {
    const b = S.base.subarray(0, 3 + u.m);
    b[0] = u.k0; b[1] = u.alpha; b[2] = p[u.e];
    for (let k = 0; k < u.m; k++) b[3 + k] = p[u.nu + k];
    return marcus.value(b, S.x, S.plain);
  },
  split(p, u, x, S) {
    const { m } = u, a = x[m], lam = u.alpha, I0 = p[u.e];
    let lnP = 0, lnQ = 0;
    for (let k = 0; k < m; k++) { const v = p[u.nu + k]; if (v < 0) lnP -= v * x[k]; else lnQ += v * x[k]; }
    const a0 = a - lnP + lnQ, P = (u.k0 * Math.exp(lnP)) / I0, Q = (u.k0 * Math.exp(lnQ)) / I0;
    const f = mhcIntegral(lam, a0), b = mhcIntegral(lam, -a0), rf = P * f.I, rb = Q * b.I;
    if (!Number.isFinite(rf) || !Number.isFinite(rb)) return false;
    for (let k = 0; k < m; k++) {
      const v = p[u.nu + k];
      S.dF[k] = (v < 0 ? -v * rf : 0) + v * P * f.dI;
      S.dB[k] = (v > 0 ? v * rb : 0) - v * Q * b.dI;
    }
    S.dF[m] = P * f.dI; S.dB[m] = -Q * b.dI;
    S.rf = rf; S.rb = rb;
    return true;
  },
};

// (k0: with a fourth argument, out[0] = ∂r/∂ln k0, which drawnOnSites reads: k0 scales the undrawn
// forward and backward rates alike, so ∂g/∂ln k0 = −(r̄_f·F_f − r̄_b·F_b), and undrawn it is r̄ itself)
function drawnValue(kin) {
  return function value(p, x, slope, k0 = null) {
    const u = unpack(p, kin.head), { m, n } = u, S = scratchFor(m, n), s = x[m + 1];
    // the undrawn law, its value and slopes (its own, saturation included)
    for (let k = 0; k <= m; k++) S.x[k] = x[k];
    const rbar = kin.undrawn(p, u, S);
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
    // (r̄ = 0, equilibrium, is no shortcut: r = 0 is the root, but its slopes are the drawn ones,
    // ∂r/∂a = r₀/(1 + r₀·Σν²κ) with r₀ = r̄_f = r̄_b, where impedance linearizes; the undrawn slope there
    // would be 56% high on a repelled ion. The search below finds
    // r = 0 at once: lo = hi = 0, g(0) = 0)
    if (!any || !Number.isFinite(rbar) || !kin.split(p, u, x, S)) {
      for (let k = 0; k <= m; k++) slope[k] = S.plain[k];
      if (k0) k0[0] = rbar;
      return rbar;
    }
    // forward and backward rates apart: r̄ = r̄_f − r̄_b. g is written about the undrawn rate, g(r) =
    // r − r̄ − r̄_f·(F_f − 1) + r̄_b·(F_b − 1), each F − 1 by expm1 of Σ|ν|·log1p(νκr): near a = 0
    // r̄_f·F_f − r̄_b·F_b would cancel to r̄_f's rounding (Marcus–Hush–Chidsey's two integrals agree only
    // to their own), and the drawn rate at a = 1e-18 come back half the undrawn one, or 1e-82 for
    // −7.5e-22, a current at equilibrium no correction could see. (Far drawn, the other way about: there r̄_f·(F_f − 1) + r̄ is r̄_f·F_f's rounding)
    const rf = S.rf, rb = S.rb;
    const nu = (k) => p[u.nu + k];
    const parts = (r) => {
      let LF = 0, LB = 0, sf = 0, sb = 0;
      for (let k = 0; k < m; k++) {
        if (S.kap[k] === 0) continue;
        const v = nu(k), x = v * S.kap[k] * r, q = Math.abs(v);
        if (v < 0) { LF += q * Math.log1p(x); sf += (q * v * S.kap[k]) / (1 + x); } else { LB += q * Math.log1p(x); sb += (q * v * S.kap[k]) / (1 + x); }
      }
      const Ff = Math.exp(LF), Fb = Math.exp(LB), mF = Math.expm1(LF), mB = Math.expm1(LB);
      return { Ff, Fb, mF, mB, sf, sb, g: Math.min(Ff, Fb) < FAR_DRAWN ? r - rf * Ff + rb * Fb : r - rbar - rf * mF + rb * mB, dg: 1 - rf * Ff * sf + rb * Fb * sb };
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
    let r = rbar > lo && rbar < hi ? rbar : (lo + hi) / 2, width = hi - lo;
    for (let it = 0; it < 200; it++) {
      const q = parts(r);
      if (q.g > 0) hi = r; else if (q.g < 0) lo = r; else break;
      let next = r - q.g / q.dg;
      // (a two-cycle inside the bracket: statistics.js regularOccupancy)
      const stalled = it >= 120 || (it >= 12 && it % 4 === 3 && hi - lo > 0.5 * width);
      if (it % 4 === 3) width = hi - lo;
      if (stalled || !(next > lo && next < hi)) next = (lo + hi) / 2;
      if (Math.abs(next - r) <= 4 * Number.EPSILON * Math.abs(r) || hi - lo <= 4 * Number.EPSILON * Math.abs(r)) { r = next; break; }
      r = next;
    }
    // slopes by the implicit function: ∂r/∂x = −(∂g/∂x)/(∂g/∂r), ∂g/∂x = −∂r̄/∂x − (F_f − 1)·∂r̄_f/∂x + (F_b − 1)·∂r̄_b/∂x
    const q = parts(r);
    // (near its layer's limit a participant's factor d is under r's rounding, 0 at worst: the factor the limiting side's
    // balance leaves it, r̄_f·F_f = r + r̄_b·F_b or r̄_b·F_b = r̄_f·F_f − r)
    let tight = -1, dt = NEAR_EDGE;
    for (let k = 0; k < m; k++) if (S.kap[k] !== 0 && 1 + nu(k) * S.kap[k] * r < dt) { tight = k; dt = 1 + nu(k) * S.kap[k] * r; }
    if (tight >= 0) {
      const fwd = nu(tight) < 0, F = fwd ? (r + rb * q.Fb) / rf : (rf * q.Ff - r) / rb;
      let rest = 0;
      for (let k = 0; k < m; k++) if (k !== tight && S.kap[k] !== 0 && nu(k) < 0 === fwd) rest += Math.abs(nu(k)) * Math.log1p(nu(k) * S.kap[k] * r);
      dt = Math.exp((Math.log(F) - rest) / Math.abs(nu(tight)));
      let sum = 0;
      for (let k = 0; k < m; k++) if (S.kap[k] !== 0 && nu(k) < 0 === fwd) sum += (Math.abs(nu(k)) * nu(k) * S.kap[k]) / (k === tight ? dt : 1 + nu(k) * S.kap[k] * r);
      if (fwd) { q.Ff = F; q.sf = sum; } else { q.Fb = F; q.sb = sum; }
      q.dg = 1 - rf * q.Ff * q.sf + rb * q.Fb * q.sb;
    }
    // (far drawn, (F − 1)·r̄ cancels r̄ itself: the rates' slopes by what the draw leaves of each)
    const inv = 1 / q.dg, far = Math.min(q.Ff, q.Fb) < FAR_DRAWN;
    for (let k = 0; k <= m; k++) slope[k] = (far ? q.Ff * S.dF[k] - q.Fb * S.dB[k] : S.plain[k] + q.mF * S.dF[k] - q.mB * S.dB[k]) * inv;
    if (k0) k0[0] = (far ? rf * q.Ff - rb * q.Fb : rbar + rf * q.mF - rb * q.mB) * inv;
    // through κ: ∂g/∂κ_k = −r̄_f F_f·|ν|ν r/d (reactant) or r̄_b F_b·|ν|ν r/d (product)
    for (let k = 0; k < m; k++) {
      if (S.kap[k] === 0) continue;
      const v = nu(k), d = k === tight ? dt : 1 + v * S.kap[k] * r, dgk = (v < 0 ? -rf * q.Ff : rb * q.Fb) * ((Math.abs(v) * v * r) / d);
      slope[m + 1] += -dgk * S.dkds[k] * inv;
      for (let j = 0; j < n; j++) slope[m + 2 + j] += -dgk * S.dkdz[k * n + j] * inv;
    }
    return r;
  };
}

function drawnLaw(name, kin) {
  const value = drawnValue(kin), grads = new Map();
  return Object.freeze({
    name, version: 3, arity: -1, scratch: 0,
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
}
export const butlerVolmerDrawn = drawnLaw('butler-volmer-drawn', BV);
export const marcusDrawn = drawnLaw('marcus-drawn', MHC);
const KINETICS = new Map([[butlerVolmerDrawn, BV], [marcusDrawn, MHC]]);

// A drawn reaction on an electrode's sites (a conductor face's surface, definition.js conductorFace):
// the drawn law with its k0 times θ₀^K, θ₀ = 1/(1 + Σ e^{ζ_s}) the bare fraction of a Langmuir lattice
// whose species' ζ_s = ln(θ_s/θ₀) are its last m inputs, K its last param (adsorption.js sited's
// factor). Inside the draw, not on its result: θ₀^K scales the undrawn forward and backward rates
// alike, and the drawn rate, the root of g(r) above, isn't linear in them (sited's r·θ₀^K would be
// the root at the undrawn k0, scaled). Its surface species are undrawn participants of the base
// (ion −1, κ = 0), read at ζ_s, so with K = m + R (R its surface reactants' Σ|ν|) it is the port's
// Langmuir kinetics, forward ∝ θ₀^m, backward ∝ θ₀^(m − Δ) (features.js). ∂r/∂ζ_s = −K·θ_s·∂r/∂ln k0,
// θ_s = e^{ζ_s}·θ₀, ∂r/∂ln k0 the base's own (drawnValue's k0 out). A positive factor on k0: the
// base's second law is its own. drawnOnSites(base, nb, m): inputs (the base's nb, then the m ζ_s),
// p = [the base's …, K]. Memoised by (base, nb, m).
const onSites = new Map();
export function drawnOnSites(base, nb, m) {
  if (!KINETICS.has(base)) throw new RangeError(`drawnOnSites: ${base.name} is not a drawn law`);
  const id = `${base.name}/${nb}/${m}`;
  if (onSites.has(id)) return onSites.get(id);
  const value = base.value, xs = new Float64Array(nb), bs = new Float64Array(nb), dk = new Float64Array(1);
  let pp = new Float64Array(0);
  function sitedValue(p, x, slope) {
    const np = p.length - 1, K = p[np];
    if (pp.length !== np) pp = new Float64Array(np);
    for (let k = 0; k < np; k++) pp[k] = p[k];
    // L = ln(1 + Σ e^ζ) = −ln θ₀, without overflow
    let top = 0;
    for (let s = 0; s < m; s++) top = Math.max(top, x[nb + s]);
    let S = Math.exp(-top);
    for (let s = 0; s < m; s++) S += Math.exp(x[nb + s] - top);
    const L = top + Math.log(S);
    pp[0] = p[0] * Math.exp(-K * L);
    for (let k = 0; k < nb; k++) xs[k] = x[k];
    const r = value(pp, xs, bs, dk);
    for (let k = 0; k < nb; k++) slope[k] = bs[k];
    for (let s = 0; s < m; s++) slope[nb + s] = -K * Math.exp(x[nb + s] - L) * dk[0];
    return r;
  }
  const grad = new Float64Array(nb + m), xv = new Float64Array(nb + m);
  const law = Object.freeze({
    name: `sited-${base.name}-${nb}-${m}`, version: `1.${base.version}`, arity: nb + m, scratch: 0,
    value: sitedValue,
    dual(p, X, out) {
      for (let q = 0; q < nb + m; q++) xv[q] = X[q][0];
      const v = sitedValue(p, xv, grad);
      out.fill(0);
      out[0] = v;
      for (let q = 0; q < nb + m; q++) for (let l = 1; l < out.length; l++) out[l] += grad[q] * X[q][l];
      return out;
    },
  });
  onSites.set(id, law);
  SITED.set(law, base);
  return law;
}
const SITED = new Map();
/** Whether a channel's law is a drawn one, on sites or not (drawReport reads its params). */
export const isDrawn = (law) => KINETICS.has(law) || SITED.has(law);

/** The draw at a state, per electrolyte participant k: { k, theta, drawn, shift } (above); law the channel's. */
export function drawReport(p, x, r, law = butlerVolmerDrawn) {
  // (on sites: its base's params, without K; its inputs the base's first, its rate the drawn one)
  if (SITED.has(law)) { p = p.subarray ? p.subarray(0, p.length - 1) : p.slice(0, -1); law = SITED.get(law); }
  const u = unpack(p, KINETICS.get(law).head), { m, n } = u, c = new Float64Array(n), z = new Float64Array(n), s = x[m + 1];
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
