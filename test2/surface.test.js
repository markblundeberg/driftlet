// A conductor face's surface species (1.x's #37, interfaces[f].surface; definition.js conductorFace,
// features.js conductorFace, draw.js drawnOnSites): coverages on the metal's Langmuir sites, levels of
// the face's own, stored per area of the face, their reactions with the metal and the solution, drawn
// across an analytic diffuse layer or read at a resolved layer's edge node. Against closed forms (1.x's
// test/surface.test.js): a tethered couple's Nernstian coverages and its relaxation after a step
// (Butler–Volmer and Marcus–Hush–Chidsey, Chidsey's experiment), Laviron's voltammogram and adsorption
// impedance, a Langmuir electrosorption isotherm, a bare-sites reaction as clean metal at k0·θ₀; and
// against 1.x itself on the same devices (fixtures/surface-1x.json, scratch/vs1x.mjs's).
//
// Where 2.0 differs from 1.x: 1.x's electrode here was double-layer free (a 'neutral' face beside a
// metal), which 2.0 doesn't have (docs/migration.md), so each face is capacitive, C 1e-3 F/m², its
// countercharge on an analytic diffuse layer, and each closed form reads the plane's concentrations
// from the solution (Frumkin's correction: at a held V the couple's kinetics see c_plane, which a
// double layer moves). A chemical step on the sites (Tafel's 2 H(ads) = H₂) takes no alpha, as at a
// port (1.x took one and used it). 1.x's warning of a surface covered to a bare fraction under 1e-10
// isn't 2.0's: the levels keep θ₀'s digits (port-surface.test.js's HER at 5e-14).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { solution } from '../src2/readout.js';
import { regrid, carry } from '../src2/carry.js';
import { mhcIntegral } from '../src2/kernels/marcus.js';
import { marcus, butlerVolmer } from '../src2/constitutive.js';
import { branch } from '../src2/branch.js';
import { compile as compileFacade } from '../src2/index.js';
import * as P from '../src2/probe.js';
import { butlerVolmerDrawn, marcusDrawn, drawnOnSites } from '../src2/draw.js';
import { diffuseUnits } from '../src2/diffuse.js';
import { EPS0 } from '../src2/constants.js';
import { tethered, sorbing, bareCell, volmerTafel, ironPt, G, TOTAL, L, ACID, D, MU0, RT, VT, F, eV } from './surface-fixtures.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const solved = (def, controls = {}) => { const m = compile(def), s = solve(m, null, controls); assert.ok(s.ok, s.reason); return { m, s, r: solution(m, s.state) }; };
const edge = (m) => m.spec.grid.regionStart[1];
const metalEdge = (m) => m.spec.grid.regionEnd[0];
// the couple's formal level: equilibrium μ°_R + RT ln θ_R + μ̄_ClO₄ = μ°_O + RT ln θ_O + μ̄_e, with θ_O = θ_R at μ̄_e = −F E°′
const formal = (m, r) => (MU0.FcClO4 - MU0.Fc - r.mu['ClO4-'][edge(m)]) / F;
// the plane's c/c_ref of ClO₄⁻ (its Frumkin factor: c_edge·e^{ψ/V_T})
const plane = (r) => r.faceReadouts[0].diffuse.right.plane['ClO4-'] / 1000;
const ratio = (a, b) => Math.abs(a / b - 1);

test('a tethered couple: Nernstian coverages, its total kept, its bare sites; drawn on an analytic layer and on a resolved one, Butler–Volmer and Marcus–Hush–Chidsey', () => {
  for (const analytic of [true, false]) {
    for (const kin of [{ alpha: 0.5 }, { lambda: eV(0.85) }]) {
      for (const V of analytic ? [-0.2, 0, 0.15, 0.4] : [-0.1, 0.2]) {
        const { m, r } = solved(tethered(V, kin, { analytic })), fr = r.faceReadouts[0];
        assert.ok(Math.abs(r.terminals.left.current) < 1e-15, `V ${V}: I ${r.terminals.left.current}`);
        // ln(θ_O/θ_R) = (μ°_R − μ°_O + μ̄_ClO₄ − μ̄_e)/RT
        const want = (MU0.Fc - MU0.FcClO4 + r.mu['ClO4-'][edge(m)] - r.mu['e-'][metalEdge(m)]) / RT;
        assert.ok(Math.abs(Math.log(fr.theta.FcClO4 / fr.theta.Fc) - want) < 1e-9, `${analytic ? 'analytic' : 'resolved'} ${JSON.stringify(kin)} V ${V}: ${Math.log(fr.theta.FcClO4 / fr.theta.Fc)} vs ${want}`);
        assert.ok(Math.abs(fr.theta.Fc + fr.theta.FcClO4 - TOTAL) < 1e-12 && Math.abs(fr.bare - (1 - TOTAL)) < 1e-12, `V ${V}: total ${fr.theta.Fc + fr.theta.FcClO4}, bare ${fr.bare}`);
        // the faces list has each, with its μ: μ° + RT ln(θ/θ₀)
        for (const e of r.faces.filter((x) => x.kind === 'surface')) assert.ok(Math.abs(e.mu - (MU0[e.species] + RT * Math.log(e.theta / fr.bare))) < 1e-9 * RT && e.theta === fr.theta[e.species]);
      }
    }
  }
});

// After a step to E, θ_O relaxes to its new equilibrium as e^{−kt}, k = (k0/Γ)(k_f + k_b): Butler–Volmer
// (α = ½), k0·c̃^½·(θ_R e^{a/2} − θ_O e^{−a/2}), a = F(E − E°′)/RT, c̃ the plane's c/c_ref of ClO₄⁻; or
// Marcus–Hush–Chidsey, k0·(c̃·θ_R·F(a°) − θ_O·F(−a°)), F = I(λ, ·)/I(λ, 0), a° = a − ln c̃ (the standard
// affinity, its activities apart). Chidsey's experiment: ln k against E − E°′ bends over for MHC.
// (The closed form leaves out the acid's iR drop and its supply, 650 A/m² at η = 0.5 V for BV and 0.9 V
// for MHC: their errors there, 5e-5 and 2.5e-4 of the change, don't fall with rtol; 1e-4 and 1e-6 at η
// 0.1 V. The same physics in 1.x on the same device, fixtures/surface-1x.json.)
test('a potential step: the coverage relaxes as e^{−kt}, k from Butler–Volmer or Marcus–Hush–Chidsey, as in Chidsey’s experiment; made.surface its Γ dθ/dt', () => {
  const lam = eV(0.85) / RT, I0 = mhcIntegral(lam, 0).I, Fm = (x) => mhcIntegral(lam, x).I / I0;
  for (const [kin, eta, tol] of [[{ alpha: 0.5 }, 0.1, 2e-5], [{ alpha: 0.5 }, 0.5, 1e-4], [{ lambda: eV(0.85) }, 0.1, 2e-5], [{ lambda: eV(0.85) }, 0.9, 5e-4]]) {
    const { m, s, r: r0 } = solved(tethered(0, kin)), V = formal(m, r0) + eta, th0 = r0.faceReadouts[0].theta.FcClO4, x = eta / VT;
    // (the double layer charges in R_s·C, 0.24 ns; c̃ read past it)
    // (rtol 1e-5: at the default, under the try at κ = 1 it had (removed), 6.1e-5 of the change off at η 0.1 V,
    // inside its promise and past what this comparison reads: advance.js's head)
    let a = advance(m, s.state, { V: { left: V } }, { t1: 1e-9, rtol: 1e-5 });
    assert.ok(a.ok, a.reason);
    const ct = plane(solution(m, a.state));
    const [kf, kb] = kin.alpha ? [Math.sqrt(ct) * Math.exp(x / 2), Math.sqrt(ct) * Math.exp(-x / 2)] : [ct * Fm(x - Math.log(ct)), Fm(Math.log(ct) - x)];
    const k = (1e-6 / G) * (kf + kb), eq = (TOTAL * kf) / (kf + kb);
    for (const t of [0.2 / k, 1 / k, 3 / k]) {
      a = advance(m, a.state, { V: { left: V } }, { t1: t, rtol: 1e-5 });
      assert.ok(a.ok, a.reason);
      const r = solution(m, a.state), fr = r.faceReadouts[0], th = fr.theta.FcClO4, want = eq + (th0 - eq) * Math.exp(-k * t);
      assert.ok(Math.abs(th - want) < tol * Math.abs(th0 - eq), `${kin.alpha ? 'BV' : 'MHC'} η ${eta}, t ${t}: ${th} vs ${want} (${Math.abs(th - want) / Math.abs(th0 - eq)} of the change)`);
      // the current, oxidation into the solution: FΓ dθ_O/dt (through the gold, toward +x); the
      // couple's turnover in made.surface, ±Γ dθ/dt
      const dth = G * k * (eq - th);
      assert.ok(ratio(r.terminals.left.current, F * dth) < 10 * tol, `current ${r.terminals.left.current} vs ${F * dth}`);
      assert.ok(ratio(fr.made.surface.FcClO4, dth) < 10 * tol && ratio(-fr.made.surface.Fc, dth) < 10 * tol, `made ${JSON.stringify(fr.made.surface)} vs ${dth}`);
    }
  }
  // Chidsey's curvature: across 0.1 → 0.9 V, Butler–Volmer's k grows 5.7e6-fold, Marcus–Hush–Chidsey's at λ = 0.85 eV 2500-fold
  const kOf = (f, e) => f(e / VT) + f(-e / VT), bv = (q) => Math.exp(q / 2);
  assert.ok(ratio(kOf(bv, 0.9) / kOf(bv, 0.1), 5.66e6) < 0.01 && ratio(kOf(Fm, 0.9) / kOf(Fm, 0.1), 2485) < 0.01);
});

// Laviron (1979): a fast surface couple swept slowly at ν, i = F Γ_c ν (F/RT) e^ξ/(1 + e^ξ)², ξ = F(E − E°′)/RT:
// a peak F² ν Γ_c/(4RT) at E°′, 3.53 RT/F (90.6 mV) wide at half height. (The double layer's charging,
// C_dl·ν with C_dl the Stern C in series with Gouy–Chapman's at zero drop, subtracted: 0.27% of the peak.)
test('Laviron’s voltammogram: the peak current F²νΓ/4RT at E°′, 90.6 mV wide', () => {
  const { m, r } = solved(tethered(0, { alpha: 0.5 }, { k0: 1e-2 })), E0 = formal(m, r);
  // (the sweep a drive of the state's clock, from 0)
  const nu = 0.01, span = 0.3, t1 = (2 * span) / nu, start = solve(m, null, { V: { left: E0 - span } });
  assert.ok(start.ok, start.reason);
  const a = advance(m, { ...start.state, time: 0 }, (t) => ({ V: { left: E0 - span + nu * t } }), { t1, record: { every: 0.5 } });
  assert.ok(a.ok, a.reason);
  const CGC = Math.sqrt((2 * 78.4 * 8.8541878128e-12 * F * F * ACID['ClO4-']) / RT), Cdl = 1 / (1 / 1e-3 + 1 / CGC);
  const Es = a.trace.t.map((t) => E0 - span + nu * t), is = a.trace.terminals.left.current.map((i) => i - Cdl * nu);
  const top = is.reduce((b, v, k) => (v > is[b] ? k : b), 0), peak = (F * F * nu * G * TOTAL) / (4 * RT);
  assert.ok(ratio(is[top], peak) < 2e-3, `peak ${is[top]} vs ${peak}`);
  assert.ok(Math.abs(Es[top] - E0) < 0.006, `at ${Es[top] - E0} from E°′`);
  const cross = (k, dir) => {
    while (is[k] > is[top] / 2) k += dir;
    return Es[k] + ((Es[k - dir] - Es[k]) * (is[top] / 2 - is[k])) / (is[k - dir] - is[k]);
  };
  const width = cross(top, 1) - cross(top, -1);
  assert.ok(ratio(width, 3.5255 * VT) < 5e-3, `width ${width} vs ${3.5255 * VT}`);
});

// Laviron (1979): at equilibrium Z = R_s + (R_ct + 1/(iωC_ad)) ∥ 1/(iωC_dl), R_ct = RT/(F² r₀) with r₀ the
// exchange rate per area, C_ad = (F²Γ/RT) θ_O θ_R/(θ_O + θ_R), R_s the acid's (Nernst–Einstein) over
// the layer, C_dl the Stern C in series with Gouy–Chapman's at the solution's drop. (At equilibrium
// the Frumkin factor's swing moves no rate: r_f − r_b = 0 multiplies it.)
test('the adsorption impedance: R_s, then R_ct in series with C_ad, beside the double layer, Laviron’s', () => {
  const { m, s, r } = solved(tethered(0.2, { alpha: 0.5 })), { Fc: thR, FcClO4: thO } = r.faceReadouts[0].theta, psi = r.faceReadouts[0].diffuse.right.psi;
  const r0 = 1e-6 * Math.sqrt(thR * thO * plane(r)); // k0 θ_R^{1−α} θ_O^α (c_plane/c_ref)^{1−α}, α = ½
  const Rct = RT / (F * F * r0), Cad = ((F * F * G) / RT) * ((thO * thR) / (thO + thR));
  const kappa = ((F * F) / RT) * (ACID['H+'] * D['H+'] + ACID['ClO4-'] * D['ClO4-']), Rs = L / kappa;
  const CGC = Math.sqrt((2 * 78.4 * 8.8541878128e-12 * F * F * ACID['ClO4-']) / RT) * Math.cosh(psi / (2 * VT)), Cdl = 1 / (1 / 1e-3 + 1 / CGC);
  const fs = [1e-4, 1e-2, 1, 1e2];
  const z = impedance(m, s.state, { terminals: ['left'], omegas: fs.map((f) => 2 * Math.PI * f) });
  assert.ok(z.ok, z.reason);
  fs.forEach((f, q) => {
    const w = 2 * Math.PI * f;
    // the faradaic branch's admittance, plus the double layer's, inverted, plus R_s
    const zf = { re: Rct, im: -1 / (w * Cad) }, d = zf.re * zf.re + zf.im * zf.im, y = { re: zf.re / d, im: -zf.im / d + w * Cdl }, e = y.re * y.re + y.im * y.im;
    const want = { re: Rs + y.re / e, im: -y.im / e };
    const Y = { re: z.Y.re[q], im: z.Y.im[q] }, n = Y.re * Y.re + Y.im * Y.im, got = { re: Y.re / n, im: -Y.im / n };
    const err = Math.hypot(got.re - want.re, got.im - want.im) / Math.hypot(want.re, want.im);
    assert.ok(err < 1e-3, `f ${f}: ${got.re} ${got.im} vs ${want.re} ${want.im} (${err})`);
  });
});

// Cl⁻ + * = Cl(ads) + e⁻ on platinum: θ/(1 − θ) = e^x, x = (μ̄_Cl⁻ − μ̄_e − μ°_ads)/RT
test('electrosorption: a Langmuir isotherm against the metal’s level, all of it', () => {
  const seen = [];
  // (and nearly full, θ₀ 2e-12 at 1.3 V: the bare fraction from the levels keeps its digits, where 1 − θ
  // keeps 4 of them)
  for (const V of [0.45, 0.55, 0.6, 0.65, 0.75, 1.3]) {
    const { m, r } = solved(sorbing(V)), fr = r.faceReadouts[0], th = fr.theta.Clads;
    const x = (r.mu['Cl-'][edge(m)] - r.mu['e-'][metalEdge(m)] - 58e3) / RT;
    assert.ok(ratio(th, 1 / (1 + Math.exp(-x))) < 1e-10 && ratio(fr.bare, 1 / (1 + Math.exp(x))) < 1e-10, `V ${V}: θ ${th} vs ${1 / (1 + Math.exp(-x))}, θ₀ ${fr.bare} vs ${1 / (1 + Math.exp(x))}`);
    seen.push(th);
  }
  assert.ok(seen[0] < 0.01 && seen[4] > 0.99 && Math.abs(seen[2] - 0.5) < 0.05, `the isotherm, all of it: ${seen}`);
});

// Ox⁺ + e⁻ = Red on bare sites beside A(ads) in equilibrium with A (θ = θ₀ = ½): the same reaction on clean
// metal at k0·θ₀, transport and all. A = A(ads), a chemical step on the sites, takes no electron.
test('bare: true on a face reaction that fills no site: its rate goes as the bare fraction, Butler–Volmer and Marcus–Hush–Chidsey, on an analytic layer and a resolved one', () => {
  for (const kin of [{ alpha: 0.4 }, { lambda: eV(0.8) }]) {
    for (const analytic of [true, false]) {
      const a = solved(bareCell(kin, 1e-5, { surface: true, analytic })).r, bare = a.faceReadouts[0].bare;
      const b = solved(bareCell(kin, 1e-5 * bare, { surface: false, analytic })).r;
      assert.ok(Math.abs(bare - 0.5) < 1e-9, `bare ${bare}`);
      assert.ok(ratio(a.terminals.left.current, b.terminals.left.current) < 1e-10, `${JSON.stringify(kin)} ${analytic ? 'analytic' : 'resolved'}: ${a.terminals.left.current} vs ${b.terminals.left.current}`);
    }
  }
});

// On an analytic layer a face's sites scale k0 inside the draw (draw.js drawnOnSites): the drawn rate,
// the root of r = r̄_f·Π(1 − |ν|κr)^|ν| − r̄_b·Π(1 + νκr)^ν, isn't linear in r̄_f and r̄_b, so θ₀^K times
// the drawn rate at k0 (adsorption.js sited's, outside it) isn't the drawn rate at k0·θ₀^K. A cation
// made at a plane 4 V_T above its edge, drawn hard: the law at (k0, K, ζ_s) against the drawn law at
// k0·θ₀^K, value and slopes (∂r/∂ζ_s = −K·θ_s·∂r/∂ln k0, against differences).
test('a drawn reaction on sites: θ₀^K inside the draw, not on its result, value and slopes', () => {
  const { A } = diffuseUnits(78.4 * EPS0, RT, F), n = 2;
  for (const [base, head] of [[butlerVolmerDrawn, [0.5, 1, 0.5]], [marcusDrawn, [eV(0.6) / RT, 1, mhcIntegral(eV(0.6) / RT, 0).I]]]) {
    // [k0, α or λ/RT, m = 1, e or I(λ, 0), ν = +1, D, ion 0, n, A, c_ref…, z…]: the cation made, the layer K⁺/Cl⁻
    const p = (k0) => [k0, head[0], head[1], head[2], 1, 1e-9, 0, n, A, 1000, 1000, 1, -1];
    const nb = 1 + 1 + 1 + n, x = [Math.log(1e-3), 8, 4, Math.log(0.01), Math.log(0.01)], zs = [0.3, -0.5], K = 2;
    const law = drawnOnSites(base, nb, zs.length), theta0 = 1 / (1 + Math.exp(zs[0]) + Math.exp(zs[1])), k0 = 1000;
    const slope = new Float64Array(nb + zs.length), s0 = new Float64Array(nb);
    const r = law.value(Float64Array.from([...p(k0), K]), Float64Array.from([...x, ...zs]), slope);
    const want = base.value(Float64Array.from(p(k0 * theta0 ** K)), Float64Array.from(x), s0);
    assert.ok(ratio(r, want) < 1e-14, `${base.name}: ${r} vs ${want}`);
    const outside = base.value(Float64Array.from(p(k0)), Float64Array.from(x), new Float64Array(nb)) * theta0 ** K;
    assert.ok(ratio(outside, want) > 0.3, `${base.name}: drawn hard enough to tell (${outside} vs ${want})`);
    for (let k = 0; k < nb; k++) assert.ok(Math.abs(slope[k] - s0[k]) <= 1e-12 * Math.abs(s0[k]), `${base.name}: slope ${k}`);
    zs.forEach((z, q) => {
      const h = 1e-6, at = (d) => { const zz = [...zs]; zz[q] += d; return law.value(Float64Array.from([...p(k0), K]), Float64Array.from([...x, ...zz]), new Float64Array(nb + zs.length)); };
      const fd = (at(h) - at(-h)) / (2 * h);
      assert.ok(Math.abs(slope[nb + q] - fd) < 1e-7 * Math.abs(fd), `${base.name}: ∂r/∂ζ_${q} ${slope[nb + q]} vs ${fd}`);
    });
  }
});

// Near equilibrium the drawn rate is the undrawn one less its draw, to its own digits: its root was
// r̄_f·F_f − r̄_b·F_b, which cancelled to r̄_f's rounding (MHC's two integrals agree only to their own),
// so at a = 1e-18 it came back half the undrawn rate, or 1e-82 for −7.5e-22, and a tethered MHC couple
// at equilibrium passed 7e-22 A/m² through its metal that no correction could see: branch refused its
// start ("Kirchhoff fails"). Written about the undrawn rate, g = r − r̄ − r̄_f(F_f − 1) + r̄_b(F_b − 1).
test('a drawn rate near equilibrium keeps its digits: at a = ±1e-18 the undrawn rate to its draw, and branch starts from a drawn MHC couple at rest', () => {
  const { A } = diffuseUnits(78.4 * EPS0, RT, F), lam = eV(0.6) / RT, I0 = mhcIntegral(lam, 0).I;
  for (const [base, p, undrawn, q] of [
    [marcusDrawn, [1e-2, lam, 2, I0, -1, 1, 1e-9, 1e-9, 0, -1, 2, A, 1000, 1000, 1, -1], marcus, [1e-2, lam, I0, -1, 1]],
    [butlerVolmerDrawn, [1e-2, 0.5, 2, 0.5, 0.5, -1, 1, 1e-9, 1e-9, 0, -1, 2, A, 1000, 1000, 1, -1], butlerVolmer, [1e-2, 0.5, 0.5, 0.5]],
  ]) {
    for (const a of [1e-18, -1e-18, 1e-12, -1e-12]) for (const zr of [Math.log(0.5), Math.log(3e-2)]) {
      const x = [zr, Math.log(0.2), a, 2, Math.log(0.1), Math.log(0.1)], slope = new Float64Array(6);
      const r = base.value(Float64Array.from(p), Float64Array.from(x), slope), u = undrawn.value(Float64Array.from(q), Float64Array.from(x.slice(0, 3)), new Float64Array(3));
      // (the draw here takes 1e-4 of the rate, as at a = 3: the same fraction at any small a)
      assert.ok(Math.abs(r / u - 1) < 1e-3 && r / u < 1, `${base.name} at a ${a}: ${r} vs undrawn ${u}`);
      const r3 = base.value(Float64Array.from(p), Float64Array.from([...x.slice(0, 2), 1e-9, ...x.slice(3)]), new Float64Array(6));
      assert.ok(Math.abs(r / a / (r3 / 1e-9) - 1) < 1e-7, `${base.name}: linear in a near 0 (${r / a} vs ${r3 / 1e-9})`);
    }
  }
  const m = compile(tethered(-0.2, { lambda: eV(0.85) })), s = solve(m, null, {});
  assert.ok(s.ok, s.reason);
  // (at rest its current is Newton's round-off of the affinity, ~1e-20 RT: 1e-19 of its exchange current F·k0·√(θ_Rθ_O·c̃))
  const rest = solution(m, s.state), { Fc, FcClO4 } = rest.faceReadouts[0].theta, i0 = F * 1e-6 * Math.sqrt(Fc * FcClO4 * plane(rest));
  assert.ok(Math.abs(rest.terminals.left.current) < 1e-15 * i0, `at rest: ${rest.terminals.left.current} against i0 ${i0}`);
  const b = branch(m, s.state, { terminal: 'left', to: 0.4 });
  assert.ok(b.ok, b.reason);
});

test('a chemical step on the sites beside the electron transfer (Volmer–Tafel): two H made per H₂ at steady, the chemical step passing no current', () => {
  for (const V of [0.05, -0.1, -0.3]) {
    const { m, r } = solved(volmerTafel(V)), rates = r.faceReactions.map((x) => x.rate);
    assert.ok(ratio(rates[0], 2 * rates[1]) < 1e-9, `V ${V}: ${rates}`);
    assert.ok(ratio(r.terminals.left.current, -F * rates[0]) < 1e-9, `V ${V}: I ${r.terminals.left.current} vs ${-F * rates[0]}`);
    // the chemical step's own rate: no transfer coefficient, k0·θ²·θ₀^m·(1 − e^{−A}) with m = 0 (it
    // frees two sites), A = (2μ_H(ads) − μ_H₂)/RT from the face's levels and the edge's H₂
    const h = r.faces.find((e) => e.kind === 'surface'), A = (2 * h.mu - r.mu.H2[edge(m)]) / RT;
    assert.ok(ratio(rates[1], 1e-3 * h.theta * h.theta * -Math.expm1(-A)) < 1e-9, `V ${V}: Tafel ${rates[1]} vs ${1e-3 * h.theta * h.theta * -Math.expm1(-A)}`);
  }
});

// 1.x's round 17 fuzzer: Pt with H(ads) (the Volmer step) beside Fe³⁺/Fe²⁺, its surface species at μ°
// −226 kJ/mol: the cold start must balance the face with the surface's μ° in it, whichever reaction is
// listed first; the same electrode on the right of its solution, and a floating Pt between two baths.
test("a face's surface species enter its cold start: a cold solve converges whichever reaction is listed first, the electrode on either side, floating", () => {
  for (const V of [0.3, 0.5048, 0.7]) {
    const a = solved(ironPt({ V })).r, b = solved(ironPt({ V, swap: true })).r;
    assert.ok(ratio(a.terminals.left.current, b.terminals.left.current) < 1e-9 && Math.abs(a.faceReadouts[0].theta.Hads - b.faceReadouts[0].theta.Hads) < 1e-9, `V ${V}`);
    const right = solved(ironPt({ V, mirrored: true })).r;
    // (each terminal's current into the device: the same at the metal's contact on either side)
    assert.ok(ratio(right.terminals.right.current, a.terminals.left.current) < 1e-6, `V ${V} mirrored: ${right.terminals.right.current} vs ${a.terminals.left.current}`);
  }
  const f1 = solved(ironPt({ floating: true })).r, f2 = solved(ironPt({ floating: true, swap: true })).r, Pt = (r) => r.mu['e-'].find(Number.isFinite);
  assert.ok(Math.abs(Pt(f1) - Pt(f2)) < 1e-9 * RT && Math.abs(f1.faceReadouts[0].theta.Hads - f2.faceReadouts[0].theta.Hads) < 1e-9);
});

// 1.x on the same devices (scratch/vs1x.mjs, 1.x's kit cells with this C, zeroCharge and layer, its
// bath as raw links; 1.x at tol 1e-8 after a step): each coverage and current. At equilibrium they agree
// to rounding; under current to the draw's convention for a gathered participant (2.0 reads it
// undrawn, draw.js; 1.x drew it), 8e-9 on the bare cell and 2.2e-7 for Volmer–Tafel at −0.3 V, the same
// on each with no surface at all; after a step to the time error of the two runs.
test('1.x on the same devices: coverages, bare fractions and currents', () => {
  const rows = JSON.parse(readFileSync(new URL('./fixtures/surface-1x.json', import.meta.url), 'utf8'));
  for (const row of rows) {
    const { m, s } = solved(row.def);
    let state = s.state;
    // (rtol 1e-5, 1.x's at tol 1e-8: at 1e-4, under the try at κ = 1 it had (removed), Volmer–Tafel's θ 6.5e-6 off, inside its promise and past the row's bar)
    if (row.step) { const a = advance(m, state, { V: { left: row.step.V } }, { t1: row.step.t, rtol: 1e-5 }); assert.ok(a.ok, a.reason); state = a.state; }
    const r = solution(m, state), fr = r.faceReadouts[0];
    for (const [name, th] of Object.entries(row.theta)) assert.ok(ratio(fr.theta[name], th) < row.tol, `${row.label}: θ ${name} ${fr.theta[name]} vs 1.x's ${th}`);
    assert.ok(ratio(fr.bare, row.bare) < row.tol, `${row.label}: θ₀ ${fr.bare} vs 1.x's ${row.bare}`);
    if (Math.abs(row.I) > 1e-12) assert.ok(ratio(r.terminals.left.current, row.I) < row.tolI, `${row.label}: I ${r.terminals.left.current} vs 1.x's ${row.I}`);
  }
});

test('each device passes the probes: the second law, derivatives against duals, the electrical gauge, by kind', () => {
  const devices = {
    'a tethered couple, drawn (BV)': tethered(0.1),
    'a tethered couple, drawn (MHC)': tethered(0.1, { lambda: eV(0.85) }),
    'a tethered couple, resolved (MHC)': tethered(0.1, { lambda: eV(0.85) }, { analytic: false }),
    'electrosorption': sorbing(0.6),
    'bare sites and a chemical step, drawn (MHC)': bareCell({ lambda: eV(0.8) }, 1e-5, { surface: true }),
    'Volmer–Tafel': volmerTafel(-0.1),
    'floating Pt': ironPt({ floating: true }),
  };
  for (const [name, def] of Object.entries(devices)) {
    const m = compile(def);
    assert.deepEqual(P.secondLaw(m, { samples: 16 }), [], `${name}: second law`);
    assert.deepEqual(P.derivatives(m, { samples: 6 }), [], `${name}: derivatives`);
    assert.deepEqual(P.electricalGauge(m, { samples: 4 }), [], `${name}: electrical gauge`);
    for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], `${name}: ${kind}`);
  }
});

test('carried onto a finer grid: each coverage by its name, the couple\'s total kept', () => {
  const { m, s, r } = solved(tethered(0.1)), fine = regrid(m, { hmin: 5e-9, hmax: 0.25e-6 }), c = carry(fine, s.state);
  assert.ok(c.ok, c.reason);
  const after = solution(fine, c.state).faceReadouts[0];
  for (const name of ['Fc', 'FcClO4']) assert.ok(ratio(after.theta[name], r.faceReadouts[0].theta[name]) < 1e-12, `${name}: ${after.theta[name]} vs ${r.faceReadouts[0].theta[name]}`);
  // (onto a device whose surface lists its species the other way round: each by its name, not its place)
  const flipped = tethered(0.1);
  flipped.interfaces[0].surface = { FcClO4: flipped.interfaces[0].surface.FcClO4, Fc: flipped.interfaces[0].surface.Fc };
  const fm = compile(flipped), fc = carry(fm, s.state, { from: m });
  assert.ok(fc.ok, fc.reason);
  const fr = solution(fm, fc.state).faceReadouts[0];
  for (const name of ['Fc', 'FcClO4']) assert.ok(ratio(fr.theta[name], r.faceReadouts[0].theta[name]) < 1e-12, `flipped, ${name}: ${fr.theta[name]} vs ${r.faceReadouts[0].theta[name]}`);
  const again = solve(fine, c.state, {});
  assert.ok(again.ok, again.reason);
  assert.ok(Math.abs(solution(fine, again.state).faceReadouts[0].theta.Fc + solution(fine, again.state).faceReadouts[0].theta.FcClO4 - TOTAL) < 1e-12);
});

test('a face’s surface is asked for clearly', () => {
  const bad = (edit, re) => { const d = tethered(0); edit(d.interfaces[0], d); refuses(d, re); };
  bad((f) => (f.surface.Unused = { mu0: 0, capacity: G }), /interfaces\[0\]\.surface\.Unused: no reaction of the face makes or uses it/);
  bad((f) => (f.surface['H+'] = { mu0: 0, capacity: G }), /interfaces\[0\]\.surface\.H\+: 'H\+' is a species of the device; a surface species is the electrode's own/);
  bad((f) => (f.surface.Fc.capacity = 2e-6), /interfaces\[0\]\.surface: its species share the electrode's sites, so give them one capacity/);
  bad((f) => (f.surface.Fc.theta0 = 0.95), /the starting coverages \(theta0\) must sum to less than 1/);
  bad((f) => (f.reactions[0].bare = 'yes'), /reactions\[0\]\.bare must be true or false/);
  bad((f) => f.reactions.push({ equation: 'Fc + e- = FcClO4', k0: 1, alpha: 0.5 }), /reactions\[1\]\.equation: charge doesn't balance \(surface species carry none\)/);
  bad((f) => f.reactions.push({ equation: 'Fc = Y', k0: 1 }), /'Y' is neither a species nor the face's surface species/);
  bad((f) => f.reactions.push({ equation: 'H+ + ClO4- = Fc', k0: 1, alpha: 0.5 }), /reactions\[1\]\.alpha: a chemical step on the face's sites \(no electron crosses\) has no transfer coefficient/);
  bad((f) => f.reactions.push({ equation: 'Fc + ClO4- = FcClO4 + e-', k0: 1, lambda: eV(0.5), alpha: 0.5 }), /not both/);
  // (no surface: a reaction with no electron, and bare)
  const plain = tethered(0);
  delete plain.interfaces[0].surface;
  refuses({ ...plain, interfaces: [{ ...plain.interfaces[0], reactions: [{ equation: 'H+ + ClO4- = Q', k0: 1, fixed: { Q: 0 } }] }] }, /reactions\[0\]\.equation: no electron crosses \(the metal's carrier takes no part\): not an electrode reaction/);
  refuses({ ...plain, interfaces: [{ ...plain.interfaces[0], reactions: [{ equation: 'H+ + e- = Q', fixed: { Q: 0 }, k0: 1, bare: true }] }] }, /bare: a reaction needs bare sites only on an electrode with a surface \(give the face its surface species\)/);
  // (only at a metal's face)
  const salt = tethered(0);
  salt.materials.water = salt.materials.acid;
  salt.regions = [{ name: 'a', material: 'acid', length: 5e-6, c0: { ...ACID } }, { name: 'b', material: 'water', length: 5e-6, c0: { ...ACID } }];
  salt.interfaces = [{ surface: { S: { mu0: 0, capacity: G } } }];
  salt.contacts = { left: tethered(0).contacts.right, right: tethered(0).contacts.right };
  refuses(salt, /interfaces\[0\]\.surface: a surface is an electrode's: at a face with a conductor \(a metal\) on one side, or a port's/);
});

test('through the facade: a face’s surface by name, its coverages, bare fraction and turnover read back', () => {
  const raw = tethered(0.05);
  const def = {
    T: raw.T, species: raw.species, materials: raw.materials, regions: raw.regions,
    interfaces: { 'Au|acid': { capacitance: { C: 1e-3, zeroCharge: 0 }, diffuse: { epsr: 78.4 }, surface: raw.interfaces[0].surface, reactions: raw.interfaces[0].reactions } },
    contacts: raw.contacts, grid: raw.grid,
  };
  const dev = compileFacade(def), r = dev.solve();
  assert.ok(r.ok, r.reason);
  const face = r.interfaces['Au|acid'], { r: raw2 } = solved(raw);
  assert.deepEqual(face.theta, raw2.faceReadouts[0].theta);
  assert.equal(face.bare, raw2.faceReadouts[0].bare);
  assert.deepEqual(Object.keys(face.made.surface).sort(), ['Fc', 'FcClO4']);
});
