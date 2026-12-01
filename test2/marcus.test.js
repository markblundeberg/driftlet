// Marcus–Hush–Chidsey electron transfer (#36): a face's or a port's reaction with lambda, the
// reorganization energy, in place of alpha. The integral (src2/kernels/marcus.js, 1.x's
// src/marcus.js) against an independent high-precision quadrature, its exact identities and limits
// (1.x's test/marcus.test.js, ported); the law (constitutive.js marcus) against its closed form, its
// tails summed in logarithms; and devices against the textbook: the rate at a face's plane from what
// the solution reports there (Frumkin's correction, drawn across the layer), an electrode's steady
// current against kinetics in series with diffusion (saturating where Butler–Volmer runs on to the
// limiting current), and a port's rate at each node of its window against 1.x's formula from the
// levels there, on Langmuir sites too. Each device passes the probes (second law, derivatives
// against duals, the electrical gauge, by kind). 1.x on the same devices agrees to 1e-14 (the face
// beside a diffuse layer, the port at steady) and 3e-10 (the adsorbing ports after 1e-4 s, its time
// error: Butler–Volmer's twin the same), ~/.cache/driftlet-claude/2.0/stage4/b5a-mhc/scratch/vs1x.mjs.
//
// Where 2.0 differs from 1.x: 1.x's double-layer-free electrode (a 'neutral' face beside a metal)
// isn't in 2.0, so the mixed-control test's face is capacitive with an analytic diffuse layer, and its
// closed form reads the layer's drop from the solution (Frumkin's correction, as 1.x's diffuse-layer
// test); 1.x's crowded (Bikerman) case beside a diffuse layer is refused in 2.0 (statistics in an
// analytic layer: the maintainer's decision, 1 Dec), so it isn't here; polarization() and describe()
// are the kit's pieces (C3, C5), and 1.x's hand-written port derivatives are the derivative probe's.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { evaluate, workspace } from '../src2/assemble.js';
import * as P from '../src2/probe.js';
import { marcus, butlerVolmer } from '../src2/constitutive.js';
import { mhcIntegral, mhcLog } from '../src2/kernels/marcus.js';
import { compile as compileFacade, units } from '../src2/index.js';
import { aqueous, metal as kitMetal, ohmic, bath as kitBath } from '../src2/kit.js';
import { unitWarnings } from '../src2/unit-warnings.js';
import { FARADAY as F } from '../src2/constants.js';
import { T, RT, VT, eV, feCell, FE_MU0, oCell, O_MU0, O_D, O_BATH, O_L, O_E0, adsorbing, onBare } from './marcus-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const solved = (def) => { const m = compile(def), s = solve(m, null, {}); assert.ok(s.ok, s.reason); return { m, s, r: solution(m, s.state) }; };
const clean = (m, what) => {
  assert.deepEqual(P.secondLaw(m, { samples: 16 }), [], `${what}: second law`);
  assert.deepEqual(P.derivatives(m, { samples: 6 }), [], `${what}: derivatives`);
  assert.deepEqual(P.electricalGauge(m, { samples: 4 }), [], `${what}: electrical gauge`);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], `${what}: ${kind}`);
};
// F(x) = I(λ, x)/I(λ, 0)
const Fof = (lam) => { const I0 = mhcIntegral(lam, 0).I; return (x) => mhcIntegral(lam, x).I / I0; };

// [λ/RT, a, I(λ, a), ∂I/∂a] from mpmath at 30 digits (1.x's table: mp.quad over (−∞, ∞) with
// breakpoints at the Gaussian's centre, ±5√λ and ±20√λ about it, 0, ±5 and ±40; quoted to 17 digits;
// where a < −30, as e^{a} I(λ, −a)). Two entries at a = 200 have ∂I/∂a below mpmath's noise, ~1e−38.
const REFERENCE = [
  [0.3, -200, 2.6870093566078806e-87, 2.6870093566078806e-87], // (far enough back that only the reflection gets it)
  [0.3, -100, 7.2229959117179891e-44, 7.2229959117179891e-44],
  [0.3, -30, 1.8169003236223378e-13, 1.816900323622028e-13],
  [0.3, -5, 0.012925409681114518, 0.01277157511566042],
  [0.3, -0.5, 0.64065848317406594, 0.38272870761817921],
  [0.3, 0, 0.84300853940048788, 0.42150426970024394],
  [0.3, 0.5, 1.0562672684635627, 0.42525430730590042],
  [0.3, 5, 1.9183008834692328, 0.022831073838214698],
  [0.3, 20, 1.9416259052635994, 7.2920998118664276e-9],
  [0.3, 60, 1.9416259125556993, 3.0979423689766243e-26],
  [0.3, 200, 1.9416259125556993, 1.248959218037643e-38],
  [4, -30, 6.6343819447264319e-13, 6.6343819428757953e-13],
  [4, -5, 0.029531361099831875, 0.024056619515506422],
  [4, -0.5, 0.6323398445254518, 0.33786717171670416],
  [4, 0, 0.8189382741758503, 0.40946913708792515],
  [4, 0.5, 1.0425521519803244, 0.48550335929970149],
  [4, 5, 4.3828425934249896, 0.81252369379998572],
  [4, 20, 7.0897722412174859, 4.2859225042250704e-5],
  [4, 60, 7.0898154036220641, 1.8506396755882244e-22],
  [4, 200, 7.0898154036220641, -3.4897525286559567e-38],
  [20, -100, 5.8975514659726814e-43, 5.8975514659726814e-43],
  [20, -30, 1.3882051240132755e-12, 1.3599086449314131e-12],
  [20, -5, 0.0012123721163845125, 0.00073095229733032094],
  [20, -0.5, 0.014847323396541013, 0.0075770970188823888],
  [20, 0, 0.019113659027958031, 0.0095568295139790153],
  [20, 0.5, 0.024479097896840842, 0.011986576871650917],
  [20, 5, 0.17993197580050218, 0.071449036200423379],
  [20, 20, 7.926654595212022, 0.9620331907272771],
  [20, 60, 15.853309174085991, 1.4355154636766848e-8],
  [20, 200, 15.853309190424044, 2.204048191412357e-38],
  [40, -30, 2.8651052426826969e-13, 2.362053572042752e-13],
  [40, -5, 9.6243954454005861e-6, 5.3527015340713729e-6],
  [40, -0.5, 0.00010493627571341358, 5.3057937900829006e-5],
  [40, 0, 0.00013493030856446541, 6.7465154282232705e-5],
  [40, 0.5, 0.00017301066983675824, 8.5532919040174948e-5],
  [40, 5, 0.0014283869325043508, 0.00063397558809961027],
  [40, 20, 0.31880938104461426, 0.088776397409528904],
  [40, 60, 22.101155484547101, 0.088776397409528904],
  [40, 200, 22.419964865591715, -1.7714355396190859e-37],
  [150, -30, 1.1448598552437833e-23, 6.8327530578176712e-24], // (as e^{−30} I(150, 30), and by a second substitution)
  [150, -5, 1.2615713544795335e-17, 6.5116115738021901e-18],
  [150, -0.5, 1.2457613303692481e-16, 6.2489272715628498e-17],
  [150, 0, 1.6002352264931065e-16, 8.0011761324655326e-17],
  [150, 0.5, 2.0539132035954689e-16, 1.0236392724270902e-16],
  [150, 5, 1.8723379015162407e-15, 9.0592905699935702e-16],
  [150, 20, 1.8475981641538238e-12, 8.0448199441141574e-13],
  [150, 60, 5.159972355883463e-6, 1.5838875705608551e-6],
  [150, 200, 43.32724101584692, 0.016134461812171273],
];

test('the Marcus–Hush–Chidsey integral and its slope against mpmath at 30 digits, and its logarithm', () => {
  for (const [lam, a, I, dI] of REFERENCE) {
    const r = mhcIntegral(lam, a);
    assert.ok(Math.abs(r.I / I - 1) < 1e-13, `λ ${lam}, a ${a}: ${r.I} vs ${I}`);
    // (relative to itself, unless it's below the integral's round-off)
    assert.ok(Math.abs(r.dI - dI) < 1e-13 * Math.max(Math.abs(dI), 1e-2 * I), `λ ${lam}, a ${a}: ∂I/∂a ${r.dI} vs ${dI}`);
    const l = mhcLog(lam, a);
    assert.ok(Math.abs(l.L - Math.log(I)) < 1e-13 * Math.max(1, Math.abs(Math.log(I))), `λ ${lam}, a ${a}: ln I ${l.L} vs ${Math.log(I)}`);
    assert.ok(Math.abs(l.dL - dI / I) < 1e-12 * Math.max(Math.abs(dI / I), 1e-2), `λ ${lam}, a ${a}: ∂ ln I/∂a ${l.dL} vs ${dI / I}`);
  }
  // past where I underflows, its logarithm: a + ln I(λ, −a)
  near(mhcLog(4, -900).L, -900 + Math.log(7.0898154036220641), 1e-15, 'ln I(4, −900)');
});

test('its exact identities: the mirror about a = λ, slope ½ at a = 0, saturation at √(4πλ)', () => {
  for (const lam of [0.5, 3, 19.5, 40, 300]) {
    const full = Math.sqrt(4 * Math.PI * lam), I0 = mhcIntegral(lam, 0);
    // I(λ, λ + δ) + I(λ, λ − δ) = √(4πλ): the occupied and empty levels share the Gaussian
    for (const d of [0, 1, 0.5 * lam, lam, 1.5 * lam + 3]) {
      const sum = mhcIntegral(lam, lam + d).I + mhcIntegral(lam, lam - d).I;
      assert.ok(Math.abs(sum / full - 1) < 1e-13, `λ ${lam}, δ ${d}: ${sum} vs ${full}`);
    }
    // d ln I/da = ½ at a = 0 (from I(λ, −a) = e^{−a} I(λ, a)), the symmetric Butler–Volmer α
    assert.ok(Math.abs(I0.dI / I0.I - 0.5) < 1e-13, `λ ${lam}: slope ${I0.dI / I0.I}`);
    assert.ok(Math.abs(mhcIntegral(lam, 4 * lam + 200).I / full - 1) < 1e-13, `λ ${lam}: saturation`);
  }
});

test('its transfer coefficient d ln I/da: ½ at a = 0, falling as 1/(2λ) for λ ≫ 1, and slower at moderate λ', () => {
  const al = (lam, a) => mhcIntegral(lam, a).dI / mhcIntegral(lam, a).I;
  const fall = (lam) => ((al(lam, -0.01) - al(lam, 0.01)) / 0.02) * 2 * lam; // in units of Marcus's 1/(2λ)
  assert.ok(Math.abs(fall(400) - 1) < 0.02 && Math.abs(fall(1000) - 1) < 0.01, `${fall(400)}, ${fall(1000)}`);
  assert.ok(Math.abs(fall(0.22 * 38.92) - 0.70) < 0.01, `λ = 0.22 eV: ${fall(0.22 * 38.92)}`); // 30% slower
});

test("its limits: Marcus's parabola for λ ≫ |a|, a single level for λ → 0, and Zeng et al.'s closed form", () => {
  // λ ≫ |a|: I(λ, a)/I(λ, 0) → exp(a/2 − a²/(4λ)), the Fermi sea's spread a correction ~1/λ²
  for (const lam of [400, 1000]) {
    const I0 = mhcIntegral(lam, 0).I;
    for (const a of [-4, -1, 1, 4]) {
      const dev = Math.log(mhcIntegral(lam, a).I / I0) - (a / 2 - (a * a) / (4 * lam));
      assert.ok(Math.abs(dev) < 50 / (lam * lam), `λ ${lam}, a ${a}: off the parabola by ${dev}`);
    }
  }
  // λ → 0: the Gaussian is narrower than the Fermi edge, I → √(4πλ)/(1 + e^{λ − a})
  for (const a of [-3, 0, 2]) {
    const lam = 1e-4, want = Math.sqrt(4 * Math.PI * lam) / (1 + Math.exp(lam - a));
    assert.ok(Math.abs(mhcIntegral(lam, a).I / want - 1) < 1e-4, `a ${a}`);
  }
  // Zeng, Smith, Bai and Bazant, J. Electroanal. Chem. 735, 77 (2014): √(πλ)/(1 + e^{−a})
  // erfc((λ − √(1 + √λ + a²))/(2√λ)), an approximation within 12% here for λ up to 19.5 RT (0.5 eV);
  // past that it runs high at a = 0 (18% for λ = 30 RT, 26% at 1 eV, each also by mpmath's own quad).
  const erfc = (x) => {
    // (Numerical Recipes' erfcc, fractional error < 1.2e−7)
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? r : 2 - r;
  };
  const zeng = (lam, a) => (Math.sqrt(Math.PI * lam) / (1 + Math.exp(-a))) * erfc((lam - Math.sqrt(1 + Math.sqrt(lam) + a * a)) / (2 * Math.sqrt(lam)));
  for (const lam of [0.5, 1, 2, 4, 8, 10, 19.46]) {
    for (let a = -40; a <= 80; a += 0.5) assert.ok(Math.abs(zeng(lam, a) / mhcIntegral(lam, a).I - 1) < 0.12, `λ ${lam}, a ${a}`);
  }
  assert.ok(Math.abs(zeng(38.92, 0) / mhcIntegral(38.92, 0).I - 1.26) < 0.005, 'at 1 eV'); // (λ = 1 eV, 38.9 RT)
});

// The law: r = k0·P·F(a°)·(1 − e^{−a}), inputs (ζ…, a), p = [k0, λ/RT, I(λ, 0), ν…]
test('the law: its rate and slopes against the closed form, detailed balance, its tails summed in logarithms, never NaN', () => {
  const lam = 19.46, I0 = mhcIntegral(lam, 0).I, k0 = 3e-4, nu = [-1, 1], p = [k0, lam, I0, ...nu], slope = new Float64Array(3);
  // forward from P = e^{ζ_O} at F(a°), backward from Q = e^{ζ_R} at F(−a°), a° = a − ζ_O + ζ_R
  const closed = (zO, zR, a) => {
    const a0 = a - zO + zR;
    return k0 * (Math.exp(zO) * (mhcIntegral(lam, a0).I / I0) - Math.exp(zR) * (mhcIntegral(lam, -a0).I / I0));
  };
  for (const [zO, zR, a] of [[-2, -3, 0.7], [-2, -3, -0.7], [0.3, -9, 25], [-9, 0.3, -25], [-4, -0.5, 60], [-4, -0.5, -60]]) {
    const r = marcus.value(p, [zO, zR, a], slope);
    near(r, closed(zO, zR, a), 1e-12, `rate at ζ ${zO}, ${zR}, a ${a}`);
    assert.ok(r * a > 0, `r·a > 0 at a ${a}`);
    // its slopes against central differences of the closed form
    const h = 1e-5;
    [[1, 0, 0], [0, 1, 0], [0, 0, 1]].forEach((e, k) => {
      const fd = (closed(zO + h * e[0], zR + h * e[1], a + h * e[2]) - closed(zO - h * e[0], zR - h * e[1], a - h * e[2])) / (2 * h);
      assert.ok(Math.abs(slope[k] - fd) <= 1e-7 * (Math.abs(fd) + Math.abs(r)), `slope ${k} at ζ ${zO}, ${zR}, a ${a}: ${slope[k]} vs ${fd}`);
    });
  }
  assert.equal(marcus.value(p, [-2, -3, 0], slope), 0, 'none at a = 0');
  // near equilibrium, no cancellation: r = a·∂r/∂a at a = 0 (k0·P·F(a°)), to first order in a
  const ra0 = slope[2], tiny = marcus.value(p, [-1, -1, 1e-9], slope);
  near(ra0, k0 * Math.exp(-2) * (mhcIntegral(lam, 2 - 3).I / I0), 1e-13, '∂r/∂a at a = 0'); // (a° = a − ζ_O + ζ_R)
  near(tiny, 1e-9 * k0 * Math.exp(-1) * (mhcIntegral(lam, 1e-9).I / I0) * (1 - 0.5e-9), 1e-15, 'a = 1e-9');
  // near a° = 0 it is Butler–Volmer's α = ½: the same rate to second order in a
  const bv = butlerVolmer.value([k0, 0.5, 0.5, 0.5], [-2, -2, 1e-3], new Float64Array(3)), mhc = marcus.value(p, [-2, -2, 1e-3], slope);
  near(mhc, bv, 1e-6, 'α = ½ near a° = 0');
  // an overflowing prefactor against an underflowing integral (ζ_O = 750: e^{750}·I(−749) is ∞·0 as a
  // product): the rate in logarithms, e^{ln k0 + 750 + ln I(λ, −749) − ln I(λ, 0)}·(1 − e^{−1})
  const big = marcus.value(p, [750, 0, 1], slope), want = Math.exp(Math.log(k0) + 750 + mhcLog(lam, -749).L - Math.log(I0)) * -Math.expm1(-1);
  near(big, want, 1e-12, 'the far tail, in logarithms');
  assert.ok(slope.every(Number.isFinite), `its slopes finite: ${slope}`);
  for (const x of [[800, -800, 5], [-800, 800, -5], [700, 0, 1e-300], [0, 0, 2000], [0, 0, -2000], [-1e6, 0, 3], [1e6, 1e6, -1]]) {
    const r = marcus.value(p, x, slope);
    assert.ok(!Number.isNaN(r) && !slope.some(Number.isNaN), `${x}: ${r}, ${slope}`);
  }
});

// Beside an analytic diffuse layer, Fe³⁺ + e⁻ = Fe²⁺ reacts at the plane, drawn across the layer: its
// rate k0·((c_O/c_ref)·d_O·F(a°) − (c_R/c_ref)·d_R·F(−a°)) from what the solution reports there (each
// ion's plane concentration, the layer's drop ψ, the metal's μ̄, each ion's draw θ = 1 − d), a° =
// (μ°_O + 3Fφ_plane + μ̄_e − μ°_R − 2Fφ_plane)/RT. Resolved on the grid (ε = 78.4), the same at the edge
// node with no layer between.
test('a face beside a diffuse layer: the Frumkin-corrected rate at the plane, drawn across the layer; resolved, at the edge node', () => {
  const lam = eV(0.5) / RT, Fx = Fof(lam);
  for (const V of [0.9, -0.3, 0.2, 1.4, -1.2]) {
    const { m, r } = solved(feCell({ lambda: eV(0.5) }, V));
    const gL = m.spec.grid.regionEnd[0], gR = m.spec.grid.regionStart[1], dl = r.faceReadouts[0].diffuse.right, phiP = r.phi[gR] + dl.psi;
    const a0 = (FE_MU0['Fe3+'] + 3 * F * phiP + r.mu['e-'][gL] - FE_MU0['Fe2+'] - 2 * F * phiP) / RT;
    const theta = Object.fromEntries(r.electrodes[0].draw.map((e) => [e.species, e.theta]));
    const want = 1e-2 * ((dl.plane['Fe3+'] / 1000) * (1 - theta['Fe3+']) * Fx(a0) - (dl.plane['Fe2+'] / 1000) * (1 - theta['Fe2+']) * Fx(-a0));
    near(r.faceReactions[0].rate, want, 1e-10, `V ${V}: rate at the plane`);
    // (the current it carries, one electron per event: what the terminal passes, at steady state)
    near(-r.terminals.left.current, F * r.faceReactions[0].rate, 1e-8, `V ${V}: the terminal's current`);
  }
  for (const V of [0.9, -0.3]) {
    const { m, r } = solved(feCell({ lambda: eV(0.5) }, V, { analytic: false }));
    const gL = m.spec.grid.regionEnd[0], gR = m.spec.grid.regionStart[1], c = (n) => r.c[n][gR] / 1000;
    const a0 = (FE_MU0['Fe3+'] + 3 * F * r.phi[gR] + r.mu['e-'][gL] - FE_MU0['Fe2+'] - 2 * F * r.phi[gR]) / RT;
    near(r.faceReactions[0].rate, 1e-2 * (c('Fe3+') * Fx(a0) - c('Fe2+') * Fx(-a0)), 1e-10, `V ${V}, resolved: rate at the edge node`);
  }
});

// The textbook mixed control (1.x's test): r = k′(c_O·f − c_R·b)/(1 + k′L·f/D_O + k′L·b/D_R), f and b
// the forward and backward rate constants over k′ = k0/c_ref, linear diffusion to the bath across L
// (migration in 1 M KCl left out, ~2e-4). With the face's diffuse layer, Frumkin's correction: f =
// e^{−ψ/V_T}·F(x), b = F(−x), x = a° at the plane (ψ and φ_plane from the solution: the layer is 2.0's,
// where 1.x's face had none). The cathodic current levels off at k′c_O·F(∞)·e^{−ψ/V_T}, a fraction of
// the limiting current, where Butler–Volmer's at the same k0 runs on to the limit.
test('an electrode in mixed control: the closed form of kinetics in series with diffusion, the rate saturating below the limiting current', () => {
  const lam = eV(0.5) / RT, Fx = Fof(lam), kp = 1e-5 / 1000, limit = (-F * O_D['O+'] * O_BATH['O+']) / O_L;
  const Veq = O_E0; // (the couple at its formal level: c_O = c_R)
  const at = (V, kin) => solved(oCell(V, kin));
  {
    const { r } = at(Veq);
    assert.ok(Math.abs(r.terminals.left.current) < 1e-9, `none at the Nernst potential: ${r.terminals.left.current}`);
  }
  const rows = [];
  for (const eta of [0.02, 0.1, -0.05, -0.2, -0.4, -0.6, -0.8, -1.0, -1.4]) {
    const { m, r } = at(Veq + eta), gR = m.spec.grid.regionStart[1], psi = r.faceReadouts[0].diffuse.right.psi, phiP = r.phi[gR] + psi;
    const x = (O_MU0['O+'] + F * phiP - F * (Veq + eta) - O_MU0.R) / RT, f = Math.exp(-psi / VT) * Fx(x), b = Fx(-x);
    const want = (-F * kp * (O_BATH['O+'] * f - O_BATH.R * b)) / (1 + (kp * O_L * f) / O_D['O+'] + (kp * O_L * b) / O_D.R);
    near(r.terminals.left.current, want, 5e-4, `η ${eta}`);
    rows.push({ I: r.terminals.left.current, x, psi });
  }
  // far cathodic: the kinetics saturated (F(x) within 1% of F(∞) over the last two), the current a
  // fraction of the limiting current
  const last = rows.at(-1), sat = Fx(1e4);
  assert.ok(Fx(last.x) / sat > 0.99 && Fx(rows.at(-2).x) / sat > 0.99, `saturated: ${Fx(last.x) / sat}`);
  assert.ok(last.I / limit > 0.1 && last.I / limit < 0.4, `${last.I} vs limit ${limit}`);
  const bv = at(Veq - 1.4, { alpha: 0.5 }).r.terminals.left.current;
  assert.ok(bv / limit > 0.99, `Butler–Volmer at the same k0: ${bv} vs limit ${limit}`);
});

// A port's per-node rates per area of electrode (its channels', over the electrode in each node's box)
const portRates = (m, state) => {
  const ws = evaluate(m, state.u, state.uLo, m.driveSample(state.controls ?? {}), workspace(m)), p = m.spec.ports[0], out = [];
  for (const c of m.layout.channels) { const q = /^pbv(\d+)@[^:]+:(\d+)$/.exec(c.id); if (q) (out[+q[1]] ??= []).push({ g: +q[2], rate: (ws.rate[c.index] * c.scale) / (p.area * c.support[0][1]) }); }
  return out;
};

// An electrode port (1.x's test): at each node of its window, k0·(c_O/c_ref)·F(a°)·(1 − e^{−a}) from the
// solution's levels there and the port's μ̄_e = −F·V.
test('an electrode port: its rate at each node from the levels there', () => {
  const lam = eV(0.5) / RT, Fx = Fof(lam);
  for (const eta of [-0.3, 0.1, -0.8]) {
    const V = O_E0 + eta, { m, s, r } = solved(oCell(V, undefined, { port: true }));
    const rates = portRates(m, s.state)[0];
    assert.equal(rates.length, m.spec.ports[0].nodes.length);
    for (const { g, rate } of rates) {
      const cO = r.c['O+'][g] / 1000, cR = r.c.R[g] / 1000, a = (r.mu['O+'][g] - F * V - r.mu.R[g]) / RT, a0 = a - Math.log(cO) + Math.log(cR);
      near(rate, 1e-5 * cO * Fx(a0) * -Math.expm1(-a), 1e-9, `η ${eta}, node ${g}`);
    }
  }
});

// On Langmuir sites (1.x's adsorbing port): 1.x's rate, k0·e^{ln P}·F(a°)·(1 − e^{−a}) (or its backward
// form), ln P = Σ_reactants |ν| ln(activity) + m·ln θ₀ and ln Q = Σ_products ν ln(activity) + (m − Δ)·ln θ₀,
// each surface species at its coverage θ, each solute at c/c_ref, a° = a − ln P + ln Q; m the bare
// sites its transition state holds (those it fills, Δ, or one on bare metal). Written either way, on bare
// metal with no surface species of its own, beside another, after 1e-4 s from the start.
test('on Langmuir sites: the rate at each node against 1.x\'s, written either way, on bare metal, held and floating', () => {
  // (its rate, and its one-way rate: at rest, held floating, the net rate is round-off of that)
  const one = (lam, k0, lnP, lnQ, a) => {
    const a0 = a - lnP + lnQ, I0 = mhcIntegral(lam, 0).I, way = k0 * Math.exp(lnP) * (mhcIntegral(lam, a0).I / I0);
    return { way, rate: a >= 0 ? way * -Math.expm1(-a) : k0 * Math.exp(lnQ) * (mhcIntegral(lam, -a0).I / I0) * Math.expm1(a) };
  };
  const L = { lambda: eV(0.4) };
  const cases = {
    'oxidation, held': adsorbing(L, { theta0: 0.7 }),
    'reduction written, held': adsorbing(L, { eq: 'Cads + e- = S0 + OH-', theta0: 0.7 }),
    'reduction written, cathodic': adsorbing(L, { eq: 'Cads + e- = S0 + OH-', drive: { V: -0.2 } }),
    'on bare metal, held': adsorbing({ ...L, bare: true }, { theta0: 0.5 }),
    'no surface species of its own, on bare metal': onBare({ lambda: eV(0.7) }),
    'reduction written, floating': adsorbing(L, { eq: 'Cads + e- = S0 + OH-', drive: { I: 0 }, theta0: 0.7 }),
  };
  for (const [name, def] of Object.entries(cases)) {
    const m = compile(def), a = advance(m, null, {}, { t1: 1e-4, rtol: 1e-7 });
    assert.ok(a.ok, `${name}: ${a.reason}`);
    const r = solution(m, a.state), p = m.spec.ports[0], V = p.drive === 'V' ? def.ports[0].V : r.terminals.metal.V, rates = portRates(m, a.state);
    let n = 0;
    def.ports[0].reactions.forEach((rd, q) => {
      const rx = p.reactions[q], lam = rd.lambda / RT, Fill = rx.delta, mm = rx.bare;
      rates[q].forEach(({ g, rate }, w) => {
        const th = r.ports[0].theta.Cads[w], th0 = 1 - th;
        let lnP = mm * Math.log(th0), lnQ = (mm - Fill) * Math.log(th0), a = 0;
        for (const t of rx.nu) {
          const [lnAct, mu] = t.at === 'surface' ? [Math.log(th), RT * Math.log(th / th0)] : t.at === 'outside' ? [0, -F * V] : [Math.log(r.c[m.spec.species[t.i].name][g] / m.spec.species[t.i].cRef), r.mu[m.spec.species[t.i].name][g]];
          a -= (t.nu * mu) / RT;
          if (t.at === 'outside') continue;
          if (t.nu < 0) lnP -= t.nu * lnAct; else lnQ += t.nu * lnAct;
        }
        const want = one(lam, rd.k0, lnP, lnQ, a);
        assert.ok(Math.abs(rate - want.rate) <= 1e-9 * Math.abs(want.rate) + 1e-12 * want.way, `${name}, reaction ${q}, node ${g}: ${rate} vs ${want.rate} (one way ${want.way})`);
        n++;
      });
    });
    assert.ok(n >= 4, `${name}: ${n} rates`);
  }
});

test('each device passes the probes: the second law, derivatives against duals, the electrical gauge, by kind', () => {
  const devices = {
    'a face beside a diffuse layer': feCell({ lambda: eV(0.5) }, 0.9),
    'a face resolved': feCell({ lambda: eV(0.5) }, -0.3, { analytic: false }),
    'a face, a fixed participant': { ...feCell({}, 0.4), interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0.2, diffuse: { epsr: 78.4 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+ + Q', fixed: { Q: -5000 }, k0: 1e-2, lambda: eV(0.3) }] }] },
    'an electrode port': oCell(O_E0 - 0.3, undefined, { port: true }),
    'on sites, reduction written': adsorbing({ lambda: eV(0.4) }, { eq: 'Cads + e- = S0 + OH-', drive: { V: -0.2 } }),
    'on bare metal': onBare({ lambda: eV(0.7) }),
    'floating': adsorbing({ lambda: eV(0.4) }, { eq: 'Cads + e- = S0 + OH-', drive: { I: 0 }, theta0: 0.7 }),
  };
  for (const [name, def] of Object.entries(devices)) {
    const m = compile(def);
    assert.ok(m.layout.channels.some((c) => /marcus/.test(c.law?.name ?? '')), `${name}: a Marcus–Hush–Chidsey channel`);
    clean(m, name);
  }
});

test('Marcus–Hush–Chidsey is asked for clearly: lambda or alpha, its range, one electron, not band to band', () => {
  const face = (rx) => { const d = feCell({}, 0.4); d.interfaces[0].reactions = [{ equation: 'Fe3+ + e- = Fe2+', k0: 1e-2, ...rx }]; return d; };
  refuses(face({ lambda: eV(0.5), alpha: 0.5 }), /interfaces\[0\]\.reactions\[0\]: give lambda \(Marcus–Hush–Chidsey\) or alpha \(Butler–Volmer\), not both/);
  refuses(face({ lambda: -1 }), /reactions\[0\]\.lambda \(the reorganization energy, J\/mol/);
  refuses(face({ lambda: 1e9 }), /past what the rate can be computed for \(≤ 1000 RT\)/);
  refuses(face({ equation: '2 Fe3+ + 2 e- = 2 Fe2+', lambda: eV(0.5) }), /interfaces\[0\]\.reactions\[0\]: Marcus–Hush–Chidsey kinetics is one electron to or from the metal, its carrier with \|ν z\| = 1/);
  const port = (rx) => { const d = oCell(0, undefined, { port: true }); d.ports[0].reactions = [{ k0: 1e-5, lambda: eV(0.5), ...rx }]; return d; };
  refuses(port({ equation: 'O+ + 2 e- = R + Cl-' }), /ports\[0\]\.reactions\[0\]: Marcus–Hush–Chidsey kinetics is one electron/);
  refuses(port({ equation: 'O+ + e- = R', alpha: 0.4 }), /not both/);
  // a chemical step (no electron from the electrode) has none to transfer
  const sites = adsorbing({ lambda: eV(0.4) }, { extra: [{ equation: '2 Cads = 2 S0', k0: 1, lambda: eV(0.4) }] });
  refuses(sites, /ports\[0\]\.reactions\[1\]: Marcus–Hush–Chidsey kinetics is one electron to or from the metal/);
  // not between a metal's band and a semiconductor's (Marcus's picture is a molecule's or an ion's)
  const band = {
    T, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }, { name: 'em-', z: -1 }],
    materials: { Si: { epsr: 0, species: { 'e-': { D: 3.6e-3, mu0: 0, cRef: 0.047 }, 'h+': { D: 1.2e-3, mu0: 1.12 * F, cRef: 0.044 } } } },
    regions: [{ material: 'Si', length: 1e-6, fixedCharge: F * 1e-3 }],
    ports: [{ name: 'm', region: 0, from: 0, to: 5e-7, V: 0, terminal: 'em-', area: 1e4, reactions: [{ equation: 'h+ + em- = 0', k0: 1e-5, lambda: eV(0.5) }] }],
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 1.12 } }, phi: 'bulk' }, right: {} },
    grid: { hmin: 1e-7, hmax: 1e-7 },
  };
  refuses(band, /not between a metal's band and a semiconductor's/);
  // λ in eV where J/mol was meant: warned of
  const slip = face({ lambda: 0.5 });
  assert.ok(unitWarnings(slip).some((w) => /lambda/.test(w.path ?? w.message ?? w) && /0\.5 J\/mol/.test(w.message ?? w)), JSON.stringify(unitWarnings(slip)));
  assert.ok(!unitWarnings(face({ lambda: eV(0.5) })).some((w) => /lambda/.test(JSON.stringify(w))));
});

// Through the facade, as a user writes it: the kit's electrode with lambda, the reaction's rate read
// back by its equation.
test('through the facade: a face reaction with lambda, its rate read back', () => {
  const dev = compileFacade({
    T: 298.15, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), kitMetal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10, lambda: units.eV(0.5) }] } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0.3 }), right: kitBath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 10e-9, hmax: 2e-6 },
  });
  const r = dev.solve();
  assert.ok(r.ok, r.reason);
  const rx = r.interfaces['Pt|water'].rates[0];
  assert.equal(rx.equation, 'Fe3+ + e- = Fe2+');
  assert.ok(Number.isFinite(rx.rate) && rx.rate !== 0, `rate ${rx.rate}`);
});
