// Maxwell–Stefan's frame (src2/stefan.js, features.js mixturePlan): every species moves, its flux its
// velocity in the lab, the volume-averaged velocity v solved per segment from the closure and the
// region's ends. Each case against a reference computed here by another route (a closed form, a
// similarity solution, a shooting integration), with the range it holds over beside it. The solvent's
// frame these replace held a named species still: a closed cell relaxed at the true rate over that
// species' volume fraction, and Stefan's tube filled 1% to 15% slow (the physics review of 30 Nov,
// findings 1–3 and 8; its scripts' numbers quoted where a case is theirs). A liquid's diffusion is in
// the volume frame, the ideal stores' own thermodynamics under the closure (Flory–Huggins: each
// potential its level plus v̄_i·λ, λ the closure's pressure, ∇λ = −RT∇c_T at a uniform mechanical
// pressure); the matrix's frame it replaced (Newman's, the solvent's potential from Gibbs–Duhem) booked
// the gap between the two as flow work at v = 0 (the Neon review of 1 Dec, §5.1). Each liquid case's
// reference carries the closure's pressure: a salt's thermodynamic factor 1 − φ_e + φ_e·v̄_e/(2v̄_S).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile as compileDevice } from '../src2/api.js';
import { check, bath } from '../src2/kit.js';
import { compile, SliceError } from '../src2/compile.js';
import { solve, newton, floors, telescopesAt } from '../src2/steady.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const cOf = (sol, name, cRef = 1) => sol.mu[name].map((mu) => cRef * Math.exp(mu / RT));

// --- an ideal gas A + B at a fixed total c_T (uniform T and p), Đ, in a tube of length L; ends: each held
// species' [left, right] concentration (null: blocked there). An end holding both is open (a reservoir)
const cT = 40, D = 1e-5, L = 1e-2;
const gas = ({ ends, c0 = { A: 20 }, cells = 20, reactions, ports, closure = { total: cT } }) => ({
  T, species: ['A', 'B'].map((name) => ({ name, z: 0, cRef: 1 })),
  materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure, D: { 'A|B': D } } } },
  regions: [{ name: 'tube', material: 'gas', length: L, c0 }],
  contacts: Object.fromEntries(['left', 'right'].map((side, k) => [side, { species: Object.fromEntries(Object.entries(ends).filter(([, c]) => c[k] !== null).map(([nm, c]) => [nm, { type: 'equilibrium', mu: RT * Math.log(c[k]) }])) }])),
  grid: { hmin: L / cells, hmax: L / cells }, ...(reactions && { bulkReactions: reactions }), ...(ports && { ports }),
});

// the decay rate of a cosine of 1e-4 in species `name`'s concentration (its mean `mean`), read between
// 0.2 and 0.7 of the time constant tau (the review's ms2.mjs, ms2b.mjs)
function decayRate(def, name, cRef, length, tau, mean) {
  const m = compile(def);
  const amp = (state) => { const sol = solution(m, state), c = cOf(sol, name, cRef); let a = 0; for (let g = 0; g < c.length; g++) a += (g === 0 || g === c.length - 1 ? 0.5 : 1) * (c[g] - mean) * Math.cos((Math.PI * sol.x[g]) / length); return a; };
  // (rtol 1e-8, atol 1e-10: the cosine, 1e-4 of the mean, is a small signal on a large background, and the
  // promise holds each level to (rtol + atol) RT, δc/c, and each amount to rtol of the background; at rtol 1e-6
  // the try at κ = 1 advance had (removed) kept the rate 0.66% off at x_A 0.1, inside that promise and past the
  // grid's error this test reads, where κ = √rtol had landed 31× inside it: advance.js's head)
  const a1 = advance(m, null, {}, { t1: 0.2 * tau, rtol: 1e-8, atol: 1e-10 });
  assert.ok(a1.ok, a1.reason);
  const a2 = advance(m, a1.state, {}, { t0: 0.2 * tau, t1: 0.7 * tau, rtol: 1e-8, atol: 1e-10 });
  assert.ok(a2.ok, a2.reason);
  const sol = solution(m, a2.state);
  return { rate: Math.log(amp(a1.state) / amp(a2.state)) / (0.5 * tau), mixture: sol.mixtures[0] };
}

test('a sealed binary gas relaxes at Đ at every composition, whichever species the closure gives', () => {
  // (a closed tube, c_T uniform: N_A + N_B = c_T·v = 0, so Maxwell–Stefan is Fick's law at Đ exactly,
  // at any composition. The solvent's frame gave Đ/x_solvent: 2.00 at x_A 0.5, 10.0 at 0.9 with B
  // named the solvent and 1.11 with A, the review's ms2. Here the c0 is given for one species and the
  // closure gives the other, both ways; x_A from 0.1 to 0.9, on 20 and 40 cells: 0.99795 and 0.99949
  // of Đ at x_A 0.1, second order (4.0), v at rounding and the compression 0. Those are the grid's: the
  // steps at rtol 1e-8 and under errorScale 'change' at 1e-6 agree to 0.1% of them; at rtol 1e-6, κ = √rtol
  // from the start read 0.99816 and 0.99970, its time error cancelling part of the grid's, 6.1 between them)
  for (const xA of [0.1, 0.5, 0.9]) {
    for (const lead of ['A', 'B']) {
      const x = lead === 'A' ? xA : 1 - xA, tau = (L * L) / (Math.PI * Math.PI * D);
      const err = [20, 40].map((cells) => {
        const def = gas({ ends: {}, cells, c0: { [lead]: (z) => cT * x * (1 + 1e-4 * Math.cos((Math.PI * z) / L)) } });
        def.contacts = { left: {}, right: {} };
        const { rate, mixture } = decayRate(def, lead, 1, L, tau, cT * x);
        assert.ok(Math.abs(mixture.compression) < 1e-14 && mixture.velocity.every((v) => Math.abs(v) < 1e-11 * D / L), `x_A ${xA}, c0 of ${lead}: ε ${mixture.compression}, v ${Math.max(...mixture.velocity.map(Math.abs))}`);
        return Math.abs(rate / ((Math.PI * Math.PI * D) / (L * L)) - 1);
      });
      assert.ok(err[0] < 2.5e-3 && err[1] < 6e-4 && err[0] / err[1] > 3.5, `x_A ${xA}, c0 of ${lead}: D_eff/Đ − 1 = ${err}`);
    }
  }
});

test('a sealed liquid salt relaxes at φ_S·D times its Flory–Huggins thermodynamic factor, its salt volume fraction from 0 to 0.7', () => {
  // (Li⁺X⁻ in S under a volume closure, sealed (a lithium electrode at the left, alone: no current flows),
  // a cosine of 1e-4 in the salt. Relative to the solvent the salt diffuses at D = (c_T/c_S)·2Đ₊Đ₋/(Đ₊ +
  // Đ₋)·(1 + d ln f±/d ln c) (Newman's binary electrolyte; from memory, and rederived from the two ions'
  // equations), the factor here the closure's pressure's, 1 − φ_e + φ_e·v̄_e/(2v̄_S) (φ_e = v̄_e·c: the
  // ions' forces c_i∇(η_i + v̄_iλ), ∇λ = −∇c_T, summed; by hand); the volume-averaged velocity is 0 in a
  // sealed incompressible cell, so the salt's lab flux is φ_S = c_S·v̄_S times that (Σ v̄N = 0), its
  // relaxation φ_S·D·(π/L)². The solvent's frame gave D with the factor 1: 5.3% fast at a salt volume
  // fraction of 0.05, 43% at 0.3 (the review's ms2b); the matrix's frame φ_S·D with the factor 1, 3.9%
  // fast at 0.05 (factor 0.9625), 18% at 0.3 (0.85), 27% at 0.7 (0.79). On 20 and 40 cells: second order
  // at every fraction; the grid's, its steps at rtol 1e-8, where κ = √rtol from the start at 1e-6 had
  // read 0.9995 of Newman's at 0.05)
  const Dp = 3e-10, Dm = 7e-10, Dpm = 1e-10, vS = 1e-4, Le = 1e-4;
  for (const [c0, vp, vm] of [[1000, 2e-5, 3e-5], [3000, 4e-5, 6e-5], [3000, 0, 0], [5000, 6e-5, 8e-5]]) {
    const v = vp + vm, cS = (1 - v * c0) / vS, factor = 1 - v * c0 + (v * c0 * v) / (2 * vS), Dmodel = ((2 * c0 + cS) / cS) * ((2 * Dp * Dm) / (Dp + Dm)) * factor, want = cS * vS * Dmodel, tau = (Le * Le) / (Math.PI * Math.PI * want);
    const err = [20, 40].map((cells) => {
      const cos = (x) => c0 * (1 + 1e-4 * Math.cos((Math.PI * x) / Le));
      const def = { T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
        materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': vp, 'X-': vm, S: vS } }, D: { 'Li+|S': Dp, 'X-|S': Dm, 'Li+|X-': Dpm } } } },
        regions: [{ name: 'el', material: 'el', length: Le, c0: { 'Li+': cos, 'X-': cos } }],
        contacts: { left: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: VT * Math.log(c0 / 1000) } }, phi: 'bulk' }, right: {} }, grid: { hmin: Le / cells, hmax: Le / cells } };
      return Math.abs(decayRate(def, 'Li+', 1000, Le, tau, c0).rate / ((Math.PI * Math.PI * want) / (Le * Le)) - 1);
    });
    assert.ok(err[0] < 2.5e-3 && err[1] < 7e-4 && err[0] / err[1] > 3.3, `salt volume fraction ${v * c0}: rate/(φ_S·D·π²/L²) − 1 = ${err}`);
  }
});

// erf by its Taylor series (|x| ≤ 3 here: 80 terms reach 1e-16 at x = 3, the alternating terms' largest
// e^{x²}/√(πx²)·… losing three digits there; the arguments below stay under 1.7)
function erf(x) {
  let term = x, sum = x;
  for (let n = 1; n < 80; n++) { term *= (-x * x) / n; sum += term / (2 * n + 1); }
  return (2 / Math.sqrt(Math.PI)) * sum;
}

test('Stefan\'s tube filling: the evaporation flux against Arnold\'s similarity solution, x_A0 from 0.1 to 0.99', () => {
  // (the tube at x_∞ = 0.01, its top a reservoir of both gases there (open), the liquid surface at the
  // left holding A at x_A0 from t = 0 and blocking B; read at t = 0.01 L²/Đ, the front √(4Đt) = 0.2 L
  // deep, so the top is five fronts away. The true gas moves with A: x_t = Đx_zz − v·x_z, v =
  // −Đ·x_z(0)/(1 − x_A0), whose similarity solution is Arnold's (derived, not opened: the review's
  // ms1ref.py), N_A(0, t) = c_T·φ·√(Đ/t), φ − (x_A0 − x_∞)e^{−φ²}/(√π(1 − x_A0)(1 + erf φ)) = 0. The solvent's
  // frame evaporated 0.9%, 2.0%, 4.4%, 9.3% and 14.8% slow. On 50 cells (rtol 1e-4) within 2.2e-3 of
  // Arnold (0.99786, 0.99875, 1.00007, 1.00113, 1.00117), and at x_A0 0.1 converging at second order on
  // 100: 0.99946)
  const xInf = 0.01, t1 = (0.01 * L * L) / D;
  const arnold = (x0) => {
    const f = (p) => p - ((x0 - xInf) * Math.exp(-p * p)) / (Math.sqrt(Math.PI) * (1 - x0) * (1 + erf(p)));
    let lo = 0, hi = 5;
    for (let k = 0; k < 200; k++) { const mid = (lo + hi) / 2; if (f(mid) > 0) hi = mid; else lo = mid; }
    return (lo + hi) / 2;
  };
  // (Arnold's φ, by the review's scipy route: 0.053084, 0.186800, 0.456243, 1.000761, 1.676753)
  for (const [x0, ref] of [[0.1, 0.05308356515583478], [0.3, 0.18679973289019045], [0.6, 0.45624298277427944], [0.9, 1.0007608264254237], [0.99, 1.6767525463221904]]) {
    assert.ok(Math.abs(arnold(x0) / ref - 1) < 1e-12, `Arnold's φ at ${x0}: ${arnold(x0)} vs ${ref}`);
  }
  const flux = (x0, cells) => {
    const m = compile(gas({ ends: { A: [cT * x0, cT * xInf], B: [null, cT * (1 - xInf)] }, c0: { A: cT * xInf }, cells }));
    const a = advance(m, null, {}, { t1, rtol: 1e-4 });
    assert.ok(a.ok, a.reason);
    return (solution(m, a.state).terminals.left.supply.A * Math.sqrt(t1 / D)) / cT / arnold(x0);
  };
  for (const x0 of [0.1, 0.3, 0.6, 0.9, 0.99]) {
    const r = flux(x0, 50);
    assert.ok(Math.abs(r - 1) < 2.5e-3, `x_A0 ${x0}: advance/Arnold ${r}`);
    if (x0 === 0.1) { const r2 = flux(x0, 100); assert.ok(Math.abs(r2 - 1) < 7e-4 && Math.abs(r - 1) / Math.abs(r2 - 1) > 3.5, `second order at ${x0}: ${r}, ${r2}`); }
  }
});

// --- a concentrated electrolyte: Li⁺ X⁻ in S under a volume closure, ε = 0, between lithium electrodes
const Dp = 3e-10, Dm = 7e-10, Dpm = 1e-10, vS = 1e-4, Le = 1e-4;
const li = (c) => ({ terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: VT * Math.log(c / 1000) } }, phi: 'bulk' });
const salt = ({ c0 = 1000, vp = 2e-5, vm = 3e-5, cells = 40, left = { V: 0, ...li(c0) }, right = { V: 0, ...li(c0) }, ports }) => ({
  T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
  materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': vp, 'X-': vm, S: vS } }, D: { 'Li+|S': Dp, 'X-|S': Dm, 'Li+|X-': Dpm } } } },
  regions: [{ name: 'el', material: 'el', length: Le, c0: { 'Li+': c0, 'X-': c0 } }],
  contacts: { left, right }, grid: { hmin: Le / cells, hmax: Le / cells }, ...(ports && { ports }),
});

test('impedance of a concentrated electrolyte: its Warburg time φ_S·D times the Flory–Huggins factor, Z(0) set by friction alone, Z(∞) as before', () => {
  // (Li | Li⁺X⁻ in S | Li at rest, 40 cells. Z(ω) = R∞ + (R0 − R∞)·tanh(u)/u, u = √(jωL²/4D), the finite
  // Warburg form of the salt's diffusion between two blocking-for-the-anion electrodes, with D the salt's
  // lab diffusivity φ_S·D_model·(1 − φ_e + φ_e·v̄_e/(2v̄_S)) (the volume-averaged velocity v̄₊·I/F uniform,
  // carrying nothing a uniform salt notices); the solvent's frame read D_model, 2.0% of R0 − R∞ off at a
  // salt volume fraction of 0.05 and 13% at 0.3 (the review's ms4). R∞, the ohmic part, 4.515264e-5 and
  // 2.526292e-5 Ω·m² at 1 and 3 mol/L (ms4.out, 7 digits), the frame's business not. R0, the steady
  // polarization's slope, is set by friction alone in any consistent thermodynamics (I·V = the
  // dissipation, at levels that are full potentials): (RT/F²)·L·[c_S/(Đ₊S·c·c_T) + 1/(Đ₊₋·c_T)],
  // 9.648001e-5 at 1 mol/L and 3.641502e-5 at 3, whatever the factor (by hand: the summed ions give
  // factor·(c_T/c_S)·dc/dx = −N/(2Đ₊S), and 2Δln c − v̄_e·Δc_T = (2/c)·factor·Δc, the factor cancelling).
  // With the electrodes holding Li⁺'s level short of its v̄₊λ share (46211a1) it read 9.762273e-5, 1.2%
  // high, the gap booked to the closure's pressure (the review of 46211a1). At ω = 0.3, 1, 3 and 10 ×
  // 4D/L²: within 1e-3 of R0 − R∞, the grid's)
  for (const [c0, vp, vm, Rinf] of [[1000, 2e-5, 3e-5, 4.515264e-5], [3000, 4e-5, 6e-5, 2.526292e-5]]) {
    const v = vp + vm, cS = (1 - v * c0) / vS, cT = 2 * c0 + cS, factor = 1 - v * c0 + (v * c0 * v) / (2 * vS);
    const R0 = ((RT / (F * F)) * Le) * (cS / (Dp * c0 * cT) + 1 / (Dpm * cT));
    const Dsalt = cS * vS * (cT / cS) * ((2 * Dp * Dm) / (Dp + Dm)) * factor, w0 = (4 * Dsalt) / (Le * Le);
    const { m, s } = solved(salt({ c0, vp, vm }));
    const omegas = [0, 0.3 * w0, w0, 3 * w0, 10 * w0, 1e12], z = impedance(m, s.state, { terminals: ['right'], omegas });
    assert.ok(z.ok, z.reason ?? z.points.map((p) => p.reason).join('; '));
    const r0 = z.Z.re[0], rinf = z.Z.re.at(-1);
    assert.ok(Math.abs(r0 / R0 - 1) < 1e-6 && Math.abs(rinf / Rinf - 1) < 1e-6, `${c0} mol/m³: R0 ${r0} vs ${R0}, R∞ ${rinf} vs ${Rinf}`);
    for (let k = 1; k < omegas.length - 1; k++) {
      // tanh(u)/u at u = (1 + j)a, a = √(ωL²/8D)
      const a = Math.sqrt((omegas[k] * Le * Le) / (8 * Dsalt)), den = Math.cosh(2 * a) + Math.cos(2 * a), th = [Math.sinh(2 * a) / den, Math.sin(2 * a) / den], d = 2 * a * a;
      const W = [((th[0] + th[1]) * a) / d, ((th[1] - th[0]) * a) / d], want = [rinf + (r0 - rinf) * W[0], (r0 - rinf) * W[1]];
      const e = Math.hypot(z.Z.re[k] - want[0], z.Z.im[k] - want[1]) / (r0 - rinf);
      assert.ok(e < 1e-3, `${c0} mol/m³ at ω = ${(omegas[k] / w0).toFixed(1)}·4D/L²: |Z − Warburg(φ_S·D)|/(R0 − R∞) = ${e}`);
    }
  }
});

test('two reservoirs at x_A 0.9 and 0.01: equimolar counter-diffusion, N_A = c_T·Đ·Δx_A/L, second order, the gas still', () => {
  // (each end holds both gases, open: equal pressures, so the volume-averaged velocity is 0 (no viscous
  // drag modelled), N_A = −N_B and Fick's law at Đ, x_A linear. The solvent's frame refused B's level at
  // a contact ("hold the solutes instead") and gave Stefan's c_T·Đ·ln(x_BL/x_B0)/L, 2.58 times this (the
  // review's finding 3). The coupling's discretisation is second order: 4.9e-3, 1.2e-3, 3.1e-4 on 10, 20,
  // 40 cells)
  const x0 = 0.9, xL = 0.01, N = (cT * D * (x0 - xL)) / L;
  const err = [10, 20, 40].map((cells) => {
    const { sol } = solved(gas({ ends: { A: [cT * x0, cT * xL], B: [cT * (1 - x0), cT * (1 - xL)] }, cells }));
    assert.ok(sol.mixtures[0].velocity.every((v) => Math.abs(v) < 1e-12 * D / L), `v: ${sol.mixtures[0].velocity}`);
    assert.ok(Math.abs(sol.terminals.left.supply.A + sol.terminals.left.supply.B) < 1e-12 * N, 'N_A + N_B = 0');
    return Math.abs(sol.terminals.left.supply.A / N - 1);
  });
  assert.ok(err[2] < 4e-4 && err[0] / err[1] > 3.5 && err[1] / err[2] > 3.5, `N_A/N − 1: ${err}`);
});

test('sucrose in water between two reservoirs, v = 0: the flux Flory–Huggins\'s, and the book the reservoirs\' power dissipated, no work by the closure\'s pressure (Neon §5.1)', () => {
  // (sucrose A, v̄_A 2.1e-4, in water S, 1.8e-5 m³/mol (r = v̄_A/v̄_S = 11.67), Đ 5e-10, 0.5 | 1.5 mol/L over
  // 100 µm, every species held at both ends: open, equal pressures, v = 0. The volume frame's forces are
  // c_i∇(η_i + v̄_iλ), ∇λ = −∇c_T; with v̄_A N_A + v̄_S N_S = 0 the binary friction gives
  // N_A = −Đ·c_T v̄_S·(φ_S + r·φ_A)·∇c_A, c_T v̄_S = 1 + (v̄_S − v̄_A)c_A, φ_S + rφ_A = 1 + (v̄_A²/v̄_S − v̄_A)c_A,
  // integrated across: N_A·L = −Đ·[c + (α + β)c²/2 + αβc³/3] between the ends (α = v̄_S − v̄_A, β =
  // v̄_A²/v̄_S − v̄_A), by hand. The levels are full potentials, so the two reservoirs are given at one
  // pressure, μ_i = RT·(ln(c_i/c_ref) − v̄_i·c_T) (p = 0; at RT ln(c/c_ref) they would be 26 MPa apart, which
  // compile refuses by name, below); the power in at those levels, −N_A·Δμ_A − N_S·Δμ_S, is what is
  // dissipated. On 20 and 40 cells N_A is 3.0e-4 then 7.5e-5 off, second order (the means fitted along
  // each species' drift, its pressure's v̄_iΔλ̂ in it; 5.2e-5 and 1.3e-5 when the levels didn't carry λ̂);
  // the pressure's work is rounding.
  // The matrix's frame took sucrose (the larger v̄) for the solvent: N_A −0.047136, r times Newman's
  // with water the solvent, and booked +1369 W/m² as 'flow: the volume flow in 'el'' in a dissipation
  // of 1862, its check ok (Neon's exp2_physics.mjs, rerun on a657799))
  const vA = 2.1e-4, vS = 1.8e-5, Dd = 5e-10, Le = 1e-4, cL = 500, cR = 1500, cS = (c) => (1 - vA * c) / vS;
  const al = vS - vA, be = (vA * vA) / vS - vA, I = (c) => c + ((al + be) * c * c) / 2 + (al * be * c * c * c) / 3;
  const NA = (-Dd * (I(cR) - I(cL))) / Le, NS = (-vA / vS) * NA;
  const cT = (c) => c + cS(c), mu = (k, c) => RT * (Math.log((k === 'A' ? c : cS(c)) / 1000) - (k === 'A' ? vA : vS) * cT(c));
  const bath = -(NA * (mu('A', cR) - mu('A', cL)) + NS * (mu('S', cR) - mu('S', cL)));
  const held = (c) => ({ species: { A: { type: 'equilibrium', mu: mu('A', c) }, S: { type: 'equilibrium', mu: mu('S', c) } } });
  const err = [20, 40].map((cells) => {
    const r = compileDevice({
      T, species: [{ name: 'A', z: 0, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { A: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: vA, S: vS } }, D: { 'A|S': Dd } } } },
      regions: [{ name: 'el', material: 'el', length: Le }], contacts: { left: held(cL), right: held(cR) }, grid: { hmin: Le / cells, hmax: Le / cells },
    }).solve();
    assert.ok(r.ok, r.reason);
    assert.ok(r.mixtures[0].velocity.every((v) => Math.abs(v) < 1e-15), `v: ${r.mixtures[0].velocity}`);
    const power = check(r, { refine: false, order: false }).items.find((it) => it.name === 'power'), b = power.details;
    const pressure = b.input.reduce((a, x) => a + Math.abs(x.power), 0);
    assert.ok(power.ok && pressure < 1e-9 * b.dissipation, `${power.summary}: ${JSON.stringify(b.input)}`);
    assert.ok(Math.abs(b.dissipation / bath - 1) < 5e-4, `dissipated ${b.dissipation} W/m² vs the reservoirs' power at the closed form's fluxes ${bath}`);
    return Math.abs(r.flux.A[3] / NA - 1);
  });
  assert.ok(err[1] < 1e-4 && err[0] / err[1] > 3.5, `N_A/N_A,FH − 1: ${err} (N_A,FH ${NA})`);
  // (two reservoirs at their molar levels: two pressures, RT·Δc_T apart, refused naming both)
  const unequal = (c) => ({ species: { A: { type: 'equilibrium', mu: RT * Math.log(c / 1000) }, S: { type: 'equilibrium', mu: RT * Math.log(cS(c) / 1000) } } });
  assert.throws(() => compileDevice({ T, species: [{ name: 'A', z: 0, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { A: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: vA, S: vS } }, D: { 'A|S': Dd } } } },
    regions: [{ name: 'el', material: 'el', length: Le }], contacts: { left: unequal(cL), right: unequal(cR) } }),
  (e) => /open at both ends, its two reservoirs at different pressures: .*contacts\.left's reservoir A 500\.000, S 49722\.2 and contacts\.right's A 1500\.00, S 38055\.6 mol\/m³, contacts\.right's pressure -2\.64\d+e\+7 Pa above contacts\.left's/.test(e.message), 'the refusal names both reservoirs and the pressure between them');
});

test('where one species alone takes room (water, every solute of v̄ 0) its level is its full potential: van \'t Hoff at a port, across a face and in a reaction, the closure\'s pressure at a contact holding it; the second species of v̄ 1e-12 it once needed agrees to its own size', () => {
  // (Li⁺X⁻ in water, the ions of v̄ 0: water alone takes room, its amount the closure's, c_S = 1/v̄_S, and
  // its level ln(c_S/c_ref) + v̄_S·λ̂, λ̂ = p̂ − c_T at a uniform pressure. Before 2.0's lone-solvent λ̃ the
  // level was its store's, ln(c_S/c_ref) whatever the salt, and each case below was refused by name (a
  // second species at v̄ 1e-12 the way round): each reference here is one such a level can't match)
  const vS = 1.8e-5, cS = 1 / vS, c1 = 100, c2 = 1000, L = 1e-4, w = 1e-5, k = 1e-2, lev = (c) => VT * Math.log(c / 1000);
  const D = { 'Li+|S': 1e-9, 'X-|S': 2e-9, 'Li+|X-': 3e-10 }, molar = (c) => RT * Math.log(c / 1000);
  const salt = (extra = {}) => ({ species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }, ...(extra.A ? [{ name: 'A', z: 0, cRef: 1000 }] : [])],
    el: (vion, epsr = 0) => ({ epsr, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 }, ...(extra.A && { A: { mu0: extra.A } }) }, maxwellStefan: { closure: { volumes: { 'Li+': vion, 'X-': vion, S: vS, ...(extra.A && { A: 0 }) } }, D: { ...D, ...(extra.A && { 'A|S': 1e-9, 'Li+|A': 1e-9, 'X-|A': 1e-9 }) } } }) });
  // 1. A port. A salt gradient, the left contact holding the ions at c₁ = 100 mol/m³ (water blocked), a bath
  // of all three at c₂ = 1000 on the right at its molar levels (λ̂ = 0 there), and a port over the left 10 µm
  // exchanging water (k) with an outside phase at the bath's water level. Water's level at each node is the
  // bath's + 2v̄_S(c₂ − c) (λ̂ = c_T(bath) − c_T, exact node by node: the closure's pressure is local), so it
  // flows out at k·∫w·2v̄_S(c₂ − c), −3.07557e-9 mol/(m²·s) (by hand); a store's level moved it −2e-23
  const cell = (vion, epsr = 0) => ({ T, species: salt().species, materials: { el: salt().el(vion, epsr) },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c2, 'X-': c2 } }],
    contacts: { left: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: lev(c1) }, 'X-': { type: 'equilibrium', offset: -lev(c1) } }, phi: 'bulk' },
      right: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: lev(c2) }, 'X-': { type: 'equilibrium', offset: -lev(c2) }, S: { type: 'equilibrium', mu: molar((1 - 2 * vion * c2) / vS) } }, phi: 'bulk' } },
    ports: [{ name: 'mem', region: 'el', from: 0, to: w, species: { S: { type: 'exchange', k, mu: molar((1 - 2 * vion * c2) / vS) } } }],
    grid: { hmin: L / 40, hmax: L / 40 } });
  const flux = {};
  for (const vion of [0, 1e-12, 1e-10]) {
    const { sol } = solved(cell(vion));
    flux[vion] = sol.terminals.mem.supply.S;
    if (vion !== 0) continue;
    let want = 0, shift = 0;
    for (let g = 0; g < sol.x.length - 1 && sol.x[g] < w; g++) want -= k * (Math.min(sol.x[g + 1], w) - sol.x[g]) * 2 * vS * (c2 - 0.5 * (sol.c['Li+'][g] + sol.c['Li+'][g + 1]));
    sol.x.forEach((_, g) => { shift = Math.max(shift, Math.abs((sol.mu.S[g] - sol.mu.S.at(-1)) / RT - 2 * vS * (c2 - sol.c['Li+'][g]))); });
    assert.ok(Math.abs(flux[0] / want - 1) < 1e-4 && Math.abs(flux[0] / -3.07557e-9 - 1) < 1e-4, `the port's water flux ${flux[0]} vs van 't Hoff's ${want}`);
    assert.ok(shift < 1e-12 && Math.abs((sol.mu.S[0] - sol.mu.S.at(-1)) / RT - 0.0324) < 1e-12, `water's level against the bath's + 2v̄_S(c₂ − c): ${shift} RT off`);
  }
  // (the way round it once needed, the ions at v̄ 1e-12 and 1e-10, moves the flux by its own size, linearly:
  // 2.4e-10 and 2.4e-8, about 0.12·v̄_ion·2c₂)
  const dev = [1e-12, 1e-10].map((v) => Math.abs(flux[v] / flux[0] - 1));
  assert.ok(dev[0] < 2e-12 * c2 && dev[1] < 2e-10 * c2 && Math.abs(dev[1] / dev[0] / 100 - 1) < 0.05, `the ions at v̄ 1e-12, 1e-10: the flux off by ${dev}`);
  // 2. A face (an osmosis cell). Salt c_b = 1000 in water, open at the left to a bath whose water is at pure
  // water's pressure (λ̂ = −2c_b: its level ln(c_S/c_ref) − 2v̄_S·c_b), a face at L passing water alone into an
  // ideal gel of water (D_g, L_g) held at c_S on the right. Water crosses into the salt, sweeping it from the
  // face (c_f < c_b). Both ions at rest, −(c_i/RT)∇μ̄_i = −x_i N/Đ_iS summed: c_S ln(c_f/c_b) + 2(c_f − c_b) =
  // (N·L/2)(1/Đ₊S + 1/Đ₋S); the face links the full potentials, the gel's water at c_S·e^{−2v̄_S·c_f}, and the
  // gel carries N = −D_g(c_S − c_gel)/L_g: −0.0374478 mol/(m²·s) by bisection here (Đ₊₋ enters nowhere). A store's
  // level, ln(c_S/c_ref) on both sides, moves none
  const cb = 1000, Lg = 5e-5, Dg = 1e-9, Nof = (cf) => -Dg * (cS - cS * Math.exp(-2 * vS * cf)) / Lg;
  let lo = 1, hi = 1e4;
  for (let it = 0; it < 200; it++) { const cf = Math.sqrt(lo * hi); if (cS * Math.log(cf / cb) + 2 * (cf - cb) - (Nof(cf) * L / 2) * (1 / D['Li+|S'] + 1 / D['X-|S']) > 0) hi = cf; else lo = cf; }
  const cf = Math.sqrt(lo * hi), N = Nof(cf);
  const osmosis = (Dpm) => solved({ T, species: salt().species,
    materials: { el: { ...salt().el(0), maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: vS } }, D: { ...D, 'Li+|X-': Dpm } } }, gel: { epsr: 0, species: { S: { D: Dg, mu0: 0 } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': cb, 'X-': cb } }, { name: 'gel', material: 'gel', length: Lg, c0: { S: cS } }],
    interfaces: [{ species: { 'Li+': 'blocked', 'X-': 'blocked' } }],
    contacts: { left: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: lev(cb) }, 'X-': { type: 'equilibrium', offset: -lev(cb) }, S: { type: 'equilibrium', mu: RT * (Math.log(cS / 1000) - 2 * vS * cb) } }, phi: 'bulk' },
      right: { species: { S: { type: 'equilibrium', mu: molar(cS) } } } },
    grid: { hmin: L / 20, hmax: L / 20 } }).sol;
  for (const Dpm of [3e-10, 3e-8]) {
    const sol = osmosis(Dpm), gf = sol.x.findIndex((x) => x >= L);
    assert.ok(Math.abs(sol.terminals.left.supply.S / N - 1) < 1e-8 && Math.abs(-sol.terminals.right.supply.S / N - 1) < 1e-8 && Math.abs(sol.c['Li+'][gf] / cf - 1) < 1e-8 && Math.abs(N) > 0.03,
      `Đ₊₋ ${Dpm}: water through the face ${sol.terminals.left.supply.S} (into the gel ${-sol.terminals.right.supply.S}) vs ${N}, the salt at the face ${sol.c['Li+'][gf]} vs ${cf}`);
  }
  // 3. A contact holding water (with Li⁺; X⁻ blocked), an end open to the volume though closed to the salt, and
  // a reaction. Water held there δ = 0.1 RT above its molar level (a pressure δ·RT/v̄_S, 13.8 MPa, above the
  // levels' reference), the right a lithium electrode (water and X⁻ blocked), and A = S in the bulk (A of v̄ 0).
  // At rest A is at equilibrium with water's full potential, c_A = c_ref·e^{(μ_S,held − μ°_A)/RT} at every node:
  // the closure's pressure shifting the reaction (d ln K/dp = −Δv̄/RT, Planck–van Laar); a store's level reads
  // e^{−δ} of it. Polarized (V 20 mV) water's level follows c_T, η_S − η_S(0) = v̄_S(c_T(0) − c_T), and no water
  // crosses the contact (the ions take no room)
  const delta = 0.1, muA = RT * (Math.log(cS / 1000) + Math.log(1000));
  const reacting = (V) => solved({ T, species: salt({ A: muA }).species, materials: { el: salt({ A: muA }).el(0) },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c2, 'X-': c2, A: 1 } }],
    contacts: { left: { V, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 }, S: { type: 'equilibrium', mu: molar(cS) + delta * RT } }, phi: 'bulk' },
      right: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' } },
    bulkReactions: [{ equation: 'A = S', kf: { el: 1 } }], grid: { hmin: L / 20, hmax: L / 20 } }).sol;
  const rest = reacting(0), cA = 1000 * Math.exp((molar(cS) + delta * RT - muA) / RT);
  assert.ok(rest.mixtures[0].ends.left === 'open' && rest.mixtures[0].ends.right === 'closed', `ends ${JSON.stringify(rest.mixtures[0].ends)}`);
  assert.ok(rest.c.A.every((c) => Math.abs(c / cA - 1) < 1e-12) && Math.abs(cA - Math.exp(delta)) < 1e-12, `at rest c_A ${rest.c.A[0]}…${rest.c.A.at(-1)} vs c_ref·e^{(μ_S,held − μ°_A)/RT} ${cA}`);
  const pol = reacting(0.02), cT = (g) => pol.c['Li+'][g] + pol.c['X-'][g] + pol.c.A[g];
  let off = 0;
  pol.x.forEach((_, g) => { off = Math.max(off, Math.abs((pol.mu.S[g] - pol.mu.S[0]) / RT - vS * (cT(0) - cT(g)))); });
  assert.ok(off < 1e-12 && pol.c['Li+'][0] / pol.c['Li+'].at(-1) > 1.4 && Math.abs(pol.terminals.left.supply.S) < 1e-20, `polarized: water's level off v̄_S(c_T(0) − c_T) by ${off} RT, c ${pol.c['Li+'][0]} | ${pol.c['Li+'].at(-1)}, water through the contact ${pol.terminals.left.supply.S}`);
  // 4. Two baths of one liquid. The kit's bath() reads a composition as full potentials at the levels'
  // reference pressure, μ° + RT(ln(c/c_ref) − v̄·c_T), so salt 100 | 1000 between two baths is at one pressure:
  // water's level 2v̄_S·Δc RT lower in the saltier, as van 't Hoff has it, and v = 0. Its levels written molar
  // by hand (each bath at p̂ = c_T, 2RT·Δc = 4.46 MPa apart) are refused by name: an inviscid liquid can't
  // hold two pressures (the salt's flux, which λ̂ doesn't enter, is the same either way)
  const two = (left, right) => ({ T, species: salt().species, materials: { el: salt().el(0) }, regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 500, 'X-': 500 } }], contacts: { left, right }, grid: { hmin: L / 20, hmax: L / 20 } });
  const baths = compileDevice(two(bath({ 'Li+': c1, 'X-': c1, S: cS }, { reference: 'X-', V: 0 }), bath({ 'Li+': c2, 'X-': c2, S: cS }, { reference: 'X-', V: 0 }))).solve();
  assert.ok(baths.ok && Math.abs((baths.mu.S.at(-1) - baths.mu.S[0]) / RT + 2 * vS * (c2 - c1)) < 1e-12 && baths.mixtures[0].velocity.every((v) => Math.abs(v) < 1e-25),
    baths.reason ?? `water's level across the baths ${(baths.mu.S.at(-1) - baths.mu.S[0]) / RT} RT vs −2v̄_S·Δc ${-2 * vS * (c2 - c1)}`);
  const held = (c) => ({ V: 0, terminal: 'X-', species: { 'Li+': { type: 'equilibrium', offset: 2 * lev(c) }, 'X-': { type: 'equilibrium', offset: 0 }, S: { type: 'equilibrium', mu: molar(cS) } }, phi: 'bulk' });
  assert.throws(() => compile(two(held(c1), held(c2))), (e) => e instanceof SliceError && /open at both ends, its two reservoirs at different pressures: .*contacts\.right's pressure 4\.46\d+e\+6 Pa above contacts\.left's/.test(e.message), 'molar levels at two baths: two pressures, refused');
  // 5. Under epsr > 0 the lone solvent keeps its store's level (in a resolved charged layer the pressure carries
  // the Maxwell stress, not built), so the port is refused there, by name
  assert.throws(() => compile(cell(0, 78)), (e) => e instanceof SliceError && /^ports\[0\]: it passes 'S' alone takes room in 'el', whose epsr > 0, so its level is its store's.*Planned: give 'el' epsr: 0/.test(e.message), 'epsr > 0: refused');
});

test('the lone solvent\'s flow is judged to its rows\' rounding: a port cell\'s water rows lent 7e-5 of what the port moves per node at k = 1e-2 (0.07 at k = 1e-5), and a state whose port moved under them is no solution', () => {
  // (the lone-solvent review of 2 Dec, question 3. The water's balance rows are fed by v alone, their own
  // floors rtol of the rounding in δv; row-floor.js lends them v's resolution by the rows that read it.
  // Lent from those rows' floors (rtol·scale + atolRT·rowJ) it was 1.06e-10 mol/(m²·s), 14% of the
  // 7.7e-10 the port moves per node at k = 1e-2 and 34 000× it at k = 1e-8, so a water flux wrong by up
  // to that passed every row: the port's level moved by 1e-4 RT, warm from the unmoved state, the state
  // passed at 0 iterations and only the polish's step made it right (skipped, the port's water and the
  // bath's were 3.3e-3 apart, at k = 1e-5 and 3e-2 RT 40× apart). Lent from their rounding, 2ε of their
  // terms and of their sensitivity, it is 5.6e-14 here, and the moved state fails the water's rows, so
  // Newton takes its step. Below that, ε·c_S·D/h or so, the polish alone puts it right)
  const vS = 1.8e-5, cS = 1 / vS, c1 = 100, c2 = 1000, L = 1e-4, w = 1e-5, lev = (c) => VT * Math.log(c / 1000), molar = (c) => RT * Math.log(c / 1000);
  const cell = (k, dmu = 0) => ({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: vS } }, D: { 'Li+|S': 1e-9, 'X-|S': 2e-9, 'Li+|X-': 3e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c2, 'X-': c2 } }],
    contacts: { left: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: lev(c1) }, 'X-': { type: 'equilibrium', offset: -lev(c1) } }, phi: 'bulk' },
      right: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: lev(c2) }, 'X-': { type: 'equilibrium', offset: -lev(c2) }, S: { type: 'equilibrium', mu: molar(cS) } }, phi: 'bulk' } },
    ports: [{ name: 'mem', region: 'el', from: 0, to: w, species: { S: { type: 'exchange', k, mu: molar(cS) + dmu * RT } } }],
    grid: { hmin: L / 40, hmax: L / 40 } });
  const opts = { rtol: 1e-11, atolRT: 1e-13 };
  const look = (m, state) => {
    const Lay = m.layout, ws = evaluate(m, state.u, state.uLo, state.driveSample, workspace(m)), out = floors(Lay, ws, opts, new Float64Array(Lay.n));
    const rows = Lay.closures.filter((c) => c.flow && c.free >= 0).map((c) => c.free);
    return { rows: rows.length, floor: Math.max(...rows.map((r) => out[r])), worst: Math.max(...rows.map((r) => Math.abs(ws.F[r]) / out[r])) };
  };
  for (const [k, dmu] of [[1e-2, 1e-4], [1e-5, 3e-2]]) {
    const a = solved(cell(k)), perNode = Math.abs(a.sol.terminals.mem.supply.S) / (w / (L / 40));
    const at = look(a.m, a.s.state);
    assert.ok(at.rows === 40 && at.floor < (k === 1e-2 ? 1e-3 : 0.1) * perNode && at.worst <= 1, `k ${k}: the water rows' lent floor ${at.floor} against the ${perNode} the port moves per node`);
    // (the port's outside level moved by dmu, warm from the unmoved state: the water it takes moves by
    // k·dmu·w·c_S·v̄_S-ish, 3e-13 at k = 1e-2, a change the water's rows alone can see)
    const mB = compile(cell(k, dmu)), warm = { ...a.s.state, modelKey: mB.key };
    assert.ok(look(mB, warm).worst > 1, `k ${k}, dmu ${dmu}: the moved state passes the water's rows (worst ${look(mB, warm).worst} of its floor)`);
    const b = solve(mB, warm), sol = b.ok && solution(mB, b.state);
    assert.ok(b.ok && b.diagnostics.iterations >= 1 && Math.abs(sol.terminals.mem.supply.S + sol.terminals.right.supply.S) < 1e-9 * Math.abs(sol.terminals.mem.supply.S),
      b.reason ?? `k ${k}, dmu ${dmu}: ${b.diagnostics.iterations} iterations, the port's water ${sol.terminals.mem.supply.S} against the bath's ${sol.terminals.right.supply.S}`);
  }
  // (the rows' rounding is 2ε of their sensitivity too, not of their terms alone: a species at rest has net
  // rates that are rounding themselves, and from a sealed cell's ions at rest the water's rows were lent
  // so little that a warm Newton from 20 mV back to rest stalled at 80 cells, its water rows at 8e-38)
  const li = (V) => ({ V, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  const sealedCell = { ...cell(1e-2), regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 500, 'X-': 500 } }], contacts: { left: li(0.02), right: li(0) }, ports: [], grid: { hmin: L / 80, hmax: L / 80 } };
  const sm = compile(sealedCell), polar = solve(sm, null), rest = polar.ok && newton(sm, polar.state, { V: { left: 0 } });
  assert.ok(polar.ok && rest.ok && rest.diagnostics.iterations >= 1, rest?.reason ?? polar.reason);
});

test('bath() in a liquid writes a composition that fills its volume at the ambient pressure, the pure solvent\'s: a hand-written molar level agrees in the dilute limit, a sealed solvent fills it, and a sealed region sits at it', () => {
  // (the lone-solvent review of 2 Dec, question 4. A bath's levels are full potentials, μ_i = μ°_i +
  // RT·(ln(c_i/c_ref) + v̄_i·(p̂ − c_T)), at p̂ = 1/v̄_S, the solvent's pure liquid's (docs/kit.md). At p̂ = 0
  // (9d8b175) every level sat RT·v̄_i·c_T below a molar one written by hand: a cell of ions of v̄ 1e-5 at
  // rest between a lithium electrode and a bath, uniform at molar levels, polarized to 1696 | 1000
  // mol/m³; c_T summed the listed species alone, so with the water sealed the cell held 1750 where the
  // bath said 1000; and a composition that didn't fill the volume was taken silently, water stated at
  // 40000 held 55 555.6)
  const vS = 1.8e-5, cS = 1 / vS, L = 1e-4, vion = 1e-5, fill = (c, v = vion) => (1 - 2 * v * c) / vS;
  const salt = (v, right, left, more = {}) => ({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }, ...(more.A ? [{ name: 'A', z: 0, cRef: 1000 }] : [])],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 }, ...(more.A && { A: { mu0: 0 } }) },
      maxwellStefan: { closure: { volumes: { 'Li+': v, 'X-': v, S: vS, ...(more.A && { A: more.A }) }, ...(more.solvent && { solvent: more.solvent }) }, D: { 'Li+|S': 1e-9, 'X-|S': 2e-9, 'Li+|X-': 3e-10, ...(more.A && { 'A|S': 5e-10, 'Li+|A': 2e-10, 'X-|A': 2e-10 }) } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 1000, 'X-': 1000, ...(more.A && { A: 1 }) } }],
    contacts: { left: left ?? { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' }, right }, grid: { hmin: L / 20, hmax: L / 20 } });
  const run = (d) => { const r = compileDevice(d).solve(); assert.ok(r.ok, r.reason); return r; };
  const level = (c, v, cT) => RT * (Math.log(c / 1000) + v * (cS - cT));
  // 1. The levels are the formula's: the bath() cell and the same cell with its right contact written by
  // hand at those levels agree node by node (and so the far end's 1008.485 is the old tree's for those
  // levels, to 16 digits). The ions' v̄ shifts each by v̄(c_T − 1/v̄_S) from a molar level, 8.9e-3 RT at
  // 1000 mol/m³ and 8.9e-6 at 1: a molar electrode on the left polarizes the cell by about that, not by the
  // 0.56 RT each of p̂ = 0
  const byHand = (c) => { const cT = 2 * c + fill(c), Vx = -level(c, vion, cT) / F;
    return { V: 0, terminal: 'X-', species: { 'Li+': { type: 'equilibrium', offset: level(c, vion, cT) / F - Vx }, 'X-': { type: 'equilibrium', offset: 0 }, S: { type: 'equilibrium', mu: level(fill(c), vS, cT) } }, phi: 'bulk' }; };
  for (const c of [1000, 1]) {
    const molarLi = { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 2 * VT * Math.log(c / 1000) } }, phi: 'bulk' }; // (at rest against a molar bath read by X⁻ at V 0)
    const a = run(salt(vion, bath({ 'Li+': c, 'X-': c, S: fill(c) }, { reference: 'X-', V: 0 }), molarLi)), b = run(salt(vion, byHand(c), molarLi));
    const off = Math.max(...a.c['Li+'].map((x, g) => Math.abs(x / b.c['Li+'][g] - 1)));
    const far = a.c['Li+'][0] / a.c['Li+'].at(-1) - 1;
    assert.ok(off < 1e-12 && Math.abs(a.c['Li+'].at(-1) / c - 1) < 1e-12 && far > 0 && far < (c === 1 ? 3e-5 : 1e-2), `c ${c}: bath() against its levels by hand ${off}; the cell's far end over its bath end − 1: ${far}`);
  }
  // 2. A sealed solvent: the bath's liquid is its listed salt and the water that fills the rest, so the cell
  // holds the bath's 1000 exactly (the other end a full bath, open: the region's pressure the ambient one;
  // or, the ions of v̄ 0, a sealed region, at the ambient pressure too)
  const sealedS = (c) => bath({ 'Li+': c, 'X-': c }, { reference: 'X-', V: 0, sealed: ['S'] });
  for (const [what, d] of [['a full bath at the left', salt(vion, sealedS(1000), bath({ 'Li+': 1000, 'X-': 1000, S: fill(1000) }, { reference: 'X-', V: 0 }))], ['lone, sealed', salt(0, sealedS(1000))]]) {
    const r = run(d);
    assert.ok(r.c['Li+'].every((x) => Math.abs(x / 1000 - 1) < 1e-12) && r.c['X-'].every((x) => Math.abs(x / 1000 - 1) < 1e-12), `${what}: the cell holds ${r.c['Li+'].at(-1)} | ${r.c['Li+'][0]} where the bath says 1000`);
  }
  // 3. Pure solvent reads its molar level, and a sealed region sits at the same pressure: water's level at a
  // dilute bath is RT ln(c_S/c_ref) less van 't Hoff's RT·v̄_S·2c, and in a sealed cell of the salt
  // (lithium electrodes, water and X⁻ blocked) RT ln(c_S/c_ref) − RT·v̄_S·2c at every node (it was 1 RT
  // below, at p̂ = 0)
  const dilute = run(salt(0, bath({ 'Li+': 1e-3, 'X-': 1e-3, S: cS }, { reference: 'X-', V: 0 })));
  assert.ok(Math.abs(dilute.mu.S.at(-1) / RT - (Math.log(cS / 1000) - 2e-3 * vS)) < 1e-12, `water at a dilute bath: ${dilute.mu.S.at(-1) / RT} RT vs ${Math.log(cS / 1000)}`);
  const li = { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
  const closed = run(salt(0, li, li));
  assert.ok(closed.mixtures[0].ends.left === 'closed' && closed.mixtures[0].ends.right === 'closed' && closed.mu.S.every((m) => Math.abs(m / RT - (Math.log(cS / 1000) - 2000 * vS)) < 1e-12), `water in a sealed cell: ${closed.mu.S[0] / RT} RT vs ${Math.log(cS / 1000) - 2000 * vS}`);
  // 4. A composition that doesn't fill the volume is refused, naming what fills it; two species taking room
  // sealed, or the sealed one with no room left, are refused; several neutral species taking room (sucrose
  // A in water) need the solvent named, and named, water's level is the formula's at 1/v̄_S
  const refused = (d, re) => assert.throws(() => compileDevice(d), (e) => re.test(e.message), `expected ${re}`);
  refused(salt(vion, bath({ 'Li+': 1000, 'X-': 1000, S: cS }, { reference: 'X-', V: 0 })), /contacts\.right\.bath\.c: its composition doesn't fill 'el''s volume \(maxwellStefan\.closure: Σ v̄_i c_i = 1\): it gives 1\.020000000\. .*'S' at 54444\.44444 mol\/m³ fills it, or seal 'S'/);
  refused(salt(0, bath({ 'Li+': 1000, 'X-': 1000, S: 40000 }, { reference: 'X-', V: 0 })), /it gives 0\.7200000000\. .*'S' at 55555\.55556 mol\/m³ fills it/);
  refused(salt(vion, bath({ 'Li+': 6e4, 'X-': 6e4 }, { reference: 'X-', V: 0, sealed: ['S'] })), /contacts\.right\.bath: with 'S' sealed, its liquid would be what fills .*already take 1\.20000 of it/);
  refused(salt(vion, bath({ 'Li+': 1000, 'X-': 1000, S: fill(1000) - 1 / vS * 2.1e-4, A: 1 }, { reference: 'X-', V: 0 }), undefined, { A: 2.1e-4 }), /contacts\.right\.bath: 'el' has several neutral species taking room \('S', 'A'\), so its ambient pressure isn't known.*closure: \{ volumes, solvent: 'S' \}/);
  const cA = 1, sucrose = { 'Li+': 1000, 'X-': 1000, A: cA, S: (1 - 2 * vion * 1000 - 2.1e-4 * cA) / vS };
  const named = run(salt(vion, bath(sucrose, { reference: 'X-', V: 0 }), undefined, { A: 2.1e-4, solvent: 'S' }));
  const cT = 2000 + cA + sucrose.S;
  assert.ok(Math.abs(named.mu.S.at(-1) - level(sucrose.S, vS, cT)) < 1e-12 * RT && Math.abs(named.mu.A.at(-1) - level(cA, 2.1e-4, cT)) < 1e-12 * RT, `named: water ${named.mu.S.at(-1)} vs ${level(sucrose.S, vS, cT)}`);
  assert.throws(() => compileDevice(salt(vion, bath({ 'Li+': 1000, 'X-': 1000, S: fill(1000) }, { reference: 'X-', V: 0 }), undefined, { solvent: 'Li+' })), /closure\.solvent: 'Li\+' is charged: the solvent is a neutral species taking room/);
  // (and a sealed cell of it sits at the named solvent's pure liquid's pressure: water's level RT·(ln(c_S/c_ref)
  // + v̄_S(1/v̄_S − c_T)) at every node, c_T of each node; unnamed, at the levels' reference p̂ = 0)
  const sealedA = run(salt(vion, li, li, { A: 2.1e-4, solvent: 'S' }));
  const offA = Math.max(...sealedA.mu.S.map((mu, g) => Math.abs(mu - level(sealedA.c.S[g], vS, sealedA.c['Li+'][g] + sealedA.c['X-'][g] + sealedA.c.A[g] + sealedA.c.S[g])) / RT));
  assert.ok(offA < 1e-12, `a sealed cell of sucrose in water, the solvent named: water's level off the ambient pressure's by ${offA} RT`);
});

test('the discarded balance\'s telescoping refuses a source planted in a conserved stretch: on a sealed lone solvent, whose water rows\' floors are lent, and with the ions taking room, whose aren\'t', () => {
  // (the lone-solvent review of 2 Dec: no test had seen telescopes() refuse. Each law replaces one balance
  // row of its stretches; at a solution that row is the sum of the others' residuals, so its own residual
  // is a source there that Newton never solved. Li | LiX in water | Li at 20 mV, X⁻ and water blocked:
  // laws for X⁻ and for the water. With the water rows' floors lent from the other rows' floors, the
  // water's law passed a source up to 1.7e-10 mol/(m²·s) (9d8b175); lent from their rounding, its bound
  // is 4.7e-13 (X⁻'s 3.2e-12), and a source of 5e-11, 7e-9 of the salt's flux, is refused in every law.
  // With the ions taking room no row is lent: 6.2e-13 and 3.3e-12)
  const source = 5e-11;
  const vS = 1.8e-5, L = 1e-4;
  const def = (vion) => ({ T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': vion, 'X-': vion, S: vS } }, D: { 'Li+|S': 1e-9, 'X-|S': 2e-9, 'Li+|X-': 3e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 1000, 'X-': 1000 } }],
    contacts: { left: { V: 0.02, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' }, right: { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' } },
    grid: { hmin: L / 20, hmax: L / 20 } });
  for (const [vion, flowRows] of [[0, 21], [1e-6, 0]]) {
    const { m, s, sol } = solved(def(vion));
    assert.equal(m.layout.closures.filter((c) => c.flow).length, flowRows, `v̄_ion ${vion}: the flow rows`);
    const clean = telescopesAt(m, s.state);
    assert.ok(clean.laws.length === 2 && clean.bad === null, `v̄_ion ${vion}: ${clean.laws.length} laws, unplanted ${JSON.stringify(clean.bad)}`);
    const flux = Math.abs(sol.terminals.left.current) / F;
    clean.laws.forEach((law, j) => {
      const { bad } = telescopesAt(m, s.state, (ws, laws) => { ws.F[laws[j].row] += source; });
      assert.ok(bad && Math.abs(bad.F) >= source && bad.limit < 0.1 * source && source < 1e-8 * flux, `v̄_ion ${vion}, law ${j} (${m.layout.keys[law.row]}): a source of ${source} mol/(m²·s) ${bad ? `refused against ${bad.limit}` : 'passed'}`);
    });
  }
});

test('a face between a Maxwell–Stefan liquid and an ideal molar region: no partition at equilibrium; driven, the face links full potentials, c_A partitioned by e^{−v̄_A·λ̂} there, and no work by the closure\'s pressure (Neon\'s follow-up to §5.1)', () => {
  // (sucrose A in water S, a reservoir at the left, joined at a face passing A (S blocked) to an ideal
  // region of A, same μ° and c_ref, A held at the right. The reservoir's molar levels keep its closure,
  // so its λ̂ is 0 and the liquid's pressure p̂ = c_T there. At equal held levels the composition is
  // uniform, λ̂ = 0 at the face, and c_A is equal across it: no ln(c_T/c_ref) partition (a store on mole
  // fractions would put c_T/c_ref ≈ 50 there). Driven (500 | 400 mol/m³), A carries its volume across the
  // face and water flows in from the reservoir, v = v̄_A·N_A; the face links A's full potential, so
  // across it c_A,liq/c_A,gel = e^{−v̄_A·λ̂_face}, λ̂_face = c_T(reservoir) − c_T(face) at a uniform pressure
  // (by hand), and the reservoirs' and the gel's powers at their levels are the dissipation, the
  // closure's pressure's share rounding (46211a1, its levels short of v̄_iλ̂, booked 0.2775 of 0.842 W/m²
  // to it))
  const vA = 2.1e-4, vS = 1.8e-5, cS = (c) => (1 - vA * c) / vS;
  const run = (cL, cR) => compileDevice({
    T, species: [{ name: 'A', z: 0, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { liq: { epsr: 0, species: { A: { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: vA, S: vS } }, D: { 'A|S': 5e-10 } } }, gel: { epsr: 0, species: { A: { D: 1e-9, mu0: 0 } } } },
    regions: [{ name: 'liq', material: 'liq', length: 5e-5, c0: { A: cL, S: cS(cL) } }, { name: 'gel', material: 'gel', length: 5e-5, c0: { A: cR } }],
    interfaces: [{ species: { S: 'blocked' } }],
    contacts: { left: { species: { A: { type: 'equilibrium', mu: RT * Math.log(cL / 1000) }, S: { type: 'equilibrium', mu: RT * Math.log(cS(cL) / 1000) } } }, right: { species: { A: { type: 'equilibrium', mu: RT * Math.log(cR / 1000) } } } },
    grid: { hmin: 2.5e-6, hmax: 2.5e-6 },
  }).solve();
  const rest = run(500, 500), g = rest.x.findIndex((x) => x >= 5e-5);
  assert.ok(rest.ok && rest.x[g + 1] === rest.x[g], rest.reason ?? 'the face\'s two nodes');
  const p0 = check(rest, { refine: false, order: false }).items.find((it) => it.name === 'power');
  assert.ok(Math.abs(rest.c.A[g] / 500 - 1) < 1e-12 && Math.abs(rest.c.A[g + 1] / 500 - 1) < 1e-12 && p0.ok && /equilibrium/.test(p0.summary), `at rest: c_A ${rest.c.A[g]} | ${rest.c.A[g + 1]}, ${p0.summary}`);
  const r = run(500, 400), v = r.mixtures[0].velocity, b = check(r, { refine: false, order: false }).items.find((it) => it.name === 'power');
  const cT = (k) => r.c.A[k] + r.c.S[k], partition = Math.exp(-vA * (cT(0) - cT(g))), work = b.details.input.find((x) => /^pressure: the closure's/.test(x.work));
  assert.ok(r.ok && b.ok && Math.abs(v[0] / (vA * r.flux.A[0]) - 1) < 1e-12 && Math.abs(r.c.A[g] / r.c.A[g + 1] / partition - 1) < 1e-10 && Math.abs(partition - 1) > 0.05
    && (!work || Math.abs(work.power) < 1e-6 * b.details.dissipation), `driven: v ${v[0]}, c_A ${r.c.A[g]} | ${r.c.A[g + 1]} against e^{−v̄_Aλ̂} ${partition}, ${b.summary}`);
});

test('a reaction that makes the former solvent: A = B between two reservoirs is reaction–diffusion at Đ; A = 2 B against a closed end, the gas it makes flowing out the open one', () => {
  // (A = B, k_f 5 s⁻¹, A at 30 and B at 10 of 40 mol/m³ held at both ends (open): c_T uniform and A + B
  // conserved by the reaction, so N_A + N_B = 0, v = 0, and c_A − 20 = 10·cosh(λ(x − L/2))/cosh(λL/2), λ =
  // √(2k/Đ) = 1000 /m: the flux in at each end Đ·10·λ·tanh(λL/2) = 0.09999 mol/(m²·s) (the review's
  // finding 2; the solvent's frame gave 1.77 times it, the B made vanishing into the supply). Second
  // order: 8.2e-3, 2.0e-3, 5.1e-4 on 40, 80, 160 cells)
  const k = 5, lam = Math.sqrt((2 * k) / D), want = D * 10 * lam * Math.tanh((lam * L) / 2);
  const err = [40, 80, 160].map((cells) => {
    const { sol } = solved(gas({ ends: { A: [30, 30], B: [10, 10] }, cells, reactions: [{ equation: 'A = B', kf: { gas: k } }] }));
    assert.ok(sol.mixtures[0].velocity.every((v) => Math.abs(v) < 1e-12 * D / L), 'v = 0');
    return Math.abs(sol.terminals.left.supply.A / want - 1);
  });
  assert.ok(err[2] < 6e-4 && err[0] / err[1] > 3.5 && err[1] / err[2] > 3.5, `A = B, flux/(Đ·10·λ·tanh(λL/2)) − 1: ${err}`);
  // (A = 2 B, k_f 5 s⁻¹ (r = k_f·(c_A − c_B²), c_ref 1, μ° 0), the left end open at A 36, B 4, the right a
  // wall: the moles it makes leave by the left, v(x) = −∫_x^L r/c_T (v = 0 at the wall). The reference: the
  // continuum's x_A′ = (x_A·v − N_A/c_T)/Đ, N_A′ = −r, v′ = r/c_T, shot from the wall (N_A = v = 0 there)
  // for x_A(L) with RK4 (6400 steps) until x_A(0) = 0.9. Against it N_A into the left end and v on the
  // first segment (at its midpoint), second order on 80 and 160 cells: the reaction's zone at the open
  // end is a few cells thin on 40, 7% off there)
  const steps = 6400, shoot = (s, keep) => {
    const rhs = ([xA, NA, v]) => { const r = k * (cT * xA - (cT * (1 - xA)) ** 2); return [(xA * v - NA / cT) / D, -r, r / cT]; };
    let y = [s, 0, 0];
    const h = -L / steps;
    for (let q = 0; q < steps; q++) {
      const k1 = rhs(y), k2 = rhs(y.map((v, i) => v + (h / 2) * k1[i])), k3 = rhs(y.map((v, i) => v + (h / 2) * k2[i])), k4 = rhs(y.map((v, i) => v + h * k3[i]));
      y = y.map((v, i) => v + (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
      keep?.set(steps - q - 1, y[2]); // (v at z = (steps − q − 1)·L/steps)
    }
    return y;
  };
  let lo = 0.01, hi = 0.99;
  for (let q = 0; q < 100; q++) { const mid = (lo + hi) / 2; if (shoot(mid)[0] > 0.9) hi = mid; else lo = mid; }
  const vAt = new Map(), [, NA0, v0] = shoot((lo + hi) / 2, vAt);
  assert.ok(v0 < 0 && NA0 > 0, `the reference: N_A(0) ${NA0}, v(0) ${v0}`);
  const errs = [80, 160].map((cells) => {
    const { sol } = solved(gas({ ends: { A: [36, null], B: [4, null] }, cells, reactions: [{ equation: 'A = 2 B', kf: { gas: k } }] }));
    // (v on the first segment against the reference at its midpoint, z = L/(2·cells))
    return [Math.abs(sol.terminals.left.supply.A / NA0 - 1), Math.abs(sol.mixtures[0].velocity[0] / vAt.get(steps / (2 * cells)) - 1)];
  });
  assert.ok(errs[1][0] < 6e-3 && errs[1][1] < 6e-3 && errs[0][0] / errs[1][0] > 3.5, `A = 2 B: N_A, v against the shooting: ${JSON.stringify(errs)}`);
});

test('an exchange that makes or takes volume: real where an end is open (against a shooting reference), refused by name in a liquid with none', () => {
  // (the gas tube, its left a wall and its right a reservoir of A 30, B 10; a port over [L/2, L] exchanges B
  // with an outside at 20 mol/m³, k 1 mol/(m³·s): source k·(μ_out − μ_B)/RT per volume. At the steady state
  // A is still (N_A = 0: the wall, no source of it), the B the port brings flows out the right, v = N_B/c_T.
  // The continuum: x_A′ = x_A·N_B/(c_T Đ), N_B′ = k·ln(c_out/(c_T(1 − x_A))) in the window, shot from the wall
  // (N_B = 0) for x_A(0) until x_A(L) = 0.75. Against it the B leaving at the right and x_A at the wall,
  // within 3e-5 on 40 and 80 cells (the window's edge on a node either way). The solvent's frame kept
  // the exchanged solvent's level and supplied it back: inert)
  const kx = 1, cOut = 20;
  const shoot = (s, steps = 8000) => {
    const rhs = (z, [xA, NB]) => [(xA * NB) / (cT * D), z >= L / 2 ? kx * Math.log(cOut / (cT * (1 - xA))) : 0];
    let y = [s, 0];
    const h = L / steps;
    for (let q = 0; q < steps; q++) {
      const z = q * h, k1 = rhs(z, y), k2 = rhs(z + h / 2, y.map((v, i) => v + (h / 2) * k1[i])), k3 = rhs(z + h / 2, y.map((v, i) => v + (h / 2) * k2[i])), k4 = rhs(z + h, y.map((v, i) => v + h * k3[i]));
      y = y.map((v, i) => v + (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
    }
    return y;
  };
  let lo = 0.3, hi = 0.99;
  for (let q = 0; q < 100; q++) { const mid = (lo + hi) / 2; if (shoot(mid)[0] > 0.75) hi = mid; else lo = mid; }
  const xA0 = (lo + hi) / 2, NBL = shoot(xA0)[1];
  const errs = [40, 80].map((cells) => {
    const { sol } = solved(gas({ ends: { A: [null, 30], B: [null, 10] }, cells, ports: [{ name: 'p', region: 'tube', from: L / 2, species: { B: { type: 'exchange', k: kx, mu: RT * Math.log(cOut) } } }] }));
    assert.ok(Math.abs(sol.terminals.right.supply.A) < 1e-12 * Math.abs(NBL), `A still: ${sol.terminals.right.supply.A}`);
    return [Math.abs(-sol.terminals.right.supply.B / NBL - 1), Math.abs(cOf(sol, 'A')[0] / (cT * xA0) - 1)];
  });
  assert.ok(NBL > 0 && errs.every(([a, b]) => a < 1e-4 && b < 1e-4), `the exchange against the shooting (N_B(L) ${NBL}, x_A(0) ${xA0}): ${JSON.stringify(errs)}`);
  // (the review's drying film, the solvent exchanged over [L/2, L] in a liquid between a lithium electrode
  // and a wall: no open end, so its volume can't change, refused by name; as a gas, its pressure would)
  const film = salt({ right: {}, ports: [{ name: 'p', region: 'el', from: Le / 2, species: { S: { type: 'exchange', k: 1, mu: RT * Math.log(9.5) } } }] });
  assert.throws(() => compile(film), (e) => e instanceof SliceError && /ports\[0\]: it passes 'S', neutral and taking room: a liquid's volume .* can't change/.test(e.message));
});

test('the compression of a region with no open end: a sealed gas\'s pressure where a reaction makes moles, and a gas trapped while another passes', () => {
  // (A = 2 B in a sealed tube from A 20, B 20 of c_T = 40: at equilibrium c_A = c_B² (c_ref 1, μ° 0) and
  // 2c_A + c_B = 60 (A's atoms), so c_B = (−1 + √481)/4 and the pressure ratio (c_A + c_B)/40 = 1 + ε: a
  // rigid tube of ideal gas. 0.8154: warned, its Đ the closure's)
  const cB = (-1 + Math.sqrt(481)) / 4, cA = cB * cB, ratio = (cA + cB) / cT;
  {
    const { sol } = solved(gas({ ends: {}, c0: { A: 20, B: 20 }, cells: 10, reactions: [{ equation: 'A = 2 B', kf: { gas: 5 } }] }));
    assert.ok(Math.abs(1 + sol.mixtures[0].compression - ratio) < 1e-12, `p/p₀ ${1 + sol.mixtures[0].compression} vs ${ratio}`);
    assert.ok(Math.abs(cOf(sol, 'B')[3] / cB - 1) < 1e-12, `c_B ${cOf(sol, 'B')[3]} vs ${cB}`);
    assert.ok(sol.warnings.some((w) => w.code === 'mixture.compression' && /pressure is 0\.81/.test(w.message)), JSON.stringify(sol.warnings));
  }
  // (A held at 24 and 0.4 at the two ends, B blocked at both: B is trapped, its amount its start's (c0
  // A 20, B 20 over L), and the gas's total c_T' = 40·(1 + ε) whatever keeps it: Stefan's profile at c_T',
  // x_B = x_B0·(x_BL/x_B0)^{z/L}, x_B0 = 1 − 24/c_T', x_BL = 1 − 0.4/c_T', its B c_T'·(x_BL − x_B0)/ln(x_BL/x_B0)
  // = 20, and N_A = c_T'·Đ·ln(x_BL/x_B0)/L. Its amount sums the profile over the boxes, second order: 10,
  // 20, 40 cells)
  const total = (c) => { const b0 = 1 - 24 / c, bL = 1 - 0.4 / c; return (c * (bL - b0)) / Math.log(bL / b0); };
  let lo = 24.5, hi = 40;
  for (let q = 0; q < 200; q++) { const mid = (lo + hi) / 2; if (total(mid) > 20) hi = mid; else lo = mid; }
  const cTp = (lo + hi) / 2, NA = (cTp * D * Math.log((1 - 0.4 / cTp) / (1 - 24 / cTp))) / L;
  const err = [10, 20, 40].map((cells) => {
    const { sol } = solved(gas({ ends: { A: [24, 0.4] }, cells }));
    return [Math.abs(cT * (1 + sol.mixtures[0].compression) / cTp - 1), Math.abs(sol.terminals.left.supply.A / NA - 1)];
  });
  assert.ok(err[2][0] < 5e-4 && err[2][1] < 1e-3 && err[0][1] / err[1][1] > 3.5 && err[1][1] / err[2][1] > 3.5, `trapped B, c_T' ${cTp}, N_A ${NA}: ${JSON.stringify(err)}`);
});

// the review's closed form for a held Li⁺ window over [L/2, L] at 0.02 V against a lithium electrode at
// 0 (c2ref.py, ported), with the closure's pressure: on [0, L/2] N₋ = N_S = 0 and N₊ = N, the two ions'
// equations summed give G(c) = G(c_a) − (N/2Đ₊S)·y, dG = factor·c_T/c_S·dc, factor = 1 − v·c +
// v²c/(2v̄_S), so G(c) = (2v̄_S − v)²c²/(4v̄_S) − ln(1 − v·c)/v (by hand, and against Simpson's rule of dG),
// and the anion's own, dragged by the passing lithium, Δη₋ = (N/Đ₊₋)∫dy/c_T, each level a full potential
// (η_i = ln c_i + z_iφ̂ + v̄_iλ̂, λ̂ = p̂ − c_T at a uniform pressure): the electrode and the window hold Li⁺'s,
// so 2 ln(c_w/c_a) − v̄_e·Δc_T − V/V_T = (N/Đ₊₋)∫dy/c_T (by hand); the window uniform at c_w; the salt
// conserved. 384.0365 A/m², c_w 1071.4172. Newman's thermodynamics (factor 1) gives 385.1713; Flory–Huggins
// with the electrodes short of v̄₊λ̂ (46211a1), 380.1614
function heldWindow() {
  const v = 5e-5, V = 0.02, c0 = 1000;
  const cTot = (c) => (1 - v * c) / vS + 2 * c, G = (c) => ((2 * vS - v) * (2 * vS - v) * c * c) / (4 * vS) - Math.log1p(-v * c) / v;
  const dG = (c) => ((1 - v * c + (v * v * c) / (2 * vS)) * cTot(c) * vS) / (1 - v * c);
  const quad = (f, a, b) => { const n = 4000, h = (b - a) / n; let s = f(a) + f(b); for (let k = 1; k < n; k++) s += (k % 2 ? 4 : 2) * f(a + k * h); return (s * h) / 3; };
  const eqs = ([ca, cw]) => {
    const N = (-(G(cw) - G(ca)) * 2 * Dp) / (Le / 2), dy = -(2 * Dp) / N;
    return [2 * Math.log(cw / ca) - v * (cTot(cw) - cTot(ca)) - V / VT - (N / Dpm) * dy * quad((c) => dG(c) / cTot(c), ca, cw), dy * quad((c) => c * dG(c), ca, cw) + (cw * Le) / 2 - c0 * Le];
  };
  let x = [800, 1050];
  for (let it = 0; it < 40; it++) {
    const f = eqs(x), J = [0, 1].map((j) => { const d = 1e-6 * x[j], y = [...x]; y[j] += d; return eqs(y).map((v, i) => (v - f[i]) / d); });
    const det = J[0][0] * J[1][1] - J[1][0] * J[0][1], step = [(f[0] * J[1][1] - f[1] * J[1][0]) / det, (J[0][0] * f[1] - J[0][1] * f[0]) / det];
    x = [x[0] - step[0], x[1] - step[1]];
    if (Math.hypot(...step) < 1e-12 * Math.hypot(...x)) break;
  }
  return { cw: x[1], I: Math.abs((-(G(x[1]) - G(x[0])) * 2 * Dp) / (Le / 2)) * F };
}

test('a held window in a mixture (finding 8): byKind clean, the current against the closed form; the ledger refuses a stepped state by name', () => {
  // (Li | Li⁺X⁻ in S | wall, Li⁺ held over [L/2, L] at 0.02 V: a steady current from the electrode into the
  // window, X⁻ and S stagnant, v = v̄₊·N₊ before the window and falling to 0 across it. The closed form:
  // 384.0365 A/m², c_w 1071.4172 (the review's c2ref.py with the closure's pressure, the holds full
  // potentials), the device 4.0e-5 from it on 40 cells; the matrix's frame read Newman's 385.1713 to 4e-5,
  // and the volume frame with the holds short of v̄₊λ̂ (46211a1) 380.18. byKind read
  // 20 violations, "coupled: no level to move each affinity by", on the window's segments, where Li⁺ is
  // held at both ends: now the dissipation's sign there, the equilibrium checks over the free members)
  const ref = heldWindow();
  assert.ok(Math.abs(ref.I / 384.03646 - 1) < 1e-6 && Math.abs(ref.cw / 1071.41717 - 1) < 1e-6, `the closed form: ${ref.I}, ${ref.cw}`);
  const def = salt({ right: {}, ports: [{ name: 'p', region: 'el', from: Le / 2, terminal: 'Li+', V: 0.02, species: { 'Li+': { type: 'equilibrium', offset: 0 } } }] });
  const { m, s, sol } = solved(def);
  assert.ok(Math.abs(Math.abs(sol.terminals.p.current) / ref.I - 1) < 1e-4, `I ${sol.terminals.p.current} vs ${ref.I}`);
  const v = sol.mixtures[0].velocity, vp = 2e-5, N = ref.I / F;
  assert.ok(Math.abs(Math.abs(v[5]) / (vp * N) - 1) < 1e-3 && Math.abs(v.at(-1)) < 1e-12 * vp * N, `v before the window ${v[5]} (v̄₊N₊ ${vp * N}), at the wall ${v.at(-1)}`);
  for (const [kind, k] of Object.entries(P.byKind(m, { samples: 8 }))) none(k.violations, kind);
  const book = P.ledger(m, s.state);
  assert.ok(book.ok && Math.abs(book.residual) < 1e-12 * book.scale, JSON.stringify(book));
  const a = advance(m, s.state, { V: { p: 0.03 } }, { t1: 1e-3 });
  assert.ok(a.ok, a.reason);
  const stepped = P.ledger(m, a.state);
  assert.ok(!stepped.ok && /ledger: the state must be a steady state .* "stepped"/.test(stepped.reason), JSON.stringify(stepped));
});

test('the second law with the frame: the groups dissipate at every state; the closure\'s pressure is in the levels, so what the volume flow carries does no work: the terminals\' powers at their levels are the dissipation', () => {
  // (byKind's coupled check on the diffusion groups at random states, the carried channels driven, naming
  // their work; at a steady state the ledger balances. The carried channels' work per segment is
  // −u_ref·Σ c̃_i Δη_i, u_ref = v/Σv̄c̃: with each level a full potential (η_i = ln c_i + z_iφ̂ + v̄_iλ̂, λ̂ =
  // p̂ − c_T, features.js lambdaTerm) Σ c_i∇η_i = 0 at a uniform pressure, Gibbs–Duhem, and on a segment
  // the residual is the discretisation's alone. For an ideal gas at uniform c_T, c̃_i Δη_i = Δc_i with
  // logarithmic means: 0 to rounding (Stefan's tube). Where a liquid's volume moves: the polarized cell,
  // the lithium carrying its volume v̄₊·N₊ from one electrode to the other, 5e-8 of the dissipation
  // (46211a1, its levels short of v̄_iλ̂, booked −0.01195 W/m² of 1.0106 there, v·RT·Δc_T); a film drying
  // through a port, its right end a bath of all three)
  const pressure = (m, s, what) => {
    for (const [kind, k] of Object.entries(P.byKind(m, { samples: 4 }))) none(k.violations, `${what}: ${kind}`);
    const book = P.ledger(m, s.state), work = book.input.find((x) => /^pressure: the closure's/.test(x.work));
    assert.ok(book.ok && Math.abs(book.residual) < 1e-12 * book.scale && work, `${what}: ${JSON.stringify(book)}`);
    return { work: work.power, dissipation: book.dissipation };
  };
  {
    const { m, s } = solved(gas({ ends: { A: [24, 0.4], B: [null, 39.6] } }));
    const b = pressure(m, s, 'Stefan\'s tube');
    assert.ok(Math.abs(b.work / b.dissipation) < 1e-12, `the gas: no work by the closure's pressure (${b.work} of ${b.dissipation})`);
  }
  {
    const { m, s, sol } = solved(salt({ right: { V: 0.01, ...li(1000) } }));
    const b = pressure(m, s, 'the polarized cell'), v = sol.mixtures[0].velocity;
    assert.ok(v.every((u) => Math.abs(u / v[0] - 1) < 1e-9) && Math.abs(v[0]) > 1e-9 && Math.abs(b.work / b.dissipation) < 1e-6, `v ${v[0]}: the closure's pressure's work ${b.work} of ${b.dissipation} dissipated`);
  }
  const bath = { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 }, 'X-': { type: 'equilibrium', offset: 0 }, S: { type: 'equilibrium', mu: RT * Math.log(9.5) } }, phi: 'bulk' };
  const { m, s, sol } = solved(salt({ right: bath, ports: [{ name: 'p', region: 'el', from: Le / 2, species: { S: { type: 'exchange', k: 10, mu: RT * Math.log(5) } } }] }));
  assert.ok(sol.mixtures[0].velocity.at(-1) < 0 && sol.terminals.right.supply.S > 0, `the solvent flows in from the bath (toward −x): v ${sol.mixtures[0].velocity.at(-1)}, S ${sol.terminals.right.supply.S}`);
  const b = pressure(m, s, 'the drying film');
  assert.ok(Math.abs(b.work / b.dissipation) < 1e-6, `the drying film: the closure's pressure's work ${b.work} of ${b.dissipation}`);
});
