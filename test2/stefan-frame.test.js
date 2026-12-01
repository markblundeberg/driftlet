// Maxwell–Stefan's frame (src2/stefan.js, features.js mixturePlan): every species moves, its flux its
// velocity in the lab, the volume-averaged velocity v solved per segment from the closure and the
// region's ends. Each case against a reference computed here by another route (a closed form, a
// similarity solution, a shooting integration), with the range it holds over beside it. The solvent's
// frame these replace held a named species still: a closed cell relaxed at the true rate over that
// species' volume fraction, and Stefan's tube filled 1% to 15% slow (the physics review of 30 Nov,
// findings 1–3 and 8; its scripts' numbers quoted where a case is theirs).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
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
  // advance's try at κ = 1 is kept with the rate 0.66% off at x_A 0.1, inside that promise and past the grid's
  // error this test reads, where κ = √rtol had landed 31× inside it: advance.js's head)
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

test('a sealed liquid salt relaxes at Newman\'s φ_S·D, its salt volume fraction from 0 to 0.7', () => {
  // (Li⁺X⁻ in S under a volume closure, sealed (a lithium electrode at the left, alone: no current flows),
  // a cosine of 1e-4 in the salt. Relative to the solvent the salt diffuses at D = (c_T/c_S)·2Đ₊Đ₋/(Đ₊ +
  // Đ₋) (Newman's binary electrolyte, its solvent's potential from Gibbs–Duhem; from memory, and rederived
  // from the two ions' equations); the volume-averaged velocity is 0 in a sealed incompressible cell, so
  // the salt's lab flux is φ_S = c_S·v̄_S times that (Σ v̄N = 0), its relaxation φ_S·D·(π/L)². The solvent's
  // frame gave D: 5.3% fast at a salt volume fraction of 0.05, 43% at 0.3 (the review's ms2b). On 20 and 40
  // cells: 0.9979 then 0.9994 at a fraction of 0.05, second order (3.6), at every fraction; the grid's, its
  // steps at rtol 1e-8, where κ = √rtol from the start at 1e-6 had read 0.9995)
  const Dp = 3e-10, Dm = 7e-10, Dpm = 1e-10, vS = 1e-4, Le = 1e-4;
  for (const [c0, vp, vm] of [[1000, 2e-5, 3e-5], [3000, 4e-5, 6e-5], [3000, 0, 0], [5000, 6e-5, 8e-5]]) {
    const v = vp + vm, cS = (1 - v * c0) / vS, Dmodel = ((2 * c0 + cS) / cS) * ((2 * Dp * Dm) / (Dp + Dm)), want = cS * vS * Dmodel, tau = (Le * Le) / (Math.PI * Math.PI * want);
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

test('impedance of a concentrated electrolyte: its Warburg time Newman\'s φ_S·D, Z(0) and Z(∞) as before', () => {
  // (Li | Li⁺X⁻ in S | Li at rest, 40 cells. Z(ω) = R∞ + (R0 − R∞)·tanh(u)/u, u = √(jωL²/4D), the finite
  // Warburg form of the salt's diffusion between two blocking-for-the-anion electrodes, with D the salt's
  // lab diffusivity φ_S·D_model (the volume-averaged velocity v̄₊·I/F uniform, carrying nothing a uniform
  // salt notices); the solvent's frame read D_model, 2.0% of R0 − R∞ off at a salt volume fraction of 0.05
  // and 13% at 0.3 (the review's ms4). R0, the steady polarization's slope, and R∞, the ohmic part, were
  // right before and are kept: 9.648001e-5 and 4.515264e-5 Ω·m² at 1 mol/L, 3.641502e-5 and 2.526292e-5 at
  // 3 mol/L (ms4.out, 7 digits). At ω = 0.3, 1, 3 and 10 × 4D/L²: within 1e-3 of R0 − R∞, the grid's)
  for (const [c0, vp, vm, R0, Rinf] of [[1000, 2e-5, 3e-5, 9.648001e-5, 4.515264e-5], [3000, 4e-5, 6e-5, 3.641502e-5, 2.526292e-5]]) {
    const cS = (1 - (vp + vm) * c0) / vS, Dsalt = cS * vS * ((2 * c0 + cS) / cS) * ((2 * Dp * Dm) / (Dp + Dm)), w0 = (4 * Dsalt) / (Le * Le);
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
// 0 (c2ref.py, ported): on [0, L/2] N₋ = N_S = 0 and N₊ = N, the two ions' equations summed give G(c) =
// G(c_a) − (N/2Đ₊S)·y, G(c) = c + 2v̄_S(−c/v − ln(1 − v·c)/v²), and the anion's own, dragged by the passing
// lithium, 2 ln(c_w/c_a) − V/V_T = (N/Đ₊₋)∫dy/c_T; the window uniform at c_w; the salt conserved
function heldWindow() {
  const v = 5e-5, V = 0.02, c0 = 1000;
  const G = (c) => c + 2 * vS * (-c / v - Math.log1p(-v * c) / (v * v)), dG = (c) => 1 + (2 * c * vS) / (1 - v * c), cTot = (c) => (1 - v * c) / vS + 2 * c;
  const quad = (f, a, b) => { const n = 4000, h = (b - a) / n; let s = f(a) + f(b); for (let k = 1; k < n; k++) s += (k % 2 ? 4 : 2) * f(a + k * h); return (s * h) / 3; };
  const eqs = ([ca, cw]) => {
    const N = (-(G(cw) - G(ca)) * 2 * Dp) / (Le / 2), dy = -(2 * Dp) / N;
    return [2 * Math.log(cw / ca) - V / VT - (N / Dpm) * dy * quad((c) => dG(c) / cTot(c), ca, cw), dy * quad((c) => c * dG(c), ca, cw) + (cw * Le) / 2 - c0 * Le];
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
  // window, X⁻ and S stagnant, v = v̄₊·N₊ before the window and falling to 0 across it. The review's closed
  // form: 385.1713 A/m², c_w 1068.9955 (its c2ref.py), the device 4e-5 from it on 40 cells. byKind read
  // 20 violations, "coupled: no level to move each affinity by", on the window's segments, where Li⁺ is
  // held at both ends: now the dissipation's sign there, the equilibrium checks over the free members)
  const ref = heldWindow();
  assert.ok(Math.abs(ref.I / 385.1713 - 1) < 1e-6 && Math.abs(ref.cw / 1068.9955 - 1) < 1e-6, `the closed form: ${ref.I}, ${ref.cw}`);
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

test('the second law with the frame: the groups dissipate at every state, the flow\'s work is booked: 0 for a gas or a still matrix, the Gibbs–Duhem residual\'s where a liquid\'s solvent moves', () => {
  // (byKind's coupled check on the diffusion groups at random states, the flow's channels driven, naming
  // their work; at a steady state the ledger balances with the flow among its inputs. Its work per
  // segment is −u_ref·Σ c̃_i Δη_i, u_ref the matrix's velocity (or v/Σv̄c̃ with no matrix). For an ideal gas
  // at uniform c_T, c̃_i Δη_i = Δc_i with logarithmic means, so 0 to rounding (Stefan's tube, the gas moving
  // at N_A/c_T); in the polarized cell the solvent is still at its steady state, so 0 again (1e-18 of
  // the dissipation, measured). Where the solvent flows, through a liquid whose ideal levels on the molar
  // scale keep no Gibbs–Duhem under a volume closure (Σ c_i∇η_i = ∇c_T, c_T varying with the salt), it
  // isn't: a film drying through a port, its right end a bath of all three)
  const zeroFlow = (m, s, what) => {
    for (const [kind, k] of Object.entries(P.byKind(m, { samples: 4 }))) none(k.violations, `${what}: ${kind}`);
    const book = P.ledger(m, s.state), flow = book.input.find((x) => /volume flow/.test(x.work));
    assert.ok(book.ok && Math.abs(book.residual) < 1e-12 * book.scale && flow, `${what}: ${JSON.stringify(book)}`);
    return flow.power / book.dissipation;
  };
  {
    const { m, s } = solved(gas({ ends: { A: [24, 0.4], B: [null, 39.6] } }));
    assert.ok(Math.abs(zeroFlow(m, s, 'Stefan\'s tube')) < 1e-12, 'the gas: no flow work');
  }
  {
    const { m, s } = solved(salt({ right: { V: 0.01, ...li(1000) } }));
    assert.ok(Math.abs(zeroFlow(m, s, 'the polarized cell')) < 1e-12, 'a still matrix: no flow work');
  }
  const bath = { V: 0, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 }, 'X-': { type: 'equilibrium', offset: 0 }, S: { type: 'equilibrium', mu: RT * Math.log(9.5) } }, phi: 'bulk' };
  const { m, s, sol } = solved(salt({ right: bath, ports: [{ name: 'p', region: 'el', from: Le / 2, species: { S: { type: 'exchange', k: 10, mu: RT * Math.log(5) } } }] }));
  assert.ok(sol.mixtures[0].velocity.at(-1) < 0 && sol.terminals.right.supply.S > 0, `the solvent flows in from the bath (toward −x): v ${sol.mixtures[0].velocity.at(-1)}, S ${sol.terminals.right.supply.S}`);
  const share = zeroFlow(m, s, 'the drying film');
  assert.ok(Math.abs(share) > 1e-6, `where the solvent flows, its work booked: ${share} of the dissipation`);
});
