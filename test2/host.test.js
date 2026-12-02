// An insertion host (Wave 2B, third step; host.js, definition.js materials' inserted, a port's
// reaction): a φ-free slab holding Li⁰ = Li⁺ + e⁻ on a lattice, its electrons ohmic, Li inserted at
// its left face through a port whose outside phase is the electrolyte (terminal Li⁺).
//
// The ranges, known before testing: a 10 µm slab, c_max 3e4 mol/m³, D 1e-14 m²/s (τ = L²/D_chem
// ~ 1e4 s), θ 0.2 to 0.7, Frumkin g 0 and 2, at 25 °C; ω from 1e-7 to 1 rad/s (ωτ 1e-3 to 1e4); the
// insertion window 2 nm at k0 1e-2 mol/(m²·s) (R_ct ~ 3e-5 Ω·m², R_D ~ 3.5e-2 Ω·m²); cells from 0.5 nm
// at the faces to 100 nm.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';
import { coverage } from '../src2/adsorption.js';
import { hopRate } from '../src2/host.js';
import * as dual from '../src2/dual.js';
import * as P from '../src2/probe.js';
import { checkConsistency } from './consistency.js';
import { slab, slabZ, warburg, RT, VT } from './host-fixtures.js';
import { FARADAY as F } from '../src2/constants.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
// (a probe's findings, the first few shown: a deep comparison of thousands overwhelms the reporter)
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const rel = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]) / Math.hypot(b[0], b[1]);
const FINE = { hmin: 5e-10, hmax: 1e-7, ratio: 1.03 };
function Zport(def, omegas) {
  const m = compile(def), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const z = impedance(m, s.state, { terminals: ['electrolyte'], omegas });
  assert.ok(z.ok, JSON.stringify(z.points?.map((p) => p.reason)));
  return { m, s, Z: omegas.map((_, k) => { const y = [z.Y.re[k], z.Y.im[k]], d = y[0] ** 2 + y[1] ** 2; return [y[0] / d, -y[1] / d]; }) };
}
// the Li inventory (mol/m²) and the port's voltage against the collector
function inventory(m, state) {
  const ws = solution(m, state).workspace;
  return m.layout.stores.filter((st) => st.id.startsWith('amount@')).reduce((q, st) => q + ws.amount[st.index], 0);
}

test('the hop: Fick\'s flux exactly on a lattice gas, antisymmetric, dissipative; its slopes and duals; Darken\'s factor in the continuum', () => {
  const s = new Float64Array(3), s2 = new Float64Array(3), k = 3e4 * 1e-14 / 1e-8;
  for (const [tL, tR] of [[0.3, 0.6], [1e-6, 0.5], [0.9999, 0.2], [0.5, 0.5]]) {
    const z = (t) => Math.log(t / (1 - t));
    const r = hopRate.value([k, 0], [z(tL), z(tR), z(tL) - z(tR)], s);
    assert.ok(Math.abs(r - k * (tL - tR)) <= 1e-13 * k, `g 0: D c_max (θ_L − θ_R)/h at ${tL}, ${tR}: ${r}`);
  }
  for (const g of [-3, 0, 2, 5]) for (const [zL, zR] of [[-2, 1.5], [0.4, 0.4], [3, -7], [-12, -11]]) {
    const yL = zL, yR = zR, x = [zL, zR, zL - zR];
    const r = hopRate.value([k, g], x, s), back = hopRate.value([k, g], [zR, zL, zR - zL], s2);
    assert.ok(Math.abs(r + back) <= 1e-14 * Math.abs(r) + 1e-300 && r * x[2] >= 0, `g ${g}: antisymmetric and dissipative at ${zL}, ${zR}`);
    hopRate.value([k, g], x, s);
    for (let q = 0; q < 3; q++) {
      const a = [...x], b = [...x], h = 1e-6; a[q] += h; b[q] -= h;
      const fd = (hopRate.value([k, g], a, s2) - hopRate.value([k, g], b, s2)) / (2 * h);
      assert.ok(Math.abs(fd - s[q]) <= 1e-6 * (Math.abs(fd) + Math.abs(r)) + 1e-300, `g ${g}, ∂r/∂x${q} at ${zL}, ${zR}: ${s[q]} vs ${fd}`);
    }
    const X = x.map((v, q) => dual.seed(new Float64Array(4), v, q)), o = new Float64Array(4);
    hopRate.dual([k, g], X, o);
    for (let q = 0; q < 3; q++) assert.ok(Math.abs(o[1 + q] - s[q]) <= 1e-15 * Math.abs(s[q]) + 1e-300, `dual slope ${q}`);
    void yL; void yR;
  }
  // the continuum: between ζ ± δ at one θ, r·h/δ → D c_max θ(1 − θ)·2 (Darken's J = −D c_max θ(1 − θ) ∂ζ/∂x)
  for (const g of [0, 2]) {
    const zeta = 0.3, d = 1e-6, th = coverage(zeta, g)[0];
    const r = hopRate.value([k, g], [zeta + d, zeta - d, 2 * d], s);
    assert.ok(Math.abs(r / (2 * d * k) - th * (1 - th)) < 1e-9, `g ${g}: θ(1 − θ)`);
  }
});

test('finite-space Warburg in a host slab: its impedance against the exact form with its insertion window; Warburg\'s coth (Li blocked at the collector) and tanh (held there) as its limit, the brief\'s form with R_ct beside it', () => {
  const om = [1e-7, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1];
  // (μ° ≠ 0 too: the fixture's exchange read e^{α(ζ + μ°/RT)}, the code's gauge-free e^{αζ}, 3.3e-2 apart at
  // μ° 3 kJ/mol, the ports review's finding 7)
  for (const o of [{}, { held: true }, { g: 2, theta: 0.3 }, { held: true, g: 2, theta: 0.7 }, { mu0: 3000, theta: 0.4 }]) {
    const label = JSON.stringify(o);
    // the exact form → Warburg's as the window thins and its kinetics speed up (closed forms alone)
    // (its residue goes as w: 9e-8 at 1 rad/s for w = 1e-14 m)
    for (const w of [1e-5, 1e-2, 1]) assert.ok(rel(slabZ(w, { ...o, w: 1e-16, k0: 1e8 }), warburg(w, o)) < 1e-8, `${label}: the limit at ${w}`);
    const coarse = Zport(slab({ ...o }), om).Z, fine = Zport(slab({ ...o, grid: FINE }), om).Z;
    om.forEach((w, k) => {
      const ex = slabZ(w, o), ef = rel(fine[k], ex), ec = rel(coarse[k], ex);
      // (its grid error, ~2e-4 at 1 rad/s where the line penetrates 0.1 µm, falls ≥ 2.5× on the finer grid)
      assert.ok(ef < 2e-4, `${label}, ω ${w}: ${fine[k]} vs ${ex} (${ef})`);
      assert.ok(ec / ef > 2.5 || ec < 1e-7, `${label}, ω ${w}: converging (${ec} then ${ef})`);
      // Warburg with R_ct in series: off by the window's own thickness, w/L and |q|w
      const zeta = Math.log((o.theta ?? 0.5) / (1 - (o.theta ?? 0.5))) + (o.g ?? 0) * (o.theta ?? 0.5);
      const Rct = RT / (F * F * 1e-2 * Math.exp(0.5 * zeta) * (1 - (o.theta ?? 0.5))), W = warburg(w, o);
      const D_chem = 1e-14 * (1 + (o.g ?? 0) * (o.theta ?? 0.5) * (1 - (o.theta ?? 0.5)));
      const qw = Math.sqrt(w / D_chem) * 2e-9;
      assert.ok(rel(fine[k], [W[0] + Rct, W[1]]) < 4e-4 + 1.5 * qw, `${label}, ω ${w}: R_ct + Warburg`);
    });
  }
});

test('the exchange current vanishes at both ends of the lattice: F·k0·θ^α(1 − θ)^{1−α}·e^{αgθ}, from the high-frequency R_ct, θ from 0.01 to 0.999, α ½ and 0.3, g 0 and 2 (Neon §5.3)', () => {
  // (its transition state takes a site, host.js vacant: the activity's (θ/(1 − θ))^α·e^{αgθ} times
  // (1 − θ), Bazant's excluded-site form, from memory; at α = ½, g = 0, √(θ(1 − θ)). Read as V_T/Re Z at
  // ω = 1e6 rad/s on the held slab (the review's route, its exp4_deep.mjs): there the window's
  // capacitance-free line is R_ct alone to 1.4e-5 at g = 0, 4.5e-5 at g = 2 by θ = 0.999. The activity's
  // alone read 964.85, 2894.5, 9582.2 and 26529.5 A/m² at θ = 0.5, 0.9, 0.99, 0.999 (g = 0, α = ½):
  // 2.0, 10.0, 99.8 and 870 times this. test 'finite-space Warburg' holds the same factor at every ω
  // through slabZ, the exact linearised impedance)
  for (const g of [0, 2]) for (const alpha of [0.5, 0.3]) {
    const i0 = [0.01, 0.1, 0.5, 0.9, 0.99, 0.999].map((theta) => {
      const m = compile(slab({ theta, g, alpha, held: true })), s = solve(m, null);
      assert.ok(s.ok, s.reason);
      const z = impedance(m, s.state, { terminals: ['electrolyte'], omegas: [1e6] });
      assert.ok(z.ok, z.reason);
      const got = VT / z.Z.re[0], want = F * 1e-2 * theta ** alpha * (1 - theta) ** (1 - alpha) * Math.exp(alpha * g * theta);
      assert.ok(Math.abs(got / want - 1) < 1e-4, `g ${g}, α ${alpha}, θ ${theta}: i0 ${got} vs ${want}`);
      return got;
    });
    assert.ok(i0[5] < i0[4] && i0[4] < i0[3] && i0[0] < i0[1], `g ${g}, α ${alpha}: falling toward both ends, ${i0}`);
  }
});

test('its chemical capacitance: ∂Q/∂V = F²·∂c/∂μ over the slab, from steady states and from the impedance\'s low-frequency limit', () => {
  for (const o of [{ theta: 0.5 }, { theta: 0.2, g: 2 }, { theta: 0.7, g: -2 }]) {
    const th = o.theta, g = o.g ?? 0, L = 1e-5, cMax = 3e4;
    const want = (F * F * cMax * L * th * (1 - th)) / (1 + g * th * (1 - th)) / RT;
    const def = slab(o), V0 = def.ports[0].V, dV = 1e-5;
    const at = (V) => { const d = slab({ ...o, V }), m = compile(d), s = solve(m, null); assert.ok(s.ok, s.reason); return inventory(m, s.state); };
    // (Li in raises its μ: the port's V against the collector rises with it; Q is the charge passed)
    const Cs = (F * (at(V0 + dV) - at(V0 - dV))) / (2 * dV);
    assert.ok(Math.abs(Cs - want) <= 1e-6 * want, `${JSON.stringify(o)}: steady ${Cs} vs ${want}`);
    const w = 1e-9, { Z } = Zport(def, [w]), y = [Z[0][0], -Z[0][1]].map((v) => v / (Z[0][0] ** 2 + Z[0][1] ** 2));
    assert.ok(Math.abs(y[1] / w - want) <= 1e-6 * want, `${JSON.stringify(o)}: impedance ${y[1] / w} vs ${want}`);
  }
});

test('a held current\'s cold start keeps a conserved inventory: a blocked host at I = 0 starts at its c0, through solve and advance, held at the port or at the collector', () => {
  // (the ports review's finding 1, a silent wrong state: the Li stretch isn't closed, a reaction joins
  // it to the held Li⁺ level, so the start set it at zero affinity against the port's V = 0, θ 0.5
  // at g = 0, and the steady solve's law took that for its target. With the current the only way
  // in, the law's target is the seeds' total.)
  const grid = { hmin: 2e-9, hmax: 4e-7, ratio: 1.1 }, L = 1e-5, cMax = 3e4;
  for (const theta of [0.3, 0.7]) for (const at of ['port', 'collector']) {
    const d = slab({ theta, grid, ...(at === 'port' ? { I: 0 } : {}) });
    if (at === 'collector') { d.contacts.right = { ...d.contacts.right, I: 0 }; }
    const m = compile(d), s = solve(m, null), a = advance(m, null, {}, { t1: 0 });
    assert.ok(s.ok && a.ok, s.reason ?? a.reason);
    for (const [route, st] of [['solve', s.state], ['advance', a.state]]) {
      const th = inventory(m, st) / (cMax * L);
      assert.ok(Math.abs(th / theta - 1) < 1e-12, `θ0 ${theta}, I = 0 at the ${at}, ${route}(null): θ ${th}`);
    }
  }
});

test('a galvanostatic charge through advance: the inventory adds to I·t/F exactly; at rest, the open-circuit voltage reads the host\'s μ(θ), its slope ∂μ/∂c', () => {
  for (const [g, mu0] of [[0, 0], [2, 3000]]) {
    const I = 0.05, t1 = 2e3, L = 1e-5, cMax = 3e4;
    // (at rest, I = 0: the host holds its c0, θ 0.3, the only way in its current, and the port floats
    // to the host's level, V_T(ζ(θ) + μ°/RT). Before, the start took the port's V = 0 and the host
    // floated to it, θ 0.5 at g = 0: the ports review's finding 1; differences of inventory missed it)
    const m = compile(slab({ theta: 0.3, g, mu0, I: 0, grid: { hmin: 2e-9, hmax: 4e-7, ratio: 1.1 } })), s0 = solve(m, null);
    assert.ok(s0.ok, s0.reason);
    const N0 = inventory(m, s0.state);
    assert.ok(Math.abs(N0 / (0.3 * cMax * L) - 1) < 1e-12, `g ${g}: the start holds c0, θ ${N0 / (cMax * L)}`);
    const V0 = solution(m, s0.state).terminals.electrolyte.V;
    assert.ok(Math.abs(V0 - VT * (Math.log(0.3 / 0.7) + g * 0.3 + mu0 / RT)) < 1e-9, `g ${g}: the port at the host's level, ${V0}`);
    const a = advance(m, s0.state, { I: { electrolyte: I } }, { t1 });
    assert.ok(a.ok, a.reason);
    const N = inventory(m, a.state);
    assert.ok(Math.abs(N - N0 - (I * t1) / F) <= 1e-10 * ((I * t1) / F), `g ${g}: ${N - N0} vs I·t/F ${(I * t1) / F}`);
    // rest: no current, the profile relaxes (t ≫ τ = L²/D_chem ~ 1e4 s); the voltage there is μ(θ̄)
    const r = advance(m, a.state, { I: { electrolyte: 0 } }, { t0: t1, t1: t1 + 2e5 });
    assert.ok(r.ok, r.reason);
    const th = inventory(m, r.state) / (cMax * L), V = solution(m, r.state).terminals.electrolyte.V;
    assert.ok(Math.abs(V - VT * (Math.log(th / (1 - th)) + g * th + mu0 / RT)) < 1e-8, `g ${g}: OCV ${V} at θ ${th}`);
    // its slope: two rests, dV/dθ against V_T·(1/(θ(1 − θ)) + g)
    const r2 = advance(m, r.state, { I: { electrolyte: I } }, { t0: t1 + 2e5, t1: t1 + 2e5 + 200 });
    const r3 = advance(m, r2.state, { I: { electrolyte: 0 } }, { t0: t1 + 2e5 + 200, t1: t1 + 4e5 });
    assert.ok(r2.ok && r3.ok, r2.reason ?? r3.reason);
    const th3 = inventory(m, r3.state) / (cMax * L), V3 = solution(m, r3.state).terminals.electrolyte.V;
    const tm = (th + th3) / 2, slope = (V3 - V) / (th3 - th), want = VT * (1 / (tm * (1 - tm)) + g);
    assert.ok(Math.abs(slope / want - 1) < 1e-4, `g ${g}: OCV slope ${slope} vs ${want}`);
  }
});

test('a held current past the host\'s capacity: advance names the lattice that emptied, not a fold of I(V)', () => {
  // (the ports review's small things, item 8: a host drained at −100 A/m² from θ 0.1 empties at its surface
  // faster than Li diffuses back, and V runs away; the refusal said "past a fold of I(V)")
  const m = compile(slab({ theta: 0.1, I: 0, grid: { hmin: 2e-9, hmax: 4e-7, ratio: 1.1 } })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const r = advance(m, s.state, { I: { electrolyte: -100 } }, { t1: 1e4 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /^electrolyte's V diverges under its held current: .*: the held current has emptied the amount of [^ ]+ at x = 0 m \(node 0, the left end of [^)]+\) \(θ = [0-9.e-]+\) faster than it spreads, a lattice at its limit, so V runs away \(the step then underflowed/);
  assert.doesNotMatch(r.reason, /fold of I\(V\)/);
});

test('the host through the probes and every driver; stable at rest, its slowest mode π²D_chem/4L²; mirrored and reordered, the same impedance', () => {
  const grid = { hmin: 2e-9, hmax: 4e-7, ratio: 1.1 };
  const def = slab({ theta: 0.4, g: 1, grid }), m = compile(def);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  // (species Li, e⁻, Li⁺: a shift respecting the insertion, λ_Li = λ_Li⁺ + λ_e)
  none(P.chemicalGauge(def, [0.2, -0.5, 0.7]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const st = stability(m, s.state, { modes: 2 });
  assert.equal(st.verdict, 'stable', st.reason);
  // blocked at the collector, inserted at the port at the rate k_s = k0·√(θ(1 − θ))·e^{gθ/2} per unit δζ
  // (host.js vacant): u = cos(q(L − x)), D_m·u′(0) = k_s·u(0), so q·tan(qL) = k_s/D_m, D_m = D·c_max·θ(1 − θ),
  // the slowest mode −D_chem·q² (π²D_chem/4L² as k_s → ∞: 2.4e-3 above this at Bi = k_sL/D_m = 831, which
  // the activity's kinetics, 1/(1 − θ) faster, had kept inside 2e-3 of it). 1.6e-4 off this on its grid,
  // 2.4e-4 on a finer one (hmin 1 nm, ratio 1.05): not the grid's, a residual not chased)
  const Dc = 1e-14 * (1 + 0.4 * 0.6), Bi = (1e-2 * Math.sqrt(0.24) * Math.exp(0.2) * 1e-5) / (1e-14 * 3e4 * 0.24);
  let lo = 0, hi = Math.PI / 2;
  for (let k = 0; k < 200; k++) { const mid = (lo + hi) / 2; if (mid * Math.tan(mid) > Bi) hi = mid; else lo = mid; }
  const slow = (Dc * ((lo + hi) / 2) ** 2) / 1e-10;
  assert.ok(Math.abs(-st.modes[0].lambda.re / slow - 1) < 5e-4, `slowest ${st.modes[0].lambda.re} vs ${-slow} (Bi ${Bi})`);
  const a = advance(m, s.state, { V: { electrolyte: def.ports[0].V + 0.01 } }, { t1: 100 });
  assert.ok(a.ok, a.reason);
  const b = branch(m, s.state, { terminal: 'electrolyte', to: def.ports[0].V + 0.05 });
  assert.ok(b.ok, b.reason);
  // the harness on the transmissive slab (Li held at the collector too: a DC path). (Blocked, its
  // Y(0) is exactly 0, which no relative reading resolves, and advance's cut check refuses its slow
  // tail, ROADMAP's 2.0 list)
  const tm = compile(slab({ theta: 0.4, g: 1, grid, held: true })), ts = solve(tm, null);
  const r = checkConsistency(tm, ts.state, { terminal: 'electrolyte' });
  assert.ok(r.ok && r.checks.every((c) => c.pass === true), r.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  // mirrored (the port at the right face, the collector at the left) and reordered
  const om = [1e-6, 1e-3, 1e-1];
  const base = Zport(slab({ theta: 0.4, g: 1, grid }), om).Z;
  const mir = slab({ theta: 0.4, g: 1, grid: { ...grid } });
  mir.contacts = { left: mir.contacts.right, right: {} };
  mir.ports[0] = { ...mir.ports[0], from: 1e-5 - 2e-9, to: 1e-5 };
  const rev = slab({ theta: 0.4, g: 1, grid }); rev.species = [...rev.species].reverse();
  for (const [label, dd] of [['mirrored', mir], ['reordered', rev]]) Zport(dd, om).Z.forEach((z, k) => assert.ok(rel(z, base[k]) < 1e-9, `${label} at ${om[k]}: ${z} vs ${base[k]}`));
});

test('hosts: their spelling, and what is refused by name', () => {
  const h = (q, reg) => { const d = slab(); Object.assign(d.materials.host.inserted.Li, q); if (reg) Object.assign(d.regions[0], reg); return d; };
  refuses(h({ g: -4 }), /g: a Frumkin attraction g ≤ −4 splits the host into two phases \(planned\)/);
  refuses(h({ cMax: 0 }), /cMax \(mol\/m³ of sites\) must be a positive number/);
  refuses(h({}, { c0: { Li: 3e4 } }), /c0\.Li must be a concentration in \(0, cMax = 30000\)/);
  refuses(h({}, { fixedCharge: 1 }), /fixedCharge: a host takes none/);
  const charged = slab(); charged.materials.host.inserted = { 'Li+': { D: 1e-14, mu0: 0, cMax: 3e4 } };
  refuses(charged, /'Li\+' carries charge; a host inserts neutral species/);
  const cap = slab(); cap.ports[0].capacitance = { C: 0.2, zeroCharge: 0 };
  refuses(cap, /capacitance: 'host' has no φ for a capacitance to hold against/);
});
