// Gated membrane ports (1.x's P6; definition.js portsOf, features.js port): Hodgkin–Huxley gates at
// each node of a port's window, in the membrane's voltage there, V_m = φ − (V − zeroCharge), scaling
// its conductance links. A squid axon as a strictly neutral axoplasm with its membrane a port along
// it: cable theory, not put in, comes out (port-rest-fixtures.js cable, cableZ: the closed form, its
// boundary conditions and the range it holds over).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { advance } from '../src2/advance.js';
import { stability } from '../src2/stability.js';
import * as P from '../src2/probe.js';
import { checkConsistency, checkScaledTwin } from './consistency.js';
import { cable, cableZ, xInf, AXON, rel, drivers } from './port-rest-fixtures.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const lines = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
const Zof = (z, k) => { const d = z.Y.re[k] ** 2 + z.Y.im[k] ** 2; return [z.Y.re[k] / d, -z.Y.im[k] / d]; };

test('the cable\'s input impedance from a subthreshold injection, coth(L/λ)·λ/κ with λ = √(κ/(a_m·y_m)), second order in the grid; λ(0) = √(r_m/r_i) read from it; the gates at x∞(V_r)', () => {
  // (HH's resting gates, as their paper tabulates them at −65 mV absolute: m 0.0529, h 0.596, n 0.318,
  // from memory; here from NeuroML's forms)
  assert.ok(Math.abs(xInf('m', AXON.Vr) - 0.0529) < 1e-4 && Math.abs(xInf('h', AXON.Vr) - 0.5961) < 1e-4 && Math.abs(xInf('n', AXON.Vr) - 0.3177) < 1e-4);
  const omegas = [1, 1e2, 1e4];
  let last = null;
  for (const h of [4e-4, 2e-4, 1e-4]) {
    // (3 cm, 3.7λ: the sealed end's reflection, coth(L/λ), is in the closed form)
    const m = compile(cable({ L: 0.03, h })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const sol = solution(m, s.state), p = sol.ports[0];
    // rest: every gate at x∞(V_r), V_m at V_r, at every node
    p.Vm.forEach((v, j) => {
      assert.ok(Math.abs(v - AXON.Vr) < 1e-7, `V_m ${v}`);
      for (const g of ['m', 'h', 'n']) assert.ok(Math.abs(p.gates[g][j] / xInf(g, AXON.Vr) - 1) < 1e-6, `${g} ${p.gates[g][j]}`);
    });
    const z = impedance(m, s.state, { terminals: ['left'], omegas });
    assert.ok(z.ok);
    const errs = omegas.map((w, k) => rel(Zof(z, k), cableZ(w, 0.03).Z));
    // (the grid's error ~ (h/|λ|)²/12, 3e-4 at 1e4 rad/s on 0.1 mm cells; the ions' own response
    // ~4e-5/ω beside it)
    errs.forEach((e, k) => assert.ok(e < 1.5 * (h / 1e-4) ** 2 * [4e-5, 3e-5, 3e-4][k] + 4e-5 / omegas[k], `h ${h}, ω ${omegas[k]}: ${e}`));
    if (last) assert.ok(last[2] / errs[2] > 3.8 && last[2] / errs[2] < 4.2, `second order at 1e4 rad/s: ${last[2]} then ${errs[2]}`);
    last = errs;
  }
  // λ(0): at 1 rad/s, ωC is 1.5e-3 of g_m, so λ(1)/λ(0) = 1 − 7e-4j·…; with L = 5λ, coth ≈ 1 + 9e-5:
  // λ ≈ κ·Re Z to 1e-3
  const { lambda0, kappa } = cableZ(0), m = compile(cable({ h: 2e-4 })), s = solve(m, null), z = impedance(m, s.state, { terminals: ['left'], omegas: [1] });
  assert.ok(Math.abs((kappa * Zof(z, 0)[0]) / lambda0 - 1) < 1e-3 && lambda0 > 8e-3 && lambda0 < 8.2e-3, `λ ${kappa * Zof(z, 0)[0]} vs √(r_m/r_i) ${lambda0}`);
});

test('below threshold the voltage spreads as cable theory says: a 0.1 mV step held at x = 0, against the sealed cable\'s transient (its modes), and toward cosh((L − x)/λ)', () => {
  // (a 0.1 mV step at x = 0, read at 2τ_m and 5τ_m, τ_m = C/g_m = 1.5 ms. The cable equation
  // τ·v_t = λ²·v_xx − v with v(0) = ΔV, v_x(L) = 0 from rest: v = ΔV·cosh((L − x)/λ)/cosh(L/λ) − Σ b_n·
  // sin(k_n x)·e^{−(1 + λ²k_n²)t/τ}, k_n = (n + ½)π/L, b_n = (2/L)∫₀ᴸ v_ss·sin(k_n x)dx, here by
  // Simpson on 2000 panels, 400 modes. Frozen ions: their own response, ~4e-5 per s of the step, is
  // far below. The gates move v at second order, but m³ is steep, d ln(m³)/dV ≈ 0.32 per mV at rest:
  // at 1 mV off rest g_Na·(V − E_Na) added 5e-3 of g_m·ΔV, read here as 3.5e-3 at 2τ_m; at 0.1 mV, 5e-4.)
  const L = 0.03, m = compile(cable({ L, h: 4e-4 })), s = solve(m, null), { lambda0: lam, gm } = cableZ(0), tau = AXON.Cm / gm, dV = 1e-4;
  assert.ok(s.ok, s.reason);
  const vss = (x) => (dV * Math.cosh((L - x) / lam)) / Math.cosh(L / lam);
  const modes = Array.from({ length: 400 }, (_, n) => {
    const k = ((n + 0.5) * Math.PI) / L, N = 2000;
    let sum = 0;
    for (let j = 0; j <= N; j++) { const x = (L * j) / N; sum += (j === 0 || j === N ? 1 : j % 2 ? 4 : 2) * vss(x) * Math.sin(k * x); }
    return { k, b: ((2 / L) * sum * L) / (3 * N) };
  });
  const v = (x, t) => vss(x) - modes.reduce((q, { k, b }) => q + b * Math.sin(k * x) * Math.exp(-((1 + lam * lam * k * k) * t) / tau), 0);
  let state = s.state, t0 = 0;
  for (const t of [2 * tau, 5 * tau]) {
    const a = advance(m, state, { V: { left: AXON.Vr + dV } }, { t0, t1: t, rtol: 1e-5 });
    assert.ok(a.ok, a.reason);
    state = a.state; t0 = t;
    const p = solution(m, state).ports[0];
    for (const x of [0.25 * lam, lam, 2 * lam]) {
      const j = p.x.findIndex((y) => y >= x), got = p.Vm[j] - AXON.Vr, want = v(p.x[j], t);
      // (the grid's (h/λ)²/12 ~ 2e-4, the step's rtol, and the gates' second order)
      assert.ok(Math.abs(got / want - 1) < 3e-3, `t ${t}, x ${p.x[j]}: ΔV_m ${got} vs ${want} (at DC ${vss(p.x[j])})`);
    }
  }
});

test('the gated membrane port through the probes and every driver (held at a current too), consistency, scaled twins, mirrored and reordered, and 1.26\'s cable', () => {
  const short = cable({ L: 0.008, h: 1e-3 }), m = compile(short);
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  // (a shift respecting the bath and the links: every ion's own, the levels outside its composition's)
  none(P.chemicalGauge(short, [0.3, -0.2, 0.1, 0]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const r = drivers(short, { port: 'membrane', dV: 0.002, jumpT: 1e-3 });
  for (const k of ['solve', 'newton', 'impedance', 'advance', 'branch', 'heldSolve', 'heldImpedance', 'heldAdvance', 'heldBranch', 'heldCold', 'behindR']) assert.equal(r[k], 'ok', `${k}: ${r[k]}`);
  assert.match(r.stability, /^ok (stable|undecided)$/, r.stability);
  const s = solve(m, null), cc = checkConsistency(m, s.state, { terminal: 'membrane' });
  assert.ok(cc.ok && cc.checks.filter((c) => c.pass === true).length >= 4, cc.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  const tw = checkScaledTwin(short, { terminal: 'left' });
  assert.ok(tw.ok, tw.checks.filter((c) => !c.pass).map((c) => `${c.a} ${c.driver}: ${c.note}`).join('\n'));
  // mirrored (injected at the right) and reordered: one impedance
  const Z = (d, t) => { const mm = compile(d), ss = solve(mm, null), z = impedance(mm, ss.state, { terminals: [t], omegas: [1, 1e3] }); assert.ok(z.ok); return [0, 1].map((k) => Zof(z, k)); };
  const base = Z(cable({ L: 0.008, h: 1e-3 }), 'left');
  for (const [label, d, t] of [['mirrored', cable({ L: 0.008, h: 1e-3, mirrored: true }), 'right'], ['reordered', cable({ L: 0.008, h: 1e-3, reversed: true }), 'left']]) {
    Z(d, t).forEach((q, k) => assert.ok(rel(q, base[k]) < 1e-10, `${label}: ${q} vs ${base[k]}`));
  }
  for (const c of lines('ports-rest-126.ndjson').filter((q) => q.kind === 'cable')) {
    const mm = compile(cable(c.args)), ss = solve(mm, null), z = impedance(mm, ss.state, { terminals: ['left'], omegas: c.freqs.map((f) => 2 * Math.PI * f) });
    c.freqs.forEach((f, k) => assert.ok(rel(Zof(z, k), c.Z[k]) < 1e-9, `${c.label} at ${f} Hz: ${Zof(z, k)} vs 1.26's ${c.Z[k]}`));
  }
});

test('a jump in the injected current passes no impulse: the port\'s plate in the contact\'s end box keeps its charge, V(0) continuous, the same as a fast ramp', () => {
  // (The contact was called chargeless, its box strictly neutral, and the jump let the plate there
  // follow the contact's V by the first cell's ohmic drop: a·C·(h/2)·ΔI·h/κ = 2.9e-4 C/m² at h = 0.8
  // mm through 'left', V(0) 1.29 mV high at 50 µs, the spike early: the review's cable helper.)
  const I0 = 40, t1 = 5e-5, m = compile(cable({ L: 0.008, h: 8e-4, drive: { I: 0 } })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const go = (drive, breakpoints) => { const r = advance(m, s.state, drive, { t0: 0, t1, breakpoints, rtol: 1e-6, record: { at: [t1] } }); assert.ok(r.ok, r.reason); return r; };
  const jump = go({ I: { left: I0 } }, []), ramp = go((t) => ({ I: { left: I0 * Math.min(1, t / 1e-7) } }), [1e-7]);
  const q = jump.state.impulses?.[0]?.terminals.left.charge ?? 0;
  assert.ok(Math.abs(q) < 1e-12, `the jump's impulse through left: ${q} C/m²`);
  const passed = jump.trace.terminals.left.passed.at(-1);
  assert.ok(Math.abs(passed / (I0 * t1) - 1) < 1e-9, `passed ${passed} vs I·t ${I0 * t1}`);
  // (the ramp passes I0·0.05 µs = 2e-6 C/m² less, which is 8.9 µV at 50 µs on any grid)
  const dV = solution(m, jump.state).terminals.left.V - solution(m, ramp.state).terminals.left.V;
  assert.ok(dV > 0 && dV < 1.2e-5, `V(0) after the jump less the ramp's: ${dV * 1e6} µV`);
});

test('stability on the fixture\'s rest finds its slowest modes whatever the grid: the contact box\'s rows, whose exact solution is 0, pass at the solution\'s scale', () => {
  // (On 21 nodes every shift-invert solve stalled at backward 1, the contact node's neutrality row
  // holding 1e-75 of dust against terms of its own size, and stability returned no modes at all; on
  // 9, 17 and 33 nodes elimination left an exact 0 there: the ports review's cable helper, finding 4.)
  const lead = (h) => {
    const m = compile(cable({ L: 0.008, h })), s = solve(m, null), st = stability(m, s.state, { modes: 2 });
    assert.ok(st.ok && st.modes.length === 2, `h ${h}: ${st.reason}`);
    return st.modes[0].lambda.re;
  };
  const a = lead(4e-4), b = lead(2.5e-4);
  assert.ok(a < 0 && Math.abs(a / b - 1) < 1e-3, `the salt's slowest mode along the axon, 21 against 33 nodes: ${a} vs ${b}`);
});

// The 4 cm cable on 51 nodes refused its list as "a cluster could not be split before a faster mode":
// its slowest mode, located to 1e-19, was dropped when inverse iteration's solve stalled at backward 1
// on A⁻'s rows (an immobile species' level the mode leaves alone, exact solution 0, holding
// elimination's dust); the verification's solves now take the search's floor at the solution's scale.
// The list, on 51 and 81 nodes, against a second route: k₀ + c/L² through the slowest modes at 8 mm
// and 2 cm (21 nodes each), which puts 4 cm at −7.07e-6 s⁻¹
test('the 4 cm cable on 51 and 81 nodes lists its slowest mode, which a stalled verification solve dropped', () => {
  const lead = (L, h) => {
    const m = compile(cable({ L, h })), s = solve(m, null), st = stability(m, s.state, { modes: 2 });
    assert.ok(st.ok && st.modes.length === 2, `L ${L}, h ${h}: ${st.reason}`);
    return st.modes[0].lambda.re;
  };
  const [a, b] = [lead(0.04, 8e-4), lead(0.04, 5e-4)];
  assert.ok(Math.abs(a / b - 1) < 1e-4, `51 against 81 nodes: ${a} vs ${b}`);
  const r8 = lead(0.008, 4e-4), r20 = lead(0.02, 1e-3), c = (r8 - r20) / (1 / 0.008 ** 2 - 1 / 0.02 ** 2), k0 = r20 - c / 0.02 ** 2;
  const predicted = k0 + c / 0.04 ** 2;
  assert.ok(Math.abs(a / predicted - 1) < 0.02, `4 cm: ${a} against k₀ + c/L² = ${predicted}`);
});

test('gates: their spelling, and what is refused by name', () => {
  const p = (o) => { const d = cable({ L: 0.008, h: 1e-3 }); d.ports[0] = { ...d.ports[0], ...o }; return d; };
  refuses(p({ capacitance: undefined }), /ports\[0\]\.gates: a gate follows the voltage across the port's capacitance/);
  refuses(p({ gates: { ...cable().ports[0].gates, q: cable().ports[0].gates.m } }), /ports\[0\]\.gates\.q: no link names it/);
  refuses(p({ bath: { c: { 'Na+': 0 } } }), /bath\.c\.Na\+ \(mol\/m³; a trace, not 0/);
  const noBath = p({ bath: undefined });
  refuses(noBath, /ports\[0\]\.species\.Na\+\.offset: give V_i − V \(V\); only the terminal species defaults/);
});
