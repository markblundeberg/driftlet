// An electrode's surface through a port's window (1.x's P4; definition.js portsOf, features.js port,
// adsorption.js sited, statistics.js's lattice): species on the electrode's sites, a Langmuir lattice
// at each node, storing Γ·dθ/dt per area of electrode. Closed forms in test/port-rest-fixtures.js.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile, SliceError } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { solution } from '../src/readout.js';
import { advance } from '../src/advance.js';
import { impedance } from '../src/impedance.js';
import { branch } from '../src/branch.js';
import { statStore, excessOf, KIND } from '../src/statistics.js';
import * as P from '../src/probe.js';
import { checkConsistency, checkScaledTwin } from './consistency.js';
import { film, her, herBare, volmerTafel, tafelTheta, laviron, LAV, drivers, RT, VT } from './port-rest-fixtures.js';
import { FARADAY as F } from '../src/constants.js';

const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const none = (v, what) => assert.ok(v.length === 0, `${what}: ${v.length} findings, e.g. ${JSON.stringify(v.slice(0, 3))}`);
const lines = (name) => readFileSync(new URL(`./fixtures/${name}`, import.meta.url), 'utf8').trim().split('\n').map(JSON.parse);
const solved = (def, controls) => { const m = compile(def), s = solve(m, null, controls); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const chloride = (o = {}) => film({ surface: { Clads: { mu0: 0, capacity: 1e-5, theta0: 0.5 } }, reactions: [{ equation: 'Cl- = Clads + e-', k0: 1e-3, alpha: 0.5 }], ...o });

test('a lattice store\'s change over a step, in closed form: against 60-digit differences, where after − before loses everything near saturation', () => {
  // (fixtures/lattice-change.json: mpmath's amount(x₀ + dx) − amount(x₀) at 60 digits, each case's
  // inputs; lattice-change.py writes it)
  for (const c of JSON.parse(readFileSync(new URL('./fixtures/lattice-change.json', import.meta.url), 'utf8'))) {
    const p = Float64Array.from(c.p), got = statStore.change(p, Float64Array.from(c.dx), NaN, NaN, Float64Array.from(c.x0));
    assert.ok(Math.abs(got - c.change) <= 1e-12 * Math.abs(c.change), `${c.label}: ${got} vs ${c.change}`);
  }
  assert.equal(KIND.lattice, 3);
});

test('the Langmuir isotherm against the electrode\'s potential, Cl⁻ = Cl_ads + e⁻: θ/θ₀ = (c/c_ref)·e^{(V − φ)/V_T}, its bare fraction to 1e-14 and beyond', () => {
  for (const V of [-0.3, -0.1, 0, 0.2, 0.5, 0.8, 1.2]) {
    const { sol } = solved(chloride({ V }));
    const p = sol.ports[0];
    p.x.forEach((x, j) => {
      const r = 0.1 * Math.exp((V - sol.phi[j]) / VT);
      // (θ₀ from 1/(1 + r): exact on any grid; read from the levels, it keeps its digits)
      assert.ok(Math.abs(p.theta.Clads[j] / (r / (1 + r)) - 1) < 1e-12 && Math.abs(p.bare[j] * (1 + r) - 1) < 1e-12, `V ${V}, node ${j}: θ ${p.theta.Clads[j]}, θ₀ ${p.bare[j]} vs ${1 / (1 + r)}`);
    });
  }
});

test('HER through an adsorbed intermediate: each node\'s coverage the Volmer–Heyrovsky steady state, its bare fraction from 0.1 to 5e-14, by solve and along a branch; 1.26 the same currents', () => {
  for (const mu0 of [-3e4, -7e4]) {
    for (const V of [0.2, 0, -0.2, -0.6]) {
      const { s, sol } = solved(her({ V, mu0 }));
      const p = sol.ports[0];
      p.x.forEach((x, j) => {
        const ref = herBare(Math.exp(sol.mu['H+'][j] / RT - sol.phi[j] / VT), Math.exp(sol.mu.H2[j] / RT), sol.phi[j] / VT, V / VT, mu0);
        assert.ok(Math.abs(p.bare[j] / ref.bare - 1) < 1e-11 && Math.abs(p.theta.Hads[j] / ref.theta - 1) < 1e-11, `μ° ${mu0}, V ${V}, node ${j}: θ₀ ${p.bare[j]} vs ${ref.bare}`);
      });
      // (1.x warned of a struggling solver below a bare fraction of ~1e-10; here Newton's count stays small)
      assert.ok(s.diagnostics.iterations <= 20, `μ° ${mu0}, V ${V}: ${s.diagnostics.iterations} iterations`);
    }
  }
  const { m, s } = solved(her({ V: 0.2, mu0: -7e4 }));
  const b = branch(m, s.state, { terminal: 'electrode', to: -0.6 });
  assert.ok(b.ok, b.reason);
  const end = solution(m, b.points.at(-1).state ?? b.state);
  assert.ok(end.ports[0].bare[3] < 1e-13, `θ₀ at −0.6 V: ${end.ports[0].bare[3]}`);
  for (const c of lines('ports-rest-126.ndjson').filter((q) => q.kind === 'surface')) {
    const I = solved(her(c.args)).sol.terminals.electrode.current;
    assert.ok(Math.abs(I / c.I - 1) < 1e-9, `${c.label}: ${I} vs 1.26's ${c.I}`);
  }
});

test('a chemical step on the surface, Tafel\'s 2 H_ads = H₂ beside Volmer: each node\'s coverage the Volmer–Tafel steady state, by solve and by advance', () => {
  // (Refused before, "nothing crosses from the port's outside phase …: a bulk reaction's", and a bulk
  // reaction can't name a surface species, so Volmer–Tafel couldn't be written: the ports review.)
  for (const k3 of [1e-5, 1e-8]) for (const V of [0.1, 0, -0.2, -0.4]) {
    const { sol } = solved(volmerTafel({ V, k3 }));
    const p = sol.ports[0];
    p.x.forEach((x, j) => {
      const th = tafelTheta(Math.exp(sol.mu['H+'][j] / RT - sol.phi[j] / VT), Math.exp(sol.mu.H2[j] / RT), sol.phi[j] / VT, V / VT, k3);
      assert.ok(Math.abs(p.theta.Hads[j] / th - 1) < 1e-10 && Math.abs(p.bare[j] / (1 - th) - 1) < 1e-10, `k₃ ${k3}, V ${V}, node ${j}: θ ${p.theta.Hads[j]} vs ${th}`);
    });
  }
  // advance from the cold start reaches the same coverage (the step holds no charge of its own)
  const m = compile(volmerTafel({ V: -0.2 })), a = advance(m, null, {}, { t1: 10 });
  assert.ok(a.ok, a.reason);
  const sol = solution(m, a.state), j = 4, th = tafelTheta(Math.exp(sol.mu['H+'][j] / RT - sol.phi[j] / VT), Math.exp(sol.mu.H2[j] / RT), sol.phi[j] / VT, -0.2 / VT);
  assert.ok(Math.abs(sol.ports[0].theta.Hads[j] / th - 1) < 1e-4, `advance: θ ${sol.ports[0].theta.Hads[j]} vs ${th}`);
  // spelled as a chemical step: no transfer coefficient; a port of chemical steps alone passes no current
  const alpha = volmerTafel(); alpha.ports[0].reactions[1].alpha = 0.5;
  refuses(alpha, /reactions\[1\]\.alpha: a chemical step .* has no transfer coefficient/);
  const alone = volmerTafel(); alone.ports[0].reactions = [{ equation: 'H2 = 2 Hads', k0: 1e-5 }];
  refuses(alone, /each is a chemical step .* passes no current: give it an electrochemical step .* or a capacitance/);
});

test('under a statistics model a port\'s reactions read their prefactor in concentrations, as a face\'s do: HER in Debye–Hückel HCl, each node against the Volmer–Heyrovsky steady state with c^{1−α}a^α; the surface lattice\'s excess is excessOf\'s', () => {
  // (ln γ ≈ −0.3 at 0.1 M: c and a differ by a third, so a prefactor read at the activity, or the
  // surface's at ζ = ln(θ/θ₀) instead of ln θ, misses by e^{0.3α} and more)
  for (const V of [0, -0.2]) {
    const def = her({ V, mu0: -3e4 });
    def.materials.water.statistics = [{ type: 'debye-huckel', species: ['H+', 'Cl-'], epsr: 78.3, a: 4e-10 }];
    const { m, sol } = solved(def), L = m.layout, ws = sol.workspace, p = sol.ports[0];
    let gamma = 0;
    p.x.forEach((x, j) => {
      const st = L.stores.find((q) => q.id === `amount@${j}:0`), cH = ws.amount[st.index] / (st.measure * 1000);
      const aH = Math.exp(sol.mu['H+'][j] / RT - sol.phi[j] / VT);
      gamma = Math.max(gamma, Math.abs(Math.log(aH / cH)));
      const ref = herBare(aH, Math.exp(sol.mu.H2[j] / RT), sol.phi[j] / VT, V / VT, -3e4, cH);
      assert.ok(Math.abs(p.bare[j] / ref.bare - 1) < 1e-10 && Math.abs(p.theta.Hads[j] / ref.theta - 1) < 1e-10, `V ${V}, node ${j}: θ₀ ${p.bare[j]} vs ${ref.bare}`);
      // (the coverage is insensitive here, both steps' prefactors scaling alike; the current isn't:
      // read at the activity it is γ^{−1/2} off)
      const I = -F * def.ports[0].area * m.spec.ports[0].nodes[j].w * ref.rate;
      assert.ok(Math.abs(p.nodeCurrent[j] / I - 1) < 1e-9, `V ${V}, node ${j}: I ${p.nodeCurrent[j]} vs ${I}`);
    });
    assert.ok(gamma > 0.1, `|ln γ| ${gamma}: the model in force`);
  }
  // the lattice's excess: ex = ζ − ln θ for each of its species, its amounts' own (θ₀ not small),
  // and the readout's bare fraction e^{−ex}
  const { m, s: rest, sol } = solved(laviron({ k0: 1e3, bare: 0.2, V: 0.01 })), L = m.layout, ws = sol.workspace;
  const M = Float64Array.from([KIND.lattice, 2, LAV.Gam, LAV.Gam, LAV.Gam]), dex = new Float64Array(2);
  for (let g = 0; g < 5; g++) {
    const z = [0, 1].map((s) => { const k = L.slotOf.get(`psurf@electrode:${s}:${g}`); return rest.state.u[k] + rest.state.uLo[k]; });
    const th = [0, 1].map((s) => { const st = L.stores.find((q) => q.id === `pcov@electrode:${s}:${g}`); return ws.amount[st.index] / (st.measure * LAV.Gam); });
    for (const a of [0, 1]) {
      const ex = excessOf(M, a, z, dex);
      assert.ok(Math.abs(ex - (z[a] - Math.log(th[a]))) < 1e-12, `node ${g}, species ${a}: excessOf ${ex} vs ζ − ln θ ${z[a] - Math.log(th[a])}`);
    }
    assert.ok(Math.abs(sol.ports[0].bare[g] / (1 - th[0] - th[1]) - 1) < 1e-12, `node ${g}: bare ${sol.ports[0].bare[g]} vs 1 − Σθ ${1 - th[0] - th[1]}`);
  }
});

// a linear sweep from rest at 0.3 V, sampled at n points: [E, θ_O/(1 − bare), i per area of electrode]
function sweep(def, { v = 0.1, V1, n, rtol = 1e-4 }) {
  const m = compile(def), V0 = 0.3, s = solve(m, null, { V: { electrode: V0 } }), per = LAV.a * LAV.L, out = [];
  assert.ok(s.ok, s.reason);
  let st = s.state;
  const t1 = (V0 - V1) / v;
  for (let j = 1; j <= n; j++) {
    const r = advance(m, st, (t) => ({ V: { electrode: V0 - v * t } }), { t0: (t1 * (j - 1)) / n, t1: (t1 * j) / n, rtol });
    assert.ok(r.ok, r.reason);
    st = r.state;
    const sol = solution(m, st);
    out.push([V0 - (v * t1 * j) / n, sol.ports[0].theta.O[1] / (1 - LAV.bare), sol.terminals.electrode.current / per]);
  }
  return { m, s, out, theta0: solution(m, s.state).ports[0].theta.O[1] / (1 - LAV.bare) };
}

test('a thin film\'s adsorbed couple swept: reversible, Nernstian coverage and F²vΓθ(1−θ)/RT (its peak at E°\'); irreversible, Laviron\'s wave; its low-frequency capacitance F²Γθ(1−θ)/RT, whose integral is FΓ', () => {
  const v = 0.1, Gt = LAV.Gam * (1 - LAV.bare), ip = (F * Gt * v) / VT;
  // reversible: k_s = k₀/Γ = 1e9 s⁻¹ against v/V_T = 4 s⁻¹ (its lag ~4e-9 of the wave)
  const rev = sweep(laviron({ k0: 1e3 }), { V1: -0.3, n: 6 });
  for (const [E, th, i] of rev.out) {
    const want = 1 / (1 + Math.exp(-E / VT));
    assert.ok(Math.abs(th - want) < 1e-6 && Math.abs(i + ip * want * (1 - want)) < 1e-4 * ip, `reversible at ${E}: θ ${th} vs ${want}, i ${i} vs ${-ip * want * (1 - want)}`);
  }
  assert.ok(rev.out.some(([E, , i]) => Math.abs(E) < 1e-12 && Math.abs(i / (-ip / 4) - 1) < 1e-4), 'the peak, −F²vΓ/4RT at E°\' = 0');
  // irreversible: k_s = 1e-3 s⁻¹, so αv/(V_T·k_s) ≈ 1950 and E_p = −0.389 V, where the back
  // reaction is e^{E_p/V_T}·… ~ 1e-7 of the forward
  const alpha = 0.5, ks = 1e-9 / LAV.Gam, irr = sweep(laviron({ k0: 1e-9, alpha }), { V1: -0.6, n: 9 });
  const kf = (E) => ks * Math.exp((-alpha * E) / VT);
  for (const [E, th, i] of irr.out) {
    const want = irr.theta0 * Math.exp(-(VT / (alpha * v)) * (kf(E) - kf(0.3)));
    assert.ok(Math.abs(th - want) < 3e-5 && Math.abs(i + F * Gt * kf(E) * want) < 1e-4 * ip, `irreversible at ${E}: θ ${th} vs ${want}, i ${i} vs ${-F * Gt * kf(E) * want}`);
  }
  // the peak itself, by its closed form: −FΓ·αv/(e·V_T) at E_p (the samples bracket it)
  const Ep = -(VT / alpha) * Math.log((alpha * v) / (VT * ks)), peak = -(F * Gt * alpha * v) / (VT * Math.E);
  assert.ok(irr.out.every(([, , i]) => i >= peak * (1 + 1e-4)) && Ep < -0.38 && Ep > -0.4, `E_p ${Ep}, i_p ${peak}`);
  // its charge against Γ: the adsorption pseudocapacitance, Y/(jω) as ω → 0, is F²Γθ(1−θ)/RT per area
  // of electrode, whose integral over E is FΓ (to 1e-6: ω 1e-3 against k_s 1e9, and θ(1 − θ)'s own).
  // (At a bare fraction of 1e-6: a lattice whose sites no reaction fills or frees holds θ₀ in the last
  // digits of the amounts its law sums, and steady's Newton can't resolve the sites' common level
  // below θ₀ ~ ε/stepTol ≈ 2e-8: at 1e-9 the solve at −0.05 V stalled, ROADMAP. The sweeps above
  // step it at 1e-9.)
  const bare = 1e-6, m = compile(laviron({ k0: 1e3, bare }));
  for (const E of [-0.05, 0, 0.03]) {
    const s = solve(m, null, { V: { electrode: E } }), z = impedance(m, s.state, { terminals: ['electrode'], omegas: [1e-3] });
    assert.ok(s.ok && z.ok);
    const th = 1 / (1 + Math.exp(-E / VT)), C = (F * F * LAV.Gam * (1 - bare) * th * (1 - th)) / RT;
    assert.ok(Math.abs(z.Y.im[0] / 1e-3 / (LAV.a * LAV.L) / C - 1) < 1e-6, `at ${E}: C ${z.Y.im[0] / 1e-3 / (LAV.a * LAV.L)} vs ${C}`);
  }
});

test('a surface through the probes and every driver (held at a current too), consistency, scaled twins, mirrored and reordered', () => {
  // (with its double layer: held at a current, a 10% step onto a surface at θ₀ 5.8e-7 and nothing
  // beside it to charge is projected in one solve, which stalled at its V, "Newton stalled at
  // V@electrode": the advance's refusal says to ramp it; with C it steps, docs/internals.md)
  const def = her({ V: -0.2, mu0: -3e4 }), m = compile(def);
  def.ports[0].capacitance = { C: 0.2, zeroCharge: 0 };
  none(P.derivatives(m), 'derivatives');
  none(P.electricalGauge(m), 'electrical gauge');
  none(P.storeSymmetry(m), 'store symmetry');
  // (a shift respecting both reactions: H⁺ + e⁻ fixed, as H_ads's own μ° is; H₂ = 2H⁺ + 2e⁻)
  none(P.chemicalGauge(def, [0.4, 0.1, 0, -0.4]), 'chemical gauge');
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) none(v.violations, kind);
  const r = drivers(def, { port: 'electrode', dV: 0.002, jumpT: 1e-3 });
  for (const k of ['solve', 'newton', 'impedance', 'advance', 'branch', 'heldSolve', 'heldImpedance', 'heldAdvance', 'heldBranch', 'heldCold', 'behindR']) assert.equal(r[k], 'ok', `${k}: ${r[k]}`);
  assert.match(r.stability, /^ok (stable|undecided)$/, r.stability);
  assert.ok(Math.abs(r.heldV - r.V) < 1e-9 && Math.abs(r.behindV - r.V) < 1e-9, `held at its current ${r.heldV}, behind R ${r.behindV}, vs ${r.V}`);
  // consistency on a window of one node, its surface a tenth bare (μ° 0): across the film each
  // node's coverage relaxes on its own, ten modes within 1e-4 of each other that no kick separates
  // (decay vs advance read −104.72 for −104.04 there), and near saturation the harness's kick, 1e-7
  // RT, moves an amount by θ₀·1e-7 of itself, below its own rounding (at θ₀ 5.8e-7 on one node it read
  // −103.83, where advance from a kick of 1e-5 decays at −104.0415, λ's, to 1e-6:
  // ports-rest/x/herC3.mjs); its scaled twins on the film
  const one = her({ V: -0.2, mu0: 0 }); Object.assign(one.ports[0], { from: 4.5e-7, to: 5.5e-7 });
  const m1 = compile(one), s = solve(m1, null), cc = checkConsistency(m1, s.state, { terminal: 'electrode' });
  assert.ok(cc.ok && cc.checks.filter((c) => c.pass === true).length >= 4, cc.checks.map((c) => `${c.name}: ${c.pass} ${c.note ?? ''}`).join('\n'));
  const tw = checkScaledTwin(def, { terminal: 'electrode' });
  assert.ok(tw.ok, tw.checks.filter((c) => !c.pass).map((c) => `${c.a} ${c.driver}: ${c.note}`).join('\n'));
  // the adsorbed couple at rest, mirrored and with its species listed backwards: one impedance
  const Z = (d) => { const mm = compile(d), ss = solve(mm, null, { V: { electrode: 0.01 } }); assert.ok(ss.ok, ss.reason); const z = impedance(mm, ss.state, { terminals: ['electrode'], omegas: [1, 1e4] }); assert.ok(z.ok, z.reason); return [0, 1].map((k) => [z.Y.re[k], z.Y.im[k]]); };
  const base = Z(laviron({ k0: 1e-6, bare: 1e-6 }));
  for (const [label, d] of [['mirrored', laviron({ k0: 1e-6, bare: 1e-6, mirrored: true })], ['reordered', laviron({ k0: 1e-6, bare: 1e-6, reversed: true })]]) {
    Z(d).forEach((y, k) => assert.ok(Math.hypot(y[0] - base[k][0], y[1] - base[k][1]) < 1e-10 * Math.hypot(...base[k]), `${label}: ${y} vs ${base[k]}`));
  }
});

test('surfaces: their spelling, and what is refused by name', () => {
  const p = (o) => { const d = chloride(); d.ports[0] = { ...d.ports[0], ...o }; return d; };
  refuses(p({ surface: { 'Na+': { mu0: 0, capacity: 1e-5 } } }), /surface\.Na\+: 'Na\+' is a species of the device/);
  refuses(p({ surface: { A: { mu0: 0, capacity: 1e-5 }, B: { mu0: 0, capacity: 2e-5 } } }), /its species share the electrode's sites, so give them one capacity/);
  refuses(p({ surface: { Clads: { mu0: 0, capacity: 1e-5, theta0: 0.6 }, B: { mu0: 0, capacity: 1e-5, theta0: 0.5 } } }), /the starting coverages \(theta0\) must sum to less than 1/);
  refuses(p({ surface: { Clads: { mu0: 0, capacity: 1e-5 }, B: { mu0: 0, capacity: 1e-5 } } }), /surface\.B: no reaction of the port makes or uses it/);
  refuses(p({ reactions: [{ equation: 'Cl- = Clads + e-', k0: 1, bare: 1 }] }), /bare must be true or false/);
  const noSurface = chloride(); delete noSurface.ports[0].surface;
  refuses(noSurface, /'Clads' is neither a species nor the port's surface species \(the device has [^)]*Cl-[^)]*\)\. .*give its μ in ports\[0\]\.reactions\[0\]\.fixed/); // (or it's a fixed participant's)
  const bare = film({ reactions: [{ equation: 'Cl- = e-', k0: 1, bare: true }] });
  refuses(bare, /a reaction needs bare sites only on an electrode with a surface/);
});
