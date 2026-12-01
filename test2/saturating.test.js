// A reversible two-state saturating law (constitutive.js saturating; definition.js saturatingOf):
// saturating: { vmax, K, vmaxReverse } at a face, a membrane, an electrode face and a port, in place
// of Butler–Volmer's k0. Haldane's reversible Michaelis–Menten,
//     r = (v_f·X − v_r·Y)/(1 + X + Y),  X = Π_reactants (c/K)^{|ν|},  v_f·X/(v_r·Y) = e^{a},
// so r·a ≥ 0 everywhere (zero only at a = 0), −v_r < r < v_f, and mass action where X, Y ≪ 1.
// 1.x's vmax and K were a one-sided law, r = vmax·Π(c/(c + K))^{|ν|}·(1 − e^{−a}): dissipative (r has
// a's sign) but unbounded on reverse drive (the Na⁺/K⁺ pump at ΔG_ATP 10 kJ/mol and V_m −400 mV ran
// backward at −9.48e3 mol/(m²·s), 1.9e10 × its vmax: neon-landing §Q2, rechecked in
// ~/.cache/driftlet-claude/2.0/stage4/floor-physics/x/pump.mjs), and its K independent sites', so
// its numbers aren't this law's and its spelling is refused by name (docs/migration.md). For one
// substrate of ν = −1 and v_r → ∞ the two coincide: on the uniporter below 1.x gave the same flux as
// this law at vmaxReverse 1e12 to 2.2e-16, at three states (x/dev1x.mjs there).
// Each check against a closed form: the law against Haldane's relation and its bounds; a uniporter
// between two baths against the reversible Michaelis–Menten rate in series with Fick's two
// resistors; the Na⁺/K⁺ pump on a closed cell against Mullins–Noda and its static head (which hold
// whatever the kinetics) and its rate against the law at the planes; a port's and an electrode's
// rate against the law at the node's state. And the probes (the second law, the derivatives).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';
import { saturating } from '../src2/constitutive.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { compile as compile2 } from '../src2/index.js';
import { describe } from '../src2/kit.js';
import { CELL, cell } from './face-reactions-fixtures.js';
import { thinCell } from './electrode-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const solved = (def, controls) => { const m = compile(def), s = solve(m, null, controls); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const clean = (m, what) => {
  assert.deepEqual(P.secondLaw(m, { samples: 16 }), [], `${what}: second law`);
  assert.deepEqual(P.derivatives(m, { samples: 4 }), [], `${what}: derivatives`);
  for (const [kind, v] of Object.entries(P.byKind(m, { samples: 4 }))) assert.deepEqual(v.violations, [], `${what}: ${kind}`);
};

test('the law: Haldane\'s relation at every state, r = 0 only at a = 0, −v_r < r < v_f, mass action where unsaturated; no overflow at any X or a', () => {
  // p = [v_f, v_r, ln X's constant, the exponents]: two reactants (ν −3, −2) and a product
  const vf = 2e-7, vr = 5e-8, L0 = Math.log(3), p = [vf, vr, L0, 3, 2, 0], slope = new Float64Array(4);
  const parts = (x) => {
    // (v_f·X − v_r·Y = v_f·X·(1 − e^{−a}), written so: the difference cancels near a = 0)
    const X = Math.exp(L0 + 3 * x[0] + 2 * x[1]), Y = (vf / vr) * X * Math.exp(-x[3]);
    return { X, Y, r: (vf * X * -Math.expm1(-x[3])) / (1 + X + Y) };
  };
  let n = 0;
  for (const a of [-40, -3, -0.4, -1e-9, 1e-9, 0.5, 4, 40]) {
    for (const z of [-5, -1, 0, 0.7, 3]) {
      const x = [z, 0.3 * z - 0.2, 1.1, a], r = saturating.value(p, x, slope), { X, Y, r: closed } = parts(x);
      near(r, closed, 1e-13, `a ${a}, ζ ${z}: the rate against (v_f·X − v_r·Y)/(1 + X + Y)`);
      // Haldane: the one-way fluxes v_f·X and v_r·Y in the ratio e^a, so the sign is a's
      near((vf * X) / (vr * Y), Math.exp(a), 1e-13, 'v_f·X/(v_r·Y) = e^a');
      assert.ok(r * a > 0 && r >= -vr && r <= vf * (X / (1 + X)), `a ${a}, ζ ${z}: r ${r} has a's sign and lies in (−v_r, v_f·X/(1 + X)) (either end itself where driven far enough to round to it)`);
      // the a-slope is positive (a dissipative channel's), the reactants' slopes r·e^{−ln X − s}·|ν|
      assert.ok(slope[3] > 0 && slope[2] === 0, `a ${a}: slopes ${[...slope]}`);
      n++;
    }
  }
  assert.equal(n, 40);
  assert.equal(saturating.value(p, [0.3, -1, 2, 0], slope), 0, 'zero at a = 0, whatever the concentrations');
  // unsaturated (X, Y ≪ 1): mass action, v_f·X·(1 − e^{−a})
  const lean = [-12, -12, 0, 2], { X } = parts(lean);
  near(saturating.value(p, lean, slope), vf * X * -Math.expm1(-2), 1e-12, 'mass action where X, Y ≪ 1');
  // its limits and its extremes: −v_r driven far back, v_f driven far forward and saturated, the true
  // (underflowing) rate where X is tiny; finite slopes everywhere
  for (const [x, want, what] of [[[800, 0, 0, -2000], -vr, 'reversed, saturated'], [[800, 0, 0, 2000], vf, 'forward, saturated'], [[-400, 0, 0, -2000], -vr, 'reversed, X tiny but X·e^{−a} huge'],
    [[-800, 0, 0, 2000], 0, 'forward, X underflows'], [[0, 0, 0, 1e-300], ((vf * 3) / (1 + 3 + (vf / vr) * 3)) * 1e-300, 'a near the least normal double']]) {
    const r = saturating.value(p, x, slope);
    assert.ok(Math.abs(r - want) <= 1e-12 * Math.abs(want) + 1e-320, `${what}: ${r} vs ${want}`);
    assert.ok([...slope].every(Number.isFinite), `${what}: slopes ${[...slope]}`);
  }
  // the slopes against central differences of the closed form, where it has digits to difference
  for (const x of [[0.2, -0.1, 0, 0.7], [-1, 0.5, 0, -2.5], [1.5, 1, 0, 6]]) {
    saturating.value(p, x, slope);
    for (let k = 0; k < 4; k++) {
      const h = 1e-6, up = [...x], dn = [...x];
      up[k] += h; dn[k] -= h;
      const fd = (parts(up).r - parts(dn).r) / (2 * h);
      assert.ok(Math.abs(slope[k] - fd) <= 1e-7 * (Math.abs(fd) + Math.abs(parts(x).r)), `∂r/∂x[${k}] at ${x}: ${slope[k]} vs ${fd}`);
    }
  }
});

// A uniporter S(left) = S(right) at a face between two baths held at c_L and c_R, each region
// diffusing to it (S blocked otherwise): the steady flux solves N = r(c_L − N·L/D, c_R + N·L/D), r the
// reversible Michaelis–Menten rate with K_S = K and, by Haldane (K_eq = 1), K_P = K·v_r/v_f.
const T = 298.15, RT = GAS_CONSTANT * T;
function uniporter({ cL = 2, cR = 0.5, D = 1e-9, L = 1e-5, vmax = 1e-6, vmaxReverse, K = 1, key = 'S(left)' } = {}) {
  return {
    T, species: [{ name: 'S', z: 0, cRef: 1 }],
    materials: { w: { epsr: 0, species: { S: { D, mu0: 0 } } } },
    regions: [{ name: 'a', material: 'w', length: L }, { name: 'b', material: 'w', length: L }],
    interfaces: { 'a|b': { species: { S: 'blocked' }, reactions: [{ equation: 'S(left) = S(right)', saturating: { vmax, K: { [key]: K }, ...(vmaxReverse !== undefined && { vmaxReverse }) } }] } },
    contacts: { left: { species: { S: { type: 'equilibrium', mu: RT * Math.log(cL) } } }, right: { species: { S: { type: 'equilibrium', mu: RT * Math.log(cR) } } } },
    grid: { hmin: L / 10, hmax: L / 10 },
  };
}
function inSeries({ cL = 2, cR = 0.5, D = 1e-9, L = 1e-5, vmax = 1e-6, vmaxReverse = vmax, K = 1 } = {}) {
  const KP = (K * vmaxReverse) / vmax, rate = (s, q) => (vmax * (s / K) - vmaxReverse * (q / KP)) / (1 + s / K + q / KP);
  let lo = -vmaxReverse, hi = vmax;
  for (let k = 0; k < 200; k++) { const N = 0.5 * (lo + hi); if (N - rate(cL - (N * L) / D, cR + (N * L) / D) > 0) hi = N; else lo = N; }
  return 0.5 * (lo + hi);
}

test('a uniporter between two baths: its flux is the reversible Michaelis–Menten rate in series with Fick\'s two resistors, forward, saturated and far reversed (toward −v_r)', () => {
  for (const o of [{}, { cL: 100, cR: 1e-3, K: 0.1 }, { cL: 0.01, cR: 50, vmaxReverse: 3e-7 }, { cL: 1e-3, cR: 1e4, vmaxReverse: 3e-7, D: 1e-6 }]) {
    const { m, sol } = solved(uniporter(o)), r = sol.faceReactions[0].rate, want = inSeries(o);
    near(r, want, 1e-9, `${JSON.stringify(o)}: the face's rate`);
    near(sol.flux?.S?.[1] ?? r, want, 1e-9, `${JSON.stringify(o)}: the flux through the region`);
    if (o.cR === 1e4) assert.ok(r < -0.99 * 3e-7 && r > -3e-7, `driven far back it saturates at −v_r: ${r}`);
    if (!o.cL) clean(m, 'uniporter');
  }
  // by the species' name where one reactant is that species, the same device
  const a = solved(uniporter({ key: 'S' })).sol.faceReactions[0].rate, b = solved(uniporter()).sol.faceReactions[0].rate;
  assert.equal(a, b);
  // the facade: its rate by name
  const r = compile2(uniporter()).solve();
  assert.ok(r.ok, r.reason);
  near(r.interfaces['a|b'].rates[0].rate, inSeries(), 1e-9, 'the facade\'s rate');
  // and describe() names its law (a contact with no terminal, neutral species alone, read as one: null >= 0)
  assert.match(describe(uniporter({ vmaxReverse: 3e-7 })), /reactions: S\(left\) = S\(right\) \(two-state, saturating at 1\.00e-6 forward and 3\.00e-7 backward mol\/\(m²·s\), K S\(left\) 1 mol\/m³\)/);
});

// The Na⁺/K⁺ pump (face-reactions.test.js's cell, its Butler–Volmer pump a two-state one here): 3 Na⁺
// out and 2 K⁺ in per ATP, X = (Na_in/K_Na)³·(K_out/K_K)². Mullins–Noda and the static head hold
// whatever the kinetics; its rate is the law at the planes' concentrations and the affinity there.
const pumpEq = '3 Na+(right) + 2 K+(left) + ATP = 3 Na+(left) + 2 K+(right) + ADP';
const pump = (dG = 50e3, vmax = 5e-7, K = { 'Na+': 25, 'K+': 1.5 }, vmaxReverse) => ({ equation: pumpEq, fixed: { ATP: dG, ADP: 0 }, saturating: { vmax, K, ...(vmaxReverse !== undefined && { vmaxReverse }) } });

test('a two-state Na⁺/K⁺ pump on a membrane, closed cell: Mullins–Noda, Cl⁻ at Nernst, the leaks balancing it, and its rate the law at the planes, below v_f', () => {
  const { T: Tc, OUT, REST: Pm } = CELL, RTc = GAS_CONSTANT * Tc, VT = RTc / F;
  const at = {};
  for (const resolved of [false, true]) {
    for (const vmax of [5e-7, 5e-6]) {
      const tag = `${resolved}:${vmax === 5e-7 ? 'slow' : 'fast'}`;
      const { m, sol } = solved(cell({ reactions: [pump(50e3, vmax)], resolved }));
      const inside = Object.fromEntries(['Na+', 'K+', 'Cl-'].map((s) => [s, sol.c[s].at(-1)])), Vm = sol.phi.at(-1) - sol.phi[0];
      near(Vm, VT * Math.log((1.5 * Pm['K+'] * OUT['K+'] + Pm['Na+'] * OUT['Na+']) / (1.5 * Pm['K+'] * inside['K+'] + Pm['Na+'] * inside['Na+'])), 1e-9, 'V_m against Mullins–Noda');
      near(Vm, -VT * Math.log(OUT['Cl-'] / inside['Cl-']), 1e-9, 'Cl⁻ at its Nernst potential');
      const { grid: g } = m.spec, gL = g.regionEnd[0], gR = g.regionStart[1];
      const plane = (side) => sol.faces.find((x) => x.kind === 'plane' && x.plane === side)?.value;
      const c = (s, gg, side) => sol.c[s][gg] * (resolved ? 1 : Math.exp(-(plane(side) - sol.phi[gg]) / VT));
      const a = (50e3 + 3 * (sol.mu['Na+'][gR] - sol.mu['Na+'][gL]) + 2 * (sol.mu['K+'][gL] - sol.mu['K+'][gR])) / RTc;
      const X = (c('Na+', gR, 'right') / 25) ** 3 * (c('K+', gL, 'left') / 1.5) ** 2, r = sol.faceReactions[0].rate;
      near(r, (vmax * X * -Math.expm1(-a)) / (1 + X + X * Math.exp(-a)), 1e-9, `${resolved ? 'resolved' : 'ε = 0'}, v_f ${vmax}: the pump's rate against the law`);
      assert.ok(r > 0 && r < vmax * (X / (1 + X)), `its rate ${r} below v_f·X/(1 + X)`);
      at[tag] = { K: inside['K+'], V: Vm };
      if (!resolved && vmax === 5e-7) clean(m, 'the two-state pump');
    }
    // a faster pump keeps the cell further from equilibrium
    assert.ok(at[`${resolved}:fast`].K > at[`${resolved}:slow`].K && at[`${resolved}:fast`].V < at[`${resolved}:slow`].V, JSON.stringify(at));
  }
});

test('the two-state pump with nothing leaking back stalls at its static head, 3Δμ̄_Na − 2Δμ̄_K = ΔG_ATP, its rate zero', () => {
  const { T: Tc, OUT } = CELL, RTc = GAS_CONSTANT * Tc;
  for (const dG of [40e3, 50e3]) {
    const { sol } = solved(cell({ P: {}, reactions: [pump(dG, 5e-7, { 'Na+': 25, 'K+': 1.5 }, 1e-7)] }));
    const i = Object.fromEntries(['Na+', 'K+'].map((s) => [s, sol.c[s].at(-1)])), Vm = sol.phi.at(-1) - sol.phi[0];
    const dmu = (s) => RTc * Math.log(i[s] / OUT[s]) + F * Vm;
    near(3 * -dmu('Na+') + 2 * dmu('K+'), dG, 1e-9, `ΔG ${dG}: the static head`);
    assert.ok(Math.abs(sol.faceReactions[0].rate) < 1e-20, `ΔG ${dG}: the stalled pump's rate ${sol.faceReactions[0].rate}`);
  }
});

// A port in a film of acid: 2 H⁺ + 2 e⁻ = H₂ on a two-state law (H⁺ its reactant, K 30 mol/m³; the
// electrons from the port's outside phase, at activity 1): each node's rate the law at its state.
function film({ V = -0.1, vmax = 1e-6, vmaxReverse } = {}) {
  const c = 100, cH2 = 1e-3, off = (z, x) => ((RT / F) / z) * Math.log(x / 1000);
  return {
    T, species: [{ name: 'H+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'H2', z: 0, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { 'H+': { D: 9.3e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 }, H2: { D: 4.5e-9, mu0: 0 } } } },
    regions: [{ name: 'film', material: 'water', length: 1e-6, c0: { 'H+': c, 'Cl-': c, H2: cH2 }, grid: { hmin: 1e-7, hmax: 1e-7 } }],
    contacts: { left: { terminal: 'Cl-', phi: 'bulk', species: { 'H+': { type: 'equilibrium', offset: off(1, c) }, 'Cl-': { type: 'equilibrium', offset: off(-1, c) }, H2: { type: 'equilibrium', mu: RT * Math.log(cH2 / 1000) } } }, right: {} },
    ports: [{ name: 'electrode', region: 'film', terminal: 'e-', area: 1e5, V,
      reactions: [{ equation: '2 H+ + 2 e- = H2', saturating: { vmax, K: { 'H+': 30 }, ...(vmaxReverse !== undefined && { vmaxReverse }) } }] }],
  };
}

test('a port\'s two-state reaction: each node\'s current is the law at its state (H⁺ against its K, the outside phase\'s electrons at activity 1), cathodic and anodic', () => {
  for (const [V, vmaxReverse] of [[-0.1, undefined], [0.05, 2e-7]]) {
    const def = film({ V, vmaxReverse }), { m, sol } = solved(def), port = sol.ports.find((p) => p.name === 'electrode') ?? sol.ports[0];
    const vr = vmaxReverse ?? 1e-6, A = 1e5;
    let checked = 0;
    const n = sol.x.length, box = (g) => ((g + 1 < n ? sol.x[g + 1] : sol.x[g]) - (g > 0 ? sol.x[g - 1] : sol.x[g])) / 2;
    port.x.forEach((x, k) => {
      const g = sol.x.indexOf(x), cH = sol.c['H+'][g];
      const a = (2 * sol.mu['H+'][g] + 2 * (-F * V) - sol.mu.H2[g]) / RT, X = (cH / 30) ** 2;
      const r = (1e-6 * X * -Math.expm1(-a)) / (1 + X + (1e-6 / vr) * X * Math.exp(-a));
      // its current into the device, per node (A/m²): −F times the electrons it takes from the
      // outside phase, 2r per area of electrode, A per volume over the node's box
      near(port.nodeCurrent[k], -2 * F * r * A * box(g), 1e-9, `V ${V}, node ${k}: the port's current against the law`);
      checked++;
    });
    assert.ok(checked > 3);
    if (V < 0) clean(m, 'a two-state port');
  }
});

// An electrode's face, its layer resolved (ε > 0): Fe³⁺ + e⁻ = Fe²⁺ on a two-state law at the edge
// node, Fe³⁺ against its K, the metal's electron at activity 1, the Fermi level in the affinity.
test('an electrode face\'s two-state reaction at its edge node: the rate is the law at the edge\'s Fe³⁺ and the affinity across the face, reduction and oxidation', () => {
  for (const V of [-0.15, 0.1]) {
    const def = thinCell(V);
    def.interfaces[0].reactions = [{ equation: 'Fe3+ + e- = Fe2+', saturating: { vmax: 1e-4, K: { 'Fe3+': 5 }, vmaxReverse: 3e-5 } }];
    const { m, sol } = solved(def), gL = m.spec.grid.regionEnd[0], gR = m.spec.grid.regionStart[1];
    const a = (sol.mu['Fe3+'][gR] + sol.mu['e-'][gL] - sol.mu['Fe2+'][gR]) / RT, X = sol.c['Fe3+'][gR] / 5;
    const r = sol.faceReactions.find((q) => q.face === 0).rate;
    near(r, (1e-4 * X * -Math.expm1(-a)) / (1 + X + (1e-4 / 3e-5) * X * Math.exp(-a)), 1e-9, `V ${V}: the face's rate against the law`);
    assert.ok(Math.sign(r) === Math.sign(-V) && r > -3e-5 && r < 1e-4, `V ${V}: ${r}, reducing below the counter electrode, oxidising above`);
    if (V < 0) clean(m, 'a two-state electrode');
  }
  // beside an analytic diffuse layer (its participants drawn across it) or on a face's sites: planned
  const d = thinCell(0);
  d.materials.water.epsr = 0;
  d.interfaces = d.interfaces.map((f) => ({ ...f, diffuse: { epsr: 78.4 } }));
  d.interfaces[0].reactions = [{ equation: 'Fe3+ + e- = Fe2+', saturating: { vmax: 1e-4, K: { 'Fe3+': 5 } } }];
  refuses(d, /a two-state law beside an analytic diffuse layer \(its participants drawn across it, draw\.js\) is planned \(2\.x\)/);
});

test('saturating kinetics: what is refused, by name (1.x\'s one-sided vmax and K among them)', () => {
  const face = (rx) => ({ ...uniporter(), interfaces: { 'a|b': { species: { S: 'blocked' }, reactions: [rx] } } });
  const eq = 'S(left) = S(right)';
  refuses(face({ equation: eq, vmax: 1e-6, K: { S: 1 } }), /reactions\[0\]\.vmax: 1\.x's vmax and K became saturating: \{ vmax, K, vmaxReverse \} in 2\.0, a reversible two-state law \(Haldane's\), bounded on reverse drive/);
  refuses(face({ equation: eq, saturating: { vmax: 1e-6, K: { S: 1 } }, k0: 1 }), /give k0 \(Butler–Volmer\), saturating \(a two-state law\) or srh \(SRH\), one of them/);
  refuses(face({ equation: eq, saturating: { vmax: 1e-6, K: {} } }), /saturating\.K\.S\(left\): give a half-saturation concentration \(mol\/m³\) for each reactant with a concentration \(S\(left\)\)/);
  refuses(face({ equation: eq, saturating: { vmax: 1e-6, K: { 'S(left)': 1, 'S(right)': 1 } } }), /saturating\.K\.S\(right\): not a reactant with a concentration \(S\(left\)\): 'S\(right\)' is a product/);
  refuses(face({ equation: eq, saturating: { vmax: 0, K: { S: 1 } } }), /saturating\.vmax \(mol\/\(m²·s\), the forward limit\) must be a positive number/);
  refuses(face({ equation: eq, saturating: { vmax: 1e-6, K: { S: 1 }, vmaxReverse: -1 } }), /saturating\.vmaxReverse/);
  refuses(face({ equation: eq, saturating: { vmax: 1e-6, K: { S: 1 }, Km: 1 } }), /saturating\.Km: not a field here/);
  refuses(face({ equation: eq, saturating: { vmax: 1e-6, K: { S: 1, 'S(left)': 1 } } }), /is given twice/);
  // a fixed participant takes no K (its saturation is vmax's)
  refuses(cell({ reactions: [{ ...pump(), saturating: { vmax: 1e-6, K: { 'Na+': 1, 'K+': 1, ATP: 1 } } }] }), /saturating\.K\.ATP: not a reactant with a concentration \(Na\+\(right\), K\+\(left\)\): 'ATP' is a product, a fixed participant/);
  // a port's on its sites, or taking a host's inserted species: planned
  const f = film();
  f.ports[0].surface = { Hads: { mu0: -7e4, capacity: 2e-5, theta0: 1e-6 } };
  f.ports[0].reactions = [{ equation: 'H+ + e- = Hads', saturating: { vmax: 1e-6, K: { 'H+': 1 } } }];
  refuses(f, /a two-state law on the port's sites is planned \(2\.x\)/);
});
