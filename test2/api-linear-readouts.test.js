// The release floor's linear readouts through the facade (Stage 4, after the Neon landing review):
// impedance's transadmittance (currents: every terminal's response to the excited one), stability's
// mode shapes (each mode's profile and left, in the result's own readouts) and branch's stability
// option (false: no marks, a curve at a fraction of the cost). Each against a second route: g_m
// against a difference of solves, reciprocity at equilibrium, a mode against the closed form of the
// discrete pencil, left·profile against 1 and 0 (biorthogonality) on every kind of store.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src2/index.js';
import { ohmic, semiconductor, hodgkinHuxley, bath, aqueous, metal } from '../src2/kit.js';
import { compile as compile2 } from '../src2/compile.js';
import { solve as solve2 } from '../src2/steady.js';
import { stability as stability2 } from '../src2/stability.js';
import { modeShapes } from '../src2/mode-shapes.js';
import { ownerOf, readoutsOf } from '../src2/api.js';
import { stateModel } from '../src2/carry.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { compileOperator } from '../src2/operator.js';
import { solution } from '../src2/readout.js';
import { FARADAY } from '../src2/constants.js';
import { axonDef, saltDef, saltL } from './api-fixtures.js';
import { tethered } from './surface-fixtures.js';
import { film } from './port-rest-fixtures.js';
import { bathCell } from './inner-fixtures.js';
import { saltCell } from './diffuse-fixtures.js';

const callError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'CallError', e.message); assert.match(e.message, re); return true; });

// Neon's three-terminal silicon BJT (neon-landing exp3_api_floor.mjs): emitter, base (a port holding
// h⁺), collector
const bjt = ({ Vb = 0.6, Vc = 1 } = {}) => compile({
  T: 300, library: [semiconductor('Si', { T: 300 })],
  regions: [
    { name: 'e', material: 'Si', length: units.nm(200), donors: units.perCm3(1e18) },
    { name: 'b', material: 'Si', length: units.nm(200), acceptors: units.perCm3(1e17) },
    { name: 'c', material: 'Si', length: units.nm(400), donors: units.perCm3(1e16) },
  ],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: Vc }) },
  ports: { base: { region: 'b', terminal: 'h+', species: { 'h+': 'equilibrium' }, V: Vb } },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: units.nm(2), hmax: units.nm(20) },
});

// Σ over every stored leaf of left·profile (complex): left's paths walked in profile
function pair(left, profile) {
  let re = 0, im = 0;
  const walk = (l, p) => {
    if (typeof l.re === 'number') { re += l.re * p.re - l.im * p.im; im += l.re * p.im + l.im * p.re; return; }
    if (ArrayBuffer.isView(l.re)) {
      for (let k = 0; k < l.re.length; k++) if (!Number.isNaN(l.re[k])) { re += l.re[k] * p.re[k] - l.im[k] * p.im[k]; im += l.re[k] * p.im[k] + l.im[k] * p.re[k]; }
      return;
    }
    for (const key of Object.keys(l)) if (key !== 'constrained') walk(l[key], p[key]);
  };
  walk(left, profile);
  return [re, im];
}
// each mode's left against every mode's profile: 1 on the diagonal, 0 off it
function biorthonormal(modes, what, tol = 1e-9) {
  assert.ok(modes.length >= 2, `${what}: two modes or more`);
  modes.forEach((a, i) => {
    assert.ok(a.left, `${what}: mode ${i} has a left`);
    modes.forEach((b, j) => {
      const [re, im] = pair(a.left, b.profile);
      assert.ok(Math.hypot(re - (i === j ? 1 : 0), im) < tol, `${what}: left ${i} · profile ${j} = ${re} + ${im}i`);
    });
  });
}

test('impedance: currents, each terminal\'s response to the excited one; g_m against a difference of solves', () => {
  const dev = bjt(), on = dev.solve();
  assert.equal(on.ok, true, on.reason);
  const z = dev.impedance({ from: on, terminal: 'base', f: [0, 1e3, 1e6] });
  assert.equal(z.ok, true, z.reason);
  assert.deepEqual(Object.keys(z.currents), dev.terminals);
  for (const t of dev.terminals) assert.ok(z.currents[t].re instanceof Float64Array && z.currents[t].re.length === 3, t);
  // (the excited terminal's own is Y)
  for (let q = 0; q < 3; q++) assert.equal(z.currents.base.re[q], z.Y.re[q]);
  // g_m = ∂I_c/∂V_b at DC, against central differences of two solves: their error falls as δ², so
  // 1e-5 V reads it to ~2e-8 (2.3e-4 at δ = 1 mV, 2.3e-6 at 0.1 mV: the derivative's, not noise)
  const d = 1e-5, up = dev.solve({ from: on, V: { base: 0.6 + d } }), dn = dev.solve({ from: on, V: { base: 0.6 - d } });
  const fd = (name) => (up.terminals[name].current - dn.terminals[name].current) / (2 * d);
  for (const name of dev.terminals) assert.ok(Math.abs(z.currents[name].re[0] / fd(name) - 1) < 1e-6, `${name}: ${z.currents[name].re[0]} against ${fd(name)}`);
  assert.ok(z.currents.right.re[0] > 1e6, `g_m ${z.currents.right.re[0]} S/m²: the transistor's (Neon: 2.9385e6)`);
  // Kirchhoff at DC: what comes in at one terminal leaves by the others
  const sum = dev.terminals.reduce((s, t) => s + z.currents[t].re[0], 0), scale = Math.max(...dev.terminals.map((t) => Math.abs(z.currents[t].re[0])));
  assert.ok(Math.abs(sum) < 1e-9 * scale, `Σ currents at DC ${sum} of ${scale}`);
});

test('impedance: currents are reciprocal at equilibrium (Onsager), and not under bias', () => {
  const ratio = (dev, from, f) => {
    const yb = dev.impedance({ from, terminal: 'base', f }), yr = dev.impedance({ from, terminal: 'right', f });
    assert.ok(yb.ok && yr.ok, yb.reason ?? yr.reason);
    return f.map((_, q) => [yb.currents.right.re[q], yb.currents.right.im[q], yr.currents.base.re[q], yr.currents.base.im[q]]);
  };
  const eq = bjt({ Vb: 0, Vc: 0 }), rest = eq.solve();
  for (const [a, b, c, d] of ratio(eq, rest, [0, 1e6, 1e9])) {
    assert.ok(Math.hypot(a - c, b - d) < 1e-6 * Math.hypot(a, b), `Y_cb ${a} + ${b}i against Y_bc ${c} + ${d}i`);
    assert.ok(Math.hypot(a, b) > 0, 'a coupling to compare');
  }
  // (biased, a transistor: forward g_m against the reverse coupling, orders apart)
  const dev = bjt(), on = dev.solve();
  const [[a, , c]] = ratio(dev, on, [0]);
  assert.ok(Math.abs(a / c) > 10, `biased: Y_cb ${a} against Y_bc ${c}`);
});

test('stability: a mode\'s profile is the discrete pencil\'s eigenvector (the salt\'s sine), its rate the closed form', () => {
  // KCl in a neutral electrolyte between a bath (x = 0) and a sealed end, on a uniform grid of h:
  // linearised about the uniform rest, the salt diffuses at D = 2D₊D₋/(D₊ + D₋), and the vertex
  // scheme's eigenvectors are sin(κx_j) exactly, κL = (2k−1)π/2 (the sealed end's half box holds it:
  // s_{N−1} = cos(κh)·s_N), with λ = −(2D/h²)(1 − cos κh): no grid error to allow for
  const dev = compile(saltDef()), rest = dev.solve();
  const st = dev.stability({ from: rest, modes: 2 });
  assert.equal(st.ok, true, st.reason);
  const { x } = rest, h = x[1] - x[0], Dp = 1.96e-9, Dm = 2.03e-9, D = (2 * Dp * Dm) / (Dp + Dm);
  assert.ok(x.every((v, j) => j === 0 || Math.abs(v - x[j - 1] - h) < 1e-12 * h), 'a uniform grid');
  st.modes.forEach((mode, k) => {
    const kappa = ((2 * k + 1) * Math.PI) / (2 * saltL), lambda = -((2 * D) / (h * h)) * (1 - Math.cos(kappa * h));
    assert.ok(Math.abs(mode.re / lambda - 1) < 1e-9 && mode.im === 0, `mode ${k}: λ ${mode.re} against ${lambda}`);
    for (const name of ['K+', 'Cl-']) {
      const c = mode.profile.c[name], s = Array.from(x, (v) => Math.sin(kappa * v));
      const a = c.re.reduce((t, v, j) => t + v * s[j], 0) / s.reduce((t, v) => t + v * v, 0);
      assert.ok(Math.abs(a) > 0, 'an amplitude');
      for (let j = 0; j < x.length; j++) assert.ok(Math.hypot(c.re[j] - a * s[j], c.im[j]) < 1e-9 * Math.abs(a), `mode ${k} ${name} at x[${j}]: ${c.re[j]} against ${a * s[j]}`);
    }
  });
  biorthonormal(st.modes, 'the salt');
  // (the left on a sealed salt: a perturbation by the profile itself excites the mode by 1, so its c
  // pairs with the profile's to 1; and the bath's node, held, reads 0)
  for (const m of st.modes) for (const name of ['K+', 'Cl-']) assert.equal(m.left.c[name].re[0], 0, 'the bath node is held');
});

test('stability: the HH axon\'s modes, gates and diffuse layers in the readouts, left·profile biorthonormal', () => {
  const dev = compile(axonDef()), rest = dev.solve();
  const st = dev.stability({ from: rest, modes: 3 });
  assert.equal(st.ok, true, st.reason);
  assert.deepEqual(st.warnings.filter((w) => w.code === 'stability.left'), []);
  const m = st.modes[0];
  assert.deepEqual(Object.keys(m.profile.interfaces['out|in'].gates), ['m', 'h', 'n']);
  assert.deepEqual(Object.keys(m.left.interfaces['out|in'].gates), ['m', 'h', 'n']);
  assert.ok(m.profile.interfaces['out|in'].diffuse.left.excess['K+'], 'a layer\'s excess is stored, and read');
  assert.equal(typeof m.profile.terminals.right.V.re, 'number');
  assert.deepEqual(m.profile.terminals.left.V, { re: 0, im: 0 }, 'the held bath');
  assert.notEqual(m.profile.terminals.right.V.re, 0, 'the current-held bath\'s voltage moves with the mode');
  // (most of the axon's slow modes is in its gates: the species' leaves alone pair far from 1)
  const gatesOnly = { interfaces: { 'out|in': { gates: m.left.interfaces['out|in'].gates } } };
  assert.ok(Math.abs(pair(gatesOnly, m.profile)[0] - 1) < 0.1, 'the leading mode is the gates\'');
  biorthonormal(st.modes, 'the axon');
});

test('stability: every kind of store a readout names pairs to 1 (excess, electrode charge, face and port θ, adsorbates, port gates)', () => {
  // (the readouts' pairing against the pencil's own, yᵀMx by the storage operator: the same to
  // rounding, and 1 on the diagonal; off it, what the modes' resolution leaves, the salt cell's two
  // modes 3 s⁻¹ apart at −2465 s⁻¹ reading 3.4e-7, stability.js's own)
  const internal = (spec, what) => {
    const model = compile2(spec), s = solve2(model, null);
    assert.ok(s.ok, `${what}: ${s.reason}`);
    const r = stability2(model, s.state, { modes: 2 });
    assert.ok(r.modes.length >= 2, `${what}: ${r.reason}`);
    const modes = r.modes.map((m) => modeShapes(model, m));
    for (const m of modes) assert.deepEqual(m.unmapped, [], what);
    const { n, sizes, stencils: { J, M } } = model.layout;
    const ws = evaluate(model, s.state.u, s.state.uLo, s.state.driveSample, workspace(model));
    const storage = compileOperator({ sizes, J, M }).storage().bind({ M: ws.coefM });
    r.modes.forEach((a, i) => r.modes.forEach((b, j) => {
      const amount = storage.apply(b.profile.slots, { re: new Float64Array(n), im: new Float64Array(n) }, b.profile.lo);
      let re = 0, im = 0;
      for (let k = 0; k < n; k++) {
        const yr = a.left.re[k] + a.left.lo.re[k], yi = a.left.im[k] + a.left.lo.im[k];
        re += yr * amount.re[k] - yi * amount.im[k]; im += yr * amount.im[k] + yi * amount.re[k];
      }
      const [pr, pi] = pair(modes[i].left, modes[j].profile);
      assert.ok(Math.hypot(pr - re, pi - im) < 1e-12, `${what}: left ${i} · profile ${j}: the readouts' ${pr} + ${pi}i, the pencil's ${re} + ${im}i`);
      if (i === j) assert.ok(Math.hypot(pr - 1, pi) < 1e-10, `${what}: left ${i} · profile ${i} = ${pr} + ${pi}i`);
      else assert.ok(Math.hypot(pr, pi) < 1e-6, `${what}: left ${i} · profile ${j} = ${pr} + ${pi}i`);
    }));
    return modes;
  };
  const leaves = (modes, path) => { let o = modes[0].left; for (const p of path) o = o?.[p]; return o; };
  const tm = internal(tethered(0.1), 'a tethered couple on gold');
  assert.ok(leaves(tm, ['interfaces', 'Au|acid', 'theta', 'Fc']) && leaves(tm, ['electrodes', 'Au|acid', 'charge']) && leaves(tm, ['interfaces', 'Au|acid', 'diffuse']), JSON.stringify(Object.keys(tm[0].left.interfaces)));
  const fm = internal(film({ surface: { Clads: { mu0: 0, capacity: 1e-5, theta0: 0.5 } }, reactions: [{ equation: 'Cl- = Clads + e-', k0: 1e-3, alpha: 0.5 }] }), 'a port\'s surface');
  assert.ok(Object.values(fm[0].left.ports).some((p) => p.theta?.Clads), 'a port\'s θ');
  const am = internal(bathCell(0.1, { ads: { species: 'Cl-', mu0: -6000, sites: 1e-6, g: 0, k: 1e-3 } }), 'an adsorbate');
  assert.ok(Object.values(am[0].left.interfaces).some((f) => Object.keys(f.adsorbates ?? {}).length), 'an adsorbate\'s θ');
  const sm = internal(saltCell(), 'a salt cell\'s analytic layers');
  // (its c against its levels, ideal ions: δc = c·(δμ − zFδφ)/RT at every node, the edge nodes beside
  // the layers too, where a face's excess books on the node's row)
  {
    const model = compile2(saltCell()), s = solve2(model, null), r = stability2(model, s.state, { modes: 1 }), c0 = solution(model, s.state).c;
    const { profile } = r.modes[0], RT = model.RT;
    for (const { name, z } of model.spec.species) {
      const c = profile.c[name];
      let worst = 0, edge = 0;
      for (let j = 0; j < c.re.length; j++) {
        if (Number.isNaN(c.re[j])) continue;
        const want = (c0[name][j] * (profile.mu[name].re[j] - z * FARADAY * profile.phi.re[j])) / RT;
        const err = Math.abs(c.re[j] - want) / Math.max(...Array.from(c.re, Math.abs).filter(Number.isFinite));
        if (err > worst) { worst = err; edge = j; }
      }
      assert.ok(worst < 1e-9, `${name}: δc against its levels off by ${worst} of its largest, at node ${edge}`);
    }
  }
  assert.ok(Object.values(sm[0].left.interfaces).some((f) => f.diffuse), 'a layer\'s excess');
});

// a platinum electrode in Fe³⁺/Fe²⁺ and KCl (api-migration.test.js's): at a held current on the metal, its
// carrier's balance at the face is folded into the terminal's row (layout.js terminalRows)
const electrode = () => compile({
  T: 298.15, library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
  interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 10 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 10e-9, hmax: 2e-6 },
});

// one HH patch on a port of a short axoplasm, sealed at one end, a bath at the other (saltatory.test.js's node, one of it)
function patch() {
  const T = 291.65, hh = hodgkinHuxley({ T }), VT = (8.314462618 * T) / 96485.33212;
  const IN = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 }, z = { 'Na+': 1, 'K+': 1, 'Cl-': -1 }, E = { 'Na+': 0.05, 'K+': -0.077, 'Cl-': -0.054387 };
  const offset = (s) => (VT / z[s]) * Math.log((IN[s] * Math.exp((z[s] * E[s]) / VT)) / 1000), a = 4e5, sp = (D) => ({ D, mu0: 0, cRef: 1000 });
  return compile({
    T, species: [['Na+', 1], ['K+', 1], ['Cl-', -1], ['A-', -1]].map(([name, zz]) => ({ name, z: zz })),
    materials: { axoplasm: { epsr: 0, species: { 'Na+': sp(1e-9), 'K+': sp(1e-9), 'Cl-': sp(1e-9), 'A-': sp(1e-11) } } },
    regions: [{ name: 'axon', material: 'axoplasm', length: 4e-6, c0: IN }],
    ports: { node: { region: 'axon', window: [0, 4e-6], V: 0, terminal: 'K+', area: a, capacitance: { C: 0.01, zeroCharge: 0 }, gates: hh.gates,
      species: { 'Na+': { type: 'conductance', G: 1200 * a, offset: offset('Na+'), gates: { m: 3, h: 1 } }, 'K+': { type: 'conductance', G: 360 * a, offset: offset('K+'), gates: { n: 4 } }, 'Cl-': { type: 'conductance', G: 3 * a, offset: offset('Cl-') } } } },
    contacts: { left: {}, right: bath(IN, { reference: 'phi', V: 0 }) }, grid: { hmin: 0.5e-6, hmax: 0.5e-6 },
  });
}

test('stability: a port\'s gates per node of its window, through the facade', () => {
  const dev = patch();
  const rest = dev.solve({ I: { node: 0 } });
  assert.equal(rest.ok, true, rest.reason);
  const st = dev.stability({ from: rest, modes: 3 });
  assert.equal(st.ok, true, st.reason);
  const g = st.modes[0].profile.ports.node.gates;
  assert.deepEqual(Object.keys(g), ['m', 'h', 'n']);
  assert.equal(g.m.re.length, rest.ports.node.gates.m.length, 'per node of the window, as r.ports.node.gates reads');
  biorthonormal(st.modes, 'the patch');
});

test('stability: a terminal held at its current stores its charge on its own row, read as its charge', () => {
  // (a silicon diode driven at a current: the right contact's V an unknown, its row the current,
  // storing the contact's charge, a Gauss readback, which no store holds)
  const dev = compile({
    T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: 2e-9, hmax: 40e-9 },
  });
  const on = dev.solve({ I: { right: 100 } });
  assert.equal(on.ok, true, on.reason);
  const st = dev.stability({ from: on, modes: 3 });
  assert.equal(st.ok, true, st.reason);
  const m = st.modes[0];
  assert.ok(m.profile.terminals.right.charge && m.left.terminals.right.charge, 'the held current\'s row, read');
  assert.equal(m.left.terminals.left, undefined, 'a terminal held at its voltage has no row');
  const only = { terminals: m.left.terminals };
  assert.ok(Math.hypot(...pair(only, m.profile)) > 1e-6, `the terminal's share ${pair(only, m.profile)}: there to be missed`);
  biorthonormal(st.modes, 'the diode at a current');
  // (the electrode at a held current: the metal's carrier balance folded into the terminal's row, its
  // share on the carrier's c at the face, the terminal's own charge none of it)
  const cell = electrode(), at = cell.solve({ I: { left: 1 } });
  assert.equal(at.ok, true, at.reason);
  const sc = cell.stability({ from: at, modes: 3 });
  assert.ok(stateModel(ownerOf(at).model, at.state).layout.terminalFold[0].length > 0, 'a folded row');
  biorthonormal(sc.modes, 'the electrode at a current');
});

// Each profile leaf against the readout it names, differenced along the mode: the state moved by
// ±ε·x (x the mode's slots, as stability.js normalised it), r.* read at each by readout.js and the
// facade's readoutsOf, (r(+ε) − r(−ε))/2ε. A leaf's d (the readout's amount over its store's) is the
// one thing biorthogonality can't see: a d scaled by k scales left by k and profile by 1/k.
function againstReadouts(model, state, mode, what, eps = 1e-5) {
  const { profile } = modeShapes(model, mode), x = mode.profile.slots, lo = mode.profile.lo;
  const read = (sgn) => {
    const r = readoutsOf(solution(model, { ...state, u: Float64Array.from(state.u, (v, i) => v + sgn * eps * (x.re[i] + lo.re[i])) }), (model.spec.ports ?? []).map((p) => p.name));
    return { ...r, electrodes: Object.fromEntries((r.electrodes ?? []).map((e) => [e.name, e])) };
  };
  const up = read(1), dn = read(-1), base = read(0);
  let leaves = 0;
  const walk = (p, a, b, o, path) => {
    if (typeof p.re === 'number' || ArrayBuffer.isView(p.re)) {
      const list = (v) => (typeof v === 'number' ? [v] : Array.from(v));
      const P = list(p.re), A = list(a), B = list(b), O = list(o);
      const scale = Math.max(...P.filter(Number.isFinite).map(Math.abs)), noise = Math.max(...O.filter(Number.isFinite).map(Math.abs)) * 1e-13 / eps;
      P.forEach((v, k) => {
        if (Number.isNaN(v)) return;
        const fd = (A[k] - B[k]) / (2 * eps);
        assert.ok(Math.abs(fd - v) <= 1e-6 * scale + noise, `${what}: profile.${path.join('.')}${P.length > 1 ? `[${k}]` : ''} ${v} against its readout's difference ${fd}`);
      });
      leaves++;
      return;
    }
    for (const k of Object.keys(p)) walk(p[k], a[k], b[k], o[k], [...path, k]);
  };
  walk(profile, up, dn, base, []);
  return leaves;
}

test('stability: each profile leaf is its readout\'s derivative along the mode', () => {
  const internal = (spec) => { const model = compile2(spec), s = solve2(model, null); return [model, s.state]; };
  const facade = (dev, ctl) => { const s = dev.solve(ctl); assert.ok(s.ok, s.reason); return [stateModel(ownerOf(s).model, s.state), s.state]; };
  for (const [what, [model, state]] of [
    ['tethered', internal(tethered(0.1))],
    ['film', internal(film({ surface: { Clads: { mu0: 0, capacity: 1e-5, theta0: 0.5 } }, reactions: [{ equation: 'Cl- = Clads + e-', k0: 1e-3, alpha: 0.5 }] }))],
    ['adsorbate', internal(bathCell(0.1, { ads: { species: 'Cl-', mu0: -6000, sites: 1e-6, g: 0, k: 1e-3 } }))],
    ['salt cell', internal(saltCell())],
    ['axon', facade(compile(axonDef()), {})],
    ['patch', facade(patch(), { I: { node: 0 } })],
    ['electrode', facade(electrode(), { I: { left: 1 } })],
  ]) {
    const r = stability2(model, state, { modes: 1 });
    assert.ok(r.modes.length, `${what}: ${r.reason}`);
    assert.ok(againstReadouts(model, state, r.modes[0], what) >= 5, what);
  }
});

test('stability: a store no readout names leaves left null, said, never a left that pairs short', () => {
  const dev = compile(axonDef()), rest = dev.solve();
  const st = dev.stability({ from: rest, modes: 2 });
  // (the model as stability.js sees it, one gate's store renamed past what mode-shapes.js reads)
  const m = stateModel(ownerOf(rest).model, rest.state), layout = { ...m.layout, stores: m.layout.stores.map((s) => (s.id === 'gate@0:0' ? { ...s, id: 'mystery@0' } : s)) };
  const raw = stability2(m, rest.state, { modes: 2 });
  const shapes = modeShapes({ ...m, layout }, raw.modes[0]);
  assert.deepEqual(shapes.unmapped, ['mystery@0']);
  assert.equal(shapes.left, null);
  assert.ok(st.modes[0].left, 'the device as it is has one');
});

test('branch: stability: false traces the curve without marks; numerics.stability is the call\'s own', () => {
  const dev = bjt(), on = dev.solve();
  const plain = dev.branch({ from: on, terminal: 'base', to: 0.7, stability: false });
  assert.equal(plain.ok, true, plain.reason);
  assert.ok(plain.points.length > 2 && plain.points.every((p) => p.stability === null && p.growing === null), 'no marks');
  assert.equal(plain.diagnostics.stability, 0);
  const marked = dev.branch({ from: on, terminal: 'base', to: 0.7 });
  assert.ok(marked.points.every((p) => p.stability !== null) && marked.diagnostics.stability >= marked.points.length, 'marks by default');
  // (the same curve: its end is the steady state at the end's drive, either way)
  const end = dev.solve({ from: on, V: { base: 0.7 } });
  for (const br of [plain, marked]) {
    const p = br.points.at(-1);
    assert.ok(Math.abs(p.V - 0.7) < 1e-12, `ends at ${p.V}`);
    assert.ok(Math.abs(p.terminals.right.current / end.terminals.right.current - 1) < 1e-8, `${p.terminals.right.current} against ${end.terminals.right.current}`);
  }
  callError(() => dev.branch({ from: on, terminal: 'base', to: 0.7, numerics: { stability: false } }), /^branch: numerics\.stability: stability is the call's own, at the top level \(branch\(\{ stability, … \}\)\)/);
  callError(() => dev.branch({ from: on, terminal: 'base', to: 0.7, stability: { modes: 2 } }), /^branch: stability is true .* or false .*, got an object/);
});
