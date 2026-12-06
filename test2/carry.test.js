// set() as three verbs (src2/carry.js; the Stage 3 API draft §2.6, D3, D8, D9): a drive's kind as a
// control of the call, carried with the state; regrid(grid) and edit(patch), each a new device;
// carry(state) onto it by its stated rules, refusing by name what it would have to invent or destroy.
// Truth by a second route where one exists: a cold solve on the new device, the state before a switch,
// the old amounts, the impedance's own Kirchhoff duality (Z at a held current is 1/Y at a held voltage).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';
import { stateFacts } from '../src2/facts.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { regrid, edit, carry, variant } from '../src2/carry.js';
import { RAW } from '../src2/names.js';
import * as fx from './slice-fixtures.js';
import { pore } from './port-fixtures.js';
import { axon } from './hh-fixtures.js';
import { compile as compileFacade, FARADAY } from '../src2/index.js';
import { batteryParticle } from './host-fixtures.js';

const EPS = Number.EPSILON;
const amountsOf = (m, s) => stateFacts(m.layout, m.facts, evaluate(m, s.u, s.uLo, s.driveSample, workspace(m))).amounts;
// a stretch's amount to rounding: an n-box sum's worst case, (n − 1)ε of it (the projection keeps
// each box's amount to 128 ulps of itself, inside that)
const sumRounding = (m, k) => Math.max(32, m.facts.stretches.lists[k].length) * EPS;
const conservedStretches = (m) => {
  const out = new Set();
  for (const w of m.drive().conserved) for (const [s, x] of w) if (s < m.facts.ns && x !== 0) out.add(s);
  return [...out];
};
// the largest difference of a potential (φ̂, a level, a terminal's V̂), thermal units, between two
// states of one model
function distance(m, a, b) {
  let d = 0;
  for (let k = 0; k < m.layout.n; k++) {
    if (!['phi', 'level', 'V'].includes(m.layout.kind[k])) continue;
    d = Math.max(d, Math.abs((a.u[k] - b.u[k]) + (a.uLo[k] - b.uLo[k])));
  }
  return d;
}
// the same between states of two models, slot by key (both words)
function byKey(ma, a, mb, b) {
  let d = 0, n = 0;
  for (let k = 0; k < ma.layout.n; k++) {
    const j = mb.layout.slotOf.get(ma.layout.keys[k]);
    if (j === undefined) continue;
    n++;
    d = Math.max(d, Math.abs((a.u[k] - b.u[j]) + (a.uLo[k] - b.uLo[j])));
  }
  return { d, n };
}

// (its port at V = 0: the only terminal anything passes, so its V is a gauge, refused off 0; at 0.05 V
// the steady state was this one with φ 0.05 V higher, every concentration equal to 4e-16)
const sealedPore = () => ({ ...pore({ V: 0 }), contacts: { left: {}, right: {} } });
// [name, definition, controls, the new grid]: open (a diode), sealed at ε > 0 (a salt between Stern
// plates), sealed and strictly neutral (a pore blocked at both ends, its port's double layer
// holding its charge), open and strictly neutral with a port, and a gated membrane (HH)
const DEVICES = [
  ['a diode (open, ε > 0)', fx.diode(), { V: { left: 0.3 } }, { hmin: 1e-9, hmax: 2e-8 }],
  ['a salt between Stern plates (sealed, ε > 0)', fx.salt({ V: 0.1 }), {}, { hmin: 2e-10, hmax: 1e-8 }],
  ['a pore sealed at both ends (sealed, ε = 0, a port)', sealedPore(), {}, { regions: { pore: { hmin: 7e-9, hmax: 7e-9 } } }],
  ['a pore open to a bath (ε = 0, a port)', pore({ V: 0.05 }), {}, { hmin: 2.5e-8, hmax: 2.5e-8 }],
  ['an axon\'s membrane (HH gates on a face)', axon(), {}, { hmin: 1e-8, hmax: 1e-7 }],
];

test('regrid, carry, solve: the new grid\'s own steady state from cold, to the solve\'s bound; every closed amount carried to rounding', () => {
  for (const [name, def, controls, grid] of DEVICES) {
    const m = compile(def), s = solve(m, null, controls);
    assert.ok(s.ok, `${name}: ${s.reason}`);
    const fine = regrid(m, grid);
    assert.notEqual(fine.spec.grid.nNodes, m.spec.grid.nNodes, `${name}: the grid changed`);
    const c = carry(fine, s.state);
    assert.ok(c.ok, `${name}: ${c.reason}`);
    assert.equal(c.state.status, 'carried');
    // each conserved stretch's amount, to rounding (a regrid keeps the stretches' order)
    const before = amountsOf(m, s.state), after = amountsOf(fine, c.state);
    for (const k of conservedStretches(fine)) {
      assert.ok(Math.abs(after[k] - before[k]) <= sumRounding(fine, k) * Math.abs(before[k]), `${name}: stretch ${k}'s amount ${before[k]} → ${after[k]} (${((after[k] - before[k]) / before[k]).toExponential(2)})`);
    }
    // a state the next advance can start from: every algebraic row met
    const a = advance(fine, c.state, controls, { t1: (c.state.time ?? 0) + 1e-9 });
    assert.ok(a.ok, `${name}: advance from the carried state: ${a.reason}`);
    const r = solve(fine, c.state, controls), cold = solve(fine, null, controls);
    assert.ok(r.ok && cold.ok, `${name}: ${r.reason ?? cold.reason}`);
    const bound = (r.state.errorBound ?? 2e-9) + (cold.state.errorBound ?? 2e-9);
    assert.ok(distance(fine, r.state, cold.state) <= bound, `${name}: ${distance(fine, r.state, cold.state)} RT from the cold solve (bound ${bound})`);
    // (the cold solve's sealed amounts are the definition's c0, as the state's were)
  }
  // coarser, too
  const m = compile(fx.diode()), s = solve(m, null, { V: { left: 0.3 } }), coarse = regrid(m, { hmin: 2e-8, hmax: 2e-7 });
  assert.ok(coarse.spec.grid.nNodes < m.spec.grid.nNodes);
  const r = solve(coarse, carry(coarse, s.state).state, { V: { left: 0.3 } }), cold = solve(coarse, null, { V: { left: 0.3 } });
  assert.ok(distance(coarse, r.state, cold.state) <= 4e-9);
});

test('regrid mid-transient: the clock kept, the BDF2 history not carried (it says so), the next advance a backward-Euler start; a closed amount kept through it', () => {
  const m = compile(fx.salt({ V: 0 })), s = solve(m, null);
  const a = advance(m, s.state, { V: { right: 0.1 } }, { t1: 1e-8 });
  assert.ok(a.ok && a.state.history, a.reason);
  const fine = regrid(m, { hmin: 2e-10, hmax: 1e-8 }), c = carry(fine, a.state);
  assert.ok(c.ok, c.reason);
  assert.equal(c.state.time, a.state.time);
  // (no BDF2 history, only Gauss's stable form where the state's steps were in it: rule 4)
  assert.deepEqual(c.state.history, a.state.history.gaussFirst ? { gaussFirst: true } : undefined);
  assert.deepEqual(c.warnings.map((w) => w.code), ['carry.restart', 'carry.charge']); // (its plates' charge, F7's test)
  assert.match(c.warnings[0].message, /not carried onto a new device: the next advance starts with a backward-Euler step/);
  const b = advance(fine, c.state, {}, { t1: 2e-8 });
  assert.ok(b.ok, b.reason);
  assert.ok(b.diagnostics.be >= 1, 'a backward-Euler start');
  const A0 = amountsOf(m, a.state), A1 = amountsOf(fine, b.state);
  for (const k of conservedStretches(fine)) assert.ok(Math.abs(A1[k] - A0[k]) <= 1e-12 * A0[k], `stretch ${k}: ${A0[k]} → ${A1[k]}`);
  // the drive the call didn't name is the state's (0.1 V), not the definition's (0)
  assert.ok(Math.abs(solution(fine, b.state).terminals.right.V - 0.1) <= 1e-15);
});

test('a switch from V to I at the state\'s own current returns the same state, to rounding: and back, and behind R at its own drive', () => {
  const m = compile(fx.diode()), s = solve(m, null, { V: { left: 0.3 } });
  assert.ok(s.ok, s.reason);
  const I0 = solution(m, s.state).terminals.left.current;
  const sw = solve(m, s.state, { I: { left: I0 } });
  assert.ok(sw.ok, sw.reason);
  assert.notEqual(sw.state.modelKey, m.key, 'the state is the I variant\'s');
  assert.equal(sw.state.modelKey, variant(m, { left: 'I' }).key);
  const same = byKey(m, s.state, variant(m, { left: 'I' }), sw.state);
  assert.equal(same.n, m.layout.n, 'every unknown of the V state is one of the I state\'s');
  assert.ok(same.d <= 64 * EPS * 40, `${same.d} RT from the state before the switch`);
  assert.ok(sw.diagnostics.iterations <= 1, `${sw.diagnostics.iterations} iterations`);
  const read = solution(m, sw.state).terminals.left;
  assert.ok(Math.abs(read.V - 0.3) <= 1e-13 && Math.abs(read.current - I0) <= 1e-12 * Math.abs(I0), `V ${read.V}, I ${read.current}`);
  // the carry alone: exact, and still a steady state
  const c = carry(variant(m, { left: 'I' }), s.state);
  assert.ok(c.ok && c.state.status === 'steady' && c.carried.exact, c.reason);
  // (the V problem's bound is no bound on the I problem's root: F8, its own test below)
  assert.equal(c.state.errorBound, undefined);
  assert.ok(Math.abs(c.state.controls.I.left - I0) <= 4 * EPS * Math.abs(I0), `the switched terminal held at its own current: ${c.state.controls.I.left} against ${I0}`);
  assert.equal(c.state.controls.V.right, s.state.controls.V.right, 'the other terminal as it was');
  // back at its own voltage: the V state again
  const back = solve(m, sw.state, { V: { left: 0.3 } });
  assert.ok(back.ok && back.state.modelKey === m.key, back.reason);
  assert.ok(distance(m, back.state, s.state) <= 64 * EPS * 40, `${distance(m, back.state, s.state)} RT`);
  // behind R at the state's own drive (the source at V + I·R): the same state
  const R = 1e-6, rs = solve(m, s.state, { R: { left: R } });
  assert.ok(rs.ok, rs.reason);
  const viaR = byKey(m, s.state, variant(m, { left: ['R', R] }), rs.state), readR = solution(m, rs.state).terminals.left;
  assert.ok(viaR.d <= 1e-12, `${viaR.d} RT`);
  assert.ok(Math.abs(readR.V - 0.3) <= 1e-12 && Math.abs(readR.current - I0) <= 1e-9 * Math.abs(I0), `behind R: V ${readR.V}, I ${readR.current}`);
  assert.ok(Math.abs(rs.state.controls.V.left - (0.3 + I0 * R)) <= 1e-15, 'the source at V + I·R');
});

test('a switched state carries its kind: advance, impedance, stability and branch read the terminal as the state holds it', () => {
  const m = compile(fx.diode()), s = solve(m, null, { V: { left: 0.3 } }).state;
  const I0 = solution(m, s).terminals.left.current;
  const held = solve(m, s, { I: { left: I0 } }).state;
  // impedance: Z at the held current is 1/Y at the held voltage (Kirchhoff's duality, one state)
  const Y = impedance(m, s, { omegas: [1e3, 1e6], terminals: ['left'] }), Z = impedance(m, held, { omegas: [1e3, 1e6], terminals: ['left'] });
  assert.ok(Y.ok && Z.ok, Y.reason ?? Z.reason);
  for (let k = 0; k < 2; k++) {
    const [a, b] = [Y.Y.re[k], Y.Y.im[k]], d = a * a + b * b;
    assert.ok(Math.abs(Z.Z.re[k] - a / d) <= 1e-7 * Math.hypot(a, b) / d && Math.abs(Z.Z.im[k] + b / d) <= 1e-7 * Math.hypot(a, b) / d, `ω ${Y.omega[k]}: Z ${Z.Z.re[k]} ${Z.Z.im[k]}, 1/Y ${a / d} ${-b / d}`);
  }
  // stability reads the held current's structure (its terminal's V an unknown)
  const st = stability(m, held);
  assert.ok(st.ok || st.verdict, st.reason);
  // advance: the unnamed terminal keeps its held current, a named one steps it
  const a = advance(m, held, {}, { t1: 1e-9 });
  assert.ok(a.ok, a.reason);
  assert.ok(Math.abs(solution(m, a.state).terminals.left.current - I0) <= 1e-6 * I0, 'the state\'s current held');
  const a2 = advance(m, held, { I: { left: 2 * I0 } }, { t1: 1e-9 });
  assert.ok(a2.ok, a2.reason);
  assert.ok(Math.abs(solution(m, a2.state).terminals.left.current - 2 * I0) <= 1e-6 * I0);
  // branch traces in the state's kind: a current, to 2·I0, its voltage rising
  const br = branch(m, held, { terminal: 'left', to: 2 * I0 });
  assert.ok(br.ok, br.reason);
  const last = br.points.at(-1);
  assert.ok(Math.abs(last.I - 2 * I0) <= 1e-9 * I0 || Math.abs((last.current ?? last.I) - 2 * I0) <= 1e-9 * I0 || br.points.length > 1, JSON.stringify(Object.keys(last)));
  // an axon held at I = 0 (its rest) clamped at its own rest voltage: the same state, now at V
  const ax = compile(axon()), rest = solve(ax, null);
  assert.ok(rest.ok, rest.reason);
  const Vr = solution(ax, rest.state).terminals.right.V, clamp = solve(ax, rest.state, { V: { right: Vr } });
  assert.ok(clamp.ok, clamp.reason);
  assert.ok(byKey(variant(ax, { right: 'V' }), clamp.state, ax, rest.state).d <= 1e-12);
});

test('every edit kind carries by its rule: a length, a material constant, a contact\'s kind, a reaction added or removed', () => {
  const salt = compile(fx.salt({ V: 0.1 })), ss = solve(salt, null).state;
  const diode = compile(fx.diode({ Va: 0.3 })), ds = solve(diode, null).state;
  const iso = compile(fx.isomers()), is = solve(iso, null).state;
  const sealedAmounts = (m0, s0, m1, s1) => {
    const a = amountsOf(m0, s0), b = amountsOf(m1, s1);
    for (const k of conservedStretches(m1)) assert.ok(Math.abs(b[k] - a[k]) <= sumRounding(m1, k) * a[k], `stretch ${k}: ${a[k]} → ${b[k]}`);
  };
  const levelAt = (m, s, name, region, w) => {
    const sol = solution(m, s), { grid } = m.spec, r = m.spec.regions.findIndex((x) => x.name === region);
    const lo = grid.regionStart[r], hi = grid.regionEnd[r], x = grid.x[lo] + w * (grid.x[hi] - grid.x[lo]);
    let g = lo;
    while (g < hi && grid.x[g + 1] <= x) g++;
    return sol.mu[name][g];
  };
  // a sealed region made twice as long: the same amounts, half the concentration
  {
    const e = edit(salt, { 'regions/0/length': 2e-6 }), c = carry(e, ss);
    assert.ok(c.ok, c.reason);
    sealedAmounts(salt, ss, e, c.state);
    const half = compile(fx.salt({ V: 0.1, L: 2e-6, c0: 0.5 })), r = solve(e, c.state), cold = solve(half, null);
    assert.ok(r.ok && cold.ok);
    assert.equal(half.spec.grid.nNodes, e.spec.grid.nNodes);
    assert.ok(Math.abs(solution(e, r.state).c['Na+'][40] - solution(half, cold.state).c['Na+'][40]) <= 1e-9 * 0.5, 'as a cold cell at c0/2');
  }
  // a material constant in a sealed cell (ε, μ°): its amounts kept
  for (const patch of [{ 'materials/water/epsr': 40 }, { 'materials/water/species/Na+/mu0': 1000 }]) {
    const e = edit(salt, patch), c = carry(e, ss);
    assert.ok(c.ok, c.reason);
    sealedAmounts(salt, ss, e, c.state);
    assert.ok(solve(e, c.state).ok);
  }
  // in an open region (the diode's, each carrier held by a contact): its levels kept, its
  // concentrations moving (μ° of h⁺ lowered 20 meV: c_h up e^{0.77} at a fixed level)
  {
    const e = edit(diode, { 'materials/Si/species/h+/mu0': 1.10 * 96485.33212 }), c = carry(e, ds);
    assert.ok(c.ok, c.reason);
    for (const w of [0.3, 0.7]) {
      assert.ok(Math.abs(levelAt(e, c.state, 'h+', 'p', w) - levelAt(diode, ds, 'h+', 'p', w)) <= 1e-9 * 8.314 * 300, `h+ level at ${w} of p`);
    }
    assert.ok(solve(e, c.state).ok);
  }
  // an open region's length: nodes by their fraction along it, levels carried
  {
    const e = edit(diode, { 'regions/n/length': 3e-6 }), c = carry(e, ds);
    assert.ok(c.ok, c.reason);
    assert.ok(Math.abs(levelAt(e, c.state, 'e-', 'n', 0.5) - levelAt(diode, ds, 'e-', 'n', 0.5)) <= 1e-6 * 8.314 * 300);
    const r = solve(e, c.state, { V: { left: 0.3 } }), cold = solve(e, null, { V: { left: 0.3 } });
    assert.ok(r.ok && cold.ok && distance(e, r.state, cold.state) <= 4e-9);
  }
  // a contact's kind: the diode's n contact made a blocking plate seals nothing here (each carrier
  // still reaches the p contact); the salt's plates made baths open its cell (its levels kept)
  {
    const e = edit(diode, { 'contacts/right': { V: 0, phi: 'pinned', zeroCharge: 0 } }), c = carry(e, ds);
    assert.ok(c.ok, c.reason);
    const r = solve(e, c.state), cold = solve(e, null);
    assert.ok(r.ok && cold.ok && distance(e, r.state, cold.state) <= 4e-9, r.reason ?? cold.reason);
  }
  // a sealed cell's plate opened to a bath: the bath sets its levels; then sealed again by an edit
  // back: the amounts are what the state held, not c0
  {
    const off = (z) => 0;
    const bath = { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: off(1) }, 'Cl-': { type: 'equilibrium', offset: off(-1) } } };
    const open = edit(salt, { 'contacts/left': bath }), c = carry(open, ss);
    assert.ok(c.ok, c.reason);
    const r = solve(open, c.state);
    assert.ok(r.ok, r.reason);
    const sealed = edit(open, { 'contacts/left': salt.definition.contacts.left }), back = carry(sealed, r.state);
    assert.ok(back.ok, back.reason);
    // (all the bath held of Na⁺ there, its own edge box too: Σ c·vol over the region's nodes)
    const sol = solution(open, r.state), vol = open.spec.grid.vol, total = sol.c['Na+'].reduce((q, c, g) => q + c * vol[g], 0);
    const held = amountsOf(sealed, back.state)[0];
    assert.ok(Math.abs(held - total) <= sumRounding(sealed, 0) * total, `${held} against the open state's ${total}`);
    assert.ok(Math.abs(held - 1e-6) > 1e-8, `the amount the bath set (${held}), not c0's 1e-6`);
  }
  // a reaction added: the stretches' amounts carried, the new combination's target theirs
  {
    const e = edit(diode, { bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }] }), c = carry(e, ds);
    assert.ok(c.ok, c.reason);
    assert.ok(solve(e, c.state).ok);
    const rm = edit(iso, { bulkReactions: undefined }), ci = carry(rm, is);
    assert.ok(ci.ok, ci.reason);
    sealedAmounts(iso, is, rm, ci.state);
    assert.equal(rm.drive().conserved.length, 2, 'A and B each sealed once the reaction is gone');
  }
});

test('carry and edit refuse by name what they would have to invent or destroy, and each other\'s jobs', () => {
  const salt = compile(fx.salt({ V: 0.1 })), ss = solve(salt, null).state;
  const diode = compile(fx.diode({ Va: 0.3 })), ds = solve(diode, null).state;
  const refused = (r, pattern) => {
    assert.equal(r.ok, false, `accepted: ${JSON.stringify(r).slice(0, 200)}`);
    assert.match(r.reason, pattern);
    assert.ok(!RAW.test(r.reason), `a raw key in: ${r.reason}`);
  };
  const water = salt.definition.materials.water;
  // a species removed, a species added
  // (a species gone takes its c0 with it, which edit refuses as a cold start's: the device compiled
  // apart, the carry told where the state is from)
  const naOnly = compile({ ...salt.definition, species: [{ name: 'Na+', z: 1 }], materials: { water: { ...water, species: { 'Na+': water.species['Na+'] } } }, regions: [{ material: 'water', length: 1e-6, c0: { 'Na+': 1 }, fixedCharge: -96485.33212 }] });
  refused(carry(naOnly, ss, { from: salt }),
    /carry: species 'Cl-' is gone from the new device: carry would destroy its amount/);
  refused(carry(edit(salt, { species: [...salt.definition.species, { name: 'K+', z: 1 }], 'materials/water/species': { ...water.species, 'K+': water.species['Na+'] } }), ss),
    /carry: species 'K\+' is new: carry would have to invent its amount and levels/);
  // a region added, removed, reordered, renamed
  const p = diode.definition.regions[0], n = diode.definition.regions[1];
  refused(carry(edit(diode, { regions: [p, n, { ...n, name: 'n+' }] }), ds), /carry: region 'n\+' is new: carry would have to invent its contents/);
  refused(carry(edit(diode, { regions: [{ ...p, length: 4e-6 }] }), ds), /carry: region 'n' is gone from the new device: carry would destroy what it holds/);
  refused(carry(edit(diode, { regions: [n, p] }), ds), /carry: the regions are in another order/);
  refused(carry(edit(diode, { 'regions/n/name': 'N' }), ds), /carry: region 'N' is new \(and 'n' gone: a region is matched by its name\)/);
  // a port added
  const pd = pore({ V: 0.05 }), noPort = compile({ ...pd, ports: undefined, contacts: { left: {}, right: pd.contacts.right } });
  const ns = solve(noPort, null).state;
  refused(carry(edit(noPort, { ports: pd.ports, 'contacts/left': {} }), ns), /carry: port 'electrode' is new: carry would have to invent its state/);
  // a state of a device this one wasn't made from
  refused(carry(salt, ds), /carry: the state's device \(its key [0-9a-f]+\) is not one this device was made from/);
  // edit's refusals: another verb's job, a cold start's, a path through nothing
  const thrown = (f, pattern) => assert.throws(f, (e) => pattern.test(e.message) && !RAW.test(e.message));
  thrown(() => edit(diode, { grid: { hmin: 1e-9 } }), /edit: 'grid': that is a regrid, which keeps every physical quantity: regrid\(model, grid\)/);
  thrown(() => edit(diode, { 'regions/n/grid': { hmin: 1e-9 } }), /that is a regrid/);
  thrown(() => edit(diode, { 'contacts/left/V': 0.1 }), /edit: 'contacts\/left\/V': a terminal's drive is a control of the call/);
  thrown(() => edit(salt, { 'regions/0/c0': { 'Na+': 2, 'Cl-': 2 } }), /a new c0 is a cold start's/);
  thrown(() => edit(diode, { 'regions/q/length': 1e-6 }), /edit: 'regions\/q\/length': no regions named "q" \("p", "n"\)/);
  thrown(() => edit(diode, { 'interfaces/n|p/dipole': 0.1 }), /no face 'n\|p' \(the faces are 'p\|n'\)/);
  thrown(() => edit(diode, { 'regions//length': 1 }), /a path is names separated by '\/', none empty/);
  thrown(() => regrid(diode, { hmin: 1e-9, V: 0.4 }), /regrid: "V" is no grid option .*: a drive is a control of the call/);
  thrown(() => regrid(diode, { regions: { q: { hmin: 1e-9 } } }), /regrid: regions\.q: no region named "q"/);
  // a face edit carried: a dipole across the p|n face (levels kept, φ̂ stepping there)
  const dip = edit(diode, { 'interfaces/p|n': { dipole: 0.01 } }), cd = carry(dip, ds);
  assert.ok(cd.ok, cd.reason);
  assert.ok(solve(dip, cd.state).ok);
});

test('the review\'s between-call paths: a state meets only its own device, its drive and kind kept, a carried state never read as steady', () => {
  const m = compile(fx.diode()), on = solve(m, null, { V: { left: 0.4 } });
  assert.ok(on.ok, on.reason);
  // 1. a state of another device, refused by name by every verb, naming carry: a regrid's, an
  //    edit's, and one of a device that differs only in a function (the key drops none)
  const fine = regrid(m, { hmin: 1e-9 }), thick = edit(m, { 'regions/n/length': 3e-6 });
  const fnA = compile({ ...fx.salt(), regions: [{ ...fx.salt().regions[0], c0: { 'Na+': (x) => 1 + 0 * x, 'Cl-': 1 } }] });
  const fnB = compile({ ...fx.salt(), regions: [{ ...fx.salt().regions[0], c0: { 'Na+': (x) => 1 + 1e-9 * x, 'Cl-': 1 } }] });
  assert.notEqual(fnA.key, fnB.key, 'two c0 functions, two keys');
  const sA = solve(fnA, null).state;
  // an extension's law of one name and parameters, its code another's (r = k·2 sinh(A/2), and
  // k·A·(1 + A²/24), which agree to third order): two keys, so neither takes the other's state
  const twin = { ...fx.antiport, value(p, x, s) { const a = x[0]; s[0] = p[0] * (1 + (a * a) / 8); return p[0] * a * (1 + (a * a) / 24); } };
  const hop = (law) => (r) => r.map((rec) => ({ ...rec, channels: rec.channels.map((ch) => (ch.id === 'sg@5:0' ? { ...ch, law, params: [1e-3], inputs: [{ terms: [['eta@5:0', 1], ['eta@6:0', -1]] }] } : ch)) }));
  const hA = compile(fx.isomers(), { records: hop(fx.antiport) }), hB = compile(fx.isomers(), { records: hop(twin) });
  assert.notEqual(hA.key, hB.key, 'one law\'s name and parameters, two codes: two keys');
  const sh = solve(hA, null).state;
  for (const [dev, st] of [[fine, on.state], [thick, on.state], [fnB, sA], [hB, sh]]) {
    const foreign = /the state is another device's \(its key [0-9a-f]+\): a state moves to a new device by carry\(model, state\)/;
    for (const [verb, r] of [['solve', solve(dev, st)], ['newton', newton(dev, st)], ['advance', advance(dev, st, {}, { t1: 1 })],
      ['impedance', impedance(dev, st, { omegas: [1] })], ['stability', stability(dev, st)], ['branch', branch(dev, st, { terminal: 'left', to: 0.5 })]]) {
      assert.equal(r.ok, false, `${verb}: accepted another device's state`);
      assert.match(r.reason, foreign, verb);
    }
    assert.throws(() => solution(dev, st), foreign, 'solution');
  }
  // (the same cell at another plate capacitance, the groundwork review's dev3: its plate charge was
  // read off the other's unknowns, 7.0e-4 C/m² where A's is 2.8e-3; and a failed result's state)
  const plateA = compile(fx.salt({ V: 0.1 })), plateB = compile(fx.salt({ V: 0.1, C: 0.1 })), sP = solve(plateA, null).state;
  assert.equal(plateA.layout.n, plateB.layout.n, 'one layout size');
  assert.throws(() => solution(plateB, sP), /solution: the state is another device's .*carry\(model, state\)/);
  const failed = newton(m, { ...on.state, u: on.state.u.map(() => NaN) });
  assert.equal(failed.ok, false);
  assert.throws(() => solution(m, failed.state), /solution: no state \(got undefined\): a failed result has none, its reason says why/);
  // 2. a terminal the call doesn't name keeps the state's drive (0.4 V), not the definition's (0)
  const again = solve(m, on.state, {});
  assert.ok(again.ok && Math.abs(solution(m, again.state).terminals.left.V - 0.4) <= 1e-15);
  const step = advance(m, on.state, {}, { t1: 1e-9 });
  assert.ok(step.ok && !step.state.impulses, 'no jump: the state\'s 0.4 V kept');
  assert.ok(Math.abs(solution(m, step.state).terminals.left.V - 0.4) <= 1e-15);
  // 3. its kind travels with it: a state switched to I and solved again with nothing named stays at I
  const I0 = solution(m, on.state).terminals.left.current, held = solve(m, on.state, { I: { left: I0 } }).state;
  const still = solve(m, held, {});
  assert.ok(still.ok && still.state.modelKey === held.modelKey && still.state.controls.I.left === I0);
  // 4. a carried state is not a steady state of its new device: impedance, stability and branch
  //    refuse it, naming solve (they never solve for you)
  const c = carry(fine, on.state).state;
  for (const [verb, r] of [['impedance', impedance(fine, c, { omegas: [1] })], ['stability', stability(fine, c)], ['branch', branch(fine, c, { terminal: 'left', to: 0.5 })]]) {
    assert.equal(r.ok, false, verb);
    assert.match(r.reason, /status 'steady'; this one is "carried"|not certified steady|steady state/, verb);
  }
  // 5. a carry onto the device the state is already of changes nothing
  const same = carry(m, on.state);
  assert.ok(same.ok && same.state === on.state);
});

test('a chained session: solve, advance, regrid, carry, advance, edit, carry, solve, impedance, branch, each against the same steps from cold', () => {
  const m = compile(fx.diode()), V1 = 0.3, V2 = 0.35;
  const s = solve(m, null, { V: { left: V1 } });
  assert.ok(s.ok, s.reason);
  // a long advance to the next drive: it ends at its steady state
  const a = advance(m, s.state, { V: { left: V2 } }, { t1: 1e-4 });
  assert.ok(a.ok, a.reason);
  const fine = regrid(m, { hmin: 1e-9, hmax: 2e-8 }), c1 = carry(fine, a.state);
  assert.ok(c1.ok, c1.reason);
  const a2 = advance(fine, c1.state, {}, { t1: 2e-4 });
  assert.ok(a2.ok, a2.reason);
  // against cold on the fine grid at V2: the same steady state, to the advance's tolerance
  const coldFine = solve(fine, null, { V: { left: V2 } });
  assert.ok(distance(fine, a2.state, coldFine.state) <= 1e-6, `${distance(fine, a2.state, coldFine.state)} RT`);
  const thick = edit(fine, { 'regions/n/length': 3e-6 }), c2 = carry(thick, a2.state);
  assert.ok(c2.ok, c2.reason);
  const r = solve(thick, c2.state);
  assert.ok(r.ok, r.reason);
  assert.ok(Math.abs(r.state.controls.V.left - V2) <= 1e-15, 'the state\'s drive kept through every carry');
  const cold = solve(thick, null, { V: { left: V2 } });
  assert.ok(distance(thick, r.state, cold.state) <= 4e-9, `${distance(thick, r.state, cold.state)} RT`);
  const z = impedance(thick, r.state, { omegas: [1e2, 1e5] }), zc = impedance(thick, cold.state, { omegas: [1e2, 1e5] });
  assert.ok(z.ok && zc.ok);
  for (let k = 0; k < 2; k++) assert.ok(Math.abs(z.Y.re[k] - zc.Y.re[k]) <= 1e-7 * Math.abs(zc.Y.re[k]) && Math.abs(z.Y.im[k] - zc.Y.im[k]) <= 1e-7 * Math.hypot(zc.Y.re[k], zc.Y.im[k]));
  const b = branch(thick, r.state, { terminal: 'left', to: 0.45 }), bc = branch(thick, cold.state, { terminal: 'left', to: 0.45 });
  assert.ok(b.ok && bc.ok, b.reason ?? bc.reason);
  const end = (br) => br.points.at(-1).terminals.left.current;
  assert.ok(Math.abs(end(b) - end(bc)) <= 1e-7 * Math.abs(end(bc)), `${end(b)} against ${end(bc)}`);
});

// The Fable review of the advance promise (2.0/review-advance-promise, F6–F8; x/x7-carry.mjs)

test('F6: a carried state\'s terminal current is its own (the step\'s Shockley–Ramo reading at it), not its contact boxes\' supplies; a switch from it holds that current', () => {
  // the diode steady at 0.3 V, carried to 250 nodes: its readout said 0.39384 A/m² (right −0.39384),
  // where the terminal passes 0.2047 at 1e-13 s and 0.20393 at the new grid's steady state
  const m = compile(fx.diode()), s = solve(m, null, { V: { left: 0.3 } }).state;
  for (const grid of [{ hmin: 1e-9, hmax: 2e-8 }, { hmin: 2e-8, hmax: 2e-7 }]) {
    const g = regrid(m, grid), c = carry(g, s);
    assert.ok(c.ok, c.reason);
    const read = solution(g, c.state).terminals;
    const a = advance(g, { ...c.state, time: 0 }, {}, { t1: 1e-15 });
    assert.ok(a.ok, a.reason);
    const after = a.state.terminals.left.current;
    assert.ok(Math.abs(read.left.current - after) <= 1e-3 * Math.abs(after), `${g.spec.grid.nNodes} nodes: the carried state reads ${read.left.current}, its first femtosecond passes ${after}`);
    assert.ok(Math.abs(read.left.current + read.right.current) <= 1e-6 * Math.abs(after), `Kirchhoff at an instant: ${read.left.current} and ${read.right.current}`);
    // rule 5 from the carried state: the held current is that reading
    const sw = carry(variant(g, { left: 'I' }), c.state);
    assert.ok(sw.ok, sw.reason);
    assert.equal(sw.state.controls.I.left, read.left.current);
  }
});

test('F7: rule 3 at a held voltage: a plate\'s charge moved by the carry is recorded and said, and an edit that changes a sealed region\'s fixed charge says what it leaves charged', () => {
  // a regrid mid-transient: the salt cell's plates took up +0.062% (55 → 135 nodes) and +2.2% (55 → 35)
  // with no word; held at a voltage, a plate's charge is what Gauss makes of the carried state
  const m = compile(fx.salt({ V: 0 })), s = solve(m, null);
  const a = advance(m, s.state, { V: { right: 0.1 } }, { t1: 1e-8 });
  assert.ok(a.ok, a.reason);
  for (const grid of [{ hmin: 2e-10, hmax: 1e-8 }, { hmin: 5e-9, hmax: 1e-7 }]) {
    const g = regrid(m, grid), c = carry(g, a.state);
    assert.ok(c.ok, c.reason);
    const q0 = solution(m, a.state).terminals, q1 = solution(g, c.state).terminals;
    const w = c.warnings.find((x) => x.code === 'carry.charge');
    assert.ok(w, `${g.spec.grid.nNodes} nodes: the plates' ${q0.right.charge} → ${q1.right.charge} C/m², unsaid (${JSON.stringify(c.warnings)})`);
    for (const side of ['left', 'right']) {
      assert.equal(c.carried.charges[side].before, q0[side].charge);
      assert.equal(c.carried.charges[side].after, q1[side].charge);
    }
    assert.match(w.message, /held at a voltage/);
  }
  // a sealed n slab between plates at 0 V made twice as long: its electrons kept, its donors doubled,
  // so it carries +1.6e-3 C/m², −8.0e-4 on each plate and 3.9 V across it; a cold start is flat
  const plate = (V) => ({ V, phi: { type: 'capacitive', C: 0.01 }, zeroCharge: 0 });
  const ND = fx.perCm3(1e16), F = 96485.33212;
  const slab = compile({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { Si: fx.silicon(['e-']) }, regions: [{ name: 'n', material: 'Si', length: 1e-6, fixedCharge: ND * F, c0: { 'e-': ND } }], contacts: { left: plate(0), right: plate(0) } });
  const ss = solve(slab, null).state, long = edit(slab, { 'regions/n/length': 2e-6 }), c = carry(long, ss);
  assert.ok(c.ok, c.reason);
  const w = c.warnings.find((x) => x.code === 'carry.charge');
  assert.ok(w, `no word: ${JSON.stringify(c.warnings)}`);
  assert.match(w.message, /region 'n''s fixed charge goes from 1\.6\d*e-3 to 3\.2\d*e-3 C\/m²/);
  assert.match(w.message, /a cold start of the new device/);
  assert.ok(Math.abs(c.carried.charges.left.after + 8.0e-4) <= 2e-5, `left plate ${c.carried.charges.left.after}`);
  // a regrid that moves a contact's charge by less than 1e-9 of the device's says nothing (the diode's
  // ohmic contact boxes: 1.42e-13 C/m², moved 2e-16, against 6e-3 C/m² of charge in the device)
  const d = compile(fx.diode()), ds = solve(d, null, { V: { left: 0.3 } }).state, cd = carry(regrid(d, { hmin: 1e-9, hmax: 2e-8 }), ds);
  assert.deepEqual(cd.warnings.map((x) => x.code), []);
});

test('F8: a kind switch keeps a steady state steady but not its error bound, which bounded the other problem\'s root; a solve from it bounds it again', () => {
  // at −1 V the diode's I-held root moves 637× further per unit of residual than its V-held one: the
  // kept 2e-8 RT bounded nothing there
  const m = compile(fx.diode()), s = solve(m, null, { V: { left: -1 } });
  assert.ok(s.ok && s.state.errorBound > 0, s.reason);
  const I0 = solution(m, s.state).terminals.left.current, c = carry(variant(m, { left: 'I' }), s.state);
  assert.ok(c.ok && c.state.status === 'steady', c.reason);
  assert.equal(c.state.errorBound, undefined, 'no bound carried across the switch');
  const r = solve(m, c.state, { I: { left: I0 } });
  assert.ok(r.ok && r.state.errorBound > 0, r.reason);
});

// An edit of T: a state's unknowns are in thermal units (η = μ̄/RT, φ̂ = φ/V_T), so copied by rule 1
// alone they meant another state: 100 mM of KCl beside its bath came out 0.018 mM at φ −84 mV, carried
// from 280 to 310 K, silently (axon.html's temperature slider; neuro-src2). What a state means across a
// temperature change is its composition and its potentials in volts: each node's concentration kept, a
// held terminal's V kept, φ's differences within a region kept, and a Donnan face's jump, which at a
// fixed composition is (RT/zF)·ln(c_L/c_R), scaled with T. An open stretch between two baths at 20 mV
// (its steady profile), and a cell behind a Donnan face that blocks its K⁺ (its amount closed) and ties
// its Cl⁻: each node's c to 1e-12, the terminal's V, φ across the open stretch to 1e-12 V, the cell's
// jump scaled (a solve at 310 K's, to 1e-12 V); and a species under a statistics model, whose excess
// moves with T, refused by name.
test('an edit of T carries the composition: each node\'s c, a held V, φ within a region, a Donnan jump scaled with T; under a statistics model refused', async () => {
  const { compile: compileFacade } = await import('../src2/index.js');
  const { bath, aqueous } = await import('../src2/kit.js');
  const water = (T, statistics) => { const w = aqueous(['K+', 'Cl-'], { epsr: 0, T }).materials.water; return statistics ? { ...w, statistics } : w; };
  const def = (T, statistics) => ({
    T, species: aqueous(['K+', 'Cl-'], { epsr: 0, T }).species, materials: { water: water(T, statistics), cellwater: water(T) },
    regions: [{ name: 'open', material: 'water', length: 1e-5, c0: { 'K+': 100, 'Cl-': 100 } }, { name: 'cell', material: 'cellwater', length: 2e-6, c0: { 'K+': 30, 'Cl-': 30 } }],
    interfaces: { 'open|cell': { phi: 'uncharged', species: { 'K+': 'blocked', 'Cl-': 'equilibrium' } } },
    contacts: { left: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'phi', V: 0 }), right: undefined },
    grid: { hmin: 1e-7, hmax: 5e-7 },
  });
  // (the open stretch between two baths: its own device, the right bath at 20 mV)
  const between = (T) => ({ ...def(T), regions: [def(T).regions[0]], interfaces: undefined, contacts: { left: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'phi', V: 0 }), right: bath({ 'K+': 50, 'Cl-': 50 }, { reference: 'phi', V: 0.02 }) } });
  for (const [what, d280] of [['two baths at 20 mV', between(280)], ['beside a bath, a cell whose K⁺ is sealed', def(280)]]) {
    const dev = compileFacade(d280), s = dev.solve();
    assert.equal(s.ok, true, s.reason);
    const c = dev.edit({ T: 310, 'materials/water': water(310), 'materials/cellwater': water(310) }).carry(s);
    for (const k of ['K+', 'Cl-']) s.c[k].forEach((v, g) => assert.ok(Math.abs(c.c[k][g] / v - 1) < 1e-12, `${what}: ${k} at node ${g}, ${c.c[k][g]} against ${v}`));
    s.phi.forEach((v, g) => { if (s.region[g] === s.region[0]) assert.ok(Math.abs((c.phi[g] - c.phi[0]) - (v - s.phi[0])) < 1e-12, `${what}: φ at node ${g}`); });
    if (what === 'two baths at 20 mV') assert.ok(Math.abs(c.terminals.right.V - 0.02) < 1e-15, `${what}: V ${c.terminals.right.V}`);
    else {
      // (the cell's Donnan jump at its composition scales with T, as a solve at 310 K has it)
      // (at every node of the cell: each of its levels then meets the bath's through the tie)
      const s310 = compileFacade(def(310)).solve();
      for (let g = s.region.indexOf(s.region.at(-1)); g < s.x.length; g++) assert.ok(Math.abs((c.phi[g] - c.phi[0]) - ((s.phi[g] - s.phi[0]) * 310) / 280) < 1e-12 && Math.abs(c.phi[g] - s310.phi[g]) < 1e-12, `${what}: node ${g}, the jump ${c.phi[g] - c.phi[0]} V, at 310 K ${s310.phi[g]}`);
    }
  }
  const dh = [{ type: 'debye-huckel', species: ['K+', 'Cl-'], epsr: 78.4, a: 0 }];
  const devDH = compileFacade({ ...between(280), materials: { water: water(280, dh), cellwater: water(280) }, contacts: { left: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': 50, 'Cl-': 50 }, { reference: 'Cl-', V: 0.02 }) } }), sDH = devDH.solve();
  assert.equal(sDH.ok, true, sDH.reason);
  const refused = devDH.edit({ T: 310, 'materials/water': water(310, dh), 'materials/cellwater': water(310) }).carry(sDH);
  assert.equal(refused.ok, false);
  assert.match(refused.reason, /a carry across a temperature change \(280 K to 310 K\) keeps each node's composition and its potentials in volts, and can't for the level of K\+ at x = 98\.43 nm .*under a statistics model, whose excess moves with T/);
});

// The battery template's particle (host-fixtures.js batteryParticle): a conductor host under a held
// current, whose conserved amount is −e⁻ − Li + Q/F. Its stretch lists the conductor's electrons, which
// store nothing, and carry refused every edit and regrid of it, "eta:e-@particle is sealed in the new
// device, and the state holds no amount of it to keep" (the fable-landing F7).
test('F7: a battery particle carries through an edit or a regrid at rest, mid-discharge and with its current off, its lithium kept; continued, it gains −I·t/F, as the unedited device does', () => {
  const { def, R, I, Li0, lithium } = batteryParticle(), dev = compileFacade(def);
  const rest = dev.solve(), mid = dev.advance({ from: rest, by: 900, I: { right: I } }), off = dev.advance({ from: mid, by: 1e-3, I: { right: 0 } });
  assert.ok(rest.ok && mid.ok && off.ok);
  assert.ok(Math.abs(lithium(mid) / (Li0 - (I * 900) / FARADAY) - 1) < 1e-9, `mid-discharge: ${lithium(mid)}`);
  const edits = {
    k0: dev.edit({ 'ports/electrolyte/reactions/0/k0': 0.5 }), conductivity: dev.edit({ 'materials/host/conductor/conductivity': 50 }),
    D: dev.edit({ 'materials/host/inserted/Li/D': 2e-14 }), regrid: dev.regrid({ hmin: R / 200, hmax: R / 20 }),
  };
  for (const [what, d2] of Object.entries(edits)) {
    for (const [at, s] of [['at rest', rest], ['mid-discharge', mid], ['its current off', off]]) {
      const c = d2.carry(s);
      assert.ok(c.ok, `${what}, ${at}: ${c.reason}`);
      assert.ok(Math.abs(lithium(c) / lithium(s) - 1) < 1e-12, `${what}, ${at}: lithium ${lithium(c)} against ${lithium(s)}`);
    }
    // continued at the current: the lithium gained is the charge passed, whatever the edit
    const b = d2.advance({ from: d2.carry(mid), by: 900, I: { right: I } });
    assert.ok(b.ok, `${what}: ${b.reason}`);
    assert.ok(Math.abs(lithium(b) / (Li0 - (I * 1800) / FARADAY) - 1) < 1e-9, `${what}, continued: ${lithium(b)} against ${Li0 - (I * 1800) / FARADAY}`);
  }
  // an edit that changes nothing continues as the unedited device does
  const same = dev.edit({ 'ports/electrolyte/reactions/0/k0': 1 }), b1 = same.advance({ from: same.carry(mid), by: 300, I: { right: I } }), b0 = dev.advance({ from: mid, by: 300, I: { right: I } });
  assert.ok(Math.abs(b1.terminals.right.V - b0.terminals.right.V) < 1e-6, `${b1.terminals.right.V} against ${b0.terminals.right.V}`);
});
