// A conductor's terminal current read from the state (state-current.js, step-equation.js's reading form):
// where the step's matrix at h = 0 is singular, the rows the trajectory solves as rates are read as
// rates, and the Ramo weight is found; a terminal that stores nothing has the weight zero.
// (2.0/conductor-reading: each case's reading against the charge passed, Kirchhoff's sum and the
// estimate against a reference at rtol/100, before these tests were written.)
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src/advance.js';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { stepEquation } from '../src/step-equation.js';
import { storagePlan } from '../src/storage.js';
import { sample } from '../src/step-newton.js';
import { evaluate } from '../src/assemble.js';
import { closedClusters } from '../src/clusters.js';
import { wire, metalBar } from './port-rest-fixtures.js';
import { slab } from './host-fixtures.js';
import { cvCell } from './cv-fixtures.js';
import { feSpec } from './electrode-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const atRest = (m, controls = {}) => ({ ...ran(solve(m, null, controls), 'at rest').state, time: 0 });
// the readings at a state and over [t0, t0 + D] (small steps, landings at the middle and the end): Simpson
// on them against the charge passed over D, per terminal
function againstPassed(m, state, drive, D) {
  const t0 = state.time, p = ran(advance(m, { ...state, carried: undefined }, drive, { t1: t0 + D, maxStep: D / 64, record: { at: [t0 + D / 2, t0 + D] } }), 'the span');
  return Object.fromEntries(m.terminals.map(({ name: k }) => {
    // (row 0 the call's start: the state's own reading there)
    const c = p.trace.terminals[k].current, S = (c[0] + 4 * c[1] + c[2]) / 6;
    assert.ok(Math.abs(c[0] - state.terminals[k].current) <= 1e-9 * Math.abs(state.terminals[k].current), `${k}: row 0 ${c[0]} against the state's ${state.terminals[k].current}`);
    return [k, { S, P: p.trace.terminals[k].passed[2] / D }];
  }));
}
// every terminal read: no reading's diagnostic, no unestimated warning or terminal, each estimate a number
function read(a, what) {
  assert.equal(a.diagnostics.currentReading, undefined, `${what}: ${a.diagnostics.currentReading}`);
  assert.ok(!a.warnings.some((w) => w.code === 'advance.current-unestimated') && !a.diagnostics.currentPromise.unestimated, `${what}: ${JSON.stringify(a.warnings.map((w) => w.code))}`);
  for (const [k, t] of Object.entries(a.state.terminals)) assert.ok(Number.isFinite(t.currentError) && Number.isFinite(t.currentResolution), `${what}: ${k}'s estimate ${t.currentError}, resolution ${t.currentResolution}`);
  return a.state.terminals;
}
// Kirchhoff: the device's charge is fixed, so its currents sum to zero, to their resolutions
function kirchhoff(T, what) {
  const sum = Object.values(T).reduce((s, t) => s + t.current, 0), res = Object.values(T).reduce((s, t) => s + t.currentResolution, 0);
  const big = Math.max(...Object.values(T).map((t) => Math.abs(t.current)));
  assert.ok(Math.abs(sum) <= res + 1e-12 * big, `${what}: the currents sum to ${sum}, their resolutions ${res}`);
}

// The wire at ε 78 (port-rest-fixtures wire() with its water's own field resolved, no diffuse layer): three
// terminals, its metal's far node storing nothing (read as its rate), and the electrolyte contact's weight
// nonzero (its box and its field's charge). 1 ms after a 10 mV step on the port, the double layer still
// charging through the port's G (C/G = 20 ms; at the jump the Pt keeps its charge, the step's 0.1 A/m² =
// G·ΔV over the 5.6e-3 at rest): Kirchhoff holds the left's reading, which rests on λ, against the port's,
// which doesn't (λ's left solve unrefined, the two were 2.3e-7 A/m² apart, 2.7e-6 of the current, against
// resolutions of 4e-9), and the estimate is the true error to 2% (rtol 1e-3 against 1e-6: measured 1.017).
// (It was 1e-9 s after the step, against rtol 1e-5, while the jump moved the Pt with its port's drive, its
// C·ΔV an impulse through G, and the double layer charged through the water from there: the oracle's F1.)
test('the wire at ε 78, three terminals and a weight: Kirchhoff to the resolution, the estimate the true error', () => {
  const d = wire(); d.materials.water.epsr = 78; delete d.interfaces[0].diffuse;
  const m = compile(d), s0 = atRest(m), drive = { V: { wire: 0.01 } };
  const [a, ref] = [1e-3, 1e-6].map((rtol) => read(ran(advance(m, s0, drive, { t1: 1e-3, rtol }), `rtol ${rtol}`), `rtol ${rtol}`));
  kirchhoff(a, 'rtol 1e-3'); kirchhoff(ref, 'rtol 1e-5');
  for (const k of ['left', 'wire']) {
    const truth = a[k].current - ref[k].current;
    assert.ok(Math.abs(truth) > 30 * Math.abs(ref[k].currentError), `${k}: the reference resolves the error`);
    assert.ok(Math.abs(a[k].currentError / truth - 1) < 0.1, `${k}: the estimate ${a[k].currentError} against the true error ${truth}`);
  }
});

// A three-electrode cell: the CV fixture's platinum held at 5 A/m² (its row folded, its unfolded row the
// current through the metal, read as a rate at h = 0), its bath held, and an Ag/AgCl wire in the water held
// at 0 V as a port (10 µm wide at 100 µm). origin/next couldn't read it ("singular Schur complement") and
// warned; here each current is read, Kirchhoff holds, the readings integrate to the charge passed, and the
// estimate is the true error (measured 1.02 at 1 ms, rtol 1e-3 against 1e-5).
test('a three-electrode cell at a held current: each current read, Kirchhoff, the charge passed, the estimate', () => {
  const def = cvCell(); def.contacts.left.I = 0;
  def.ports = [{ name: 'ref', region: 'water', from: 100e-6, to: 110e-6, terminal: 'Cl-', V: 0, species: { 'Cl-': { type: 'equilibrium', offset: 1.1378828012913678 } } }];
  const m = compile(def), s0 = atRest(m, { I: { left: 0 } }), drive = { I: { left: 5 } };
  const runs = [1e-3, 1e-5].map((rtol) => ran(advance(m, s0, drive, { t1: 1e-3, rtol }), `rtol ${rtol}`));
  const [a, ref] = runs.map((r, k) => read(r, `run ${k}`));
  kirchhoff(a, 'rtol 1e-3'); kirchhoff(ref, 'rtol 1e-5');
  assert.equal(a.left.current, 5);
  for (const k of ['right', 'ref']) {
    const truth = a[k].current - ref[k].current;
    assert.ok(Math.abs(truth) > 30 * Math.abs(ref[k].currentError), `${k}: the reference resolves the error`);
    assert.ok(Math.abs(a[k].currentError / truth - 1) < 0.15, `${k}: the estimate ${a[k].currentError} against the true error ${truth}`);
  }
  // (measured 4.1e-12 A/m² on 3.2e-5 and on 5 over 10 µs at 1 ms: the BDF2 charge's own quadrature)
  const span = againstPassed(m, runs[1].state, drive, 1e-5);
  for (const [k, { S, P }] of Object.entries(span)) assert.ok(Math.abs(S - P) <= 1e-8 * Math.abs(S) + 1e-9, `${k}: the readings integrate to ${S}, the charge passed ${P}`);
});

// The lattice host (host-fixtures slab(), the Milne review's M5): three terminals on a conductor, its every
// e⁻ node storing nothing. At a held voltage each current is read and its estimate is the true error
// (measured 1.01 at 1 ms); at a held current too, the port's V unknown and storing nothing.
test('the lattice host, three terminals on a conductor: read at a held voltage and at a held current', () => {
  const def = slab({ theta: 0.3 }), m = compile(def), s0 = atRest(m), drive = { V: { electrolyte: def.ports[0].V - 0.01 } };
  const [a, ref] = [1e-3, 1e-5].map((rtol) => read(ran(advance(m, s0, drive, { t1: 1e-3, rtol }), `rtol ${rtol}`), `rtol ${rtol}`));
  kirchhoff(a, 'held V');
  const truth = a.right.current - ref.right.current;
  assert.ok(Math.abs(a.right.currentError / truth - 1) < 0.1, `the estimate ${a.right.currentError} against the true error ${truth}`);
  const mi = compile(slab({ theta: 0.3, I: 0 }));
  const b = read(ran(advance(mi, atRest(mi, { I: { electrolyte: 0 } }), { I: { electrolyte: 1 } }, { t1: 1e-3 }), 'held I'), 'held I');
  kirchhoff(b, 'held I');
  assert.ok(Math.abs(b.right.current + 1) <= 1e-12, `the collector passes the port's 1 A/m²: ${b.right.current}`);
});

// The reading's equation at h = 0 against the step's, factored with the probe (which refuses a singular
// operator): a storage-free node, a folded terminal row and a strictly neutral electrolyte read as rates
// make it regular where the step's is singular. The Fe cell's electrolyte, a field between its two metals'
// faces, is a closed cluster whose continuity couples the device's two ends: left out of the frame, and
// named (the Fe cell reads by its zero weights and Kirchhoff instead).
test('the reading\'s equation at h = 0: regular where the step\'s is singular, and a floating cluster named', () => {
  const factors = (op) => { try { op.factor({ probe: true }); return true; } catch { return false; } };
  const at = (m, st) => {
    const eqn = stepEquation(m, m.drive(), storagePlan(m), { rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8 }, { conservationError: 0 });
    const x = sample(m); x.u.set(st.u); x.uLo.set(st.uLo); x.V.set(st.driveSample); evaluate(m, x.u, x.uLo, x.V, x.ws);
    eqn.use(x, null, 0, 0);
    const step = factors(eqn.bind(x)), part = eqn.useReading(x);
    return { step, reading: factors(eqn.bind(x)), part };
  };
  const cv = cvCell(); cv.contacts.left.I = 0;
  for (const [name, def, controls, kinds] of [['the wire', wire(), {}, ['a storage-free node']], ['a metal bar', metalBar(), {}, ['a storage-free node']],
    ['the lattice host', slab({ theta: 0.3 }), {}, ['a storage-free node']], ['the CV cell at a held current', cv, { I: { left: 0 } }, ['a folded row']]]) {
    const m = compile(def), r = at(m, atRest(m, controls));
    assert.ok(!r.step && r.reading && !r.part.singular.length, `${name}: the step's h = 0 matrix ${r.step ? 'factors' : 'is singular'}, the reading's ${r.reading ? 'factors' : 'is singular'}`);
    if (kinds.includes('a folded row')) { const ts = m.layout.terminalSlot[0]; assert.ok(r.part.asRate[ts] && r.part.rows.some((x) => x.row === ts && x.sources.length === 2), `${name}: its folded row read as the current through the metal`); }
  }
  for (const [controls, label] of [[{ I: { right: 0 } }, 'held I'], [{ V: { right: 0 } }, 'held V']]) {
    const m = compile(feSpec(controls.I ? { I: 0 } : { V: 0 })), r = at(m, atRest(m, controls));
    assert.ok(!r.step && !r.reading && r.part.singular.length === 1, `the Fe cell at a ${label}: the step's ${r.step}, the reading's ${r.reading}, ${r.part.singular.length} cluster named`);
    if (controls.I) assert.ok(r.part.asRate[m.layout.terminalSlot[1]], 'its folded row read as a rate');
  }
});

// clusters.js's contract: with bulk, a field's displacement joins its Gauss rows as a face's channel does.
// The Fe cell's electrolyte (ε 78.3, between two metals' faces, no terminal reading its charge) is no
// cluster under the step's rule, and one closed cluster with it, its sources every ion's row and both
// faces' e⁻ rows.
test('closedClusters with bulk: the Fe cell\'s electrolyte between its metals is one closed cluster', () => {
  const m = compile(feSpec({ V: 0 })), L = m.layout, n = L.n;
  const opts = { eligible: () => true, frees: (st) => st.terminal >= 0 || ((st.row < 0 || st.row >= n) && st.inputs.length > 0), counts: (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < n };
  const gaussRows = L.rowKind.filter((k) => k === 'gauss').length;
  assert.equal(closedClusters(L, opts).filter((c) => c.gauss.length > 1).length, 0, 'the step\'s rule: a field opens it');
  const [c, ...rest] = closedClusters(L, { ...opts, bulk: true });
  assert.ok(c && !rest.length && c.gauss.length === gaussRows, `one cluster of every Gauss row (${c?.gauss.length} of ${gaussRows})`);
  const e = c.sources.filter(([r]) => /:4$/.test(L.keys[r]));
  assert.ok(e.length === 2 && e.every(([, z]) => z === -1), `both faces' e⁻ rows, z = −1: ${JSON.stringify(e.map(([r, z]) => [L.keys[r], z]))}`);
});

// A floating gate over part of a strictly neutral region (Stage 4 B1's finding): the gated nodes and the
// gate's plate float together at h = 0, their Gauss rows the sum of their storage rows, so the reading's
// K was singular (15.9 digits lost) and every terminal's current went unestimated. Their cluster, the
// gate's row among its sources (clusters.js joins), is read as its charge continuity. Held at a current,
// the gate's charge comes through the bath alone, ε = 0 everywhere: the left contact passes −I at every
// time, read, with an estimate. (The gate over all of the region was read before: the bath's node is
// under it. The step's own continuity form doesn't join them yet: at rtol 1e-7 its matrix goes singular
// at 3.9e-10 s, as before; ROADMAP.)
test('a gate held at a current over half a strictly neutral region: its window and plate one cluster, every current read, the bath\'s −I', async () => {
  const { compile: build } = await import('../src/index.js');
  const { bath } = await import('../src/kit.js');
  const salt = { 'Na+': 20, 'Cl-': 20 }, I = 1e-3;
  const dev = build({
    T: 298.15, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], grid: { hmax: 1.25e-7, minCells: 4 },
    materials: { a: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    regions: [{ name: 'R', material: 'a', length: 1e-6, c0: salt }],
    contacts: { left: bath(salt, { reference: 'Cl-', V: 0 }), right: { phi: 'uncharged', species: { 'Na+': 'blocked', 'Cl-': 'blocked' } } },
    ports: { gate: { region: 'R', window: [5e-7, 1e-6], area: 1e6, I: 0, capacitance: { C: 1, zeroCharge: 0 } } },
  });
  for (const held of [0, I]) {
    const r = dev.advance({ by: 1e-7, I: { gate: held }, record: { every: 2.5e-8 } });
    assert.ok(r.ok, r.reason);
    assert.ok(!r.warnings.some((w) => w.code === 'advance.current-unestimated' || w.code === 'advance.estimate-lost') && r.diagnostics.currentReading === undefined, `I ${held}: ${JSON.stringify(r.warnings.map((w) => w.message))}`);
    for (const [k, t] of Object.entries(r.terminals)) assert.ok(Number.isFinite(t.currentError) && Number.isFinite(t.currentResolution), `I ${held}, ${k}: estimate ${t.currentError}`);
    // (each landing's reading −I to its resolution: 3.2e-8 off at most against resolutions 4.8e-8 to
    // 2.1e-7 A/m², at rtol 1e-3 and 1e-5 alike, the identical steps; the readings were these before,
    // unestimated)
    const T = r.trace.terminals.left;
    // (row 0, the cold start's reading, has no step and so no resolution: each landing after it)
    assert.ok(T.current.every((c, k) => k === 0 || Math.abs(c + held) <= T.currentResolution[k]), `I ${held}: the bath passes ${JSON.stringify(T.current)}, resolved to ${JSON.stringify(T.currentResolution)}`);
    assert.ok(Number.isNaN(T.currentResolution[0]) && Number.isFinite(T.current[0]), `I ${held}: row 0 ${T.current[0]}, resolution ${T.currentResolution[0]}`);
  }
});
