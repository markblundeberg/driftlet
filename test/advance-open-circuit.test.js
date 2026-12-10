// An electrode at open circuit after its bath is changed (round 21's cold agent): a Pt electrode in a
// 200 µm Fe³⁺/Fe²⁺ cell, 1:1 mM at rest, its far end edited to a 5:0.5 mM bath and advanced at I = 0. With
// two terminals and one held at a current, the other's current is minus that one's at every instant
// (Kirchhoff: the device's total charge is zero), so the bath contact's current is 0 exactly, its error
// none. Read through its Ramo weight it answered the carried error's inconsistent part, ~1e-6 A/m² against a
// scale of ~5e-10, and the call's rerun stepped 0.6 ns at a time toward its 100,000-step budget.
//
// The physics: diffusion carries the new bath ~√(Dt) into the cell, 0.3 µm in 100 µs and 26 µm in 1 s, so
// nothing reaches the electrode 200 µm away in either: its potential stays at the old composition's Nernst
// value (E⁰ at 1:1) less the liquid junction the far end forms at once, 0.1009 mV by Henderson (a
// self-similar profile's junction potential doesn't grow with time).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { ohmic, bath, half, aqueous, metal } from '../src/kit.js';

const E0 = 0.769029, JUNCTION = 1.009e-4;
const bulk = (c3, c2, KCl = 1000) => ({ 'K+': KCl, 'Cl-': KCl + 2 * c2 + 3 * c3, 'Fe3+': c3, 'Fe2+': c2 });
const farEnd = (c) => bath(c, { reference: 'phi', V: 0 });
const def = (c) => ({
  T: 298.15,
  library: [aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 }), metal('Pt')],
  regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 200e-6, c0: c }],
  interfaces: { 'Pt|sol': { phi: 'uncharged', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0.77 }), right: farEnd(c) },
  grid: { hmin: 1e-9, hmax: 2e-6, ratio: 1.15 },
});
const edited = () => compile(def(bulk(1, 1))).edit({ 'contacts/right': farEnd(bulk(5, 0.5)) });
// (a step cap well over what the call needs, so a call that chases the zero current fails in seconds, not minutes)
const numerics = { maxAttempts: 4000 };

test('an open-circuit transient after a bath edit runs in a few hundred steps, its bath current 0 exactly, its potential flat at the old Nernst value', () => {
  const dev = edited();
  const r = dev.advance({ by: 100e-6, I: { left: 0 }, record: { times: [1e-6, 100e-6] }, numerics });
  assert.ok(r.ok, r.reason);
  assert.equal(r.done, true);
  assert.equal(r.diagnostics.rerun, undefined, 'no rerun: nothing over the promise');
  assert.ok(r.diagnostics.accepted < 1000, `${r.diagnostics.accepted} steps`);
  assert.deepEqual(r.warnings, []);
  const { left, right } = r.trace.terminals;
  for (let i = 0; i < r.trace.t.length; i++) {
    assert.ok(Object.is(right.current[i], 0) && left.current[i] === 0, `the bath reads minus the held current, +0: ${right.current[i]}`);
    assert.equal(right.currentError[i], 0);
    assert.ok(Math.abs(left.V[i] - (E0 - JUNCTION)) < 5e-6, `V ${left.V[i]} at t=${r.trace.t[i]}`);
  }
  // against the same call under per-step control on a fine maxStep
  const ref = dev.advance({ by: 100e-6, I: { left: 0 }, record: { times: [1e-6, 100e-6] }, promise: false, maxStep: 1e-7 });
  assert.ok(ref.ok, ref.reason);
  for (let i = 0; i < r.trace.t.length; i++) assert.ok(Math.abs(left.V[i] - ref.trace.terminals.left.V[i]) < 1e-6);
});

test('a 1 s open-circuit transient after a bath edit: no warning about the zero current\'s resolution, the potential still flat', () => {
  const dev = edited();
  const r = dev.advance({ by: 1, I: { left: 0 }, record: { times: [1e-3, 1] }, numerics });
  assert.ok(r.ok, r.reason);
  assert.equal(r.done, true);
  assert.deepEqual(r.warnings.map((w) => w.code), []);
  const V = r.trace.terminals.left.V;
  for (const v of V) assert.ok(Math.abs(v - (E0 - JUNCTION)) < 5e-6, `V ${v}`);
});

test('the cell at rest before the edit sits at E⁰, the Nernst value of its 1:1 solution', () => {
  const s = compile(def(bulk(1, 1))).solve({ I: { left: 0 } });
  assert.ok(s.ok, s.reason);
  assert.ok(Math.abs(s.terminals.left.V - E0) < 1e-6, `V ${s.terminals.left.V}`);
});

test('three terminals, two of them sources: a reference port at I = 0 beside the electrode at open circuit, the bath reads minus their sum, 0', () => {
  // (a Pt wire 100 µm into the cell, held at I = 0 as a reference electrode is: the bath's current is
  // minus the electrode's and the wire's, Kirchhoff's, whichever of them holds a current)
  const d = def(bulk(1, 1));
  d.ports = { ref: { region: 'sol', window: [100e-6, 102e-6], area: 1e3, V: 0.77, terminal: 'e-', reactions: [{ ...half('Fe3+ + e- = Fe2+'), k0: 1e-3 }] } };
  const dev = compile(d).edit({ 'contacts/right': farEnd(bulk(5, 0.5)) });
  const r = dev.advance({ by: 100e-6, I: { left: 0, ref: 0 }, record: { times: [1e-6, 100e-6] }, numerics });
  assert.ok(r.ok, r.reason);
  assert.equal(r.done, true);
  assert.equal(r.diagnostics.rerun, undefined);
  assert.deepEqual(r.warnings, []);
  const { left, ref, right } = r.trace.terminals;
  for (let i = 0; i < r.trace.t.length; i++) {
    assert.ok(Object.is(right.current[i], 0), `the bath ${right.current[i]}`);
    assert.equal(right.currentError[i], 0);
    assert.ok(Math.abs(left.V[i] - (E0 - JUNCTION)) < 5e-6, `V ${left.V[i]}`);
    // (the wire's from the first step on: the cold start's row at t = 0 reads its V as the steady state's
    // after the edit, 0.8282 V, the new bath's Nernst value, as it did before Kirchhoff read the bath)
    if (i > 0) assert.ok(Math.abs(ref.V[i] - (E0 - JUNCTION)) < 5e-6, `the wire's V ${ref.V[i]} at t=${r.trace.t[i]}`);
  }
  // with currents held, the bath carries minus their sum, its split conduction and displacement adding to it
  const s = compile(d).advance({ by: 1e-5, I: { left: 0.01, ref: 0.005 }, record: { times: [1e-6, 1e-5] }, numerics });
  assert.ok(s.ok, s.reason);
  const T = s.terminals;
  assert.equal(T.right.current, -(T.left.current + T.ref.current));
  assert.ok(Math.abs(T.right.conduction + T.right.displacement - T.right.current) <= 1e-12 * Math.abs(T.right.current), `${T.right.conduction} + ${T.right.displacement}`);
});
