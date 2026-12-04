// A call of no duration with a new drive (by: 0 or to the state's own time) returns the state just
// after the jump, t0⁺, with its impulse whole (advance.js's head, "A call of no duration").
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { bath } from '../src2/kit.js';
import { EPS0 } from '../src2/constants.js';
import { diode, si } from './slice-fixtures.js';

const largest = (a, b) => { let m = 0; for (let i = 0; i < a.u.length; i++) m = Math.max(m, Math.abs((a.u[i] - b.u[i]) + (a.uLo[i] - b.uLo[i]))); return m; };

test('a call of no duration with a new V returns the state just after the jump: the impulse ε·ΔV/L of a diode whose carriers can\'t move in no time', () => {
  // (a pn diode, 2 µm a side, at −0.5 V and 1 ms into its hold, stepped by +0.05 V. At fixed inventories
  // nothing but the dielectric answers, so the plates' charge moves by ε·ΔV over the whole length, 4 µm:
  // 1.2949e-6 C/m², measured to 3e-16 of it)
  const dev = compile(diode({ Va: -0.5 }));
  const s = dev.solve({}), a = dev.advance({ from: s, by: 1e-3 });
  assert.ok(a.ok, a.reason);
  // (from a steady state: the jump's state is a transient's, which impedance and branch refuse; with no new
  // drive it stays the steady state it was)
  assert.equal(dev.advance({ from: s, by: 0, V: { left: -0.45 } }).state.status, 'stepped');
  assert.equal(dev.advance({ from: s, by: 0 }).state.status, 'steady');
  const t0 = a.state.time, V0 = a.terminals.left.V, dV = 0.05, impulse = (si.epsr * EPS0 * dV) / 4e-6;
  const ulp = t0 * Number.EPSILON;
  const calls = { 'by: 0': { by: 0 }, 'to: t0': { to: t0 } };
  const jumped = {};
  for (const [name, call] of Object.entries(calls)) {
    const r = dev.advance({ from: a, ...call, V: { left: V0 + dV } });
    assert.ok(r.ok, `${name}: ${r.reason}`);
    assert.equal(r.state.time, t0, name);
    near(r.terminals.left.V, V0 + dV, 1e-15, `${name}: the terminal's V`);
    assert.equal(r.state.controls.V.left, V0 + dV, `${name}: the state's controls are the new drive's`);
    assert.equal(r.state.status, 'stepped', `${name}: a transient's state, not the steady one it started from`);
    assert.equal(r.impulses?.length, 1, `${name}: the jump's impulse`);
    near(r.impulses[0].terminals.left.charge, impulse, 1e-12, `${name}: the impulse, ε·ΔV/L`);
    near(r.impulses[0].terminals.right.charge, -impulse, 1e-9, `${name}: the other plate's`);
    // (its reading is the state's at t0⁺: the displacement of the relaxation the jump starts, ~1.6e6 A/m²)
    assert.ok(r.terminals.left.current > 1e6, `${name}: the current just after the jump, ${r.terminals.left.current}`);
    jumped[name] = r;
  }
  assert.equal(largest(jumped['by: 0'].state, jumped['to: t0'].state), 0);
  // the next ulp is a step after the jump: continuous with the jump's own state (1.9e-7 RT in 2.2e-19 s),
  // and the same current just after it
  const step = dev.advance({ from: a, to: t0 + ulp, V: { left: V0 + dV } });
  assert.ok(step.ok, step.reason);
  assert.ok(step.state.time > t0);
  const moved = largest(step.state, jumped['by: 0'].state);
  assert.ok(moved > 0 && moved < 1e-6, `one ulp on from the jump: ${moved} RT`);
  near(step.terminals.left.current, jumped['by: 0'].terminals.left.current, 1e-3, 'the current a step after the jump');
  near(step.impulses[0].terminals.left.charge, impulse, 1e-9, 'the step\'s own impulse');
  // with no new drive, each is the state itself, bit for bit; one ulp on, a step of it
  for (const [name, call] of Object.entries({ ...calls, 'to: t0 + ulp': { to: t0 + ulp } })) {
    const r = dev.advance({ from: a, ...call });
    assert.ok(r.ok, `${name}: ${r.reason}`);
    assert.ok(!r.impulses, `${name}: no jump, no impulse`);
    const d = largest(r.state, a.state);
    assert.ok(name === 'to: t0 + ulp' ? d < 1e-12 : d === 0, `${name}, no new V: moved ${d} RT`);
    assert.equal(r.terminals.left.V, V0);
  }
});

test('a floating gate follows a jump at a call of no duration as it does at a short one', () => {
  // (2.0/dec3c-advance's gate: a Donnan pair behind a floating capacitive gate, ε 0, at rest after 1 ms.
  // Stepped by 0.05 V for 1e-13 s, the gate rides the jump.)
  const T = 298.15, salt = [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }];
  const nacl = (cc) => bath({ 'Na+': cc, 'Cl-': cc }, { reference: 'Cl-', V: 0 });
  const dev = compile({ T, species: salt,
    materials: { aqL: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } }, aqR: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 5000 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
    regions: [{ name: 'L', material: 'aqL', length: 5e-7, c0: { 'Na+': 20, 'Cl-': 20 } }, { name: 'R', material: 'aqR', length: 5e-7, c0: { 'Na+': 100, 'Cl-': 100 } }],
    interfaces: { 'L|R': { phi: 'uncharged', species: { 'Na+': 'equilibrium', 'Cl-': 'equilibrium' } } },
    contacts: { left: nacl(20), right: { phi: 'uncharged', species: { 'Na+': 'blocked', 'Cl-': 'blocked' } } },
    ports: { fgate: { region: 'R', window: [5e-7, 1e-6], area: 1e6, I: 0, capacitance: { C: 1, zeroCharge: 0 } } },
    grid: { hmax: 1.25e-7, minCells: 4 } });
  const rest = dev.advance({ by: 1e-3 });
  assert.ok(rest.ok, rest.reason);
  const gate = (by) => {
    const r = dev.advance({ from: rest, by, V: { left: 0.05 } });
    assert.ok(r.ok, `by ${by}: ${r.reason}`);
    return r.terminals.fgate.V - rest.terminals.fgate.V;
  };
  const short = gate(1e-13);
  near(short, 0.05, 1e-6, 'by 1e-13 s');
  near(gate(0), short, 1e-9, 'by 0 s');
});

test('a call of no duration that jumped hands the next call Gauss\'s stable form: by 0 then on is the one call, to the bit', () => {
  // (stress2's cell 8, a salt cell 1e6 Debye lengths long against a blocking electrode, stepped 62 mV from
  // rest. Its jump takes Gauss's rows as their change from the sample before, and the steps after it keep
  // that form (advance.js's head, "At a voltage jump"). A call of no duration has no step behind its state
  // to carry the form in its history; without it, the next call's first steps met the ordinary rows'
  // rounding: at rtol 1e-10 its first step's error ratio stayed at ~100 from 1e-14 s down to 1e-24 s and
  // the call refused, "step size underflows", where the one call to 10 ps passes in 184 steps)
  const all = { 'Na+': { z: 1, D: 1.3993330231115009e-9, mu0: -261905 }, 'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 }, 'OH-': { z: -1, D: 5.273e-9, mu0: -157244 } };
  const water = { species: Object.entries(all).map(([name, s]) => ({ name, z: s.z, cRef: 1000 })), materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(all).map(([n, s]) => [n, { D: s.D, mu0: s.mu0 }])), T: 300, mu0T: 298.15 } } };
  const c = { 'Na+': 691.5191266761378, 'Cl-': 489.89919448202335, 'OH-': 201.61993219411457 }, L = 0.0008758290756896417, C = 0.03901802932435284, dV = 0.06206241282983683;
  const dev = compile({ T: 300, library: [water], regions: [{ name: 'cell', material: 'water', length: L, c0: { ...c } }],
    contacts: { left: { bath: { c: { ...c }, reference: 'Cl-' }, V: 0 }, right: { V: 0, capacitance: { C, zeroCharge: 0 } } }, grid: { hmin: 1e-9, hmax: 4e-5, ratio: 1.5 } });
  const rest = dev.solve({ V: { right: 0 } });
  assert.ok(rest.ok, rest.reason);
  for (const rtol of [1e-8, 1e-10]) {
    const one = dev.advance({ from: rest, V: { right: dV }, to: 1e-11, rtol });
    assert.ok(one.ok, `rtol ${rtol}, one call: ${one.reason}`);
    const jump = dev.advance({ from: rest, V: { right: dV }, by: 0, rtol });
    assert.ok(jump.ok, jump.reason);
    assert.equal(jump.state.history?.gaussFirst, true, 'the jump\'s state carries the form');
    const two = dev.advance({ from: jump, to: 1e-11, rtol });
    assert.ok(two.ok, `rtol ${rtol}, by 0 then on: ${two.reason}`);
    assert.equal(largest(two.state, one.state), 0, `rtol ${rtol}: the two routes' states`);
    assert.equal(two.terminals.right.current, one.terminals.right.current);
  }
});

test('a second call of no duration keeps Gauss\'s stable form: by 0 with the jump, by 0 again, then on is the one call, to the bit', () => {
  // (2.0/review-dec3d's finding 1: the form was handed on only where the call of no duration jumped, so a
  // second one from the jump's state, with the V again or to its own time, dropped it, and its next call's
  // first steps took the ordinary rows: on cell 8, 6.92e-7 RT off the run at rtol 1e-10, 6.3× the promise at
  // rtol 1e-8, ok and unwarned, twins 1e-16 RT apart 6.7e-6 RT apart; at rtol 1e-10 refused, "step size
  // underflows at t=0: a terminal current overflows", where the one call passes. 2.0/rest-start)
  const all = { 'Na+': { z: 1, D: 1.3993330231115009e-9, mu0: -261905 }, 'Cl-': { z: -1, D: 2.1315177683377585e-9, mu0: -131228 }, 'OH-': { z: -1, D: 5.273e-9, mu0: -157244 } };
  const water = { species: Object.entries(all).map(([name, s]) => ({ name, z: s.z, cRef: 1000 })), materials: { water: { epsr: 78.3, species: Object.fromEntries(Object.entries(all).map(([n, s]) => [n, { D: s.D, mu0: s.mu0 }])), T: 300, mu0T: 298.15 } } };
  const c = { 'Na+': 691.5191266761378, 'Cl-': 489.89919448202335, 'OH-': 201.61993219411457 }, L = 0.0008758290756896417, C = 0.03901802932435284, dV = 0.06206241282983683;
  const dev = compile({ T: 300, library: [water], regions: [{ name: 'cell', material: 'water', length: L, c0: { ...c } }],
    contacts: { left: { bath: { c: { ...c }, reference: 'Cl-' }, V: 0 }, right: { V: 0, capacitance: { C, zeroCharge: 0 } } }, grid: { hmin: 1e-9, hmax: 4e-5, ratio: 1.5 } });
  const rest = dev.solve({ V: { right: 0 } });
  assert.ok(rest.ok, rest.reason);
  for (const rtol of [1e-8, 1e-10]) {
    const one = dev.advance({ from: rest, V: { right: dV }, to: 1e-11, rtol });
    assert.ok(one.ok, `rtol ${rtol}, one call: ${one.reason}`);
    const jump = dev.advance({ from: rest, V: { right: dV }, by: 0, rtol });
    assert.ok(jump.ok, jump.reason);
    for (const [what, again] of [['by 0 again', dev.advance({ from: jump, V: { right: dV }, by: 0, rtol })], ['to its own time', dev.advance({ from: jump, to: jump.state.time, rtol })]]) {
      assert.ok(again.ok, again.reason);
      assert.equal(again.state.history?.gaussFirst, true, `${what}: the state keeps the form`);
      const three = dev.advance({ from: again, to: 1e-11, rtol });
      assert.ok(three.ok, `rtol ${rtol}, by 0, ${what}, then on: ${three.reason}`);
      assert.equal(largest(three.state, one.state), 0, `rtol ${rtol}, ${what}: the chain's state and the one call's`);
    }
  }
});

function near(a, b, rel, what) {
  assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} against ${b}`);
}
