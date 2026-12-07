// A terminal held at a current whose border is singular where the cold start begins: a Si p/n diode at
// 150 K, J_s ~ 3e-27 A/m², so at rest its conductance (~1e-25 S/m²) is under the rows' rounding (terms
// ~1e9) and the held-current rows can't move its V. Before (the oracle's F6, 2.0/oracle-fixes-b), it was
// refused cold at I = 0 ("the operator's border … is singular") and at +10 A/m² ("Newton stalled"),
// where a start from a 0.9 V state gave 1.26's V to every digit. Now the policy marches the voltage
// with the terminal held there instead, and lands at the held current from the step that crossed it;
// at I = 0 the rest is an equilibrium, which carries no current, so V is the other terminal's by
// thermodynamics. The second routes: that warm start, thermodynamics, and the diode law's slope.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const T = 150, VT = (8.314462618 * T) / 96485.33212;
const Si = { T, epsr: 11.9, species: { 'e-': { D: 0.010376430858179034, mu0: 0, cRef: 16.438498087533354 }, 'h+': { D: 0.0026726534665255978, mu0: 111145.38034031946, cRef: 6.1057278610838175 } } };
const ohmic = (d) => ({ ...d, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
// 1e16/1e16 cm⁻³, 1 µm each (1.x branch.test's '150 K cold Si diode forward', the oracle's corpus 000178)
const diode = () => compile({
  T, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si },
  regions: [{ name: 'n', material: 'Si', length: 1e-6, fixedCharge: 1602.1766340000001 }, { name: 'p', material: 'Si', length: 1e-6, fixedCharge: -1602.1766340000001 }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ I: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 5e-9, hmax: 2.5e-7 },
});

test('a 150 K diode held at I = 0 solves cold: V = 0, its equilibrium', () => {
  const dev = diode();
  const r = dev.solve({});
  assert.ok(r.ok, r.reason);
  assert.equal(r.terminals.right.V, 0);
  assert.equal(r.terminals.right.current, 0);
  // and from a state held at V = 0 (the warm start was refused the same way)
  const held = dev.solve({ V: { right: 0 } });
  const w = dev.solve({ from: held, I: { right: 0 } });
  assert.ok(w.ok, w.reason);
  assert.equal(w.terminals.right.V, 0);
});

test('a 150 K diode held at +10 A/m² solves cold, at the V a warm start from 0.9 V gives', () => {
  const dev = diode();
  const cold = dev.solve({ I: { right: 10 } });
  assert.ok(cold.ok, cold.reason);
  const warm = dev.solve({ from: dev.solve({ V: { right: 0.9 } }), I: { right: 10 } });
  assert.ok(warm.ok, warm.reason);
  assert.ok(Math.abs(cold.terminals.right.V - warm.terminals.right.V) <= 1e-12, `cold ${cold.terminals.right.V} V, warm ${warm.terminals.right.V} V`);
  assert.ok(Math.abs(cold.terminals.right.V - 0.796880311530741) <= 1e-9, `1.26's ${0.796880311530741} V`);
  // at 1e-6 A/m², seven decades down: the diode law, V_T·ln(1e7) lower, to the ideality its high
  // injection at 10 A/m² moves (0.4% here)
  const low = dev.solve({ I: { right: 1e-6 } });
  assert.ok(low.ok, low.reason);
  const dV = cold.terminals.right.V - low.terminals.right.V, ideal = VT * Math.log(1e7);
  assert.ok(Math.abs(dV - ideal) <= 0.01 * ideal, `ΔV ${dV} against V_T·ln 1e7 = ${ideal}`);
});

test('a 150 K diode held at −10 A/m², past its reverse saturation (~3e-26 A/m²), is refused saying how far the march reached', () => {
  const r = diode().solve({ I: { right: -10 } });
  assert.equal(r.ok, false);
  assert.match(r.reason, /a march in right's voltage, held there instead, reached -3\.\d+ V \(-?\d\.\d+e-2\d A\/m²\) in 120 steps without crossing the held -10 A\/m²/);
});
