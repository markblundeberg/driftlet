// A cold solve of an electrode driven far from its couple's equilibrium. bistable's mercury (test2/
// bistable-fixtures.js) held at −0.3 V and below: peroxodisulfate is reduced 2.2 V past its couple's E°,
// and from the flat cold guess the product's level (SO₄²⁻, 2e-5 mol/m³ in the bath) took a correction of
// −3.5e5 RT, no damping finding descent (θ 1.000 down to λ 1e-23). The policy's ramp then started from
// equal voltages, no rest for such a cell, and refused the same way; the zero-charge homotopy too. 1.x
// converged there cold (its continuation from the last solved voltages). The ramp now starts, where equal
// voltages fail, from the definition's own drive (0 V here, cold in 12 iterations), and each answer is
// the warm one: from a cold solve at 0.3 V, stepped to the same V.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { electrode } from './bistable-fixtures.js';

test('solve: cold at −0.3 to −1.2 V held, the electrode far from its couple\'s equilibrium, converges to the warm answer', () => {
  const dev = electrode();
  const top = dev.solve({ V: { left: 0.3 }, R: { left: 0 } });
  assert.ok(top.ok, top.reason);
  for (const V of [-0.3, -0.5, -0.8, -1.2]) {
    const cold = dev.solve({ V: { left: V }, R: { left: 0 } });
    assert.ok(cold.ok, `cold at ${V} V: ${cold.reason}`);
    const warm = dev.solve({ from: top, V: { left: V }, R: { left: 0 } });
    assert.ok(warm.ok, `warm at ${V} V: ${warm.reason}`);
    const a = cold.terminals.left.current, b = warm.terminals.left.current;
    assert.ok(Math.abs(a - b) <= 1e-8 * Math.abs(b), `${V} V: cold ${a}, warm ${b} A/m²`);
  }
});
