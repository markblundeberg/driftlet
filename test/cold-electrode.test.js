// A cold solve of an electrode driven far from its couple's equilibrium. bistable's mercury (test/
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
import { compile } from '../src/index.js';
import { bath, ohmic } from '../src/kit.js';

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

// Ferri- and ferrocyanide, the couple every laboratory starts with, at platinum under an analytic diffuse layer. At 2.7.0 12 of these 63 in 0.1 M KCl and 36 in 10 mM
// had no cold solve ("driftlet couldn't find a steady state here"), where steps from the open circuit found each: the plane's φ started where Fe(CN)₆⁴⁻ is e^{4ψ} of itself.
test('a cold solve of ferri/ferrocyanide at a metal, whatever the salt, the rate and the metal\'s zero charge: the answer small steps from its open circuit come to', () => {
  let solved = 0;
  for (const salt of [10, 100]) for (const k0 of [1e-6, 1e-4, 1e-2]) for (const zeroCharge of [-0.2, 0, 0.2]) {
    const c = { 'Fe(CN)6 3-': 1, 'Fe(CN)6 4-': 1, 'K+': salt + 7, 'Cl-': salt }, sp = (D) => ({ D, mu0: 0 });
    const dev = compile({
      T: 298.15, species: [{ name: 'Fe(CN)6 3-', z: -3, cRef: 1000 }, { name: 'Fe(CN)6 4-', z: -4, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
      materials: { water: { epsr: 0, species: { 'Fe(CN)6 3-': sp(7e-10), 'Fe(CN)6 4-': sp(6.5e-10), 'K+': sp(2e-9), 'Cl-': sp(2e-9) } }, Pt: { conductor: { species: 'e-', conductivity: 9e6 } } },
      regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 5e-5, c0: c }],
      interfaces: { 'Pt|sol': { capacitance: { C: 0.2, zeroCharge }, diffuse: { epsr: 78.4 }, reactions: [{ nu: { 'Fe(CN)6 3-': -1, 'e-': -1, 'Fe(CN)6 4-': 1 }, k0, alpha: 0.5 }] } },
      contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(c, { reference: 'Cl-', V: 0 }) },
    });
    const open = dev.solve({ I: { left: 0 } });
    assert.ok(open.ok, open.reason);
    for (const eta of [-0.4, -0.1, 0.1, 0.4]) {
      const at = (f) => ({ V: { left: open.terminals.left.V + f * eta } }), cold = dev.solve(at(1));
      assert.ok(cold.ok, `${salt} mM, k0 ${k0}, zero charge ${zeroCharge} V, ${eta} V past the open circuit: ${cold.reason}`);
      let warm = open;
      for (let k = 1; k <= 8; k++) warm = dev.solve({ from: warm, ...at(k / 8) });
      assert.ok(warm.ok, warm.reason);
      const a = cold.terminals.left.current, b = warm.terminals.left.current;
      assert.ok(Math.abs(a - b) <= 1e-8 * Math.abs(b), `${salt} mM, k0 ${k0}, ${eta} V: cold ${a}, warm ${b} A/m²`);
      solved++;
    }
  }
  assert.equal(solved, 72);
});
