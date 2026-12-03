import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';
import { bath } from '../src2/kit.js';

test('a floating reversible ion contact against a different bath reference finds the Nernst voltage from cold', () => {
  // The anion's level is -F·Vleft. Zero current through the cation-only contact means
  // zero flux of both ions. Their levels are flat, and neutrality fixes the bath
  // concentrations throughout. Vright = μ̄cation/(zF); the bath reference supplies φ.
  const T = 300, RT = GAS_CONSTANT * T;
  for (const [z, c, Vleft] of [[1, 13, 0], [2, 37, 0.21]]) {
    const salt = { M: c, Na: 25, A: z * c + 25 };
    const def = {
      T, species: [{ name: 'M', z, cRef: 1000 }, { name: 'A', z: -1, cRef: 1000 }, { name: 'Na', z: 1, cRef: 1000 }, { name: 'B', z: 0, cRef: 1000 }],
      materials: { water: { epsr: 0, species: { M: { mu0: -283e3, D: 1e-9 }, A: { mu0: -131e3, D: 2e-9 }, Na: { mu0: -262e3, D: 1.5e-9 }, B: { mu0: 0, D: 1e-9 } } } },
      regions: ['w', 'w2'].map((name) => ({ name, material: 'water', length: 4e-5, c0: { ...salt, B: 12 } })),
      interfaces: { 'w|w2': { phi: 'uncharged', species: { B: 'blocked' } } },
      contacts: { left: bath(salt, { reference: 'A', V: Vleft, sealed: ['B'] }), right: { terminal: 'M', species: { M: 'equilibrium' }, phi: 'bulk', V: 0 } },
      grid: { hmax: 3e-6 },
    };
    const d = compile(def), r = d.solve({ I: { right: 0 } });
    assert.ok(r.ok, r.reason);
    const phi = Vleft + (-131e3 + RT * Math.log(salt.A / 1000)) / FARADAY;
    const expected = phi + (-283e3 + RT * Math.log(c / 1000)) / (z * FARADAY);
    assert.ok(Math.abs(r.terminals.right.V - expected) < 1e-10, `${r.terminals.right.V} vs ${expected} V`);
    for (const [name, value] of Object.entries(salt)) {
      assert.ok(r.c[name].every((x) => Math.abs(x / value - 1) < 1e-9), name);
    }
    const held = d.solve({ V: { right: expected } });
    assert.ok(held.ok, held.reason);
    assert.ok(Math.abs(held.terminals.right.current) < 1e-8);
  }
});

test('a closed region behind a floating metal: its diffuse layers start with no excess, so the cold inventory is c0\'s and the floating contact finds Nernst', () => {
  // w | Pt (floating, capacitive faces with diffuse layers) | w2, its ions sealed but M, which the right
  // contact passes, held at I = 0. At rest the faces are uncharged: the metal floats to make them so,
  // w2's ions are neutral at c0, and their layers hold nothing. So w2 is the bath's composition at the
  // bath's φ, and V_right = μ̄_M/(zF) there, as in the open device above. A diffuse excess has no seed;
  // counted at a cold start's drop (the right V's guess 0, w2's φ̂ volts from the metal's), w2's
  // inventory was 1e18 mol/m² and every attempt stalled.
  const T = 300, RT = GAS_CONSTANT * T;
  for (const [z, c] of [[1, 13], [2, 37]]) {
    const salt = { M: c, Na: 25, A: z * c + 25 };
    const face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.4 } };
    const r = compile({
      T, species: [{ name: 'M', z, cRef: 1000 }, { name: 'A', z: -1, cRef: 1000 }, { name: 'Na', z: 1, cRef: 1000 }, { name: 'e-', z: -1 }],
      materials: { water: { epsr: 0, species: { M: { mu0: -283e3, D: 1e-9 }, A: { mu0: -131e3, D: 2e-9 }, Na: { mu0: -262e3, D: 1.5e-9 } } },
        Pt: { conductor: { species: 'e-', conductivity: 9.4e6 } } },
      regions: [{ name: 'w', material: 'water', length: 4e-5, c0: salt }, { name: 'mid', material: 'Pt', length: 1e-7 }, { name: 'w2', material: 'water', length: 4e-5, c0: salt }],
      interfaces: { 'w|mid': face, 'mid|w2': face },
      contacts: { left: bath(salt, { reference: 'A', V: 0 }), right: { terminal: 'M', species: { M: 'equilibrium' }, phi: 'bulk', V: 0 } },
      grid: { hmax: 3e-6 },
    }).solve({ I: { right: 0 } });
    assert.ok(r.ok, r.reason);
    const phi = (-131e3 + RT * Math.log(salt.A / 1000)) / FARADAY;
    const expected = phi + (-283e3 + RT * Math.log(c / 1000)) / (z * FARADAY);
    assert.ok(Math.abs(r.terminals.right.V - expected) < 1e-10, `${r.terminals.right.V} vs ${expected} V`);
    for (const [name, value] of Object.entries(salt)) {
      r.c[name].forEach((x, i) => { if (r.region[i] === 2) assert.ok(Math.abs(x / value - 1) < 1e-9, `${name} in w2: ${x}`); });
    }
  }
});
