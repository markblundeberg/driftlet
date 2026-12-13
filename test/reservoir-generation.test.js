// A photon reservoir is a light: `{ equation: 'photon = e- + h+', fixed: { photon: 3 eV }, kf: { Si: G } }`
// (definition.md's spelling) generates at G while the photon's μ sits far above the gap, the same problem as
// `light: { lamp: { material: 'Si', rate: G } }` but for the reverse rate, e^{−(3 eV − qV_split)/kT}, some
// 1e-36 of it. So the second route is `light` at the same rate, and the closed form under both: with
// L_n = √(D_n τ) = 630 µm ≫ W = 200 µm and both ends absorbing, half the pairs reach the junction,
// J_sc ≈ F·G·W/2. Before (the oracle's F3, 2.0/oracle-fixes-b), the reservoir at G = 20 mol/(m³·s), about
// one sun, was refused ("Newton stalled … worst row φ at x = 301 nm") where light solved: the light
// homotopy ramped lights alone, so a reservoir's generation got none (1.x ramped both: its generation).
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const F = 96485.33212;
// an n⁺/p silicon cell (0.3 µm 1e19 n⁺, 200 µm 1e16 p, τ = 100 µs), both contacts ohmic at 0 V (1.x
// data.test's dV_oc/dT cell, the oracle's corpus 000601)
const Si = { T: 295, epsr: 11.9, species: { 'e-': { D: 0.00397146117946008, mu0: 0, cRef: 45.337573311025054 }, 'h+': { D: 0.0011870410664946303, mu0: 108185.83901528052, cRef: 16.83967008695216 } } };
const ohmic = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
const cell = (extra) => ({
  T: 295, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si },
  regions: [{ name: 'emitter', material: 'Si', length: 3e-7, fixedCharge: 1602176.634 }, { name: 'base', material: 'Si', length: 2e-4, fixedCharge: -1602.1766340000001 }],
  contacts: { left: ohmic(0), right: ohmic(0) },
  grid: { hmin: 1e-9, hmax: 2e-6 },
  ...extra,
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 602214.076 } }, ...(extra.bulkReactions ?? [])],
});
const eV3 = 289455.99636993004; // 3 eV, J/mol

test('a photon reservoir at one sun solves as light at the same rate does: J_sc the same, ≈ F·G·W/2', () => {
  const G = 20;
  const reservoir = compile(cell({ bulkReactions: [{ equation: 'photon = e- + h+', fixed: { photon: eV3 }, kf: { Si: G } }] })).solve({});
  assert.ok(reservoir.ok, reservoir.reason);
  const lit = compile(cell({ light: { lamp: { material: 'Si', rate: G } } })).solve({});
  assert.ok(lit.ok, lit.reason);
  const J = reservoir.terminals.left.current, Jl = lit.terminals.left.current;
  // the reverse rate is e^{−(3 − 0.6) eV / kT} ≈ 1e-41 of G: the two problems agree to Newton's tolerance
  assert.ok(Math.abs(J - Jl) <= 1e-8 * Math.abs(Jl), `reservoir ${J} vs light ${Jl} A/m²`);
  const closed = (F * G * 2e-4) / 2; // 192.97 A/m²
  assert.ok(Math.abs(Math.abs(J) - closed) <= 0.01 * closed, `J_sc ${J} against F·G·W/2 = ${closed}`);
  assert.ok(reservoir.diagnostics.light, 'reached by the light homotopy (its diagnostics)');
});
