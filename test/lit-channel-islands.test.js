// A lit GaAs bar, p⁺ source and drain around a 15 µm undoped channel under a gate (bench's combos/semi[6],
// the public oracle's N3: 31 roots), generating 32,334 mol/(m³·s) from a photon reservoir. Its channel's
// carriers sit at n_i ~ 1e-12 mol/m³ in the dark, their levels set only by leaks to the p⁺ ends: an
// island, which the first factor's probe sees and the plain rows don't. Cold, Newton stalls under the
// whole light; the light homotopy is the route, and before it never ramped: its dimmest stage (1e-30 of
// G) converged plainly to a state that Kirchhoff refused (−2.4e-26 A/m² out of both ends, where that
// dim device solves to ±9.2e-29), and the policy's retry on the island rows wasn't the homotopy's.
// Second routes: 1.26 (−0.320181 A/m² at the gate's 0.3645 V, six printed digits), a ramp in G by edit
// and carry, each solved from the last (the oracle's), the same G as `light`, and a gauge of the device
// (every terminal 0.125 V lower), which moves no current.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

const GaAs = { T: 300, epsr: 13.1, species: { 'e-': { D: 0.021974199818470205, mu0: 0, cRef: 0.7804533615717079 }, 'h+': { D: 0.0010340799914574212, mu0: 137395.11294359344, cRef: 11.623773470216928 } } };
const ohmic = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
const G = 32334.021248127094, photon = 195286.31221757943; // mol/(m³·s); the photon's μ, J/mol (2.02 eV)
const generation = (g) => ({ equation: 'photon = e- + h+', fixed: { photon }, kf: { GaAs: g } });
const bar = ({ g = G, light, V = 0 } = {}) => ({
  T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { GaAs },
  regions: [
    { name: 'source', material: 'GaAs', length: 8.070088008484615e-7, grid: { hmin: 1.1192619439542468e-9, hmax: 3.545318009845035e-8, ratio: 1.1303502076584846 }, fixedCharge: -224304.72876000003 },
    { name: 'channel', material: 'GaAs', length: 0.00001504385834692319, grid: { hmin: 3.760964586730797e-8, hmax: 1.5580961488580325e-7, ratio: 1.1476654762867837 } },
    { name: 'drain', material: 'GaAs', length: 8.070088008484615e-7, grid: { hmin: 1.1388790394841978e-9, hmax: 2.1874504441988267e-8, ratio: 1.1968534003291278 }, fixedCharge: -224304.72876000003 },
  ],
  contacts: { left: ohmic(V), right: ohmic(V) },
  bulkReactions: [
    { equation: 'e- + h+ = 0', srh: { GaAs: { tauN: 4.7492533672394826e-7, tauP: 4.283740870633448e-7 } } },
    ...(light ? [] : [generation(g)]),
  ],
  ...(light && { light: { lamp: { material: 'GaAs', rate: g } } }),
  ports: { gate: { region: 'channel', V, area: 68952120.06019294, capacitance: { C: 0.00043027049091086075, zeroCharge: -0.4231201261281967 } } },
});
const gate = 0.3645414907564988;

test('a lit GaAs channel under a gate solves cold, where a ramp in the light by carry and 1.26 land', () => {
  const cold = compile(bar()).solve({ V: { gate } });
  assert.ok(cold.ok, cold.reason);
  assert.ok(cold.diagnostics.light?.scale === 1, `reached by the light homotopy: ${JSON.stringify(cold.diagnostics.light)}`);
  const J = cold.terminals.left.current;
  // 1.26's −0.320181 A/m², to its six printed digits
  assert.ok(Math.abs(J + 0.320181) <= 5e-7, `left ${J} A/m², 1.26 −0.320181`);
  // the ramp: G × 1e-4 solves cold, then each tenfold (and a threefold) step from the last, carried
  let dev = compile(bar({ g: 1e-4 * G })), s = dev.solve({ V: { gate } });
  assert.ok(s.ok, s.reason);
  for (const f of [1e-3, 1e-2, 0.1, 0.3, 1]) {
    const next = dev.edit({ bulkReactions: bar({ g: f * G }).bulkReactions });
    const r = next.solve({ from: next.carry(s) });
    assert.ok(r.ok, `ramp at G × ${f}: ${r.reason}`);
    dev = next; s = r;
  }
  const RT = 8.314462618 * 300;
  let dmu = 0;
  for (const sp of ['e-', 'h+']) for (let i = 0; i < cold.mu[sp].length; i++) dmu = Math.max(dmu, Math.abs(cold.mu[sp][i] - s.mu[sp][i]) / RT);
  assert.ok(dmu <= 1e-9, `the same state node by node: max |Δμ|/RT ${dmu}`);
  assert.ok(Math.abs(J - s.terminals.left.current) <= 1e-8 * Math.abs(J), `cold ${J} vs ramp ${s.terminals.left.current} A/m²`);
});

test('the lit channel as light, and a gauge of it, solve cold to the same current', () => {
  const lit = compile(bar({ light: true })).solve({ V: { gate } });
  assert.ok(lit.ok, lit.reason);
  // (the reservoir's reverse rate, e^{−(2.02 eV − qV_split)/kT}, is the only difference: far below Newton's tolerance)
  const J = -0.3201806049437437; // the reservoir's cold answer (the test above holds it to the ramp)
  assert.ok(Math.abs(lit.terminals.left.current - J) <= 1e-8 * Math.abs(J), `light ${lit.terminals.left.current} A/m²`);
  // every terminal 0.125 V lower, the gate still 0.3645 V above the contacts (corpus 006190: refused
  // after the first fix, which took the island rows only where the dim start needed them)
  const gauged = compile(bar({ V: -0.125 })).solve({ V: { gate: gate - 0.125 } });
  assert.ok(gauged.ok, gauged.reason);
  assert.ok(Math.abs(gauged.terminals.left.current - J) <= 1e-8 * Math.abs(J), `gauged ${gauged.terminals.left.current} A/m²`);
});
