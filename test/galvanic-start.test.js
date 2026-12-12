// Two metals, each in its own salt, one ion crossing between: a galvanic cell at open circuit, solved cold. The far side's φ̂ has nothing but
// that ion to say where it stands (src/start.js tier 3a′); started at the near side's anchors instead, its ions read tens of RT off it,
// and a Zn | ZnSO₄ ⋮ CuSO₄ | Cu cell refused ("Newton stalled …") at any k₀, length or concentration but a dilute copper's.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, GAS_CONSTANT, FARADAY } from '../src/index.js';
import { aqueous, metal, half, ohmic, IONS } from '../src/kit.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, Z = { 'Zn2+': 2, 'Cu2+': 2, 'Ag+': 1, 'SO42-': 2, 'NO3-': 1 };
const E0 = (ion) => IONS[ion].mu0 / (Z[ion] * FARADAY);
// left metal, its ion, its concentration (mol/m³); the right's; the anion that crosses
function cell([mA, a, cA], [mC, c, cC], anion, { k0 = 1e-3, layer = false, length = 1e-4 } = {}) {
  const trace = 1e-6, face = (m, ion) => ({ ...(layer ? { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } } : { phi: 'uncharged' }), reactions: [{ ...half(`${ion} + ${Z[ion] > 1 ? `${Z[ion]} ` : ''}e- = ${m}(s)`, { [`${m}(s)`]: 0 }), k0 }] });
  const salt = (x, y) => ({ [a]: x, [c]: y, [anion]: (Z[a] * x + Z[c] * y) / Z[anion] });
  return compile({
    T, library: [aqueous([a, c, anion], { epsr: 0 }), metal(mA), metal(mC)],
    regions: [{ name: 'A', material: mA, length: 1e-6 }, { name: 'a', material: 'water', length, c0: salt(cA, trace) }, { name: 'c', material: 'water', length, c0: salt(trace, cC) }, { name: 'C', material: mC, length: 1e-6 }],
    interfaces: { 'A|a': face(mA, a), 'a|c': { species: { [a]: 'blocked', [c]: 'blocked', [anion]: { type: 'conductance', G: 1e4 } } }, 'c|C': face(mC, c) },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
  });
}
// at rest the crossing anion is at one level, and each metal at its own ion's Nernst potential against it
const nernst = ([, a, cA], [, c, cC], anion) => E0(c) - E0(a) + VT * (Math.log(cC / 1000) / Z[c] - Math.log(cA / 1000) / Z[a] + Math.log((Z[c] * cC) / (Z[a] * cA)) / Z[anion]);

const zinc = (c = 1000) => ['Zn', 'Zn2+', c], copper = (c = 1000) => ['Cu', 'Cu2+', c], silver = (c = 1000) => ['Ag', 'Ag+', c];
const cells = {
  'zinc and copper, 1 M each': [zinc(), copper(), 'SO42-'], 'dilute copper': [zinc(), copper(10), 'SO42-'], 'dilute zinc': [zinc(10), copper(), 'SO42-'],
  'both at 1 mM': [zinc(1), copper(1), 'SO42-'], 'zinc and silver': [zinc(), silver(), 'NO3-'], 'copper and silver': [copper(), silver(), 'NO3-'],
  'the copper on the left': [copper(), zinc(), 'SO42-'], 'a slow couple': [zinc(), copper(), 'SO42-', { k0: 1e-8 }], 'double layers at both metals': [zinc(), copper(), 'SO42-', { layer: true }],
};
for (const [name, [left, right, anion, options]] of Object.entries(cells)) {
  test(`a galvanic cell solved cold at open circuit, ${name}: Nernst's voltage`, () => {
    const dev = cell(left, right, anion, options), want = nernst(left, right, anion), r = dev.solve({ I: { right: 0 } });
    assert.ok(r.ok, r.reason);
    assert.ok(Math.abs(r.terminals.right.V - want) < (options?.layer ? 1e-3 : 1e-6), `${r.terminals.right.V} V against ${want}`);
    if (options?.layer) return;
    // and stepped from its c0 with a current through it, without a solve before
    const run = dev.advance({ by: 1e-3, I: { right: -1 } });
    assert.ok(run.ok, run.reason);
    assert.ok(run.terminals.right.V < want, `${run.terminals.right.V} V delivering 1 A/m²`);
  });
}
