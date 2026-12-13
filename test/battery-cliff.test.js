// A battery particle whose measured voltage drops sharply between two flat stretches (a spinel's, a lithium titanate's end): what it holds is the charge
// that passed, to rounding; and a current switched on lands where a fast ramp to it does, however slow the reaction is at that filling.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { ramp } from '../src/kit.js';
import { FARADAY as F } from '../src/constants.js';

const VT = 0.025692579, L = 5e-6, cMax = 3e4, skin = 5e-8;
// (read to a millivolt at 32 fillings, as off a paper's figure: a corner in dθ/dE at each)
const curve = (drop) => { const x = Array.from({ length: 32 }, (_, k) => (k + 0.5) / 32); return { x, E: x.map((v) => Math.round((3 - 0.5 * drop * Math.tanh((v - 0.5) / 0.02) - 0.02 * v - 0.3 * VT * Math.log(v / (1 - v))) * 1e3) / 1e3) }; };
const particle = ({ drop, theta, k0 }) => compile({
  T: 298.15,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 10 }, inserted: { Li: { D: 1e-14, mu0: -3 * F, cMax, ocv: curve(drop) } } } },
  regions: [{ name: 'particle', material: 'host', length: L, c0: { Li: theta * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: 3 } },
  ports: { electrolyte: { region: 'particle', window: [0, skin], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0 }] } },
  grid: { hmin: 2e-8, hmax: 2e-7, ratio: 1.2 },
});
// mol/m² of lithium, read from the profile a page draws
const lithium = ({ x, c }) => x.reduce((t, _, j) => t + c.Li[j] * ((j < x.length - 1 ? x[j + 1] - x[j] : 0) + (j ? x[j] - x[j - 1] : 0)) / 2, 0);

test('what a particle holds is the charge that passed, to rounding, across its curve\'s cliff and back', () => {
  const dev = particle({ drop: 1, theta: 0.3, k0: 1e-5 }), I = 2, frame = (0.02 * F * cMax * L) / I;
  let s = dev.solve({ I: { right: 0 } }), worst = 0, steps = 0;
  for (const sign of [-1, 1]) for (let k = 0; k < 20; k++) {
    const a = dev.advance({ from: s, by: frame, I: { right: sign * I }, promise: false, numerics: { maxAttempts: 1000 } });
    assert.ok(a.ok, `${sign < 0 ? 'discharge' : 'charge'}, frame ${k}: ${a.detail ?? a.reason}`);
    worst = Math.max(worst, Math.abs(lithium(s) - lithium(a) - (sign * I * frame) / F) / (cMax * L)); steps += a.diagnostics.accepted;
    s = a;
  }
  assert.ok(worst < 1e-12, `a frame's lithium is off its charge by ${worst.toExponential(2)} of the sites, in ${steps} steps`);
});

test('a current switched on lands where a fast ramp to it does, the reaction 1e10 times slower up the cliff than at its foot', () => {
  for (const drop of [1.2, 1.5, 1.8]) {
    const dev = particle({ drop, theta: 0.2, k0: 1e-6 }), rest = dev.solve({ I: { right: 0 } }), by = 1;
    for (const I of [1, -1, 1e-3]) {
      const at = (wave) => dev.advance({ from: rest, by, I: { right: wave }, promise: false }), step = at(I), slow = at(ramp({ from: 0, to: I, duration: 1e-6 }));
      assert.ok(slow.ok && step.ok, `a drop of ${drop} V, ${I} A/m²: ${step.detail ?? step.reason ?? slow.detail}`);
      assert.ok(Math.abs(step.terminals.right.V - slow.terminals.right.V) < 1e-6, `a drop of ${drop} V, ${I} A/m²: ${step.terminals.right.V} V switched, ${slow.terminals.right.V} ramped`);
    }
  }
});

test('a current switched on obeys Tafel\'s law however small the exchange current: 2·(RT/F)·ln 10 a decade, down to 1e-18 of the current set', () => {
  for (const drop of [1, 1.8, 2.6, 3.6, 3.9]) {
    const dev = particle({ drop, theta: 0.2, k0: 1e-6 }), rest = dev.solve({ I: { right: 0 } });
    const V = (I) => { const r = dev.advance({ from: rest, by: 1e-9, I: { right: I }, promise: false }); assert.ok(r.ok, `a drop of ${drop} V, ${I} A/m²: ${r.detail ?? r.reason}`); return r.terminals.right.V; };
    for (const sign of [1, -1]) assert.ok(Math.abs(sign * (V(sign) - V(0.1 * sign)) - 2 * VT * Math.log(10)) < 2e-6, `a drop of ${drop} V: ${sign * (V(sign) - V(0.1 * sign))} V a decade`);
  }
});
