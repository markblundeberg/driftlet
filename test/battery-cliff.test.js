// A battery particle whose measured voltage drops sharply between two flat stretches (a spinel's, a lithium titanate's end): what it holds is the charge
// that passed, to rounding; and a current switched on lands where a fast ramp to it does, however slow the reaction is at that filling.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { ramp } from '../src/kit.js';
import { ocvTable, tableZeta } from '../src/ocv.js';
import { FARADAY as F } from '../src/constants.js';

const VT = 0.025692579, VT_ = (8.31446261815324 * 298.15) / F, L = 5e-6, cMax = 3e4, skin = 5e-8;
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

// (its exchange current up there 1e-9 to 1e-18 of its usual: read through the metal's conductance the reaction was rounding, and a rest a quarter of a volt off,
// refused, or, the retries loosing the electrolyte and holding the end no contact is on, a thrown "the electrostatic potential floats")
test('a battery rests on its own curve at every filling, up a cliff and down it, cold, warm and behind a resistance', () => {
  for (const drop of [0.5, 1.8, 2.6, 3.9]) for (const theta of [0.05, 0.2, 0.36, 0.5, 0.64, 0.8, 0.95]) {
    const dev = particle({ drop, theta, k0: 1e-6 }), { x, E } = curve(drop), at = `a drop of ${drop} V, ${theta} full`;
    // its curve there: the table read by the law itself
    const p = ocvTable({ x, E }, -3 * F, 8.31446261815324 * 298.15, 'ocv', (m) => assert.fail(m)), V = 3 - VT_ * tableZeta(p, 0, theta)[0];
    const cold = dev.solve({ I: { right: 0 } }), warm = dev.solve({ from: cold, I: { right: 0 } }), loaded = dev.solve({ from: cold, V: { right: V }, R: { right: 1e3 } });
    for (const [how, s] of [['cold', cold], ['warm', warm], ['behind 1000 Ω·m²', loaded]]) {
      assert.ok(s.ok, `${at}, ${how}: ${s.detail ?? s.reason}`);
      assert.ok(Math.abs(s.terminals.right.V - V) < 1e-9, `${at}, ${how}: ${s.terminals.right.V} V, its curve ${V}`);
      assert.deepEqual(s.warnings.filter(({ code }) => code === 'solve.unbounded'), []);
    }
  }
});

// (no steady current can pass a battery, so whatever the resistance its voltage is the source's. A reaction this fast cancelled to rounding in its terminal's
// row and 1/R with it: up to 0.7 V off, ok and unwarned)
test('a battery behind a resistance, however large, rests at its source\'s voltage, its reaction fast or slow', () => {
  for (const k0 of [1e-6, 1e6]) for (const [drop, theta, by] of [[2.6, 0.8, -0.3], [2.6, 0.8, 0.7], [1, 0.64, -0.3], [2.6, 0.2, 0.02]]) {
    const V = particle({ drop, theta, k0 }).solve({ I: { right: 0 } }).terminals.right.V + by;
    for (const R of [1e3, 1e9, 1e13]) {
      const s = particle({ drop, theta, k0 }).solve({ V: { right: V }, R: { right: R } });
      assert.ok(s.ok, `k0 ${k0}, ${theta} full, ${R} Ω·m²: ${s.detail}`);
      assert.ok(Math.abs(s.terminals.right.V - V) < 1e-9 && Math.abs(s.terminals.right.current) < 1e-12, `k0 ${k0}, ${theta} full, ${R} Ω·m²: ${s.terminals.right.V - V} V from its source, ${s.terminals.right.current} A/m²`);
    }
  }
});

// (the collector's reading of it is under the metal's rounding: "couldn't work out the impedance" at every frequency. The exchange current the other way: a
// switched current's overpotential, η = 2·(RT/F)·ln(I/i₀))
test('a battery\'s impedance up a cliff is its reaction\'s resistance, (RT/F)/i₀, its exchange current as Tafel\'s law reads it', () => {
  for (const drop of [1, 1.8, 2.6, 3.6]) {
    const dev = particle({ drop, theta: 0.2, k0: 1e-6 }), rest = dev.solve({ I: { right: 0 } }), V0 = rest.terminals.right.V, held = dev.solve({ from: rest, V: { right: V0 } });
    const eta = dev.advance({ from: rest, by: 1e-9, I: { right: 1 }, promise: false }).terminals.right.V - V0, i0 = Math.exp(-eta / (2 * VT_));
    const Z = dev.impedance({ from: held, terminal: 'right', f: [1e3, 1e5] });
    assert.ok(Z.ok, `a drop of ${drop} V: ${Z.detail}`);
    for (const re of Z.Z.re) assert.ok(Math.abs(re / (VT_ / i0) - 1) < 1e-4, `a drop of ${drop} V: ${re} Ω·m², Tafel's ${VT_ / i0}`);
  }
});

// (lithium's whole stretch is held there by that reaction alone: every row passes wherever it sits, and Newton's walk along it ended by luck, 11 of 69 such
// sweeps refused by an ulp of where they began)
test('a slider takes a battery over its cliff at a held voltage, wherever to the last digit it starts', () => {
  for (const [drop, k0] of [[1.8, 1e-6], [3.9, 1e-6], [3.9, 1e-8]]) {
    const dev = particle({ drop, theta: 0.3, k0 }), V0 = dev.solve({ I: { right: 0 } }).terminals.right.V, { x, E } = curve(drop);
    const p = ocvTable({ x, E }, -3 * F, 8.31446261815324 * 298.15, 'ocv', (m) => assert.fail(m));
    for (let u = -4; u <= 4; u++) {
      let s = dev.solve({ V: { right: V0 * (1 + u * Number.EPSILON) } });
      for (let k = 1; k <= 20 && s.ok; k++) s = dev.solve({ from: s, V: { right: V0 - 0.0953 * k } });
      assert.ok(s.ok, `a drop of ${drop} V, from ${u} ulps off: ${s.detail}`);
      const at = 3 - VT_ * tableZeta(p, 0, s.c.Li[0] / cMax)[0];
      assert.ok(Math.abs(at - s.terminals.right.V) < 1e-9, `a drop of ${drop} V, from ${u} ulps off: filled to ${at} V at ${s.terminals.right.V}`);
    }
  }
});

// (a correction no double reaches, so that every start is tried: one of them looses each terminal but the first, and is no device here)
test('a battery no start solves is refused, not thrown at: the starts it tries are its own', () => {
  const s = particle({ drop: 2.6, theta: 0.2, k0: 1e-6 }).solve({ I: { right: 0 }, numerics: { stepTol: 1e-30 } });
  assert.equal(s.ok, false);
  assert.match(s.detail, /Newton/);
});
