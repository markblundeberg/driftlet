// A battery run past full, or past empty, on a page: frames with a budget, the current then let go. Its surface fills (or empties) and no voltage carries the
// current on, so the run ends there, saying which limit and how much it takes; and the state it ended on can be gone on from.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, retime } from '../src/index.js';
import { aqueous } from '../src/kit.js';
import { FARADAY as F } from '../src/constants.js';
import { wider, rng, hash } from '../bench/families.js';

// (lithium in a film whose ions attract, g −2.4, its chemical diffusion 0.4 of D half full: the insertion demo's)
const D = 1e-15, L = 2e-6, cMax = 2e4, g = -2.4;
const film = (theta) => compile({
  T: 298.15,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D, mu0: -293300, cMax, g } } } },
  regions: [{ name: 'host', material: 'host', length: L, c0: { Li: theta * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: 3.1 } },
  ports: { electrolyte: { region: 'host', window: [0, 5e-9], terminal: 'Li+', area: 1 / 5e-9, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 7.1e-5 }] } },
  grid: { hmin: 5e-9, hmax: 4e-8, ratio: 1.1 },
});
const filled = (s) => s.x.reduce((t, _, j) => t + (s.c.Li[j] * ((j < s.x.length - 1 ? s.x[j + 1] - s.x[j] : 0) + (j ? s.x[j] - s.x[j - 1] : 0))) / 2, 0) / (cMax * L);
// frames of a page until one is refused: the states, and the refusal. (A clock that counts, so that a budget of 0 is one attempt a frame on any machine)
const counting = (t) => { let reads = 0; t.mock.method(globalThis.performance, 'now', () => reads++); };
function frames(dev, from, call, most = 20000) {
  const states = [from];
  for (let k = 0; k < most; k++) { const r = dev.advance({ from: states.at(-1), promise: false, ...call }); if (!r.ok) return { states, r }; states.push(r); if (r.done && call.to !== undefined) return { states, r }; }
  throw new Error('no end');
}
const END = { full: -2, empty: 2 };

test('attempt by attempt, a battery comes to its limit as in one call: the same limit, in the same words, at the same time', (t) => {
  counting(t);
  for (const [end, I] of Object.entries(END)) {
    const dev = film(0.03), rest = dev.solve({ I: { right: 0 } }), call = { to: 1e4, I: { right: I } }, one = dev.advance({ from: rest, promise: false, ...call }), { r, states } = frames(dev, rest, { ...call, budgetMs: 0 });
    assert.equal(one.code, 'limit.full');
    assert.match(one.reason, new RegExp(`^The Li sites at the left end of region 'host' are ${end} at t = `));
    assert.deepEqual([r.code, r.reason], [one.code, one.reason], end);
    assert.match(r.detail, /^the held current has (filled|emptied) /, 'and first in the author\'s words, the steps after');
    assert.ok(states.length > 100, `${states.length} frames`);
  }
});

// (the steps after a jump start under the clock's resolution there, 1.5e-11 s: a frame cut among them was refused, advance.clock, at its first)
test('attempt by attempt, a jump late on the clock is followed as in one call', (t) => {
  counting(t);
  const plate = { V: 0, capacitance: { C: 0.2, zeroCharge: 0 }, species: { 'Na+': 'blocked', 'Cl-': 'blocked' } };
  const dev = compile({ T: 298.15, library: [aqueous(['Na+', 'Cl-'])], regions: [{ name: 'water', material: 'water', length: 1e-6, c0: { 'Na+': 100, 'Cl-': 100 } }], contacts: { left: plate, right: plate }, grid: { hmin: 3e-10, hmax: 5e-8 } });
  const late = retime(dev.advance({ from: dev.solve(), by: 0 }), 1e5), call = { to: 1e5 + 1e-3, V: { right: 0.1 } }, one = dev.advance({ from: late, promise: false, ...call }), { states, r } = frames(dev, late, { ...call, budgetMs: 0 });
  assert.ok(one.ok && r.ok && r.done && states.length > 100, r.detail);
  assert.ok(Math.abs(r.terminals.right.charge / one.terminals.right.charge - 1) < 1e-6, `${r.terminals.right.charge} for ${one.terminals.right.charge} C/m²`);
});

test('the current let go, or turned round, from any state a page is left holding at the limit, and it rests at its own voltage', (t) => {
  counting(t);
  for (const [end, I] of Object.entries(END)) {
    const dev = film(0.03), { states } = frames(dev, dev.solve({ I: { right: 0 } }), { by: 30, I: { right: I }, budgetMs: 4 });
    for (const back of [1, 2, 4]) {
      const s = states.at(-back), off = dev.advance({ from: s, by: 1e7, I: { right: 0 }, promise: false }), turned = dev.advance({ from: s, by: 0.1, I: { right: -I }, promise: false });
      assert.ok(off.ok && turned.ok, `${end}, ${back} from the last: ${off.detail ?? turned.detail}`);
      assert.ok(Math.abs(filled(off) - filled(s)) < 1e-9, `${end}: lithium kept, ${filled(off)} for ${filled(s)}`);
      const rest = dev.solve({ from: s, I: { right: 0 } });
      assert.ok(Math.abs(off.terminals.right.V - rest.terminals.right.V) < 1e-6, `${end}: ${off.terminals.right.V} V, at rest ${rest.terminals.right.V}`);
    }
  }
});

// (the steps there are shorter than the clock tells apart, and the last three times were handed on as a history that contradicts itself)
test('a cutoff met in the last moments before a limit leaves a state to go on from', () => {
  const dev = film(0.03), rest = retime(dev.solve({ I: { right: 0 } }), 1e3);
  for (const above of [4, 4.6, 4.9, 5.1]) {
    const r = dev.advance({ from: rest, by: 30, I: { right: 2 }, until: { V: { right: { above } } }, promise: false });
    assert.ok(r.ok && r.stopped, r.detail);
    for (const I of [0, 2]) { const on = dev.advance({ from: r, by: 1, I: { right: I }, promise: false }); assert.ok(I ? on.code === 'limit.full' : on.ok, `past ${above} V at ${I} A/m²: ${on.detail}`); }
  }
});

// (read through the metal's link, or at the reactions, whose two ways cancel there, the row for its V is rounding, and every step fails)
test('a battery fills through the cliffs of a measured curve, to its cutoff', () => {
  for (const k of [31284, 37331]) {
    const { def, plan } = wider.host(rng(hash('host') + k)), { I, of, low, cMax } = plan.cycle, dev = compile(def), rest = dev.solve({ I: { right: 0 } });
    const r = dev.advance({ from: rest, by: (1.2 * of) / I, I: { right: -I }, until: { V: { right: { below: Math.min(low, rest.terminals.right.V - 0.01) } } }, promise: false, numerics: { maxAttempts: 2000 } });
    assert.ok(r.ok && r.stopped, `${k}: ${r.detail}`);
    const held = (s) => s.x.reduce((t, x, j) => t + (s.c.Li[j] * ((s.x[j + 1] ?? x) - (s.x[j - 1] ?? x))) / 2, 0) / (cMax * s.x.at(-1));
    assert.ok(Math.abs(held(r) - held(rest) - (I * r.time) / of) < 1e-7, `${k}: ${held(r) - held(rest)} of the sites, ${(I * r.time) / of} passed`);
  }
});

// (with the ideal host's D the number said was 2.2 A/m² for the −2 that had filled it, 1.4 for −0.8)
test('the current a full surface is said to take is less than the one that filled it, and nears it as that is made small', () => {
  const dev = film(0.03), rest = dev.solve({ I: { right: 0 } });
  for (const [I, near] of [[-3, 0.4], [-2, 0.55], [-1, 0.9]]) {
    const r = dev.advance({ from: rest, by: 1e5, I: { right: I }, promise: false }), said = /it takes about (-[\d.]+) A\/m²/.exec(r.reason);
    assert.ok(r.code === 'limit.full' && said, r.reason);
    assert.ok(+said[1] / I < 1 && +said[1] / I > near, `${said[1]} A/m² said, of ${I}`);
    // by the integral of the film's own D(1 + gθ(1 − θ)), from its mean filling to full, in the steady parabola: 3·F·c_max·∫D dθ/L
    const mean = +/θ̄ = ([\d.]+),/.exec(r.detail)[1], N = 1000;
    let sum = 0;
    for (let k = 0; k < N; k++) { const x = mean + ((k + 0.5) * (1 - mean)) / N; sum += ((1 + g * x * (1 - x)) * (1 - mean)) / N; }
    assert.ok(Math.abs(+said[1] / ((-3 * F * cMax * D * sum) / L) - 1) < 0.02, `${said[1]} A/m²`);
  }
  // (within a few percent of the current, where the profile's bend tells: no number, rather than one that contradicts itself)
  const slow = dev.advance({ from: rest, by: 1e6, I: { right: -0.2 }, promise: false }), takes = +/a current of ([\d.]+) A/.exec(slow.detail)[1];
  assert.ok(slow.code === 'limit.full' && !/takes about/.test(slow.reason) && Math.abs(takes / 0.2 - 1) < 0.1, `${takes}: ${slow.reason}`);
});
