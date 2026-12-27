// What an AI writing its first page got wrong with nothing said, or was refused without being told what to write (Neon, a cold author of five
// live() pages, 12 Dec 2026).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY } from '../src/index.js';
import { live, aqueous, bath, hodgkinHuxley, unitWarnings, describe, check, statusLine } from '../src/kit.js';

const ok = (r, what = '') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const gel = (fixedCharge) => ({
  T: 298.15, library: [aqueous(['Na+', 'Cl-'], { epsr: 0 })],
  regions: [{ name: 'left', material: 'water', length: 1e-5, c0: { 'Na+': 50, 'Cl-': 50 } }, { name: 'gel', material: 'water', length: 1e-5, fixedCharge, c0: { 'Na+': 50, 'Cl-': 50 } }, { name: 'right', material: 'water', length: 1e-5, c0: { 'Na+': 50, 'Cl-': 50 } }],
  contacts: { left: bath({ 'Na+': 50, 'Cl-': 50 }, { reference: 'phi', V: 0 }), right: bath({ 'Na+': 50, 'Cl-': 50 }, { reference: 'phi', V: 0 }) },
});
const axon = (T, gatesAt = T) => {
  const hh = hodgkinHuxley({ T: gatesAt }), out = { 'Na+': 440, 'K+': 20, 'Cl-': 460 }, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 450 };
  return { T, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T })], regions: [{ name: 'in', material: 'water', length: 1e-6, c0: inside }, { name: 'out', material: 'water', length: 1e-6, c0: out }],
    interfaces: { 'in|out': { capacitance: { C: 0.01 }, diffuse: { epsr: 78 }, ...hh, gating: { ...hh.gating, inside: 'in' } } }, contacts: { left: bath(inside, { reference: 'phi', V: 0 }), right: bath(out, { reference: 'phi', V: 0 }) } };
};
const units = (def) => unitWarnings(def).map((w) => w.code);

test('a membrane\'s fixed charge typed in mol/m³: it is said, with what to write; and written so, or a semiconductor\'s, nothing is', () => {
  const said = unitWarnings(gel(-100)); assert.deepEqual(said.map((w) => [w.code, w.where]), [['units.charge', 'regions[1].fixedCharge']]);
  assert.match(said[0].fix, /100 \* FARADAY/); assert.match(describe(gel(-100)), /fixedCharge is C\/m³/);
  // (Donnan's, −25.69 mV·asinh(1): the number the slip hides)
  const r = ok(compile(gel(-100 * FARADAY)).solve()), k = r.region.findIndex((n, q) => q > 2 && r.region[q - 3] === n && r.x[q] > 1.4e-5); assert.ok(Math.abs(r.phi[k] - r.phi[0] + 0.0226448) < 1e-5, `${r.phi[k] - r.phi[0]}`);
  for (const q of [-100 * FARADAY, -1 * FARADAY, 0, undefined, { x: [0, 1e-5, 2e-5], values: [0, -10 * FARADAY, 0] }]) assert.deepEqual(units(gel(q)), [], String(q));
});

test('a nerve warmed without its gates: their temperature is said, and the one edit that takes both', () => {
  assert.deepEqual([units(axon(279.45)), units(axon(298.15)), units(axon(298.15, 279.45))], [[], [], ['units.gates']]);
  const [w] = unitWarnings(axon(298.15, 279.45));
  assert.match(w.message, /rates for 279.* K, in a device at 298.* K, where they are 7\.8\d* times faster\. /); assert.match(w.fix, /write the gates of hodgkinHuxley\(\{ T: 298\.15 \}\)/);
});

test('a nerve warmed by an edit of T alone says so on every result, once a membrane; with its gates in the same edit, or barely warmed, nothing', async () => {
  const T0 = 279.45, warm = 293.15, gates = 'interfaces/in|out/gates', cold = compile(axon(T0)), told = (r) => ok(r).warnings.filter((w) => !w.note).map((w) => w.code);
  assert.deepEqual(told(cold.solve()), []);
  const left = cold.edit({ T: warm }), rest = left.solve(), [w] = rest.warnings;
  for (const r of [rest, left.advance({ from: rest, by: 1e-5 }), left.edit({ 'interfaces/in|out/capacitance/C': 0.02 }).solve()]) assert.deepEqual(told(r), ['units.gates']);
  assert.ok(statusLine(rest).includes(`${(3 ** ((warm - T0) / 10)).toFixed(1)} times faster`), statusLine(rest)); // (Hodgkin and Huxley's own Q₁₀)
  assert.equal(check(rest).text.split('(units.gates)').length, 2); assert.equal(describe(left.definition).split('(units.gates)').length, 2, 'said once');
  // the fix it gives, taken as written
  const patch = Function('hodgkinHuxley', `return ({ T: ${warm}, ${/\((')?(interfaces.*)\)/.exec(w.fix).slice(1).join('')} })`)(hodgkinHuxley);
  assert.deepEqual(Object.keys(patch), ['T', gates]);
  for (const dev of [cold.edit(patch), left.edit({ [gates]: patch[gates] }), cold.edit({ T: T0 + 0.4 })]) assert.deepEqual(told(dev.solve()), []);
  // a gate of the page's own beside their three: the fix keeps it, as the K⁺ channel needs
  const hh = hodgkinHuxley({ T: T0 }), a = { alpha: { type: 'exp', rate: 50, midpoint: -0.05, scale: 0.02 }, beta: { type: 'exp', rate: 50, midpoint: -0.05, scale: -0.02 } };
  const mine = cold.edit({ [gates]: { ...hh.gates, a }, 'interfaces/in|out/species/K+/gates': { n: 4, a: 1 } }), [more] = mine.edit({ T: warm }).solve().warnings;
  const kept = Function('hodgkinHuxley', 'gates', `return ({ T: ${warm}, ${/\(('interfaces.*\}), with/.exec(more.fix)[1]} })`)(hodgkinHuxley, mine.definition.interfaces['in|out'].gates);
  assert.deepEqual(told(mine.edit(kept).solve()), []);
  // a port's gates; and live()
  const each = hodgkinHuxley({ T: T0, area: 1e4 }), c = { 'Na+': 50, 'K+': 400, 'Cl-': 450 }, port = compile({ T: warm, library: [aqueous(Object.keys(c), { epsr: 0 })], regions: [{ name: 'axon', material: 'water', length: 1e-3, c0: c }],
    ports: { m: { region: 'axon', V: 0, area: 1e4, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: { 'Na+': 440, 'K+': 20, 'Cl-': 460 }, reference: 'phi' }, gates: each.gates, species: each.species } } });
  const [p] = port.advance({ by: 1e-5 }).warnings; assert.ok(p.code === 'units.gates' && p.fix.includes("'ports/m/gates': hodgkinHuxley({ T: 293.15 }).gates"), p.fix);
  const lv = live(axon(T0)); await lv.ready;
  try { const { result } = await lv.edit({ T: warm }); assert.deepEqual(told(result), ['units.gates']); assert.deepEqual(told((await lv.edit(patch)).result), []); } finally { lv.close(); }
});

test('live(): two edits in one tick that only hold together are taken together, in either order, and one refused alone is refused still', async () => {
  const lv = live(gel(-100 * FARADAY)); await lv.ready;
  try {
    const [a, b] = await Promise.all([lv.edit({ 'contacts/right/bath/c/Na+': 80 }), lv.edit({ 'contacts/right/bath/c/Cl-': 80 })]);
    for (const { info, result } of [a, b]) { assert.equal(info.failed, false, info.reason); assert.ok(Math.abs(result.c['Na+'].at(-1) - 80) < 1e-6); }
    const [c, d] = await Promise.all([lv.edit({ 'contacts/right/bath/c/Na+': 90 }), lv.edit({ 'regions/gel/length': 1.1e-5 })].map((p) => p.catch((e) => ({ refused: e.message }))));
    assert.ok(c.refused?.includes('not neutral') || c.info?.failed, JSON.stringify(c.info ?? c)); assert.equal(d.info?.failed, false, d.refused);
  } finally { lv.close(); }
});

test('live(): an edit in the middle of a transient, and in the same tick a set() to the drive it has: the transient goes on', async () => {
  const lv = live(gel(-100 * FARADAY)); await lv.ready;
  try {
    await lv.set({ V: { right: 0.05 } }); const first = await lv.advance({ by: 1e-6 }); assert.equal(first.info.failed, false);
    const [e] = await Promise.all([lv.edit({ 'regions/gel/fixedCharge': -120 * FARADAY }), lv.set({ V: { right: 0.05 } })]);
    assert.equal(e.info.start, 'carried'); assert.equal(e.result.kind, 'carry');
  } finally { lv.close(); }
});
