// A region's c0 is where a cold start begins: edit takes a new one, and a carried state, which keeps what it holds, says so,
// or is refused where nothing feeds the species and every solve from it would hold the old amount unsaid.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, half, live, metal, ohmic, statusLine } from '../src/kit.js';

const T = 298.15, salt = (c) => ({ 'K+': c, 'Cl-': c }), phi = { reference: 'phi' };
const film = (c, sealed) => ({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 'film', material: 'water', length: 1e-5, c0: salt(c) }],
  contacts: { left: bath(salt(c), { ...phi, V: 0 }), ...(!sealed && { right: bath(salt(c), { ...phi, V: 0 }) }) } });
// a closed cell between two silver plates, which pass Ag⁺ alone: how much nitrate it holds, and so how much salt, is the c0's
const silver = (c) => ({ 'Ag+': c, 'NO3-': c });
const cell = (c) => ({ T, library: [aqueous(['Ag+', 'NO3-'], { epsr: 0 }), metal('Ag')], regions: [{ name: 'a', material: 'Ag', length: 1e-6 }, { name: 'film', material: 'water', length: 1e-5, c0: silver(c) }, { name: 'b', material: 'Ag', length: 1e-6 }],
  interfaces: Object.fromEntries(['a|film', 'film|b'].map((f) => [f, { phi: 'uncharged', reactions: [{ ...half('Ag+ + e- = Ag(s)', { 'Ag(s)': 0 }), k0: 1, alpha: 0.5 }] }])), contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) } });
const middle = (r) => (r.c['NO3-'] ?? r.c['Cl-'])[r.x.findIndex((x) => x > 5e-6)];
const ok = (r) => (assert.equal(r.ok, true, r.reason), r);

test('edit takes a new c0, by its path, a species of it or the region whole: the device compiled afresh', () => {
  const dev = compile(cell(10)), fresh = compile(cell(40));
  const whole = { ...dev.definition.regions[1], c0: silver(40) };
  for (const patch of [{ 'regions/film/c0': silver(40) }, { 'regions/film/c0/Ag+': 40, 'regions/film/c0/NO3-': 40 }, { 'regions/film': whole }]) {
    const next = dev.edit(patch);
    assert.deepEqual(next.definition, fresh.definition);
    assert.ok(Math.abs(middle(ok(next.solve({ V: { right: 0.01 } }))) / 40 - 1) < 0.05, 'solved cold, its salt');
  }
});

test('a carry keeps fed ions and says so; what nothing feeds it refuses, and live() solves that cold', async () => {
  const dev = compile(film(10)), both = { 'contacts/left/bath/c': salt(40), 'contacts/right/bath/c': salt(40), 'regions/film/c0': salt(40) };
  const old = ok(dev.solve({ V: { right: 0.1 } })), next = dev.edit(both), moved = ok(next.carry(old));
  assert.deepEqual(moved.warnings.map((w) => w.code), ['carry.c0']);
  assert.ok(Math.abs(middle(moved) - 10) < 0.1, 'as it was, between the new baths');
  const there = ok(next.solve({ from: moved })), cold = ok(next.solve({ V: { right: 0.1 } }));
  assert.deepEqual(there.warnings, []);
  assert.ok(Math.abs(there.terminals.right.current / cold.terminals.right.current - 1) < 1e-9);
  assert.deepEqual(ok(dev.edit({ 'regions/film/length': 2e-5 }).carry(old)).warnings, [], 'no other edit hears of it');

  const shut = compile(cell(10)), was = ok(shut.solve({ V: { right: 0.01 } })), more = shut.edit({ 'regions/film/c0': silver(40) });
  for (const start of [was, ok(shut.advance({ from: was, by: 1e-3, V: { right: 0.02 } }))]) {
    const no = more.carry(start);
    assert.equal(no.ok, false);
    assert.match(no.detail ?? no.reason, /nothing feeds .*NO3- in film/);
  }
  const L = live(cell(10)), at = async (patch) => ok((await L.edit(patch)).result);
  ok((await L.set({ V: { right: 0.01 } })).result);
  assert.ok(Math.abs(middle(await at({ 'regions/film/c0': silver(40) })) / 40 - 1) < 0.05);
  assert.ok(Math.abs(middle(await at({ 'regions/film/c0': silver(10) })) / 10 - 1) < 0.05, 'and back');
  L.close();
});

test('a ladder of concentrations on one device, carried and solved, is the same device compiled at each', () => {
  // Cottrell's current after a step, n F c √(D/πt), each rung from the last one's rest state
  const D = 1e-9, of = (c) => ({ 'K+': 300 + c, 'Cl-': 300, Ox: c, 'Red-': c });
  const lib = aqueous(['K+', 'Cl-'], { epsr: 0 });
  lib.species.push({ name: 'Ox', z: 0, cRef: 1000 }, { name: 'Red-', z: -1, cRef: 1000 });
  Object.assign(lib.materials.water.species, { Ox: { D, mu0: 0 }, 'Red-': { D, mu0: 0 } });
  const strip = (c) => ({ T, library: [lib, metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'liquid', material: 'water', length: 1.8e-4, c0: of(c) }],
    interfaces: { 'Pt|liquid': { phi: 'uncharged', reactions: [{ ...half('Ox + e- = Red-'), k0: 0.3, alpha: 0.5 }] } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(of(c), { ...phi, V: 0 }) }, grid: { hmin: 1e-7, hmax: 3e-6 } });
  let dev = compile(strip(2)), rest = ok(dev.solve({ I: { left: 0 } }));
  for (const c of [6, 12, 20]) {
    dev = dev.edit({ 'contacts/right/bath/c': of(c), 'regions/liquid/c0': of(c) });
    rest = ok(dev.solve({ from: dev.carry(rest) }));
    const E = rest.terminals.left.V, r = ok(dev.advance({ from: ok(dev.solve({ from: rest, V: { left: E } })), by: 3, V: { left: E + 0.24 } }));
    assert.ok(Math.abs(r.terminals.left.current / (FARADAY * c * Math.sqrt(D / (Math.PI * 3))) - 1) < 0.02, `${c} mol/m³: ${r.terminals.left.current}`);
    const alone = compile(strip(c)), at = ok(alone.solve({ I: { left: 0 } }));
    assert.ok(Math.abs(r.terminals.left.current / ok(alone.advance({ from: ok(alone.solve({ V: { left: at.terminals.left.V } })), by: 3, V: { left: at.terminals.left.V + 0.24 } })).terminals.left.current - 1) < 1e-4);
  }
});

test('an edit of a bath\'s c may list a species the bath seals at a trace, as bath() may', () => {
  const library = [aqueous(['K+', 'Cl-'], { epsr: 0 })], out = { 'K+': 10, 'Cl-': 10 };
  library[0].species.push({ name: 'A-', z: -1, cRef: 1000 });
  library[0].materials.water.species['A-'] = { D: 1e-10, mu0: 0 };
  const dev = compile({ T, library, regions: [{ name: 's', material: 'water', length: 1e-5, c0: { 'K+': 15, 'Cl-': 10, 'A-': 5 } }], contacts: { left: bath(out, { ...phi, sealed: ['A-'], V: 0 }) } });
  const a = dev.edit({ 'contacts/left/bath/c': { 'K+': 20, 'Cl-': 20, 'A-': 1e-6 } }), b = dev.edit({ 'contacts/left/bath/c': { 'K+': 20, 'Cl-': 20 } });
  assert.deepEqual(ok(a.solve()).c, ok(b.solve()).c);
  assert.throws(() => dev.edit({ 'contacts/left/bath/c': { 'K+': 20, 'Cl-': 19, 'A-': 1 } }), /'A-' is in c too/);
});

test('a new c0 takes the charge of a plate let go, and says so: two platinum wires in salt water, on a live page', async () => {
  // by hand, each face drops Q/C beside its potential of zero charge, and (2RT/F)·asinh(Q/√(8εRTc)) in its layer (Gouy, Chapman, Stern): Q at 0.9 V in 100 mM stays through the rest
  const C = 0.2, eps = 78.3, VT = (GAS_CONSTANT * T) / FARADAY, volts = (Q, c) => 0.3 + (2 * Q) / C + 4 * VT * Math.asinh(Q / Math.sqrt(8 * eps * EPS0 * GAS_CONSTANT * T * c));
  let Q = 0; for (let step = 0.1; step > 1e-9; step /= 2) if (volts(Q + step, 100) < 0.9) Q += step;
  const face = (zeroCharge) => ({ capacitance: { C, zeroCharge }, diffuse: { epsr: eps } }), plate = (name) => ({ name, material: 'Pt', length: 1e-6 }), wire = () => ohmic({ carriers: ['e-'], V: 0 });
  const L = live({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Pt')], regions: [plate('a'), { name: 'film', material: 'water', length: 1e-4, c0: salt(100) }, plate('b')], interfaces: { 'a|film': face(0.1), 'film|b': face(-0.2) }, contacts: { left: wire(), right: wire() } });
  const at = async (step) => { const { result, info } = await step; return { V: ok(result).terminals.left.V, said: statusLine(info) }; }, keeps = ({ V, said }, by) => Math.abs(V - by) < 1e-3 && said === '';
  await at(L.set({ V: { left: 0.9 } }));
  for (const [name, step, by] of [['let go', () => L.set({ I: { left: 0 } }), 0.9], ['a longer wire', () => L.edit({ 'regions/a/length': 2e-6 }), 0.9], ['a thinner layer', () => L.edit({ 'interfaces/a|film/capacitance/C': 0.25 }), volts(Q, 100) + Q / 0.25 - Q / C]]) {
    const r = await at(step());
    assert.ok(keeps(r, by), `${name}: ${r.V} V, by hand ${by}, "${r.said}"`);
  }
  await at(L.edit({ 'interfaces/a|film/capacitance/C': C }));
  for (const c of [120, 100]) {
    const r = await at(L.edit({ 'regions/film/c0': salt(c) }));
    assert.ok(keeps(r, volts(Q, c)) || /no charge on 'left'/.test(r.said), `${c} mol/m³: ${r.V} V, where the charge there was gives ${volts(Q, c)}, "${r.said}"`);
  }
  L.close();
});
