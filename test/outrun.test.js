// transport.outrun: electrons or holes past any crystal's saturation velocity, where their speed is what sets the current
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, ELEMENTARY_CHARGE, EPS0, FARADAY, units } from '../src/index.js';
import { ohmic, semiconductor, siliconSunlight } from '../src/kit.js';

const n = (length, N) => ({ name: 'n', material: 'Si', length, donors: units.perCm3(N) }), p = (length, N) => ({ name: 'p', material: 'Si', length, acceptors: units.perCm3(N) });
const said = (regions, V, more = {}) => { const r = compile({ T: 300, library: [semiconductor('Si')], regions, contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, ...more }).solve({ V: { right: V } }); assert.equal(r.ok, true, r.reason); return { r, w: r.warnings.find((x) => x.code === 'transport.outrun') }; };
const srh = { bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }] };

test('a bar shorter than its voltage allows: the speed is µE, on electrons and on holes', () => {
  for (const [bar, name] of [[n(1e-7, 1e17), 'e-'], [p(5e-8, 1e17), 'h+']]) {
    const { w } = said([bar], 2), D = semiconductor('Si', { T: 300 }).materials.Si.species, VT = 0.025852;
    assert.equal(w?.species, name);
    assert.ok(Math.abs(w.speed / ((D[name].D / VT) * (2 / bar.length)) - 1) < 0.15, `${w.speed}`);
    assert.ok(w.volts > 1.5);
  }
  assert.equal(said([n(1e-6, 1e17)], 1).w, undefined, 'a micrometre at a volt');
  assert.equal(said([n(1e-7, 1e17)], 0.1).w, undefined);
});

test('not of a depletion layer, whose few are as fast and set nothing', () => {
  for (const V of [-1, -5, -9]) assert.equal(said([n(1e-6, 1e17), p(1e-6, 1e16)], V, srh).w, undefined, `${V} V`);
  assert.equal(said([n(3e-7, 1e18), { name: 'i', material: 'Si', length: 2e-6 }, p(3e-7, 1e18)], -5, { light: siliconSunlight() }).w, undefined, 'a lit pin photodiode');
  assert.equal(said([n(1e-6, 1e17), p(1e-6, 1e16)], 0.8, srh).w, undefined, 'forward');
});

// (by hand: at 1e5 m/s the charge that carries is the doping's, and what the voltage brings as a plate's would, 2ε·V/L²: the current is
// eleven times what they pass, and ten times what a solver of its own with silicon's saturation gives)
test('a short channel between heavily doped ends, which bring it most of its carriers', () => {
  for (const [sort, name] of [['donors', 'e-'], ['acceptors', 'h+']]) {
    const end = (of) => ({ name: of, material: 'Si', length: 5e-8, [sort]: units.perCm3(1e19) }), at = (L, N, V) => said([end('source'), { name: 'channel', material: 'Si', length: L, [sort]: units.perCm3(N) }, end('drain')], V);
    const { r, w } = at(1e-7, 1e16, 1), most = 1e5 * (ELEMENTARY_CHARGE * 1e22 + (2 * 11.7 * EPS0) / 1e-14);
    assert.equal(w?.species, name); assert.equal(w.region, 'channel');
    assert.ok(r.terminals.right.current > 3 * most, `${r.terminals.right.current} against ${most}`);
    assert.equal(at(1e-7, 1e16, 0.05).w, undefined, 'at 50 mV');
  }
  assert.ok(said([n(5e-8, 1e19), { name: 'i', material: 'Si', length: 1e-7 }, { ...n(5e-8, 1e19), name: 'drain' }], 1).w, 'undoped');
});

// (1 µm at 1e15 cm⁻³ with a heavily doped end: at 1e5 m/s its electrons pass 1.6e7 A/m², which a solver of its own with silicon's saturation gives
// too, and at 5 V the reading is seven times that. The voltage brings them no more: they come in at the bar's own end)
test('a bar with a heavily doped far end, its number the doping\'s', () => {
  for (const [regions, V] of [[[n(1e-6, 1e15), { ...n(1e-7, 1e19), name: 'end' }], 5], [[{ ...n(1e-7, 1e19), name: 'end' }, n(1e-6, 1e15)], -5]]) {
    const { r, w } = said(regions, V); assert.equal(w?.region, 'n'); assert.ok(Math.abs(r.terminals.right.current) > 5 * 1e5 * ELEMENTARY_CHARGE * 1e21, `${r.terminals.right.current}`);
  }
});

test('not of a photodiode with an undoped layer, either way round: one electron a photon, however fast', () => {
  const one = (carrier) => ohmic({ V: 0, carriers: [carrier], phi: 'uncharged' }), i = (length) => ({ name: 'i', material: 'Si', length }), ends = [[p(3e-7, 1e18), 'h+'], [n(3e-7, 1e18), 'e-']];
  for (const [turned, L, V] of [[false, 1e-6, 3], [true, 1e-6, 3], [false, 3e-6, 10]]) {
    const [[a, ca], [b, cb]] = turned ? [...ends].reverse() : ends, more = { ...srh, contacts: { left: one(ca), right: one(cb) }, light: { beam: { material: 'Si', flux: 3.2e19 / 6.02214076e23, alpha: 3.3e5 } } };
    const { r, w } = said([a, i(L), b], turned ? -V : V, more), each = Math.abs(r.terminals.right.current) / (FARADAY * r.light.beam.total);
    assert.equal(w, undefined, `${L} m at ${V} V`); assert.ok(each > 0.8 && each < 1.02, `${each} electrons a photon`); // (the dark current a hundredth of it)
  }
});
