// transport.outrun: electrons or holes past any crystal's saturation velocity, where their speed is what sets the current
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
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
