// A closed cell asked for a steady state at a voltage is the cell run flat, its current 0 at any: said, and only of one. And I: 0
// is taken at a terminal that can pass nothing.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';
import { aqueous, bath, half, IONS, metal, ohmic } from '../src/kit.js';
import { lemon, zinc } from './run-flat-fixture.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY, ok = (r) => (assert.equal(r.ok, true, r.reason), r);
const flat = (r) => ok(r).warnings.filter((w) => w.code === 'steady.run-flat').length;

test('zinc and copper in juice: flat at every held voltage, its own voltage at rest, and a current in time', () => {
  const dev = compile(lemon());
  for (const V of [0, 0.3, 0.7]) { const r = dev.solve({ V: { right: V } }); assert.equal(flat(r), 1); assert.ok(Math.abs(r.terminals.right.current) < 1e-6); }
  const rest = dev.solve({ I: { right: 0 } }), nernst = VT * Math.log(100 / 1000) - (IONS['Zn2+'].mu0 / (2 * FARADAY) + (VT / 2) * Math.log(1 / 1000));
  assert.equal(flat(rest), 0, 'asked for rest, it is rest');
  assert.ok(Math.abs(rest.terminals.right.V - nernst) < 0.005, `${rest.terminals.right.V} against ${nernst}`);
  const run = ok(dev.advance({ from: rest, V: { right: 0.3 }, by: 1 }));
  assert.ok(run.terminals.right.current < -100);
  assert.ok(!run.warnings.some((w) => w.code === 'steady.run-flat'));
});

test('not said of a cell that can run steadily, nor of a blocked plate', () => {
  const both = compile(lemon(zinc)); // zinc on both sides: what one dissolves the other plates
  for (const V of [0, 0.01]) assert.equal(flat(both.solve({ V: { right: V } })), 0);
  assert.ok(Math.abs(both.solve({ V: { right: 0.01 } }).terminals.right.current) > 1e-4);
  const salt = { 'K+': 10, 'Cl-': 10 }, plate = compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 }), metal('Pt')], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 's', material: 'water', length: 1e-5, c0: salt }],
    interfaces: { 'Pt|s': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } } }, contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(salt, { reference: 'phi', V: 0 }) } });
  assert.equal(flat(plate.solve({ V: { left: 0.1 } })), 0);
});

test('I: 0 at the only terminal anything passes, and at a sealed end, is what they pass', () => {
  const salt = { 'K+': 10, 'Cl-': 10 }, dev = compile({ T, library: [aqueous(['K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-5, c0: salt }], contacts: { left: bath(salt, { reference: 'phi' }) } });
  const r = ok(dev.solve({ I: { left: 0, right: 0 } }));
  assert.deepEqual([r.terminals.left.V, r.terminals.left.current], [0, 0]);
  assert.ok(ok(dev.advance({ from: r, I: { left: 0 }, by: 1 })).ok);
  assert.throws(() => dev.solve({ I: { left: 1 } }), /only terminal anything passes/);
  assert.throws(() => dev.solve({ I: { right: 1 } }), /its current is 0 at any drive/);
});
