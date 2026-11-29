import test from 'node:test';
import assert from 'node:assert/strict';
import { create, call } from '../oracle-adapter.js';
import { isomers } from './slice-fixtures.js';

test('the oracle adapter compares rates at a certified state and preserves its drive and history', () => {
  const device = create(isomers({ V: 0, muB: 0, kf: 7 }));
  assert.equal(call(device, 'stability', []).status, 'refused');
  assert.equal(call(device, 'solve', []).status, 'ok');
  const saved = structuredClone(device.state);
  const result = call(device, 'stability', [{ modes: 1, shifts: [1] }]);
  assert.equal(result.status, 'ok', result.message);
  assert.equal(result.data.modes.length, 1);
  assert.ok(Math.abs(result.data.modes[0].re + 14) < 1e-12);
  assert.equal(result.data.modes[0].im, 0);
  assert.ok(result.data.modes[0].error > 0);
  assert.deepEqual(device.state, saved);
  assert.equal(call(device, 'set', [{ contacts: { right: { V: 0.02 } } }]).status, 'ok');
  assert.equal(call(device, 'stability', []).status, 'refused');
  assert.deepEqual(device.state, saved);
});
