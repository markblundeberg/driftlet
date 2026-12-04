import test from 'node:test';
import assert from 'node:assert/strict';
import { families, hash, rng } from '../bench2/families.js';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';

test('a voltage copied from a floating rest keeps the drive through its rounding', () => {
  // Promise echem 4 on its coarse grid, with a 10 µF/m² right face. Multiplying the
  // rest's thermal voltage by VT, then dividing back, changes it by one bit.
  const { def, params } = families.echem(rng(hash('echem') + 4));
  def.grid = { hmin: params.L / 60, hmax: params.L / 10, ratio: 1.5 };
  def.interfaces['cell|counter'].capacitance.C = 1e-5;
  const dev = compile(def);
  const rest = dev.solve({ I: { right: 0 } });
  assert.ok(rest.ok, rest.reason);
  const V = rest.terminals.right.V;
  const held = dev.advance({ from: rest, by: 0, V: { right: V } });
  assert.ok(held.ok, held.reason);
  assert.equal(held.state.status, 'steady');
  assert.equal(held.terminals.right.V, V);
  assert.notEqual(held.state.driveSample[1], V / (GAS_CONSTANT * def.T / FARADAY));
  assert.equal(held.impulses, undefined);

  // One representable volt step away must still go through jump handling.
  const bits = new DataView(new ArrayBuffer(8));
  bits.setFloat64(0, V);
  bits.setBigUint64(0, bits.getBigUint64(0) + 1n);
  const changed = dev.advance({ from: rest, by: 0, V: { right: bits.getFloat64(0) } });
  if (changed.ok) assert.equal(changed.impulses?.length, 1);
  else assert.match(changed.reason, /^the voltage jump at t=0:/);

  const to = 0.01;
  const drive = { right: { t: [0, to], values: [V, V + 0.001] } };
  const ramp = dev.advance({ from: rest, to, V: drive,
    rtol: 1e-4, record: { times: [to / 2] } });
  assert.ok(ramp.ok, ramp.reason);
  assert.deepEqual(ramp.trace.impulses, []);
  assert.equal(ramp.trace.terminals.right.V[0], V);
  assert.equal(ramp.terminals.right.V, V + 0.001);
  const reference = dev.advance({ from: held, to, V: drive, rtol: 1e-5 });
  assert.ok(reference.ok, reference.reason);
  const trace = ramp.trace.terminals.right;
  assert.ok(ramp.terminals.right.current > 0);
  assert.ok(Math.abs(ramp.terminals.right.current - reference.terminals.right.current) <= 3 * trace.currentScale.at(-1));
});
