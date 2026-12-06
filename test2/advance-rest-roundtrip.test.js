import test from 'node:test';
import assert from 'node:assert/strict';
import { families, hash, rng } from '../bench2/families.js';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';

test('a voltage copied from a floating rest keeps the drive through its rounding', () => {
  // A Promise echem cell on its coarse grid, with a 10 µF/m² right face, whose rest's thermal
  // voltage, multiplied by VT and divided back, changes by one bit: the first such of cells 0–15
  // (cell 4 was, until the cold start that finds the rest moved its last bits: 3 is, dec6-fixes).
  let def, dev, rest, V, held;
  for (let k = 0; k < 16 && !held; k++) {
    const fam = families.echem(rng(hash('echem') + k));
    if (!fam.def.interfaces['cell|counter']?.capacitance) continue;
    def = fam.def;
    def.grid = { hmin: fam.params.L / 60, hmax: fam.params.L / 10, ratio: 1.5 };
    def.interfaces['cell|counter'].capacitance.C = 1e-5;
    dev = compile(def);
    rest = dev.solve({ I: { right: 0 } });
    assert.ok(rest.ok, `echem ${k}: ${rest.reason}`);
    V = rest.terminals.right.V;
    const h = dev.advance({ from: rest, by: 0, V: { right: V } });
    assert.ok(h.ok, `echem ${k}: ${h.reason}`);
    if (h.state.driveSample[1] !== V / (GAS_CONSTANT * def.T / FARADAY)) held = h;
  }
  assert.ok(held, 'a cell whose rest voltage the round trip moves by a bit');
  assert.equal(held.state.status, 'steady');
  assert.equal(held.terminals.right.V, V);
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
