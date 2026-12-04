import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { families, hash, rng } from '../bench2/families.js';

test('stress2 electrode 32 admits its two analytic diffuse layers from a cold start', () => {
  const { def, plan } = families.echem(rng(hash('echem') + 32));
  const dev = compile(def);
  const result = dev.solve({ V: { [plan.side]: plan.V } });
  assert.equal(result.ok, true, result.reason);
  assert.ok(result.interfaces['metal|cell'].diffuse.right);
  assert.ok(result.interfaces['cell|counter'].diffuse.left);
});

test('stress2 electrode 30 admits its analytic diffuse layer at open circuit against a bath', () => {
  const { def, plan } = families.echem(rng(hash('echem') + 30));
  const dev = compile(def);
  const result = dev.solve({ I: { [plan.side]: 0 } });
  assert.equal(result.ok, true, result.reason);
  assert.ok(result.interfaces['metal|cell'].diffuse.right);
});
