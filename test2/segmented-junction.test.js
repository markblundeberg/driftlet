import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { families, hash, rng } from '../bench2/families.js';

test('the cold junction with two pieces of one solution has the single-region diffusion potential', () => {
  // Stress junction 5: 0.006 to 105 mol/m³ across LiNO3/HNO3. A face between
  // identical materials passes every ion. Splitting a homogeneous grid in two
  // leaves its steady finite-volume equations unchanged (the interface has two half-boxes).
  const { def } = families.junction(rng(hash('junction') + 5));
  const length = def.regions.reduce((sum, r) => sum + r.length, 0);
  def.grid = { hmin: length / 100, hmax: length / 100 };
  const whole = compile({ ...def, regions: [{ ...def.regions[0], length }], interfaces: {} }).solve();
  assert.ok(whole.ok, whole.reason);
  const pieces = compile(def).solve();
  assert.ok(pieces.ok, pieces.reason);
  assert.ok(Math.abs(pieces.terminals.right.V - whole.terminals.right.V) < 1e-8);
});
