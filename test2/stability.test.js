import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { isomers } from './slice-fixtures.js';

const { stability } = await import('../src2/stability.js').catch((error) => {
  if (error.code !== 'ERR_MODULE_NOT_FOUND' || !error.url?.endsWith('/src2/stability.js')) throw error;
  return {};
});

test('linear stability of closed isomers gives the analytic uniform reaction rate', () => {
  const def = isomers({ V: 0, kf: 7 });
  def.grid = { minCells: 16 };
  const model = compile(def);
  const steady = solve(model, null);
  assert.ok(steady.ok, steady.reason);
  const result = stability(model, steady.state, { modes: 1, shifts: [0] });
  assert.ok(result.ok, result.reason);
  const expected = -7 * (1 + Math.exp(-2000 / model.RT));
  const [leading] = result.modes;
  assert.ok(Math.abs(leading.lambda.re - expected) <= 1e-10 * Math.abs(expected), JSON.stringify(leading.lambda));
  assert.equal(leading.lambda.im, 0);
  assert.ok(leading.lambda.re + 10 * leading.error < 0);
});
