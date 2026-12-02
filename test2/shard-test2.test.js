// Every test2/*.test.js lands in exactly one weighted shard, unknown files weigh the mean, and
// shards stay balanced and longest-first (tools/shard-test2.js, used by CI's test2 matrix).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { discoverTest2, loadWeights, shardFiles } from '../tools/shard-test2.js';

test('every test2/*.test.js lands in exactly one shard for N = 1, 2, 4, 8', () => {
  const files = discoverTest2();
  const weights = loadWeights();
  assert.ok(files.length >= 140, `expected >= 140 test2 files, got ${files.length}`);
  assert.ok(files.includes('test2/shard-test2.test.js'), 'includes itself');
  for (const total of [1, 2, 4, 8]) {
    const { shards, weightOf } = shardFiles(files, total, weights);
    assert.equal(shards.length, total);
    const seen = new Map();
    for (let i = 0; i < total; i++) {
      const s = shards[i];
      for (let k = 0; k < s.length; k++) {
        const f = s[k];
        assert.equal(seen.has(f), false, `${f} landed in both shard ${seen.get(f)} and ${i}`);
        seen.set(f, i);
        if (k > 0) assert.ok(weightOf(s[k - 1]) >= weightOf(f), `shard ${i} not LPT-ordered at ${f}`);
      }
    }
    assert.deepEqual([...seen.keys()].sort(), [...files].sort(), `N=${total}: union matches test2/*.test.js`);
  }
});

test('a file absent from test2/weights.json weighs the mean of known weights, and 4 shards stay balanced', () => {
  const files = discoverTest2();
  const weights = loadWeights();
  const extra = 'test2/__unlisted_hypothetical__.test.js';
  const { shards, totals, mean, weightOf } = shardFiles([...files, extra], 4, weights);
  assert.ok(mean > 0, `positive mean weight: ${mean}`);
  assert.equal(weightOf(extra), mean, 'unlisted file weighs the mean');
  assert.equal(shards.filter((s) => s.includes(extra)).length, 1, 'unlisted file lands in exactly one shard');
  const ideal = totals.reduce((a, b) => a + b, 0) / 4;
  const worst = Math.max(...totals);
  assert.ok(worst <= 1.15 * ideal, `4-shard balance: worst ${(worst / 1000).toFixed(1)}s vs ideal ${(ideal / 1000).toFixed(1)}s`);
});
