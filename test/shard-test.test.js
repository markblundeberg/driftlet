// Every test/*.test.js lands in exactly one weighted shard, unknown files weigh the mean, and
// shards stay balanced and longest-first (tools/shard-test.js, used by CI's test matrix).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { discoverTests, loadWeights, shardFiles } from '../tools/shard-test.js';

test('every test/*.test.js lands in exactly one shard for N = 1, 2, 4, 8', () => {
  const files = discoverTests();
  const weights = loadWeights();
  assert.ok(files.length >= 140, `expected >= 140 test files, got ${files.length}`);
  assert.ok(files.includes('test/shard-test.test.js'), 'includes itself');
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
    assert.deepEqual([...seen.keys()].sort(), [...files].sort(), `N=${total}: union matches test/*.test.js`);
  }
});

test('a file absent from test/weights.json weighs the mean of known weights, and 4 shards stay balanced', () => {
  const files = discoverTests();
  const weights = loadWeights();
  const extra = 'test/__unlisted_hypothetical__.test.js';
  const { shards, totals, mean, weightOf } = shardFiles([...files, extra], 4, weights);
  assert.ok(mean > 0, `positive mean weight: ${mean}`);
  assert.equal(weightOf(extra), mean, 'unlisted file weighs the mean');
  assert.equal(shards.filter((s) => s.includes(extra)).length, 1, 'unlisted file lands in exactly one shard');
  const ideal = totals.reduce((a, b) => a + b, 0) / 4;
  const worst = Math.max(...totals);
  assert.ok(worst <= 1.15 * ideal, `4-shard balance: worst ${(worst / 1000).toFixed(1)}s vs ideal ${(ideal / 1000).toFixed(1)}s`);
});

test('most test files have a weight of their own, so CI\'s shards end together', () => {
  const files = discoverTests(), weights = loadWeights(), unweighed = files.filter((f) => !(f in weights));
  assert.ok(unweighed.length <= files.length / 5, `${unweighed.length} of ${files.length} test files aren't in test/weights.json: node tools/shard-test.js --weigh (some 15 minutes) times them all again`);
});
