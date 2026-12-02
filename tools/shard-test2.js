// Weighted LPT sharding for test2/*.test.js (CI shards and local longest-first runs).
//
//   node tools/shard-test2.js --list 1/4         files in shard 1 of 4, longest-first
//   node tools/shard-test2.js --summary 4        per-shard file counts and weight totals
//   node tools/shard-test2.js --run [1/4] [-- …] run shard (or all test2 in LPT order) via node --expose-gc --test
//
// Weights come from test2/weights.json (milliseconds); any file absent from it weighs the mean of
// the known weights, so newly added test files land cleanly without editing the weights file.
import { existsSync, readdirSync, readFileSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

export const repoRoot = resolve(dirname(fileURLToPath(import.meta.url)), '..');

export function discoverTest2(root = repoRoot) {
  const dir = join(root, 'test2');
  if (!existsSync(dir)) return [];
  return readdirSync(dir)
    .filter((f) => f.endsWith('.test.js'))
    .sort()
    .map((f) => `test2/${f}`);
}

export function loadWeights(root = repoRoot) {
  const file = join(root, 'test2', 'weights.json');
  if (!existsSync(file)) return {};
  return JSON.parse(readFileSync(file, 'utf8'));
}

export function shardFiles(files, total, weights = {}) {
  if (!Number.isInteger(total) || total < 1) throw new RangeError(`shard count must be a positive integer, got ${total}`);
  const vals = Object.values(weights).filter((v) => Number.isFinite(v) && v > 0);
  const mean = vals.length ? vals.reduce((a, b) => a + b, 0) / vals.length : 1;
  const weightOf = (f) => {
    const w = weights[f];
    return Number.isFinite(w) && w > 0 ? w : mean;
  };
  const ordered = [...files].sort((a, b) => weightOf(b) - weightOf(a) || (a < b ? -1 : a > b ? 1 : 0));
  const shards = Array.from({ length: total }, () => []);
  const totals = new Array(total).fill(0);
  for (const f of ordered) {
    let best = 0;
    for (let i = 1; i < total; i++) if (totals[i] < totals[best]) best = i;
    shards[best].push(f);
    totals[best] += weightOf(f);
  }
  return { shards, totals, mean, weightOf };
}

function parseSpec(spec) {
  const m = /^(\d+)\/(\d+)$/.exec(spec);
  if (!m) throw new RangeError(`invalid shard spec "${spec}" (expected k/N, e.g. 1/4)`);
  const index = Number(m[1]), total = Number(m[2]);
  if (total < 1 || index < 1 || index > total) throw new RangeError(`shard ${index}/${total} out of range`);
  return { index, total };
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const argv = process.argv.slice(2);
  const sep = argv.indexOf('--');
  const own = sep >= 0 ? argv.slice(0, sep) : argv;
  const extra = sep >= 0 ? argv.slice(sep + 1) : [];
  const files = discoverTest2();
  const weights = loadWeights();
  if (own[0] === '--list') {
    const { index, total } = parseSpec(own[1] ?? '1/1');
    const { shards } = shardFiles(files, total, weights);
    for (const f of shards[index - 1]) console.log(f);
  } else if (own[0] === '--summary') {
    const total = Number(own[1] ?? 4);
    const { shards, totals, mean } = shardFiles(files, total, weights);
    const sum = totals.reduce((a, b) => a + b, 0);
    console.log(`${files.length} files, total ${(sum / 1000).toFixed(1)}s, mean ${(mean / 1000).toFixed(2)}s across ${total} shards:`);
    shards.forEach((s, i) => console.log(`  shard ${i + 1}/${total}: ${String(s.length).padStart(3)} files, ${(totals[i] / 1000).toFixed(1).padStart(6)}s (head: ${s[0] ?? 'none'})`));
  } else if (own[0] === '--run') {
    const spec = own[1] && !own[1].startsWith('-') ? own[1] : '1/1';
    const passthrough = own[1] && own[1].startsWith('-') ? [...own.slice(1), ...extra] : extra;
    const { index, total } = parseSpec(spec);
    const { shards } = shardFiles(files, total, weights);
    const list = shards[index - 1];
    if (!list.length) process.exit(0);
    const r = spawnSync(process.execPath, ['--expose-gc', '--test', ...passthrough, ...list], { cwd: repoRoot, stdio: 'inherit' });
    process.exit(r.status ?? 1);
  } else {
    console.error('usage: node tools/shard-test2.js --list k/N | --summary N | --run [k/N] [-- <node --test flags>]');
    process.exit(2);
  }
}
