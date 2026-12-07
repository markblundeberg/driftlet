// The repository has one tree: since the cutover 2.0 is src/, test/ and bench/, and no file names
// src2, test2, bench2 (or types2, stress2, promise2, common2, shard-test2), as a path or a word,
// which would point at nothing or teach a name that's gone. A name inside a longer one is history
// and stays (t3/v2-bistable-src2, a branch). Four files may: CHANGELOG.md (history), AGENTS.md
// (the owner's, changed by his hand), bench/promise-plants.js (it archives commits from before the
// cutover, whose 2.0 is in src2/ and bench2/) and this one.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { join, relative } from 'node:path';
import { root } from '../tools/repo.js';

const NAME = /(?<![\w-])(src|test|bench|types|stress|promise|common|shard-test)2(?!\w)/;
const CAMEL = /[a-z](Src|Test|Bench|Types|Stress|Promise|Common)2(?!\w)/; // (discoverTest2)
const MAY = new Set(['CHANGELOG.md', 'AGENTS.md', 'bench/promise-plants.js', 'test/repo.test.js']);
const SKIP = new Set(['.git', 'node_modules', 'types', 'coverage', 'films/out', '.claude']); // (generated, or not the repo's)
const BINARY = /\.(png|jpe?g|gif|webp|ico|woff2?|ttf|otf|pdf|mp4|webm)$/i;

function* files(dir) {
  for (const e of readdirSync(dir, { withFileTypes: true })) {
    const p = join(dir, e.name);
    if (SKIP.has(relative(root, p))) continue;
    if (e.isDirectory()) yield* files(p);
    else if (e.isFile()) yield relative(root, p);
  }
}

test('no file names a tree from before the cutover (src2, test2, bench2, …), in its path or its text', () => {
  const named = [];
  for (const f of files(root)) {
    if (MAY.has(f)) continue;
    if (NAME.test(f) || CAMEL.test(f)) named.push(`${f} (its path)`);
    if (BINARY.test(f)) continue;
    readFileSync(join(root, f), 'utf8').split('\n').forEach((line, k) => {
      const m = NAME.exec(line) ?? CAMEL.exec(line);
      if (m) named.push(`${f}:${k + 1}: ${m[0]} in ${line.trim().slice(0, 100)}`);
    });
  }
  assert.deepEqual(named, []);
});
