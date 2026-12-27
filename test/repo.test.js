// The repository has one tree: since the cutover 2.0 is src/, test/ and bench/, and no file names
// src2, test2, bench2 (or types2, stress2, promise2, common2, shard-test2), as a path or a word,
// which would point at nothing or teach a name that's gone. A name inside a longer one is history
// and stays (t3/v2-bistable-src2, a branch). Three files may: CHANGELOG.md (history),
// bench/promise-plants.js (it archives commits from before the cutover, whose 2.0 is in src2/ and
// bench2/) and this one.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { join, relative } from 'node:path';
import { root } from '../tools/repo.js';

const NAME = /(?<![\w-])(src|test|bench|types|stress|promise|common|shard-test)2(?!\w)/;
const CAMEL = /[a-z](Src|Test|Bench|Types|Stress|Promise|Common)2(?!\w)/; // (discoverTest2)
const MAY = new Set(['CHANGELOG.md', 'bench/promise-plants.js', 'test/repo.test.js']);
const SKIP = new Set(['.git', 'node_modules', 'types', 'coverage', 'films/out', '.claude', 'dist', '_site']); // (generated, or not the repo's)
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

// docs/internals.md's "Where things live" names every module of src/ and src/kernels/, and only
// modules that exist, so a contributor looking for a file finds where it sits.
test('internals.md maps every module of src/, and names none that is gone', () => {
  const page = readFileSync(join(root, 'docs/internals.md'), 'utf8');
  const map = page.split('\n## Where things live\n')[1]?.split('\n## ')[0] ?? '';
  const named = new Set([...map.matchAll(/`((?:kernels\/)?[\w-]+\.js)`/g)].map((m) => m[1]));
  const have = [...readdirSync(join(root, 'src')).filter((f) => f.endsWith('.js')),
    ...readdirSync(join(root, 'src/kernels')).filter((f) => f.endsWith('.js')).map((f) => `kernels/${f}`)];
  assert.deepEqual(have.filter((f) => !named.has(f)), [], 'modules of src/ the map leaves out');
  assert.deepEqual([...named].filter((f) => !have.includes(f)), [], 'modules the map names that src/ lacks');
});

// The docs are the reference for 2.x as it is: none points at a planning file or a scratch folder
// outside the repo (a contributor can't open one), and internals.md neither names the build in its
// headings ("on the slice") nor cites a planning document's sections (§) or decisions (D6, D1–D12). ROADMAP.md and CHANGELOG.md are records and may; migration.md is about 1.x.
test('the docs name no file outside the repo, and internals.md no build stage', () => {
  const pages = ['README.md', 'llms.txt', 'AGENTS.md', ...readdirSync(join(root, 'docs')).filter((f) => f.endsWith('.md')).map((f) => `docs/${f}`)];
  const OUTSIDE = /~\/\.cache|driftlet-claude|a0-face-design|api-draft|\b2\.0\/(stage|refusals|promise|milne|carry|facade)/;
  const found = [];
  for (const f of pages) readFileSync(join(root, f), 'utf8').split('\n').forEach((line, k) => {
    if (OUTSIDE.test(line)) found.push(`${f}:${k + 1}: ${line.trim().slice(0, 100)}`);
  });
  readFileSync(join(root, 'docs/internals.md'), 'utf8').split('\n').forEach((line, k) => {
    if (/^#.*\bon the slice\b|§|\(D\d{1,2}[;)]|\bD\d{1,2}[–-]D\d/.test(line)) found.push(`docs/internals.md:${k + 1}: ${line.trim().slice(0, 100)}`);
  });
  assert.deepEqual(found, []);
});

// Every agent that opens the repo loads AGENTS.md whole. A new rule takes an old one's place, or becomes a check.
test('AGENTS.md stays under 5 kB', () => {
  const size = readFileSync(join(root, 'AGENTS.md')).length;
  assert.ok(size <= 5000, `${size} bytes: cut a rule, or turn one into a test`);
});

// An agent's file reader gives 25,000 tokens a call, 42 to 50 kB of these pages, and what is past that often goes unread. So each page
// a device is written from is one call long. (internals, numerics and migration are looked up by heading.)
test('every page a device is written from is read whole in one call: 40 kB at most', () => {
  const LONG = new Set(['internals.md', 'numerics.md', 'migration.md']);
  const pages = ['README.md', 'llms.txt', ...readdirSync(join(root, 'docs')).filter((f) => f.endsWith('.md') && !LONG.has(f)).map((f) => `docs/${f}`)];
  assert.ok(pages.length >= 20, `${pages.length} pages judged`);
  assert.deepEqual(pages.map((f) => [f, readFileSync(join(root, f)).length]).filter(([, size]) => size > 40000), [], 'split it by subject, or cut');
});

// A source file's opening is its contract, on a screen or so: how it works goes beside the code, and why in internals.md.
// Those over the limit have one of their own, which only comes down.
test('a source file opens in 800 words or under, and the two long guides stay the length they are', () => {
  const words = (text) => text.split(/\s+/).filter(Boolean).length;
  const OVER = {
    'impedance.js': 1850, 'operator.js': 1500, 'features.js': 1450, 'stefan.js': 1450, 'branch.js': 1450, 'conditions.js': 1400, 'readout.js': 1320,
    'check.js': 1320, 'layout.js': 1270, 'probe.js': 1070, 'api-definition.js': 1070, 'dissipation.js': 1050, 'storage-inertia.js': 1030,
    'stability.js': 970, 'stability-error.js': 890, 'state-current.js': 860, 'draw.js': 860, 'advance.js': 850,
  };
  const opening = (text) => {
    const lines = text.split('\n'), end = lines.findIndex((l) => l.trim() && !/^\s*(\/\/|\/\*|\*)/.test(l));
    return words(lines.slice(0, end).map((l) => l.replace(/^\s*(\/\/|\/\*+|\*\/?)/, '')).join(' '));
  };
  const files = readdirSync(join(root, 'src'), { recursive: true }).map(String).filter((f) => f.endsWith('.js') && f !== 'types.js');
  const long = files.map((f) => [f, opening(readFileSync(join(root, 'src', f), 'utf8'))]).filter(([f, n]) => n > (OVER[f] ?? 800));
  assert.deepEqual(long, [], 'move what it repeats to the one place that says it');
  const guides = Object.entries({ 'internals.md': 28800, 'numerics.md': 12100 }).map(([f, most]) => [f, words(readFileSync(join(root, 'docs', f), 'utf8')), most]);
  assert.deepEqual(guides.filter(([, n, most]) => n > most), [], 'cut as much as you add');
});
