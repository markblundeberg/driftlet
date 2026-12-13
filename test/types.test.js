// The declarations (src/types.js and the JSDoc on the public face, emitted by `npm run types`) held
// to the code. Users are agents that read declarations, so a type that lies is worse than none: this
// emits them as `npm run types` does (pruned to what the exports reach, as they ship), compiles
// test/types/usage.js against them under tsc --strict
// (the declarations themselves checked too, skipLibCheck off), then runs usage() on the real modules,
// where every key a result carries must be declared and every key declared required must be there
// (usage.js says how). And usage() reads every export of 'driftlet', 'driftlet/kit' and
// 'driftlet/plot', and workerUsage() every export of 'driftlet/worker' (in a Node worker), so a new
// export lands with its type checked. optionKeys() holds every options object's type to the list
// its helper or verb refuses an unknown option with, and variants() compiles every variant a
// definition's union types offer, each written with only the keys its type requires.
//
// tsc comes from npx (typescript@5, as the types script and CI take it); where it can't be had (no
// network and no npx cache) the test says so and skips, and CI runs it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { mkdtempSync, writeFileSync, copyFileSync, rmSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as driftlet from '../src/index.js';
import * as kit from '../src/kit.js';
import * as plot from '../src/plot.js';
import * as worker from '../src/worker.js';
import { nodeWorker } from './worker-fixtures.js';
import { DEFINITION_KEYS } from '../src/api-definition.js';
import { usage, definitionKeys, optionKeys, variants, workerUsage } from './types/usage.js';
import { prune } from '../tools/prune-types.js';

const root = fileURLToPath(new URL('..', import.meta.url));
const pkg = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));
// (the types script's own tsc arguments, its output redirected)
const emitArgs = (out) => pkg.scripts.types.split(' tsc ')[1].split(' && ')[0].trim().split(/\s+/).map((a) => (a === 'types' ? out : a));
const tsc = (args, cwd) => spawnSync('npx', ['-y', '-p', 'typescript@5', 'tsc', ...args], { cwd, encoding: 'utf8', timeout: 300e3 });

test('the declarations compile a typed use of every verb\'s result and every kit helper under tsc --strict', (t) => {
  const version = tsc(['--version'], root);
  if (version.status !== 0) {
    t.skip(`tsc isn't available here (npx -p typescript@5: ${(version.stderr || version.error?.message || '').trim().split('\n')[0]}): CI runs this`);
    return;
  }
  const dir = mkdtempSync(join(tmpdir(), 'driftlet-types-'));
  try {
    const out = tsc(emitArgs(join(dir, 'decl')), root);
    assert.equal(out.status, 0, `npm run types failed:\n${out.stdout}${out.stderr}`);
    // (as the types script does: only what the exports reach ships, so the use below compiles against that)
    assert.ok(pkg.scripts.types.endsWith('&& node tools/prune-types.js'), 'the types script prunes what the exports don\'t reach');
    const { kept, removed } = prune(join(dir, 'decl'));
    for (const internal of ['steady.d.ts', 'advance.d.ts', 'carry.d.ts']) assert.ok(removed.includes(internal), `${internal} would ship`);
    assert.ok(kept.includes('types.d.ts') && kept.length < 40, `kept ${kept.length}: ${kept.join(', ')}`);
    // (stability's window declares modesResolved, which impedance.md tells a reader to check before
    // reading modes[0] as the leading mode; a typed read in usage.js didn't catch its absence)
    const stabilityType = /export type StabilityResult = [\s\S]*?\n\};/.exec(readFileSync(join(dir, 'decl/types.d.ts'), 'utf8'))?.[0] ?? '';
    assert.match(stabilityType, /window: \{\s*complete: boolean;\s*modesResolved: boolean;/, stabilityType);
    // (outside the repo, so 'driftlet' can't resolve to the package itself)
    copyFileSync(join(root, 'test/types/usage.js'), join(dir, 'usage.js'));
    writeFileSync(join(dir, 'package.json'), JSON.stringify({ type: 'module' }));
    writeFileSync(join(dir, 'tsconfig.json'), JSON.stringify({
      compilerOptions: {
        strict: true, noEmit: true, allowJs: true, checkJs: true, skipLibCheck: false, target: 'es2022', module: 'nodenext', moduleResolution: 'nodenext', types: [],
        paths: { driftlet: ['./decl/index.d.ts'], 'driftlet/kit': ['./decl/kit.d.ts'], 'driftlet/plot': ['./decl/plot.d.ts'], 'driftlet/worker': ['./decl/worker.d.ts'] },
      },
      files: ['usage.js'],
    }));
    const check = tsc(['-p', dir], dir);
    assert.equal(check.status, 0, `test/types/usage.js doesn't compile against the declarations:\n${check.stdout}${check.stderr}`);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

test('the declarations hold on real results: each key a result carries is declared, each one declared required is there, and every export is used', () => {
  const used = { driftlet: new Set(), kit: new Set(), plot: new Set() };
  const watch = (mod, set) => new Proxy(mod, { get(target, key) { if (typeof key === 'string') set.add(key); return target[key]; } });
  usage({ driftlet: watch(driftlet, used.driftlet), kit: watch(kit, used.kit), plot: watch(plot, used.plot) });
  for (const [name, mod] of Object.entries({ driftlet, kit, plot })) {
    const missed = Object.keys(mod).filter((k) => !used[name].has(k));
    assert.deepEqual(missed, [], `test/types/usage.js doesn't use ${missed.join(', ')} of ${name}: give each a typed use there`);
  }
});

test('the definition\'s types take the keys compile takes, level by level, and each key they require compile requires', () => {
  definitionKeys(DEFINITION_KEYS, { driftlet, kit });
});

test('every options object\'s type lists the options its helper or verb takes, and requires what it requires', () => {
  optionKeys({ driftlet, kit, plot });
});

test('every variant a definition\'s union types offer compiles, written with only the keys its type requires, and each of those is needed', () => {
  variants({ driftlet, kit });
});

test('driftlet/worker: a WorkerDevice reads and runs as its declarations say, release() included, and every export is used', async () => {
  const used = new Set();
  const watched = new Proxy(worker, { get(target, key) { if (typeof key === 'string') used.add(key); return target[key]; } });
  await workerUsage({ worker: watched, kit }, nodeWorker);
  const missed = Object.keys(worker).filter((k) => !used.has(k));
  assert.deepEqual(missed, [], `test/types/usage.js doesn't use ${missed.join(', ')} of driftlet/worker: give each a typed use there (or keep it out of the entry)`);
});
