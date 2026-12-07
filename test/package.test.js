// The package as npm and a CDN serve it: the version it's released at against the major its code
// is, every copyable page's CDN pin, the exports map, and what a bundler may drop.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync, existsSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { compile } from '../src/index.js';
import { ohmic, semiconductor } from '../src/kit.js';

const root = fileURLToPath(new URL('..', import.meta.url));
const pkg = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));
const text = (file) => readFileSync(join(root, file), 'utf8');
const major = (version) => Number(version.split('.')[0]);

// Until 2.0.0's release commit, next's package.json still says 1.26.0 (the last release) while its
// code is 2's, and its pages pin 1.26.0. The release commit bumps the version, which arms these two:
// a pin it misses then fails. (Remove the todo once 2.0.0 is out.)
const beforeTwo = pkg.version === '1.26.0' ? "until 2.0.0's release commit bumps the version and repins the pages" : false;

// (a definition's `version` is the major of the driftlet that reads it: compile takes its own and
// refuses another, so this asks the code which major it is)
const resistor = () => ({
  T: 300,
  library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1 }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
});
test("the package's major is its code's: compile takes a definition of version: major", { todo: beforeTwo }, () => {
  assert.doesNotThrow(() => compile({ ...resistor(), version: major(pkg.version) }), `package.json says ${pkg.version}, and compile refuses version: ${major(pkg.version)}`);
});

// Every CDN pin a reader copies: the README, the agent guide and the demo pages (the recipes among
// them), each at the version being released, so the code shown is the code the pin serves.
const pinned = () => {
  const files = ['README.md', 'llms.txt', ...readdirSync(join(root, 'demos')).filter((f) => f.endsWith('.html')).map((f) => `demos/${f}`)];
  return files.flatMap((file) => [...text(file).matchAll(/driftlet@([0-9][^/'"\s]*)/g)].map((m) => ({ file, version: m[1] })));
};
test('every CDN pin in the README, llms.txt and the demos is the version being released', { todo: beforeTwo }, () => {
  const pins = pinned();
  assert.ok(pins.length >= 8, `only ${pins.length} pins found: has the pin's spelling changed?`);
  const off = pins.filter((p) => p.version !== pkg.version).map((p) => `${p.file}: driftlet@${p.version}`);
  assert.deepEqual([...new Set(off)], [], `pins other than package.json's ${pkg.version}`);
});
// (what holds today, before the release: the pins agree with each other, so the repin is one version)
test('the CDN pins agree with each other', () => {
  const versions = new Set(pinned().map((p) => p.version));
  assert.equal(versions.size, 1, [...versions].join(', '));
});

test('the exports map serves package.json, and each entry it names exists', () => {
  assert.equal(pkg.exports['./package.json'], './package.json');
  for (const [key, entry] of Object.entries(pkg.exports)) {
    const targets = typeof entry === 'string' ? [entry] : Object.values(entry);
    for (const target of targets) {
      // (types/ is built by `npm run types`, not committed)
      if (target.startsWith('./types/') && !existsSync(join(root, 'types'))) continue;
      assert.ok(existsSync(join(root, target)), `exports['${key}'] names ${target}, which doesn't exist`);
    }
  }
});

// A module that does something at import beyond defining its own exports (a module Worker serving
// its scope) must be listed in sideEffects, or a bundler may drop it. Each module's top-level
// statements other than declarations are read; one that touches the global scope marks the module.
const sources = (dir) => readdirSync(join(root, dir), { withFileTypes: true })
  .flatMap((d) => (d.isDirectory() ? sources(`${dir}/${d.name}`) : d.name.endsWith('.js') ? [`${dir}/${d.name}`] : []));
const globalEffects = (file) => {
  let comment = false;
  return text(file).split('\n').filter((line) => {
    if (comment) { comment = !line.includes('*/'); return false; }
    if (/^\s*\/\*/.test(line) && !line.includes('*/')) { comment = true; return false; }
    return /^[^\s/}\])*]/.test(line) && !/^(import|export|const|let|var|function|async function|class)\b/.test(line);
  }).filter((line) => /\b(globalThis|self|window|document|addEventListener|WorkerGlobalScope|onmessage)\b/.test(line));
};
test('sideEffects lists every module with an effect at import, and only those', () => {
  assert.ok(Array.isArray(pkg.sideEffects), 'sideEffects is a list of the modules a bundler must keep');
  const effectful = sources('src').filter((f) => globalEffects(f).length > 0).map((f) => `./${f}`);
  assert.ok(effectful.includes('./src/worker-thread.js'), 'the scan no longer sees worker-thread.js serve its scope: has the scan broken?');
  assert.deepEqual([...pkg.sideEffects].sort(), effectful.sort());
});
