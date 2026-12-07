// Keeps in a declarations folder (types/, from `npm run types`) only what the package's exports
// reach: each entry's .d.ts named in package.json's exports map, and every declaration those import,
// by `from '…'` or `import('…')`, followed to the end. tsc emits a .d.ts for every module the
// entries' JavaScript imports, internals included (86 at 2.0's cutover, 21 reached); the rest would
// ship to npm as API nobody can import. A reached file that's missing is an error, not a skip.
//
//   node tools/prune-types.js [dir]      (dir: types by default)
import { readFileSync, readdirSync, existsSync, rmSync, rmdirSync } from 'node:fs';
import { dirname, join, normalize, relative } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = fileURLToPath(new URL('..', import.meta.url));

/** The .d.ts files, relative to dir, that the exports map's types reach. */
export function reached(dir, pkg = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'))) {
  const entries = Object.values(pkg.exports)
    .map((e) => (typeof e === 'object' ? e.types : null))
    .filter(Boolean)
    .map((t) => relative('types', normalize(t)));
  const seen = new Set();
  const queue = [...entries];
  while (queue.length) {
    const file = queue.pop();
    if (seen.has(file)) continue;
    if (!existsSync(join(dir, file))) throw new Error(`prune-types: ${file} is reached from the exports but wasn't emitted`);
    seen.add(file);
    const text = readFileSync(join(dir, file), 'utf8');
    for (const m of text.matchAll(/(?:\bfrom\s+|\bimport\(\s*)["'](\.{1,2}\/[^"']+)["']/g))
      queue.push(normalize(join(dirname(file), m[1])).replace(/\.js$/, '.d.ts'));
  }
  return seen;
}

function walk(dir, base = dir) {
  return readdirSync(dir, { withFileTypes: true }).flatMap((d) =>
    d.isDirectory() ? walk(join(dir, d.name), base) : [relative(base, join(dir, d.name))]);
}

/** Removes every file under dir that the exports don't reach, then any folder left empty. */
export function prune(dir) {
  const keep = reached(dir);
  const removed = [];
  for (const file of walk(dir)) if (!keep.has(file)) { rmSync(join(dir, file)); removed.push(file); }
  for (const d of readdirSync(dir, { withFileTypes: true }))
    if (d.isDirectory() && readdirSync(join(dir, d.name)).length === 0) rmdirSync(join(dir, d.name));
  return { kept: [...keep].sort(), removed: removed.sort() };
}

if (process.argv[1] && fileURLToPath(import.meta.url) === normalize(process.argv[1])) {
  const dir = process.argv[2] ?? join(root, 'types');
  const { kept, removed } = prune(dir);
  console.log(`prune-types: kept ${kept.length} declarations the exports reach, removed ${removed.length}`);
}
