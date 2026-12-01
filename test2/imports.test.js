import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { dirname, join } from 'node:path';

// Every module in src2/ (and src2/kernels/) loads as the first one imported, as a visitor's test
// of one module does. (1.x's test/imports.test.js: SolverError and profileAt lived in solver.js,
// which the modules they served imported back, and entered anywhere but solver.js or index.js five
// modules threw "Cannot access 'X' before initialization"; Fable's review, 10 Nov 2026.)
const src = join(dirname(fileURLToPath(import.meta.url)), '..', 'src2');
const modules = [...readdirSync(src).filter((n) => n.endsWith('.js')), ...readdirSync(join(src, 'kernels')).filter((n) => n.endsWith('.js')).map((n) => `kernels/${n}`)];

test(`every module in src2/ loads when imported first (${modules.length} of them)`, () => {
  assert.ok(modules.length > 50 && modules.includes('kernels/sum.js'), modules.join(', '));
  const failed = [];
  for (const f of modules) {
    if (f === 'worker.js') continue; // (a Worker's entry: it listens on self)
    const r = spawnSync(process.execPath, ['--input-type=module', '-e', `await import(${JSON.stringify(pathToFileURL(join(src, f)).href)})`], { encoding: 'utf8' });
    if (r.status !== 0) failed.push(`${f}: ${(r.stderr.match(/^\w*Error.*$/m) ?? [r.stderr.trim()])[0]}`);
  }
  assert.deepEqual(failed, []);
});
