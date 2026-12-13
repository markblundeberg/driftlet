// npm run test:dist: the bundle in dist/ (npm run build) as a page uses it. Two runs:
// - test/bundle/dist.test.js: the entries share one engine, compileInWorker starts dist's thread,
//   every refusal reads as src gives it, and npm's tarball carries dist/ whole;
// - the suite's consumer files on dist/ (tools/dist-hook.js: their imports of src/'s entries
//   resolved to dist/'s, any other module of src/ refused): every docs example and page, every demo's
//   test, and the files below that read driftlet only through its entries, their numbers held as on src/.
// Exits 1 if either fails. Each file is listed by name, so one that starts reading an internal module
// fails here, loudly (the hook refuses it), rather than leaving the set judged.
//
//   node tools/dist-test.js [--jobs N] [--quick]    (default 2 test files at a time)
//
// --quick leaves out the demos' tests (CI runs it on every push; the release runs them all).
import { spawnSync } from 'node:child_process';
import { readdirSync } from 'node:fs';
import { root } from './repo.js';

const args = process.argv.slice(2);
const jobs = args.includes('--jobs') ? args[args.indexOf('--jobs') + 1] : '2';
export const CONSUMERS = [
  'test/docs.test.js',
  ...readdirSync(new URL('../test/', import.meta.url)).filter((f) => /^demos(-\w+)?\.test\.js$/.test(f)).map((f) => `test/${f}`).sort(),
];

const run = (argv) => spawnSync(process.execPath, argv, { cwd: root, stdio: 'inherit' }).status;
const a = run(['--test', 'test/bundle/dist.test.js']);
const consumers = args.includes('--quick') ? CONSUMERS.filter((f) => !/demos/.test(f)) : CONSUMERS;
const b = run(['--expose-gc', '--import', './tools/dist-hook.js', '--test', `--test-concurrency=${jobs}`, ...consumers]);
console.log(`dist: test/bundle/dist.test.js ${a === 0 ? 'passed' : 'FAILED'}; ${consumers.length} consumer files on dist/ ${b === 0 ? 'passed' : 'FAILED'} (${consumers.join(', ')})`);
process.exitCode = a === 0 && b === 0 ? 0 : 1;
