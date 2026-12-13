// Does a new test fail on the code before the change? Runs the test files twice, each in a copy of the
// working tree (this one is never touched): as it is, and with src/ put back to <rev>. One line a test:
//   KILLED    passes now, fails on the old code: the test sees the change ("didn't load" if the old
//             code lacks what the file imports, which any test of it would catch)
//   SURVIVED  passes on both: it doesn't see it (right for a guard: name those in --keep)
//   BROKEN    fails now
// Exits 1 on a BROKEN, or a SURVIVED that --keep doesn't match, and leaves the two copies to look at.
//
//   npm run failfirst -- <rev> test/a.test.js … [--old src,bench] [--keep 'regex'] [-- 'test name pattern']
import { cpSync, mkdirSync, mkdtempSync, rmSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { root } from './repo.js';

const argv = process.argv.slice(2), sep = argv.indexOf('--'), own = sep < 0 ? argv : argv.slice(0, sep), pattern = sep < 0 ? null : argv[sep + 1];
const flag = (name, or) => { const k = own.indexOf(name); return k < 0 ? or : own.splice(k, 2)[1]; };
const old = flag('--old', 'src').split(','), keep = flag('--keep', null), [rev, ...files] = own;
const stop = (why) => { console.error(why); process.exit(2); };
if (!files.length) stop("usage: npm run failfirst -- <rev> test/a.test.js … [--old src,bench] [--keep 'regex'] [-- 'test name pattern']");
const run = (cmd, args, cwd = root) => { const r = spawnSync(cmd, args, { cwd, encoding: 'utf8', maxBuffer: 1 << 28 }); if (r.status !== 0) stop(`${cmd} ${args.join(' ')}: ${r.stderr}`); return r.stdout; };

const at = run('git', ['rev-parse', '--short', `${rev}^{commit}`]).trim(), base = mkdtempSync(join(tmpdir(), 'failfirst-'));
const tree = run('git', ['ls-files', '-z', '--cached', '--others', '--exclude-standard', '--deduplicate']).split('\0').filter(Boolean), gone = new Set(run('git', ['ls-files', '-z', '--deleted']).split('\0'));
for (const side of ['new', 'old']) for (const f of tree) {
  if (gone.has(f) || (side === 'old' && old.some((p) => f === p || f.startsWith(`${p}/`)))) continue;
  mkdirSync(dirname(join(base, side, f)), { recursive: true });
  cpSync(join(root, f), join(base, side, f));
}
run('git', ['archive', '-o', join(base, 'old.tar'), rev, ...old]);
run('tar', ['-xf', join(base, 'old.tar'), '-C', join(base, 'old')]);

// each top-level test's verdict (subtests are indented; a "# SKIP" is the pattern's doing)
const results = (side) => new Map(spawnSync(process.execPath, ['--expose-gc', '--test', '--test-reporter=tap', ...(pattern ? [`--test-name-pattern=${pattern}`] : []), ...files], { cwd: join(base, side), encoding: 'utf8', maxBuffer: 1 << 28 }).stdout
  .split('\n').filter((l) => !/# SKIP/.test(l)).map((l) => /^(not ok|ok) \d+ - (.*)$/.exec(l)).filter(Boolean).map(([, v, name]) => [name, v === 'ok']));
const now = results('new'), before = results('old');
let bad = 0;
for (const [name, passes] of now) {
  const v = !passes ? 'BROKEN' : before.get(name) ? 'SURVIVED' : 'KILLED', kept = v === 'SURVIVED' && keep && new RegExp(keep).test(name);
  if (v === 'BROKEN' || (v === 'SURVIVED' && !kept)) bad++;
  console.log(`${v.padEnd(9)} ${name}${v === 'KILLED' && !before.has(name) ? " (didn't load)" : kept ? ' (kept)' : ''}`);
}
if (!now.size) stop(`no tests ran: look in ${base}`);
console.log(`${now.size} tests, against ${old.join(', ')} at ${at}`);
if (bad) console.log(`(both copies are in ${base})`); else rmSync(base, { recursive: true });
process.exitCode = bad ? 1 : 0;
