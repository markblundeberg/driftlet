// The cutover to driftlet 2.0: src2/, test2/ and bench2/ take the names src/, test/ and bench/, and
// 1.x's trees and the files only 1.x uses go (git keeps them under the tag v1.26.0). Run once, from a
// clean checkout of `next` where src2/ is; it stages everything and commits nothing, so `git diff
// --cached -M` is what it did. It changes names only: what has to change beyond a name (package.json's
// exports and types, the docs' 2.0 marker and the code that reads it, the workflow's two trees, the
// tools that compared 1.x's pages with 2.0's) is the hand commits after it.
//
//   node tools/cutover.js
//
// 1. Deleted (1.x's, and nothing in 2.0 imports them):
//    src/ test/ bench/      1.x's library, suite, benches, stress, combos (bench/combos) and hard cases.
//                           The oracle (tools/oracle) records a 1.x suite from a checkout of 1.26.0
//                           (--root), never from this one, and its default adapter loads that checkout.
//                           test/demos.test.js ran the demo pages on 1.x (none since every page is
//                           2.0's; its sitemap test moved to test2/demos.test.js first) and
//                           test/docs.test.js the 1.x docs (none; test2/docs.test.js holds every page).
//    demos/common.js        the demo helpers bound to 1.x (common2.js is 2.0's, and takes its name).
//    tools/lawsweep.js, tools/lawsweep-devices.js, tools/check-hook.js, tools/fingerprint.js,
//    tools/fingerprint-hook.js
//                           1.x's Device and Solver internals (lawRows, laws.js invariants, the
//                           solver's u vector); 2.0 has its own (test2/guards, bench2/stress, the oracle).
//    films/battery.html, films/battery-sim.js
//                           the battery film, built on 1.x's Device, build() and layer(); tools/film.js
//                           stays (it renders other folders' films, --root).
//    package.json's 1.x scripts (test, bench, hard, stress, combos, lawsweep, fingerprint, types)
//    and the workflow's 1.x jobs (test, stress, combos).
// 2. Renamed (git mv): src2 → src, test2 → test, bench2 → bench, demos/common2.js → demos/common.js,
//    tools/shard-test2.js → tools/shard-test.js, test2/shard-test2.test.js → test/shard-test.test.js
//    (any file whose path holds a renamed name, by the rule in 3); package.json's scripts test2,
//    bench2, stress2, promise2, types2 → test, bench, stress, promise, types.
// 3. Every name rewritten, in every tracked text file but two: src2, test2, bench2, types2, stress2,
//    promise2, common2 and shard-test2 become src, test, bench, types, stress, promise, common and
//    shard-test, as paths (../src2/kit.js, bench2/baseline.json) and as words ("bench2's react 23",
//    "stress2's tally"). The words too, because each one named 2.0's tree or tool, and after this
//    that is the plain name: a comment that said "src2's laws" is still true as "src's", and no "2"
//    is left to name something that no longer exists. A name inside a longer one is left
//    (t3/v2-bistable-src2, a branch: history). Not rewritten: AGENTS.md (the owner's: its lines are
//    proposed in the cutover's report) and CHANGELOG.md (history; it names none).
// Then it removes itself (its work is the commit it stages; the commit before holds it) and prints
// every place a renamed name could still be, which should be none.
import { execFileSync } from 'node:child_process';
import { existsSync, readFileSync, writeFileSync } from 'node:fs';

const git = (...a) => execFileSync('git', a, { encoding: 'utf8', maxBuffer: 256 << 20 });
process.chdir(git('rev-parse', '--show-toplevel').trim());
if (!existsSync('src2')) throw new Error('no src2/: the cutover has run');
if (git('status', '--porcelain').trim()) throw new Error('commit or discard your changes first: the cutover stages its own');

// 1. 1.x's
git('rm', '-r', '-q', 'src', 'test', 'bench');
git('rm', '-q', 'demos/common.js', 'tools/lawsweep.js', 'tools/lawsweep-devices.js', 'tools/check-hook.js', 'tools/fingerprint.js', 'tools/fingerprint-hook.js', 'films/battery.html', 'films/battery-sim.js');

// 2. 2.0's take the names
const NAME = /(?<![\w-])(src|test|bench|types|stress|promise|common|shard-test)2(?!\w)/g;
for (const [a, b] of [['src2', 'src'], ['test2', 'test'], ['bench2', 'bench']]) git('mv', a, b);
const named = (f) => new RegExp(NAME.source).test(f); // (NAME is global: .test would keep its place)
for (const f of git('ls-files', '-z').split('\0').filter((f) => f && f !== 'tools/cutover.js' && named(f))) git('mv', f, f.replace(NAME, '$1'));

// package.json's scripts: 1.x's go, 2.0's take their names, in their places
const pkg = JSON.parse(readFileSync('package.json', 'utf8'));
const ONE_X = new Set(['test', 'bench', 'hard', 'stress', 'combos', 'lawsweep', 'fingerprint', 'types']);
const RENAME = { test2: 'test', bench2: 'bench', stress2: 'stress', promise2: 'promise', types2: 'types' };
pkg.scripts = Object.fromEntries(Object.entries(pkg.scripts).filter(([k]) => !ONE_X.has(k)).map(([k, v]) => [RENAME[k] ?? k, v]));
writeFileSync('package.json', `${JSON.stringify(pkg, null, 2)}\n`);

// the workflow's 1.x jobs: each block from its comments to the next job's
const WF = '.github/workflows/test.yml';
const lines = readFileSync(WF, 'utf8').split('\n'), out = [];
let drop = false;
for (let k = 0; k < lines.length; k++) {
  const job = /^ {2}([\w-]+):\s*$/.exec(lines[k]);
  const lead = /^ {2}#/.test(lines[k]) ? lines.slice(k).find((l) => !/^ {2}#/.test(l)) : null; // a comment: the job it heads
  const heads = job ?? (lead && /^ {2}([\w-]+):\s*$/.exec(lead));
  if (heads) drop = ['test', 'stress', 'combos'].includes(heads[1]) && !/^ {2}# --- 1\.x jobs/.test(lines[k]);
  if (!drop) out.push(lines[k]);
}
writeFileSync(WF, out.join('\n'));

// 3. the names
const KEEP = new Set(['AGENTS.md', 'CHANGELOG.md']);
const files = git('grep', '-lIz', '-P', NAME.source).split('\0').filter((f) => f && !KEEP.has(f) && f !== 'tools/cutover.js');
let n = 0;
for (const f of files) {
  const s = readFileSync(f, 'utf8'), t = s.replace(NAME, (_, w) => (n++, w));
  writeFileSync(f, t);
}
// (.gitignore's /types2/ is now a second /types/)
const ignore = readFileSync('.gitignore', 'utf8').split('\n');
writeFileSync('.gitignore', ignore.filter((l, k) => !(l === '/types/' && ignore.indexOf(l) < k)).join('\n'));
git('rm', '-q', '-f', 'tools/cutover.js');
git('add', '-A');
console.log(`${n} names rewritten in ${files.length} files`);

let left = '';
try {
  left = git('grep', '-nIP', NAME.source, '--', '.', ...[...KEEP].map((f) => `:!${f}`));
} catch {} // (git grep exits 1 on no match)
console.log(left ? `still named:\n${left}` : 'no renamed name is left outside AGENTS.md and CHANGELOG.md');
