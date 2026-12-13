// Runs the 2.0 suite (test/) with every refusal, warning and thrown message recorded
// (tools/refusal-sink.js), then scans them for an internal key (src/names.js RAW): each one a
// message that reached a user in the solver's vocabulary, not the definition's, and for a key
// names.js read short of (a mis-parse, which RAW alone can't see). Exits 1 if any did.
// Then the refusals and warnings as a page shows them (kind 'page', api.js): how many of each code, and any whose words
// test/page-words.js wouldn't pass, which fails too.
// Usage: node tools/refusals.js [test files…] (default test/*.test.js); the log is kept at
// DRIFTLET_REFUSAL_LOG, or a temporary file it names.
import { spawnSync } from 'node:child_process';
import { readFileSync, mkdtempSync, existsSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';
import { RAW } from '../src/names.js';
import { problems } from '../test/page-words.js';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const log = process.env.DRIFTLET_REFUSAL_LOG ?? join(mkdtempSync(join(tmpdir(), 'driftlet-refusals-')), 'refusals.jsonl');
const files = process.argv.slice(2).length ? process.argv.slice(2) : ['test/*.test.js'];
const run = spawnSync(process.execPath, ['--expose-gc', '--import', './tools/refusal-sink.js', '--test', `--test-concurrency=${process.env.CONCURRENCY ?? 2}`, '--test-reporter=dot', ...files],
  { cwd: root, env: { ...process.env, DRIFTLET_REFUSAL_LOG: log }, stdio: ['ignore', 'inherit', 'inherit'] });
const entries = existsSync(log) ? readFileSync(log, 'utf8').split('\n').filter(Boolean).map((l) => JSON.parse(l)) : [];
// (a key names.js stopped reading short of, its name or family outside the grammar: names.js tells
// the observer, and leaves the key raw)
const raw = entries.filter((e) => e.kind === 'misparse' || RAW.test(e.text));
const seen = new Set();
for (const e of raw) {
  const key = e.text.replace(/\d+(\.\d+)?(e[+-]?\d+)?/g, '#');
  if (seen.has(key)) continue;
  seen.add(key);
  console.log(`RAW KEY (${e.kind}, ${e.test?.replace(`${root}/`, '')}): ${e.text.slice(0, 400)}`);
}
const pages = entries.filter((e) => e.kind === 'page'), codes = new Map();
let poor = 0;
for (const e of pages) {
  codes.set(e.code, (codes.get(e.code) ?? 0) + 1);
  const wrong = e.code === 'call.refused' ? [] : problems({ ...e, message: e.text }, { unsized: true });
  if (wrong.length) { poor++; console.log(`WORDS (${e.code}, ${e.test?.replace(`${root}/`, '')}): ${wrong.join('; ')}: ${e.text}`); }
}
console.log(`${pages.length} refusals and warnings a page shows: ${[...codes].sort((a, b) => b[1] - a[1]).map(([c, n]) => `${c} ${n}`).join(', ')}; ${poor} in poor words`);
const by = (k) => entries.filter((e) => e.kind === k).length;
console.log(`${entries.length} messages read (${by('reason')} reasons, ${by('warning')} warnings, ${by('thrown')} thrown, ${by('misparse')} keys read short) from ${files.join(' ')}; ${raw.length} with an internal key (${seen.size} distinct); the suite ${run.status === 0 ? 'passed' : `exited ${run.status}`}; log ${log}`);
process.exit(raw.length || poor || entries.length === 0 ? 1 : 0);
