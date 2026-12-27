// edits: what does a change to src/ do to a page that edits a device and solves it? The first device of each template
// (as the older version's guide and docs have it: pages already written) is built by each version, and in each, one at a time: every number in it
// doubled, and zeroed (a list's first three); its T 12 K up and 25 down; each optional part left out. Then it's solved at rest, solved with its last
// terminal 50 mV on, and run ten steps from rest to there (npm run goes-on is the test of steps).
//
//   npm run edits                          beside the last tag: refusals gone or come, warnings gone or come, numbers that moved
//   npm run edits -- --against v2.8.0      beside another commit, or another tree's folder
//   npm run edits -- --jobs 4              four at a time
//   npm run edits -- --same                fails (exit 1) on any difference at all, to the last digit: for a change that should make none
//
// Without --same it's a list to read, before a release: a refusal that went is right if what answers now is, and a warning that
// went took its sentence off somebody's page.
import { existsSync, mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { spawn, execFileSync } from 'node:child_process';
import { pathToFileURL, fileURLToPath } from 'node:url';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { blocksOf, local, entry } from '../test/docs-run.js';
import { root } from '../tools/repo.js';

const PAGES = ['README.md', 'llms.txt', ...['templates-semiconductors', 'templates-electrochemistry', 'templates-physiology', 'faces'].map((name) => `docs/${name}.md`)];

const argv = process.argv.slice(2), flag = (name, or) => { const k = argv.indexOf(`--${name}`); return k < 0 ? or : argv[k + 1]; };
const module64 = (code) => `data:text/javascript;base64,${Buffer.from(code).toString('base64')}`;
const srcOf = (tree) => pathToFileURL(join(tree, 'src/')).href, here = srcOf(root);

/** An example's first device, built by a tree's own kit and compile (an example that compiles none gives undefined). */
async function deviceOf(code, tree) {
  const index = entry('index').replace(here, srcOf(tree)), { log } = console;
  const taking = module64(`export * from '${index}'; import { compile as real } from '${index}'; export const compile = (def) => { throw Object.assign(new Error('taken'), { dev: real(def) }); };`);
  console.log = () => {}; // (what it prints on its way)
  try { await import(module64(local(code).replaceAll(here, srcOf(tree)).replaceAll(`'${index}'`, `'${taking}'`))); } catch (error) { if (!error.dev) throw error; return error.dev; } finally { console.log = log; }
}

const isPlain = (x) => x !== null && typeof x === 'object' && !Array.isArray(x);
/** Every plain edit of a definition: [name, patch]. A list is replaced whole, with one number in it changed. */
function editsOf(def) {
  const out = [['as written', {}], ['T + 12', { T: def.T + 12 }], ['T - 25', { T: def.T - 25 }]];
  // `put` makes the patch that sets this place
  const walk = (x, at, put) => {
    if (typeof x === 'number' && Number.isFinite(x)) { if (x) out.push([`${at} × 2`, put(2 * x)], [`${at} = 0`, put(0)]); }
    else if (Array.isArray(x)) x.slice(0, 3).forEach((v, k) => walk(v, `${at}/${k}`, (w) => put(x.with(k, w))));
    else if (isPlain(x)) for (const [k, v] of Object.entries(x)) if (k !== 'own') walk(v, `${at}/${k}`, (w) => put({ ...x, [k]: w }));
  };
  const top = (path, x) => { // by '/'-paths down to a list, or a leaf
    if (isPlain(x)) { for (const [k, v] of Object.entries(x)) if (k !== 'own') top(`${path}/${k}`, v); out.push([`${path} left out`, { [path]: undefined }]); }
    else walk(x, path, (w) => ({ [path]: w }));
  };
  for (const r of def.regions) for (const [k, v] of Object.entries(r)) if (k !== 'name' && k !== 'material') top(`regions/${r.name}/${k}`, v);
  for (const [k, v] of Object.entries(def)) if (!['T', 'regions', 'species', 'library'].includes(k)) top(k, v);
  // (a device of hundreds of numbers, a double-layer capacitor with its two porous carbons, by every eighth: whole, it took five times all the others' time)
  return out.length > 300 ? out.filter(([name], k) => k < 3 || k % 8 === 0) : out;
}

/** What a device makes of an edit: how it ended, in words; every terminal's V and current; its warnings. */
function outcome(dev, patch) {
  const codes = new Set(), at = [], read = (r) => { for (const w of r.warnings ?? []) codes.add(w.code); for (const q of Object.values((r.ok && r.terminals) || {})) at.push(q.V, q.current); return r; };
  let how = 'answers';
  try {
    const next = dev.edit(patch), rest = read(next.solve());
    if (!rest.ok) how = `stops: ${rest.reason}`;
    else {
      // (its last terminal that passes anything: a blocked one takes no V)
      const more = (t) => ({ [t]: (rest.terminals[t].V || 0) + 0.05 }), V = Object.keys(rest.terminals).reverse().map(more).find((v) => { try { return next.solve({ from: rest, V: v, budgetMs: 0 }); } catch { return false; } });
      const on = V && read(next.solve({ from: rest, V })), run = V && read(next.advance({ from: rest, V, by: 1e-6, numerics: { maxAttempts: 10 } }));
      if (on?.ok === false) how = `answers at rest, stops 50 mV on: ${on.reason}`; else if (run?.ok === false && run.code !== 'advance.steps') how = `answers, its run stops short: ${run.reason}`;
    }
  } catch (error) { how = `refuses: ${error.message}`; }
  return { how, at, codes: [...codes].sort() };
}

if (flag('shard')) {
  const [a, b] = flag('shard').split('/').map(Number), then = flag('tree'), seen = new Set();
  let n = 0;
  for (const page of PAGES) for (const { code, line } of blocksOf(readFileSync(join(then, page), 'utf8')).examples) {
    if (!/(?<![.\w])compile\(/.test(code)) continue;
    const id = `${page}:${line}`, was = await deviceOf(code, then), text = JSON.stringify(was?.definition);
    if (!was || seen.has(text)) continue;
    seen.add(text);
    let now, broke;
    try { now = await deviceOf(code, root); } catch (error) { broke = `refuses: ${error.message}`; }
    for (const [name, patch] of editsOf(was.definition)) if (n++ % b === a) console.log(JSON.stringify({ id: `${id} | ${name}`, was: outcome(was, patch), now: broke ? { how: broke, at: [], codes: [] } : outcome(now, patch) }));
  }
} else {
  const against = flag('against') ?? execFileSync('git', ['describe', '--tags', '--abbrev=0'], { cwd: root, encoding: 'utf8' }).trim(), jobs = +flag('jobs', 1), t0 = performance.now();
  const made = existsSync(against) ? null : mkdtempSync(join(tmpdir(), 'edits-')), then = made ?? resolve(against);
  if (made) execFileSync('tar', ['-x', '-C', made], { input: execFileSync('git', ['archive', against, 'src', 'docs', 'README.md', 'llms.txt', 'package.json'], { cwd: root, maxBuffer: 1 << 28 }) });
  const text = await Promise.all(Array.from({ length: jobs }, (_, k) => new Promise((done, fail) => {
    let out = '';
    const p = spawn(process.execPath, [fileURLToPath(import.meta.url), '--shard', `${k}/${jobs}`, '--tree', then], { stdio: ['ignore', 'pipe', 'inherit'] });
    p.stdout.on('data', (d) => { out += d; });
    p.on('close', (code) => (code ? fail(new Error(`a worker ended with ${code}`)) : done(out)));
  })));
  if (made) rmSync(made, { recursive: true });
  const all = text.join('').trim().split('\n').map((l) => JSON.parse(l)).sort((a, b) => a.id.localeCompare(b.id, 'en', { numeric: true }));
  const kind = (q) => q.how.split(':')[0], less = (a, b) => a.filter((x) => !b.includes(x)), show = (title, list, words) => { if (list.length) console.log(`\n${title} (${list.length}):\n${list.map((q) => `  ${q.id} :: ${words(q)}`).join('\n')}`); };
  const count = (side) => { const n = {}; for (const q of all) n[kind(q[side])] = (n[kind(q[side])] ?? 0) + 1; return Object.entries(n).sort(([, x], [, y]) => y - x).map(([k, v]) => `${v} ${k}`).join(', '); };
  // (as a part of the larger; under a nanovolt, or a nanoampere a square metre, nothing)
  const apart = ({ was, now }) => was.at.reduce((m, v, k) => Math.max(m, Math.abs(v - now.at[k]) / Math.max(Math.abs(v), Math.abs(now.at[k]), 1e-9)), 0);
  const ended = all.filter((q) => kind(q.was) !== kind(q.now)), rest = all.filter((q) => kind(q.was) === kind(q.now)), moved = rest.map((q) => ({ ...q, by: apart(q) })).filter((q) => q.by > 0 || q.was.at.length !== q.now.at.length).sort((a, b) => b.by - a.by);
  const differ = all.filter((q) => JSON.stringify(q.was) !== JSON.stringify(q.now));
  console.log(`${all.length} edits of ${new Set(all.map((q) => q.id.split(' | ')[0])).size} devices, ${((performance.now() - t0) / 1000).toFixed(0)} s. ${against}: ${count('was')}. Here: ${count('now')}. ${all.length - differ.length} the same to the last digit and word.`);
  show('Ends another way', ended, (q) => `${q.was.how.slice(0, 160)} → ${q.now.how.slice(0, 160)}${q.now.codes.length ? ` [${q.now.codes.join(' ')}]` : ''}`);
  show('Warns less', rest.filter((q) => less(q.was.codes, q.now.codes).length), (q) => less(q.was.codes, q.now.codes).join(' '));
  show('Warns more', rest.filter((q) => less(q.now.codes, q.was.codes).length), (q) => less(q.now.codes, q.was.codes).join(' '));
  show('Same end, other words', rest.filter((q) => q.was.how !== q.now.how), (q) => `${q.was.how.slice(0, 160)} → ${q.now.how.slice(0, 160)}`);
  show('Numbers that moved, the farthest first', moved.slice(0, 40), (q) => `${(100 * q.by).toPrecision(2)}%`);
  if (moved.length > 40) console.log(`  … and ${moved.length - 40} more`);
  if (argv.includes('--same') && differ.length) process.exitCode = 1;
}
