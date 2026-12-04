// A demo page's two versions, 1.x's and 2.0's, side by side at the page's slider states: each
// state run through both (in Node, against tools/demo-page.js's stand-in DOM), and every number
// each draws compared: each chart() series (demos/plot.js), each text it writes (readouts,
// captions), each SVG's coordinates. For porting a page to 2.0: every difference it lists is one
// to explain (a grid, a constant, a law 2.0 writes otherwise), and its timings are the page's in Node.
//
//   node tools/states.js <page> [options]
//     --old <rev | file>   1.x's page: a file, or the page at a git rev (default: the newest commit
//                          at which demos/<page> imported '../src/', or the working tree's if it still does)
//     --new <file>         2.0's page (default: demos/<page> in the working tree, when it imports '../src2/')
//     --state id=v,id=v    a state to add (repeatable); the defaults are the page's own values,
//                          and each control at its min and at its max, the others at their values
//     --only               just the --state states (and the page's own values)
//     --query <q>          location.search for every run (?t=…, say), without the '?'
//     --frames <n>         animation frames each run (4)
//     --tol <r>            relative difference below which two numbers are the same (1e-6)
//     --json <file>        everything, for a closer look
//     --md <file>          the tables as markdown (also printed)
//
// A run that throws or writes console.error is listed with its error. The first run of each tree
// loads its modules and warms the JIT, so it's reported apart ("first load"), the page's own values
// then rerun as a state.

import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { join, basename } from 'node:path';
import { root } from './trees.js';
import { runPage, recordingPlot, controls, pageTreeOf } from './demo-page.js';

const args = process.argv.slice(2);
const opt = (name, fallback) => {
  const k = args.indexOf(`--${name}`);
  return k >= 0 ? args[k + 1] : fallback;
};
const all = (name) => args.flatMap((a, k) => (a === `--${name}` ? [args[k + 1]] : []));
const page = args.find((a, k) => !a.startsWith('--') && !args[k - 1]?.startsWith('--'));
if (!page) {
  console.error('usage: node tools/states.js <page> [--old rev|file] [--new file] [--state id=v,…] [--only] [--query q] [--frames n] [--tol r] [--json file] [--md file]');
  process.exit(2);
}
const name = basename(page).replace(/\.html$/, '');
const pagePath = `demos/${name}.html`;
const tol = +opt('tol', 1e-6), frames = +opt('frames', 4), query = opt('query', '');

// The two versions.
const git = (...a) => execFileSync('git', ['-C', root, ...a], { encoding: 'utf8', maxBuffer: 64 << 20 });
const working = existsSync(join(root, pagePath)) ? readFileSync(join(root, pagePath), 'utf8') : null;
function oldVersion() {
  const o = opt('old');
  if (o && existsSync(o)) return { html: readFileSync(o, 'utf8'), from: o };
  if (o) return { html: git('show', `${o}:${pagePath}`), from: `${pagePath} at ${o}` };
  if (working && pageTreeOf(working) === 'src') return { html: working, from: `${pagePath} (working tree)` };
  for (const rev of git('log', '--format=%H', '--', pagePath).split('\n').filter(Boolean)) {
    let html;
    try {
      html = git('show', `${rev}:${pagePath}`);
    } catch {
      continue;
    }
    if (pageTreeOf(html) === 'src') return { html, from: `${pagePath} at ${rev.slice(0, 7)}` };
  }
  return null;
}
const old = oldVersion();
const neu = opt('new') ? { html: readFileSync(opt('new'), 'utf8'), from: opt('new') } : working && pageTreeOf(working) === 'src2' ? { html: working, from: `${pagePath} (working tree)` } : null;
const versions = [old && { tree: '1.x', ...old }, neu && { tree: '2.0', ...neu }].filter(Boolean);
if (versions.length === 0) throw new Error(`no version of ${pagePath} to run`);
for (const v of versions) if (pageTreeOf(v.html) !== (v.tree === '2.0' ? 'src2' : 'src')) throw new Error(`${v.from} isn't a ${v.tree} page (by its imports, tools/trees.js)`);

// The states: the page's own values, each control at its ends, and any given.
const ctl = controls(versions.at(-1).html);
const defaults = Object.fromEntries(ctl.map((c) => [c.id, c.value]));
const parse = (s) => Object.fromEntries(s.split(',').map((kv) => {
  const [k, v] = kv.split('=');
  if (!(k in defaults)) throw new Error(`--state ${s}: no control '${k}' on the page (${Object.keys(defaults).join(', ')})`);
  return [k, v === 'true' ? true : v === 'false' ? false : v];
}));
const states = [{}];
if (!args.includes('--only')) {
  for (const c of ctl) {
    if (c.type === 'range' || c.type === 'number') for (const end of [c.min, c.max]) if (end !== undefined && end !== c.value) states.push({ [c.id]: end });
    if (c.type === 'checkbox') states.push({ [c.id]: !c.value });
    if (c.type === 'select') for (const o of c.options) if (o !== c.value) states.push({ [c.id]: o });
  }
}
for (const s of all('state')) states.push(parse(s));
const label = (s) => (Object.keys(s).length ? Object.entries(s).map(([k, v]) => `${k}=${v}`).join(', ') : 'page values');

// The numbers a run drew, flattened: key → { kind, values, text }.
const NUM = /[−-]?(?:\d+\.?\d*|\.\d+)(?:e[−+-]?\d+)?/gi;
const numbers = (s) => [...String(s).matchAll(NUM)].map((m) => +m[0].replace('−', '-'));
function drawn(run) {
  const out = {};
  for (const [id, spec] of Object.entries(run.charts)) {
    (spec.series ?? []).forEach((s, k) => {
      const key = `chart ${id}: ${s.label ?? `series ${k}`}`;
      out[`${key} (x)`] = { kind: 'series', values: Array.from(s.x ?? [], Number) };
      out[`${key} (y)`] = { kind: 'series', values: Array.from(s.y ?? [], Number) };
    });
  }
  for (const [id, t] of Object.entries(run.texts)) out[`text #${id}`] = { kind: 'text', text: t, values: numbers(t) };
  for (const [id, svg] of Object.entries(run.svgs)) {
    const coords = [...svg.matchAll(/\s(?:d|points)="([^"]*)"/g)].flatMap((m) => numbers(m[1]));
    const words = [...svg.matchAll(/>([^<>]+)</g)].map((m) => m[1].trim()).filter(Boolean).join(' · ');
    out[`svg #${id} (coordinates, px)`] = { kind: 'svg', values: coords };
    out[`svg #${id} (text)`] = { kind: 'text', text: words, values: numbers(words) };
  }
  return out;
}

// Two lists of numbers: the worst relative difference (each against the larger of the list's
// magnitude and the pair's own), with where it is and both values there.
function compare(a, b) {
  if (a.length !== b.length) return { same: false, note: `${a.length} numbers against ${b.length}` };
  let worst = 0, at = -1;
  const scale = Math.max(...a.map(Math.abs), ...b.map(Math.abs), 0);
  for (let k = 0; k < a.length; k++) {
    const x = a[k], y = b[k];
    if (Object.is(x, y) || (Number.isNaN(x) && Number.isNaN(y))) continue;
    const d = Number.isFinite(x) && Number.isFinite(y) ? Math.abs(x - y) / Math.max(scale, Math.abs(x), Math.abs(y), Number.MIN_VALUE) : Infinity;
    if (d > worst) [worst, at] = [d, k];
  }
  return { same: worst <= tol, worst, at, a: a[at], b: b[at] };
}
const fmt = (v) => (typeof v === 'number' ? (Number.isFinite(v) ? +v.toPrecision(10) : String(v)) : v);
const short = (t, n = 160) => (t.length > n ? `${t.slice(0, n - 1)}…` : t);

const results = [];
console.log(`${name}: ${versions.map((v) => `${v.tree} ← ${v.from}`).join('; ')}; ${states.length} states`);
const warm = {};
for (const v of versions) {
  const r = await runPage(v.html, { values: {}, query, frames, plot: recordingPlot });
  warm[v.tree] = { ms: r.ms, errors: r.errors.map(String) };
}
for (const s of states) {
  const runs = {};
  for (const v of versions) runs[v.tree] = await runPage(v.html, { values: s, query, frames, plot: recordingPlot });
  const row = { state: s, label: label(s), runs: {}, items: [] };
  for (const [tree, r] of Object.entries(runs)) row.runs[tree] = { ms: r.ms, errors: r.errors.map((e) => String(e?.message ?? e).split('\n')[0]) };
  if (versions.length === 2) {
    const [A, B] = [drawn(runs['1.x']), drawn(runs['2.0'])];
    for (const key of [...new Set([...Object.keys(A), ...Object.keys(B)])]) {
      const a = A[key], b = B[key];
      if (!a || !b) {
        row.items.push({ key, only: a ? '1.x' : '2.0', text: short((a ?? b).text ?? `${(a ?? b).values.length} numbers`) });
        continue;
      }
      const c = compare(a.values, b.values);
      const words = a.kind === 'text' && a.text.replace(NUM, '#') !== b.text.replace(NUM, '#');
      row.items.push({ key, ...c, ...(words || (a.kind === 'text' && !c.same) ? { textA: short(a.text), textB: short(b.text), wordsDiffer: words } : {}) });
    }
  }
  results.push(row);
}

// The tables.
const lines = [];
const trees = versions.map((v) => v.tree);
lines.push(`# ${name}: ${trees.join(' against ')} at ${states.length} states`, '');
lines.push(versions.map((v) => `- ${v.tree}: ${v.from}`).join('\n'), '');
lines.push(`First load (modules and JIT, the page's own values): ${trees.map((t) => `${t} ${warm[t].ms.toFixed(0)} ms${warm[t].errors.length ? ` (${warm[t].errors.length} errors)` : ''}`).join(', ')}.`, '');
lines.push(`| state | ${trees.map((t) => `${t} ms`).join(' | ')} | ${versions.length === 2 ? 'drawn items that differ | worst relative difference: item [index]: 1.x / 2.0 |' : ''}`);
lines.push(`|---|${trees.map(() => '---|').join('')}${versions.length === 2 ? '---|---|' : ''}`);
for (const row of results) {
  const ms = trees.map((t) => `${row.runs[t].ms.toFixed(0)}${row.runs[t].errors.length ? ` **${row.runs[t].errors.length} errors**` : ''}`);
  let tail = '';
  if (versions.length === 2) {
    const differ = row.items.filter((i) => !i.same);
    const worst = row.items.filter((i) => Number.isFinite(i.worst)).sort((x, y) => y.worst - x.worst)[0];
    tail = ` ${differ.length} of ${row.items.length} | ${worst ? `${worst.worst.toExponential(2)}: ${worst.key}${worst.at >= 0 ? ` [${worst.at}]: ${fmt(worst.a)} / ${fmt(worst.b)}` : ''}` : '—'} |`;
  }
  lines.push(`| ${row.label} | ${ms.join(' | ')} |${tail}`);
}
if (versions.length === 2) {
  lines.push('', `Each difference over ${tol} (relative), by state: the 1.x and 2.0 values where it's worst.`, '');
  for (const row of results) {
    const differ = row.items.filter((i) => !i.same);
    const errs = trees.flatMap((t) => row.runs[t].errors.map((e) => `${t} error: ${e}`));
    if (differ.length === 0 && errs.length === 0) continue;
    lines.push(`**${row.label}**`, '');
    for (const e of errs) lines.push(`- ${short(e, 400)}`);
    for (const i of differ) {
      if (i.only) lines.push(`- ${i.key}: only ${i.only} draws it (${i.text})`);
      else if (i.note) lines.push(`- ${i.key}: ${i.note}`);
      else lines.push(`- ${i.key}: ${i.worst.toExponential(2)} at [${i.at}], ${fmt(i.a)} / ${fmt(i.b)}${i.wordsDiffer ? ` (words differ: 1.x "${i.textA}" / 2.0 "${i.textB}")` : i.textA ? ` (1.x "${i.textA}" / 2.0 "${i.textB}")` : ''}`);
    }
    lines.push('');
  }
}
const md = lines.join('\n');
console.log(md);
if (opt('md')) writeFileSync(opt('md'), `${md}\n`);
if (opt('json')) writeFileSync(opt('json'), JSON.stringify({ page: name, versions: versions.map(({ tree, from }) => ({ tree, from })), warm, results }, null, 1));
const failed = results.some((r) => Object.values(r.runs).some((x) => x.errors.length));
process.exitCode = failed ? 1 : 0;
