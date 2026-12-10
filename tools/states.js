// A demo page's two versions side by side at the page's slider states: each state run through both
// (in Node, against tools/demo-page.js's stand-in DOM), and every number each draws compared: each
// chart() series (demos/plot.js), each text it writes (readouts, captions), each SVG's coordinates.
// Its use: a speed or solver change, the page on a base tree against the page here (--base), where
// every difference it lists is the change's to explain (without --base, the page here alone, its
// states and timings). Its timings are the page's in Node.
//
//   node tools/states.js <page> [options]
//     --base <dir | ref>   the page on another tree, run against that tree's src/ and demos/
//                          helpers, beside the page here: a directory (a worktree, a snapshot) or a
//                          git ref (its files extracted once into the temporary directory). With it,
//                          the two columns are 'base' and 'work'.
//     --clock virtual      performance.now() and Date.now() off a counter for each run, 0.01 ms a
//                          read (tools/demo-page.js): a frame budget and a "solved in" readout then
//                          depend on the code's reads, not the machine's load, so two runs of one
//                          tree draw the same numbers. The ms columns are that clock's. (Default
//                          real: the page's own time in Node.) Pair it with --settle 1000 where a
//                          page sets a timer (a check that fires after a delay).
//     --settle <ms>        real time each run waits after its frames, and after each move (50)
//     --new <file>         the page here (default: demos/<page> in the working tree)
//     --state id=v,id=v    a state to add (repeatable); the defaults are the page's own values,
//                          and each control at its min and at its max, the others at their values
//     --only               just the --state states (and the page's own values)
//     --query <q>          location.search for every run (?t=…, say), without the '?'
//     --frames <n>         animation frames each run (4)
//     --worker             give each run a Worker (tools/demo-page.js's stand-in, a Node thread), so a
//                          page's solves sent to driftlet/worker run there; without it they run on
//                          the page's thread (offThread false, as in a screenshot)
//     --tol <r>            relative difference below which two numbers are the same (1e-6)
//     --json <file>        everything, for a closer look
//     --md <file>          the tables as markdown (also printed)
//
// A run that throws or writes console.error is listed with its error. The first run of each tree
// loads its modules and warms the JIT, so it's reported apart ("first load"), the page's own values
// then rerun as a state.

import { writeFileSync } from 'node:fs';
import { basename } from 'node:path';
import { runPage, recordingPlotAt, controls, versionsOf } from './demo-page.js';

const args = process.argv.slice(2);
const opt = (name, fallback) => {
  const k = args.indexOf(`--${name}`);
  return k >= 0 ? args[k + 1] : fallback;
};
const all = (name) => args.flatMap((a, k) => (a === `--${name}` ? [args[k + 1]] : []));
const FLAGS = ['--only', '--worker'];
const page = args.find((a, k) => !a.startsWith('--') && !(args[k - 1]?.startsWith('--') && !FLAGS.includes(args[k - 1])));
if (!page) {
  console.error('usage: node tools/states.js <page> [--base dir|ref] [--clock real|virtual] [--settle ms] [--new file] [--state id=v,…] [--only] [--query q] [--frames n] [--worker] [--tol r] [--json file] [--md file]');
  process.exit(2);
}
const name = basename(page).replace(/\.html$/, '');
const tol = +opt('tol', 1e-6), frames = +opt('frames', 4), query = opt('query', ''), clock = opt('clock', 'real'), settle = +opt('settle', 50);

// The two versions.
const { versions } = versionsOf(page, { new: opt('new'), base: opt('base') });
const [A0, B0] = versions.map((v) => v.tree); // ('base' and 'work', or 'work' alone)
const worker = args.includes('--worker');
const run = (v, values) => runPage(v.html, { values, query, frames, plot: recordingPlotAt(v.root), root: v.root, clock, settle, worker });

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
// (a plot's element ids count the plots drawn in the process, so they differ between any two runs)
const unid = (s) => String(s).replace(/driftlet-plot-[a-z0-9-]+/g, 'driftlet-plot-ID');
function drawn(run) {
  const out = {};
  for (const [id, spec] of Object.entries(run.charts)) {
    (spec.series ?? []).forEach((s, k) => {
      const key = `chart ${id}: ${s.label ?? `series ${k}`}`;
      out[`${key} (x)`] = { kind: 'series', values: Array.from(s.x ?? [], Number) };
      out[`${key} (y)`] = { kind: 'series', values: Array.from(s.y ?? [], Number) };
    });
  }
  for (const [id, t0] of Object.entries(run.texts)) { const t = unid(t0); out[`text #${id}`] = { kind: 'text', text: t, values: numbers(t) }; }
  for (const [id, svg0] of Object.entries(run.svgs)) {
    const svg = unid(svg0);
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
console.log(`${name}: ${versions.map((v) => `${v.tree} ← ${v.from}`).join('; ')}; ${states.length} states${clock === 'virtual' ? ', on the virtual clock' : ''}`);
const warm = {};
for (const v of versions) {
  const r = await run(v, {});
  warm[v.tree] = { ms: r.ms, errors: r.errors.map(String) };
}
for (const s of states) {
  const runs = {};
  for (const v of versions) runs[v.tree] = await run(v, s);
  const row = { state: s, label: label(s), runs: {}, items: [] };
  for (const [tree, r] of Object.entries(runs)) row.runs[tree] = { ms: r.ms, errors: r.errors.map((e) => String(e?.message ?? e).split('\n')[0]) };
  if (versions.length === 2) {
    const [A, B] = [drawn(runs[A0]), drawn(runs[B0])];
    for (const key of [...new Set([...Object.keys(A), ...Object.keys(B)])]) {
      const a = A[key], b = B[key];
      if (!a || !b) {
        row.items.push({ key, only: a ? A0 : B0, text: short((a ?? b).text ?? `${(a ?? b).values.length} numbers`) });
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
lines.push(`# ${name}: ${trees.join(' against ')} at ${states.length} states${clock === 'virtual' ? ' (virtual clock: ms are its reads, 0.01 ms each)' : ''}`, '');
lines.push(versions.map((v) => `- ${v.tree}: ${v.from}`).join('\n'), '');
lines.push(`First load (modules and JIT, the page's own values): ${trees.map((t) => `${t} ${warm[t].ms.toFixed(0)} ms${warm[t].errors.length ? ` (${warm[t].errors.length} errors)` : ''}`).join(', ')}.`, '');
lines.push(`| state | ${trees.map((t) => `${t} ms`).join(' | ')} | ${versions.length === 2 ? `drawn items that differ | worst relative difference: item [index]: ${A0} / ${B0} |` : ''}`);
lines.push(`|---|${trees.map(() => '---|').join('')}${versions.length === 2 ? '---|---|' : ''}`);
for (const row of results) {
  const ms = trees.map((t) => `${row.runs[t].ms.toFixed(clock === 'virtual' ? 2 : 0)}${row.runs[t].errors.length ? ` **${row.runs[t].errors.length} errors**` : ''}`);
  let tail = '';
  if (versions.length === 2) {
    const differ = row.items.filter((i) => !i.same);
    const worst = row.items.filter((i) => Number.isFinite(i.worst)).sort((x, y) => y.worst - x.worst)[0];
    tail = ` ${differ.length} of ${row.items.length} | ${worst ? `${worst.worst.toExponential(2)}: ${worst.key}${worst.at >= 0 ? ` [${worst.at}]: ${fmt(worst.a)} / ${fmt(worst.b)}` : ''}` : '—'} |`;
  }
  lines.push(`| ${row.label} | ${ms.join(' | ')} |${tail}`);
}
if (versions.length === 2) {
  lines.push('', `Each difference over ${tol} (relative), by state: the ${A0} and ${B0} values where it's worst.`, '');
  for (const row of results) {
    const differ = row.items.filter((i) => !i.same);
    const errs = trees.flatMap((t) => row.runs[t].errors.map((e) => `${t} error: ${e}`));
    if (differ.length === 0 && errs.length === 0) continue;
    lines.push(`**${row.label}**`, '');
    for (const e of errs) lines.push(`- ${short(e, 400)}`);
    for (const i of differ) {
      if (i.only) lines.push(`- ${i.key}: only ${i.only} draws it (${i.text})`);
      else if (i.note) lines.push(`- ${i.key}: ${i.note}`);
      else lines.push(`- ${i.key}: ${i.worst.toExponential(2)} at [${i.at}], ${fmt(i.a)} / ${fmt(i.b)}${i.wordsDiffer ? ` (words differ: ${A0} "${i.textA}" / ${B0} "${i.textB}")` : i.textA ? ` (${A0} "${i.textA}" / ${B0} "${i.textB}")` : ''}`);
    }
    lines.push('');
  }
}
const md = lines.join('\n');
console.log(md);
if (opt('md')) writeFileSync(opt('md'), `${md}\n`);
if (opt('json')) writeFileSync(opt('json'), JSON.stringify({ page: name, versions: versions.map(({ tree, from }) => ({ tree, from })), clock, warm, results }, null, 1));
const failed = results.some((r) => Object.values(r.runs).some((x) => x.errors.length));
process.exitCode = failed ? 1 : 0;
