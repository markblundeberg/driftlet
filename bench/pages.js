// pages: whole pages made up at random, each played as the kit would play it in front of a learner. A session is a device (a random one of bench/families.js's,
// or one we ship: a template's, a demo's), two to four sliders with the ends its author would give them, and what a hand does: drag fast or slow, jump to an end,
// come back, press reset or pause, kick, put the light out, change a layer's length while it runs, ask for a spectrum midway. It runs through live(), live() in a
// Worker, or the docs' own loop of advance, edit and carry. bench/page-session.js draws, plays and judges one (its head lists the checks); this runs many, and
// tells what they found, what matters first: wrong answers, errors, refusals, then slow frames, one line a cause however often it came.
//
//   npm run pages                              100 sessions
//   npm run pages -- --n 500 --from 1000 --jobs 8
//   npm run pages -- 1234                      one by its number: what it did, what went wrong, and the fewest moves that still do it
//   npm run pages -- 1234 --write repro.mjs    …and those moves as a script of the library's own calls, to run and cut further
//   npm run pages -- --hours 240 --jobs 8 --out run.jsonl      goes on from where run.jsonl ends; run.jsonl.txt is its report, brought up every five minutes
//   npm run pages -- --read run.jsonl          the report alone
//   --known old.jsonl   a cause the old run had too is told last, on a line
//   --device 'semi 17'  that device in every session (a shipped one by its name: --device demos/pn)
//   --tree path         another tree's src and pages (--tree takes a directory)
//   --plant name        a fault put in on purpose (see PLANTS), to see its check find it
//
// A session depends on its number alone: the library's clock is a counter, so a budget stops at the same step on any machine (but a list of devices that
// changes, changes what a number draws). Only the times are the machine's: CPU ms, not wall. A session that hangs or dies is killed, and is a find by its number.
import { spawn } from 'node:child_process';
import { appendFileSync, existsSync, readFileSync, writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';
import { draw, idOf, library, play, shrink, sort, tellOf } from './page-session.js';

export const PLANTS = {
  drift: 'back: a terminal 5 mV from where it was', stuck: "refused: the page doesn't come back", slip: 'frames: one in seven at 20 mV more than its slider',
  late: 'picture: an answer not at its slider', stale: "warning: one whose cause is gone", coarse: 'warning: a reading 10% off its grid', mute: 'error: a refusal without its code',
  throw: 'error: an unhandled rejection', slow: 'slow: 400 ms more a frame',
};
const argv = process.argv.slice(2), flag = (name, dflt) => { const k = argv.indexOf(`--${name}`); return k >= 0 ? argv[k + 1] : dflt; };
const VALUED = ['n', 'from', 'jobs', 'hours', 'out', 'read', 'known', 'device', 'tree', 'plant', 'write', 'limit'];
const tree = flag('tree') ? pathToFileURL(`${resolve(flag('tree'))}/`).href : new URL('../', import.meta.url).href;
const options = { plant: flag('plant') ?? null }, only = flag('device');

// --- what a run has found, kept small however long it goes on: by cause, its count, its devices, the first numbers, the worst of it, and the sessions cut down.
// It reads a run's lines back as it took them: a session { k, kind, page, faults, stats }, a cut { k, id, kind, after, cause, moves } and totals { sum, upto }.
const ORDER = [
  ['WRONG: what a page shows, with nothing said', (c) => ['back', 'frames', 'picture', 'warning'].includes(c)],
  ['BROKEN: thrown, unhandled, hung or dead', (c) => c === 'error' || c === 'died'],
  ['REFUSED, where a better way answers: a fresh page, one call, frames, the slider back', (c, what) => c === 'refused' && /where |doesn't|on a fresh page/.test(what)],
  ['REFUSED, a fresh page too, and no limit named', (c, what) => c === 'refused' && !/: a limit/.test(what)],
  ['SLOW', (c) => c === 'slow'],
  ['ROUGH: promise: false, off in frames and as far off in one call', (c) => c === 'loose'],
  ['A LIMIT named, a fresh page too: an answer to show (is it true?)', (c) => c === 'refused'],
  ['TWO steady states, and the page ends in either: is the device one that has two?', (c) => c === 'two rests'],
];
const size = (v) => (v === undefined || v === null ? '' : v >= 1000 ? v.toExponential(1) : String(Number(v.toPrecision(2))));
const count = (m, x, n = 1) => m.set(x, (m.get(x) ?? 0) + n), most = (m, n = 6) => { const all = [...m].sort((a, b) => b[1] - a[1]); return `${all.slice(0, n).map(([x, c]) => (c > 1 ? `${x} ×${c}` : x)).join(', ')}${all.length > n ? `, ${all.length - n} more` : ''}`; };
const totals = ({ pairs = [], frames = 0, solves = 0, judged = {}, unjudged = {} }) => ({ frames, solves, judged, unjudged, steps: pairs.reduce((t, p) => t + p.steps, 0), one: pairs.reduce((t, p) => t + p.one, 0) });
export class Tally {
  constructor() { this.sessions = 0; this.bad = 0; this.next = 0; this.groups = new Map(); this.sum = { frames: 0, solves: 0, steps: 0, one: 0, judged: {}, unjudged: {} }; }
  add(o) {
    if (o.sum) { this.total(o.sum); this.sessions += o.sum.clean; this.next = Math.max(this.next, o.upto + 1); return null; }
    if (o.id) { const g = this.groups.get(o.id); if (g) g.cuts.push(o); return null; }
    if (!o.faults) return null;
    this.sessions++; this.next = Math.max(this.next, o.k + 1);
    if (o.faults.some((f) => ['back', 'frames', 'picture', 'warning', 'error', 'died'].includes(f.check))) this.bad++;
    if (o.stats) this.total(totals(o.stats));
    for (const f of o.faults) {
      const id = idOf(f), g = this.groups.get(id) ?? this.groups.set(id, { id, check: f.check, what: f.what, n: 0, kinds: new Map(), ks: [], worst: null, cuts: [] }).get(id);
      g.n++; count(g.kinds, o.kind);
      if (g.ks.length < 5) g.ks.push(o.k);
      if (!g.worst || (f.size ?? 0) > (g.worst.size ?? 0)) g.worst = { k: o.k, size: f.size, text: f.text };
    }
    return o;
  }
  total(q) {
    for (const k of ['frames', 'solves', 'steps', 'one']) this.sum[k] += q[k] ?? 0;
    for (const [c, n] of Object.entries(q.judged ?? {})) this.sum.judged[c] = (this.sum.judged[c] ?? 0) + n;
    for (const [c, why] of Object.entries(q.unjudged ?? {})) for (const [w, n] of Object.entries(why)) (this.sum.unjudged[c] ??= {})[w] = (this.sum.unjudged[c][w] ?? 0) + n;
  }
  report({ known = new Set(), took = 0 } = {}) {
    const out = [`${this.sessions} sessions (to number ${this.next - 1}), ${this.bad} with a wrong picture or an error${took ? `, ${took < 6e6 ? `${(took / 6e4).toFixed(0)} min` : `${(took / 3.6e6).toFixed(1)} h`}` : ''}`], told = new Set();
    for (const [title, mine] of ORDER) {
      const here = [...this.groups.values()].filter((g) => !told.has(g.id) && mine(g.check, g.what));
      for (const g of here) told.add(g.id);
      if (!here.length) continue;
      out.push('', `== ${title}`);
      // (the plainest first: what a chart would show, 1% of its range or more; then by how many sorts of device, and how often)
      const plain = (g) => (g.worst.size ?? 1) >= 0.01, reach = (g) => g.kinds.size * 1e6 + g.n, fresh = here.filter((g) => !known.has(g.id)).sort((a, b) => plain(b) - plain(a) || reach(b) - reach(a));
      for (const g of fresh.slice(0, 40)) {
        // (one way to it each: the moves left when a session was cut down, the shortest of each kept)
        const ways = new Map(), shortest = g.cuts.filter((c) => c.after).sort((a, b) => a.moves - b.moves);
        for (const c of shortest) { const w = ways.get(c.cause) ?? ways.set(c.cause, { n: 0, kinds: new Map(), c }).get(c.cause); w.n++; count(w.kinds, c.kind ?? c.after.split(',')[0]); }
        const gone = g.cuts.length - shortest.length;
        out.push(`${String(g.n).padStart(5)} × ${['back', 'frames', 'picture', 'warning', 'error'].includes(g.check) ? `${g.check}: ` : ''}${g.what}${g.worst.size !== undefined && g.worst.size !== null ? `, up to ${size(g.worst.size)}` : ''}`);
        out.push(`          on ${most(g.kinds)}; replay ${[...new Set([...(shortest[0] ? [shortest[0].k] : []), g.worst.k, ...g.ks])].slice(0, 5).join(', ')}`);
        if (g.worst.text) out.push(`          ${g.worst.k}: ${g.worst.text.slice(0, 300)}`);
        for (const w of [...ways.values()].sort((a, b) => b.n - a.n).slice(0, 5)) out.push(`          - ${w.n > 1 ? `${w.n} come to ` : ''}${w.c.cause} (${w.c.k}: ${w.c.after.slice(0, 260)})${w.n > 1 ? `; on ${most(w.kinds, 4)}` : ''}`);
        if (ways.size > 5) out.push(`          - and ${ways.size - 5} other ways`);
        if (gone) out.push(`          - ${gone} didn't come twice, or took too long to cut down`);
      }
      if (fresh.length > 40) out.push(`      and ${fresh.length - 40} other causes: ${fresh.slice(40).reduce((t, g) => t + g.n, 0)} sessions`);
      for (const g of here.filter((q) => known.has(q.id))) out.push(`${String(g.n).padStart(5)} × (known) ${g.what.slice(0, 140)}: ${g.ks.slice(0, 3).join(', ')}`);
    }
    const { frames, solves, steps, one, judged, unjudged } = this.sum;
    out.push('', '== Judged', `${frames} frames, ${solves} solves and edits; ${Object.entries(judged).map(([c, n]) => `${c} ${n}`).join(', ')}`, `steps: ${steps} in frames, ${one} in one call of the same drive, promised or not as they were`);
    for (const [c, why] of Object.entries(unjudged)) out.push(`not judged, ${c}: ${Object.entries(why).sort((a, b) => b[1] - a[1]).slice(0, 8).map(([w, n]) => `${w} ${n}`).join('; ')}`);
    return out.join('\n');
  }
}
// (a run killed at its last line; and a long run's file is more than one string holds)
async function readRun(path, tally = new Tally()) {
  const { createInterface } = await import('node:readline'), { createReadStream } = await import('node:fs');
  for await (const l of createInterface({ input: createReadStream(path), crlfDelay: Infinity })) { let o = null; try { o = JSON.parse(l); } catch { continue; } tally.add(o); }
  return tally;
}

// --- one session, in this process
async function session(k, lib, tell) {
  const s = await draw(k, lib, only);
  tell('loading', { device: s.device, kind: s.kind, page: s.page, engine: s.engine });
  const { faults, stats } = await play(s, lib, { ...options, tell });
  return { k, device: s.device, kind: s.kind, page: s.page, engine: s.engine, faults, stats };
}
async function cutDown(k, id, lib) {
  const s = await draw(k, lib, only), { s: t, again } = await shrink(s, id, lib, options);
  if (!again) return { k, id, after: null };
  const did = t.script.map((g) => sort(t, g));
  return { k, id, kind: s.kind, moves: t.script.length, cause: did.length ? [...new Set(did)].join(', then ') : 'as it opens', after: `${t.device}, ${t.page}, ${t.engine}${t.page === 'play' ? ` (${t.feed}${t.promise ? ', promised' : ''}, ${t.by.toPrecision(3)} s a frame${t.budgetMs === null ? '' : `, budget ${t.budgetMs}`})` : ''}: ${t.script.map((g) => tellOf(t, g)).join('; ') || 'nothing'}` };
}

async function child() {
  const { createInterface } = await import('node:readline'), lib = await library(tree), say = (o) => process.stdout.write(`${JSON.stringify(o)}\n`);
  for await (const line of createInterface({ input: process.stdin, crlfDelay: Infinity })) {
    const { k, id } = JSON.parse(line);
    try { say({ done: id ? await cutDown(k, id, lib) : await session(k, lib, (at, of) => say({ at, of })) }); } catch (e) { say({ done: id ? { k, id, after: null } : { k, device: only ?? '?', kind: 'the fuzzer', faults: [{ check: 'error', what: `the fuzzer threw: ${String(e?.message ?? e).slice(0, 120)}`, text: String(e?.stack).slice(0, 600) }], stats: {} } }); }
  }
  process.exit(0);
}

// --- many, a child process each job: one that hangs is killed, one that dies is a find, and both are replaced
async function many({ from, n, jobs, hours, out, tally, known }) {
  const t0 = Date.now(), until = hours ? t0 + hours * 3.6e6 : Infinity, again = [], asked = new Set();
  let next = from, wrote = Date.now(), clean = new Tally(), upto = from;
  const limit = +flag('limit', 300) * 1000, left = () => (hours ? Date.now() < until : next < from + n);
  const took = () => Date.now() - t0, put = (o) => { if (out) appendFileSync(out, `${JSON.stringify(o)}\n`); };
  // (the sessions with nothing wrong go to the file as totals, every so often: their count is all they say)
  const settle = () => { if (clean.sessions || clean.sum.solves) put({ sum: { ...clean.sum, clean: clean.sessions }, upto }); clean = new Tally(); };
  const save = () => { settle(); if (out) writeFileSync(`${out}.txt`, `${tally.report({ known, took: took() })}\n`); };
  // (a child's CPU time where /proc has it, so that a busy machine kills nothing that's only waiting; wall time elsewhere)
  const spent = (pid) => { try { const f = readFileSync(`/proc/${pid}/stat`, 'utf8').split(') ')[1].split(' '); return (+f[11] + +f[12]) * 10; } catch { return null; } };
  const job = () => new Promise((resolved) => {
    let p = null, task = null, at = '', of = null, ran = 0, timer = null, base = 0, since = 0;
    const start = () => {
      p = spawn(process.execPath, ['--max-old-space-size=1500', new URL(import.meta.url).pathname, '--child', ...argv.filter((a, j) => ['--tree', '--plant', '--device'].includes(a) || ['--tree', '--plant', '--device'].includes(argv[j - 1]))], { stdio: ['pipe', 'pipe', 'ignore'] });
      let part = '';
      const mine = p;
      p.stdout.on('data', (d) => { part += d; for (let j; (j = part.indexOf('\n')) >= 0; part = part.slice(j + 1)) { const m = JSON.parse(part.slice(0, j)); if (m.at) { at = m.at; of = m.of ?? of; } else if (m.done) done(m.done); } });
      p.on('close', (code, signal) => { if (mine !== p) return; p = null; if (task) done(dead(`its process ended (${signal ?? code})`)); else dispatch(); });
      p.stdin.on('error', () => {});
      ran = 0;
    };
    const dead = (why) => (task.id ? { ...task, after: null } : { k: task.k, device: '?', kind: 'not drawn', ...of, faults: [{ check: 'died', what: why, text: `at ${at || 'drawing it'}` }], stats: {} });
    const done = (o) => {
      clearInterval(timer);
      task = null;
      tally.add(o);
      if (o.faults) {
        upto = Math.max(upto, o.k);
        if (!o.faults.length) clean.add(o);
        for (const f of o.faults) {
          // (cut down to the moves that make it: the first two of a cause, then one from each other sort of device)
          const g = tally.groups.get(idOf(f)), key = `${g.id} | ${o.kind}`;
          if (!['died', 'slow'].includes(f.check) && g.cuts.length < 80 && (g.n <= 2 || !asked.has(key))) { asked.add(key); again.push({ k: o.k, id: g.id }); }
          if (g.n > 20 && g.worst.k !== o.k) delete f.text;
        }
        if (o.faults.length) { clean.total(totals(o.stats)); put({ k: o.k, device: o.device, kind: o.kind, page: o.page, engine: o.engine, faults: o.faults }); }
      } else put(o);
      if (Date.now() - wrote > 3e5) { wrote = Date.now(); save(); }
      if (process.stderr.isTTY) process.stderr.write(`\r${tally.sessions} sessions `);
      if (p && ++ran >= 200) { const old = p; p = null; old.stdin.end(); }
      dispatch();
    };
    const dispatch = () => {
      if (task) return;
      if (!again.length && !left()) { const old = p; p = null; old?.stdin.end(); resolved(); return; }
      if (!p) start();
      task = again.length ? again.shift() : { k: next++ };
      at = ''; of = null;
      const mine = task;
      base = spent(p.pid) ?? 0; since = Date.now();
      let busy = base, idle = since;
      timer = setInterval(() => {
        const s = spent(p?.pid), t = s === null ? Date.now() - since : s - base;
        // (waiting on an answer that never comes takes no CPU: a minute of that is its own find)
        if (s === null || s > busy + 100) { busy = s; idle = Date.now(); }
        const still = Date.now() - idle > 60000;
        if (task !== mine || (t < limit && !still)) return;
        const old = p, o = dead(still ? 'an answer that never came (a minute without work)' : `over ${limit / 1000} s in one session${/judging/.test(at) ? ', in a reference of ours' : ''}`); p = null; old.kill('SIGKILL'); done(o);
      }, 2000);
      p.stdin.write(`${JSON.stringify(task)}\n`);
    };
    dispatch();
  });
  await Promise.all(Array.from({ length: jobs }, job));
  save();
  return took();
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  for (const a of argv) if (a.startsWith('--') && a !== '--child' && !VALUED.includes(a.slice(2))) throw new Error(`no option ${a} (${VALUED.map((v) => `--${v}`).join(', ')})`);
  if (options.plant && !PLANTS[options.plant]) throw new Error(`no plant ${options.plant} (${Object.keys(PLANTS).join(', ')})`);
  const one = argv.find((a, j) => /^\d+$/.test(a) && !VALUED.includes((argv[j - 1] ?? '').slice(2))), known = new Set(flag('known') ? (await readRun(flag('known'))).groups.keys() : []);
  if (argv.includes('--child')) await child();
  else if (flag('read')) console.log((await readRun(flag('read'))).report({ known }));
  else if (one !== undefined) {
    const lib = await library(tree), s = await draw(+one, lib, only), { faults, stats } = await play(s, lib, options);
    console.log(`${one}: ${s.device}, a page that ${s.page === 'play' ? `plays (${s.by.toPrecision(3)} s a frame, sliders ${s.feed}, ${s.promise ? 'promised' : 'promise: false'}${s.budgetMs === null ? '' : `, budgetMs ${s.budgetMs}`})` : 'solves'}, ${s.engine}`);
    for (const c of s.controls) console.log(`  slider ${c.kind === 'edit' ? c.paths.map((p) => p[0]).join(' + ') : c.kind === 'light' ? 'light' : `${c.kind} at ${c.terminal}`}: ${c.lo} to ${c.hi}${c.kind === 'edit' ? ' × its own' : ''}${c.log ? ', log' : ''}, opens at ${c.home}`);
    s.script.forEach((g, j) => console.log(`  ${j + 1}. ${tellOf(s, g)}`));
    console.log(`  ${stats.frames} frames, ${stats.solves} solves, ${(stats.ms / 1000).toFixed(1)} s; judged ${JSON.stringify(stats.judged)}${Object.keys(stats.unjudged).length ? `, not ${JSON.stringify(stats.unjudged)}` : ''}`);
    if (!faults.length) console.log('  nothing wrong');
    for (const f of faults) console.log(`\n${idOf(f)}${f.size !== undefined ? ` (${size(f.size)})` : ''}\n  at ${f.step}\n  ${f.text ?? ''}`);
    for (const f of faults.filter((q) => q.check !== 'slow')) {
      const { s: t, again } = await shrink(s, idOf(f), lib, options);
      if (!again) { console.log(`\nit doesn't come twice: ${idOf(f)}`); continue; }
      console.log(`\nthe fewest moves found for ${idOf(f)}:\n  ${t.engine}: ${t.script.map((g) => tellOf(t, g)).join('; ') || 'none: load the page, and come home'}`);
      if (!flag('write')) continue;
      const calls = [];
      await play(t, lib, { ...options, calls });
      const path = flag('write').replace(/(\.mjs)?$/, `${faults.length > 1 ? `-${faults.indexOf(f) + 1}` : ''}.mjs`);
      writeFileSync(path, `// pages ${one}, cut down: ${idOf(f)}\n// ${(f.text ?? '').replace(/\n/g, ' ')}\nimport { compile } from '${new URL('src/index.js', tree).href}';\nimport { live, statusLine } from '${new URL('src/kit.js', tree).href}';\nlet dev, next, s, ticks = 0;\nObject.defineProperty(performance, 'now', { value: () => (ticks += 0.5) }); // (the clock a budget reads, as bench/pages.js keeps it)\nconst read = (r) => r && Object.entries(r.terminals).map(([n, t]) => \`\${n} \${t.V.toPrecision(6)} V \${t.current.toPrecision(6)}\`).join(', ');\nconst ok = (r) => (console.log(r.kind, r.ok ? \`t \${r.time}: \${read(r)}\` : \`REFUSED \${r.reason} | \${r.detail}\`, r.warnings.map((w) => w.code).join(', ')), r.ok ? r : null);\nconst show = ({ result, info }) => console.log(info.failed ? \`REFUSED \${info.reason} | \${info.detail}\` : \`\${info.start} t \${result.time}: \${read(result)}\`, (info.warnings ?? []).map((w) => w.code).join(', '));\n${calls.join('\n')}\n${t.engine === 'loop' ? '' : 'dev.close();\n'}`);
      console.log(`  written to ${path}`);
    }
    process.exit(0);
  } else {
    const out = flag('out'), tally = out && existsSync(out) ? await readRun(out) : new Tally(), from = +flag('from', tally.next);
    const took = await many({ from, n: +flag('n', 100), jobs: Math.max(1, +flag('jobs', 1)), hours: +flag('hours', 0), out, known, tally });
    console.log(tally.report({ known, took }));
  }
}
