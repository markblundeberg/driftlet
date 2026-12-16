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
//   npm run pages -- --hours 240 --jobs 8 --from 1000000000 --out run.json   what it has found so far, all of it, in one small file written whole every five
//                                              minutes; run.json.txt is the report. Begun again with the file there, on any machine, it goes on from it
//   npm run pages -- --read a.json b.json …    several machines' files as one report, what's new in the last day first (--day 24: the hours)
//   --known old.json    a cause the old run had too is told last, on a line
//   --device 'semi 17'  that device in every session (a shipped one by its name: --device demos/pn)
//   --tree path         another tree's src and pages (--tree takes a directory)
//   --plant name        a fault put in on purpose (see PLANTS), to see its check find it
//
// A session depends on its number alone: the library's clock is a counter, so a budget stops at the same step on any machine (but a list of devices that
// changes, changes what a number draws). Only the times are the machine's: CPU ms, not wall. A session that hangs or dies is killed, and is a find by its number.
import { spawn } from 'node:child_process';
import { existsSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';
import { draw, idOf, library, play, shrink, sort, tellOf } from './page-session.js';

export const PLANTS = {
  drift: 'back: a terminal 5 mV from where it was', stuck: "refused: the page doesn't come back", slip: 'frames: one in seven at 20 mV more than its slider',
  late: 'picture: an answer not at its slider', stale: "warning: one whose cause is gone", booked: "sums: a run's charge 10% off", coarse: 'number: a current 10% off its grid, solved or in a run', overrun: 'frames: run past the level they were to stop at', quiet: "warning: a run that falls behind and doesn't say so", mute: 'error: a refusal without its code',
  throw: 'error: an unhandled rejection', slow: 'slow: 400 ms more a frame',
};
const argv = process.argv.slice(2), flag = (name, dflt) => { const k = argv.indexOf(`--${name}`); return k >= 0 ? argv[k + 1] : dflt; };
const VALUED = ['n', 'day', 'from', 'jobs', 'hours', 'out', 'read', 'known', 'device', 'tree', 'plant', 'write', 'limit'];
const tree = flag('tree') ? pathToFileURL(`${resolve(flag('tree'))}/`).href : new URL('../', import.meta.url).href;
const options = { plant: flag('plant') ?? null }, only = flag('device');

// --- what a run has found, kept small however long it goes on: by cause, its count, its devices, the first numbers, the worst of it, and the sessions cut down.
// Its file is its JSON, and any two can be joined. A session out of the box (page-session.js boxOf) is counted there alone.
const ORDER = [
  ['A NUMBER OFF by over 2% or 5 mV, and nothing said', (c) => c === 'number' || c === 'frames' || c === 'sums'],
  ['WRONG: what a page shows or says', (c) => ['back', 'picture', 'warning'].includes(c)],
  ['BROKEN: thrown, unhandled, hung or dead', (c) => c === 'error' || c === 'died'],
  ['REFUSED, where a better way answers: a fresh page, one call, frames, the slider back', (c, what) => c === 'refused' && /where |doesn't|on a fresh page/.test(what)],
  ['REFUSED, a fresh page too, and no limit named', (c, what) => c === 'refused' && !/: a limit/.test(what)],
  ['SLOW', (c) => c === 'slow'],
  ['ROUGH: promise: false, off in frames and as far off in one call', (c) => c === 'loose'],
  ['A LIMIT named, a fresh page too: an answer to show (is it true?)', (c) => c === 'refused'],
  ['TWO steady states, and the page ends in either: is the device one that has two?', (c) => c === 'two rests'],
];
const WRONG = ['number', 'sums', 'back', 'frames', 'picture', 'warning', 'error', 'died'];
const size = (v) => (v === undefined || v === null ? '' : v >= 1000 ? v.toExponential(1) : String(Number(v.toPrecision(2))));
const count = (m, x, n = 1) => { m[x] = (m[x] ?? 0) + n; }, most = (m, n = 6) => { const all = Object.entries(m).sort((a, b) => b[1] - a[1]); return `${all.slice(0, n).map(([x, c]) => (c > 1 ? `${x} ×${c}` : x)).join(', ')}${all.length > n ? `, ${all.length - n} more` : ''}`; };
const add2 = (a, b) => { for (const [k, v] of Object.entries(b ?? {})) { if (typeof v === 'object') add2((a[k] ??= {}), v); else a[k] = (a[k] ?? 0) + v; } return a; };
const pairsOf = ({ pairs = [], frames = 0, solves = 0, judged = {}, unjudged = {}, price = {}, ms = 0 }) => ({ frames, solves, judged, unjudged, price: { ...price, 'the page': ms }, steps: pairs.reduce((t, p) => t + p.steps, 0), one: pairs.reduce((t, p) => t + p.one, 0) });
const now = () => Math.round(Date.now() / 60000), KEPT = 5, CAUSES = 400;
export class Tally {
  constructor() { this.sessions = 0; this.bad = 0; this.next = 0; this.minutes = 0; this.out = { sessions: 0, causes: {} }; this.groups = new Map(); this.sum = {}; }
  get json() { return { ...this, groups: [...this.groups.values()] }; }
  add(o, at = o?.at ?? now()) {
    if (o?.id) { const g = this.groups.get(o.id); if (g && (o.after ? g.cuts.filter((c) => c.cause === o.cause).length < 2 && g.cuts.length < 40 : !++g.gone)) g.cuts.push({ k: o.k, kind: o.kind, cause: o.cause, moves: o.moves, after: o.after }); return null; }
    if (!o?.faults) return null;
    this.sessions++; this.next = Math.max(this.next, o.k + 1);
    if (o.stats) add2(this.sum, pairsOf(o.stats));
    // (out of the box: that it was, and what went wrong there, on one line)
    if (o.box) { this.out.sessions++; if (o.faults.some((f) => WRONG.includes(f.check))) count(this.out.causes, idOf(o.faults.find((f) => WRONG.includes(f.check)))); return o; }
    if (o.faults.some((f) => WRONG.includes(f.check))) this.bad++;
    for (const f of o.faults) {
      const id = idOf(f);
      if (!this.groups.has(id) && this.groups.size >= CAUSES) { count(this.out.causes, '(a cause past the four hundredth)'); continue; }
      const g = this.groups.get(id) ?? this.groups.set(id, { id, check: f.check, what: f.what, n: 0, kinds: {}, ks: [], worst: null, cuts: [], gone: 0, first: at }).get(id);
      g.n++; count(g.kinds, o.kind);
      if (g.ks.length < KEPT) g.ks.push(o.k);
      if (!g.worst || (f.size ?? 0) > (g.worst.size ?? 0)) g.worst = { k: o.k, size: f.size, text: f.text?.slice(0, 400) };
    }
    return o;
  }
  // another machine's, or this run's last five minutes
  join(t) {
    this.sessions += t.sessions; this.bad += t.bad; this.next = Math.max(this.next, t.next); this.minutes += t.minutes ?? 0;
    this.out.sessions += t.out.sessions; add2(this.out.causes, t.out.causes); add2(this.sum, t.sum);
    for (const g of t.groups) {
      const h = this.groups.get(g.id);
      if (!h) { this.groups.set(g.id, structuredClone(g)); continue; }
      h.n += g.n; add2(h.kinds, g.kinds); h.first = Math.min(h.first, g.first); h.gone += g.gone;
      h.ks = [...new Set([...h.ks, ...g.ks])].slice(0, KEPT); h.cuts = [...h.cuts, ...g.cuts].slice(0, 40);
      if (!h.worst || (g.worst?.size ?? 0) > (h.worst.size ?? 0)) h.worst = g.worst;
    }
    return null;
  }
  report({ known = new Set(), day = 24 } = {}) {
    const { sum } = this, all = [...this.groups.values()], part = (n) => `${((100 * n) / Math.max(1, this.sessions)).toFixed(n ? 2 : 0)}%`;
    // (the plainest first: what a chart would show, 2% of its range or more; then by how many sorts of device, and how often)
    const plain = (g) => (g.worst?.size ?? 1) >= 0.02, reach = (g) => Object.keys(g.kinds).length * 1e6 + g.n, rank = (gs) => gs.sort((a, b) => plain(b) - plain(a) || reach(b) - reach(a));
    const place = (g) => { const j = ORDER.findIndex(([, mine]) => mine(g.check, g.what)); return j < 0 ? ORDER.length : j; };
    const easiest = (g) => g.cuts.filter((c) => c.after).sort((a, b) => a.moves - b.moves)[0], line = (g) => `${['back', 'frames', 'picture', 'warning', 'error', 'number'].includes(g.check) ? `${g.check}: ` : ''}${g.what}${g.worst?.size !== undefined && g.worst?.size !== null ? `, up to ${size(g.worst.size)}` : ''}`;
    const out = [`${this.sessions} sessions (to number ${this.next - 1})${this.minutes ? `, ${(this.minutes / 60).toFixed(1)} hours` : ''}: ${this.bad} showed something wrong (${part(this.bad)}); ${all.length} causes`];
    // two minutes' reading: what the last day brought that no day before did
    const last = Math.max(0, ...all.map((g) => g.first)), since = now() - day * 60, young = rank(all.filter((g) => g.first >= since && !known.has(g.id))).sort((a, b) => place(a) - place(b)), old = all.length - young.length;
    if (old) {
      out.push('', `NEW in the last ${day} hours: ${young.length || 'nothing'}`);
      for (const g of young.slice(0, 12)) out.push(`  ${String(g.n).padStart(5)} × ${line(g).slice(0, 170)} [${(easiest(g) ?? g.worst).k}]`);
      if (young.length > 12) out.push(`        and ${young.length - 12} more below`);
    } else if (last) out.push('(the first day: everything below is new)');
    for (const [j, [title]] of ORDER.entries()) {
      const here = all.filter((g) => place(g) === j), fresh = rank(here.filter((g) => !known.has(g.id)));
      if (!here.length) continue;
      out.push('', `== ${title}`);
      for (const g of fresh.slice(0, 25)) {
        // (one way to it each: the moves left when a session was cut down, the shortest of each kept)
        const ways = new Map();
        for (const c of g.cuts.filter((q) => q.after).sort((a, b) => a.moves - b.moves)) { const w = ways.get(c.cause) ?? ways.set(c.cause, { n: 0, kinds: {}, c }).get(c.cause); w.n++; count(w.kinds, c.kind); }
        const easy = easiest(g);
        if (title === 'SLOW') { out.push(`${String(g.n).padStart(5)} × ${line(g)}: ${most(g.kinds, 3)} [${g.worst.k}]`); continue; }
        out.push(`${String(g.n).padStart(5)} × ${line(g)}`, `          on ${most(g.kinds)}; replay ${[...new Set([...(easy ? [easy.k] : []), g.worst.k, ...g.ks])].slice(0, 5).join(', ')}`);
        if (g.worst.text) out.push(`          ${g.worst.k}: ${g.worst.text.replace(/\s+/g, ' ').slice(0, 280)}`);
        if (title.startsWith('A LIMIT')) continue;
        for (const w of [...ways.values()].sort((a, b) => b.n - a.n).slice(0, 4)) out.push(`          - ${w.c.cause} (${w.c.k}: ${w.c.after.slice(0, 240)})`);
        if (ways.size > 4) out.push(`          - and ${ways.size - 4} other ways`);
        if (g.gone) out.push(`          - ${g.gone} didn't come twice, or took too long to cut down`);
      }
      if (fresh.length > 25) out.push(`      and ${fresh.length - 25} rarer: ${fresh.slice(25).reduce((t, g) => t + g.n, 0)} sessions`);
      const told = here.filter((g) => known.has(g.id));
      if (told.length) out.push(`      known already: ${told.map((g) => `${g.n} × ${g.what.slice(0, 60)} [${g.ks[0]}]`).join('; ')}`);
    }
    if (this.out.sessions) out.push('', `Outside the box of pages an author would write: ${this.out.sessions} sessions, ${Object.values(this.out.causes).reduce((a, b) => a + b, 0)} with something wrong (${most(this.out.causes, 3)})`);
    out.push('', '== Judged', `${sum.frames ?? 0} frames, ${sum.solves ?? 0} solves and edits; ${Object.entries(sum.judged ?? {}).map(([c, n]) => `${c} ${n}`).join(', ')}`, `steps: ${sum.steps ?? 0} in frames, ${sum.one ?? 0} in one call of the same drive, promised or not as they were`);
    const spent = Object.values(sum.price ?? {}).reduce((a, b) => a + b, 0);
    if (spent) out.push(`CPU time: ${Object.entries(sum.price).sort((a, b) => b[1] - a[1]).map(([c, ms]) => `${c} ${((100 * ms) / spent).toFixed(0)}%`).join(', ')}`);
    for (const [c, why] of Object.entries(sum.unjudged ?? {})) out.push(`not judged, ${c}: ${Object.entries(why).sort((a, b) => b[1] - a[1]).slice(0, 6).map(([w, n]) => `${w} ${n}`).join('; ')}`);
    return out.join('\n');
  }
}
const readRuns = (paths) => paths.reduce((t, path) => { t.join(JSON.parse(readFileSync(path, 'utf8'))); return t; }, new Tally());

// --- one session, in this process
async function session(k, lib, tell) {
  const s = await draw(k, lib, only);
  tell('loading', { device: s.device, kind: s.kind, box: s.box });
  const { faults, stats } = await play(s, lib, { ...options, tell });
  return { k, device: s.device, kind: s.kind, box: s.box, faults, stats };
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
  const t0 = Date.now(), until = hours ? t0 + hours * 3.6e6 : Infinity, again = [];
  let next = from, wrote = t0;
  const limit = +flag('limit', 300) * 1000, left = () => (hours ? Date.now() < until : next < from + n);
  // (whole, and under its name only once it is: a copy taken at any moment is one that reads)
  const save = () => { tally.minutes += (Date.now() - wrote) / 6e4; wrote = Date.now(); if (!out) return; writeFileSync(`${out}.part`, JSON.stringify(tally.json)); renameSync(`${out}.part`, out); writeFileSync(`${out}.txt`, `${tally.report({ known })}\n`); };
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
      // (cut down to the moves that make it: the first two of a cause, then one from each other sort of device; not outside the box)
      if (!o.box) for (const f of o.faults ?? []) {
        const g = tally.groups.get(idOf(f));
        if (g && !['died', 'slow'].includes(f.check) && g.cuts.length < 40 && (g.n <= 2 || !(g.cuts.some((c) => c.kind === o.kind) || again.some((q) => q.id === g.id && q.kind === o.kind)))) again.push({ k: o.k, id: g.id, kind: o.kind });
      }
      if (Date.now() - wrote > 3e5) save();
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
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  for (const a of argv) if (a.startsWith('--') && a !== '--child' && !VALUED.includes(a.slice(2))) throw new Error(`no option ${a} (${VALUED.map((v) => `--${v}`).join(', ')})`);
  if (options.plant && !PLANTS[options.plant]) throw new Error(`no plant ${options.plant} (${Object.keys(PLANTS).join(', ')})`);
  const one = argv.find((a, j) => /^\d+$/.test(a) && !VALUED.includes((argv[j - 1] ?? '').slice(2))), many1 = (name) => { const j = argv.indexOf(`--${name}`), end = argv.findIndex((a, q) => q > j && a.startsWith('--')); return j < 0 ? [] : argv.slice(j + 1, end < 0 ? undefined : end); }, known = new Set(readRuns(many1('known')).groups.keys());
  if (argv.includes('--child')) await child();
  else if (flag('read')) console.log(readRuns(many1('read')).report({ known, day: +flag('day', 24) }));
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
    const out = flag('out'), had = !!out && existsSync(out), tally = readRuns(had ? [out] : []);
    await many({ from: had ? tally.next : +flag('from', 0), n: +flag('n', 100), jobs: Math.max(1, +flag('jobs', 1)), hours: +flag('hours', 0), out, known, tally });
    console.log(tally.report({ known }));
  }
}
