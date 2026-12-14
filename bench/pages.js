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

// --- the report. A find: { k, device, kind, page, engine, faults, stats }; a cut: { k, id, after } (the moves one was cut down to)
const ORDER = [
  ['WRONG: what a page shows, with nothing said', (f) => ['back', 'frames', 'picture', 'warning'].includes(f.check)],
  ['BROKEN: thrown, unhandled, hung or dead', (f) => f.check === 'error' || f.check === 'died'],
  ['REFUSED, and a better way answers: a fresh page, one call, the slider back', (f) => f.check === 'refused' && /where |doesn't|on a fresh page/.test(f.what)],
  ['REFUSED, a fresh page too, and no limit named', (f) => f.check === 'refused' && !/: a limit/.test(f.what)],
  ['SLOW', (f) => f.check === 'slow'],
  ['promise: false by itself: frames are as far off as one call is', (f) => f.check === 'loose'],
  ['A limit named, a fresh page too (an answer to show: is it true?)', (f) => f.check === 'refused'],
  ['Two steady states (the page ends in either: is the device one that has two?)', (f) => f.check === 'two rests'],
];
const size = (v) => (v === undefined ? '' : v >= 1000 ? v.toExponential(1) : String(Number(v.toPrecision(2))));
export function report({ finds, cuts, known = new Set(), took = 0 }) {
  const groups = new Map(), out = [];
  for (const q of finds) for (const f of q.faults) { const id = idOf(f); (groups.get(id) ?? groups.set(id, { id, f, all: [] }).get(id)).all.push({ ...q, f }); }
  const told = new Set(), many = (xs) => [...xs.reduce((m, x) => m.set(x, (m.get(x) ?? 0) + 1), new Map())].sort((a, b) => b[1] - a[1]), list = (xs, n = 6) => `${many(xs).slice(0, n).map(([x, c]) => (c > 1 ? `${x} ×${c}` : x)).join(', ')}${many(xs).length > n ? `, ${many(xs).length - n} more` : ''}`;
  const bad = finds.filter((q) => q.faults.some((f) => ['back', 'frames', 'picture', 'warning', 'error', 'died'].includes(f.check))).length;
  out.push(`${finds.length} sessions, ${bad} with a wrong picture or an error${took ? `, ${(took / 60000).toFixed(0)} min` : ''}`);
  for (const [title, mine] of ORDER) {
    const here = [...groups.values()].filter((g) => !told.has(g.id) && mine(g.f));
    for (const g of here) told.add(g.id);
    const fresh = here.filter((g) => !known.has(g.id)), old = here.filter((g) => known.has(g.id));
    if (!here.length) continue;
    out.push('', `== ${title}`);
    // (the plainest first: those a chart would show, 1% of its range and more, by how many pages they reach)
    const plainest = (g) => Math.max(...g.all.map((q) => q.f.size ?? 1)) >= 0.01, reach = (g) => new Set(g.all.map((q) => q.kind)).size * 1000 + g.all.length;
    for (const g of fresh.sort((a, b) => plainest(b) - plainest(a) || reach(b) - reach(a))) {
      const worst = g.all.reduce((a, b) => ((b.f.size ?? 0) > (a.f.size ?? 0) ? b : a)), after = cuts.filter((c) => c.id === g.id), easy = after.filter((c) => c.after).sort((a, b) => a.moves - b.moves)[0];
      out.push(`${String(g.all.length).padStart(4)} × ${g.id.replace(/^(slow|loose|two rests|refused): /, '')}${worst.f.size !== undefined ? `, up to ${size(worst.f.size)}` : ''}`);
      out.push(`         on ${list(g.all.map((q) => q.kind))}`);
      out.push(`         replay ${(easy ? [easy.k, ...g.all.map((q) => q.k).filter((k) => k !== easy.k)] : [worst.k, ...g.all.map((q) => q.k).filter((k) => k !== worst.k)]).slice(0, 5).join(', ')}${easy ? ` (${easy.k} in ${easy.moves || 'no'} move${easy.moves === 1 ? '' : 's'}: ${easy.after})` : ''}`);
      if (after.length > 1) out.push(`         cut down: ${list(after.map((c) => c.cause ?? 'it no longer comes'), 4)}`);
      if (worst.f.text) out.push(`         ${worst.k}: ${worst.f.text.slice(0, 330)}`);
    }
    for (const g of old) out.push(`${String(g.all.length).padStart(4)} × (known) ${g.id.slice(0, 140)}: ${g.all.slice(0, 3).map((q) => q.k).join(', ')}`);
  }
  // what was judged, and what couldn't be
  const judged = {}, un = {};
  let frames = 0, solves = 0, steps = 0, one = 0;
  for (const q of finds) {
    frames += q.stats?.frames ?? 0; solves += q.stats?.solves ?? 0;
    for (const p of q.stats?.pairs ?? []) { steps += p.steps; one += p.one; }
    for (const [c, n] of Object.entries(q.stats?.judged ?? {})) judged[c] = (judged[c] ?? 0) + n;
    for (const [c, why] of Object.entries(q.stats?.unjudged ?? {})) for (const [w, n] of Object.entries(why)) (un[c] ??= {})[w] = (un[c]?.[w] ?? 0) + n;
  }
  out.push('', '== Judged', `${frames} frames, ${solves} solves and edits; ${Object.entries(judged).map(([c, n]) => `${c} ${n}`).join(', ')}`, `steps in frames against one call of the same drive, under the promise: ${steps} to ${one}`);
  for (const [c, why] of Object.entries(un)) out.push(`not judged, ${c}: ${Object.entries(why).sort((a, b) => b[1] - a[1]).map(([w, n]) => `${w} ${n}`).join('; ')}`);
  return out.join('\n');
}
const lines = (path) => readFileSync(path, 'utf8').split('\n').filter(Boolean).flatMap((l) => { try { return [JSON.parse(l)]; } catch { return []; } }); // (a run killed at its last line)
const split = (rows) => ({ finds: rows.filter((q) => q.faults), cuts: rows.filter((q) => q.id) });

// --- one session, in this process
async function session(k, lib, tell) {
  const s = await draw(k, lib, only), { faults, stats } = await play(s, lib, { ...options, tell });
  return { k, device: s.device, kind: s.kind, page: s.page, engine: s.engine, faults, stats };
}
async function cutDown(k, id, lib) {
  const s = await draw(k, lib, only), { s: t, again } = await shrink(s, id, lib, options);
  if (!again) return { k, id, after: null };
  const did = t.script.map((g) => sort(t, g));
  return { k, id, moves: t.script.length, cause: did.length ? [...new Set(did)].join(', then ') : 'as it opens', after: `${t.device}, ${t.page}, ${t.engine}${t.page === 'play' ? ` (${t.feed}${t.promise ? ', promised' : ''}, ${t.by.toPrecision(3)} s a frame${t.budgetMs === null ? '' : `, budget ${t.budgetMs}`})` : ''}: ${t.script.map((g) => tellOf(t, g)).join('; ') || 'nothing'}` };
}

async function child() {
  const { createInterface } = await import('node:readline'), lib = await library(tree), say = (o) => process.stdout.write(`${JSON.stringify(o)}\n`);
  for await (const line of createInterface({ input: process.stdin, crlfDelay: Infinity })) {
    const { k, id } = JSON.parse(line);
    try { say({ done: id ? await cutDown(k, id, lib) : await session(k, lib, (at) => say({ at })) }); } catch (e) { say({ done: id ? { k, id, after: null } : { k, device: only ?? '?', kind: 'the fuzzer', faults: [{ check: 'error', what: `the fuzzer threw: ${String(e?.message ?? e).slice(0, 120)}`, text: String(e?.stack).slice(0, 600) }], stats: {} } }); }
  }
  process.exit(0);
}

// --- many, a child process each job: one that hangs is killed, one that dies is a find, and both are replaced
async function many({ from, n, jobs, hours, out, finds, cuts, known }) {
  const t0 = Date.now(), until = hours ? t0 + hours * 3.6e6 : Infinity, again = [], seen = new Map();
  for (const c of cuts) seen.set(c.id, (seen.get(c.id) ?? 0) + 1);
  let next = from, wrote = Date.now();
  const limit = +flag('limit', 300) * 1000, left = () => (hours ? Date.now() < until : next < from + n);
  const took = () => Date.now() - t0, put = (o) => { if (out) appendFileSync(out, `${JSON.stringify(o)}\n`); };
  const save = () => { if (out) writeFileSync(`${out}.txt`, `${report({ finds, cuts, known, took: took() })}\n`); };
  // (a child's CPU time where /proc has it, so that a busy machine kills nothing that's only waiting; wall time elsewhere)
  const spent = (pid) => { try { const f = readFileSync(`/proc/${pid}/stat`, 'utf8').split(') ')[1].split(' '); return (+f[11] + +f[12]) * 10; } catch { return null; } };
  const job = () => new Promise((resolved) => {
    let p = null, task = null, at = '', ran = 0, timer = null, base = 0, since = 0;
    const start = () => {
      p = spawn(process.execPath, ['--max-old-space-size=1500', new URL(import.meta.url).pathname, '--child', ...argv.filter((a, j) => ['--tree', '--plant', '--device'].includes(a) || ['--tree', '--plant', '--device'].includes(argv[j - 1]))], { stdio: ['pipe', 'pipe', 'ignore'] });
      let part = '';
      const mine = p;
      p.stdout.on('data', (d) => { part += d; for (let j; (j = part.indexOf('\n')) >= 0; part = part.slice(j + 1)) { const m = JSON.parse(part.slice(0, j)); if (m.at) at = m.at; else if (m.done) done(m.done); } });
      p.on('close', (code, signal) => { if (mine !== p) return; p = null; if (task) done(dead(`its process ended (${signal ?? code})`)); else dispatch(); });
      p.stdin.on('error', () => {});
      ran = 0;
    };
    const dead = (why) => (task.id ? { ...task, after: null } : { k: task.k, device: '?', kind: '?', faults: [{ check: 'died', what: why, text: `at ${at || 'loading'}` }], stats: {} });
    const done = (o) => {
      clearInterval(timer);
      task = null;
      put(o);
      if (o.faults) {
        finds.push(o);
        // (the first two of a cause, and one more at its tenth, are cut down to the moves that make it)
        for (const f of o.faults) { const id = idOf(f), c = (seen.get(id) ?? 0) + 1; seen.set(id, c); if (f.check !== 'died' && f.check !== 'slow' && (c <= 2 || c === 10)) again.push({ k: o.k, id }); }
      } else cuts.push(o);
      if (Date.now() - wrote > 3e5) { wrote = Date.now(); save(); }
      if (process.stderr.isTTY) process.stderr.write(`\r${finds.length} sessions, ${cuts.length} cut down `);
      if (p && ++ran >= 200) { const old = p; p = null; old.stdin.end(); }
      dispatch();
    };
    const dispatch = () => {
      if (task) return;
      if (!again.length && !left()) { const old = p; p = null; old?.stdin.end(); resolved(); return; }
      if (!p) start();
      task = again.length ? again.shift() : { k: next++ };
      at = '';
      const mine = task;
      base = spent(p.pid) ?? 0; since = Date.now();
      let busy = base, idle = since;
      timer = setInterval(() => {
        const s = spent(p?.pid), t = s === null ? Date.now() - since : s - base;
        // (waiting on an answer that never comes takes no CPU: a minute of that is its own find)
        if (s === null || s > busy + 100) { busy = s; idle = Date.now(); }
        const still = Date.now() - idle > 60000;
        if (task !== mine || (t < limit && !still)) return;
        const old = p, o = dead(still ? 'an answer that never came (a minute without work)' : `over ${limit / 1000} s in one session`); p = null; old.kill('SIGKILL'); done(o);
      }, 2000);
      p.stdin.write(`${JSON.stringify(task)}\n`);
    };
    dispatch();
  });
  await Promise.all(Array.from({ length: jobs }, job));
  finds.sort((a, b) => a.k - b.k);
  save();
  return took();
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  for (const a of argv) if (a.startsWith('--') && a !== '--child' && !VALUED.includes(a.slice(2))) throw new Error(`no option ${a} (${VALUED.map((v) => `--${v}`).join(', ')})`);
  if (options.plant && !PLANTS[options.plant]) throw new Error(`no plant ${options.plant} (${Object.keys(PLANTS).join(', ')})`);
  const one = argv.find((a, j) => /^\d+$/.test(a) && !VALUED.includes((argv[j - 1] ?? '').slice(2))), known = new Set(flag('known') ? split(lines(flag('known'))).finds.flatMap((q) => q.faults.map(idOf)) : []);
  if (argv.includes('--child')) await child();
  else if (flag('read')) console.log(report({ ...split(lines(flag('read'))), known }));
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
      writeFileSync(path, `// pages ${one}, cut down: ${idOf(f)}\n// ${(f.text ?? '').replace(/\n/g, ' ')}\nimport { compile } from '${new URL('src/index.js', tree).href}';\nimport { live, statusLine } from '${new URL('src/kit.js', tree).href}';\nlet dev, next, s;\nconst read = (r) => r && Object.entries(r.terminals).map(([n, t]) => \`\${n} \${t.V.toPrecision(6)} V \${t.current.toPrecision(6)}\`).join(', ');\nconst ok = (r) => (console.log(r.kind, r.ok ? \`t \${r.time}: \${read(r)}\` : \`REFUSED \${r.reason} | \${r.detail}\`, r.warnings.map((w) => w.code).join(', ')), r.ok ? r : null);\nconst show = ({ result, info }) => console.log(info.failed ? \`REFUSED \${info.reason} | \${info.detail}\` : \`\${info.start} t \${result.time}: \${read(result)}\`, (info.warnings ?? []).map((w) => w.code).join(', '));\n${calls.join('\n')}\n${t.engine === 'loop' ? '' : 'dev.close();\n'}`);
      console.log(`  written to ${path}`);
    }
    process.exit(0);
  } else {
    const out = flag('out'), had = out && existsSync(out) ? split(lines(out)) : { finds: [], cuts: [] }, from = +flag('from', had.finds.reduce((m, q) => Math.max(m, q.k + 1), 0));
    const took = await many({ from, n: +flag('n', 100), jobs: Math.max(1, +flag('jobs', 1)), hours: +flag('hours', 0), out, known, ...had });
    console.log(report({ ...had, known, took }));
  }
}
