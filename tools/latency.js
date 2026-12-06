// A demo page's latency in headless Chrome, two versions side by side (the page on a base tree and
// here, with --base; else its 1.x and 2.0 versions): the cold load
// (cache off, a fresh tab: fetching its modules, running its script and its first solve, to the
// load event), a slider drag on each control (a few 'input' events on the way, then 'change' at
// the end, as a hand on a slider makes them, each handler timed, and the time to the next frame),
// and the animation frames after (intervals between requestAnimationFrame callbacks, which a
// frame loop's work stretches past the display's 16.7 ms). Rounds alternate the two versions, so
// a busy machine slows both alike; the load average is printed with the numbers.
//
//   node tools/latency.js <page> [--base dir|ref] [--old rev|file] [--new file] [--runs 3] [--frames 3000] [--json file] [--md file]
//
// The versions are tools/states.js's (tools/demo-page.js versionsOf): --base <dir | ref> is the page
// on another tree, served from that tree (its src2/ and helpers), beside the page here, in columns
// 'base' and 'work': a speed change's before and after. The work a page hands to a Worker after a
// move shows in its frames, not in its handlers.

import { writeFileSync } from 'node:fs';
import { mkdtemp, rm } from 'node:fs/promises';
import { loadavg, tmpdir } from 'node:os';
import { join } from 'node:path';
import { serve, launch, connect } from './serve.js';
import { controls, versionsOf } from './demo-page.js';

const args = process.argv.slice(2);
const opt = (name, fallback) => {
  const k = args.indexOf(`--${name}`);
  return k >= 0 ? args[k + 1] : fallback;
};
const page = args.find((a, k) => !a.startsWith('--') && !args[k - 1]?.startsWith('--'));
if (!page) {
  console.error('usage: node tools/latency.js <page> [--base dir|ref] [--old rev|file] [--new file] [--runs 3] [--frames 3000] [--json file] [--md file]');
  process.exit(2);
}
const runs = +opt('runs', 3), frameMs = +opt('frames', 3000);
const { name, versions } = versionsOf(page, { old: opt('old'), new: opt('new'), base: opt('base') });
const pathOf = (v) => `/demos/${name}@${v.tree}.html`;
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// A drag on each control, from its value to an end and back: [id, [values on the way…], end].
function drags(html) {
  const out = [];
  for (const c of controls(html)) {
    if (c.type === 'range' || c.type === 'number') {
      const lo = +c.min, hi = +c.max, v0 = +c.value;
      const path = (a, b) => Array.from({ length: 4 }, (_, k) => +(a + ((k + 1) / 5) * (b - a)).toPrecision(6));
      for (const [a, b] of [[v0, lo], [lo, hi], [hi, v0]]) if (a !== b) out.push({ id: c.id, way: path(a, b), to: b });
    } else if (c.type === 'checkbox') out.push({ id: c.id, way: [], to: !c.value }, { id: c.id, way: [], to: c.value });
    else if (c.type === 'select') for (const o of [...c.options.filter((o) => o !== c.value), c.value]) out.push({ id: c.id, way: [], to: o });
  }
  return out;
}

// In the page: one drag, timed (each 'input' handler, the 'change' handler, then to the next frame).
const dragScript = ({ id, way, to }) => `(async () => {
  const el = document.getElementById(${JSON.stringify(id)});
  const set = (v) => (typeof v === 'boolean' ? (el.checked = v) : (el.value = String(v)));
  const inputs = [];
  for (const v of ${JSON.stringify(way)}) {
    set(v);
    const t = performance.now();
    el.dispatchEvent(new Event('input', { bubbles: true }));
    inputs.push(performance.now() - t);
    await new Promise((r) => requestAnimationFrame(() => setTimeout(r, 0)));
  }
  set(${JSON.stringify(to)});
  const t0 = performance.now();
  el.dispatchEvent(new Event('input', { bubbles: true }));
  el.dispatchEvent(new Event('change', { bubbles: true }));
  const t1 = performance.now();
  await new Promise((r) => requestAnimationFrame(() => setTimeout(r, 0)));
  return { inputs, change: t1 - t0, frame: performance.now() - t0 };
})()`;

// In the page: requestAnimationFrame's intervals over ms, and the long tasks meanwhile.
const framesScript = (ms) => `(async () => {
  const times = [], t0 = performance.now(), long0 = window.__long.length;
  await new Promise((done) => { const f = (t) => { times.push(t); if (t - t0 < ${ms}) requestAnimationFrame(f); else done(); }; requestAnimationFrame(f); });
  return { intervals: times.slice(1).map((t, k) => t - times[k]), long: window.__long.slice(long0).map((e) => e.d) };
})()`;

// Before any of the page's scripts: collect long tasks (the main thread busy 50 ms or more).
const observe = `window.__long = []; try { new PerformanceObserver((l) => window.__long.push(...l.getEntries().map((e) => ({ t: e.startTime, d: e.duration })))).observe({ type: 'longtask', buffered: true }); } catch {}`;

async function measure(cdp, v) {
  const base = origins.get(v.root);
  const problems = [];
  const { targetId } = await cdp.send('Target.createTarget', { url: 'about:blank' });
  const { sessionId } = await cdp.send('Target.attachToTarget', { targetId, flatten: true });
  const listen = (msg) => {
    if (msg.sessionId !== sessionId) return;
    const p = msg.params;
    if (msg.method === 'Runtime.exceptionThrown') problems.push(`exception: ${p.exceptionDetails.exception?.description ?? p.exceptionDetails.text}`);
    else if (msg.method === 'Runtime.consoleAPICalled' && p.type === 'error') problems.push(`console.error: ${p.args.map((a) => a.value ?? a.description).join(' ')}`);
  };
  cdp.on(listen);
  const run = (expression) => cdp.send('Runtime.evaluate', { expression, returnByValue: true, awaitPromise: true }, sessionId).then((r) => r.result.value);
  try {
    for (const d of ['Runtime', 'Page', 'Network']) await cdp.send(`${d}.enable`, {}, sessionId);
    await cdp.send('Network.setCacheDisabled', { cacheDisabled: true }, sessionId);
    await cdp.send('Emulation.setDeviceMetricsOverride', { width: 1100, height: 900, deviceScaleFactor: 1, mobile: false }, sessionId);
    await cdp.send('Page.addScriptToEvaluateOnNewDocument', { source: observe }, sessionId);
    const loaded = new Promise((ok) => {
      const f = (msg) => msg.sessionId === sessionId && msg.method === 'Page.loadEventFired' && (cdp.off(f), ok());
      cdp.on(f);
    });
    await cdp.send('Page.navigate', { url: `${base}${pathOf(v)}` }, sessionId);
    await loaded;
    await sleep(300);
    const load = await run(`(() => { const n = performance.getEntriesByType('navigation')[0]; const long = window.__long.filter((e) => e.t < n.loadEventEnd).map((e) => e.d);
      return { load: n.loadEventEnd, dcl: n.domContentLoadedEventEnd, files: performance.getEntriesByType('resource').length, longSum: long.reduce((a, b) => a + b, 0), longMax: Math.max(0, ...long) }; })()`);
    const moves = [];
    for (const d of drags(v.html)) moves.push({ ...d, ...(await run(dragScript(d))) });
    const frames = await run(framesScript(frameMs));
    return { load, moves, frames, problems };
  } finally {
    cdp.off(listen);
    await cdp.send('Target.closeTarget', { targetId });
  }
}

const quantile = (xs, q) => {
  const s = [...xs].sort((a, b) => a - b);
  return s.length ? s[Math.min(s.length - 1, Math.floor(q * s.length))] : NaN;
};
const med = (xs) => quantile(xs, 0.5);
const ms = (x) => (Number.isFinite(x) ? `${x < 10 ? x.toFixed(1) : x.toFixed(0)}` : '—');

// (one server per tree, each serving its page beside its own src2/ and helpers)
const servers = [], origins = new Map();
for (const dir of new Set(versions.map((v) => v.root))) {
  const server = await serve(dir, { pages: Object.fromEntries(versions.filter((v) => v.root === dir).map((v) => [pathOf(v), v.html])) });
  servers.push(server);
  origins.set(dir, `http://127.0.0.1:${server.address().port}`);
}
const profile = await mkdtemp(join(tmpdir(), 'driftlet-latency-'));
const { chrome, url } = await launch(profile);
const results = Object.fromEntries(versions.map((v) => [v.tree, []]));
const load0 = loadavg()[0];
try {
  const cdp = await connect(url);
  for (let k = 0; k < runs; k++) for (const v of versions) results[v.tree].push(await measure(cdp, v));
  cdp.close();
} finally {
  chrome.kill();
  for (const server of servers) server.close();
  await sleep(200);
  await rm(profile, { recursive: true, force: true });
}
const load1 = loadavg()[0];

const lines = [`# ${name}: latency in headless Chrome, ${versions.map((v) => v.tree).join(' against ')}`, ''];
lines.push(versions.map((v) => `- ${v.tree}: ${v.from}`).join('\n'));
lines.push('', `${runs} rounds, the versions alternating; load average ${load0.toFixed(1)} before, ${load1.toFixed(1)} after (on ${(await import('node:os')).cpus().length} CPUs). Times in ms: the median over rounds (and moves), [min–max].`, '');
const span = (xs) => `${ms(med(xs))} [${ms(Math.min(...xs))}–${ms(Math.max(...xs))}]`;
lines.push(`| | ${versions.map((v) => v.tree).join(' | ')} |`, `|---|${versions.map(() => '---|').join('')}`);
const row = (label, f) => lines.push(`| ${label} | ${versions.map((v) => f(results[v.tree])).join(' | ')} |`);
row('cold load, to the load event', (rs) => span(rs.map((r) => r.load.load)));
row('… its main thread busy (long tasks)', (rs) => span(rs.map((r) => r.load.longSum)));
row('… files fetched', (rs) => `${rs[0].load.files}`);
row("a drag's 'input' handlers, each", (rs) => span(rs.flatMap((r) => r.moves.flatMap((m) => m.inputs))));
row("a drag's end: the 'change' handler", (rs) => span(rs.flatMap((r) => r.moves.map((m) => m.change))));
row('… to the next frame', (rs) => span(rs.flatMap((r) => r.moves.map((m) => m.frame))));
row(`frames after, for ${frameMs / 1000} s: interval median, p95, max`, (rs) => {
  const iv = rs.flatMap((r) => r.frames.intervals);
  return `${ms(med(iv))}, ${ms(quantile(iv, 0.95))}, ${ms(Math.max(...iv))}`;
});
row('… long tasks in them', (rs) => `${rs.reduce((n, r) => n + r.frames.long.length, 0)}`);
lines.push('', 'Each drag\'s end, the \'change\' handler (ms), median over rounds:', '');
const ids = results[versions[0].tree][0].moves.map((m) => `${m.id} → ${m.to}`);
lines.push(`| drag | ${versions.map((v) => v.tree).join(' | ')} |`, `|---|${versions.map(() => '---|').join('')}`);
ids.forEach((id, j) => lines.push(`| ${id} | ${versions.map((v) => ms(med(results[v.tree].map((r) => r.moves[j]?.change)))).join(' | ')} |`));
const problems = versions.flatMap((v) => [...new Set(results[v.tree].flatMap((r) => r.problems))].map((p) => `${v.tree}: ${p}`));
if (problems.length) lines.push('', '**Problems on the page:**', '', ...problems.map((p) => `- ${p}`));
const md = lines.join('\n');
console.log(md);
if (opt('md')) writeFileSync(opt('md'), `${md}\n`);
if (opt('json')) writeFileSync(opt('json'), JSON.stringify({ page: name, versions: versions.map(({ tree, from }) => ({ tree, from })), loadavg: [load0, load1], results }, null, 1));
process.exitCode = problems.length ? 1 : 0;
