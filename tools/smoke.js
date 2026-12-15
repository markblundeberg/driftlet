// A real-browser smoke test of the demos: headless Chrome, driven over the DevTools protocol
// with Node's own WebSocket (no dependencies). Each page loads from a local static server, runs
// for a while, then has every control moved to its extremes (sliders to min and max, every
// option of every select, checkboxes toggled, buttons pressed). It fails on any uncaught
// exception, console error or failed request, on a page without plots, or on NaN in a plot.
// Then driftlet in a real module Web Worker (test/fixtures/web-worker.html): loaded over HTTP, a
// definition posted to it, and the whole result posted back the same to the last bit.
//
//   npm run smoke [-- pages…]       (CHROME=/path/to/chrome to choose the browser; the page
//                                    name `worker` runs the Worker check alone; --jobs N pages at a
//                                    time, each in its own window of the one Chrome, default 4:
//                                    most of the time is settle sleeps, so windows overlap well.
//                                    With N > 1 the slowest pages start first and Chrome is
//                                    told not to throttle background tabs, and each page
//                                    gets a window of its own so that it stays visible;
//                                    --jobs 1 is the pages one by one, in alphabetical order,
//                                    in plain Chrome)

import { readdir, mkdtemp, rm, readFile } from 'node:fs/promises';
import { createServer } from 'node:http';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { root, serve, launch, connect } from './serve.js';

const settle = 2500; // ms a page runs after loading, and after each control is moved

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// In the page: every control's extremes, as a list of moves to make one at a time.
const controlsScript = `(() => {
  const moves = [];
  document.querySelectorAll('input[type=range]').forEach((el) => moves.push([el.id, 'value', el.min], [el.id, 'value', el.max], [el.id, 'value', el.defaultValue]));
  document.querySelectorAll('select').forEach((el) => {
    for (const o of el.options) moves.push([el.id, 'value', o.value]);
    moves.push([el.id, 'value', el.value]);
  });
  document.querySelectorAll('input[type=checkbox]').forEach((el) => moves.push([el.id, 'checked', !el.checked], [el.id, 'checked', el.checked]));
  document.querySelectorAll('button').forEach((el) => moves.push([el.id, 'click']));
  return moves;
})()`;

const moveScript = ([id, prop, value]) => `(() => {
  const el = document.getElementById(${JSON.stringify(id)});
  if (${JSON.stringify(prop)} === 'click') return el.click();
  el[${JSON.stringify(prop)}] = ${JSON.stringify(value)};
  el.dispatchEvent(new Event('input', { bubbles: true }));
  el.dispatchEvent(new Event('change', { bubbles: true }));
})()`;

// In the page: its plots, and any NaN or Infinity drawn into them.
const plotsScript = `(() => {
  const svgs = [...document.querySelectorAll('svg')].filter((s) => !s.closest('a, nav'));
  const bad = svgs.filter((s) => /NaN|Infinity/.test(s.outerHTML)).map((s) => (s.querySelector('title')?.textContent ?? s.outerHTML.slice(0, 80)));
  return { plots: svgs.length, bad };
})()`;

async function check(cdp, base, page) {
  const problems = [];
  const { targetId } = await cdp.send('Target.createTarget', { url: 'about:blank' });
  const { sessionId } = await cdp.send('Target.attachToTarget', { targetId, flatten: true });
  const listen = (msg) => {
    if (msg.sessionId !== sessionId) return;
    const p = msg.params;
    if (msg.method === 'Runtime.exceptionThrown') {
      const d = p.exceptionDetails;
      problems.push(`exception: ${d.exception?.description ?? d.text}`);
    } else if (msg.method === 'Runtime.consoleAPICalled' && (p.type === 'error' || p.type === 'assert')) {
      problems.push(`console.${p.type}: ${p.args.map((a) => a.value ?? a.description).join(' ')}`);
    } else if (msg.method === 'Log.entryAdded' && p.entry.level === 'error') {
      problems.push(`${p.entry.source}: ${p.entry.text}${p.entry.url ? ` (${p.entry.url})` : ''}`);
    }
  };
  cdp.on(listen);
  const run = (expression) => cdp.send('Runtime.evaluate', { expression, returnByValue: true }, sessionId).then((r) => r.result.value);
  try {
    await cdp.send('Runtime.enable', {}, sessionId);
    await cdp.send('Log.enable', {}, sessionId);
    await cdp.send('Page.enable', {}, sessionId);
    await cdp.send('Emulation.setDeviceMetricsOverride', { width: 1100, height: 900, deviceScaleFactor: 1, mobile: false }, sessionId);
    const loaded = new Promise((ok) => {
      const f = (msg) => msg.sessionId === sessionId && msg.method === 'Page.loadEventFired' && (cdp.off(f), ok());
      cdp.on(f);
    });
    await cdp.send('Page.navigate', { url: `${base}/demos/${page}` }, sessionId);
    await loaded;
    await sleep(settle);
    const moves = await run(controlsScript);
    for (const move of moves) {
      await run(moveScript(move));
      await sleep(move[1] === 'click' ? settle : settle / 2);
    }
    let { plots, bad } = await run(plotsScript);
    // (a sweep in a Worker can take a slow machine past the settling)
    for (let k = 0; page !== 'index.html' && plots === 0 && k < 10; k++) { await sleep(settle); ({ plots, bad } = await run(plotsScript)); }
    if (page !== 'index.html' && plots === 0) problems.push('no plots on the page');
    for (const t of bad) problems.push(`NaN or Infinity drawn in: ${t}`);
    return { problems, moves: moves.length, plots };
  } finally {
    cdp.off(listen);
    await cdp.send('Target.closeTarget', { targetId });
  }
}

// driftlet in a module Worker: the page's promise, with any exception, console error or failed load.
const WORKER_PAGE = 'test/fixtures/web-worker.html';
// and live({ worker: true }) inside <iframe sandbox="allow-scripts">, as an AI chat's preview renders a page
const SANDBOX_PAGE = 'test/fixtures/sandboxed-worker.html';
// and a level diagram's colours in dark mode, on a plain page, a dark one and as a docs figure
const DARK_PAGE = 'test/fixtures/plain-dark.html';
// and compileInWorker in a page of another origin under an AI canvas's Content-Security-Policy
// (worker-src blob: alone), the library cross-origin to it as from a CDN
const CANVAS_PAGE = 'test/fixtures/canvas-worker.html';
// and two demos in frames with ?embed, each frame as tall as its content (demos/embed.js)
const EMBED_PAGE = 'test/fixtures/embed-host.html';
// and what a page shows of a driftlet error nothing catches (src/uncaught.js)
const UNCAUGHT_PAGE = 'test/fixtures/uncaught.html';
async function workerCheck(cdp, base, page = WORKER_PAGE, { dark = false, meant = null } = {}) {
  const problems = [];
  const { targetId } = await cdp.send('Target.createTarget', { url: 'about:blank' });
  const { sessionId } = await cdp.send('Target.attachToTarget', { targetId, flatten: true });
  const listen = (msg) => {
    if (msg.sessionId !== sessionId) return;
    const p = msg.params;
    if (msg.method === 'Runtime.exceptionThrown') problems.push(`exception: ${p.exceptionDetails.exception?.description ?? p.exceptionDetails.text}`);
    else if (msg.method === 'Runtime.consoleAPICalled' && p.type === 'error') problems.push(`console.error: ${p.args.map((a) => a.value ?? a.description).join(' ')}`);
    else if (msg.method === 'Log.entryAdded' && p.entry.level === 'error') problems.push(`${p.entry.source}: ${p.entry.text}${p.entry.url ? ` (${p.entry.url})` : ''}`);
  };
  cdp.on(listen);
  try {
    await cdp.send('Runtime.enable', {}, sessionId);
    await cdp.send('Log.enable', {}, sessionId);
    await cdp.send('Page.enable', {}, sessionId);
    if (dark) await cdp.send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: 'dark' }] }, sessionId);
    const loaded = new Promise((ok) => {
      const f = (msg) => msg.sessionId === sessionId && msg.method === 'Page.loadEventFired' && (cdp.off(f), ok());
      cdp.on(f);
    });
    await cdp.send('Page.navigate', { url: `${base}/${page}` }, sessionId);
    await loaded;
    const expression = `Promise.race([(async () => { for (let k = 0; k < 600 && !window.__workerCheck; k++) await new Promise((r) => setTimeout(r, 50)); return window.__workerCheck ?? { ok: false, problem: 'the page never started its check' }; })(), new Promise((r) => setTimeout(() => r({ ok: false, problem: 'no answer from the worker in 60 s' }), 60000))])`;
    const r = await cdp.send('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true }, sessionId);
    const v = r.result?.value ?? { ok: false, problem: `the check threw: ${r.exceptionDetails?.exception?.description ?? JSON.stringify(r)}` };
    if (!v.ok) problems.push(v.problem);
    if (meant) return { problems: problems.filter((p) => !meant.test(p)) };
    return { problems, ms: v.ms, current: v.current };
  } finally {
    cdp.off(listen);
    await cdp.send('Target.closeTarget', { targetId });
  }
}

const argv = process.argv.slice(2);
const jobsAt = argv.indexOf('--jobs');
const jobsArg = jobsAt < 0 ? undefined : argv[jobsAt + 1] ?? '';
if (jobsArg !== undefined && !/^[1-9]\d*$/.test(jobsArg)) {
  console.error(`--jobs is a positive whole number (pages at a time), got ${jobsArg === '' ? 'nothing' : JSON.stringify(jobsArg)}`);
  process.exit(2);
}
const jobs = jobsArg === undefined ? 4 : Number(jobsArg);
const args = argv.filter((a, k) => a !== '--jobs' && argv[k - 1] !== '--jobs');
const worker = args.length === 0 || args.includes('worker');
const named = args.filter((a) => a !== 'worker');
const pages = args.length > 0 ? named : (await readdir(join(root, 'demos'))).filter((f) => f.endsWith('.html')).sort();
const server = await serve();
const base = `http://127.0.0.1:${server.address().port}`;
const canvasCsp = `default-src 'none'; script-src 'unsafe-inline' ${base}/src/ ${base}/dist/; worker-src blob:; style-src 'unsafe-inline'; img-src data: blob:`;
const canvasBody = await readFile(join(root, CANVAS_PAGE));
const canvas = createServer((req, res) => res.writeHead(200, { 'content-type': 'text/html', 'content-security-policy': canvasCsp }).end(canvasBody));
await new Promise((ok) => canvas.listen(0, 'localhost', ok));
const profile = await mkdtemp(join(tmpdir(), 'driftlet-smoke-'));
// Pages side by side must each be *visible*: in one window only the newest tab is, and the others
// get document.hidden, no animation frames at all (measured, with or without the flags below), and
// the demos' pauser stops their animation, so a frame loop would go unexercised without a word.
// So with more than one job each page opens in a window of its own (check() itself is as before;
// this is the one place it's handed a differently-opening connection). The flags are belt and braces.
const { chrome, url } = await launch(profile, {
  extraArgs: jobs > 1 ? ['--disable-background-timer-throttling', '--disable-renderer-backgrounding', '--disable-backgrounding-occluded-windows'] : [],
});
// The pages that take longest go first, so none is left running alone at the tail.
const HEAVY = ['myelin.html', 'mott-schottky.html', 'channel.html', 'axon.html'];
const queue = jobs > 1 ? [...HEAVY.filter((p) => pages.includes(p)), ...pages.filter((p) => !HEAVY.includes(p))] : [...pages];
let failed = 0, passed = 0;
try {
  const cdp = await connect(url);
  const pageCdp = jobs > 1 ? { ...cdp, send: (method, params, sessionId) => cdp.send(method, method === 'Target.createTarget' ? { ...params, newWindow: true } : params, sessionId) } : cdp;
  const runPage = async (page) => {
    const t0 = Date.now();
    const { problems, moves, plots } = await check(pageCdp, base, page);
    const secs = ((Date.now() - t0) / 1000).toFixed(1);
    if (problems.length === 0) {
      passed++;
      console.log(`ok   ${page} (${plots} plots, ${moves} control moves, ${secs} s)`);
    } else {
      failed++;
      console.log(`FAIL ${page} (${secs} s)`);
      for (const p of [...new Set(problems)]) console.log(`       ${p}`);
    }
  };
  // `jobs` workers take the next page off the queue until it's empty (one worker: the pages in order).
  await Promise.all(Array.from({ length: Math.min(jobs, queue.length) }, async () => {
    for (let page; (page = queue.shift()) !== undefined;) await runPage(page);
  }));
  if (worker) {
    const { problems, ms, current } = await workerCheck(cdp, base);
    if (problems.length === 0) console.log(`ok   driftlet in a module Web Worker (${WORKER_PAGE}: the whole result back to the last bit, by hand, by compileInWorker and by live, I = ${current} A/m², ${ms} ms)`);
    else {
      failed++;
      console.log(`FAIL driftlet in a module Web Worker (${WORKER_PAGE})`);
      for (const p of [...new Set(problems)]) console.log(`       ${p}`);
    }
    const sandboxed = await workerCheck(cdp, base, SANDBOX_PAGE);
    if (sandboxed.problems.length === 0) console.log(`ok   live({ worker: true }) in a sandboxed frame (${SANDBOX_PAGE}: the frame's current the same as the page's)`);
    else {
      failed++;
      console.log(`FAIL live({ worker: true }) in a sandboxed frame (${SANDBOX_PAGE})`);
      for (const p of [...new Set(sandboxed.problems)]) console.log(`       ${p}`);
    }
    const canvased = await workerCheck(cdp, `http://localhost:${canvas.address().port}`, `canvas.html?lib=${encodeURIComponent(base)}`);
    if (canvased.problems.length === 0) console.log(`ok   compileInWorker under an AI canvas's CSP (${CANVAS_PAGE}: worker-src blob: alone, the library from another origin, the current the same as the page's, ${canvased.ms} ms)`);
    else {
      failed++;
      console.log(`FAIL compileInWorker under an AI canvas's CSP (${CANVAS_PAGE})`);
      for (const p of [...new Set(canvased.problems)]) console.log(`       ${p}`);
    }
    const themed = await workerCheck(cdp, base, DARK_PAGE, { dark: true });
    if (themed.problems.length === 0) console.log(`ok   level diagrams in dark mode (${DARK_PAGE}: a plain page's keeps dark ink, a dark page's light ink, a docs figure dark paper)`);
    else {
      failed++;
      console.log(`FAIL level diagrams in dark mode (${DARK_PAGE})`);
      for (const p of [...new Set(themed.problems)]) console.log(`       ${p}`);
    }
    const embedded = await workerCheck(cdp, base, EMBED_PAGE);
    if (embedded.problems.length === 0) console.log(`ok   demos with ?embed in another page's frames (${EMBED_PAGE}: their controls and figures alone, each frame as tall as its content)`);
    else {
      failed++;
      console.log(`FAIL demos with ?embed in another page's frames (${EMBED_PAGE})`);
      for (const p of [...new Set(embedded.problems)]) console.log(`       ${p}`);
    }
    const uncaught = await workerCheck(cdp, base, UNCAUGHT_PAGE, { meant: /^exception: .*(a mistake on purpose|regions\[0\]|'lengthh')/ });
    if (uncaught.problems.length === 0) console.log(`ok   a driftlet error nothing catches is shown on the page (${UNCAUGHT_PAGE}: one caught, or a page's own, isn't)`);
    else {
      failed++;
      console.log(`FAIL a driftlet error nothing catches is shown on the page (${UNCAUGHT_PAGE})`);
      for (const p of [...new Set(uncaught.problems)]) console.log(`       ${p}`);
    }
  }
  cdp.close();
} finally {
  chrome.kill();
  server.close();
  canvas.close();
  await sleep(200);
  await rm(profile, { recursive: true, force: true });
}
// (the count beside what it covers, and a shortfall fails: "every page passed" once rested on output
// piped through tail, which hid 26 pages)
const workerFailed = failed - (pages.length - passed); // (of the six page-independent checks)
console.log(`ok ${passed} of ${pages.length} pages${worker ? `; the Worker, theme, embed and error checks: ${6 - workerFailed} of 6 passed` : ''}`);
if (failed > 0 || passed !== pages.length) {
  console.log(`${failed - workerFailed} of ${pages.length} pages failed${workerFailed ? `, and ${workerFailed} of the 6 Worker, theme, embed and error checks` : ''}`);
  process.exit(1);
}
