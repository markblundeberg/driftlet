// The films (films/*.html), rendered to video: each page in headless Chrome at 1080 × 1350,
// drawn one frame at a time on request (window.reel.frame(k)), so a film comes out the same
// every time, however long a frame takes to compute. Frames go straight into ffmpeg. A page may
// also set its frame size (reel.width, reel.height) and give a soundtrack (reel.audio()).
//
//   node tools/film.js NAME [--from k] [--to k] [--png dir [--every n]]   (films/NAME.html, into films/out/)
//   node tools/film.js --root ~/site films/x.html       (a page in another folder; into its films/out/)
// (This repo's one film, the battery, was built on 1.x's Device: v1.26.0 keeps it.)

import { spawn } from 'node:child_process';
import { mkdtemp, mkdir, rename, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join, resolve, basename } from 'node:path';
import { root, serve, launch, connect } from './serve.js';

const args = process.argv.slice(2);
const opt = (k, d) => { const i = args.indexOf(k); return i >= 0 ? args[i + 1] : d; };
const dir = resolve(opt('--root', root)), first = args.find((a, i) => !a.startsWith('--') && !args[i - 1]?.startsWith('--'));
if (!first) throw new Error('usage: node tools/film.js NAME | --root dir films/x.html (no film is named by default)');
const page = first.endsWith('.html') ? first : `films/${first}.html`, name = basename(page, '.html');
let W = 1080, H = 1350; // or the page's own, from reel.width and reel.height

const server = await serve(dir);
const base = `http://127.0.0.1:${server.address().port}`;
const profile = await mkdtemp(join(tmpdir(), 'driftlet-film-'));
const { chrome, url } = await launch(profile);
const cdp = await connect(url);
const outDir = join(dir, 'films', 'out');
await mkdir(outDir, { recursive: true });
try {
  const { targetId } = await cdp.send('Target.createTarget', { url: 'about:blank' });
  const { sessionId } = await cdp.send('Target.attachToTarget', { targetId, flatten: true });
  cdp.on((msg) => {
    if (msg.sessionId !== sessionId) return;
    if (msg.method === 'Runtime.exceptionThrown') console.error('page exception:', msg.params.exceptionDetails.exception?.description);
    if (msg.method === 'Runtime.consoleAPICalled') console.error('page:', msg.params.args.map((a) => a.value ?? a.description).join(' '));
  });
  await cdp.send('Runtime.enable', {}, sessionId);
  await cdp.send('Page.enable', {}, sessionId);
  await cdp.send('Emulation.setDeviceMetricsOverride', { width: W, height: H, deviceScaleFactor: 1, mobile: false }, sessionId);
  await cdp.send('Page.navigate', { url: `${base}/${page}?film` }, sessionId);
  const run = async (expression) => {
    const r = await cdp.send('Runtime.evaluate', { expression, returnByValue: true, awaitPromise: true }, sessionId);
    if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description ?? r.exceptionDetails.text);
    return r.result.value;
  };
  let info;
  for (let k = 0; k < 600 && !(info = await run('window.reel && { frames: reel.frames, fps: reel.fps, width: reel.width, height: reel.height }')); k++) await new Promise((r) => setTimeout(r, 100));
  if (!info) throw new Error('the page never set window.reel');
  console.error('film:', JSON.stringify(info));
  if (info.width && info.height && (info.width !== W || info.height !== H)) {
    [W, H] = [info.width, info.height];
    await cdp.send('Emulation.setDeviceMetricsOverride', { width: W, height: H, deviceScaleFactor: 1, mobile: false }, sessionId);
  }
  const from = +opt('--from', 0), to = Math.min(+opt('--to', info.frames - 1), info.frames - 1), pngs = opt('--png');
  const mp4 = join(outDir, `${name}.mp4`), silent = join(outDir, `${name}.video.mp4`);
  const ff = pngs ? null : spawn('ffmpeg', ['-y', '-loglevel', 'error', '-f', 'image2pipe', '-framerate', String(info.fps), '-i', '-',
    '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', '-preset', 'slow', '-movflags', '+faststart', silent], { stdio: ['pipe', 'inherit', 'inherit'] });
  if (pngs) await mkdir(pngs, { recursive: true });
  const t0 = Date.now();
  const every = +opt('--every', 1); // stills only: every nth frame
  for (let k = from; k <= to; k++) {
    await run(`reel.frame(${k})`);
    if (pngs && (k - from) % every) continue;
    const { data } = await cdp.send('Page.captureScreenshot', { format: 'png', clip: { x: 0, y: 0, width: W, height: H, scale: 1 } }, sessionId);
    const buf = Buffer.from(data, 'base64');
    if (pngs) await writeFile(join(pngs, `${String(k).padStart(4, '0')}.png`), buf);
    else if (!ff.stdin.write(buf)) await new Promise((r) => ff.stdin.once('drain', r));
    if (k % 30 === 0) process.stderr.write(`\rframe ${k}/${to} (${((Date.now() - t0) / 1000).toFixed(0)} s)`);
  }
  process.stderr.write('\n');
  if (ff) {
    ff.stdin.end();
    await new Promise((ok, fail) => ff.on('exit', (c) => (c === 0 ? ok() : fail(new Error(`ffmpeg exited ${c}`)))));
    // A page with a soundtrack (reel.audio(): a promise of a WAV, as base64, made from what the
    // frames did) gets it muxed in, taken across in slices; it needs the whole film rendered.
    if (from === 0 && to === info.frames - 1 && (await run('typeof reel.audio === "function"'))) {
      const n = await run('reel.audio().then((b) => ((window.__wav = b), b.length))');
      let b64 = '';
      for (let i = 0; i < n; i += 1 << 20) b64 += await run(`__wav.slice(${i}, ${i + (1 << 20)})`);
      const wav = join(outDir, `${name}.wav`);
      await writeFile(wav, Buffer.from(b64, 'base64'));
      await new Promise((ok, fail) => spawn('ffmpeg', ['-y', '-loglevel', 'error', '-i', silent, '-i', wav, '-c:v', 'copy', '-c:a', 'aac', '-b:a', '192k',
        '-movflags', '+faststart', mp4], { stdio: 'inherit' }).on('exit', (c) => (c === 0 ? ok() : fail(new Error(`ffmpeg (mux) exited ${c}`)))));
      await rm(silent);
      console.error(`sound: ${wav}`);
    } else await rename(silent, mp4);
    console.log(mp4);
  } else console.log(pngs);
} finally {
  cdp.close();
  chrome.kill();
  server.close();
  await new Promise((r) => chrome.once('exit', r));
  await rm(profile, { recursive: true, force: true, maxRetries: 10, retryDelay: 200 });
}
