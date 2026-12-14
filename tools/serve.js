// Shared by the browser tools: the repo over HTTP (module scripts don't load from file://), a
// Chrome to point at it, and a minimal client for its DevTools protocol.

import { spawn } from 'node:child_process';
import { createServer } from 'node:http';
import { readFile } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { join, extname, resolve, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';

export const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const types = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css', '.svg': 'image/svg+xml', '.png': 'image/png', '.woff2': 'font/woff2', '.txt': 'text/plain', '.json': 'application/json' };

export function findChrome() {
  const candidates = [process.env.CHROME, '/usr/bin/google-chrome', '/usr/bin/google-chrome-stable', '/usr/bin/chromium', '/usr/bin/chromium-browser',
    '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome'];
  const found = candidates.find((p) => p && existsSync(p));
  if (!found) throw new Error('no Chrome found; set CHROME=/path/to/chrome');
  return found;
}

// The repo (or another folder) on a free local port; resolves to the server. `pages` serves a
// text at a path in place of a file ({ '/demos/x@1x.html': html }: another version of a page,
// beside the files it imports).
// Three switches from the environment, for every tool that serves (smoke, latency, shots):
//   DIST=1       the pages run on the bundle in dist/ (npm run build): a request for a public entry,
//                /src/index.js, kit.js, plot.js, worker.js or worker-thread.js, is redirected to dist/'s
//                (a module's imports resolve against the URL it was redirected to), and a script's
//                request for any other module of src/ is refused, 404 (a second copy of driftlet)
//   SITE=1       the website as it's published (npm run site: _site/, its demos on dist/) in place of the repository
//   DELAY_MS=50  each response waits that long first: a CDN's round trip, which localhost hides, so
//                a page's chain of module imports (a waterfall) costs what it would over a network
const DIST = process.env.DIST === '1', DELAY = +(process.env.DELAY_MS ?? 0);
const ENTRIES = ['index.js', 'kit.js', 'plot.js', 'worker.js', 'worker-thread.js'];
export function serve(dir = process.env.SITE === '1' ? join(root, '_site') : root, { pages = {} } = {}) {
  const server = createServer(async (req, res) => {
    const pathname = decodeURIComponent(new URL(req.url, 'http://x').pathname);
    if (DELAY > 0) await new Promise((ok) => setTimeout(ok, DELAY));
    const inSrc = /^\/src\/(.+)$/.exec(pathname)?.[1];
    if (DIST && inSrc !== undefined) {
      if (ENTRIES.includes(inSrc)) return res.writeHead(302, { location: `/dist/${inSrc}`, 'access-control-allow-origin': '*' }).end();
      if (['script', 'worker'].includes(req.headers['sec-fetch-dest'])) return res.writeHead(404).end();
    }
    if (Object.hasOwn(pages, pathname)) return res.writeHead(200, { 'content-type': types[extname(pathname)] ?? 'text/plain' }).end(pages[pathname]);
    const path = join(dir, pathname);
    if (!path.startsWith(dir)) return res.writeHead(403).end();
    try {
      const body = await readFile(path);
      res.writeHead(200, { 'content-type': types[extname(path)] ?? 'application/octet-stream', 'access-control-allow-origin': '*' }).end(body); // (as a CDN serves it: a sandboxed frame's opaque origin loads modules by CORS)
    } catch {
      res.writeHead(404).end();
    }
  });
  return new Promise((ok) => server.listen(0, '127.0.0.1', () => ok(server)));
}

// Chrome with a debugging port; resolves to its browser-wide WebSocket URL. `extraArgs` are more
// Chrome flags, placed before the page (the defaults are the same without them).
export async function launch(profile, { extraArgs = [] } = {}) {
  const chrome = spawn(findChrome(), ['--headless=new', '--remote-debugging-port=0', `--user-data-dir=${profile}`, '--no-first-run',
    '--no-default-browser-check', '--disable-gpu', '--disable-extensions', '--no-sandbox', ...extraArgs, 'about:blank'], { stdio: ['ignore', 'ignore', 'pipe'] });
  const url = await new Promise((ok, fail) => {
    let err = '';
    chrome.stderr.on('data', (d) => {
      err += d;
      const m = err.match(/DevTools listening on (ws:\/\/\S+)/);
      if (m) ok(m[1]);
    });
    chrome.on('exit', (code) => fail(new Error(`Chrome exited (${code}) before listening:\n${err}`)));
  });
  return { chrome, url };
}

// A minimal DevTools-protocol client: send(method, params, sessionId), and events by session.
export async function connect(url) {
  const ws = new WebSocket(url);
  await new Promise((ok, fail) => {
    ws.onopen = ok;
    ws.onerror = () => fail(new Error(`can't connect to ${url}`));
  });
  let id = 0;
  const pending = new Map(), listeners = new Set();
  ws.onmessage = ({ data }) => {
    const msg = JSON.parse(data);
    if (msg.id !== undefined) {
      const p = pending.get(msg.id);
      pending.delete(msg.id);
      if (msg.error) p.fail(new Error(`${p.method}: ${msg.error.message}`));
      else p.ok(msg.result);
    } else for (const f of listeners) f(msg);
  };
  return {
    send: (method, params = {}, sessionId) =>
      new Promise((ok, fail) => {
        pending.set(++id, { ok, fail, method });
        ws.send(JSON.stringify({ id, method, params, sessionId }));
      }),
    on: (f) => listeners.add(f),
    off: (f) => listeners.delete(f),
    close: () => ws.close(),
  };
}
