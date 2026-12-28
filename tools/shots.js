// The demos' screenshots (the gallery's thumbnails and the README's), retaken: each page with
// ?shot (title and figures only) and the state it's shown in, in headless Chrome on virtual
// time, so an animation is caught at the same moment every run.
//
// The starters run in real time instead, at a control's setting, and only their own figure is taken
// (?embed): one solves in a Worker, whose answer virtual time never reaches.
//
//   npm run shots [-- pages…]       (into demos/screenshots/; CHROME=/path/to/chrome)

import { execFile } from 'node:child_process';
import { promisify } from 'node:util';
import { mkdtemp, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { connect, findChrome, launch, root, serve } from './serve.js';

// Each page's query (its state: a time to stop at, a slider) and how long it runs, virtually.
const SHOTS = {
  pn: { query: '', budget: 60000 },
  solar: { query: '', budget: 60000 },
  hbt: { query: '', budget: 60000 },
  organic: { query: 'LX=25', budget: 60000 },
  perovskite: { query: 't=0.75', budget: 60000 },
  mos: { query: '', budget: 60000 },
  redox: { query: 't=55', budget: 120000 },
  daniell: { query: 't=50000&guess=0.6,0.5,0.38,0.27,0.17,0.08,0', budget: 60000 },
  saturation: { query: 't=0.53', budget: 60000 },
  impedance: { query: 'f=1.25&phase=15', budget: 60000 },
  cell: { query: 't=130&guess=-20,-8,-3,-1,0,0,0,0,0,0,0,0,0,0,0,0', budget: 60000 },
  axon: { query: 't=74', budget: 60000 },
  refractory: { query: 'guess=-50,-15,10,-20,-50,-70,-70,-68,-66,-65,-64,-63,-62,-62,-62', budget: 60000 },
  propagation: { query: 't=19.9', budget: 60000 },
  myelin: { query: 't=0.3', budget: 60000 },
  channel: { query: '', budget: 60000 },
  junction: { query: 't=5', budget: 60000 },
  membrane: { query: '', budget: 60000 },
  'double-layer': { query: '', budget: 60000 },
  frumkin: { query: '', budget: 60000 },
  bistable: { query: '', budget: 60000 },
  steps: { query: 'eta=-0.1&t=0.1', budget: 60000 },
  rde: { query: '', budget: 60000 },
  randles: { query: '', budget: 60000 },
  corrosion: { query: '', budget: 60000 },
  lithium: { query: '', budget: 60000 },
  chidsey: { query: '', budget: 60000 },
  hydrogen: { query: '', budget: 60000 },
  'mott-schottky': { query: '', budget: 60000 },
  insertion: { query: 't=21000', budget: 60000 },
  stack: { query: 't=6', budget: 60000 },
};
// The starters': a control to set, and what their readout says once the picture is the one wanted.
const STARTERS = {
  starter: { set: ['V', 0.5], until: 'A/m²' },
  'double-layer-starter': { until: 'C/m²' },
  'charging-starter': { until: 't = 1000 τ' },
  'solar-starter': { until: 'P_max' },
};

const args = process.argv.slice(2);
const names = args.length > 0 ? args.map((a) => a.replace(/\.html$/, '')) : [...Object.keys(SHOTS), ...Object.keys(STARTERS)];
for (const n of names) if (!SHOTS[n] && !STARTERS[n]) throw new Error(`no screenshot settings for '${n}' (known: ${[...Object.keys(SHOTS), ...Object.keys(STARTERS)].join(', ')})`);
const server = await serve();
const base = `http://127.0.0.1:${server.address().port}`;
const chrome = findChrome();
async function shootStarter(n) {
  const { set, until } = STARTERS[n], profile = await mkdtemp(join(tmpdir(), 'driftlet-shot-'));
  const { chrome: browser, url } = await launch(profile, { extraArgs: ['--hide-scrollbars'] });
  const gone = new Promise((ok) => browser.on('exit', ok));
  try {
    const cdp = await connect(url), { targetId } = await cdp.send('Target.createTarget', { url: 'about:blank' });
    const { sessionId } = await cdp.send('Target.attachToTarget', { targetId, flatten: true });
    const run = (expression) => cdp.send('Runtime.evaluate', { expression, returnByValue: true }, sessionId).then((r) => r.result.value);
    // (690 × 441.6 CSS px at 1000 × 640: the figure, 640 px wide, fills it)
    await cdp.send('Emulation.setDeviceMetricsOverride', { width: 690, height: 442, deviceScaleFactor: 1000 / 690, mobile: false }, sessionId);
    await cdp.send('Page.navigate', { url: `${base}/demos/${n}.html?embed` }, sessionId);
    const says = async (text) => {
      for (let k = 0; k < 600; k++) {
        if (await run(`document.readyState === 'complete' && !!document.querySelector('#figure svg') && document.getElementById('readout').textContent.includes(${JSON.stringify(text)})`)) return;
        await new Promise((ok) => setTimeout(ok, 100));
      }
      throw new Error(`demos/${n}.html never said '${text}'`);
    };
    await says(until);
    if (set) await run(`{ const el = document.getElementById(${JSON.stringify(set[0])}); el.value = ${set[1]}; el.dispatchEvent(new Event('input')); }`);
    await run("document.querySelector('.embed-foot').remove(); document.body.style.background = 'var(--panel)'; document.getElementById('run').style.border = 0;");
    await new Promise((ok) => setTimeout(ok, 1000));
    const { data } = await cdp.send('Page.captureScreenshot', { format: 'png', clip: { x: 0, y: 0, width: 690, height: 441.6, scale: 1 } }, sessionId);
    await writeFile(join(root, 'demos', 'screenshots', `${n}.png`), Buffer.from(data, 'base64'));
    cdp.close();
  } finally {
    browser.kill();
    await gone;
    await rm(profile, { recursive: true, force: true, maxRetries: 5 });
  }
  console.log(`demos/screenshots/${n}.png`);
}
try {
  for (const n of names) {
    if (STARTERS[n]) { await shootStarter(n); continue; }
    const { query, budget } = SHOTS[n];
    const profile = await mkdtemp(join(tmpdir(), 'driftlet-shot-'));
    const out = join(root, 'demos', 'screenshots', `${n}.png`);
    await promisify(execFile)(chrome, ['--headless', '--disable-gpu', '--hide-scrollbars', `--user-data-dir=${profile}`, `--virtual-time-budget=${budget}`,
      `--screenshot=${out}`, '--window-size=1000,640', `${base}/demos/${n}.html?${query ? `${query}&` : ''}shot`], { timeout: 300000 });
    await rm(profile, { recursive: true, force: true });
    console.log(`demos/screenshots/${n}.png`);
  }
} finally {
  server.close();
}
