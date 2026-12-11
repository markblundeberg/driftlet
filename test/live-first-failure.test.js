// Every page on live(): a failure before any result reaches the page as its reason. live's onresult is
// called on a failure too, with the last good result, null before any (src/live.js), and a page that
// read the null as a result threw a TypeError there (reported to the console only), so the reason never
// reached the page: channel.html's draw(sol), pn.html's and solar.html's onresult (demo-f7's item 8, then
// a sweep of the rest). Each page here runs with its first result planted as that failure, the device
// itself live but silent, on the stand-in DOM (tools/demo-page.js).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';
import { root } from '../tools/repo.js';
import { runPage, scriptOf } from '../tools/demo-page.js';

const REASON = 'planted: the first solve failed';
const pages = readdirSync(join(root, 'demos')).filter((f) => f.endsWith('.html')).filter((f) => {
  const html = readFileSync(join(root, 'demos', f), 'utf8');
  return /<script type="module">/.test(html) && /'\.\.\/src\/kit\.js'/.test(scriptOf(html)) && /= live\(/.test(scriptOf(html));
});

test('a page on live() shows the reason when its first solve fails, and throws nothing', async () => {
  assert.ok(pages.length >= 6, `pages on live(): ${pages}`);
  for (const page of pages) {
    const html = readFileSync(join(root, 'demos', page), 'utf8');
    // (live itself runs, its results unheard; onresult and ready get the failure, as live gives a first
    // solve's: onresult(null, info), ready resolving { result: null, info })
    const failed = `{ failed: true, reason: ${JSON.stringify(REASON)} }`;
    const at = html.indexOf('<script type="module">'), planted = html.slice(0, at) + html.slice(at).replace('= live(', `= ((def, opts = {}) => { setTimeout(() => opts.onresult?.(null, ${failed})); const d = live(def, { ...opts, onresult: () => {} }), ready = Promise.resolve({ result: null, info: ${failed} }); return new Proxy(d, { get: (t, k) => (k === 'ready' ? ready : typeof t[k] === 'function' ? t[k].bind(t) : t[k]) }); })(`);
    assert.notEqual(planted, html, `${page}: the plant found no live() call in its script`);
    const { texts, errors } = await runPage(planted, { frames: 0, settle: 100 });
    const shown = Object.values(texts).some((t) => t.includes(REASON));
    const thrown = errors.filter((e) => !String(e?.message ?? e).includes(REASON));
    assert.ok(shown, `${page}: the reason isn't on the page (${JSON.stringify(texts).slice(0, 300)})`);
    assert.deepEqual(thrown.map((e) => String(e?.message ?? e)), [], `${page}: errors besides the reason`);
  }
});
