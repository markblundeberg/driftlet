// Running the docs' examples against src/ (test/docs.test.js; held to fixture pages by
// test/docs-tooling.test.js):
//
// - a ```js block (or ```js figure=NAME) runs as a module, its imports of 'driftlet', 'driftlet/kit'
//   … and of the CDN copy (src/ or dist/) pointed at src/. Other fences are skipped: ```js nocheck (sketches,
//   fragments), and docs/migration.md's ```js 1.x and ```js 2.0, which test/api-migration.test.js
//   runs against their own versions.
// - a logging line's comment that starts `// =>` is a claim about what it prints: the items listed
//   (commas between; a bracketed remark, or anything after a colon or a semicolon, is commentary)
//   must stand in that line's output whole, in order, each once (claimMiss below), and so must
//   every number in the claim, commentary or not (claimNumbers: a remark with numbers of its own goes
//   on a line of its own). Every number logged must be finite.
// - an ```html page's module script runs against a stub document: it must draw an SVG, and redraw
//   when its first range control moves.
// Run on its own (node --test reads every file under test/ once this is test/docs-run.js), it does
// nothing.
import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { root } from '../tools/repo.js';

export const entry = (name) => pathToFileURL(join(root, `src/${name}.js`)).href;

/** A page's code with its imports of the package, or of its CDN copy (src/ or the bundle, dist/), pointed at src/. */
export const local = (code) =>
  code
    .replaceAll(/from 'driftlet(?:\/(\w+))?'/g, (_, sub) => `from '${entry(sub ?? 'index')}'`)
    .replaceAll(/'https:\/\/cdn\.jsdelivr\.net\/npm\/driftlet@[^/]+\/(?:src|dist)\/(\w+)\.js'/g, (_, name) => `'${entry(name)}'`);

let runs = 0;
// (a module's text is its identity: without the count, the same block run twice would run once)
const run = (src) => import(`data:text/javascript;base64,${Buffer.from(`${src}\n// run ${++runs}`).toString('base64')}`);

const lineOf = (text, index) => text.slice(0, index).split('\n').length;

/**
 * A `// =>` claim's items: split at commas, up to its first colon or semicolon (what follows is
 * prose), with an aside in parentheses dropped and − read as -.
 */
// (an aside in parentheses, after a space or at the start, is prose; parentheses on a word are
// what the line prints, I(0.5 V) = 2198.3, and stay: dropping them failed that claim, the
// docs-kit port's item 12)
export const claimItems = (claim) =>
  claim.replace(/(^|\s)\([^)]*\)/g, '$1').split(/[:;]/)[0].split(',').map((x) => x.trim().replaceAll('−', '-')).filter(Boolean);

/**
 * Every number in a claim, wherever it stands, with what is glued on after it (`4V_T`, `10¹⁸`); a
 * digit inside a word (`Fe2+`, `n₀`) is the word's.
 */
export const claimNumbers = (claim) =>
  [...claim.matchAll(/(?<![\p{L}\p{N}_.])[-−]?\d+(?:\.\d+)?(?:e[-+−]?\d+)?[\p{L}\p{N}_]*/gu)].map((m) => m[0].replaceAll('−', '-'));

const wordChar = /[\p{L}\p{N}_]/u;
// Does `item` stand whole at out[k]: not glued to a letter or digit on either side, and, where it
// starts or ends with a digit, not the tail of a longer number (a sign, a decimal point or digits
// before it) nor its head (more decimals or an exponent after it)? A + before a number is allowed,
// unless it's an exponent's (2.5e+7).
function standsAt(out, k, item) {
  const before = out[k - 1] ?? '', after = out[k + item.length] ?? '';
  const first = item[0], last = item[item.length - 1];
  if (wordChar.test(first)) {
    if (wordChar.test(before)) return false;
    if (/\d/.test(first) && (before === '-' || before === '.' || (before === '+' && wordChar.test(out[k - 2] ?? '')))) return false;
  }
  if (wordChar.test(last)) {
    if (wordChar.test(after)) return false;
    if (/\d/.test(last) && after === '.' && /\d/.test(out[k + item.length + 1] ?? '')) return false;
  }
  return true;
}

/**
 * The first of a claim's `items` that doesn't stand in `out` whole, in order, each once, or
 * undefined if they all do. So `true, true` fails against `false true`, `1.5` against `11.52` or
 * `1.50`, `2.5` against `2.5e+7`, `0.27` against `-0.27`, and `3, 1` against `1 3`.
 */
export function claimMiss(items, out) {
  let from = 0;
  for (const item of items) {
    let k = out.indexOf(item, from);
    while (k >= 0 && !standsAt(out, k, item)) k = out.indexOf(item, k + 1);
    if (k < 0) return item;
    from = k + item.length;
  }
  return undefined;
}

/** Hold one `// =>` line's claim to what it printed (assert, naming `where` and the line). */
export function checkClaim(claim, printed, where, line) {
  const items = claimItems(claim);
  assert.ok(items.length > 0, `${where}: "// =>" with nothing to check: ${line.trim()}`);
  const out = printed.replaceAll('−', '-');
  const miss = claimMiss(items, out) ?? claimMiss(claimNumbers(claim), out);
  assert.ok(miss === undefined, `${where}: the comment says ${miss}, the line printed ${JSON.stringify(out.trim())} (each item whole, in order, once): ${line.trim()}`);
}

/** A page's examples `{ code, line }` and its html pages `{ page, line }`, in order. */
export function blocksOf(text) {
  return {
    examples: [...text.matchAll(/```js(?: figure=[\w-]+)?\n([\s\S]*?)```/g)].map((m) => ({ code: m[1], line: lineOf(text, m.index) })),
    pages: [...text.matchAll(/```html\n([\s\S]*?)```/g)].map((m) => ({ page: m[1], line: lineOf(text, m.index) })),
  };
}

/** Run one example, holding each `// =>` claim to what its line printed. */
export async function runExample(code, where = 'the example') {
  const logs = [], printed = new Map();
  globalThis.__docsLog = (i, ...a) => {
    logs.push(a);
    printed.set(i, `${printed.get(i) ?? ''}${a.map((v) => (typeof v === 'string' ? v : JSON.stringify(v))).join(' ')}\n`);
  };
  try {
    const lines = code.split('\n');
    await run(local(lines.map((l, i) => l.replaceAll('console.log(', `__docsLog(${i}, `)).join('\n')));
    for (const line of logs) for (const v of line) if (typeof v === 'number') assert.ok(Number.isFinite(v), `${where}: printed ${line}`);
    lines.forEach((l, i) => {
      const claim = /\/\/ => ?(.*)$/.exec(l)?.[1];
      if (claim === undefined) return;
      assert.ok(l.includes('console.log('), `${where}: a "// =>" comment belongs on the line that logs: ${l.trim()}`);
      checkClaim(claim, printed.get(i) ?? '', where, l);
    });
  } finally {
    delete globalThis.__docsLog;
  }
}

// A document with the elements a page's script looks up: values, text, HTML, input listeners.
function stubDocument() {
  const elements = new Map();
  const element = (id) => {
    if (!elements.has(id)) {
      const listeners = [];
      elements.set(id, {
        value: '0',
        textContent: '',
        innerHTML: '',
        addEventListener: (type, fn) => listeners.push({ type, fn }),
        fire: (type) => listeners.filter((l) => l.type === type).forEach((l) => l.fn({ type })),
      });
    }
    return elements.get(id);
  };
  return { getElementById: element, element };
}
const until = async (cond, ms = 10000) => {
  const t0 = Date.now();
  while (!cond()) {
    if (Date.now() - t0 > ms) return false;
    await new Promise((r) => setTimeout(r, 5));
  }
  return true;
};

/** Run an html page's module script: it draws, and redraws when its control moves (each within `ms`). */
export async function runPage(page, where = 'the page', { ms = 10000 } = {}) {
  const script = /<script type="module">([\s\S]*?)<\/script>/.exec(page)?.[1];
  assert.ok(script !== undefined, `${where}: no <script type="module">`);
  const doc = stubDocument();
  globalThis.document = doc;
  try {
    await run(local(script));
    const ids = [...page.matchAll(/id="([^"]+)"/g)].map((m) => m[1]);
    const shown = () => ids.map((id) => doc.element(id).innerHTML).join('');
    assert.ok(await until(() => shown().includes('<svg'), ms), `${where}: it draws an SVG`);
    const range = /<input id="([^"]+)" type="range"[^>]*value="([^"]+)"/.exec(page);
    assert.ok(range, `${where}: a page with a range control`);
    const el = doc.element(range[1]);
    const first = shown();
    el.value = String(+range[2] + 0.3);
    el.fire('input');
    assert.ok(await until(() => shown() !== first, ms), `${where}: it redraws`);
  } finally {
    delete globalThis.document;
  }
}

/**
 * Two drawings of one figure: the same text, and every number within `tol` (the coordinates are
 * rounded to 0.01 px, so a last-bit difference between two builds of Node can move one by a step).
 */
export function sameDrawing(a, b, tol = 0.011) {
  const number = /-?\d+(?:\.\d+)?/g;
  if (a.replace(number, '#') !== b.replace(number, '#')) return false;
  const na = a.match(number) ?? [], nb = b.match(number) ?? [];
  return na.every((v, k) => Math.abs(v - nb[k]) <= tol);
}

/** A recipe page's listing (`<pre class="recipe" id="recipe">`), unescaped. */
export const listingOf = (page) =>
  /<pre class="recipe" id="recipe"><code>([\s\S]*?)<\/code><\/pre>/.exec(page)?.[1].replaceAll('&lt;', '<').replaceAll('&gt;', '>').replaceAll('&amp;', '&');

/** A listing's CDN imports (src/ or dist/) as a demo page in the repo imports them: '../src/NAME.js'. */
export const toRepo = (code) => code.replaceAll(/'https:\/\/cdn\.jsdelivr\.net\/npm\/driftlet@[^/]+\/(?:src|dist)\/(\w+)\.js'/g, `'../src/$1.js'`);
