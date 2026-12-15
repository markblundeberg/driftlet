import { test } from 'node:test';
import assert from 'node:assert/strict';
import { existsSync, readFileSync, readdirSync } from 'node:fs';
import { Worker } from 'node:worker_threads';
import { fileURLToPath } from 'node:url';
import { dirname, join, relative, resolve, sep } from 'node:path';
import { compile } from '../src/index.js';
import { semiconductor, ohmic, units } from '../src/kit.js';

// driftlet runs unchanged in a browser, a Web Worker, or from a CDN: plain ES modules with
// relative imports, and nothing from Node or the DOM (1.x's test/portability.test.js, on src/).
// A browser isn't available to node --test, so these check what makes that work; tools/smoke.js
// runs 2.0 in a real module Worker in headless Chrome.

const srcDir = resolve(dirname(fileURLToPath(import.meta.url)), '..', 'src');
const sources = [...readdirSync(srcDir).filter((f) => f.endsWith('.js')), ...readdirSync(join(srcDir, 'kernels')).filter((f) => f.endsWith('.js')).map((f) => `kernels/${f}`)];
const read = (f) => readFileSync(join(srcDir, f), 'utf8');
// Code only: comments, strings, template text and regex literals blanked, a template's ${…} kept as
// code. A small lexer, not regexes: a regex pass pairs quotes wrong across a template nested in a
// template, or a quote in a regex literal (/phi: 'neutral'/g), and the next edit to a file flips
// every pairing after it, a global then hidden in a "string" or a string read as code. A / starts a
// regex where an expression can begin: after an operator or opening bracket, or return/typeof/….
const code = (f) => {
  const s = read(f), depth = []; // per open ${…}, its unclosed braces
  let out = '', i = 0, prev = '';
  const template = (j) => { // template text from j to its ` or ${
    while (j < s.length && s[j] !== '`' && !(s[j] === '$' && s[j + 1] === '{')) j += s[j] === '\\' ? 2 : 1;
    if (s[j] === '`') { out += "''"; prev = "'"; return j + 1; }
    out += "''+("; prev = '('; depth.push(0); return j + 2;
  };
  while (i < s.length) {
    const ch = s[i];
    if (ch === '/' && s[i + 1] === '/') { while (i < s.length && s[i] !== '\n') i++; continue; }
    if (ch === '/' && s[i + 1] === '*') { const e = s.indexOf('*/', i + 2); i = e < 0 ? s.length : e + 2; out += ' '; continue; }
    if (ch === "'" || ch === '"') {
      let j = i + 1;
      while (j < s.length && s[j] !== ch && s[j] !== '\n') j += s[j] === '\\' ? 2 : 1;
      out += "''"; prev = "'"; i = j + 1; continue;
    }
    if (ch === '`') { i = template(i + 1); continue; }
    if (ch === '}' && depth.length && depth.at(-1) === 0) { depth.pop(); out += ')+'; i = template(i + 1); continue; }
    if (ch === '/' && (prev === '' || '(,=:[!&|?{};+-*%<>~^'.includes(prev) || /\b(return|typeof|case|in|of|void|delete|throw)\s*$/.test(out.slice(-12)))) {
      let j = i + 1, cls = false;
      while (j < s.length && s[j] !== '\n' && (cls || s[j] !== '/')) { if (s[j] === '\\') j++; else if (s[j] === '[') cls = true; else if (s[j] === ']') cls = false; j++; }
      j++;
      while (/[a-z]/.test(s[j] ?? '')) j++;
      out += '/r/'; prev = '/'; i = j; continue;
    }
    if (depth.length && ch === '{') depth[depth.length - 1]++;
    if (depth.length && ch === '}') depth[depth.length - 1]--;
    out += ch; if (!/\s/.test(ch)) prev = ch; i++;
  }
  return out;
};

/** What's wrong with one module's imports, if anything: each a relative path to a .js file in src/. */
function importProblems(f, text) {
  const out = [];
  for (const m of text.matchAll(/^\s*(?:import|export)\b[^;]*?\bfrom\s+['"]([^'"]+)['"]/gm)) {
    const spec = m[1], to = resolve(dirname(join(srcDir, f)), spec), rel = relative(srcDir, to);
    if (!/^\.\.?\/[\w./-]+\.js$/.test(spec)) out.push(`${f}: import from '${spec}' (a relative path to a .js file)`);
    else if (rel.startsWith('..') || rel.split(sep)[0] === '') out.push(`${f}: import from '${spec}' leaves src/`);
    else if (!existsSync(to)) out.push(`${f}: import from '${spec}': no such file`);
  }
  // (a JSDoc type, import('./types.js'), is a comment; a template string is code for another realm, a
  // Worker's boot script, not an import of this module's)
  if (/\bimport\s*\(/.test(text.replace(/\/\*[\s\S]*?\*\//g, '').replace(/\/\/.*$/gm, '').replace(/`[^`]*`/g, '``'))) out.push(`${f}: a dynamic import()`);
  return out;
}

test(`every import is a relative path to a .js file in src/ (what a browser and a CDN need), in ${sources.length} modules`, () => {
  assert.ok(sources.includes('kernels/contour-factor.js'), 'src/kernels/ is read');
  assert.deepEqual(sources.flatMap((f) => importProblems(f, read(f))), []);
  // (each rule bites: a bare specifier, a node: module, a path out of src/, a missing file, no .js)
  assert.deepEqual(
    ["import { x } from 'driftlet';", "import { readFileSync } from 'node:fs';", "import { y } from '../../bench/families.js';", "import { z } from './nowhere.js';", "import { w } from './pow';", "const m = await import('./pow.js');"].map((t) => importProblems('kernels/sum.js', t).length),
    [1, 1, 1, 1, 1, 1],
  );
  assert.deepEqual(importProblems('kernels/contour-factor.js', "import { inversePower } from '../border.js';\n/** @param {import('./types.js').T} t */"), []);
  assert.deepEqual(importProblems('worker-device.js', "const code = `import(${JSON.stringify(href)}).then(go);`;"), []);
});

const GLOBALS = ['process', 'require', 'Buffer', '__dirname', '__filename', 'window', 'document', 'self', 'global'];
// A name used as a global, not as a property (`r.process(`, `state.self`) and not behind a guard
// that a browser passes (`typeof process !== 'undefined' ? process.env…`).
const globalsIn = (c) => {
  const unguarded = c.replace(/typeof (\w+) !== '' (?:\?|&&) \1\b/g, '');
  return GLOBALS.filter((name) => new RegExp(`(^|[^.\\w$])${name}(\\s*[.(]|\\[)`, 'm').test(unguarded));
};
// Locals that share a global's name, and one module whose work is the page, read and checked (each must still be flagged, or it's stale).
const LOCALS = {
  'stability.js': ['window', 'const window = { disks'],
  'api-definition.js': ['window', "a port's window, destructured"],
  'layout.js': ['global', 'an option, { global = new Set() }'],
  'uncaught.js': ['document', "the page it writes on, past ours()'s typeof guard: in Node or a Worker it returns first (test/uncaught.test.js, and every other test here)"],
};

test('no Node or DOM globals in the library', () => {
  const found = sources.flatMap((f) => globalsIn(code(f)).map((g) => `${f} uses ${g}`));
  assert.deepEqual(found.filter((u) => !Object.entries(LOCALS).some(([f, [g]]) => u === `${f} uses ${g}`)), []);
  for (const [f, [g, what]] of Object.entries(LOCALS)) assert.ok(found.includes(`${f} uses ${g}`), `${f}: no ${g} now (${what}): drop it from LOCALS`);
  assert.deepEqual(globalsIn("const t = process.env.T;\nif (typeof window !== '') window.x = 1;\nconst b = Buffer.from('');"), ['process', 'Buffer', 'window']);
  assert.deepEqual(globalsIn("const n = r.process(x); const s = state.self.u; const e = typeof process !== '' ? process.env?.X : undefined;"), [], 'a property, or a guarded read');
});

test('no ** or Math.pow in the library: their last bit differs between engine versions', () => {
  // V8's changed between Node 22 and 24, enough to flip adaptive time steps; src/pow.js has
  // versions that agree everywhere (repeated squaring, a square root, exp and log).
  // One exception, read: probe.js's random span, 10 ** (−15u). As powr(10, −15u) its draws move, and
  // test/flow.test.js's flowSplit at span 1e-9 then finds r·A + v·I = −4.8e-35 against terms of
  // 3.9e-21 (55ε, past its 16ε bound): the bound counts ε of |r·A|, but near rest A is a small
  // difference of levels whose rounding is ε of the levels. Until that bound is fixed, the draw stays
  // the engine's (A2's REPORT, 1 Dec 2026).
  const KNOWN = { 'probe.js': '**' };
  const found = sources.map((f) => [f, code(f).match(/\*\*|Math\.pow/)?.[0]]).filter(([, m]) => m);
  assert.deepEqual(found.filter(([f, m]) => KNOWN[f] !== m).map(([f, m]) => `${f} uses ${m}: use powi or powr from pow.js`), []);
  for (const f of Object.keys(KNOWN)) assert.ok(found.some(([g]) => g === f), `${f} has no ${KNOWN[f]} now: drop it from KNOWN`);
});

test('a definition posted to a worker compiles and solves there exactly as here, and the whole result posts back', async () => {
  const def = {
    T: 300,
    library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(1), hmax: units.nm(50) },
  };
  const steps = [0.2, 0.4];
  const device = compile(def);
  let here = device.solve();
  for (const V of steps) here = device.solve({ from: here, V: { right: V } });
  assert.equal(here.ok, true, here.reason);
  assert.ok(here.diagnostics.iterations > 0, 'a solve that iterates');
  const worker = new Worker(new URL('./fixtures/solve-worker.js', import.meta.url), { workerData: { def, steps } });
  const there = await new Promise((done, failed) => {
    worker.once('message', done);
    worker.once('error', failed);
  });
  await worker.terminate();
  assert.equal(there.terminals.right.current, here.terminals.right.current);
  assert.deepEqual(Array.from(there.phi), Array.from(here.phi));
  assert.deepEqual(there, structuredClone(here), 'the whole result, to the last bit');
});
