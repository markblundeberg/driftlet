// Calls and definitions that ran into an internal error, or compiled into a stall, refused by name
// instead (the Stage 3 draft's §6.10 and §6.11).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { newton, solve } from '../src/steady.js';

import { semiconductor } from '../src/data.js';

const hold = { terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk', V: 0 };
const si = semiconductor('Si');
const slab = (L = 1e-6) => ({ T: 300, species: si.species, materials: si.materials, regions: [{ name: 'si', material: 'Si', length: L }],
  contacts: { left: hold, right: hold }, grid: { hmin: L / 20, hmax: L / 10 } });

test('newton from a null start is a reason naming the cold start, not a TypeError', () => {
  const model = compile(slab());
  for (const start of [null, undefined, {}]) {
    const r = newton(model, start);
    assert.equal(r.ok, false);
    assert.match(r.reason, /^newton: it starts from a state .* has no cold start of its own: .*solve\(model, null\) makes the cold start/);
  }
  const s = solve(model, null);
  assert.ok(s.ok, s.reason);
  assert.ok(newton(model, s.state).ok, 'from a state it runs');
  const other = compile(slab(2e-6));
  assert.match(newton(other, s.state).reason, /^newton: the state is another device's \(its key [0-9a-f]+\): a state moves to a new device by carry\(model, state\)/);
});

// test/slice-facts.test.js's two gel regions, X⁺ and Y⁺ blocked at the face, with a driven channel
// of the user's own (an extension's record) on the right region's first node
import { constant } from '../src/constitutive.js';
import { FARADAY as F } from '../src/constants.js';
const gel = { epsr: 78, species: { 'X+': { D: 1e-9, mu0: 0, cRef: 1000 }, 'Y+': { D: 1e-9, mu0: 0, cRef: 1000 } } };
const half = (name, cX, cY) => ({ name, material: 'gel', length: 1e-6, fixedCharge: -(cX + cY) * F, c0: { 'X+': cX, 'Y+': cY } });
const gels = { T: 298.15, species: [{ name: 'X+', z: 1 }, { name: 'Y+', z: 1 }], materials: { gel },
  regions: [half('a', 1.5, 0.5), half('b', 0.5, 1.5)], interfaces: [{ species: { 'X+': 'blocked', 'Y+': 'blocked' } }],
  contacts: { left: { V: 0, phi: 'pinned', zeroCharge: 0 }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } };
const pump = (nu) => (spec) => ({ id: 'pump:0', unknowns: [], stores: [], holds: [], ties: [],
  channels: [{ id: 'pump', carries: 'species', secondLaw: 'driven', work: { by: 'pump', name: 'ATP' },
    nu: nu(spec.grid.regionStart[1]), support: [], law: constant, params: [1e-12], inputs: [] }] });

test('a driven channel that makes net charge is refused at compile, naming it and its charge per event', () => {
  // X⁺ made from nothing: Σν·z = +1. Before, it compiled, and Newton stalled with no reason why
  const makes = pump((g) => [[`eta@${g}:0`, 1]]);
  assert.throws(() => compile(gels, { records: (r, spec) => [...r, makes(spec)] }),
    /^CompileError: pump:0 › pump \(its affinity, −Σν·level\): it makes net charge, \+1 e per event .*balance it/);
  // X⁺ made for Y⁺ taken, Σν·z = 0: a driven exchange compiles (its chemistry is its work's)
  const swaps = pump((g) => [[`eta@${g}:0`, 1], [`eta@${g}:1`, -1]]);
  const model = compile(gels, { records: (r, spec) => [...r, swaps(spec)] });
  assert.ok(model.layout.channels.some((c) => c.id === 'pump' && c.secondLaw === 'driven'));
});

test('no list a device\'s size spreads into a call\'s arguments (Math.max/min/hypot, push): past ~1e5 it overflows the stack', async () => {
  // (layout.js's chemical gauge spread every unknown into Math.max: a 9-ion junction's 2,000 cells
  // threw "RangeError: Maximum call stack size exceeded" in compile, C1's ported junction test; a
  // port's window into impedance's Math.min would at ~1e5 nodes.) Each spread left is over a list
  // bounded by the definition, not the grid: listed here with its bound, and each listed one must
  // still be there.
  const { readdirSync, readFileSync } = await import('node:fs');
  const bounded = [
    ['grid.js', 'Math.max(...least)', 'a region each'],
    ['steady.js', 'rows.push(...pieces.values())', 'the regions'],
    ['definition.js', 'Math.max(...list.filter((j) => j !== i)', 'a Maxwell–Stefan mixture\'s species'],
    ['definition.js', 'Math.max(...v)', 'a Maxwell–Stefan mixture\'s species'],
    ['probe.js', 'Math.max(...r.map(Math.abs)', 'a coupled group\'s members'],
    ['probe.js', 'Math.max(...Lmat.flat()', 'a coupled group\'s members, squared'],
    ['probe.js', 'Math.max(...S.flat()', 'a coupled group\'s members, squared'],
    ['probe.js', 'Math.max(...lambda.map(Math.abs))', 'the chemical gauge\'s species'],
    ['probe.js', 'out.push(...isothermSymmetry(', 'the checks a few samples fail'],
    ['live.js', 'Math.max(...all)', 'what the device conserves, twice'],
    ['branch.js', 'fixed.push(...islandPins, ...cutPins(cuts))', 'the islands and cuts'],
    ['branch.js', 'events.push(...found)', 'a step\'s events'],
    ['features.js', 'inputs.push(...md.species.map((j) => zetaAt(spec, g, j, mat)));', 'a statistics model\'s species'],
    ['features.js', 'inputs.push(...md.species.map(zetaOf))', 'a statistics model\'s species'],
    ['features.js', 'inputs.push(...p.surface.map((_, s) => zs(s)))', 'a port surface\'s species'],
    ['features.js', 'blocks.push(t.s, ...M)', 'a site\'s species, squared'],
    ['features.js', 'blocks.push(mat.slotOf[t.i], ...Mm)', 'a statistics model\'s species, squared'],
    ['features.js', 'blocks.push(mat.slotOf[i], ...M)', 'a statistics model\'s species, squared'],
    ['features.js', 'channels.push(...faceReactions(', 'a face\'s declared reactions'],
    ['probe.js', 'Math.max(Math.abs(value), ...Array.from(slope, Math.abs))', 'a law\'s inputs'],
    ['stability.js', 'all.push(...q.candidates)', 'the modes asked'],
    ['conditions.js', 'Math.hypot(...v)', 'a layer\'s species'],
    ['junction.js', 'Math.max(...D)', 'a junction\'s ions'],
    ['junction.js', 'Math.max(...list.map((p) => Math.max(p.cL, p.cR)))', 'a junction\'s ions'],
    ['junction.js', 'Math.max(...r.map(Math.abs))', 'a junction\'s ions (Planck\'s shooting residual)'],
    ['junction.js', 'Math.max(...next.r.map(Math.abs))', 'a junction\'s ions (Planck\'s shooting residual)'],
  ];
  const dir = new URL('../src/', import.meta.url), files = [...readdirSync(dir).filter((f) => f.endsWith('.js')), ...readdirSync(new URL('kernels/', dir)).map((f) => `kernels/${f}`)];
  const found = [], seen = new Set();
  for (const f of files) {
    const text = readFileSync(new URL(f, dir), 'utf8');
    // each call of Math.max/min/hypot or push, its arguments read to the closing parenthesis: a spread
    // at its own depth (not inside an array or a nested call) is an argument spread
    for (const m of text.matchAll(/(Math\.(?:max|min|hypot)|\.push)\(/g)) {
      let depth = 0, spread = false;
      for (let k = m.index + m[0].length - 1; k < text.length; k++) {
        const ch = text[k];
        if ('([{'.includes(ch)) depth++;
        else if (')]}'.includes(ch)) { if (--depth === 0) break; }
        else if (depth === 1 && text.startsWith('...', k)) { spread = true; break; }
      }
      if (!spread) continue;
      const line = text.slice(text.lastIndexOf('\n', m.index) + 1, text.indexOf('\n', m.index)).trim();
      // (the listed snippet that covers this call: a line may hold two)
      const covers = (snippet) => { for (let k = text.indexOf(snippet); k >= 0; k = text.indexOf(snippet, k + 1)) if (k <= m.index && m.index < k + snippet.length) return true; return false; };
      const entry = bounded.find(([file, snippet]) => file === f && covers(snippet));
      if (entry) seen.add(entry); else found.push(`${f}: ${line}`);
    }
  }
  assert.deepEqual(found, [], 'a spread into a call\'s arguments over a list that can grow with the grid: write it as a loop (or list it here, with its bound)');
  assert.deepEqual(bounded.filter((e) => !seen.has(e)).map(([file, snippet]) => `${file}: ${snippet}`), [], 'listed as bounded but no longer there: drop it from the list');
});

test('an input\'s constant written in place after compile tells the assembly, whose copy it reads (inputConstantsChanged)', async () => {
  // (assemble.js keeps the inputs' constants in a typed array per layout, read at every evaluation:
  // a write to x.constant that doesn't call inputConstantsChanged leaves every evaluation after it on
  // the old value, silently. layout.js builds the inputs, before any kernel; steady.js's charge
  // homotopy is the one writer after compile. A new writer goes through inputConstantsChanged, on the
  // same line, or this fails.)
  const { readdirSync, readFileSync } = await import('node:fs');
  const dir = new URL('../src/', import.meta.url), found = [];
  for (const f of [...readdirSync(dir).filter((f) => f.endsWith('.js')), ...readdirSync(new URL('kernels/', dir)).map((f) => `kernels/${f}`)]) {
    if (f === 'layout.js') continue;
    readFileSync(new URL(f, dir), 'utf8').split('\n').forEach((line, k) => {
      if (/\.constant\s*([-+*/]?=)(?!=)/.test(line) && !/inputConstantsChanged\(/.test(line) && !/K\.constant\[i\] = K\.input\[i\]\.constant/.test(line)) found.push(`${f}:${k + 1}: ${line.trim()}`);
    });
  }
  assert.deepEqual(found, [], 'an input\'s constant written without inputConstantsChanged(model) on the same line');
});
