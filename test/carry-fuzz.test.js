// A fixed few of bench/carry.js's random devices, each judged as `npm run carry` judges it: the same device and edit said another way gives the
// same state. (One for each kind of fault the whole of it has found, by the name of what it found it in.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { compile } from '../src/index.js';
import { runCase, gap } from '../bench/carry.js';

const known = new Set(Object.keys(JSON.parse(readFileSync(new URL('../bench/carry.json', import.meta.url), 'utf8')).failures));
for (const [what, cases] of Object.entries({
  'a film graded with its background, lengthened': [['salt', 45], ['cell', 72]],
  'an open bath edited, its ions listed either way, written by its composition or its links': [['bath', 64], ['bath', 31]],
  'a background that can\'t move, or the same charge fixed': [['salt', 22], ['salt', 30]],
  'isomers and bound pairs at rest, lengthened': [['pool', 8], ['pool', 62], ['pool', 135]],
  'a boundary moved between two mixed regions': [['pool', 94]],
  'a temperature, a cross-section, and either with another edit': [['bath', 47], ['pool', 38]],
  'a membrane edited, its leak nothing or a wall': [['membrane', 27], ['membrane', 73]],
  'a junction\'s doping and length': [['semi', 21]],
})) test(`the same thing said another way: ${what}`, () => {
  for (const [family, k] of cases) {
    const { skipped, relations } = runCase(compile, family, k);
    assert.ok(!skipped, `${family} ${k}: ${skipped}`);
    assert.ok(Object.keys(relations).length >= 6, `${family} ${k}: ${Object.keys(relations).length} relations judged`);
    for (const [name, v] of Object.entries(relations)) if (typeof v !== 'string' && !known.has(`${family} ${k} · ${name}`)) assert.fail(`${family} ${k}, ${name}: ${v.gap}: ${v.what}`);
  }
});

test('the judge sees: two results a thousandth apart in one node, or a millivolt, are that far apart', () => {
  const at = (c, V) => ({ x: [0, 1, 2], c: { A: [1, c, 1] }, terminals: { right: { V } } });
  assert.ok(Math.abs(gap(at(1, 0), at(1.001, 0)).gap - 1e-3 / 1.001) < 1e-12); assert.ok(Math.abs(gap(at(1, 0), at(1, 1e-3)).gap - 0.04) < 1e-12); assert.equal(gap(at(1, 0), at(1, 0)).gap, 0);
});
