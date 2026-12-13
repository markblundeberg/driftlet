// Every constitutive law alone against its textbook formula in a longer arithmetic, at a few hundred of bench/laws.js's random points each (`npm run laws -- --n 100000` is
// the many): its value, its slopes, its inverse, its finite change. And that none is left out: a law added to src/ is drawn there, or named here with why not.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { NAMES, point, sweep } from '../bench/laws.js';

const said = ({ name, bad }) => bad.slice(0, 3).map((b) => `npm run laws -- ${name} --case ${b.k}: ${b.what} ${b.got}, and it is ${b.so}`).join('\n');

for (const name of NAMES) test(`${name}: the formula's value, at random points`, () => {
  const q = sweep(name, 300);
  assert.equal(q.bad.length, 0, said(q));
  assert.ok(q.judged >= 0.5 * (q.judged + q.skipped) && q.judged > 2, `only ${q.judged} judged, ${q.skipped} not`);
});

test('every law of src/ is drawn by bench/laws.js', async () => {
  // (a rate or a charge that is one number times its input has nothing to miss)
  const plain = ['linear', 'constant', 'source'], drawn = new Set(['butler-volmer-drawn', 'marcus-drawn', 'diffuse-excess', 'diffuse-charge']); // ('drawn' and 'layer' ask these by their parameters)
  for (const name of NAMES) for (let k = 0; k < 40; k++) { const law = point(name, k)?.at.law; if (law) drawn.add(law); if (name === 'sg' || !law) break; }
  const missing = [];
  for (const file of ['constitutive', 'statistics', 'adsorption', 'host', 'stefan', 'diffuse', 'draw', 'features', 'operator', 'storage']) {
    for (const v of Object.values(await import(`../src/${file}.js`))) if (typeof v?.value === 'function' && typeof v.name === 'string' && !plain.includes(v.name) && ![...drawn].some((d) => d === v.name || d.endsWith(`-${v.name}`))) missing.push(`${file}.js: ${v.name}`);
  }
  assert.deepEqual(missing, []);
});
