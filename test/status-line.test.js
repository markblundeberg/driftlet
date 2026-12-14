// statusLine (src/status-line.js): the one line a page shows of a result, of live's info, or of an error; '' where nothing is wrong.
// Held to the words every page text is (page-words.js), and the author's fix to the console, once a code.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
import { ohmic, semiconductor, perovskiteCell, live, check, statusLine } from '../src/kit.js';
import { problems } from './page-words.js';

const diode = (donors = 1e17) => ({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(donors) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 1e-9, hmax: 20e-9 } });
// what the console is told while f runs
function heard(f) {
  const kept = { warn: console.warn, error: console.error }, said = [];
  console.warn = (...a) => said.push(['warn', a.join(' ')]); console.error = (...a) => said.push(['error', a.join(' ')]);
  try { return { value: f(), said }; } finally { Object.assign(console, kept); }
}

test('nothing where nothing is wrong, and nothing of a note', () => {
  const dev = compile(diode()), r = dev.solve(), frame = dev.advance({ from: r, by: 1e-9, V: { right: 0.3 }, budgetMs: 0 });
  assert.equal(statusLine(r), '');
  assert.deepEqual(frame.warnings.map((w) => [w.code, w.note]), [['advance.budget', true]]);
  assert.equal(statusLine(frame), ''); assert.equal(statusLine(null, undefined, r, frame), '');
  const slight = compile(diode(1e19)).solve(); // (3 mV on an axis of a volt)
  assert.deepEqual(slight.warnings.map((w) => [w.code, w.note]), [['statistics.degenerate', true]]);
  assert.equal(statusLine(slight), '');
});

test('what can\'t be trusted, in a learner\'s words, its fix to the console, once', () => {
  const r = compile(diode(1e20)).solve(), w = r.warnings.reduce((a, b) => (b.severity > a.severity ? b : a)), { value, said } = heard(() => [statusLine(r), statusLine(r)]);
  assert.deepEqual([...new Set(r.warnings.filter((x) => !x.note).map((x) => x.code))], ['statistics.degenerate']);
  assert.ok(value[0].startsWith(w.message) && value[0] === value[1], value[0]);
  assert.deepEqual(problems(w), []);
  assert.equal(said.length, 1); assert.ok(said[0][1].includes(w.fix) && said[0][1].includes(w.detail));
});

test('one line for several of a code: the most severe, and how many more', () => {
  const r = { ok: true, warnings: [0.02, 0.05, 0.03].map((severity) => ({ code: 'grid.test', message: `It is ${100 * severity}% off.`, fix: 'x: 1.', detail: 'd', severity })).concat({ code: 'grid.quiet', note: true, message: 'Quiet.', detail: 'd' }, { code: 'cold.test', message: 'It is cold. (cold.test)', detail: 'd' }) };
  assert.equal(heard(() => statusLine(r)).value, 'It is 5% off. (grid.test) And 2 more like it. · It is cold. (cold.test)');
  assert.equal(heard(() => statusLine(r, r)).value, 'It is 5% off. (grid.test) And 2 more like it. · It is cold. (cold.test)');
});

test('a failure\'s reason, by its result, by live\'s info and by the error a page threw of it; any other error is the page\'s own', async () => {
  const dev = compile(diode()), bad = dev.solve({ from: dev.solve(), I: { right: -1 } });
  assert.equal(bad.ok, false); assert.equal(bad.code, 'solve.not-found');
  const { value, said } = heard(() => [bad, new Error(bad.reason)].map((x) => statusLine(x)));
  assert.deepEqual(value, [bad.reason, bad.reason]);
  assert.match(bad.reason, / \(solve\.not-found\)$/);
  assert.deepEqual(said.map(([how, text]) => [how, text.includes(bad.fix)]), [['warn', true]]);
  const seen = [], lv = live(diode(), { onresult: (r, info) => seen.push(heard(() => statusLine(info)).value) });
  await lv.ready; await lv.set({ I: { right: -1 } }); await lv.set({ V: { top: 1 } }); const back = await lv.set({ V: { right: 0.3 } });
  lv.close();
  assert.equal(seen[0], ''); assert.match(seen[1], /^driftlet couldn't find a steady state .*\(solve\.not-found\)$/);
  assert.match(seen[2], /^A mistake in this page, not in the device: live\.set: V\.top: no terminal/);
  assert.equal(back.info.failed, false); assert.equal(seen[3], '');
  const wrong = heard(() => { try { compile({ ...diode(), T: undefined }); } catch (e) { return statusLine(e); } });
  assert.match(wrong.value, /^A mistake in this page, not in the device: .*\bT\b/); assert.equal(wrong.said[0][0], 'error');
});

test('info.fix and r.fix are the same author\'s text', async () => {
  const lv = live(diode()); await lv.ready;
  const { info } = await lv.set({ I: { right: -1 } }); lv.close();
  assert.ok(info.failed && typeof info.fix === 'string' && info.reason.endsWith(`(${info.code})`));
});

test('what isn\'t a result is refused by name', () => {
  for (const x of [1, 'r', [1], { warnings: ['x'] }, {}, { ok: true }, { ok: false }, { verdict: 'stable' }]) assert.throws(() => statusLine(x), (e) => e.name === 'KitError' && /statusLine takes results/.test(e.message), JSON.stringify(x));
  // (a check, whose ok and text are its own, passing or not)
  const r = compile(diode()).solve();
  for (const report of [check(r, { refine: false }), { ...check(r, { refine: false }), ok: false }]) assert.throws(() => statusLine(report), (e) => e.name === 'KitError' && /check\(r\)\.text/.test(e.message));
  assert.equal(statusLine(r), '');
  // (a result's warnings kept without it, as a sweep posted from a Worker keeps them)
  assert.equal(statusLine({ warnings: r.warnings }), '');
  assert.equal(statusLine({ reason: undefined, warnings: [] }), '');
  assert.equal(heard(() => statusLine({ reason: 'The H+ runs out. (limit.depleted)', warnings: [] })).value, 'The H+ runs out. (limit.depleted)');
  assert.equal(heard(() => statusLine({ warnings: [{ code: 'a.b', severity: 2, message: 'It reads low.' }] })).value, 'It reads low. (a.b)');
});

test('a first solve on a coarse grid: the reading, its size, and the way to the remedy', () => {
  const { grid, ...def } = perovskiteCell(), r = compile({ ...def, regions: def.regions.map(({ grid: g, ...q }) => q) }).solve(), line = heard(() => statusLine(r)).value;
  assert.match(line, /contact's current reads about 4\.\d% too small.*: the grid this was calculated on is too coarse at .*\. \(grid\.error\)$/);
  assert.match(r.warnings[0].fix, /^Use dev\.regrid\(warning\.regrid\), or in region '/);
});
