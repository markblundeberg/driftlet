// bench/carry.js judges the carry; these judge it: a fault planted in each place it could look away.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { runCase, judgedOf, beside } from '../bench/carry.js';

// compile, but the nth device it makes, and every device edited from it, refuses to step on from a carried state
const balking = (nth) => {
  let made = 0;
  const wrap = (dev, balks) => new Proxy(dev, { get: (t, key) => (key === 'edit' ? (...a) => wrap(t.edit(...a), balks) : key === 'advance' && balks ? (o) => (o.from.state.status === 'carried' ? { ok: false, reason: 'planted' } : t.advance(o)) : typeof t[key] === 'function' ? t[key].bind(t) : t[key]) });
  return (def) => wrap(compile(def), ++made === nth);
};

test('a step on that refuses fails, whichever way of saying the edit it came from', () => {
  const { state: { status } } = (() => { const d = compile(structuredClone(plain)); return d.edit({ 'regions/r/length': 1.1e-6 }).carry(d.solve()); })();
  assert.equal(status, 'carried', 'what the planted refusal goes by');
  const as = (c) => runCase(c, 'salt', 0).relations.lists;
  assert.equal(as(compile), 'ok');
  for (const [nth, says] of [[1, /said this way: planted/], [2, /said the other way: planted/]]) { const v = as(balking(nth)); assert.equal(v.gap, Infinity, JSON.stringify(v)); assert.match(v.what, says); }
});
const plain = { T: 300, species: [{ name: 'A', z: 0 }], materials: { m: { epsr: 10, species: { A: { D: 1e-9, mu0: 0, cRef: 1 } } } }, regions: [{ name: 'r', material: 'm', length: 1e-6, c0: { A: 1 } }], contacts: { left: { V: 0, species: { A: 'blocked' } }, right: { V: 0, species: { A: 'blocked' } } } };

test('beside a summary: a comparison no longer made, or only said or refused now, is lost; a failure that is gone is not mended', () => {
  const run = (a, b, c, d) => [a, b, c, d].map((v, k) => ({ family: 'salt', k, relations: v === null ? {} : { 'cold: A + B': v } })), far = (gap) => ({ gap, what: '' });
  const fails = (rs) => rs.flatMap(({ family, k, relations }) => Object.entries(relations).filter(([, v]) => v.gap).map(([name, v]) => ({ id: `${family} ${k} · ${name}`, ...v })));
  const was = run('ok', 'ok', 'said', far(0.1)), saved = { judged: judgedOf(was), failures: Object.fromEntries(fails(was).map((f) => [f.id, f.gap])) }, against = (...v) => { const rs = run(...v), r = beside(saved, judgedOf(rs), fails(rs)); return [r.lost.length, r.fresh.length, r.worse.length, r.mended.length]; };
  assert.deepEqual(saved.judged, { 'salt · cold: A + B': 'oosx' });
  assert.deepEqual(against('ok', 'ok', 'said', far(0.1)), [0, 0, 0, 0]);
  assert.deepEqual(against('ok', null, 'said', far(0.1)), [1, 0, 0, 0], 'skipped');
  assert.deepEqual(against('refused', 'said', 'ok', far(0.1)), [2, 0, 0, 0], 'refused both ways, and only said');
  assert.deepEqual(against('ok', 'ok', 'said', null), [1, 0, 0, 0], 'a failure gone with its comparison');
  assert.deepEqual(against('ok', 'ok', 'said', 'ok'), [0, 0, 0, 1], 'mended');
  assert.deepEqual(against('ok', far(1), 'said', far(0.4)), [0, 1, 1, 0], 'fresh, and worse');
});
