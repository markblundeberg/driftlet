// A run from a solve's steady state with nothing changed starts at the end, where a page meant its c0: said (advance.settled).
// Salt soaking into a clean, 50 mm concrete cover, from a page of 15 Dec 2026, against the half-space's erfc.
import assert from 'node:assert/strict';
import test from 'node:test';
import { compile } from '../src/index.js';
import { aqueous, bath, live, pulse, statusLine } from '../src/kit.js';

const L = 0.05, D = 1e-12, c = 500, day = 86400, salt = (x) => ({ 'Na+': x, 'Cl-': x }), phi = { reference: 'phi', V: 0 };
const lib = aqueous(['Na+', 'Cl-'], { epsr: 0, D: { 'Na+': D, 'Cl-': D } });
const cover = (c0 = salt(1e-3)) => compile({ T: 298.15, library: [lib], regions: [{ name: 'cover', material: 'water', length: L, ...(c0 && { c0 }) }],
  contacts: { left: bath(salt(c), phi), right: bath(salt(1e-3), phi) }, grid: { hmin: 2e-5, hmax: 1e-3 } });
const said = (r) => { assert.ok(r.ok, r.reason); return r.warnings.some((w) => w.code === 'advance.settled'); };
const at = (r, x) => r.c['Cl-'][r.x.findIndex((y) => y >= x)];

test('salt into concrete: from solve() it is already through, and each call of the chain says so; from the c0 it soaks in as erfc', () => {
  const dev = cover(), s = dev.solve();
  assert.equal(said(s), false);
  let r = s;
  for (const t of [day, 10 * day, 100 * day]) { r = dev.advance({ from: r, to: t }); assert.equal(said(r), true, `${t}`); }
  assert.ok(Math.abs(at(r, L / 2) / (c / 2) - 1) < 0.05, 'halfway up in the middle, on day one and on day 100');
  assert.match(statusLine(r), /^Nothing changes in this part of the run: .*\(advance\.settled\)$/);
  let a = dev.advance({ by: 10 * day });
  a = dev.advance({ from: a, to: 100 * day });
  assert.equal(said(a), false);
  const x = a.x[a.x.findIndex((y) => y >= 3e-3)], z = x / (2 * Math.sqrt(D * 100 * day)), erfc = (1 - (2 / Math.sqrt(Math.PI)) * Array.from({ length: 2000 }, (_, k) => Math.exp(-((((k + 0.5) * z) / 2000) ** 2)) * (z / 2000)).reduce((p, q) => p + q, 0));
  assert.ok(Math.abs(at(a, 3e-3) / (c * erfc) - 1) < 5e-3, `${at(a, 3e-3)} against ${c * erfc}`);
});

test('a drive that changes, a wave, an edit, a c0 left out or one at the steady state itself: nothing said', () => {
  const dev = cover(), s = dev.solve();
  assert.equal(said(dev.advance({ from: s, by: day, V: { right: 0.1 } })), false);
  assert.equal(said(dev.advance({ from: s, by: day, V: { right: 0 } })), true, 'the same V, named');
  assert.equal(said(dev.advance({ from: s, by: day, V: { right: pulse({ start: 0, width: 10, amplitude: 0.1 }) } })), false);
  const still = dev.advance({ from: s, by: day }), moved = dev.advance({ from: still, by: day, V: { right: 0.1 } });
  assert.deepEqual([said(moved), said(dev.advance({ from: moved, by: day }))], [false, false]);
  const next = dev.edit({ 'contacts/left/bath/c': salt(100) });
  assert.equal(said(next.advance({ from: next.carry(s.state), by: day })), false);
  const bare = cover(null);
  assert.equal(said(bare.advance({ from: bare.solve(), by: day })), false);
  const line = { x: [0, L], values: [c, 1e-3] }, there = cover({ 'Na+': line, 'Cl-': line });
  assert.equal(said(there.advance({ from: there.solve(), by: day })), false);
});

test('a live run edited says nothing of having settled: it moves', async () => {
  const lv = live(cover().definition), has = (info) => info.warnings?.some((w) => w.code === 'advance.settled') ?? false;
  await lv.ready;
  assert.equal(has((await lv.advance({ by: day })).info), true);
  assert.equal(has((await lv.edit({ 'contacts/left/bath/c': salt(100) })).info), false);
  assert.equal(has((await lv.advance({ by: day })).info), false);
  lv.close();
  assert.throws(() => lv.solve(), /after close\(\)/);
});

test('a start at the baths\' own composition, its zero a trace as theirs is, is no other start', () => {
  const c = { 'Na+': 100, 'K+': 0, 'Cl-': 100 }, dev = compile({ T: 298.15, library: [aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0 })], regions: [{ name: 's', material: 'water', length: 1e-4, c0: c }], contacts: { left: bath(c, phi), right: bath(c, phi) } });
  assert.equal(said(dev.advance({ from: dev.solve(), by: 1 })), false);
  // (and a call that takes no time keeps what the chain is)
  const slab = cover(), none = slab.advance({ from: slab.solve(), by: 0 });
  assert.deepEqual([said(none), said(slab.advance({ from: none, by: day }))], [false, true]);
});
