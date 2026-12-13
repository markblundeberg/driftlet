// Two growing real modes that meet on the real axis and leave it as a complex pair (or a pair that
// lands on it and splits) trade two modes between branch()'s counts at no event, their sum kept.
// bistable's electrode behind R = 0.05 Ω·m², traced from 0.3 V down to −1.6 V: on the busy branch past
// its Hopf point a growing pair splits into two growing reals before the fold, and on the middle branch
// past the lower fold two growing reals (5.14 and 4.95 s⁻¹) meet and leave as 5.03 ± 0.09i before the
// idle Hopf point. Each was a 'mismatch' (warning branch.mismatch, ok false, its stretch retaken at a
// quarter of the step six times first: 140 points and 5.3 s where 92 and 3.3 s now). And a mark
// stability() can't decide keeps its reason: with α at 0.35 the electrode's falling stretch decays in every
// mode found, and nothing shows there is no other.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { electrode, electrodeDefinition } from './bistable-fixtures.js';
import { accounted } from '../src/branch.js';

test('branch: a pair that splits on the real axis, and two reals that meet and leave it, are no mismatch', () => {
  const dev = electrode();
  let s = dev.solve({ V: { left: 0.3 }, R: { left: 0 } });
  s = dev.solve({ from: s, V: { left: 0.3 }, R: { left: 0.05 } });
  assert.ok(s.ok, s.reason);
  const br = dev.branch({ from: s, terminal: 'left', to: -1.6, numerics: { maxSteps: 800 } });
  assert.ok(br.ok, br.reason);
  assert.deepEqual(br.events.map((e) => e.kind), ['hopf', 'fold', 'fold', 'hopf', 'end']);
  assert.deepEqual(br.warnings.filter((w) => w.code === 'branch.mismatch'), []);
  // both trades happened between decided marks with no event between: pairs → reals, then reals → pairs
  const decided = br.points.map((p, k) => ({ k, m: p.stability })).filter(({ m }) => m && m.growing !== null);
  const trades = [];
  for (let q = 1; q < decided.length; q++) {
    const a = decided[q - 1], b = decided[q];
    const between = br.events.some((e) => e.kind !== 'end' && e.between[0] >= a.k && e.between[1] <= b.k);
    if (!between && a.m.pairs !== b.m.pairs) trades.push(`${a.m.real}+${a.m.pairs}→${b.m.real}+${b.m.pairs}`);
  }
  assert.deepEqual(trades, ['0+2→2+0', '2+0→0+2']);
  assert.ok(br.points.filter((p) => p.growing === 0).every((p) => p.stability.verdict === 'stable'));
});

test('branch: an undecided mark says why', () => {
  const def = electrodeDefinition();
  def.interfaces['Hg|stagnant layer'].reactions[0].alpha = 0.35;
  const dev = compile(def), held = dev.solve({ from: dev.solve({ V: { left: 0.4 } }), V: { left: -0.2 } }), U = -0.2 + 0.02 * held.terminals.left.current;
  const br = dev.branch({ from: dev.solve({ from: held, V: { left: U }, R: { left: 0.02 } }), terminal: 'left', to: U - 0.01 });
  assert.ok(br.ok, br.reason);
  const unsure = br.points.filter((p) => p.stability.growing === 0 && p.stability.verdict === 'undecided');
  assert.ok(unsure.length > 0, br.points.map((p) => p.stability.verdict).join(' '));
  for (const p of unsure) assert.match(p.stability.reason, /the mode count is incomplete .*; the dissipation certificate failed: .*; counting what grows at 'left' failed/);
});

// the accounting itself: a trade keeps the sum, every fold's direction known; folds of unknown
// direction are credited by parity, and never explain a pair, traded or not
test('branch: the accounting takes a trade where the sum is the events\' exactly, and never credits a pair to folds of unknown direction', () => {
  const m = (real, pairs) => ({ real, pairs });
  const fold = (direction) => ({ kind: 'fold', direction, located: true }), hopf = (direction) => ({ kind: 'hopf', direction, located: true });
  assert.equal(accounted(m(0, 2), m(2, 0), []), true, 'a growing pair splits on the axis');
  assert.equal(accounted(m(2, 0), m(0, 2), []), true, 'two growing reals meet and leave it');
  assert.equal(accounted(m(3, 0), m(0, 2), [fold(-1)]), true, 'a trade beside a fold that decays');
  assert.equal(accounted(m(0, 2), m(3, 0), [fold(1)]), true, 'a trade and a fold that grows');
  assert.equal(accounted(m(0, 2), m(2, 0), [fold(1)]), false, 'the sum moved past the fold');
  assert.equal(accounted(m(0, 0), m(0, 2), [fold(0), fold(0)]), false, 'two folds of unknown direction never make a pair');
  assert.equal(accounted(m(0, 0), m(2, 0), [fold(0), fold(0)]), true, 'they make two reals, by parity');
  assert.equal(accounted(m(0, 2), m(2, 0), [fold(0)]), false, 'nor trade beside a fold of unknown direction');
  assert.equal(accounted(m(0, 0), m(0, 2), [hopf(1)]), true, 'a Hopf point');
  assert.equal(accounted(m(0, 0), m(0, 2), [{ ...hopf(1), located: false }]), false, 'unlocated');
  assert.equal(accounted(m(1, 0), m(0, 0), []), false, 'a real mode lost with no fold');
});
