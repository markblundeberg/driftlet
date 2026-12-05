// An undecided verdict says why. stability() behind R on bistable's busy branch finds every leading
// mode decaying but certifies neither a complete count nor the dissipation form, so its verdict is
// 'undecided' with ok: true (its leading list is resolved). stability.js names what it tried and why
// each failed; the facade dropped that reason on an ok result, so the page drew the branch grey with
// no word why. Why it can't decide there (measured, 2.0/bistable-src2): the count's bound is the rows
// with storage, 174, and a basis holds at most 128; the finite modes number 130 (a basis of 174, the
// cap lifted, verifies 130 at shifts from 0 to 1e12 s⁻¹; 174 − 130 = 44, the Gauss rows of the ε = 0
// layer, constraints on stored amounts: 42 of them checked exactly to be combinations of storage rows,
// each removing a finite mode), still past 128. And the dissipation form has one direction where the drive's
// skew behind R outweighs the dissipation. Held at the same state (R 0) the form certifies it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { electrode } from './bistable-fixtures.js';

test('stability: an undecided verdict behind R keeps its reason (the count incomplete past the basis, the dissipation form failed)', () => {
  const dev = electrode();
  const top = dev.solve({ V: { left: 0.3 }, R: { left: 0 } });
  assert.ok(top.ok, top.reason);
  const behind = dev.solve({ from: top, V: { left: 0.3 }, R: { left: 0.1 } });
  assert.ok(behind.ok, behind.reason);
  const st = dev.stability({ from: behind });
  assert.equal(st.ok, true);
  assert.equal(st.verdict, 'undecided');
  assert.ok(st.modes.length > 0 && st.modes.every((m) => m.re < -10 * m.error), 'every leading mode decays');
  assert.match(st.reason ?? '', /the mode count is incomplete \(\d+ of at most 174 finite modes verified; counting them all would take a basis that size, past the 128 a search holds\)/);
  assert.match(st.reason, /the dissipation certificate failed: the dissipation form has 1 direction where the drive's skew outweighs the dissipation/);
  // held at the same state, the form decides it, and a decided verdict with a resolved list says nothing more
  const held = dev.stability({ from: top });
  assert.equal(held.verdict, 'stable');
  assert.equal(held.reason, undefined);
});
