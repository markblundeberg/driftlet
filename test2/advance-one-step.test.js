// A call of one step, and the call after it (the first frame of a budget's chain is one step; so is
// advance({ by: h, numerics: { initialStep: h } })).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { saltDef, saltTau as tau } from './api-fixtures.js';

test('a call of one step carries a history the next call takes (its Milne chain has no oldest sample yet)', () => {
  // (the first frame of a budget's chain is one step; so is advance({ by: h, numerics: { initialStep: h } }).
  // Its chain, depth 1, saved no sample before its previous, and the next call refused it: "invalid
  // transient history (its Milne chain, state.history.milne)")
  const dev = compile(saltDef()), h = tau / 1000;
  for (const promise of [true, false]) {
    const one = dev.advance({ by: h, promise, numerics: { initialStep: h } });
    assert.equal(one.ok && one.diagnostics.accepted === 1, true, one.reason);
    const next = dev.advance({ from: one, by: 10 * h, promise });
    assert.equal(next.ok, true, `promise ${promise}: ${next.reason}`);
    const straight = dev.advance({ by: 11 * h, promise });
    assert.ok(Math.abs(next.c['K+'].at(-1) / straight.c['K+'].at(-1) - 1) < 1e-4, `${next.c['K+'].at(-1)} against ${straight.c['K+'].at(-1)}`);
  }
});
