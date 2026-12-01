// The held-current promise at its edges (advance.js's head): the cold review's findings
// (~/.cache/driftlet-claude/2.0/review-advance-promise), each its own case at the fixture's own grid.
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { pore } from './port-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

// F5a. The pore (port-fixtures pore(): ε = 0, three terminals, its own grid of 1e-8 m, 3001 unknowns),
// its electrode stepped from rest, read at 2e-4 s. The carry's back-substitution asked for 1e-13 with no
// floor stalled on the mouth's rows at the first step (residuals at the rounding of their terms), the
// estimate was dropped, the promise skipped, and the port's current came back 3.51e-6 A/m², ok and
// silent, where the truth is 6.68e-6 (the review's three routes: fixed BDF2 at N = 2048–8192,
// 6.6857e-6; fixed BE with Richardson, 6.67e-6 ± 1.5e-7; adaptive with maxStep 2e-7 and 5e-8, 6.6732e-6
// and 6.6928e-6); and for a 0.5 mV step, −3.98e-7 where fixed BDF2 gives +6.65e-7 and +6.71e-7.
test('the pore at its own grid: its port current\'s estimate is kept, the call held to its promise, the right size and sign', () => {
  const m = compile(pore()), s = ran(solve(m, null, {}), 'at rest'), s0 = { ...s.state, time: 0 };
  // (the 0.5 mV step alone: the old answer was −3.98e-7, the wrong sign as well as the size)
  for (const [dV, truth, bar] of [[0.0005, 6.68e-7, 0.03]]) {
    const a = ran(advance(m, s0, { V: { electrode: dV } }, { t1: 2e-4 }), `a ${dV * 1e3} mV step`), y = a.state.terminals.electrode;
    assert.ok(Number.isFinite(y.currentError) && !a.diagnostics.currentPromise.lost, `${dV} V: the estimate kept (${a.diagnostics.currentPromise.lost})`);
    assert.ok(Math.abs(y.current / truth - 1) < bar, `${dV} V: ${y.current} against ${truth}`);
  }
});

// F5a, the rule: a current with no estimate is never passed silently. Lost (here carried in, as a
// chain does once a call has lost it), it refuses under the promise and is a warning under fixed steps.
test('a lost estimate refuses by name under the promise, and is a named warning under fixed steps', () => {
  const m = compile(pore({ grid: { hmin: 2e-7, hmax: 2e-7 } })), s = ran(solve(m, null, {}), 'at rest');
  const lost = { ...s.state, time: 0, carried: { lost: 'the step ending at t=1e-12: its back-substitution stalled' } }, c = { V: { electrode: 0.005 } };
  const r = advance(m, lost, c, { t1: 1e-6 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /port 'electrode'.*: their currents have no error estimate \(carried in: .*stalled\), so the promise on them can't be kept: the state carries the loss on/);
  const f = ran(advance(m, lost, c, { t1: 1e-6, step: 1e-7 }), 'fixed steps');
  const w = f.warnings.find((x) => x.code === 'advance.estimate-lost');
  assert.ok(w && w.terminals.includes('electrode') && /no promise is checked under fixed steps/.test(w.message), JSON.stringify(f.warnings));
});
