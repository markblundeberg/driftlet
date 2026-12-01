// An option no verb knows is refused by name, with the nearest spelling (src2/options.js; the
// groundwork review's finding 5: advance(…, { tol: 1e-8 }) ran at the default rtol, 63 steps where
// rtol 1e-8 takes 18,449, and impedance(…, { terminal: 'rigth' }) answered about 'right').
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { branch } from '../src2/branch.js';
import * as fx from './slice-fixtures.js';

test('every verb refuses an option it doesn\'t know, naming it and the nearest spelling, before anything else', () => {
  const m = compile(fx.diode({ Va: 0.3 })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  for (const [r, pattern] of [
    [advance(m, s.state, {}, { t1: 1e-9, tol: 1e-8 }), /^advance: "tol" is not an option: did you mean rtol\? \(advance takes .*rtol/],
    [advance(m, s.state, {}, { t1: 1e-9, dtMax: 1e-10 }), /^advance: "dtMax" is not an option: did you mean maxStep\?/],
    [impedance(m, s.state, { omegas: [1], terminal: 'rigth' }), /^impedance: "terminal" is not an option: did you mean terminals\?/],
    [impedance(m, null, { f: [1e3] }), /^impedance: "f" is not an option: did you mean omegas \(angular, rad\/s: 2πf\)\?/],
    [solve(m, null, {}, { tolerence: 1e-9 }), /^solve: "tolerence" is not an option: did you mean rtol\?/],
    [newton(m, s.state, {}, { maxIter: 3 }), /^newton: "maxIter" is not an option: did you mean maxIterations\?/],
    [stability(m, s.state, { mode: 3 }), /^stability: "mode" is not an option: did you mean modes\?/],
    [branch(m, s.state, { to: 0.4, maxStep: 1 }), /^branch: "maxStep" is not an option: did you mean maxSteps\?/],
    [solve(m, null, {}, { zzz: 1 }), /^solve: "zzz" is not an option \(solve takes /],
  ]) assert.ok(!r.ok && pattern.test(r.reason), r.reason);
  // the options each takes still run
  assert.ok(advance(m, s.state, {}, { t1: 1e-9, rtol: 1e-4, maxStep: 1e-10, record: { every: 5e-10 } }).ok);
  assert.ok(impedance(m, s.state, { omegas: [1], terminals: 'right' }).ok);
  assert.ok(branch(m, s.state, { terminal: 'right', to: 0.32, stability: false }).ok);
});
