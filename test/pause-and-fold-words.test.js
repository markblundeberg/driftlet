// Words the public oracle found wrong, not answers (its "Lower" list). 1.x's maxSteps paused a run (advance:
// ok, not done, the state kept; branch: the trace so far); 2.0's numerics.maxAttempts and numerics.maxSteps
// are caps that refuse, and 79 + 16 roots met the difference through the documented rename. A page that
// framed a run by steps frames it by budgetMs in 2.0, and the refusals and the migration rows say so. And a
// diode branched in its current from I = 0 was refused "at a fold", where its dI/dV = J_s/V_T is tiny, not
// zero (15 roots): the refusal stands, its words now say what the tangent shows, its dI/dV checked here
// against the device's own conductance by two solves.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve } from '../src/steady.js';
import { branch } from '../src/branch.js';
import { advance } from '../src/advance.js';
import { solution } from '../src/readout.js';
import * as fx from './slice-fixtures.js';

const drive = (def, side, c) => ({ ...def, contacts: { ...def.contacts, [side]: { ...def.contacts[side], V: undefined, ...c } } });

test('a diode branched in its current from I = 0 past its saturation is refused, said by its dI/dV (tiny, not zero), not as a fold', () => {
  const m = compile(drive(fx.diode(), 'left', { I: 0 })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const r = branch(m, s.state, { terminal: 'left', to: -1e8 });
  assert.equal(r.ok, false);
  assert.doesNotMatch(r.reason, /the start is at a fold/);
  const said = /dI\/dV (-?[\d.e+-]+) A\/\(m²·V\) there/.exec(r.reason);
  assert.ok(said, r.reason);
  assert.match(r.reason, /nearly vertical in V there/);
  assert.match(r.reason, /Trace it in the voltage instead/);
  // the second route: the diode's conductance at 0 V by two solves 0.1 mV either side
  const mv = compile(fx.diode()), at = (V) => solution(mv, solve(mv, null, { V: { left: V } }).state).terminals.left.current;
  const g = (at(1e-4) - at(-1e-4)) / 2e-4;
  assert.ok(g > 0 && g < 1e-3, `the conductance ${g} A/(m²·V): tiny`);
  assert.ok(Math.abs(Math.abs(+said[1]) / g - 1) < 1e-2, `the refusal's dI/dV ${said[1]} against ${g} from two solves`);
});

test('a run capped by steps says where 1.x\'s pause went: advance\'s step budget and branch\'s maxSteps name budgetMs', () => {
  const m = compile(fx.diode()), s = solve(m, null).state;
  const a = advance(m, s, { V: { left: 0.4 } }, { t1: 1, maxAttempts: 3 });
  assert.equal(a.ok, false);
  assert.match(a.reason, /numerics\.maxAttempts/);
  assert.match(a.reason, /as 1\.x's maxSteps paused one, is budgetMs's \(ok, done: false\)/);
  const b = branch(m, s, { terminal: 'left', to: 0.5, maxSteps: 2 });
  assert.equal(b.ok, false);
  assert.match(b.reason, /maxSteps \(2\) reached at .* V \(numerics\.maxSteps, a cap that refuses: a trace stopped partway with its points kept is budgetMs's/);
});
