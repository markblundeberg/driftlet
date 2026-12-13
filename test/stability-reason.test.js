// A verdict says what it rests on, and an undecided one why. Behind R on bistable's busy branch stability() finds every
// leading mode decaying, but neither a complete count (its bound is the rows with storage, 174; a basis holds at most 128,
// and the finite modes number 130) nor the dissipation form of the device behind R (one direction where the drive's skew
// outweighs the dissipation) shows there is no other: the count at the terminal does. With α at 0.35 the form fails on the
// falling stretch with the terminal held too, so nothing can be counted, and the reason names each thing tried. The facade
// once dropped the reason of an ok result, and a page drew such a branch grey with no word why.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { electrode, electrodeDefinition } from './bistable-fixtures.js';

test('stability: behind R the verdict is the count\'s at the terminal, and says so; held at the same state the form decides it', () => {
  const dev = electrode();
  const top = dev.solve({ V: { left: 0.3 }, R: { left: 0 } });
  assert.ok(top.ok, top.reason);
  const behind = dev.solve({ from: top, V: { left: 0.3 }, R: { left: 0.1 } });
  assert.ok(behind.ok, behind.reason);
  const st = dev.stability({ from: behind });
  assert.deepEqual([st.ok, st.verdict, st.code], [true, 'stable', 'stability.counted']);
  assert.match(st.reason, /^The state is stable: with 'left' held at its voltage every disturbance would die away, and none grows with the resistance there\. \(stability\.counted\)$/);
  assert.match(st.detail, /with 'left' held at its voltage every mode decays \(the dissipation certificate\), and the count of modes that grow behind its resistance is 0/);
  assert.equal(st.window.complete, false, 'the list alone is no count');
  assert.match(st.diagnostics.dissipation.reason, /the dissipation form has 1 direction where the drive's skew outweighs the dissipation/);
  // held at the same state, the form decides it, and says nothing more
  const held = dev.stability({ from: top });
  assert.equal(held.verdict, 'stable');
  assert.equal(held.reason, undefined);
});

test('stability: an undecided verdict keeps its reason (the count incomplete, the dissipation form failed, the count at the terminal too)', () => {
  const def = electrodeDefinition();
  def.interfaces['Hg|stagnant layer'].reactions[0].alpha = 0.35;
  const dev = compile(def), held = dev.solve({ from: dev.solve({ V: { left: 0.4 } }), V: { left: -0.2 } });
  const st = dev.stability({ from: dev.solve({ from: held, V: { left: -0.2 + 0.02 * held.terminals.left.current }, R: { left: 0.02 } }) });
  assert.deepEqual([st.ok, st.verdict, st.code], [true, 'undecided', 'stability.undecided']);
  assert.ok(st.modes.length > 0 && st.modes.every((m) => m.re < -10 * m.error), 'every leading mode decays');
  assert.match(st.detail, /the mode count is incomplete \(\d+ of at most \d+ finite modes verified/);
  assert.match(st.detail, /the dissipation certificate failed: the dissipation form has \d+ directions? where/);
  assert.match(st.detail, /counting what grows at 'left' failed: with it held at its voltage the device isn't shown to settle by itself/);
});
