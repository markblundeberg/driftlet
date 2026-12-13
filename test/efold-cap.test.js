// The e-fold cap a rerun sets (src/advance.js, "the rerun") goes on with its state, so that frame after frame
// down a decay doesn't run over and rerun; but it holds no current whose decay is over by the time it's read.
// Held there too, a call that ran on to rest took every one of the decay's e-folds at the cap's steps, 2 to 7
// times as many, for a current that was nothing at its end.
// - a salt cell switched on, read mid-decay and rerun: frames of that decay, and of the next once the drive is
//   let go, stay capped with no rerun of their own; a call on to rest, held or let go, isn't held to the cap;
// - each frame's current, and one's read a little short of the floor, against a run 10 times tighter.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { families, rng, hash } from '../bench/families.js';

// (bench's cell 2: 18.5 mM H⁺ and OH⁻ between a Stern plate and a bath, 222 µm; its current's e-fold time)
const { def, plan } = families.cell(rng(hash('cell') + 2)), tau = 5.6e-5;
const dev = compile(def), rest = dev.solve(), V0 = rest.terminals.right.V, V1 = V0 + plan.step;
const on = (rtol) => dev.advance({ from: rest, by: 8 * tau, V: { right: V1 }, rtol });

test("a rerun's cap goes on through the frames of a decay, and holds no call that runs on to rest", () => {
  const a = on(1e-4);
  assert.ok(a.ok, a.reason);
  assert.ok(a.diagnostics.rerun && a.state.carried.capped, 'read mid-decay, it reran');
  for (const [what, V] of [['held', V1], ['let go', V0]]) {
    const frame = dev.advance({ from: a, by: tau, V: { right: V }, rtol: 1e-4 });
    assert.ok(frame.ok && frame.state.carried.capped && frame.diagnostics.capped > 0 && !frame.diagnostics.rerun, `${what}: a frame, capped, reruns nothing`);
    const on = dev.advance({ from: a, by: 1e6, V: { right: V }, rtol: 1e-4 });
    assert.ok(on.ok && !on.diagnostics.rerun, `${what}: on to rest, with no rerun`);
    // (4,540 steps let go where the cap held them all)
    assert.ok(on.diagnostics.accepted < 2000, `${what}: ${on.diagnostics.accepted} steps to rest`);
    assert.ok(Math.abs(on.terminals.right.current) < 1e-10);
  }
});

test("every frame's current is within its promise down a decay and after letting go, and so is one read deep in it", () => {
  const good = (r, ref, what) => {
    assert.ok(r.ok && ref.ok, `${what}: ${r.reason ?? ref.reason}`);
    const { current, currentResolution } = r.terminals.right, I = ref.terminals.right.current;
    assert.ok(Math.abs(current - I) <= 3 * (1e-3 * Math.abs(I) + 1e-10 + currentResolution), `${what}: ${current} against ${I}`);
    assert.deepEqual(r.warnings.filter((w) => w.code === 'advance.accuracy'), [], what);
  };
  const tight = { rtol: 1e-4, numerics: { maxAttempts: 1e5 } }, a = on(1e-3), b = on(1e-4);
  for (const [what, V] of [['held', V1], ['let go', V0]]) {
    let r = a, ref = b;
    for (let k = 0; k < 6; k++) {
      r = dev.advance({ from: r, by: tau, V: { right: V } });
      ref = dev.advance({ from: ref, by: tau, V: { right: V }, ...tight });
      good(r, ref, `${what}, frame ${k}`);
    }
    good(dev.advance({ from: a, by: 1, V: { right: V } }), dev.advance({ from: b, by: 1, V: { right: V }, ...tight }), `${what}, 1 s on`);
  }
});
