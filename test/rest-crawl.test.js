// A device at rest after a disturbance costs nothing more: the steps grow, and the call isn't run again for
// an error judged against an amount that rest itself brings to 0. A diffuse layer's excess is such an amount,
// of either sign and 0 on an uncharged plane: judged against rtol of itself, a membrane between analytic
// layers let go of a pulse read its Γ's error millions of times over its scale, and ran the second again
// twice at a thousandth of rtol, 36,000 steps where resolved layers take 75, or refused for want of steps.
// - the steps to rest, and to a million times the slowest relaxation, at rtol 1e-3 and 1e-5;
// - what the layers hold is still right: on the way down, after a step of 10 µV to 0.3 V, each ion's excess
//   and the current against a reference a hundred times tighter, through a charge that changes sign.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { aqueous, bath } from '../src/kit.js';

const salt = { 'Cu2+': 10, 'Na+': 10, 'Cl-': 30 };
const membrane = (C = 0.01) => compile({
  T: 298.15, library: [aqueous(Object.keys(salt), { epsr: 0 })],
  regions: [{ name: 'in', material: 'water', length: 1e-6, c0: salt }, { name: 'out', material: 'water', length: 1e-6, c0: salt }],
  interfaces: { 'in|out': { capacitance: { C }, diffuse: { epsr: 78.3 }, species: Object.fromEntries(Object.keys(salt).map((s) => [s, 'blocked'])) } },
  contacts: { left: bath(salt, { reference: 'Cl-', V: 0 }), right: bath(salt, { reference: 'Cl-', V: 0 }) },
  grid: { hmin: 1e-7, hmax: 2e-7 },
});
const RT_F = 8.314462618 * 298.15 / 96485.33212;

for (const [rtol, most] of [[1e-3, 1500], [1e-5, 12000]]) {
  test(`a membrane let go of a pulse, its analytic layers uncharged again, rests a million relaxations in under ${most} steps at rtol ${rtol}`, () => {
    const dev = membrane(), on = dev.advance({ from: dev.solve(), by: 2e-4, V: { right: 0.3 }, rtol });
    assert.ok(on.ok, on.reason);
    // (nearly all of them follow the current down its RC decay, √(1/rtol) of them an e-fold; none is at rest.
    // Its slowest relaxation, the salt's across a region: 4L²/(π²D) ≈ 0.6 ms)
    const off = dev.advance({ from: on, by: 600, V: { right: 0 }, rtol });
    assert.ok(off.ok, off.reason);
    const { stateRerun, accepted } = off.diagnostics;
    assert.equal(stateRerun, undefined, `run again: ${stateRerun?.why}`);
    assert.ok(accepted < most, `${accepted} steps`);
    assert.deepEqual(off.warnings.filter((w) => w.code.startsWith('advance.')), []);
    for (const side of ['left', 'right']) assert.ok(Math.abs(off.interfaces['in|out'].diffuse[side].psi) < 1e-9, 'uncharged');
  });
}

test("each ion's excess and the current are still a tighter run's, from 10 µV to 0.3 V and through a change of sign", () => {
  const stiff = membrane(1), thin = membrane(), rest = stiff.solve();
  const runs = [1e-5, 1e-3, 0.3].map((V) => [`${V} V, charging`, stiff, rest, V, 3e-6]);
  // (0.3 V reversed: read as the plane's charge passes through zero, where rtol of it is nothing)
  runs.push(['0.3 V reversed', thin, thin.advance({ from: thin.solve(), by: 2e-5, V: { right: 0.3 }, rtol: 1e-5 }), -0.3, 3.5e-8]);
  for (const [what, dev, from, V, by] of runs) {
    const go = (rtol) => { const r = dev.advance({ from, by, V: { right: V }, rtol, numerics: { maxAttempts: 1e5 } }); assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
    const r = go(1e-3), ref = go(1e-5), I = r.terminals.right.current, I0 = ref.terminals.right.current;
    assert.ok(Math.abs(I - I0) <= 3 * (1e-3 * Math.abs(I0) + 1e-10), `${what}: I ${I} against ${I0}`);
    for (const side of ['left', 'right']) {
      const a = r.interfaces['in|out'].diffuse[side], b = ref.interfaces['in|out'].diffuse[side];
      assert.ok(Math.abs(a.psi - b.psi) <= 3e-3 * RT_F, `${what}: ψ ${a.psi} against ${b.psi}`);
      // (rtol of the charge, or what rtol·RT/F of drop moves it by: ε/λ_D at least, 0.46 F/m² in this salt)
      assert.ok(Math.abs(a.charge - b.charge) <= 3e-3 * Math.max(Math.abs(b.charge), 0.46 * RT_F), `${what}: the layer's charge ${a.charge} against ${b.charge}`);
      if (from !== rest) assert.ok(Math.abs(b.charge) < 0.1 * Math.abs(from.interfaces['in|out'].diffuse[side].charge), `${what}: ${b.charge} is near zero`);
    }
  }
});
