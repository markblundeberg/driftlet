// A terminal's current read from the state (state-current.js): the discrete Shockley–Ramo reading.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { diode, chargedWell } from './slice-fixtures.js';
import { openBase } from './stability-fixtures.js';
import { stateCurrent } from '../src2/state-current.js';
import { stepEquation } from '../src2/step-equation.js';
import { storagePlan } from '../src2/storage.js';
import { sample } from '../src2/step-newton.js';
import { evaluate } from '../src2/assemble.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

// At a steady state ẋ = 0, so the reading is its supplies' rates alone, steady's own current; and the
// left vector is that of the step's matrix at h = 0 (stateCurrent's refresh), one factorization.
test('at a steady state the state reading is steady\'s current, at both terminals', () => {
  for (const [name, def, c] of [['forward diode', diode({ Va: 0.3 }), { V: { left: 0.3 } }], ['reverse diode', diode({ Va: -1 }), { V: { left: -1 } }],
    ['open base', openBase(), { V: { right: 0.2 } }], ['charged well', chargedWell(12), { V: { right: 0.2 } }]]) {
    const m = compile(def), s = ran(solve(m, null, c), name), want = solution(m, s.state).terminals;
    const eqn = stepEquation(m, m.drive(), storagePlan(m), { rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, balanceTol: 1e-8 }, { conservationError: 0 });
    const sc = stateCurrent(m, eqn), x = sample(m);
    x.u.set(s.state.u); x.uLo.set(s.state.uLo); x.V.set(s.state.driveSample); evaluate(m, x.u, x.uLo, x.V, x.ws);
    assert.ok(sc.refresh(x).ok, `${name}: ${sc.state.why}`);
    const I = sc.read(x, new Float64Array(2));
    m.terminals.forEach((t, k) => assert.ok(Math.abs(I[k] - want[t.name].current) <= 1e-9 * Math.abs(want[t.name].current) + 1e-18, `${name} ${t.name}: ${I[k]} against steady's ${want[t.name].current}`));
  }
});
