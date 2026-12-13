// What an ok steady solve promises (steady.js's head): every potential within state.errorBound
// (BOUND·stepTol) of the steady state, or diagnostics.unbounded saying why it may not be. Each case
// is one the stop's review found past the old stop (~/.cache/driftlet-claude/2.0/newton-stop-review),
// judged against a truth that shares nothing with the stop: a long hold by advance (an
// integrator), or the resistor-network reference for neutral cells (network.js, no subtraction).
import { draw, truthGap } from './film-stacks.js';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import * as steady from '../src/steady.js';
import { coldStart } from '../src/start.js';
import { advance } from '../src/advance.js';
import { solution } from '../src/readout.js';
import { openBase } from './stability-fixtures.js';
import { networkLevels } from './network.js';
import * as fx from './slice-fixtures.js';

const RT = 8.31446261815324 * fx.T298, stepTol = 1e-8, K = 2;
const held = (mu) => ({ V: 0, phi: 'pinned', zeroCharge: 0, species: { A: { type: 'equilibrium', mu: mu * RT } } });
// film | barrier | film: A held at both ends and present throughout; B and C sealed, H RT up in the
// barrier, which only leaks them (e^−H); A ⇌ B and A ⇌ C at k1 in film 1 and k3 in film 3, B ⇌ C at k2
function nested([H, k1, k2, k3]) {
  const sp = { D: 1e-9, mu0: 0, cRef: 1000 }, up = { ...sp, mu0: H * RT }, full = { epsr: 10, species: { A: sp, B: sp, C: sp } };
  const c0 = { A: 1, B: 0.5, C: 0.5 }, cb = 0.5 * Math.exp(-H);
  return { T: fx.T298, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })),
    materials: { film1: full, barrier: { epsr: 10, species: { A: sp, B: up, C: up } }, film3: full },
    regions: [{ material: 'film1', length: 1e-7, c0 }, { material: 'barrier', length: 1e-7, c0: { A: 1, B: cb, C: cb } }, { material: 'film3', length: 1e-7, c0 }],
    interfaces: Array(2).fill({ dipole: 0 }),
    bulkReactions: [['A = B', k1, k3], ['A = C', k1, k3], ['B = C', k2, k2]].map(([equation, a, b]) => ({ equation, kf: { film1: a, film3: b } })),
    contacts: { left: held(-5), right: held(-7) } };
}
// the largest difference of a potential between two states of one model (RT)
function distance(model, a, b) {
  let d = 0;
  for (let k = 0; k < model.layout.n; k++) {
    if (model.layout.kind[k] === 'phi' || model.layout.kind[k] === 'level') d = Math.max(d, Math.abs((a.u[k] - b.u[k]) + (a.uLo[k] - b.uLo[k])));
  }
  return d;
}
// the largest difference of a level from the network reference (RT)
function fromNetwork(model, state) {
  const ref = networkLevels(model), s = solution(model, state);
  let d = 0;
  for (const [name, levels] of Object.entries(ref)) levels.forEach((v, k) => { if (Number.isFinite(v)) d = Math.max(d, Math.abs(s.mu[name][k] / RT - v)); });
  return d;
}
// the pass mark: within K·stepTol, or a named reason
function passMark(r, d, what) {
  assert.ok(r.ok, `${what}: ${r.reason}`);
  if (typeof r.diagnostics.unbounded === 'string') return;
  assert.ok(d <= K * stepTol, `${what}: ${d.toExponential(3)} RT from the truth, with no reason given (the pass mark ${K * stepTol})`);
  assert.equal(r.state.errorBound, K * stepTol, `${what}: the bound it carries`);
}

test('the open base reverse-biased lands within its bound of a 1e9 s hold, in both tie modes (the stop review\'s −0.1 V and −1 V)', () => {
  // At −0.1 V the last three corrections were 2.24e-8, 3.15e-8, 8.60e-9 (a ratio above one: no
  // estimate, nothing recorded), and the state was 3.13e-8 RT from the hold; at −1 V the ratios
  // 0.33 and 0.46 estimated 5.0e-9 for 1.40e-8. The finish was on plain rows beside an island
  // (the floating base), and one correction on island rows from it is the whole error.
  for (const ties of ['shared', 'multipliers']) {
    const model = compile(openBase(), { ties });
    for (const V of [-0.1, -1]) {
      const c = { V: { left: 0, right: V } }, r = steady.solve(model, null, c);
      assert.ok(r.ok, r.reason);
      const hold = advance(model, { ...r.state, time: 0 }, c, { t1: 1e9 });
      assert.ok(hold.ok, hold.reason);
      passMark(r, distance(model, r.state, hold.state), `${ties}, ${V} V`);
      assert.equal(r.diagnostics.unbounded, undefined, `${ties}, ${V} V: bounded`);
      // (its last correction on rows that see the island: refined for plain rows, or the ramp's own
      // island rows, which a stall on plain rows now takes at once)
      assert.ok(r.diagnostics.finish.rows === 'islands' || /islands/.test(r.diagnostics.refinement?.from), `${ties}, ${V} V: on island rows, or refined for its plain rows`);
    }
  }
});

test('a film behind a barrier: two finishes no tail estimate could judge meet the pass mark against the network reference (the stop review\'s nested cells)', () => {
  // H = 24 (1e-30, 1e-3, 1e-18) shared: answered by the island retry, its last ratios 0.57 and
  // 0.47, its refinement then dropped for its own ratio 0.9987, and the first answer returned ok
  // 4.53e-8 RT off. H = 20 (1e-30, 1e-3, 1e-6) with multipliers: corrections 1.6e-3, 7.4e-6,
  // 6.5e-9, a quadratic finish on plain rows, 1.02e-7 RT off: the correction was short in the
  // level the barrier's leak holds (4e-11 of a film's conductance), which only island rows see.
  for (const ties of ['shared', 'multipliers']) {
    for (const cell of [[24, 1e-30, 1e-3, 1e-18], [20, 1e-30, 1e-3, 1e-6]]) {
      const model = compile(nested(cell), { ties }), r = steady.solve(model, null, {});
      passMark(r, r.ok ? fromNetwork(model, r.state) : NaN, `${ties} ${cell}`);
      assert.equal(r.diagnostics.unbounded, undefined, `${ties} ${cell}: bounded`);
    }
  }
});

test('newton alone doesn\'t refine: a blind finish says so and promises nothing, and bounded() refines it', () => {
  // an H = 20 cell with multipliers by newton from the cold start (solve's own first route there).
  // Where a blind finish lands is rounding's: the laws' backward form below a = 0 (cbaaee6) moved
  // (1e-3, 1e-6)'s from 1.0e-7 to 3.6e-11 off, so the witness is (1e-4, 1e-7), 2.4e-7 off (of 75
  // cells in H 16…24, k2 1e-4…1e-2, k3 1e-7…1e-5, four land past 5e-8 now, bounded to 2e-15)
  const model = compile(nested([20, 1e-30, 1e-4, 1e-7]), { ties: 'multipliers' });
  const r = steady.newton(model, coldStart(model, Float64Array.from(model.terminals, (t) => t.V / model.VT)), {});
  assert.ok(r.ok, r.reason);
  assert.match(r.diagnostics.unbounded, /islands .* plain rows/);
  assert.equal(r.state.errorBound, undefined);
  assert.ok(fromNetwork(model, r.state) > 5e-8, 'the state it says it can\'t bound is off');
  const b = steady.bounded(model, r, {});
  passMark(b, fromNetwork(model, b.state), 'bounded');
  assert.equal(b.diagnostics.unbounded, undefined);
  assert.equal(b.diagnostics.refinement.lastCorrection, r.diagnostics.lastCorrection, 'the first finish, kept under refinement');
  assert.notEqual(b.diagnostics.identities, r.diagnostics.identities, 'the identities judged at the state returned');
});

test('a film only slow reactions feed behind a 60 RT barrier: solved for, and its bound kept, on either ties', () => {
  // H = 60 (1e-18, 1, 1): on its rows alone film 1's B and C stay at the cold start's −5 RT (about −5.16 steady)
  for (const ties of ['shared', 'multipliers']) {
    const model = compile(nested([60, 1e-18, 1, 1]), { ties }), r = steady.solve(model, null, {});
    passMark(r, fromNetwork(model, r.state), ties);
    assert.equal(r.state.errorBound, K * stepTol, ties);
    assert.equal(r.diagnostics.slowParts, 1, ties);
  }
});

test('a refinement that refuses leaves its reason on the first state, which promises nothing', () => {
  // (stacks of films whose states have islands Newton can stall on; on which of them it does turns on the last digits)
  let refused = 0;
  for (const seed of [281, 752, 1469, 732]) {
    const { def, info } = draw(seed), model = compile(def), r = steady.solve(model, null, {});
    assert.ok(r.ok, r.reason);
    assert.ok(truthGap(model, r.state, def, info).worst < 1e-6, `${seed}`);
    if (!r.diagnostics.refinement?.refused) continue;
    refused++;
    assert.match(r.diagnostics.unbounded, /islands .* plain rows.*; and Newton from it on island rows refused: /);
    assert.equal(r.state.errorBound, undefined);
  }
  assert.ok(refused > 0, 'one of them refuses');
});

test('the open base\'s cold solve takes island rows at its ramp\'s first stall: a fifth of the work, the same certified state', async () => {
  // Before: 1033 factorizations, 980 of them the ramp on plain rows crawling between 53 and 55.4%
  // of the drive (29 steps, accepted ones at up to 151 iterations) until its step fell below 1e-4;
  // then the island rows took the last 45% in 21. Truth: the same drive reached by another route,
  // warm from the state at 0.21 V (the 1e9 s hold forward runs out of steps).
  const { operatorWork, resetOperatorWork } = await import('../src/operator.js');
  const model = compile(openBase()), c = { V: { left: 0, right: 0.2 } };
  resetOperatorWork();
  const r = steady.solve(model, null, c);
  assert.ok(r.ok, r.reason);
  assert.ok(operatorWork.factorizations < 400, `${operatorWork.factorizations} factorizations (1033 before)`);
  assert.ok(r.diagnostics.ramp <= 10, `${r.diagnostics.ramp} ramp steps (32 before)`);
  assert.equal(r.state.errorBound, K * stepTol, 'its bound kept');
  const there = steady.solve(model, null, { V: { left: 0, right: 0.21 } });
  assert.ok(there.ok, there.reason);
  const back = steady.solve(model, there.state, c);
  assert.ok(back.ok, back.reason);
  assert.ok(distance(model, r.state, back.state) <= 2 * K * stepTol, `${distance(model, r.state, back.state)} RT from the warm route's`);
});
