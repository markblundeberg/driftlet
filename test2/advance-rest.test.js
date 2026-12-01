// advance.unstable-rest (advance.js, restCheck): local error control holds each step, and a growing mode
// started near its unstable steady state can be stepped over. Near the state the departure's error falls
// under the tolerance, the steps grow past the mode's period, and BDF2 at such steps damps a growing mode
// as it damps a decaying one. Where the steps followed an oscillation into the steady state a call ends
// at, advance asks stability() there and says so by name. The case (the Milne review's M1): the
// Brusselator (instability-fixtures brusselator(b), a = 1: its steady state x* = 1, y* = b, a Hopf at
// b = 2, past it a pair σ ± iω with σ = (b − 2)/2 and ω ≈ 1 rad/s), every X level raised by ln(1 + δ).
import test from 'node:test';
import assert from 'node:assert/strict';
import { advance } from '../src2/advance.js';
import { brusselator } from './instability-fixtures.js';

const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
function started(b, delta) {
  const { m, s } = brusselator(b);
  const L = m.layout, names = m.spec.species.map((q) => q.name);
  const X = [...L.kind.keys()].filter((r) => L.kind[r] === 'level' && names[L.species[r]] === 'X'), mid = X[X.length >> 1];
  const u = Float64Array.from(s.state.u);
  for (const r of X) u[r] += Math.log1p(delta);
  const s0 = { ...s.state, u, time: 0, status: 'start' };
  delete s0.terminals; delete s0.carried; delete s0.history;
  const x0 = Math.exp(s.state.u[mid] + s.state.uLo[mid]);
  return { m, s0, xOf: (st) => Math.exp(st.u[mid] + st.uLo[mid]) / x0 - 1 };
}

// b = 2.1 (σ = 0.05 s⁻¹, period 6.3 s), δ = 1e-4, 500 s: the default came back at the steady state to
// 2e-11 in 179 steps, the longest 165 s, ok, no warning; the truth (fixed-step BDF2 at h = 0.02 s, and
// scipy on the two-variable model) is a cycle from −28% to +45%.
test('the Brusselator past its Hopf, started 1e-4 off its steady state and stepped over at long steps: advance.unstable-rest, with the mode\'s growth and period', () => {
  const { m, s0, xOf } = started(2.1, 1e-4);
  const r = ran(advance(m, s0, {}, { t1: 500 }), 'to 500 s');
  assert.ok(Math.abs(xOf(r.state)) < 1e-6, `held at the steady state: x/x* − 1 = ${xOf(r.state)}`);
  // (the try at κ = 1 stepped over it at once, its 9 turns each about a step apart and none timed: at rest it
  // asked stability() without a period, found the mode, and gave the call to κ = √rtol, which times it)
  assert.ok(r.diagnostics.trial?.kept === false && /without its steps timing an oscillation, at a steady state stability\(\) finds unstable/.test(r.diagnostics.trial.why), JSON.stringify(r.diagnostics.trial));
  const w = r.warnings.find((x) => x.code === 'advance.unstable-rest');
  assert.ok(w, `warned: ${JSON.stringify(r.warnings.map((x) => x.code))}, restCheck ${JSON.stringify(r.diagnostics.restCheck)}`);
  assert.ok(Math.abs(w.growth / 0.05 - 1) < 0.2 && Math.abs(w.period / 6.3 - 1) < 0.1, `growth ${w.growth} s⁻¹, period ${w.period} s`);
  assert.match(w.message, /^the state at t=500 sits at a steady state .* that stability\(\) finds unstable: a mode growing at .* s⁻¹ with period .* s\. .* To follow it: a maxStep under the period/);
  // (and the advice works: a maxStep under it follows the oscillation as it grows)
  const h = (w.period / (2 * Math.PI)) * Math.cbrt((4 * w.growth * w.period) / (2 * Math.PI));
  const kept = ran(advance(m, s0, {}, { t1: 200, maxStep: h / 2 }), 'under the maxStep');
  assert.ok(!kept.warnings.some((x) => x.code === 'advance.unstable-rest'), 'nothing to say where the steps follow it');
});

// b = 2.02 (σ = 0.01 s⁻¹ in the two-variable model, 0.0068 on the device with its W), δ = 1e-3, 1500 s:
// where step doubling keeps the oscillation (−12% … +15%) and Milne's estimate lost it, its longest step
// 506 s; still lost with the review's fixes, and now said, in one call and in chained calls of 100 s.
test('the Brusselator just past its Hopf (b = 2.02), started 1e-3 off: stepped over, and said, in one call or a chain', () => {
  const { m, s0, xOf } = started(2.02, 1e-3);
  const one = ran(advance(m, s0, {}, { t1: 1500 }), 'to 1500 s');
  let st = s0, last;
  for (let k = 1; k <= 15; k++) { last = ran(advance(m, st, {}, { t1: 100 * k }), `to ${100 * k} s`); st = last.state; }
  for (const [what, r] of [['one call', one], ['calls of 100 s', last]]) {
    assert.ok(Math.abs(xOf(r.state)) < 1e-6, `${what}: held at the steady state, ${xOf(r.state)}`);
    const w = r.warnings.find((x) => x.code === 'advance.unstable-rest');
    assert.ok(w && w.growth > 0.004 && w.growth < 0.012 && Math.abs(w.period / 6.3 - 1) < 0.1, `${what}: ${JSON.stringify(w ?? r.diagnostics.restCheck)}`);
  }
});

// The same start below the Hopf (b = 1.9, σ = −0.05 s⁻¹): a damped oscillation into a stable steady
// state, its long steps right; the check runs (stability() undecided there: its count incomplete, its
// dissipation certificate failed) and nothing is said.
test('the Brusselator below its Hopf, the same start: it decays to its steady state, and nothing is said', () => {
  const { m, s0, xOf } = started(1.9, 1e-4);
  const r = ran(advance(m, s0, {}, { t1: 500 }), 'to 500 s');
  assert.ok(Math.abs(xOf(r.state)) < 1e-6, `at the steady state: ${xOf(r.state)}`);
  assert.ok(!r.warnings.some((x) => x.code === 'advance.unstable-rest'), JSON.stringify(r.warnings));
  assert.ok(r.diagnostics.restCheck && r.diagnostics.restCheck.verdict !== 'unstable', JSON.stringify(r.diagnostics.restCheck));
  // (the try at κ = 1 kept: its motion turned 8 times untimed, and the check it asked, with no period, is stability()'s)
  assert.ok(r.diagnostics.trial?.kept === true && r.diagnostics.restCheck.turns >= 3, JSON.stringify({ trial: r.diagnostics.trial, check: r.diagnostics.restCheck }));
});
