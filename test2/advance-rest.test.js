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
  const rows = (n) => [...L.kind.keys()].filter((r) => L.kind[r] === 'level' && names[L.species[r]] === n);
  const X = rows('X'), mid = X[X.length >> 1], Y = rows('Y'), midY = Y[Y.length >> 1];
  const u = Float64Array.from(s.state.u);
  for (const r of X) u[r] += Math.log1p(delta);
  const s0 = { ...s.state, u, time: 0, status: 'start' };
  delete s0.terminals; delete s0.carried; delete s0.history;
  const x0 = Math.exp(s.state.u[mid] + s.state.uLo[mid]);
  // (and the mid node's X and Y levels from the steady state's, ln(x/x*) and ln(y/y*))
  const lv = (st, r) => st.u[r] + st.uLo[r];
  return { m, s0, xOf: (st) => Math.exp(st.u[mid] + st.uLo[mid]) / x0 - 1, lnOf: (st) => [lv(st, mid) - lv(s.state, mid), lv(st, midY) - lv(s.state, midY)] };
}

// b = 2.1 (σ = 0.05 s⁻¹, period 6.3 s), δ = 1e-4, 500 s: the default came back at the steady state to
// 2e-11 in 179 steps, the longest 165 s, ok, no warning; the truth (fixed-step BDF2 at h = 0.02 s, and
// scipy on the two-variable model) is a cycle from −28% to +45%.
test('the Brusselator past its Hopf, started 1e-4 off its steady state and stepped over at long steps: advance.unstable-rest, with the mode\'s growth and period', () => {
  const { m, s0, xOf } = started(2.1, 1e-4);
  const r = ran(advance(m, s0, {}, { t1: 500 }), 'to 500 s');
  assert.ok(Math.abs(xOf(r.state)) < 1e-6, `held at the steady state: x/x* − 1 = ${xOf(r.state)}`);
  // (κ = √rtol's steps time the oscillation's turns before they outgrow it; restCheck asks stability() at rest)
  assert.ok(r.diagnostics.restCheck?.period > 0, JSON.stringify(r.diagnostics.restCheck));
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
// 506 s; still lost with the review's fixes, and said, in one call. In chained calls of 100 s the state's
// carried error sees the steps damping it: unjudged, the first five calls ended 4–15× its scale and the
// chain came to rest by 700 s, said as the one call is. Judged (advance.js's head), every call reruns at a
// tighter rtol (from the third on its own error, what it carried in being past 3×: before that, only the
// first two did, and the chain's cycle came out at 0.83 of the reference's) and the chain follows the cycle
// as it grows, its phase past the promise from the second call on and said (advance.state-error).
// Against a reference, the same chain at rtol 1e-6 (2.0/promise-followup: 1.6 million steps, its own phase
// error ~1e-3 of the default's): ln(x/x*) and ln(y/y*) at the mid node at each call's end. Each call is warned
// where its state is past its promise and not where it isn't, within the estimate's own factor (a warned
// call at least 1.5× its scale off, an unwarned one under 6×; the review-dec3b F6: "at least 12 of 15 warn"
// pinned the warning in place: calls 2–15 warned, 2.9–153× off, call 1 not, 1.28×); and the chain's cycle has
// grown as the reference's has, its largest |x/x* − 1| over the last eight call ends within 0.6–1.25 of the
// reference's (0.98: 0.142 against 0.145; at rest, 0).
const REF_202 = [[-0.0009767128684901487, 0.001784042321585133], [-0.0054894820870512884, 0.0029613812835904696], [-0.005396651021688985, -0.00198988267249689],
  [0.012304579458498353, -0.01501968257779751], [0.04034088101136773, -0.016847494853458045], [0.013180257903246633, 0.028076543325859404], [-0.08599729341809348, 0.06834596945961735],
  [-0.10757086638938414, 0.020244213523142207], [0.01338677337285546, -0.07496175782344494], [0.13506999161485625, -0.08884981136367287], [0.06020535635978678, 0.028975814064789773],
  [-0.08985079534054842, 0.08862539266934988], [-0.1273712640292957, 0.03998735523117958], [-0.018300651964843456, -0.059241937223397656], [0.1243788524258456, -0.1000417403975824]];
test('the Brusselator just past its Hopf (b = 2.02), started 1e-3 off: stepped over in one call, and said; in calls of 100 s, judged, the chain follows the cycle', () => {
  const { m, s0, xOf, lnOf } = started(2.02, 1e-3);
  const one = ran(advance(m, s0, {}, { t1: 1500 }), 'to 1500 s');
  assert.ok(Math.abs(xOf(one.state)) < 1e-6, `one call: held at the steady state, ${xOf(one.state)}`);
  const w = one.warnings.find((x) => x.code === 'advance.unstable-rest');
  assert.ok(w && w.growth > 0.004 && w.growth < 0.012 && Math.abs(w.period / 6.3 - 1) < 0.1, `one call: ${JSON.stringify(w ?? one.diagnostics.restCheck)}`);
  let st = s0, big = 0, refBig = 0;
  const reran = [], said = [], off = [];
  for (let k = 1; k <= 15; k++) {
    const r = ran(advance(m, st, {}, { t1: 100 * k }), `to ${100 * k} s`);
    st = r.state;
    const [lx, ly] = lnOf(st), [rx, ry] = REF_202[k - 1], warned = r.warnings.some((x) => x.code === 'advance.state-error');
    off.push(+(Math.max(Math.abs(lx - rx), Math.abs(ly - ry)) / 1.001e-3).toPrecision(3));
    if (k >= 8) { big = Math.max(big, Math.abs(xOf(st))); refBig = Math.max(refBig, Math.abs(Math.expm1(rx))); }
    if (r.diagnostics.stateRerun) reran.push(k);
    if (warned) said.push(k);
    assert.ok(warned ? off[k - 1] > 1.5 : off[k - 1] < 6, `call ${k}: ${warned ? 'warned' : 'unwarned'}, its state ${off[k - 1]}× its scale off the reference`);
    assert.ok(!r.warnings.some((x) => x.code === 'advance.unstable-rest'), `call ${k}: not at rest`);
  }
  assert.ok(big / refBig > 0.6 && big / refBig < 1.25, `the chain's largest |x/x* − 1| over its last eight call ends, ${big}, against the reference's ${refBig}`);
  assert.ok(reran.includes(1) && said.length > 0, `reran ${reran}, said ${said}, off ${off}`);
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
  // (the check it asked, with the period its steps timed, is stability()'s)
  assert.ok(r.diagnostics.restCheck.period > 0, JSON.stringify(r.diagnostics.restCheck));
});
