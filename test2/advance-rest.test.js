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

// A chain of calls carries the check's outcome with its tracker (state.history.wobble.checked), so it
// checks as the straight call would, once: an unstable verdict carried is said again, citing where it
// was found, and a state moved past what could change the outcome is checked afresh (planted here: the
// motion summed since the check set to its need), as is a record whose outcome is malformed, refused.
test('the Brusselator\'s unstable rest, carried along a chain: said again without a second check, checked afresh once the state has moved enough', () => {
  const { m, s0 } = started(2.1, 1e-4);
  const r = ran(advance(m, s0, {}, { t1: 500 }), 'to 500 s');
  assert.equal(r.diagnostics.restCheck.carried, undefined, 'the first check is the call\'s own');
  const c = r.state.history.wobble.checked;
  assert.ok(c && c.at === 500 && c.drift === 0 && c.warning?.growth > 0 && c.need > 0, JSON.stringify(c));
  const next = ran(advance(m, r.state, {}, { t1: 600 }), 'on to 600 s');
  assert.deepEqual(next.diagnostics.restCheck.carried?.at, 500, JSON.stringify(next.diagnostics.restCheck));
  const w = next.warnings.find((x) => x.code === 'advance.unstable-rest');
  assert.ok(w && w.growth === c.warning.growth, `said again: ${JSON.stringify(next.warnings.map((x) => x.code))}`);
  assert.match(w.message, /^the state at t=600 sits at a steady state \(within .* RT of the one solve finds there, checked at t=500 in this chain of calls, the state moved under .* RT since\) that stability\(\) finds unstable/);
  // (moved as far as the outcome's need: checked afresh, and found again)
  const moved = structuredClone(next.state);
  moved.history.wobble.checked.drift = moved.history.wobble.checked.need;
  const again = ran(advance(m, moved, {}, { t1: 700 }), 'on to 700 s, moved');
  assert.equal(again.diagnostics.restCheck.carried, undefined, JSON.stringify(again.diagnostics.restCheck));
  assert.ok(again.warnings.some((x) => x.code === 'advance.unstable-rest'));
  assert.equal(again.state.history.wobble.checked.at, 700);
  const bad = structuredClone(next.state);
  bad.history.wobble.checked = { at: 500, drift: -1, need: 1, found: {} };
  const refused = advance(m, bad, {}, { t1: 700 });
  assert.equal(refused.ok, false);
  assert.match(refused.reason, /invalid transient history \(its oscillation record, state\.history\.wobble\)/);
});

// A pump-less axon (HH's, 4 mm of propagation.html's device): its settle's damped ringing turns the
// tracker three times, and its steps then outgrow the ringing's period at rest, so the call that ends
// there checks, and finds its steady state, the run-down (Donnan) one, 4.6 RT away. Before, every
// one-step frame call after it solved for that state again (~120 ms each on the 6 cm device), or spent
// each frame's budget on that solve: demo-f8's finding 2. Now the chain carries the outcome: each later
// call says so (carried: where, and how far the state has moved since) and solves nothing. A check a
// budget cut short is carried too, run again only with more budget than it had: at budgetMs 0, never,
// until an unbudgeted call.
test('a pump-less axon after its settle: the rest check runs once and is carried by every later call, a budget\'s cut check too', async () => {
  const { compile, retime, FARADAY: F, GAS_CONSTANT } = await import('../src2/index.js');
  const { hodgkinHuxley } = await import('../src2/kit.js');
  const T = 291.65, VT = (GAS_CONSTANT * T) / F, am = 2 / 238e-6, D = 1.5e-9, sp = (d) => ({ D: d, mu0: 0, cRef: 1000 });
  const OUT = { 'Na+': 50 * Math.exp(0.05 / VT), 'K+': 400 * Math.exp(-0.077 / VT), 'Cl-': 52.5 * Math.exp(0.054387 / VT) };
  const dev = compile({
    T, species: [{ name: 'Na+', z: 1 }, { name: 'K+', z: 1 }, { name: 'Cl-', z: -1 }, { name: 'A-', z: -1 }],
    materials: { axoplasm: { epsr: 0, species: { 'Na+': sp(D), 'K+': sp(D), 'Cl-': sp(D), 'A-': sp(D / 2) } } },
    regions: [{ name: 'axon', material: 'axoplasm', length: 4e-3, c0: { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 } }],
    ports: {
      membrane: { region: 'axon', V: 0, area: am, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: OUT, reference: 'phi' }, ...hodgkinHuxley({ T, area: am }) },
      stim: { region: 'axon', window: [0, 1e-3], terminal: 'K+', species: { 'K+': { type: 'conductance', G: 30 / 2.5e-3 } }, I: 0 },
    },
    grid: { hmin: 2e-4, hmax: 2e-4 },
  });
  const frame = (from, opts = {}) => { const r = dev.advance({ from, by: 1e-5, rtol: 1e-4, promise: false, ...opts }); assert.equal(r.ok, true, r.reason); return r; };
  const runDown = (rc, what) => { assert.ok(rc && rc.why === 'not at the steady state solve finds' && Math.abs(rc.off - 4.58) < 0.01, `${what}: ${JSON.stringify(rc)}`); };
  // the settle checks at its end, as the straight call would; then each frame carries it
  let s = dev.advance({ to: 30e-3, rtol: 1e-4, promise: false });
  assert.equal(s.ok, true, s.reason);
  runDown(s.diagnostics.restCheck, 'the settle');
  assert.equal(s.diagnostics.restCheck.carried, undefined);
  let moved = 0;
  for (let k = 0; k < 3; k++) {
    s = frame(s);
    runDown(s.diagnostics.restCheck, `frame ${k}`);
    const { carried } = s.diagnostics.restCheck;
    assert.ok(carried && carried.at === 30e-3 && carried.moved > moved && carried.moved < 1e-5, `frame ${k}: ${JSON.stringify(carried)}`);
    moved = carried.moved;
  }
  // a settle whose steps stay short against the ringing checks nothing; at budgetMs 0 a frame's check is
  // cut (no budget left), carried by the next budget-0 frame, and run again only by an unbudgeted one
  s = dev.advance({ to: 30e-3, rtol: 1e-4, promise: false, maxStep: 2e-4 });
  assert.equal(s.diagnostics.restCheck, undefined, JSON.stringify(s.diagnostics.restCheck));
  s = dev.advance({ from: s, by: 1e-3, rtol: 1e-4, promise: false, budgetMs: 0, numerics: { initialStep: 1e-3 } });
  s = frame(s, { budgetMs: 0 });
  assert.ok(/^unchecked: the call's budget \(budgetMs 0\) was spent first/.test(s.diagnostics.restCheck?.why) && !s.diagnostics.restCheck.carried, JSON.stringify(s.diagnostics.restCheck));
  const cutAt = s.time;
  s = frame(s, { budgetMs: 0 });
  assert.ok(s.diagnostics.restCheck.carried?.at === cutAt && /^unchecked/.test(s.diagnostics.restCheck.why), JSON.stringify(s.diagnostics.restCheck));
  s = frame(s);
  runDown(s.diagnostics.restCheck, 'the unbudgeted frame after the cut');
  assert.equal(s.diagnostics.restCheck.carried, undefined);
  const at = s.time;
  s = frame(s, { budgetMs: 0 });
  assert.equal(s.diagnostics.restCheck.carried?.at, at, JSON.stringify(s.diagnostics.restCheck));
  // a sub-threshold pulse (its ringing a new oscillation, a new record; moving the state far less than
  // the 4.6 RT that would bring the run-down state into reach) is checked afresh where it rests
  const before = s.diagnostics.restCheck.period;
  s = dev.advance({ from: s, by: 2e-4, I: { stim: 3 }, rtol: 1e-4, promise: false });
  s = dev.advance({ from: s, by: 40e-3, I: { stim: 0 }, rtol: 1e-4, promise: false });
  assert.equal(s.ok, true, s.reason);
  runDown(s.diagnostics.restCheck, 'at rest after the spike');
  assert.equal(s.diagnostics.restCheck.carried, undefined, JSON.stringify(s.diagnostics.restCheck));
  assert.ok(Math.abs(s.diagnostics.restCheck.period / before - 1) > 0.1, `a new record: period ${s.diagnostics.restCheck.period} s against ${before}`);
  const after = s.time;
  s = frame(s);
  assert.equal(s.diagnostics.restCheck.carried?.at, after, JSON.stringify(s.diagnostics.restCheck));
  // (retime moves it with the clock)
  const shift = -s.time;
  s = frame(retime(s, 0));
  assert.ok(Math.abs(s.diagnostics.restCheck.carried?.at - (after + shift)) < 1e-15, JSON.stringify(s.diagnostics.restCheck));
});

// Below the Hopf (b = 1.9) the check's verdict at rest is carried too; a new oscillation is a new record,
// checked afresh where it rests however little the state moved (planted: the carried need out of reach,
// and every X level raised 1e-2 at the rest, its history's previous sample with it, so its ringing is
// followed and dies away again).
test('the Brusselator below its Hopf: its verdict at rest carried, and a new ringing checked afresh where it rests', () => {
  const { m, s0 } = started(1.9, 1e-4), base = started(1.9, 0).s0.u, kick = started(1.9, 1e-2).s0.u;
  const r = ran(advance(m, s0, {}, { t1: 500 }), 'to 500 s');
  assert.ok(r.diagnostics.restCheck && !r.diagnostics.restCheck.carried, JSON.stringify(r.diagnostics.restCheck));
  const next = ran(advance(m, r.state, {}, { t1: 600 }), 'on to 600 s');
  assert.equal(next.diagnostics.restCheck?.carried?.at, 500, JSON.stringify(next.diagnostics.restCheck));
  const kicked = structuredClone(next.state);
  kicked.history.wobble.checked.need = 1e300;
  for (let q = 0; q < kicked.u.length; q++) { const d = kick[q] - base[q]; kicked.u[q] += d; kicked.history.previous.u[q] += d; }
  const rung = ran(advance(m, kicked, {}, { t1: 1200 }), 'kicked, on to 1200 s');
  assert.ok(rung.diagnostics.restCheck && !rung.diagnostics.restCheck.carried, `checked afresh: ${JSON.stringify(rung.diagnostics.restCheck)}`);
  assert.equal(rung.state.history.wobble.checked.at, 1200);
});
