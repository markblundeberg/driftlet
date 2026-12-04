// The Haynes–Shockley experiment on 2.0 (1.x's test/sources.test.js and test/profile.test.js): an n-Ge
// bar under 10 V/cm, a pulse of holes put in near its left end, drifting, spreading and recombining.
// At low injection the excess moves as one quasi-neutral packet, whatever its shape: its centre
// moves at μ* = (n₀ − p₀)μₙμₚ/(n₀μₙ + p₀μₚ) times E, its variance grows by 2D*Δt with
// D* = (n₀ + p₀)DₙDₚ/(n₀Dₙ + p₀Dₚ), and its amount decays at k_f(n₀ + p₀). (In germanium p₀/n₀ is
// 5e-4, so μ* is 0.9991 μₚ, which the simulation resolves.)
//
// 2.0 differs from 1.x here in spelling: the kit's injector() and recombination() became a port and
// a bulk reaction written out (the injector's G as 1.x's, the peak current over the window and a
// 2.5 V headroom), the pulse is a control of advance on the port's name, advance runs from a state
// to a time, and probes are asked for in record (read at each time landed on, not at accepted
// steps, so 1.x's dtMax for the probe's sake is a record interval). 1.x's second test laid the
// packet down as the starting profile (c0) and advanced from the cold start, as the second here does.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, FARADAY as F, GAS_CONSTANT } from '../src2/index.js';
import { ohmic, semiconductor, SEMICONDUCTORS, pulse, tabulate } from '../src2/kit.js';

const T = 300, VT = (GAS_CONSTANT * T) / F, ND = units.perCm3(1e15), L = 3e-3, E = 1000, tau = 20e-6, xe = 0.5e-3;
const kf = 1 / (tau * ND), mun = SEMICONDUCTORS.Ge.mun * 1e-4, mup = SEMICONDUCTORS.Ge.mup * 1e-4;
const bar = (more = {}) => ({
  T,
  library: [semiconductor('Ge')],
  regions: [{ name: 'bar', material: 'Ge', length: L, donors: ND, ...more.region }],
  contacts: { left: ohmic({ V: E * L }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Ge: kf } }],
  grid: { hmin: 5e-6, hmax: 5e-6 },
  ...(more.ports && { ports: more.ports }),
});
const ambipolar = (rest) => {
  const mid = rest.x.length >> 1, n0 = rest.c['e-'][mid], p0 = rest.c['h+'][mid];
  return { n0, p0, muStar: ((n0 - p0) * mun * mup) / (n0 * mun + p0 * mup), DStar: ((n0 + p0) * mun * mup * VT) / (n0 * mun + p0 * mup) };
};
// the excess holes' amount, mean and variance, by the trapezoid rule on the nodes
const moments = (s, rest) => {
  const m = [0, 0, 0];
  for (let g = 1; g < s.x.length; g++) {
    for (const k of [g - 1, g]) {
      const dp = (s.c['h+'][k] - rest.c['h+'][k]) * ((s.x[g] - s.x[g - 1]) / 2);
      m[0] += dp;
      m[1] += dp * s.x[k];
      m[2] += dp * s.x[k] * s.x[k];
    }
  }
  return { amount: m[0], mean: m[1] / m[0], variance: m[2] / m[0] - (m[1] / m[0]) * (m[1] / m[0]) };
};

test('Haynes–Shockley: an injected hole pulse drifts, spreads and recombines at the ambipolar rates, and a probe sees it pass', () => {
  // An injector puts in 0.1% of n₀ over 50 µm for 0.5 µs: a port on the window, its holes through G
  // to a level set by the current it's asked to pass.
  const tp = 0.5e-6, W = 50e-6, I = (0.001 * ND * F * W) / tp;
  const dev = compile(bar({ ports: { injector: { region: 'bar', window: [xe - W / 2, xe + W / 2], terminal: 'h+', species: { 'h+': { type: 'conductance', G: I / (W * 2.5) } }, I: 0 } } }));
  const rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  const d = 1e-3, t1 = 2e-6, t2 = 7e-6; // the probe 1 mm downstream; t2 before the pulse's tail reaches the right contact
  const s1 = dev.advance({ from: rest, to: t1, maxStep: 10e-9, I: { injector: pulse({ width: tp, amplitude: I, rise: 1e-9 }) } });
  assert.ok(s1.ok, s1.reason);
  const s2 = dev.advance({ from: s1, to: t2, I: { injector: 0 }, record: { every: 10e-9, probes: [{ x: xe + d, species: 'h+' }] } });
  assert.ok(s2.ok, s2.reason);
  const a = moments(s1, rest), b = moments(s2, rest), { n0, p0, muStar, DStar } = ambipolar(rest);
  const drift = (b.mean - a.mean) / (muStar * E * (t2 - t1)), spread = (b.variance - a.variance) / (2 * DStar * (t2 - t1));
  const decay = Math.log(a.amount / b.amount) / (kf * (n0 + p0) * (t2 - t1));
  // (on 1 Dec 2026: 0.99993, 1.0031, 1.00007)
  assert.ok(Math.abs(drift - 1) < 2e-4, `drift: ${drift} of μ*E`);
  assert.ok(Math.abs(spread - 1) < 1e-2, `spread: ${spread} of 2D*`);
  assert.ok(Math.abs(decay - 1) < 2e-3, `decay: ${decay} of k_f(n₀ + p₀)`);
  // Nothing was lost while it went in: the amount at t1 is what was injected, each hole decaying
  // from when it went in. (3.4e-4 off)
  const survived = (tau / tp) * (Math.exp(-(t1 - tp) / tau) - Math.exp(-t1 / tau)), got = a.amount / (((I * tp) / F) * survived);
  assert.ok(Math.abs(got - 1) < 2e-3, `amount: ${got} of what went in`);

  // The probe sees it pass when a drifting, spreading, decaying Gaussian would (to within that
  // picture's own approximation: the injection is a box, not a point). (1.0e-3 off)
  const theory = (tt) => {
    const tc = tt - tp / 2, varx = 2 * DStar * tc + (W * W) / 12 + (muStar * E * tp) * (muStar * E * tp) / 12;
    return Math.exp(-((d - muStar * E * tc) * (d - muStar * E * tc)) / (2 * varx) - tc / tau) / Math.sqrt(varx);
  };
  let tTheory = 0, best = 0;
  for (let tt = tp; tt < t2; tt += 1e-10) if (theory(tt) > best) [best, tTheory] = [theory(tt), tt];
  const probe = s2.trace.probes[0], k = probe.indexOf(Math.max(...probe));
  assert.ok(Math.abs(s2.trace.t[k] / tTheory - 1) < 1e-2, `peak at ${s2.trace.t[k]}, theory ${tTheory}`);
  // And it reads the solution: its last sample is the concentration at its node now.
  const node = s2.x.findIndex((x) => Math.abs(x - (xe + d)) < 1e-12);
  assert.ok(Math.abs(probe.at(-1) / s2.c['h+'][node] - 1) < 1e-12);
});

test('Haynes–Shockley from a profile: a Gaussian hole packet laid down as c0 drifts, spreads and decays at the ambipolar rates', () => {
  // 1.x's test/profile.test.js: rest + 0.1% of n₀ in a Gaussian of σ₀ = 30 µm. Nothing else is set,
  // so the device starts from its cold start, the electrons neutral around the holes node by node,
  // and the field sets up within picoseconds. Then exactly: the centre moves μ*E t, the variance is
  // σ₀² + 2D*t, and the amount decays at k_f(n₀ + p₀). (D2's finding 1: here the cold advance
  // stalled near 1 ps, steps 1e-15 s and below, Newton's correction at φ far from the packet stuck at
  // its round-off floor over stepTol, from a start whose electrons ignored the holes, a charged packet)
  const s0 = 30e-6, t = 5e-6, rest = compile(bar()).solve();
  assert.ok(rest.ok, rest.reason);
  const { n0, p0, muStar, DStar } = ambipolar(rest), dp = 0.001 * ND;
  const dev = compile(bar({ region: { c0: { 'h+': tabulate((x) => p0 + dp * Math.exp(-((x - xe) * (x - xe)) / (2 * s0 * s0)), { x0: 0, x1: L, n: 601 }) } } }));
  // the start: the electrons follow the holes, neutral node by node (1.x's own check, to 1e-9 of N_D)
  // (each call with a budget, a guard: stalled, the steps went on for minutes)
  const s00 = dev.advance({ to: 1e-18, budgetMs: 60000 }), peak = s00.x.findIndex((x) => Math.abs(x - xe) < 1e-12);
  assert.ok(s00.ok, s00.reason);
  assert.ok(Math.abs((s00.c['e-'][peak] - s00.c['h+'][peak]) / ND - 1) < 1e-9, `n − p at the peak ${(s00.c['e-'][peak] - s00.c['h+'][peak]) / ND} of N_D`);
  const s = dev.advance({ to: t, budgetMs: 60000 });
  assert.ok(s.ok && s.done, s.reason ?? `stopped at ${s.time} s of ${t}: ${s.diagnostics.accepted} steps, ${s.diagnostics.lastRejection}`);
  // (242 steps on 1 Dec 2026, 28 of them at Newton's floor, the largest 3.7e-8 thermal units)
  assert.ok(s.diagnostics.accepted < 600, `${s.diagnostics.accepted} steps`);
  const a = { amount: dp * s0 * Math.sqrt(2 * Math.PI), mean: xe, variance: s0 * s0 }, b = moments(s, rest);
  assert.ok(Math.abs((b.mean - a.mean) / (muStar * E * t) - 1) < 3e-4, 'drift');
  assert.ok(Math.abs((b.variance - a.variance) / (2 * DStar * t) - 1) < 1e-2, 'spread');
  assert.ok(Math.abs(Math.log(a.amount / b.amount) / (kf * (n0 + p0) * t) - 1) < 1e-3, 'decay');
});

test('a neutral packet, both carriers\' c0 written, steps through its first picoseconds, where a step\'s Newton meets its round-off floor', () => {
  // (both carriers given, the start is neutral as written, and nothing of the cold start's choosing
  // is left. Its first steps, under the dielectric time ε/σ ≈ 2 ps on cells 33 Debye lengths wide,
  // leave Newton a correction at φ that its rows can't see and no iteration removes: 1.74e-9 thermal
  // units against stepTol 1e-9, and the steps shrank to 4e-21 s. Accepted at that floor, as 1.x
  // accepted at round-off, the call goes on: D2's finding 1)
  const s0 = 30e-6, rest = compile(bar()).solve(), { n0, p0 } = ambipolar(rest), dp = 0.001 * ND;
  const packet = (base) => tabulate((x) => base + dp * Math.exp(-((x - xe) * (x - xe)) / (2 * s0 * s0)), { x0: 0, x1: L, n: 601 });
  // (a cold start is a start no step produced, and its steps now take Gauss's stable form from the first, whose
  // differenced rows leave no such correction: 54 steps, 246 factorizations, none at the floor, where on the ordinary rows
  // the same 54 took 707, 17 of them at the floor; 2.0/rest-start. The floor is the ordinary rows', so it is
  // read below on them, from the cold start's state at 1e-18 s, its history saying they were its steps' rows)
  const dev = compile(bar({ region: { c0: { 'h+': packet(p0), 'e-': packet(n0) } } }));
  const cold = dev.advance({ to: 0.1e-6, budgetMs: 60000 }), early = dev.advance({ to: 1e-18 });
  assert.ok(early.ok, early.reason);
  const { gaussFirst, ...history } = early.state.history;
  const s = dev.advance({ from: { ...early.state, history }, to: 0.1e-6, budgetMs: 60000 });
  const { muStar } = ambipolar(rest);
  for (const [what, r] of [['the cold start', cold], ['on the ordinary rows', s]]) {
    assert.ok(r.ok && r.done, `${what}: ${r.reason ?? `stopped at ${r.time} s: ${r.diagnostics.accepted} steps, ${r.diagnostics.lastRejection}`}`);
    // the packet moved off its start by μ*E·t, still all there but for k_f(n₀ + p₀)t
    const m = moments(r, rest);
    assert.ok(Math.abs((m.mean - xe) / (muStar * E * 0.1e-6) - 1) < 2e-2, `${what}: drift ${(m.mean - xe) / (muStar * E * 0.1e-6)} of μ*E t`);
  }
  assert.ok(cold.diagnostics.gaussFirst >= 1, 'the cold start\'s steps take the stable form');
  // (33 steps of 73 at the floor, the largest 4.6e-8 thermal units)
  assert.ok(s.diagnostics.newtonFloor > 0 && s.diagnostics.newtonFloorLargest < 1e-6, `at the floor: ${s.diagnostics.newtonFloor} steps, the largest ${s.diagnostics.newtonFloorLargest}`);
});
