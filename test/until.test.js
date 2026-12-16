// advance's until: the run stops at the moment a terminal's V or current reaches a level.
//
// What shows it right, each besides the code that finds the moment:
// - closed forms: an RC (a plate behind a resistance, t = RC·ln), a thin host filled at constant current (t = ΔQ/I), a
//   salt film before Sand's time (the concentrations' series, and the voltage they make);
// - the same run without until, traced finely (bench's families; tools: the piece's report has the wide sweep);
// - a run stopped and gone on from, against the run that never stopped.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, EPS0, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { live, metal, ohmic, square, triangle } from '../src/kit.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / F, RTOL = 1e-3;
const ran = (r, what = 'the run') => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} against ${b}, ${Math.abs(a - b).toPrecision(3)} apart (allowed ${tol.toPrecision(3)})`);
// (a reading at its moment is its level to well within rtol's scale: a hundredth of it is asked for)
const atLevel = (r, V, name = 'right') => near(r.terminals[name].V, V, 0.011 * RTOL * VT, `${name}'s V at the moment`);

// A plate across an oxide, charged through R: C of the metal's double layer and the oxide in series.
const d = 1e-8, C = 1 / (1 / 0.2 + d / (3.9 * EPS0)), R = 10, tau = R * C;
const plate = compile({
  T, library: [metal('Pt')], materials: { oxide: { epsr: 3.9, species: {} } },
  regions: [{ name: 'metal', material: 'Pt', length: 1e-8 }, { name: 'oxide', material: 'oxide', length: d }],
  interfaces: { 'metal|oxide': { capacitance: { C: 0.2, zeroCharge: 0 } } },
  contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: { V: 0, phi: { type: 'pinned', zeroCharge: 0 } } }, grid: { hmin: 2e-9, hmax: 2e-9 },
});
const bare = plate.solve(), behindR = (V) => ({ V: { right: V }, R: { right: R } });

// A host held on Li⁺ at one face, its electrons drawn at the other: an ideal lattice's OCV, 4 V − V_T·ln(x/(1 − x)).
const host = ({ L = 1e-7, D = 1e-14, x0 = 0.2, hmax = L / 10 } = {}) => {
  const cMax = 20000, skin = L / 100;
  const dev = compile({
    T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D, mu0: -4 * F, cMax, g: 0 } } } },
    regions: [{ name: 'host', material: 'host', length: L, c0: { Li: x0 * cMax } }],
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
    ports: { electrolyte: { region: 'host', window: [0, skin], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
    grid: { hmin: skin, hmax, ratio: 1.3 },
  });
  return { dev, Q: F * cMax * L, x0, rest: ran(dev.solve()), E: (x) => 4 - VT * Math.log(x / (1 - x)) };
};

// A lithium salt between two Li⁺ electrodes, strictly neutral.
const D = { 'Li+': 4e-11, 'PF6-': 8e-11 }, L = 100e-6, c0 = 1000;
const electrode = { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', 'PF6-': 'blocked' }, phi: 'bulk' };
const salt = compile({
  T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'PF6-', z: -1, cRef: 1000 }],
  materials: { liquid: { epsr: 0, species: { 'Li+': { D: D['Li+'], mu0: 0 }, 'PF6-': { D: D['PF6-'], mu0: 0 } } } },
  regions: [{ name: 'cell', material: 'liquid', length: L, c0: { 'PF6-': c0 } }],
  contacts: { left: electrode, right: electrode }, grid: { hmin: 0.05e-6, hmax: 1e-6, ratio: 1.1 },
});

test('an RC: the plate reaches a level at RC·ln(V/(V − level)), and its current a hundredth of its first at RC·ln 100, each time as good as it says', () => {
  for (const promise of [true, false]) {
    const V = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { V: { right: 0.25 } }, promise }));
    assert.deepEqual([V.stopped.V, V.stopped.at, V.stopped.time, V.done], ['right', 0.25, V.time, true]);
    atLevel(V, 0.25);
    const t = tau * Math.log(2);
    near(V.time, t, 5e-4 * tau, 'the time to half');
    if (promise) near(Math.abs(V.time - t), V.stopped.timeError, 0.2 * V.stopped.timeError, 'the time\'s error, and what stopped.timeError says of it');
    else assert.equal('timeError' in V.stopped, false, 'promise: false carries no error, and gives the time none');
    const I = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { current: { right: 5e-4 } }, promise }));
    assert.deepEqual([I.stopped.current, I.stopped.at, I.stopped.time], ['right', 5e-4, I.time]);
    near(I.terminals.right.current, 5e-4, 0.011 * RTOL * 5e-4, 'the current at the moment');
    near(I.time, tau * Math.log(100), 3e-3 * tau, 'the time to a hundredth');
  }
  // (and in a call of ages, whose clock at its end ticks in taus)
  const long = ran(plate.advance({ from: bare, by: 1e15 * tau, ...behindR(0.5), until: { V: { right: 0.25 } } }));
  atLevel(long, 0.25);
  near(long.time, tau * Math.log(2), 5e-4 * tau, 'the time to half, in a long call');
});

test('the step that ends on a moment is no sliver: two even ones reach it', () => {
  // (a sliver's reading is far coarser, and the step after it can't follow on BDF2's formula)
  for (const promise of [true, false]) for (let k = 0; k < 30; k++) {
    const r = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { V: { right: 0.05 + (0.4 * k) / 30 } }, promise }));
    assert.ok(r.state.lastStep > 0.8 * r.state.history.milne.step, `to ${0.05 + (0.4 * k) / 30} V, its last steps ${r.state.history.milne.step} and ${r.state.lastStep} s`);
  }
});

test('a thin host at a constant current reaches a cutoff after ΔQ/I', () => {
  const { dev, Q, x0, rest, E } = host(), I = Q / 3600; // (L²/D = 1 s: filled in an hour, it is level inside)
  for (const x of [0.5, 0.95]) {
    const r = ran(dev.advance({ from: rest, by: 7200, I: { right: -I }, until: { V: { right: E(x) } } }));
    atLevel(r, E(x));
    // (the surface leads the mean by the steady parabola's q·L/(3·D_chem·c_max) in x, under 1.1e-4·(1 − x))
    near(r.time, ((x - x0) * Q) / I, 0.4, `filled to x = ${x}`);
  }
});

test('a salt film reaches a voltage, before Sand\'s time, when its concentrations make it', () => {
  // The salt's diffusion under a constant flux in at one end and out at the other, the odd cosine series; then the
  // voltage between two Li⁺ electrodes, 2t₋·V_T·ln(c_R/c_L) and the ohmic drop of the salt as it is spread.
  const J = 100, Ds = (2 * D['Li+'] * D['PF6-']) / (D['Li+'] + D['PF6-']), tMinus = D['PF6-'] / (D['Li+'] + D['PF6-']), g = (J * tMinus) / (F * Ds);
  const c = (x, t) => {
    let s = x - L / 2;
    for (let k = 1; k < 400; k += 2) s += ((4 * L) / (k * Math.PI * k * Math.PI)) * Math.cos((k * Math.PI * x) / L) * Math.exp(-(((k * Math.PI) / L) * ((k * Math.PI) / L)) * Ds * t);
    return c0 + g * s;
  };
  const volts = (t) => {
    const n = 4000;
    let ohm = 0;
    for (let k = 0; k < n; k++) ohm += L / n / c(((k + 0.5) * L) / n, t);
    return 2 * tMinus * VT * Math.log(c(L, t) / c(0, t)) + ((J * VT) / (F * (D['Li+'] + D['PF6-']))) * ohm;
  };
  const sand = Math.PI * Ds * ((F * c0) / (2 * J * tMinus)) ** 2, rest = ran(salt.solve());
  for (const part of [0.3, 0.8]) {
    const t = part * sand, r = ran(salt.advance({ from: rest, by: 2 * sand, I: { right: J }, until: { V: { right: volts(t) } } }));
    atLevel(r, volts(t));
    near(r.time, t, 2e-3 * t, `${part} of Sand's time`);
  }
});

test('a cutoff a millisecond before the surface fills stops there, where the run without it refuses', () => {
  // (5 µm deep, filled at the surface long before inside: V falls as V_T·ln of the sites left, its last steps of
  // microseconds in a call of hours, and every longer trial step looks past the fill)
  const { dev, Q, rest } = host({ L: 5e-6, hmax: 2e-7 }), drive = { from: rest, I: { right: -(20 * Q) / 3600 }, by: 7200 }, free = (V) => 1 / (1 + Math.exp((4 - V) / VT));
  for (const promise of [true, false]) {
    assert.equal(dev.advance({ ...drive, promise }).ok, false, 'on and on, it refuses');
    const [a, b] = [3.75, 3.65].map((level) => {
      const r = ran(dev.advance({ ...drive, until: { V: { right: level } }, promise }), `to ${level} V, promise ${promise}`);
      atLevel(r, level);
      assert.ok(!r.warnings.some((w) => /runaway|state-error/.test(w.code)), r.warnings.map((w) => w.message).join());
      return r;
    });
    // (between the two, a retake can fail where the trial it began from passed, and the steps go on from a shorter one)
    for (const level of [3.72, 3.71, 3.7, 3.69]) atLevel(ran(dev.advance({ ...drive, until: { V: { right: level } }, promise }), `to ${level} V, promise ${promise}`), level);
    // (the sites left at the two, 1 in 17,000 and 1 in 830,000, put the fill on the line through them)
    const full = b.time + ((b.time - a.time) * free(3.65)) / (free(3.75) - free(3.65));
    assert.ok(full - a.time > 5e-4 && full - a.time < 2e-3 && full - b.time < 5e-5, `${full - a.time} s and ${full - b.time} s before it is full`);
    if (promise) assert.ok(a.stopped.timeError < 1e-3 && a.stopped.timeError > 0, `${a.stopped.timeError} s`);
  }
});

test('a level passed and come back from inside one step is met on the way up, at the closed form\'s time; a peak short of it is not', () => {
  // (the plate behind R under a triangle: its V goes on rising after the source turns, to a smooth peak)
  const a = 0.5 / tau, wave = triangle({ from: 0, to: 0.5, period: 2 * tau }), up = a * tau * Math.exp(-1);
  const K = up - 2 * a * tau, V = (u) => a * (2 * tau - u) + K * Math.exp(-u / tau), top = tau * Math.log(-K / (a * tau)), peak = V(top);
  const run = (level, extra) => ran(plate.advance({ from: bare, by: 1.9 * tau, V: { right: wave }, R: { right: R }, until: { V: { right: level } }, ...extra }));
  for (const promise of [true, false]) {
    for (const under of [2e-3, 2e-4, 1e-4, 8e-5, 6e-5, 4e-5]) { // (the last, under two of rtol's scales)
      let lo = 0, hi = top;
      for (let k = 0; k < 60; k++) { const m = (lo + hi) / 2; if (V(m) < peak - under) lo = m; else hi = m; }
      const r = run(peak - under, { promise });
      assert.ok(r.stopped, `${under} V under the peak, promise ${promise}`);
      atLevel(r, peak - under);
      // (near the top V says little of the time: an error ε of V moves it by ε over the slope there)
      near(r.time, tau + lo, (5 * RTOL * VT) / Math.abs((V(lo * 1.001) - V(lo)) / (lo * 0.001)), 'its time');
    }
    assert.equal(run(peak + 2e-4, { promise }).stopped, null, 'over the peak');
  }
  // (in steps so long that every one of them ends under the level: between the highest end and the top of the parabola
  // through it and its neighbours)
  const long = { by: 1.9 * tau, V: { right: wave }, R: { right: R }, step: tau / 5 }, y = ran(plate.advance({ from: bare, ...long, record: { every: tau / 5 } })).trace.terminals.right.V;
  const k = y.indexOf(Math.max(...y)), [p, q, r3] = [y[k - 1], y[k], y[k + 1]], over = (r3 - p) * (r3 - p) / (8 * (2 * q - p - r3));
  assert.ok(over > 10 * RTOL * VT, `a top ${over} V over every step's end`);
  atLevel(ran(plate.advance({ from: bare, ...long, until: { V: { right: q + over / 2 } } })), q + over / 2);
  // (and a drive that only touches its level: the corner itself)
  const touch = ran(plate.advance({ from: bare, by: 1.9 * tau, V: { right: wave }, until: { V: { right: 0.5 } } }));
  assert.equal(touch.time, tau);
});

test('where a run begins: a number is reached from the side it starts, jumps of V included; below and above are met at once where already so', () => {
  const at = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { V: { right: 0.25 } } }));
  // gone on from, the level it stands on is left, not met again; a limit it stands on and goes past stops it there
  assert.equal(ran(plate.advance({ from: at, by: tau, ...behindR(0.5), until: { V: { right: 0.25 } } })).stopped, null);
  const still = ran(plate.advance({ from: at, by: tau, ...behindR(0.5), until: { V: { right: { above: 0.25 } } } }));
  assert.ok(still.stopped && still.time - at.time < 1e-3 * tau && still.terminals.right.V - 0.25 < 1.1 * RTOL * VT, `${still.terminals.right.V} V, ${still.time - at.time} s on`);
  assert.equal(ran(plate.advance({ from: at, by: tau, ...behindR(0), until: { V: { right: { above: 0.25 } } } })).stopped, null, 'turned round at the limit, it runs');
  // already past: a number waits for V to come back, a limit stops where it is
  assert.equal(ran(plate.advance({ from: at, by: tau, ...behindR(0.5), until: { V: { right: 0.2 } } })).stopped, null);
  const past = ran(plate.advance({ from: at, by: tau, ...behindR(0.5), until: { V: { right: { above: 0.2 } } }, record: { every: tau / 10 } }));
  assert.deepEqual([past.stopped.at, past.stopped.time, past.time, past.trace.t], [0.2, at.time, at.time, [at.time]]);
  assert.deepEqual(past.state.u, at.state.u);
  // a cell's own resistance: the current's step takes V past the cutoff in an instant, and the run ends there
  const rest = ran(salt.solve()), drop = 1e3 * (VT / (F * c0 * (D['Li+'] + D['PF6-']))) * L;
  for (const until of [{ V: { right: -drop / 2 } }, { V: { right: { below: -drop / 2 } } }]) {
    for (const how of [{ by: 1 }, { by: 0 }, { by: 1, record: { every: 0.1 } }]) {
      const r = ran(salt.advance({ from: rest, I: { right: -1e3 }, until, ...how }));
      assert.deepEqual([r.stopped.V, r.stopped.at, r.stopped.time, r.time], ['right', -drop / 2, 0, 0]);
      near(r.terminals.right.V, -drop, 1e-6 * drop, 'V just after the step');
      if (how.record) assert.deepEqual([r.trace.t, r.trace.terminals.right.V], [[0], [r.terminals.right.V]]);
    }
  }
  // and so a step in a drive later on (the source's own, at a knot)
  const later = ran(salt.advance({ from: rest, by: 1, I: { right: { t: [0, 0.5, 0.5, 1], values: [0, 0, -1e3, -1e3] } }, until: { V: { right: { below: -drop / 2 } } }, record: { every: 0.2 } }));
  assert.deepEqual([later.time, later.trace.t], [0.5, [0, 0.2, 0.4, 0.5]]);
  const on = ran(salt.advance({ from: later, by: 0.1, I: { right: -1e3 } })), straight = ran(salt.advance({ from: rest, to: 0.6, I: { right: { t: [0, 0.5, 0.5, 1], values: [0, 0, -1e3, -1e3] } } }));
  near(on.terminals.right.V, straight.terminals.right.V, 3 * RTOL * VT, 'gone on from the step');
  // a current is read after the step that starts it: from 0 at rest, through its peak, down to its level
  const I = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { current: { right: 0.01 } } }));
  near(I.time, tau * Math.log(5), 1e-3 * tau, 'the current\'s decay to a fifth');
});

test('a MOS gate stepped: its current is watched past the metal\'s own 1e-19 s, whose first instant reads 0, down to the level its trace passes', async () => {
  const { families, hash, rng } = await import('../bench/families.js'), { def, plan } = families.mos(rng(hash('mos') + 1)), dev = compile(def), rest = ran(dev.solve());
  const drive = { from: rest, by: 1e-9, V: { right: rest.terminals.right.V + plan.step } }, level = 1; // (from 1e6 A/m², an e-fold every 6 ps)
  const { t, terminals } = ran(dev.advance({ ...drive, record: { times: Array.from({ length: 40 }, (_, k) => 6e-11 + k * 1e-12) } })).trace, I = terminals.right.current;
  const k = I.findIndex((x, j) => j > 0 && x < level), folds = Math.log(I[k - 1] / I[k]) / (t[k] - t[k - 1]);
  assert.ok(I[0] === 0 && k > 1 && k < 41);
  for (const until of [level, { below: level }]) {
    const r = ran(dev.advance({ ...drive, until: { current: { right: until } } }));
    near(r.terminals.right.current, level, 0.011 * RTOL * level, 'the current');
    near(r.time, t[k - 1] + Math.log(I[k - 1] / level) / folds, (3 * RTOL) / folds + 1.2 * r.stopped.timeError, 'the time');
    assert.ok(r.stopped.timeError * folds < 0.02, `${r.stopped.timeError} s, an e-fold ${1 / folds}`);
  }
});

test('several conditions: the first to happen; one at the very end of by; none', () => {
  const first = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { V: { right: 0.3 }, current: { right: 0.03 } } }));
  assert.equal(first.stopped.current, 'right'); // (0.03 A/m² at V = 0.2)
  near(first.terminals.right.V, 0.2, 2 * RTOL * VT, 'V at that current');
  // (both in one long step, a few mV apart, listed either way round: the first in time)
  for (const right of [0.0298, 0.0295, 0.0292, 0.0288]) for (const until of [{ V: { right: 0.2 }, current: { right } }, { current: { right }, V: { right: 0.2 } }]) {
    assert.equal(ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), step: tau / 5, until })).stopped.V, 'right', `and ${right} A/m²`);
  }
  const end = ran(plate.advance({ from: bare, to: tau, V: { right: triangle({ from: 0, to: 0.5, period: 2 * tau }) }, until: { V: { right: 0.5 } } }));
  assert.deepEqual([end.stopped?.time, end.done], [tau, true]);
  const none = ran(plate.advance({ from: bare, by: tau, ...behindR(0.5), until: { V: { right: 0.45 } } }));
  assert.deepEqual([none.stopped, none.done, none.time], [null, true, tau]);
});

test('a condition that isn\'t met changes nothing: the state, to the bit, is the call\'s without it', () => {
  const run = (extra) => ran(plate.advance({ from: bare, by: tau, ...behindR(0.5), ...extra }));
  for (const promise of [true, false]) {
    const a = run({ promise }), b = run({ promise, until: { V: { right: 0.45 }, current: { right: { below: 0 } } } });
    // (but for what it knows of the conditions, for the next call)
    const { watched, ...state } = b.state;
    assert.deepEqual(watched.conditions.map(({ side }) => side), [-1, 1]);
    assert.deepEqual(state, a.state);
  }
});

test('bench\'s devices at a held current, stopped halfway along their V: at the time their own finely recorded run passes it, and on to its end', async () => {
  const { families, hash, rng } = await import('../bench/families.js');
  let judged = 0;
  for (const [family, k] of [['semi', 0], ['semi', 5], ['mos', 1], ['mos', 2], ['cell', 1], ['echem', 7], ['react', 2]]) {
    const { def, plan } = families[family](rng(hash(family) + k)), dev = compile(def), side = plan.side ?? 'right', from = ran(dev.solve()), scale = (RTOL * GAS_CONSTANT * def.T) / F;
    const held = ran(dev.solve({ from, V: { [side]: from.terminals[side].V + 0.1 } })), drive = { from: held, I: { [side]: 0 }, by: plan.t };
    const whole = ran(dev.advance({ ...drive, record: { times: Array.from({ length: 160 }, (_, j) => plan.t * 10 ** ((j - 159) / 20)) } })), { t, terminals } = whole.trace, V = terminals[side].V;
    const level = (V[0] + V.at(-1)) / 2, j = V.findIndex((v) => (v - level) * (V[0] - level) <= 0);
    if (!(Math.abs(V[0] - level) > 50 * scale && j > 2 && j < V.length - 2)) continue;
    judged++;
    const r = ran(dev.advance({ ...drive, until: { V: { [side]: level } } }), `${family} ${k}`), on = ran(dev.advance({ ...drive, by: undefined, to: plan.t, from: r }), `${family} ${k}, on`);
    near(r.terminals[side].V, level, 0.011 * scale, `${family} ${k}: V`);
    // (the trace in ln t between its rows, by the cubic through four of them)
    const at = (x) => { let sum = 0; for (let a = j - 2; a < j + 2; a++) { let w = V[a]; for (let b = j - 2; b < j + 2; b++) if (b !== a) w *= Math.log(x / t[b]) / Math.log(t[a] / t[b]); sum += w; } return sum; };
    near(at(r.time), level, 3 * scale + 1e-3 * Math.abs(V[j] - V[j - 1]), `${family} ${k}: its trace at the moment`);
    near(on.terminals[side].V, whole.terminals[side].V, 3 * scale, `${family} ${k}: gone on to the end`);
  }
  assert.ok(judged >= 5, `${judged} judged`);
});

test('stopped and gone on from is the run that never stopped, within rtol: a host across its cutoff, the salt, the plate', () => {
  const { dev, Q, rest, E } = host(), I = { right: -Q / 3600 };
  for (const promise of [true, false]) {
    for (const [what, run, levels, by] of [
      ['host', (o) => dev.advance({ I, promise, from: rest, ...o }), [E(0.4), E(0.7)], 2600],
      ['salt', (o) => salt.advance({ I: { right: 100 }, promise, from: salt.solve(), ...o }), [0.02, 0.05], 60],
      ['plate', (o) => plate.advance({ ...behindR(0.5), promise, from: bare, ...o }), [0.1, 0.11, 0.35], 2 * tau],
    ]) {
      const straight = ran(run({ by }), what);
      let s = null;
      for (const level of levels) { s = ran(run({ ...(s && { from: s }), to: by, until: { V: { right: level } } }), what); assert.ok(s.stopped, `${what} to ${level} V`); }
      s = ran(run({ from: s, to: by }), what);
      near(s.terminals.right.V, straight.terminals.right.V, 3 * RTOL * VT, `${what}'s V, promise ${promise}`);
      near(s.terminals.right.current, straight.terminals.right.current, 3 * RTOL * Math.abs(straight.terminals.right.current), `${what}'s current, promise ${promise}`);
    }
  }
});

test('a frame loop stops in the frame its moment falls in, however short its budget; done tells a spent budget from it', () => {
  for (const budgetMs of [0, 1]) {
    let r = bare, frames = 0;
    do { r = ran(plate.advance({ from: r, to: 100 * tau, ...behindR(0.5), until: { V: { right: 0.25 } }, promise: false, budgetMs })); assert.ok(r.stopped ? r.done : !r.done); } while (!r.done && ++frames < 1e4);
    assert.equal(r.stopped?.V, 'right');
    atLevel(r, 0.25);
    near(r.time, tau * Math.log(2), 2e-3 * tau, `frames of ${budgetMs} ms`);
  }
});

test('a record ends on the moment, probes and all, under the promise and without', () => {
  for (const promise of [true, false]) {
    const r = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { V: { right: 0.25 } }, promise, record: { every: tau / 10, probes: [{ x: 1.5e-8, quantity: 'phi' }] } }));
    const { t, terminals, probes } = r.trace;
    assert.equal(t.length, 8); // (0, then six tenths of tau, then ln 2)
    assert.equal(t.at(-1), r.time);
    assert.deepEqual([terminals.right.V.length, probes[0].length], [8, 8]);
    assert.equal(terminals.right.V.at(-1), r.terminals.right.V);
    near(terminals.right.passed.at(-1), C * 0.25, 2e-3 * C * 0.25, 'the charge passed by then');
  }
});

// (promise: false takes no step for a row: the last step, to the moment, passes several, read from its interpolant)
test('the rows a last long step passed on its way to the moment come before the moment', () => {
  const r = ran(plate.advance({ from: bare, by: 100 * tau, ...behindR(0.5), until: { V: { right: 0.49 } }, promise: false, record: { every: tau / 100 } })), { t, terminals } = r.trace;
  assert.ok(r.diagnostics.accepted < t.length / 2 && t.length === 1 + Math.ceil((100 * r.time) / tau), `${t.length} rows in ${r.diagnostics.accepted} steps`);
  t.forEach((at, k) => { assert.ok(!k || at > t[k - 1], `row ${k}: ${at} after ${t[k - 1]} s`); near(terminals.right.V[k], 0.5 * (1 - Math.exp(-at / tau)), 2e-3, `V at ${at} s`); });
  assert.equal(t.at(-1), r.time);
});

test('it is data: cloned to a Worker and back, and in live()', async () => {
  const until = { V: { right: { above: 0.25 } } };
  const r = ran(plate.advance(structuredClone({ from: bare.state, by: 100 * tau, ...behindR(0.5), until })));
  assert.deepEqual(structuredClone(r.stopped), r.stopped);
  const l = live(plate.definition, { worker: false });
  await l.ready;
  const { result } = await l.advance({ by: 100 * tau, ...behindR(0.5), until });
  assert.equal(result.stopped.time, r.stopped.time);
});

test('a current that jumps past its level where a ramp turns stops on the plate\'s C·dV/dt, never past it', () => {
  // With no R the current steps from C to −C (1 V/s each way) in some 1e-17 s: V = 1 V moves by its last digit there.
  for (const level of [0, { below: -C / 2 }, { below: -0.9 * C }]) {
    const r = ran(plate.advance({ from: bare, by: 2, V: { right: triangle({ from: 0, to: 1, period: 2 }) }, record: { every: 1 }, until: { current: { right: level } } }));
    near(r.time, 1, 1e-6, 'the corner');
    near(r.terminals.right.current, -C, 1e-3 * C, 'the current after it');
  }
});

test('behind a metal at 1 V, a current no ramp reaches is never met, and one it jumps past is met at the corner', () => {
  // ±C·10 mV/s: at 1 V the ramp's first steps move V by its last digit or not at all.
  const of = (q) => ran(plate.advance({ from: plate.solve({ V: { right: 1 } }), by: 2, V: { right: { t: [0, 1, 2], values: [1, 1.01, 1] } }, record: { every: 1 }, until: { current: { right: { below: -q * 0.01 * C } } } }));
  for (const q of [0.5, 0.95]) {
    const r = of(q);
    near(r.time, 1, 1e-6, 'the corner');
    near(r.terminals.right.current, -0.01 * C, 1e-3 * 0.01 * C, 'the current after it');
  }
  for (const q of [1.01, 1.5]) assert.equal(of(q).stopped, null);
  // (and in frames, at any clock: a frame ends at the corner, its drive read there or a tick of the clock away)
  for (const start of [0, 1000]) {
    const V = { right: { t: [start, start + 0.1, start + 0.2], values: [1, 1.01, 1] } };
    let r = start ? plate.advance({ from: plate.solve({ V: { right: 1 } }), by: start }) : plate.solve({ V: { right: 1 } });
    for (let k = 0; k < 12 && !r.stopped; k++) r = ran(plate.advance({ from: r, by: 0.0125, V, until: { current: { right: -0.05 * C } } }));
    near(r.time - start, 0.1, 1e-6, `frames from ${start} s: the corner`);
    near(r.terminals.right.current, -0.1 * C, 1e-3 * 0.1 * C, 'the current after it');
  }
});

test('a plate\'s discharge on a hold is met, however the hold is written: its two values a last digit apart', () => {
  // 0.3 V reached in 1 s, RC = 34 ms: the current falls to half in RC·ln 2.
  const R = 10, start = 0.3 * C * (1 - Math.exp(-1 / (R * C)));
  for (const end of [0.3, 0.1 + 0.2]) {
    const V = { right: { t: [0, 1, 2], values: [0, 0.3, end] } }, from = ran(plate.advance({ from: plate.solve({ R: { right: R } }), by: 1, V }));
    for (const until of [{ current: { right: start / 2 } }, { current: { right: start / 2 }, V: { right: 0.2999 } }]) {
      const r = ran(plate.advance({ from, by: 1, V, until }));
      near(r.terminals.right.current, start / 2, 1e-3 * start, 'the current asked for');
      near(r.time - 1, R * C * Math.LN2, 1e-3 * R * C, 'after RC ln 2');
    }
  }
});

test('what can\'t be a condition is refused, saying what is', () => {
  const refused = (until, match, extra = {}) => assert.throws(() => plate.advance({ from: bare, by: tau, ...behindR(0.5), until, ...extra }), (e) => e.name === 'CallError' && match.test(e.message) || assert.fail(e.message));
  refused(() => true, /data, not a function/);
  refused({}, /until is \{ V: \{ terminal: volts \} \}/);
  refused({ V: 3 }, /until\.V is \{ terminal: level \} by name/);
  refused({ I: { right: 1 } }, /the current a run is to stop at is until: \{ current/);
  refused({ phi: { right: 1 } }, /until\.phi/);
  refused({ V: { rihgt: 1 } }, /no terminal "rihgt" \(this device has left, right\)/);
  refused({ V: { right: { under: 1 } } }, /one of \{ below: level \} and \{ above: level \}/);
  refused({ V: { right: NaN } }, /finite number/);
  refused({ V: { right: { below: '3' } } }, /until\.V\.right\.below must be a finite number/);
  // a held terminal's own drive never gets anywhere: held by the call, by the state, by the definition
  refused({ V: { left: 1 } }, /holds left's voltage at one value/);
  refused({ V: { right: 1 } }, /holds right's voltage/, { R: {}, V: { right: 0.5 } });
  refused({ current: { right: 1 } }, /holds right's current at one value/, { R: {}, V: {}, I: { right: 1 } });
  const on = ran(plate.advance({ from: bare, by: tau, I: { right: 0.01 } }));
  refused({ current: { right: 1 } }, /holds right's current/, { from: on, V: {}, R: {} });
  assert.ok(ran(plate.advance({ from: on, by: 100 * tau, until: { V: { right: 1 } } })).stopped);
  const sealed = host();
  assert.throws(() => sealed.dev.advance({ from: sealed.rest, by: 1, until: { current: { left: 1 } } }), /until\.current\.left: nothing passes it: .*, so its current is 0 throughout/);
  assert.ok(ran(plate.advance({ from: bare, by: 3 * tau, V: { right: square({ low: 0, high: 1, period: tau }) }, until: { V: { right: 0.5 } } })).stopped, 'a waveform does get there');
});
