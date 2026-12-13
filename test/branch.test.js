// branch(): the steady manifold in a terminal's voltage, through folds, each point certified and
// marked. Truth comes from routes that don't share the corrector: closed forms (the record
// fixtures' folds and Hopf point), fresh steady solves, Newton rechecks at fixed drive, and
// impedance's DC admittance.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/compile.js';
import { solve, newton } from '../src/steady.js';
import { branch, arclengthCertificate } from '../src/branch.js';
import { impedance } from '../src/impedance.js';
import { solution } from '../src/readout.js';
import * as fx from './slice-fixtures.js';
import { mos, openBase } from './stability-fixtures.js';
import { switchDevice, brusselator, bistableAt, brusselatorWindow } from './branch-fixtures.js';
import { FARADAY, GAS_CONSTANT } from '../src/constants.js';
import { compile as publicCompile } from '../src/index.js';
import { ohmic, semiconductor, units } from '../src/kit.js';

function trace(def, records, options) {
  const model = compile(def, records ? { records } : {});
  const start = solve(model, null);
  assert.ok(start.ok, start.reason);
  return { model, start: start.state, r: branch(model, start.state, options) };
}
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol, `${what}: ${a} vs ${b} (tolerance ${tol})`);
const folds = (r) => r.events.filter((e) => e.kind === 'fold');
const hopfs = (r) => r.events.filter((e) => e.kind === 'hopf');

// The switch's S: dy/dt = rate·(y(w² − y²) − δ(V)) with folds at Vc ± halfWidth (closed form).
const S = switchDevice();
const switchTrace = trace(S.def, S.records, { to: 1 });

test('the S-shaped switch: two folds at Vc ± halfWidth, dV/ds = 0 and a real mode 0 within its bar there', () => {
  const { r } = switchTrace;
  assert.ok(r.ok, r.reason);
  assert.equal(r.end, 'reached to (1 V)');
  // along the trace: up to the upper fold (0.5 V), back along the middle leg to 0.3 V, then on
  const f = folds(r);
  assert.deepEqual(f.map((e) => e.located), [true, true]);
  near(f[0].V, S.folds[1], 1e-9, 'the upper fold');
  near(f[1].V, S.folds[0], 1e-9, 'the lower fold');
  assert.equal(r.events.filter((e) => e.kind === 'mismatch').length, 0);
  let strict = 0;
  for (const e of f) {
    // a second route at the fold: the tangent has no drive part, and the pencil's real mode is 0
    near(e.dVds, 0, 1e-10 * S.VT, 'dV/ds at the fold');
    // (a fold's mark decides nothing: its zero mode is within its bar; and where stability's shift
    // at 0 fails, which it can there, the mark says so)
    assert.equal(e.point.growing, null);
    const crit = e.point.stability.modes.reduce((a, m) => (Math.abs(m.re) < Math.abs(a.re) ? m : a));
    if (Math.abs(crit.re) <= crit.error) { assert.equal(crit.im, 0); strict++; }
    else assert.match(e.point.stability.reason, /the shift at .* failed/);
    assert.equal(e.point.certified, 'arclength');
    // and its y is the closed form's double root, ±w/√3
    const y = S.yOf(compile(S.def, { records: S.records }), e.point.state);
    near(Math.abs(y), S.params.w / Math.sqrt(3), 1e-4, 'the fold\'s y');
  }
  assert.ok(strict >= 1, 'stability\'s real mode 0 within its bar at a fold');
});

test('every point: Newton at fixed drive certifies it again, it is a closed-form root, and its mark is that root\'s', () => {
  const { model, r } = switchTrace;
  const roots = new Set();
  for (const p of r.points) {
    // an independent recheck from the point's own state, where it says Newton certified it at
    // fixed drive; beside a fold, where that Jacobian is singular, it says why and that the
    // bordered corrector and the identities did instead (its closed-form root below is the check)
    if (p.certified === 'fixed drive') {
      const again = newton(model, p.state, { V: { left: 0, right: p.V } });
      assert.ok(again.ok, `${p.V} V: ${again.reason}`);
      assert.ok(again.diagnostics.iterations <= 1, `${p.V} V: ${again.diagnostics.iterations} iterations`);
      assert.deepEqual(Object.values(again.diagnostics.identities), [null, null, null]);
    } else {
      assert.equal(p.certified, 'arclength');
      assert.ok(p.fixedReason && S.folds.some((v) => Math.abs(p.V - v) < 1e-3), `an arclength point at ${p.V} V: ${p.fixedReason}`);
    }
    const y = S.yOf(model, p.state), list = S.roots(p.V);
    const k = list.reduce((b, v, j) => (Math.abs(v - y) < Math.abs(list[b] - y) ? j : b), 0);
    near(y, list[k], 1e-9, `y at ${p.V} V`);
    roots.add(list.length === 3 ? k : k === 0 && y > 0 ? 2 : 0);
    // the closed form's count: one growing mode on the middle leg, none on the outer two
    const growing = S.growth(y) > 0 ? 1 : 0;
    if (p.growing !== null) assert.equal(p.growing, growing, `the mark at ${p.V} V (y ${y})`);
  }
  // all three legs were traced
  assert.deepEqual([...roots].sort(), [0, 1, 2]);
  // undecided marks only right beside the folds
  const undecided = r.points.filter((p) => p.growing === null);
  for (const p of undecided) assert.ok(S.folds.some((v) => Math.abs(p.V - v) < 1e-4), `undecided at ${p.V} V`);
});

test('the conserved amounts are fixed along the branch (the switch\'s A + B, the salt\'s ions, the isomers\' total)', () => {
  const salt = trace(fx.salt({ V: 0 }), null, { to: 0.5 });
  const iso = trace(fx.isomers(), null, { to: 0.6 });
  for (const [name, { model, start, r }] of [['switch', switchTrace], ['salt', salt], ['isomers', iso]]) {
    assert.ok(r.ok, `${name}: ${r.reason}`);
    const want = solution(model, start).amounts;
    const laws = model.drive().conserved;
    assert.ok(laws.length > 0, name);
    for (const p of r.points) {
      const have = solution(model, p.state).amounts;
      for (const w of laws) {
        let a = 0, b = 0, size = 0;
        for (const [s, c] of w) { a += c * want[s]; b += c * have[s]; size += Math.abs(c * want[s]); }
        near(b, a, 1e-12 * size, `${name}'s conserved amount at ${p.V} V`);
      }
    }
  }
});

test('the Morse-index accounting: every change in the count of growing modes is a located fold or Hopf point', () => {
  const B = brusselator();
  const bru = trace(B.def, B.records, { to: 0.6 });
  const near2 = bistableAt({ Vc: 0.32, halfWidth: 0.01 });
  const C = brusselator({ extra: near2 });
  const combo = trace(C.def, C.records, { to: 0.6 });
  for (const [name, { r }, want] of [['switch', switchTrace, { fold: 2, hopf: 0 }], ['Brusselator', bru, { fold: 0, hopf: 1 }], ['Brusselator with a fold beside its Hopf', combo, { fold: 2, hopf: 1 }]]) {
    assert.ok(r.ok, `${name}: ${r.reason}`);
    assert.equal(folds(r).length, want.fold, name);
    assert.equal(hopfs(r).length, want.hopf, name);
    assert.equal(r.events.filter((e) => e.kind === 'mismatch').length, 0, name);
    // walk the decided marks: the count changes by exactly what the events between them explain
    let last = 0;
    for (let i = 1; i < r.points.length; i++) {
      if (r.points[i].growing === null) continue;
      const between = r.events.filter((e) => (e.kind === 'fold' || e.kind === 'hopf') && e.between[0] >= last && e.between[1] <= i);
      const nf = between.filter((e) => e.kind === 'fold').length;
      const dN = r.points[i].growing - r.points[last].growing - between.filter((e) => e.kind === 'hopf').reduce((s, e) => s + 2 * e.direction, 0);
      assert.ok(between.every((e) => e.located), `${name}: an unlocated event`);
      assert.ok(Math.abs(dN) <= nf && Math.abs(dN - nf) % 2 === 0, `${name}: ${r.points[last].growing} → ${r.points[i].growing} between ${r.points[last].V} and ${r.points[i].V} V with ${nf} folds`);
      last = i;
    }
  }
});

test('dI/dV along the branch is impedance\'s Y(0), on every leg (a held-voltage pole of Y is no obstacle at DC)', () => {
  const diode = trace(fx.diode(), null, { terminal: 'left', to: 0.6 });
  const base = trace(openBase(), null, { to: 0.8 });
  for (const [name, { model, r }, terminal] of [['switch', switchTrace, 'right'], ['diode', diode, 'left'], ['open-base npn', base, 'right']]) {
    assert.ok(r.ok, `${name}: ${r.reason}`);
    let checked = 0;
    for (const p of r.points.filter((q, i) => i % 3 === 1)) {
      const z = impedance(model, p.state, { terminals: [terminal], omegas: [0] });
      if (!z.ok) continue; // (counted below)
      const Y = z.Y.re[0];
      near(p.dIdV[terminal], Y, 1e-6 * Math.abs(Y) + 1e-12, `${name}'s dI/dV at ${p.V} V`);
      checked++;
    }
    assert.ok(checked >= 4, `${name}: ${checked} points checked`);
  }
});

test('on stable stretches the points are fresh steady solves at the same voltage', () => {
  const diode = trace(fx.diode(), null, { terminal: 'left', to: 0.7 });
  // (between the folds three states share a voltage: the lower leg's fresh solves start from the
  // lower leg at 1 V, which a cold start, on the upper root, wouldn't reach; Newton alone, from there)
  const lowEnd = switchTrace.r.points.at(-1).state;
  for (const [name, { model, r }, terminal, keep, from] of [
    ['switch, upper leg', switchTrace, 'right', (p, i) => p.V < 0.29 && i < folds(switchTrace.r)[0].between[0], null],
    ['switch, lower leg', switchTrace, 'right', (p, i) => p.V > 0.31 && i > folds(switchTrace.r)[1].between[1], lowEnd],
    ['diode', diode, 'left', () => true, null],
  ]) {
    const list = r.points.filter(keep);
    assert.ok(list.length >= 4, `${name}: ${list.length}`);
    for (const p of list) {
      const controls = { V: { left: terminal === 'left' ? p.V : 0, right: terminal === 'right' ? p.V : 0 } };
      const fresh = from ? newton(model, from, controls) : solve(model, null, controls);
      assert.ok(fresh.ok, `${name} at ${p.V} V: ${fresh.reason}`);
      const I = solution(model, fresh.state).terminals[terminal].current;
      near(p.terminals[terminal].current, I, 1e-9 * Math.abs(I) + 1e-9, `${name}'s current at ${p.V} V`);
      let worst = 0;
      for (let k = 0; k < model.layout.n; k++) worst = Math.max(worst, Math.abs((p.state.u[k] - fresh.state.u[k]) + (p.state.uLo[k] - fresh.state.uLo[k])));
      assert.ok(worst < 1e-8, `${name} at ${p.V} V: the states differ by ${worst}`);
    }
  }
});

test('the Brusselator\'s Hopf point at b = 1 + a² (V_H in closed form), at ω = k·a', () => {
  for (const params of [{}, { a: 2, b0: 3, VH: 0.45, k: 5 }]) {
    const B = brusselator(params);
    const { r } = trace(B.def, B.records, { to: 0.7 });
    assert.ok(r.ok, r.reason);
    const h = hopfs(r);
    assert.equal(h.length, 1);
    assert.ok(h[0].located, h[0].note);
    // located to its pair's bar: |Re λ| ≤ its bar, so V_H to that over dRe/dV = kκ/2V_T
    const slope = (B.params.k * B.params.kappa) / (2 * B.VT);
    near(h[0].V, B.hopf, (10 * h[0].error) / slope + 1e-12, 'V_H');
    near(h[0].omega, B.omega, 1e-6 * B.omega, 'ω');
    assert.equal(h[0].direction, 1);
    assert.equal(r.points[0].growing, 0);
    assert.equal(r.points.at(-1).growing, 2);
  }
});

test('mirror and permutation: the same branch', () => {
  const variants = [{ mirrored: true }, { order: 'ABe' }, { order: 'BeA', mirrored: true }];
  const ref = switchTrace.r;
  const I0 = ref.points.at(-1).terminals.right.current;
  for (const v of variants) {
    const D = switchDevice(v), { r } = trace(D.def, D.records, { terminal: D.terminal, to: 1 });
    assert.ok(r.ok, `${JSON.stringify(v)}: ${r.reason}`);
    assert.deepEqual(r.events.map((e) => e.kind), ref.events.map((e) => e.kind), JSON.stringify(v));
    folds(r).forEach((e, j) => near(e.V, folds(ref)[j].V, 1e-11, `${JSON.stringify(v)}: fold ${j}`));
    near(r.points.at(-1).terminals[D.terminal].current, I0, 1e-11 * Math.abs(I0), `${JSON.stringify(v)}: the current at to`);
    // the legs in the same order, by their counts
    const runs = (x) => x.points.map((p) => p.growing).filter((g) => g !== null).filter((g, i, a) => i === 0 || g !== a[i - 1]);
    assert.deepEqual(runs(r), runs(ref), JSON.stringify(v));
  }
  const B = brusselator(), b0 = trace(B.def, B.records, { to: 0.6 }).r;
  for (const v of [{ order: 'YX' }, { mirrored: true }]) {
    const D = brusselator(v), { r } = trace(D.def, D.records, { terminal: D.terminal, to: 0.6 });
    assert.ok(r.ok, r.reason);
    near(hopfs(r)[0].V, hopfs(b0)[0].V, 1e-8, `${JSON.stringify(v)}: V_H`);
    near(hopfs(r)[0].omega, hopfs(b0)[0].omega, 1e-9, `${JSON.stringify(v)}: ω`);
  }
});

test('branches meant to fool it: two folds closer than a step, a narrow S inside one, a Hopf beside a fold', () => {
  // two folds 2 mV apart (the default step reaches 50 mV), then 20 µV, and with a large first step
  // (and S's small in the state too: w = 0.05, legs 0.1 apart in y, 20 mV wide, which only the
  // marks see, its fold's real mode heading for zero; and w = 0.2 at 2 mV without marks, which
  // the corrector's miss and the predictor's distance see)
  for (const [halfWidth, options, w] of [[1e-3, {}], [1e-5, {}], [1e-3, { initialStep: 2, maxDelta: 8 }], [1e-2, {}, 0.05], [1e-3, { stability: false }, 0.2]]) {
    const D = switchDevice({ halfWidth, Vc: 0.4, ...(w && { w }) });
    const { r } = trace(D.def, D.records, { to: 1, ...options });
    assert.ok(r.ok, `${halfWidth}: ${r.reason}`);
    const f = folds(r);
    assert.equal(f.length, 2, `halfWidth ${halfWidth} ${JSON.stringify(options)}: ${f.length} folds`);
    near(f[0].V, D.folds[1], 1e-9, `the upper fold (${halfWidth})`);
    near(f[1].V, D.folds[0], 1e-9, `the lower fold (${halfWidth})`);
  }
  // the Hopf at 0.3 V and a fold 1 mV past it (the S's other fold at 0.3005 V), each located, in order
  const C = brusselator({ extra: bistableAt({ Vc: 0.30075, halfWidth: 0.00025 }) });
  const { r } = trace(C.def, C.records, { to: 0.6 });
  assert.ok(r.ok, r.reason);
  assert.deepEqual(r.events.map((e) => e.kind), ['hopf', 'fold', 'fold', 'end']);
  const slope = (C.params.k * C.params.kappa) / (2 * C.VT); // dRe λ/dV of the pair
  near(r.events[0].V, 0.3, (10 * r.events[0].error) / slope, 'the Hopf');
  near(r.events[1].V, 0.301, 1e-9, 'the fold beside it');
});

test('a leg that turns back through the start lands there; to short of a fold lands before it', () => {
  // from 0.4 V on the upper leg toward 0.6: the fold at 0.5 turns it back along the middle leg,
  // which crosses 0.4 V again
  const D = switchDevice();
  const model = compile(D.def, { records: D.records });
  const at4 = solve(model, solve(model, null).state, { V: { left: 0, right: 0.4 } });
  assert.ok(at4.ok);
  const r = branch(model, at4.state, { to: 0.6 });
  assert.ok(r.ok, r.reason);
  assert.match(r.end, /returned to the starting drive/);
  assert.equal(folds(r).length, 1);
  near(r.points.at(-1).V, 0.4, 1e-15, 'the landing');
  near(D.yOf(model, r.points.at(-1).state), 0, 1e-9, 'on the middle leg (y = 0 at Vc)');
  assert.equal(r.points.at(-1).growing, 1);
  // to just short of the upper fold: no fold, landed on to
  const short = branch(model, at4.state, { to: 0.4999 });
  assert.ok(short.ok, short.reason);
  assert.equal(folds(short).length, 0);
  near(short.points.at(-1).V, 0.4999, 1e-15, 'to');
});

test('a floating region along the branch, and a drive over decades: certified, Kirchhoff, and the slope', () => {
  // the open-base npn: its base an island; each point balances its terminals' currents
  const { model, r } = trace(openBase(), null, { to: 1, stability: false });
  assert.ok(r.ok, r.reason);
  for (const p of r.points) {
    const { left, right } = p.terminals;
    near(left.current + right.current, 0, 1e-6 * Math.abs(right.current) + 1e-20, `Kirchhoff at ${p.V} V`);
  }
  void model;
  // the resistor from 0 to 1 µV and to 10 V: I = σAV/L in the uniform ideal limit, the slope σA/L
  for (const to of [1e-6, 10]) {
    const ND = fx.perCm3(1e16), def = fx.resistor({ V: 0, ND });
    const { r: rr } = trace(def, null, { to, stability: false });
    assert.ok(rr.ok, `${to}: ${rr.reason}`);
    const sigma = (fx.si.Dn * ND * FARADAY * FARADAY) / (GAS_CONSTANT * 300);
    for (const p of rr.points) near(p.dIdV.right, sigma / 1e-6, 1e-9 * sigma / 1e-6, `the slope at ${p.V} V`);
    near(rr.points.at(-1).terminals.right.current, (sigma / 1e-6) * to, 1e-9 * (sigma / 1e-6) * to, `I at ${to} V`);
    // (maxDelta, 8 thermal units a step, sets the pace of a linear device: 387 of them to 10 V)
    assert.ok(rr.points.length < 80, `${rr.points.length} points to ${to} V`);
  }
});

test('no growing mode at equilibrium (1.x\'s branch.test.js:868 asserted one: a sub-grid artefact)', () => {
  for (const [name, def, terminal] of [['diode', fx.diode(), 'left'], ['salt', fx.salt({ V: 0 }), 'right'], ['isomers', fx.isomers({ V: 0 }), 'right'], ['resistor', fx.resistor({ V: 0 }), 'right'], ['MOS', mos(0), 'right']]) {
    const { r } = trace(def, null, { terminal, to: 0.05, maxSteps: 2 });
    assert.equal(r.points[0].V, 0);
    assert.equal(r.points[0].growing, 0, `${name}: ${r.points[0].stability?.reason}`);
  }
});

test('refusals: a bad request or state is a reason; from a fold\'s own state the trace turns back onto its start', () => {
  const model = compile(S.def, { records: S.records }), s = solve(model, null).state;
  assert.match(branch(model, s, { to: 1, terminal: 'middle' }).reason, /no terminal "middle"/);
  assert.match(branch(model, s, {}).reason, /to must be a finite voltage/);
  assert.match(branch(model, s, { to: 0 }).reason, /to is the starting voltage/);
  assert.match(branch(model, { ...s, status: 'stepped' }, { to: 1 }).reason, /must be a steady state/);
  const other = compile(fx.resistor());
  assert.match(branch(other, s, { to: 1 }).reason, /the state is another device's .*carry\(model, state\)/);
  // from the located fold's own state: its fixed-drive certification lands it just inside one of
  // the fold's two legs; toward 1 V and toward 0 V the trace then follows that leg's closed form
  const fold = folds(switchTrace.r)[0].point.state;
  for (const to of [1, 0]) {
    const q = branch(model, fold, { to });
    assert.ok(q.ok, q.reason);
    const upper = S.yOf(model, q.points[0].state) > S.params.w / Math.sqrt(3);
    // upper leg toward 1 V: back at once along the middle leg through the start; toward 0 V: down
    // it to 0 V. Middle leg toward 1 V: through the start at once; toward 0 V: down to the lower
    // fold, then up the lower leg and back through the start (0.5 V), where it lands
    const V0 = q.points[0].V, end = S.yOf(model, q.points.at(-1).state);
    if (to === 1 || !upper) assert.match(q.end, /returned to the starting drive/);
    if (to === 0) assert.equal(folds(q).length, upper ? 0 : 1);
    if (to === 0 && upper) near(end, S.roots(0).at(-1), 1e-9, 'the upper leg at 0 V');
    if (to === 0 && !upper) near(end, S.roots(V0)[0], 1e-9, 'the lower leg back at the start');
  }
});

test('stability: false traces without marks, and maxSteps ends with a reason', () => {
  const { r } = trace(S.def, S.records, { to: 1, stability: false });
  assert.ok(r.ok, r.reason);
  assert.equal(folds(r).length, 2);
  assert.ok(r.points.every((p) => p.stability === null && p.growing === null));
  const few = trace(S.def, S.records, { to: 1, maxSteps: 5 }).r;
  assert.equal(few.ok, false);
  assert.match(few.reason, /maxSteps/);
  assert.equal(few.points.length, 5);
});

test('an unstable window between two Hopf points, narrower than the steps a flat branch takes: both located', () => {
  // (the cold review's case: 0.2711 … 0.3289 V, every mark 0 at 8 points before; and 23 mV, k 1
  // and 100.) The pair's Re λ heading for zero caps the step; the window's marks are 2.
  // (and a window where the pair only just crosses, peak Re 2.5e-5 s⁻¹, 0.7 mV wide: the pair's
  // heading for the axis caps the step, and the pair guard refuses the step it rose and fell in)
  for (const shape of [{ d: 0.05, gap: 0.25 }, { d: 0.0115 }, { d: 0.0115, k: 100 }, { d: 0.005, gap: 0.25 }, { d: 0.05, gap: 0.49995 }, { d: 0.05, gap: 0.49995, k: 100 }]) {
    const B = brusselatorWindow(shape);
    const { r } = trace(B.def, B.records, { to: 0.6 });
    assert.ok(r.ok, `${JSON.stringify(shape)}: ${r.reason}`);
    const h = hopfs(r);
    assert.equal(h.length, 2, `${JSON.stringify(shape)}: ${h.length} Hopf points`);
    h.forEach((e, j) => {
      assert.ok(e.located, e.note);
      near(e.V, B.hopfs[j].V, (10 * e.error) / Math.abs(B.slopeAt(B.hopfs[j].V)) + 1e-12, `${JSON.stringify(shape)}: Hopf ${j}`);
      assert.equal(e.direction, B.hopfs[j].direction);
      near(e.omega, B.omega, 1e-6 * B.omega, 'ω');
    });
    for (const p of r.points) if (p.growing !== null) assert.equal(p.growing, B.reAt(p.V) > 0 ? 2 : 0, `the mark at ${p.V} V`);
    assert.ok(r.points.some((p) => p.growing === 2), 'a point inside the window');
  }
});

test('a pair that approaches the axis and turns back invents no Hopf; a window narrower than step can fall between points', () => {
  for (const eps of [1e-2, 1e-4]) {
    const B = brusselatorWindow({ d: 0.0115, gap: 0.5 * (1 + eps) });
    const { r } = trace(B.def, B.records, { to: 0.6 });
    assert.ok(r.ok, r.reason);
    assert.equal(hopfs(r).length, 0, `gap ${eps}`);
  }
  // 0.1 mV wide: below the default ceiling (span/20, 30 mV here) the window is not covered, and
  // with step below its width it is
  const B = brusselatorWindow({ d: 5e-5 });
  const wide = trace(B.def, B.records, { to: 0.6 }).r;
  assert.ok(wide.ok, wide.reason);
  near(wide.diagnostics.step, 0.03, 1e-15, 'the default ceiling');
  assert.equal(hopfs(wide).length, 0, 'stepped over: the contract\'s stated limit');
  const model = compile(B.def, { records: B.records });
  const at = solve(model, solve(model, null).state, { V: { left: 0, right: 0.2995 } });
  assert.ok(at.ok, at.reason);
  const fine = branch(model, at.state, { to: 0.3005, step: 2e-5 });
  assert.ok(fine.ok, fine.reason);
  assert.equal(hopfs(fine).length, 2, 'with step below its width');
});

test('a Hopf point 10 nV from two folds: refused with the mismatch as its reason, never credited to the folds; a microvolt off, each located', () => {
  // The cold review's combo: the Hopf at 0.3 V, the S's folds at 0.3 ± 10 nV. The path crosses
  // V_H on each leg (hopf, fold, hopf, fold, hopf: 0 → 2 growing), and within those nanovolts
  // the pair is inside its bar. Two folds' ±1 can't explain a pair's +2: a mismatch, not ok.
  // (The review's folds were at ± 1 µV, and refused so while stability's state term took errorBound's
  // 2e-8 RT as its radius; with the state's distance measured, the pair is resolved there and every
  // event located: the stability-bar helper's report)
  const C = brusselator({ extra: bistableAt({ Vc: 0.3, halfWidth: 1e-8 }) });
  const { r } = trace(C.def, C.records, { to: 0.6 });
  assert.equal(r.ok, false);
  assert.match(r.reason, /mismatch at .* V: the growing modes went 0 real \+ 0 in pairs → 0 \+ 2/);
  assert.equal(r.events.filter((e) => e.kind === 'mismatch').length >= 1, true);
  const switchLaw = bistableAt({ Vc: 0.3, halfWidth: 1e-6 });
  const wide = brusselator({ extra: switchLaw });
  const w = trace(wide.def, wide.records, { to: 0.6 }).r;
  assert.ok(w.ok, w.reason);
  assert.deepEqual(w.events.map((e) => e.kind), ['hopf', 'fold', 'hopf', 'fold', 'hopf', 'end']);
  const [lower, upper] = switchLaw.folds;
  const expected = [wide.hopf, upper, wide.hopf, lower, wide.hopf];
  for (const [i, e] of w.events.slice(0, -1).entries()) {
    assert.ok(e.located, `${e.kind} at ${e.V} V: ${e.note}`);
    near(e.V, expected[i], e.kind === 'fold' ? 1e-9 : 1e-8, `${e.kind} event ${i + 1}`);
  }
});

test('the retrace: a mismatch between decided marks is retaken with a quarter of the step, and here explained', () => {
  // the Hopf at 0.3 V inside an S whose folds are at 0.3 ± 0.1 µV: a step that crosses the Hopf and
  // a fold leaves the count unexplained; retaken from the last decided point with smaller steps, each
  // event is located (without the retrace, refused). (The folds were at 0.2999 and 0.3201 V, retraced
  // while stability's bar took errorBound's 2e-8 RT as its state's radius; measured, that one needs
  // no retrace)
  const C = brusselator({ extra: bistableAt({ Vc: 0.3, halfWidth: 1e-7 }) });
  const { r } = trace(C.def, C.records, { to: 0.6 });
  assert.ok(r.ok, r.reason);
  assert.ok(r.diagnostics.refinements >= 1, 'retraced');
  // (the path crosses 0.3 V on each leg: upper, middle, lower)
  assert.deepEqual(r.events.map((e) => e.kind), ['hopf', 'fold', 'hopf', 'fold', 'hopf', 'end']);
});

test('a mark whose stability call lost a shift decides nothing', () => {
  // a shift of 1e300 s⁻¹ fails its solve (its disk carries the reason); the call can still be ok
  // on the other shift, and the mark must not count from it
  const { r } = trace(S.def, S.records, { to: 0.2, stability: { shifts: [0, 1e300] } });
  assert.ok(r.ok, r.reason);
  for (const p of r.points) {
    assert.equal(p.growing, null);
    assert.match(p.stability.reason, /the shift at .* failed/);
  }
});

test('the arclength certificate: only a singular refusal beside a fold, and there Kirchhoff and the cuts bind', () => {
  const clean = { kirchhoff: null, stretches: null, cuts: null };
  const singular = 'the Newton system could not be solved at iteration 0: operator: singular Schur complement';
  // beside a fold (|τ_p| a hundredth of the trace's largest), a singular refusal: certified
  assert.deepEqual(arclengthCertificate({ identities: clean, fixedReason: singular, tauP: 0.01, tauRef: 1 }), {});
  // there, a failing Kirchhoff or cut refuses; a failing stretch is reported, not binding
  assert.match(arclengthCertificate({ identities: { ...clean, kirchhoff: 'Kirchhoff fails' }, fixedReason: singular, tauP: 0.01, tauRef: 1 }).reason, /Kirchhoff fails/);
  assert.match(arclengthCertificate({ identities: { ...clean, cuts: 'isn\'t one flux' }, fixedReason: singular, tauP: 0.01, tauRef: 1 }).reason, /one flux/);
  // (and a slow part: slow-cut.js's verdict, its reason there only where it found one)
  assert.match(arclengthCertificate({ identities: { ...clean, slow: { status: 'fail', reason: 'doesn\'t come to rest' } }, fixedReason: singular, tauP: 0.01, tauRef: 1 }).reason, /come to rest/);
  assert.deepEqual(arclengthCertificate({ identities: { ...clean, slow: { status: 'covered' } }, fixedReason: singular, tauP: 0.01, tauRef: 1 }), {});
  assert.deepEqual(arclengthCertificate({ identities: { ...clean, stretches: 'doesn\'t balance' }, fixedReason: singular, tauP: 0.01, tauRef: 1 }), { inconclusive: 'doesn\'t balance' });
  // a refusal by an identity stays a refusal, beside a fold or not (the re-check's slow switch:
  // 'the stretch … doesn't balance' 0.3 V from a fold came back ok, 8e-7 off its root)
  assert.match(arclengthCertificate({ identities: clean, fixedReason: 'the stretch of eta@0:1 doesn\'t balance', tauP: 0.01, tauRef: 1 }).reason, /not certified at fixed drive/);
  // a singular refusal away from a fold stays one
  assert.match(arclengthCertificate({ identities: clean, fixedReason: singular, tauP: 0.5, tauRef: 1 }).reason, /not beside a fold/);
  // or where branch predicts a fold within reach (its real mode heading for zero)
  assert.deepEqual(arclengthCertificate({ identities: clean, fixedReason: singular, tauP: 0.6, tauRef: 1, foldAhead: true }), {});
  assert.match(arclengthCertificate({ identities: clean, fixedReason: 'the stretch of eta@0:1 doesn\'t balance', tauP: 0.6, tauRef: 1, foldAhead: true }).reason, /not certified/);
  // a fold's own samples are not asked about Newton, and the identities still bind
  assert.deepEqual(arclengthCertificate({ identities: clean, fixedReason: null, tauP: 0, tauRef: 1, sample: true }), {});
  assert.match(arclengthCertificate({ identities: { ...clean, kirchhoff: 'Kirchhoff fails' }, fixedReason: null, tauP: 0, tauRef: 1, sample: true }).reason, /Kirchhoff/);
});

test('an ok result says what it covered and how its points were certified', () => {
  const { r } = switchTrace;
  assert.ok(r.ok);
  near(r.coverage.step, 0.05, 1e-15, 'the ceiling');
  assert.equal(r.coverage.marks, true);
  assert.equal(r.certified.fixedDrive + r.certified.arclength, r.points.length);
  assert.equal(r.certified.arclength, r.points.filter((p) => p.certified === 'arclength').length);
  const off = trace(S.def, S.records, { to: 1, stability: false }).r;
  assert.equal(off.coverage.marks, false);
  assert.match(off.coverage.note, /without marks/);
  // a step set finer than span/400: maxSteps follows it (three per step of the span)
  const fine = trace(fx.resistor({ V: 0 }), null, { to: 1, step: 1e-3, stability: false }).r;
  assert.ok(fine.ok, fine.reason);
  assert.ok(fine.points.length > 400, `${fine.points.length} points`);
});

test('a slow switch: a refusal by an identity is no arclength point (every point on its closed-form root)', () => {
  // the re-check's f1-arc case (rate 1e-28, to 0.1 V): fixed-drive Newton refuses the stretch
  // everywhere; with any refusal taken as the corrector's, 20 of 26 points came back 'arclength'
  // with 'the stretch … doesn't balance', up to 0.3 V from a fold, one 8e-7 off its root
  for (const [rate, to] of [[1e-28, 0.1], [1e-12, 0.1], [1e-9, 1]]) {
    const D = switchDevice({ rate }), { model, r } = trace(D.def, D.records, { to });
    // (at rate 1e-9 fixed-drive Newton is singular from 39 µV before the lower fold: the fold
    // predicted ahead, and the one just located, are what admit the corrector's certificate)
    if (rate === 1e-9) {
      assert.ok(r.ok, r.reason);
      assert.deepEqual(folds(r).map((e) => +e.V.toFixed(9)), [0.5, 0.3]);
    }
    for (const p of r.points) {
      if (p.certified === 'arclength') assert.match(p.fixedReason, /could not be solved|singular/);
      if (!r.ok) continue;
      const y = D.yOf(model, p.state), roots = D.roots(p.V);
      assert.ok(roots.some((v) => Math.abs(v - y) <= 1e-8), `rate ${rate}: ${p.V} V, y ${y}`);
    }
  }
});

test('a tangent whose solve stalls at one exchange budget is solved at another (a 1e17 diode to −2 V, coarse)', () => {
  // the re-check's one native refusal: at −1.574 V the tangent's refined solve came back with
  // backward error 1 at the default exchange budget, every step size alike
  const d0 = fx.diode({ NA: fx.perCm3(1e17), ND: fx.perCm3(1e17) });
  const def = { ...d0, regions: d0.regions.map((r) => ({ ...r, grid: { hmin: (r.length / 1000) * 5, hmax: (r.length / 20) * 2 } })) };
  // (with multipliers, by the retry; with the faces' ties shared the tangent doesn't stall, and
  // has no retry)
  for (const ties of ['multipliers', 'shared']) {
    const model = compile(def, { ties }), start = solve(model, null);
    assert.ok(start.ok, start.reason);
    const r = branch(model, start.state, { terminal: 'left', to: -2, stability: false });
    assert.ok(r.ok, `${ties}: ${r.reason}`);
    near(r.points.at(-1).V, -2, 1e-12, `${ties}: to`);
  }
});

test('every point and every event has the terminal\'s V and I, whatever is held: at a voltage, a current or behind a resistance, with folds, unlocated ones, a mismatch and the end', () => {
  const dev = publicCompile({ T: 300, library: [semiconductor('Si')], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }], grid: { hmin: 4e-9, hmax: 80e-9 } }), rest = dev.solve();
  const cut = { to: 0.6, maxLocate: 1, locateTol: 1e-16 };
  const traces = [...[[rest, 0.4], [dev.solve({ from: rest, I: { right: 0 } }), 50], [dev.solve({ from: rest, V: { right: 0.1 }, R: { right: 1e-3 } }), 0.5]].map(([from, to]) => dev.branch({ from, terminal: 'right', to })), switchTrace.r, trace(switchDevice({}).def, switchDevice({}).records, cut).r];
  const kinds = new Set();
  for (const br of traces) {
    assert.ok(br.points.length > 2, br.reason);
    for (const p of br.points) assert.ok(p.I === p.terminals.right.current && Number.isFinite(p.I), `${p.I} against ${p.terminals.right.current}`);
    for (const e of br.events) { kinds.add(e.located === false ? 'unlocated' : e.kind); assert.ok(Number.isFinite(e.V) && Number.isFinite(e.I), `${e.kind}: ${e.V}, ${e.I}`); }
    const last = br.points.at(-1), end = br.events.at(-1);
    assert.deepEqual([end.kind, end.V, end.I], ['end', last.V, last.I]);
  }
  for (const kind of ['fold', 'end', 'unlocated', 'mismatch']) assert.ok(kinds.has(kind), [...kinds].join());
});
