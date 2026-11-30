// A thyristor's S (Wave 2A, A3): a pnpn with SRH (recombination-fixtures' thyristor, on its ×2
// grid, 238 nodes), its folds located by branch and checked against 1.26 on the same grid.
//
// The S is the model's, not the grid's: on grids ×2 … /8 (238 to 2234 nodes; 2.0 and 1.26 alike,
// to 3e-8 in V on each) breakover runs 10.673, 11.141, 11.271, 11.243, 11.247 V and the holding
// point 0.457035 … 0.457484 V (~/.cache/driftlet-claude/2.0/recombination/REPORT.md). This grid's
// folds are its own discrete answers: breakover 5% below the resolved ~11.245 V, the holding
// point 1e-3 below ~0.45748 V.
//
// The S is current-controlled: V(I) is single-valued, so a trace in current passes it as ordinary
// points, and its folds are in V: the holding point (the on-state's lowest V) and breakover (the
// blocking leg's highest). Held at a voltage, the on-state and the blocking leg are stable and the
// negative-resistance leg between them grows one real mode; at each fold stability's mark changes
// by one. To start a voltage trace on the on-state (a cold solve at its V lands on the blocking
// leg, which reaches every V below breakover), advance switches the device on, with a ramp above
// breakover and back.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';
import { thyristor } from './recombination-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const SCALE = 2;
// 1.26.0 on the same definition and grid (~/.cache/driftlet-claude/2.0/recombination,
// thy126-vtrace2.mjs: the same two voltage traces; its breakover fold is reported unlocated)
const REF = { hold: { V: 0.4570350188933118, I: 1.2524502754595934 }, breakover: { V: 10.672680311246745, I: 0.07162204785576355 } };

// The two voltage traces, chained: from the on-state at V1 down to the holding fold and back up the
// negative-resistance leg to V1; from there up to breakover and down the blocking leg to V1.
export function traceS(opts = {}) {
  const side = opts.mirrored ? 'right' : 'left', V1 = 0.6, TOP = 11.6 + 0.5 * (SCALE - 1), T = 1e-6;
  const m = compile(thyristor({ ...opts, scale: SCALE, drive: { V: 0 } }));
  const s0 = solve(m, null);
  assert.ok(s0.ok, s0.reason);
  const v = (t) => (t < T ? TOP * t / T : t < 3 * T ? TOP : t < 4 * T ? TOP + (V1 - TOP) * (t - 3 * T) / T : V1);
  const a = advance(m, s0.state, (t) => ({ V: { [side]: v(t) } }), { t1: 8 * T, breakpoints: [T, 3 * T, 4 * T] });
  assert.ok(a.ok, a.reason);
  const on = solve(m, a.state, { V: { [side]: V1 } });
  assert.ok(on.ok, on.reason);
  const legs = [];
  let start = on.state;
  for (const to of opts.holdOnly ? [0.1] : [0.1, 12]) {
    const r = branch(m, start, { terminal: side, to });
    assert.ok(r.ok, r.reason);
    legs.push(r);
    start = r.points.at(-1).state;
  }
  // each fold's current from steady at its V, warm from its own state (the truth the fold point's
  // reported current is held to: see the first test)
  const folds = legs.flatMap((r) => r.events.filter((e) => e.kind === 'fold')).map((e) => {
    const re = solve(m, e.point.state, { V: { [side]: e.V } });
    assert.ok(re.ok, re.reason);
    return { ...e, I: solution(m, re.state).terminals[side].current };
  });
  return { m, side, on, legs, folds };
}

// (the unmirrored trace, once: two tests read it)
let plain = null;
const reference = () => (plain ??= traceS());

const growingRuns = (points) => points.reduce((out, p) => (out.length && out.at(-1) === p.growing ? out : [...out, p.growing]), []);

test('the thyristor\'s S held at a voltage: both folds located against 1.26 on its grid, the mark changing by one at each', () => {
  const { legs, folds } = reference();
  const [down, up] = legs;
  assert.equal(down.end, 'returned to the starting drive (0.6 V)');
  assert.equal(up.end, 'returned to the starting drive (0.6 V)');
  assert.equal(folds.length, 2);
  const [hold, breakover] = folds;
  for (const [f, ref, name] of [[hold, REF.hold, 'holding'], [breakover, REF.breakover, 'breakover']]) {
    assert.ok(f.located, `${name}: located`);
    near(f.V, ref.V, 1e-9, `${name}: V`);
    near(f.I, ref.I, 1e-4, `${name}: I (to the fold's own definition in I: V is quadratic there)`);
  }
  assert.equal(hold.direction, 1, 'past the holding point a mode grows');
  // the legs: the on-state stable, the negative-resistance leg one growing mode, the blocking leg
  // stable (an undecided mark only at a fold's neighbourhood, where the critical mode is within its bars)
  const decided = (r) => growingRuns(r.points).filter((g) => g !== null);
  assert.deepEqual(decided(down), [0, 1], 'on-state, then the negative-resistance leg');
  assert.deepEqual(decided(up), [1, 0], 'the negative-resistance leg, then the blocking leg');
  // the three legs' slopes: dI/dV > 0 on the on-state and the blocking leg, < 0 between
  const slope = (r, k) => (r.points[k + 1].terminals.left.current - r.points[k].terminals.left.current) / (r.points[k + 1].V - r.points[k].V);
  assert.ok(slope(down, 0) > 0 && slope(up, up.points.length - 2) > 0, 'the on-state and the blocking leg rise');
  assert.ok(slope(up, 2) < 0, 'the negative-resistance leg falls');
  assert.ok(breakover.V > 20 * hold.V && breakover.I < hold.I / 10, 'breakover well above the holding point, at a far smaller current');
  // A located fold's point is certified to the bordered corrector's tolerance (stepTol; its
  // errorBound 2·stepTol). Its terminal current, read at the anode's contact box where the p⁺
  // emitter's majority drift and diffusion cancel, carried that error amplified: 1% off at
  // breakover (0.0709891 for 0.0716207 A/m²), 6.8e-5 at holding. Read at the cut of least
  // conductance (terminal-cuts.js cutReader), it is steady's at the fold's V.
  for (const [f, name] of [[hold, 'holding'], [breakover, 'breakover']]) near(f.point.terminals.left.current, f.I, 1e-8, `${name}: the fold point's reported current against steady's at its V`);
});

test('traced in current, the S has no fold: the holding point is an ordinary point, at the voltage trace\'s fold', () => {
  const m = compile(thyristor({ scale: SCALE, drive: { I: 1.6 } })), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const r = branch(m, s.state, { terminal: 'left', to: 1.0, step: 0.01 });
  assert.ok(r.ok, r.reason);
  assert.equal(r.events.filter((e) => e.kind === 'fold').length, 0, 'no fold in I');
  const k = r.points.reduce((best, p, j) => (p.V < r.points[best].V ? j : best), 0);
  assert.ok(k > 0 && k < r.points.length - 1, 'V passes through a minimum');
  near(r.points[k].V, REF.hold.V, 2e-6, 'its lowest V, sampled every 0.01 A/m², vs the holding fold');
  // the on-state above it: stability's mark at a held current (the negative-resistance leg's marks
  // there are undecided: the modes it finds decay, but its bounded search can't certify the count)
  assert.equal(r.points[0].growing, 0);
});

test('the thyristor mirrored, and with its carriers listed the other way round: the same folds', () => {
  const ref = reference();
  for (const opts of [{ mirrored: true }, { reversedSpecies: true, holdOnly: true }]) {
    const { folds } = traceS(opts);
    folds.forEach((f, k) => {
      near(f.V, ref.folds[k].V, 1e-9, `${JSON.stringify(opts)}: fold ${k}'s V`);
      near(Math.abs(f.I), Math.abs(ref.folds[k].I), 1e-6, `${JSON.stringify(opts)}: fold ${k}'s I`);
      // (a direction is 0 where a mark beside the fold has its critical mode within its bar: the
      // mirror is the same device only to rounding, which moves a trace's steps and so its marks)
      if (f.direction !== 0 && ref.folds[k].direction !== 0) assert.equal(f.direction, ref.folds[k].direction);
    });
  }
});
