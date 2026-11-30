// Strictly neutral (ε = 0) devices in time: a jump, a cold start, and every step size, by the one rule
// of clusters.js (a closed charge cluster's Gauss row becomes its charge continuity where Gauss
// can't set its potential: at h = 0 in a jump's projection, and in a step too short for its
// transport to pin it). Each against its resolved twin (ε = 78.3 on the grid), to the analytic
// layer's model error. (Before, the HH review's finding 1: every step of the drive, a cold start,
// adaptive steps at a held current, and anything from the uncharged salt cell were refused.)
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { advance } from '../src2/advance.js';
import { saltCell } from './diffuse-fixtures.js';
import * as H from './hh-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const GRID = { analytic: { hmin: 5e-9, hmax: 1e-7 }, resolved: { hmin: 1e-10, hmax: 1e-7, ratio: 1.15 } };
const ran = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; };

test('the blocking salt cell in time, analytic against resolved: a step from rest, a cold start, an uncharged hold, a ramp, and fixed steps down to 1e-18 s', () => {
  // the analytic layer has no thickness: its bulk resistor spans the whole cell, the resolved one's
  // shorter by its layers (~3λ_D/L = 0.9% at 10 mol/m³, L = 1 µm a side), the size of the gap here
  const I = (analytic) => {
    const grid = GRID[analytic ? 'analytic' : 'resolved'], m0 = compile(saltCell({ V: 0, analytic, grid })), s0 = solve(m0, null);
    const step = ran(advance(m0, s0.state, { V: { right: 0.1 } }, { t1: 1e-4 }), 'a 0.1 V step from rest');
    const m1 = compile(saltCell({ V: 0.1, analytic, grid }));
    const cold = ran(advance(m1, null, { V: { right: 0.1 } }, { t1: 1e-4 }), 'a cold start at 0.1 V');
    ran(advance(m0, s0.state, { V: { right: 0 } }, { t1: 1e-4 }), 'held, uncharged');
    const ramp = ran(advance(m0, s0.state, (t) => ({ V: { right: 0.1 * Math.min(1, t / 1e-5) } }), { t1: 1e-4, breakpoints: [1e-5] }), 'a 10 µs ramp');
    for (const h of [1e-12, 1e-15, 1e-18]) ran(advance(m0, s0.state, { V: { right: 0 } }, { t1: 4 * h, step: h }), `uncharged, 4 fixed steps of ${h} s`);
    // (each read on its own device: the cold start's is the 0.1 V definition's, read through m0 it was
    // another device's state, refused now, solution(): carry.js)
    return [[m0, step], [m1, cold], [m0, ramp]].map(([m, r]) => solution(m, r.state).terminals.right.current);
  };
  const [a, r] = [I(true), I(false)];
  ['the step', 'the cold start', 'the ramp'].forEach((what, k) => near(a[k], r[k], 0.012, `${what}'s current at 0.1 ms`));
  near(a[1], a[0], 1e-4, 'a cold start at 0.1 V is the step from rest');
});

test('the charged salt cell at tiny steps: 1 mV past 0.25 V, the instant\'s current keeps its digits from 1e-16 down to 1e-20 s, a 2:1 salt too', () => {
  // (the 2B faces review's finding 8: the conduction current was 2.6e-4 off at h = 1e-16 s and 10% off
  // at 1e-18, CaCl₂ 85% at 1e-20: a diffuse layer's finite change was after − before of two
  // excesses of the layer's size, which a step that short moves by a part in 1e15. Now a small
  // step's change is the path integral of the layer's slopes, kernels/path.js.) At these times
  // nothing but the bulk's resistance answers the jump, so the current is the instant's, the same
  // at every h. NaCl's conduction is that current to the digit. CaCl₂'s split into conduction and
  // displacement isn't: the bath box's neutrality is solved to its rounding, and that residue's
  // change over h shows as a displacement that a strictly neutral cell hasn't got. It stays
  // within currentResolution, which says so, and the total keeps its digits.
  for (const ions of [[['Na+', 1, 10], ['Cl-', -1, 10]], [['Ca2+', 2, 10], ['Cl-', -1, 20]]]) {
    const m = compile(saltCell({ ions, V: 0.25, grid: GRID.analytic })), s = solve(m, null);
    ran(s, 'at rest at 0.25 V');
    const at = (h) => ran(advance(m, s.state, { V: { right: 0.251 } }, { t1: 4 * h, step: h }), `4 fixed steps of ${h} s`).state.terminals;
    // (the instant's current: by 4e-16 s the cell's RC, ~µs, has decayed it by 1e-10; by 4e-12 s by 5e-6)
    const ref = at(1e-16).right.current;
    for (const h of [1e-17, 1e-18, 1e-19, 1e-20]) {
      const t = at(h);
      near(t.right.current, ref, 1e-9, `${ions[0][0]}, h ${h}: the right terminal's current`);
      near(-t.left.current, ref, 1e-9, `${ions[0][0]}, h ${h}: the left's`);
      if (ions[0][1] === 1) near(t.right.conduction, ref, 1e-9, `NaCl, h ${h}: its conduction`);
      else assert.ok(Math.abs(t.right.displacement) <= t.right.currentResolution, `CaCl₂, h ${h}: the split's residue within currentResolution`);
    }
  }
});

test('the analytic axon in time: a current step from rest, a held current adaptively, a clamp step, a cold start (its harness: axon.test.js)', () => {
  // the two devices rest 0.33 mV apart (the analytic layer's model error at the membrane); the
  // 0.2 A/m² step's rise from rest agrees to 1% at 50 µs
  const rise = (analytic) => {
    const m = compile(H.axon({ I: 0, analytic })), s = solve(m, null), V0 = solution(m, s.state).terminals.right.V;
    const a = ran(advance(m, s.state, { I: { right: 0.2 } }, { t1: 5e-5 }), 'a 0.2 A/m² step');
    ran(advance(m, s.state, { I: { right: 0 } }, { t1: 1e-3 }), 'held at its current, adaptive');
    ran(advance(m, null, { I: { right: 0.2 } }, { t1: 5e-5 }), 'a cold start at a held current');
    const vm = compile(H.axon({ right: { V: V0 }, analytic })), vs = solve(vm, null);
    ran(advance(vm, vs.state, { V: { right: V0 + 1e-6 } }, { t1: 1e-3 }), 'a 1 µV clamp step');
    ran(advance(vm, null, { V: { right: V0 } }, { t1: 1e-3 }), 'a cold start, held at a voltage');
    return solution(m, a.state).terminals.right.V - V0;
  };
  near(rise(true), rise(false), 0.02, 'the rise 50 µs after a 0.2 A/m² step');
});
