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
    const cold = ran(advance(compile(saltCell({ V: 0.1, analytic, grid })), null, { V: { right: 0.1 } }, { t1: 1e-4 }), 'a cold start at 0.1 V');
    ran(advance(m0, s0.state, { V: { right: 0 } }, { t1: 1e-4 }), 'held, uncharged');
    const ramp = ran(advance(m0, s0.state, (t) => ({ V: { right: 0.1 * Math.min(1, t / 1e-5) } }), { t1: 1e-4, breakpoints: [1e-5] }), 'a 10 µs ramp');
    for (const h of [1e-12, 1e-15, 1e-18]) ran(advance(m0, s0.state, { V: { right: 0 } }, { t1: 4 * h, step: h }), `uncharged, 4 fixed steps of ${h} s`);
    return [step, cold, ramp].map((r) => solution(m0, r.state).terminals.right.current);
  };
  const [a, r] = [I(true), I(false)];
  ['the step', 'the cold start', 'the ramp'].forEach((what, k) => near(a[k], r[k], 0.012, `${what}'s current at 0.1 ms`));
  near(a[1], a[0], 1e-4, 'a cold start at 0.1 V is the step from rest');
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
