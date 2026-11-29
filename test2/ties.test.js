// The ties prototype (src2/ties.js, compile's ties option): face ties as shared unknowns with summed
// rows against multipliers, on the slice's faces. The same device, both ways: the same steady state,
// the same leading modes and admittance, the flux read back as exactly as the multiplier held it.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { stability } from '../src2/stability.js';
import { impedance } from '../src2/impedance.js';
import { solution } from '../src2/readout.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { tieReadback } from '../src2/ties.js';
import * as fx from './slice-fixtures.js';
import { mos, openBase } from './stability-fixtures.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const both = (def) => ['multipliers', 'shared'].map((ties) => { const m = compile(def, { ties }); const s = solve(m, null); assert.ok(s.ok, `${ties}: ${s.reason}`); return { m, s: s.state }; });

test('shared ties: the diode\'s three ties become shared unknowns, the same state and currents', () => {
  const [a, b] = both(fx.diode({ Va: 0.3 }));
  assert.equal(b.m.sharedTies.length, 3); // e⁻, h⁺ and φ̂ at the one face
  assert.equal(b.m.layout.channels.filter((c) => c.slot >= 0 && !c.law).length, 0, 'no multiplier left');
  assert.equal(a.m.layout.n - b.m.layout.n, 6); // three multipliers and R's three tied unknowns
  const Ia = solution(a.m, a.s).terminals, Ib = solution(b.m, b.s).terminals;
  near(Ib.left.current, Ia.left.current, 1e-12, 'current');
  // R's removed unknowns read as L's in the profile (φ̂ with the face's dipole, 0 here)
  const pa = solution(a.m, a.s), pb = solution(b.m, b.s);
  for (let g = 0; g < pa.phi.length; g++) near(pb.phi[g], pa.phi[g], 1e-10, `φ at node ${g}`);
});

test('the flux and D read back from either side as exactly as the multiplier held them', () => {
  for (const Va of [0.3, -1]) {
    const [a, b] = both(fx.diode({ Va }));
    const ws = evaluate(b.m, b.s.u, b.s.uLo, Float64Array.from(b.s.driveSample), workspace(b.m));
    for (const t of tieReadback(b.m, ws)) {
      const k = a.m.layout.slotOf.get(t.kind === 'phi' ? 'face@0:D' : `face@0:N:${t.species}`);
      const held = a.s.u[k] + a.s.uLo[k];
      near(t.value, held, 1e-12, `${t.kind} ${t.species ?? ''} at ${Va} V`);
      assert.ok(t.spread <= 1e-12 * Math.abs(t.value), `the two sides agree: ${t.spread}`);
    }
  }
});

test('shared ties keep the leading modes and the admittance (diode, MOS, open-base npn)', () => {
  for (const [name, def, terminal] of [['diode', fx.diode({ Va: 0.3 }), 'left'], ['MOS', mos(0.8), 'right'], ['npn', openBase(), 'right']]) {
    const [a, b] = both(def);
    const sa = stability(a.m, a.s, {}), sb = stability(b.m, b.s, {});
    assert.ok(sa.ok && sb.ok, `${name}: ${sa.reason ?? sb.reason}`);
    sa.modes.forEach((q, j) => near(sb.modes[j].lambda.re, q.lambda.re, 1e-9, `${name} mode ${j}`));
    const za = impedance(a.m, a.s, { terminals: [terminal], omegas: [0, 1, 1e6] }), zb = impedance(b.m, b.s, { terminals: [terminal], omegas: [0, 1, 1e6] });
    assert.ok(za.ok && zb.ok, name);
    for (let q = 0; q < 3; q++) near(Math.hypot(zb.Y.re[q], zb.Y.im[q]), Math.hypot(za.Y.re[q], za.Y.im[q]), 1e-10, `${name} |Y| at ω index ${q}`);
  }
});

test('kept as a multiplier: a tie whose flux another law reads', () => {
  // a record channel whose rate reads the face's electron flux (an input on its slot)
  const reader = (recs) => [...recs, { id: 'reader', unknowns: [], stores: [], holds: [], ties: [], channels: [
    { id: 'r', carries: 'species', nu: [['eta@3:0', 1]], law: { name: 'reads a flux', arity: 1, value: (p, x, s) => { s[0] = 0; return 0; } }, params: [], work: { by: 'drive', name: 'test' }, inputs: [{ terms: [['face@0:N:0', 1]] }] }] }];
  const m = compile(fx.diode(), { ties: 'shared', records: reader, checkGauge: false }); // (a one-ended test channel: no gauge to keep)
  assert.ok(m.keptTies.some((k) => /faceN@0:0/.test(k.id) && /reads its flux/.test(k.why)), JSON.stringify(m.keptTies));
  assert.ok(m.layout.slotOf.has('face@0:N:0'), 'its multiplier stays');
  assert.equal(m.sharedTies.length, 2, 'the hole tie and φ̂ are still shared');
});

test('grouped: one interface block per face, the same equations', () => {
  const def = fx.chargedWell(12);
  const a = compile(def), g = compile(def, { ties: 'grouped' });
  assert.equal(a.layout.sizes.length - g.layout.sizes.length, 2 * 4); // four faces, three blocks become one
  assert.equal(g.layout.n, a.layout.n);
  const sa = solve(a, null), sg = solve(g, null);
  near(solution(g, sg.state).terminals.right.current, solution(a, sa.state).terminals.right.current, 1e-12, 'current');
});
