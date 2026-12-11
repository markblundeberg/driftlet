// A liquid junction from its first instant (round 24's cold agent): 0.1 M HCl | 0.1 M NaCl, a sharp c0
// step between two strictly neutral (ε = 0) water regions, Cl⁻-reversible electrodes at the ends of a
// closed cell, the right one at I = 0, a cold advance.
// 1. The documented trace (1e-6 mol/m³ beside 0.1 M) refused at t = 0. The seeded start pinned the open
//    electrode at its V at rest, the closed cell's steady state, which is complete mixing (meter 0), so
//    the c0 step was projected 31 mV off its own current balance and the first steps had to jump it
//    back, Newton stalling at the step's node down to 4e-21 s. An electrode that stores nothing (no
//    plate, its boxes strictly neutral) has an algebraic V: the projection now solves it from its
//    current's balance at the seeds, its rest V only the guess.
// 2. The refusal's advice ("dev.solve({ V: … }) at the drive and advance from its result"), followed,
//    started from the mixed cell and read 0.000 mV at every time, ok. Where the c0 written has a shape (a
//    step, a profile) the refusal now says a steady solve isn't this start, and names what starts a sharp
//    step gently, each of which runs.
// 3. Row 0 read that pinned state: meter 0, and at 100 | 10 mM Δφ = −59 mV, no state of the junction.
//    It is now the c0's own state, continuous with the first recorded instant.
// 4. Every good run warned advance.split-unread, NaN conduction and displacement at open circuit: the
//    electrodes' charge readbacks sit in strictly neutral boxes, zero at every instant, so their
//    displacement is 0 and their current all conduction, read so without a Ramo weight.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { aqueous } from '../src/kit.js';

// the cold agent's device (round24/b/lj.mjs), shorter: H of solution each side of the step
function closed({ cL = 100, cR = 100, M = 'Na+', H = 3e-3, trace = 1e-6, grid = { hmin: 1e-6, hmax: 50e-6, ratio: 1.1 }, c0 } = {}) {
  const lib = aqueous(['H+', M, 'Cl-'], { epsr: 0 });
  const electrode = (drive) => ({ terminal: 'Cl-', species: { 'Cl-': 'equilibrium' }, phi: 'bulk', ...drive });
  return {
    T: 298.15, library: [lib],
    regions: [
      { name: 'HCl', material: 'water', length: H, c0: c0?.[0] ?? { 'H+': cL, [M]: trace, 'Cl-': cL + trace } },
      { name: 'MCl', material: 'water', length: H, c0: c0?.[1] ?? { 'H+': trace, [M]: cR, 'Cl-': cR + trace } },
    ],
    contacts: { left: electrode({ V: 0 }), right: electrode({ I: 0 }) },
    grid,
  };
}
const meter = (r, k) => r.trace.terminals.right.V[k] - r.trace.terminals.left.V[k];
const probes = (H) => [{ x: 0, quantity: 'phi' }, { x: 2 * H, quantity: 'phi' }];

test('1. a 1e-6 trace beside 0.1 M at a sharp step runs from its c0, on the free junction\'s voltage', () => {
  const H = 3e-3, r = compile(closed({ H })).advance({ to: 1, record: { times: [1e-6, 1] } });
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.start, 'seeds');
  // (the freely spreading junction, 30.921 mV at 1 s from the cold agent's own explicit finite-volume
  // Nernst–Planck solver, round24/b/own_run.mjs, N = 400 per 5 mm; below Lewis–Sargent's constrained
  // 31.213 mV, since Cl⁻ doesn't stay uniform across a free boundary)
  assert.ok(Math.abs(meter(r, 2) - 30.921e-3) < 0.02e-3, `${meter(r, 2) * 1e3} mV at 1 s`);
});

test('3. row 0 of the cold advance is the c0\'s own state: the junction\'s voltage at once, continuous with its first instant', () => {
  // at 100 | 100 mM, Lewis–Sargent: zero current with Cl⁻ uniform gives Δφ = V_T ln((D_H + D_Cl)/(D_Na + D_Cl))
  // across any mixing profile (the integral of dψ = −(D_H − D_Na)·df / ((D_H − D_Na)·f + D_Na + D_Cl) over
  // the H⁺ fraction f), so across the step's few cells too, and the electrodes, at equal Cl⁻, add nothing
  const H = 1e-3, lib = aqueous(['H+', 'Na+', 'Cl-'], { epsr: 0 }).materials.water.species, VT = 8.314462618 * 298.15 / 96485.33212;
  const LS = VT * Math.log((lib['H+'].D + lib['Cl-'].D) / (lib['Na+'].D + lib['Cl-'].D));
  const eq = compile(closed({ H, trace: 1e-4 })).advance({ to: 1e-9, record: { times: [1e-9] } });
  assert.ok(eq.ok, eq.reason);
  assert.equal(eq.trace.t[0], 0);
  // (row 0 had read 0, the open electrode pinned at the closed cell's mixed rest)
  assert.ok(Math.abs(meter(eq, 0) - LS) < 0.002e-3, `row 0 ${meter(eq, 0) * 1e3} mV against Lewis–Sargent's ${LS * 1e3}`);
  // at 100 | 10 mM the meter is Δφ plus the electrodes' V_T ln(c_L/c_R) of Cl⁻: row 0 had read meter 0 and
  // Δφ −59.159 mV; now the c0's state, its next instant's within 0.01 mV
  const r = compile(closed({ H, cL: 100, cR: 10, trace: 1e-4 })).advance({ to: 1e-6, record: { times: [1e-9, 1e-6], probes: probes(H) } });
  assert.ok(r.ok, r.reason);
  const dphi = (k) => r.trace.probes[1][k] - r.trace.probes[0][k];
  assert.ok(Math.abs(meter(r, 0) - meter(r, 1)) < 0.01e-3, `row 0 ${meter(r, 0) * 1e3} mV, at 1 ns ${meter(r, 1) * 1e3}`);
  assert.ok(Math.abs(meter(r, 0) - dphi(0) - VT * Math.log((100 + 1e-4) / (10 + 1e-4))) < 1e-9, `meter ${meter(r, 0)}, Δφ ${dphi(0)}`);
  assert.ok(dphi(0) > 0.04, `Δφ ${dphi(0) * 1e3} mV`);
});

test('4. an open-circuit electrode in a strictly neutral cell reads conduction = current and displacement 0, with no warning', () => {
  const H = 1e-3;
  for (const I of [0, 1]) {
    const r = compile(closed({ H, trace: 1e-4 })).advance({ to: 1e-3, I: { right: I } });
    assert.ok(r.ok, r.reason);
    assert.deepEqual(r.warnings.map((w) => w.code), [], JSON.stringify(r.warnings));
    for (const name of ['left', 'right']) {
      const T = r.terminals[name];
      assert.equal(T.displacement, 0, `${name} at I = ${I}: displacement ${T.displacement}`);
      assert.equal(T.conduction, T.current, `${name} at I = ${I}: conduction ${T.conduction}, current ${T.current}`);
    }
    assert.equal(r.terminals.right.current, I);
  }
});

test('2. a refusal from a shaped c0 doesn\'t offer a steady solve as its start, and what it names starts the step and runs', () => {
  // 1 M | 1 M on a coarse grid: the first steps stall beside the step (the open electrode's V barely held
  // by its row at sub-femtosecond steps)
  const H = 5e-3, coarse = { hmin: 1e-6, hmax: 2e-4, ratio: 1.3 }, at = { cL: 1000, cR: 1000, H };
  const r = compile(closed({ ...at, grid: coarse })).advance({ to: 1 });
  assert.equal(r.ok, false);
  assert.doesNotMatch(r.reason, /solve\(\{|solve\(model|at the drive and advance/);
  assert.match(r.reason, /the start is the c0 written, and a steady solve isn't it: solve\(\) keeps each sealed stretch's total, not the shape c0 gives it, so a closed cell comes out mixed\. Where the first steps stall beside a sharp step in c0, spread the step over a few cells as a c0 table, or give the grid coarser cells there, a larger hmin: either starts more gently\)$/);
  // (what the old advice made of it: the steady solve mixes the closed cell, Na⁺ 500 mol/m³ at both ends)
  const s = compile(closed({ ...at, grid: coarse })).solve();
  assert.ok(s.ok, s.reason);
  assert.ok(Math.abs(s.c['Na+'][0] - 500) < 1e-6 && Math.abs(s.c['Na+'].at(-1) - 500) < 1e-6);
  // each remedy named runs, on the free junction's voltage (30.92 mV)
  const xs = Array.from({ length: 2001 }, (_, k) => (k * 2 * H) / 2000), w = 3e-6;
  const s0 = (x) => 0.5 * (1 + Math.tanh((x - H) / w)), tab = (f) => ({ x: xs, values: xs.map(f) });
  const hp = (x) => 1e-6 + 1000 * (1 - s0(x)), na = (x) => 1e-6 + 1000 * s0(x);
  const spread = { 'H+': tab(hp), 'Na+': tab(na), 'Cl-': tab((x) => hp(x) + na(x)) };
  for (const [what, def] of [['spread', closed({ ...at, grid: coarse, c0: [spread, spread] })], ['hmin 10 µm', closed({ ...at, grid: { ...coarse, hmin: 1e-5 } })]]) {
    const q = compile(def).advance({ to: 1, record: { times: [1] } });
    assert.ok(q.ok, `${what}: ${q.reason}`);
    assert.ok(Math.abs(meter(q, 1) - 30.921e-3) < 0.02e-3, `${what}: ${meter(q, 1) * 1e3} mV at 1 s`);
  }
});
