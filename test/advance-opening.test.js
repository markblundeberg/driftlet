// A first step that reads worse shorter (advance's head, "The opening"; 2.0/refusal-fixes, A1). Five calls of
// the promise fuzzer's long run were refused at advance's defaults, each naming the last symptom its halvings
// met, at 1e-19 to 1e-25 s: "half step underflows … singular Schur complement" (echem 5, 13), "… Newton
// stalled at φ" (60), "… local error ratio 1.22e+11" (44), "… local error ratio 1.31" (semi 47, after 1,021
// halvings to the smallest double). Their default first steps, 1.3e-16 to 1.3e-15 s for calls of 0.22 ns to
// 14 ms, sat where a shorter step reads worse, and the controller only halved; every one ran from
// numerics.initialStep 1e-12 (2.0/refusal-audit).
// 1. semi 47, an 83 nm silicon slab at 0 V stepped by 0.64 mV: its 1.31 was no truncation error. The jump's
//    projection and each step's Newton stop one correction apart (7.7e-17 RT of the contact box's drop), so
//    the solves alternate the plate charge by ±1.181e-24 mol/m², at any h: the half steps' current check read
//    that over h against floors that counted neither the plate's motion under the last correction nor the
//    doubling the check applies to the gap. Now the floor counts the motion (step-equation.js), the check
//    doubles its floors with its gap, and a pure two-cycle reads under 1: the first step passes where it
//    begins, at the drawn jump and at a quarter of it (where the floor, ε of the field, is 4× smaller and the
//    cycle the same).
// 2. echem 13 (and echem 5, its Newton stalling at its first step): the step matrix's rounding, a shorter
//    step reading worse as 1/h. Where a shorter step reads no better, the opening tries 4× the longest tried,
//    and on while its estimate rejects, to 1/128 of the room; echem 13 passes at 2.1e-14 s, echem 5 at
//    7.9e-16 s, each held to its promise against the same call at rtol/10 begun at 1e-12 s.
// 3. Where none passes, the refusal says so: the ratios that wouldn't fall, what the longer steps read and
//    what stopped them, and what to change (each remedy named here runs).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';

// semi 47 as drawn: intrinsic Si, both contacts equilibrium, 17 nodes
const slab = () => compile({
  T: 300,
  library: [{
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: { Si: { epsr: 11.9, T: 300, data: { semiconductor: 'Si' }, species: { 'e-': { D: 0.0038777999679653298, mu0: 0, cRef: 47.491417321172015, band: 'conduction' }, 'h+': { D: 0.001163339990389599, mu0: 108468.81037302513, cRef: 51.476711082389244, band: 'valence' } } } },
  }],
  regions: [{ name: 'L0', material: 'Si', length: 8.275647628226208e-08 }],
  contacts: {
    left: { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } },
    right: { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } },
  },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 11240947253.334042 } }],
  grid: { hmin: 2e-09, hmax: 6.89637302352184e-09, ratio: 1.6 },
});

// echem 13 and echem 5 as drawn: a redox cell between two metal leads, a held current from a solve
const ion = (name, z, D, mu0) => [name, { D, mu0 }, { name, z, cRef: 1000 }];
const cell = ({ ions, metal, sigma, length, c0, reaction, grid }) => {
  const reactions = [{ equation: reaction.equation, ...(reaction.fixed && { fixed: reaction.fixed }), k0: reaction.k0, alpha: reaction.alpha }];
  const face = { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions };
  const lead = { V: 0, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 } } };
  return compile({
    T: 300,
    library: [
      { species: ions.map((x) => x[2]), materials: { water: { epsr: 0, species: Object.fromEntries(ions.map((x) => [x[0], x[1]])), T: 300, mu0T: 298.15 } } },
      { species: [{ name: 'e-', z: -1 }], materials: { [metal]: { conductor: { species: 'e-', conductivity: sigma } } } },
    ],
    regions: [{ name: 'metal', material: metal, length: 1e-06 }, { name: 'cell', material: 'water', length, c0 }, { name: 'counter', material: metal, length: 1e-06 }],
    interfaces: { 'metal|cell': face, 'cell|counter': face },
    contacts: { left: lead, right: lead },
    grid,
  });
};
const echem13 = () => cell({
  ions: [ion('Fe3+', 3, 6.335810689350424e-10, -4700), ion('Fe2+', 2, 7.542132260998269e-10, -78900), ion('K+', 1, 2.052844622360725e-09, -283270), ion('NO3-', -1, 1.995150981977567e-09, -111250)],
  metal: 'Pt', sigma: 9523809.523809524, length: 0.00017371764371051324,
  c0: { 'Fe3+': 2.107082986520393, 'Fe2+': 4.569645519866098, 'K+': 10.990561237981815, 'NO3-': 26.45110123727519 },
  reaction: { equation: 'Fe3+ + e- = Fe2+', k0: 0.0010762718579802185, alpha: 0.6815195540897547 },
  grid: { hmin: 2.8952940618418872e-06, hmax: 1.7371764371051324e-05, ratio: 1.5 },
});
const echem5 = () => cell({
  ions: [ion('Ag+', 1, 1.7287112609353477e-09, 77107), ion('Na+', 1, 1.3993330231115009e-09, -261905), ion('SO42-', -2, 1.1171586728738744e-09, -744530)],
  metal: 'Ag', sigma: 63011972.2747322, length: 5.811886456203078e-05,
  c0: { 'Ag+': 49.86203348188013, 'Na+': 18.01925018309641, 'SO42-': 33.94064183248827 },
  reaction: { equation: 'Ag+ + e- = Ag(s)', fixed: { 'Ag(s)': 0 }, k0: 0.012254497806609407, alpha: 0.42407642863690853 },
  grid: { hmin: 9.68647742700513e-07, hmax: 5.811886456203078e-06, ratio: 1.5 },
});
const RT_F = (8.314462618 * 300) / 96485.33212;

test('a 0.64 mV step on an 83 nm slab at 0 V: its first step passes where it begins, at the drawn jump and a quarter of it', () => {
  const dev = slab(), rtol = 3.5196403879178037e-7, rest = dev.solve({ V: { right: 0 } });
  assert.ok(rest.ok, rest.reason);
  for (const jump of [0.000635568, 0.000635568 / 4]) {
    const r = dev.advance({ from: rest, to: 2.24283e-10, V: { right: jump }, rtol });
    assert.ok(r.ok, `jump ${jump}: ${r.reason}`);
    // (the first step, BE, is the call's one step with no history: none of its tries was rejected)
    assert.equal(r.diagnostics.opening, undefined, `jump ${jump}: the first step was grown into, ${JSON.stringify(r.diagnostics.opening)}`);
    assert.equal(r.diagnostics.rejected, 0, `jump ${jump}: ${r.diagnostics.rejected} rejected`);
    // a slab whose carriers all come from its contacts relaxes far inside 0.22 ns: its current is solve()'s
    // at the new V, within its promise (rtol·|I| + currentAtol + its resolution)
    const steady = dev.solve({ V: { right: jump } });
    assert.ok(steady.ok, steady.reason);
    const I = r.terminals.right.current, Is = steady.terminals.right.current;
    assert.ok(Math.abs(I - Is) <= rtol * Math.abs(Is) + 1e-10 + r.terminals.right.currentResolution, `jump ${jump}: ${I} against ${Is}`);
  }
});

// mos 89 of the promise fuzzer (bench/families.js's MOS case 89 on promise.js's coarse grid, its first stair):
// a 0.26 mV step from a held -0.1833 V, whose first step reads worse shorter. The opening tries 4× the longest
// tried and passes at 9.9e-16 s, held to its promise against the same call at rtol/10 begun at 1e-12 s.
// (echem 13 and echem 5 were this test's cases: a held current from a solve, each opening grown. Their first
// step read worse shorter because the jump's start kept the metal's level behind its held current, so the
// face's charge moved at once where a held current passes no impulse; since the start keeps that metal's
// charge, 2.0/oracle-fixes-a, their first step passes where it begins, below.)
test('a first step that reads worse shorter (mos 89): the opening grows into a step that passes, held to its promise', async () => {
  const { families, rng, hash } = await import('../bench/families.js');
  const { def, params: p } = families.mos(rng(hash('mos') + 89));
  def.regions[1].grid = { hmin: p.tox / 3, hmax: p.tox / 2 };
  def.grid = { hmin: 2e-9, hmax: p.L / 12, ratio: 1.6 };
  const dev = compile(def), rtol = 1.8444651168096512e-4, start = dev.solve({ V: { right: -0.183319 } });
  assert.ok(start.ok, start.reason);
  const call = { from: start, to: 0.002194821428571429, V: { right: -0.18358 } };
  const r = dev.advance({ ...call, rtol });
  assert.ok(r.ok, r.reason);
  assert.ok(r.diagnostics.opening?.grown, JSON.stringify(r.diagnostics.opening));
  const ref = dev.advance({ ...call, rtol: rtol / 10, numerics: { initialStep: 1e-12, maxAttempts: 1e6 } });
  assert.ok(ref.ok, ref.reason);
  const { current: I, currentResolution: res } = r.terminals.right;
  assert.ok(Math.abs(I - ref.terminals.right.current) <= rtol * Math.abs(I) + 1e-10 + res, `${I} against ${ref.terminals.right.current}`);
});

test('a held current on a redox cell from a solve (echem 13, echem 5): its first step passes where it begins, held to its promise', () => {
  const cases = [
    ['echem 13', echem13(), -0.00190246, 7.31512e-07, 5.84972e-07, 1.9242500551589417e-07],
    ['echem 5', echem5(), 0, 20.4915, 0.000903835, 2.7950805314656148e-06],
  ];
  for (const [name, dev, V0, I, to, rtol] of cases) {
    const start = dev.solve({ V: { right: V0 } });
    assert.ok(start.ok, `${name}: ${start.reason}`);
    const r = dev.advance({ from: start, to, I: { right: I }, rtol });
    assert.ok(r.ok, `${name}: ${r.reason}`);
    assert.equal(r.diagnostics.opening, undefined, `${name}: ${JSON.stringify(r.diagnostics.opening)}`);
    assert.equal(r.diagnostics.rejected, 0, `${name}: ${r.diagnostics.rejected} rejected`);
    // the second route: the same call at rtol/10, begun at 1e-12 s, its held V within this call's promise,
    // (rtol + atol)·RT/F (measured 8e-17 V and 1.6e-9 V apart)
    const ref = dev.advance({ from: start, to, I: { right: I }, rtol: rtol / 10, numerics: { initialStep: 1e-12, maxAttempts: 1e6 } });
    assert.ok(ref.ok, `${name}, reference: ${ref.reason}`);
    const dV = r.terminals.right.V - ref.terminals.right.V;
    assert.ok(Math.abs(dV) <= (rtol + 1e-7) * RT_F, `${name}: V ${r.terminals.right.V} against ${ref.terminals.right.V}`);
  }
  // (and echem 13 for 0.4 ps, which no first step passed while the start moved the face's charge: "a shorter
  // step read no better (local error ratio 1.72 at 1.31e-15 s …)")
  const dev = echem13(), start = dev.solve({ V: { right: -0.00190246 } });
  const r = dev.advance({ from: start, by: 4e-13, I: { right: 7.31512e-07 }, rtol: 1.9242500551589417e-07 });
  assert.ok(r.ok, r.reason);
});

// Where no first step passes, the refusal says what the steps read, what stopped them, and what to change.
// Its first case, echem 13 for 0.4 ps, passes now (above). This one is the oracle's F8 (2.0/oracle-fixes-b):
// a floating Au gate between two oxides, Cu | 5.6 nm SiO₂ | Au | 3.2 nm SiO₂ | Cu, its faces' capacitances
// 1e3 F/m², the right contact ramped 0 → 0.3 V over 1 ns at rtol 1e-6. The right terminal's current,
// C_series·dV/dt = 1.18e6 A/m², read across a step as its charge's change over h, has a rounding floor
// (its faces' charges are 1e3 F/m² times φ's rounding) that sits above rtol·I for steps under ~1.5e-11 s,
// and the opening's longest first step is 1/128 of the ramp, 7.8e-12 s (its estimate 1.03 there). At
// advance's default rtol it passes. Each remedy the refusal names runs, and lands the gate on the series
// capacitors' closed form: its charge kept, its level ΔV·C_R/(C_L + C_R).
test('where no first step passes, the refusal says what the steps read, what stopped them, and what to change', async () => {
  const { compile, EPS0, FARADAY } = await import('../src/index.js');
  const metal = (s) => ({ conductor: { species: 'e-', conductivity: s } });
  const dL = 5.6e-9, dR = 3.2e-9, Cint = 1e3, dV = 0.3;
  const dev = compile({
    T: 300, species: [{ name: 'e-', z: -1 }],
    materials: { Cu: metal(5.96e7), Au: metal(4.5e7), SiO2: { epsr: 3.9, species: {} } },
    regions: [{ name: 'cuL', material: 'Cu', length: 20e-9 }, { name: 'oxL', material: 'SiO2', length: dL, grid: { hmax: dL / 4 } },
      { name: 'fg', material: 'Au', length: 16e-9 }, { name: 'oxR', material: 'SiO2', length: dR, grid: { hmax: dR / 4 } }, { name: 'cuR', material: 'Cu', length: 20e-9 }],
    interfaces: Object.fromEntries(['cuL|oxL', 'oxL|fg', 'fg|oxR', 'oxR|cuR'].map((k) => [k, { capacitance: { C: Cint, zeroCharge: 0 } }])),
    contacts: { left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' } } },
  });
  const start = dev.solve();
  assert.ok(start.ok, start.reason);
  const call = (o) => dev.advance({ from: start, to: 2e-9, V: { right: { t: [0, 1e-9], values: [0, dV] } }, rtol: 1e-6, ...o });
  const r = call({});
  assert.equal(r.ok, false);
  assert.match(r.reason, /^no first step from t=0 passed: a shorter step read no better \(local error ratio [\d.]+ at [\d.e-]+ s, then [\d.]+ at [\d.e-]+ s\), so what it read was no truncation error, which falls with the step/);
  assert.match(r.reason, /longer steps to 7\.81e-12 s didn't pass either \(least [\d.]+ at 7\.81e-12 s, 1\/128 of the time to the next breakpoint or the call's end/);
  assert.match(r.reason, /: a looser rtol, a numerics\.currentAtol over the current's rounding, or a numerics\.initialStep over 7\.81e-12 s \(where it stopped: /);
  const series = (...c) => 1 / c.reduce((q, x) => q + 1 / x, 0);
  const CL = series((3.9 * EPS0) / dL, Cint, Cint), CR = series((3.9 * EPS0) / dR, Cint, Cint), gate = (dV * CR) / (CL + CR); // 0.190908 V
  for (const o of [{ rtol: 1e-4 }, { numerics: { initialStep: 1e-11 } }, { numerics: { currentAtol: 10 } }]) {
    const fixed = call(o);
    assert.ok(fixed.ok, `${JSON.stringify(o)}: ${fixed.reason}`);
    const g = fixed.region.indexOf(2), V = fixed.mu['e-'][g] / -FARADAY;
    assert.ok(Math.abs(V - gate) <= 1e-6, `${JSON.stringify(o)}: gate at ${V} V, closed form ${gate} V`);
  }
});
