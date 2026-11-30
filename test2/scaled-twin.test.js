// The scaled twin (test2/consistency.js scaledTwin, the 2C review's instrument): a device through a
// uniform cross-section a against the planar one, at a from 1e-12 to 1e3 m², through every driver.
// The verdicts must be the planar ones and every total a times the planar density: each test here
// is a place a tolerance or a threshold read a per-area number against a total.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, newton } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { scaledTwin } from './consistency.js';
import { T298, chargedWell } from './slice-fixtures.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';

const RT = GAS_CONSTANT * T298, AREAS = [1e-12, 1e-6, 1, 1e3];

// the settle review's N8: a dead end behind a barrier B RT high, stepped warm 0 → 0.1 V; Newton from
// the old state leaves the well where it was, which the cut identity refuses (it can't be solved in
// the slice)
const deadEnd = (B) => {
  const mat = (m) => ({ epsr: 78, species: { 'X+': { D: 1e-9, mu0: m, cRef: 1000 } } });
  const reg = (material) => ({ material, length: 1e-7, fixedCharge: -1 * F, c0: { 'X+': 1 } });
  return { T: T298, species: [{ name: 'X+', z: 1 }], materials: { lead: mat(0), barrier: mat(B * RT) },
    regions: [reg('lead'), reg('barrier'), reg('lead')], interfaces: Array(2).fill({ dipole: 0 }),
    contacts: { left: { V: 0, terminal: 'X+', phi: 'bulk', species: { 'X+': 'equilibrium' } }, right: { V: 0, phi: 'pinned', zeroCharge: 0 } } };
};

test('steady\'s cut identity reads a cut\'s conductance in its flux\'s units: newton() refuses a dead end left 0.1 V off at every cross-section', () => {
  // (a cut's conductance was summed per area against a total flux: through a ≤ 1e-6 m² newton()
  // certified the well at 0 V for 0.1 V, the 2C review's finding 1; solve() lands right throughout)
  for (const B of [50, 60]) {
    for (const a of AREAS) {
      const m = compile(scaledTwin(deadEnd(B), a)), g = m.spec.grid, mid = (g.regionStart[2] + g.regionEnd[2]) >> 1;
      const r0 = solve(m, null, { V: { left: 0, right: 0 } });
      assert.ok(r0.ok, r0.reason);
      const n1 = newton(m, r0.state, { V: { left: 0.1, right: 0 } });
      assert.ok(!n1.ok && /isn't one flux/.test(n1.reason), `B ${B}, a ${a}: newton ${n1.ok ? `certified the well at ${solution(m, n1.state).mu['X+'][mid] / F} V` : n1.reason}`);
      const s1 = solve(m, r0.state, { V: { left: 0.1, right: 0 } });
      assert.ok(s1.ok && Math.abs(solution(m, s1.state).mu['X+'][mid] / F - 0.1) < 1e-6, `B ${B}, a ${a}: solve`);
    }
  }
});

test('advance\'s absolute floors are per area: a jump on the charged well takes the planar steps to the planar current at every cross-section', () => {
  // (currentAtol 1e-10 A/m² and amountAtol 1e-30 mol/m² were read against totals: at a = 1e-9 m² the
  // current after a 0.2 → 0.21 V jump came out 9.3e-3 off in 54 steps where planar is 6.7e-4 in 161,
  // the 2C review's finding 2. Now each is times the terminal's or the store's cross-section)
  const run = (a) => {
    const m = compile(scaledTwin(chargedWell(12), a)), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const ad = advance(m, s.state, { V: { right: 0.21 } }, { t1: 1e-6 });
    assert.ok(ad.ok, ad.reason);
    return { I: solution(m, ad.state).terminals.right.current / a, steps: ad.diagnostics.accepted };
  };
  const base = run(1);
  for (const a of [1e-12, 1e-6, 1e3]) {
    const r = run(a);
    // (the same steps; the currents agree to Newton's resolution along two rounding paths, 2.5e-6,
    // against the run's own 6.7e-4 from the trajectory at rtol 1e-3)
    assert.ok(r.steps === base.steps && Math.abs(r.I / base.I - 1) < 1e-5, `a ${a}: ${r.steps} steps to ${r.I} A/m², planar ${base.steps} to ${base.I}`);
  }
});
