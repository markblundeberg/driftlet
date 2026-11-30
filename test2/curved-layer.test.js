// A diffuse layer on a curved face (a cross-section A(x), Wave 2C): the resolved layer (ε > 0 to the
// face) against Debye–Hückel about a sphere, and the analytic layer (conditions.js), which is the
// planar isotherm: reported with its curvature λ_D·|A'|/2A, refused past 1e-2 by name.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { saltCell, NACL } from './diffuse-fixtures.js';
import { FARADAY as F, GAS_CONSTANT, EPS0 } from '../src2/constants.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F, eps = 78.3 * EPS0, kappaOf = (c) => Math.sqrt((2 * F * F * c) / (eps * RT));
// a capacitive face between two baths, NaCl at cIn (left) and cOut (right), its gap C_s, at 5 mV;
// spherical about a centre rf − L to the left (the face at radius rf), or planar (rf null)
const cell = ({ rf, L, Cs, cIn, cOut, analytic, hmin = 2e-11 }) => {
  const d = saltCell({ ions: NACL(cOut), Cs, V: 0.005, analytic, L, grid: analytic ? { hmin: L / 12, hmax: L / 6 } : { hmin, hmax: L / 30, ratio: 1.15 } });
  if (cIn !== cOut) {
    d.regions[0].c0 = { 'Na+': cIn, 'Cl-': cIn };
    d.contacts.left.species = { 'Na+': { type: 'equilibrium', offset: VT * Math.log(cIn / 1000) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(cIn / 1000) } };
  }
  if (rf !== null) d.geometry = { type: 'spherical', r0: rf - L };
  return d;
};
// the gap's charge per area of the face
const charge = (d, rf) => {
  const m = compile(d), s = solve(m, null);
  assert.ok(s.ok, s.reason);
  const sol = solution(m, s.state), ch = m.layout.channels.find((c) => c.id.startsWith('faceC@'));
  return { q: (sol.workspace.rate[ch.index] * ch.scale * F) / (rf === null ? 1 : 4 * Math.PI * rf * rf), sol };
};
// linearised (Debye–Hückel) in a spherical shell, to first order in 1/rf: three capacitors in series,
// the gap and the two layers, each layer's ε(κ·coth κL ∓ 1/rf), inside (−) and out (+) (the MS
// review's closed form)
const closed = ({ rf, L, Cs, cIn, cOut }) => {
  const ki = kappaOf(cIn), ko = kappaOf(cOut), coth = (x) => 1 / Math.tanh(x), k = rf === null ? 0 : 1 / rf;
  return 0.005 / (1 / Cs + 1 / (eps * (ki * coth(ki * L) - k)) + 1 / (eps * (ko * coth(ko * L) + k)));
};

test('a resolved diffuse layer on a sphere: its charge against Debye–Hückel\'s, the curvature term first order in λ_D/r alone, the same salt both sides second order', () => {
  // (each radius's charge over the planar cell's, so the grid's own planar offset cancels: the inner
  // salt 100× the outer's and C_s 2 F/m², the outer layer's +ε/r alone, 6.5e-4 … 1.8e-2 of the charge
  // at r = 1 µm … 35 nm; on hmin 2e-11 within 3e-6 of the closed form's, on 1e-10 and 5e-11 1.7e-4 and
  // 4.1e-5 at 35 nm, the grid's. With the same salt both sides the two first-order terms cancel and
  // what's left is (λ_D/r)², 2.7e-4 at 35 nm)
  for (const [base, radii, tol] of [[{ cIn: 1e4, cOut: 100, Cs: 2 }, [[1e-6, 3e-8], [1e-7, 3e-8], [3.5e-8, 3e-8]], 1e-5], [{ cIn: 100, cOut: 100, Cs: 0.2 }, [[3.5e-8, 3e-8]], 2e-5]]) {
    const planar = charge(cell({ rf: null, L: 3e-8, analytic: false, ...base }), null).q, want0 = closed({ rf: null, L: 3e-8, ...base });
    for (const [rf, L] of radii) {
      const got = charge(cell({ rf, L, analytic: false, ...base }), rf).q / planar - 1, want = closed({ rf, L, ...base }) / want0 - 1;
      assert.ok(Math.abs(got - want) < tol && Math.abs(want) > 1e-4, `r ${rf}, ${JSON.stringify(base)}: ${got} vs ${want}`);
    }
  }
  const effect = (hmin) => charge(cell({ rf: 3.5e-8, L: 3e-8, analytic: false, cIn: 1e4, cOut: 100, Cs: 2, hmin }), 3.5e-8).q / charge(cell({ rf: null, L: 3e-8, analytic: false, cIn: 1e4, cOut: 100, Cs: 2, hmin }), null).q - 1;
  const want = closed({ rf: 3.5e-8, L: 3e-8, cIn: 1e4, cOut: 100, Cs: 2 }) / closed({ rf: null, L: 3e-8, cIn: 1e4, cOut: 100, Cs: 2 }) - 1;
  const e = [1e-10, 5e-11].map((h) => Math.abs(effect(h) - want));
  assert.ok(e[0] / e[1] > 3, `the grid's: ${e}`);
});

test('the analytic diffuse layer on a curved face: the planar isotherm, its curvature λ_D/r reported, refused past 1e-2 by name', () => {
  // (the cell above, the outer layer analytic: the planar charge at every radius, off from the closed
  // form by its share of the series capacitance times λ_D/r, −0.65% at r = 100 nm (λ_D/r 0.0096);
  // at 10 nm (0.096) it was −5.9%, silently (the MS review's finding 3): now refused, naming the
  // radius and the way round)
  const base = { cIn: 1e4, cOut: 100, Cs: 2 };
  const flat = charge(cell({ rf: null, L: 3e-8, analytic: true, ...base }), null).q;
  for (const rf of [1e-6, 1e-7]) {
    const { q, sol } = charge(cell({ rf, L: 3e-8, analytic: true, ...base }), rf);
    assert.ok(Math.abs(q / flat - 1) < 1e-12, 'the planar isotherm');
    const want = closed({ rf, L: 3e-8, ...base }), layer = sol.layers.find((l) => l.side === 'right');
    assert.ok(Math.abs(layer.curvature / (1 / kappaOf(100) / rf) - 1) < 1e-9, `curvature ${layer.curvature}`);
    assert.ok(Math.abs(q) < Math.abs(want) && Math.abs(-q / want - 1) < layer.curvature, `r ${rf}: ${q} vs ${want}, within λ_D/r = ${layer.curvature}`);
  }
  const m = compile(cell({ rf: 1e-8, L: 8e-9, analytic: true, ...base })), s = solve(m, null);
  assert.equal(s.ok, false);
  assert.match(s.reason, /diffuse layer on its right side is curved: λ_D 9\.608e-10 m against the face's radius of curvature 1\.000e-8 m .* λ_D\/r = 0\.0961, past 0\.01/);
});
