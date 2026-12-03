// Four edges the equilibrium claim (test2/equilibrium-claim.test.js) left open, each measured and
// then answered or refused with its cause: a Maxwell–Stefan liquid's dc admittance; ...
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { impedance } from '../src2/impedance.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';

const T = 298.15, VT = GAS_CONSTANT * T / F;

// Li | Li⁺X⁻ in a solvent S | Li, X⁻ and S sealed at both ends (the region's compression its border
// unknown), the solvent alone taking room (v̄ 0 for the ions): stefan.test.js's electrolyte
const msCell = ({ cells = 10, ports } = {}) => {
  const L = 1e-4, li = (V) => ({ V, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  return { T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1e-4 } }, D: { 'Li+|S': 3e-10, 'X-|S': 7e-10, 'Li+|X-': 1e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 1000, 'X-': 1000 } }], contacts: { left: li(0), right: li(0) }, grid: { hmin: L / cells, hmax: L / cells }, ...(ports && { ports }) };
};

test('a sealed Maxwell–Stefan cell\'s dc admittance: Y(0) solved (its solvent\'s rows lent v\'s resolution), the polarized cell\'s closed form and two steady solves', () => {
  // At dc the cell polarizes to its steady state: X⁻ and S at rest (sealed; v = 0, nothing makes
  // volume), Li⁺ alone moving, so per unit area −∇η₊ = (c₋/Đ₊₋ + c_S/Đ₊S)·u₊/c_T, and δη₊ across the
  // cell is the electrodes' δV̂: R(0) = V_T·L·(c/Đ₊₋ + c_S/Đ₊S)/(F·c·c_T), c_T = 2c + c_S, about a
  // uniform equilibrium whose coefficients are constant (so the mesh's answer is the closed form's to
  // rounding: the mean c̃ of a uniform state is c on every segment). Before: "the solve at ω = 0 rad/s
  // did not converge: stalled after 0 steps, backward 1.00e+0", every terminal, 10 cells or 40. The
  // factor was regular (its solve equal to a dense complete-pivoting one in every digit printed); the
  // solvent's balance rows, c_S·v alone (its diffusive flux identically 0 where it alone takes room),
  // had no floor at ω = 0, so the factor's 1e-21 m/s of rounding in δv (exactly 0) was all of their terms
  const c = 1000, cS = 1e4, cT = 2 * c + cS, L = 1e-4;
  const Y0 = F * c * cT / (VT * L * (c / 1e-10 + cS / 3e-10));
  for (const cells of [10, 40]) {
    const m = compile(msCell({ cells })), s = solve(m, null);
    assert.ok(s.ok, s.reason);
    const z = impedance(m, s.state, { terminals: ['right'], omegas: [0, 1e-3] });
    assert.ok(z.points[0].ok, `${cells} cells, ω = 0: ${z.points[0].reason}`);
    const y0 = z.Y.re[0], y3 = z.Y.re[1];
    assert.ok(Math.abs(y0 - Y0) < 1e-9 * Y0, `${cells} cells: Y(0) ${y0} vs the closed form ${Y0}`);
    assert.ok(Math.abs(z.Y.im[0]) === 0, `Im Y(0) ${z.Y.im[0]}`);
    // (ω → 0 continuous: Y(1e-3) − Y(0) is the polarization's O(ω²) loss, here 1e-6 of Y)
    assert.ok(y3 > y0 && y3 - y0 < 1e-5 * y0, `${cells} cells: Y(1e-3) ${y3} vs Y(0) ${y0}`);
    // a second route: two fresh steady solves at ±1 µV
    const at = (v) => solution(m, solve(m, s.state, { V: { ...s.state.controls.V, right: v } }).state).terminals.right.current;
    const g = (at(1e-6) - at(-1e-6)) / 2e-6;
    assert.ok(Math.abs(g - y0) < 1e-7 * y0, `${cells} cells: Y(0) ${y0} vs two solves ${g}`);
  }
});

