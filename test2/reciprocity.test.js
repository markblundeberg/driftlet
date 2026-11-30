// Light's reciprocity, M. B. Lundeberg and F. H. L. Koppens, "Thermodynamic reciprocity in scanning
// photocurrent maps", arXiv:2011.04311 (2020), Eq. 9 (extending Rau–Brendel 1998 and Donolato 1985):
// about equilibrium, a pair source g at x sends I/(F·g) = (δV_h(x) − δV_e(x))/δV_b out of a terminal,
// δV the dark device's response to a bias δV_b there. The harness (test2/consistency.js
// checkReciprocity) computes both routes from one DC factor, route 1 the light's own channel driven as
// a source and route 2 the dark bias's levels at the node the light names, and the discrete operator
// at equilibrium being symmetric in the levels, they agree to rounding on the grid (64ε of the map's
// largest), not to the grid's error; and Eq. 8, the light's own short-circuit current from fresh
// steady solves (Richardson in the light's strength) against Σ r·F·g over its every node.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { checkReciprocity } from './consistency.js';
import * as fx from './slice-fixtures.js';
import { semiconductor } from '../src2/data.js';
import { FARADAY as F } from '../src2/constants.js';

const show = (r) => r.checks.filter((c) => !c.pass).map((c) => `${c.name}: ${c.value} vs ${c.reference}, off ${c.error} (tol ${c.tol}) ${c.note ?? ''}`).join('\n');
// every check passes, Eq. 8 among them; the nodes driven span the map (it isn't flat: a constant r
// would agree for a reason of its own)
function holds(r, what) {
  assert.ok(r.ok, `${what}:\n${show(r)}`);
  assert.ok(r.checks.some((c) => c.name.startsWith('Eq. 8') && c.pass), `${what}: Eq. 8 ran`);
  const rs = r.r.map((e) => e.r2);
  assert.ok(r.r.length >= 20 && Math.max(...rs) - Math.min(...rs) > 0.5, `${what}: ${r.r.length} nodes, r from ${Math.min(...rs)} to ${Math.max(...rs)}`);
  return r;
}
// the silicon diode of the slice (1e16 | 1e16 cm⁻³, 2 + 2 µm, ohmic contacts), lit uniformly and
// weakly (Δn of order 1e-15 mol/m³ against n₀ ≈ 2e-14 on the minority side)
const pn = ({ srh, light = [{ name: 'sun', material: 'Si', rate: 1e-9 }], geometry } = {}) => ({
  ...fx.diode({}), light,
  ...(srh && { bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: srh, tauP: srh } } }] }),
  ...(geometry && { geometry }),
});

test('reciprocity (arXiv:2011.04311, Eq. 9): a p-n diode, then with SRH: a pair\'s short-circuit current is the dark bias\'s δV_h − δV_e at its node, to rounding', () => {
  const plain = holds(checkReciprocity(pn()), 'p-n diode');
  const srh = holds(checkReciprocity(pn({ srh: 1e-9 })), 'p-n diode, SRH (τ = 1 ns)');
  // (from the left: its map is minus the right's, a bias on both being the gauge, δη̂_e + δη̂_h = −1 + 1)
  const left = holds(checkReciprocity(pn({ srh: 1e-9 }), { terminal: 'left' }), 'from the left');
  left.r.forEach((e, j) => assert.ok(Math.abs(e.r2 + srh.r[j].r2) <= 64 * Number.EPSILON, `${e.id}: ${e.r2} from the left, ${srh.r[j].r2} from the right`));
  // SRH shortens the collection: across the quasi-neutral p side, from its ohmic contact (r = 0) to
  // the depletion edge (|r| ≈ 1, W ≈ 1.8 µm), the map is linear without it, |r| = x/W = 0.667 at the
  // node nearest 1 µm (1.19 µm), and with it, its electrons diffusing L_n = √(D_n τ) = 1.9 µm,
  // sinh(x/L)/sinh(W/L) ≈ 0.61 (read 0.615; the electrons collected at the right: r < 0)
  const mid = (r) => r.r.reduce((b, e) => (Math.abs(e.x - 1e-6) < Math.abs(b.x - 1e-6) ? e : b));
  assert.ok(mid(srh).x === mid(plain).x && -mid(srh).r2 < -mid(plain).r2 - 0.03 && -mid(plain).r2 > 0.3, `SRH: r at ${mid(srh).x} m ${mid(srh).r2} vs ${mid(plain).r2} without`);
});

// silicon's band data (src2/data.js) with the p side's gap graded, a face between: 1.x's graded pn
// (test2/graded.test.js), lit by Beer–Lambert from the left
const si = semiconductor('Si', { T: 300 }), Nc = si.materials.Si.species['e-'].cRef, Eg = si.materials.Si.species['h+'].mu0;
const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
const graded = (grade) => ({
  T: 300, species: si.species, materials: si.materials,
  regions: [{ material: 'Si', length: 1e-6, fixedCharge: F * 1.66 }, { material: 'Si', length: 2e-6, fixedCharge: -F * 0.166, grade }],
  interfaces: [{ dipole: 0 }], contacts: { left: hold, right: hold }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e9 } }],
  grid: { hmin: 1e-9, hmax: 20e-9 }, light: [{ name: 'sun', material: 'Si', flux: 1e-12, alpha: 1e6 }],
});

test('reciprocity: a graded region (μ° and c_ref graded across a p layer, a face beside it), to rounding', () => {
  // (μ° alone, c_ref alone, and both: each enters the segments' drift and the right end's activity)
  const span = { x: [1e-6, 3e-6] };
  holds(checkReciprocity(graded({ 'e-': { mu0: { ...span, values: [0, -15e3] } }, 'h+': { mu0: { ...span, values: [Eg, Eg + 12e3] } } })), 'graded μ°');
  holds(checkReciprocity(graded({ 'e-': { cRef: { ...span, values: [Nc, (2 / 3) * Nc] } } })), 'graded c_ref');
  holds(checkReciprocity(graded({ 'e-': { mu0: { ...span, values: [0, -15e3] }, cRef: { ...span, values: [Nc, (2 / 3) * Nc] } }, 'h+': { mu0: { ...span, values: [Eg, Eg + 12e3] } } })), 'graded gap');
});

test('reciprocity through a cross-section: the diode as a spherical shell lit inward and a cylindrical one lit outward, to rounding (each node\'s rate in mol/s, the current in A)', () => {
  holds(checkReciprocity(pn({ srh: 1e-9, geometry: { type: 'spherical', r0: 1e-6 }, light: [{ name: 'sun', material: 'Si', flux: 1e-15, alpha: 1e6, toward: '-x' }] })), 'sphere');
  holds(checkReciprocity(pn({ srh: 1e-9, geometry: { type: 'cylindrical', r0: 0.5e-6 }, light: [{ name: 'sun', material: 'Si', flux: 1e-15, alpha: 1e6 }] })), 'cylinder');
});
