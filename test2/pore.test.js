// A charged pore between two KCl reservoirs on 2.0 (1.x's test/pore.test.js): an ion channel or a
// nanopore, resolved. Its walls' charge is a fixed charge density X, ε > 0 throughout, so the Donnan
// layers at each mouth and the depletion beside them come out of Poisson's equation. In a long pore
// the bulk inside is neutral, and the Teorell–Meyer–Sievers theory holds: Donnan equilibrium at
// each mouth, so K⁺ = (X + √(X² + 4c²))/2 and Cl⁻ = K⁺ − X inside, and diffusion between. The
// reservoirs widen away from the mouth in 3D and add almost no resistance; in this 1D slice they're
// regions as wide as the pore, so their D is raised to stand in for the widening (no equilibrium
// depends on D).
//
// 2.0 differs from 1.x in spelling only: the stack is plain regions (build and layer retired), each
// bath a contact (kit bath(c, { reference, V })), the faces between reservoir and pore given their
// alignment (dipole 0: one water, one μ°), and a current into the device. 1.x's zero-current test
// also ran check() on each state; that comes back with check(r) (C3). On 1 Dec 2026 1.x and 2.0
// gave these devices' currents and potentials to 1e-11.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT } from '../src2/index.js';
import { aqueous, bath } from '../src2/kit.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
const D = { 'K+': 1.96e-10, 'Cl-': 2.03e-10 }; // in the pore: a tenth of water's
const library = aqueous(['K+', 'Cl-'], { epsr: 78.5 });
for (const sp of Object.values(library.materials.water.species)) sp.D *= 1e4; // the widening reservoirs
library.materials.pore = { epsr: 78.5, species: Object.fromEntries(['K+', 'Cl-'].map((s) => [s, { D: D[s], mu0: library.materials.water.species[s].mu0 }])) };

const salt = (c) => ({ 'K+': c, 'Cl-': c });
const access = (c) => Math.max(10e-9, (8 * 0.304e-9) / Math.sqrt(c / 1000)); // eight Debye lengths
// The pore in two halves, each with its own charge (mol/m³ of fixed negative charge); the right
// reservoir at a voltage V against the left's, each read through Cl⁻ (Ag/AgCl), or at zero current.
const pore = ({ cl, cr = cl, X1, X2 = X1, L, V }) => compile({
  T,
  library: [library],
  regions: [
    { name: 'left', material: 'water', length: access(cl) },
    { name: 'mouth', material: 'pore', length: L / 2, fixedCharge: -X1 * F },
    { name: 'tail', material: 'pore', length: L / 2, fixedCharge: -X2 * F },
    { name: 'right', material: 'water', length: access(cr) },
  ],
  interfaces: { 'left|mouth': { dipole: 0 }, 'tail|right': { dipole: 0 } },
  contacts: { left: bath(salt(cl), { reference: 'Cl-', V: 0 }), right: bath(salt(cr), { reference: 'Cl-', ...(V === undefined ? { I: 0 } : { V }) }) },
  grid: { hmin: 0.005e-9, hmax: 0.5e-9, ratio: 1.1 },
});
const solved = (dev) => {
  const r = dev.solve();
  assert.ok(r.ok, r.reason);
  return r;
};
const inside = (c, X) => {
  const k = (X + Math.sqrt(X * X + 4 * c * c)) / 2;
  return { 'K+': k, 'Cl-': k - X };
};
// TMS conductance per area at small bias (the Donnan layers stay in equilibrium).
const tmsG = (c, X, L) => {
  const n = inside(c, X);
  return ((F * F) / (RT * L)) * (D['K+'] * n['K+'] + D['Cl-'] * n['Cl-']);
};
const G = (c, X, L) => solved(pore({ cl: c, X1: X, L, V: 1e-4 })).terminals.right.current / 1e-4; // (into the right reservoir, 0.1 mV up)

test('a charged pore conducts as Teorell–Meyer–Sievers says, down to a plateau set by its charge at low salt, short pores less by their end layers (as 1/L)', () => {
  const X = 1000; // 1 M of fixed negative charge
  for (const c of [1, 10, 100, 1000]) {
    const r = G(c, X, 320e-9) / tmsG(c, X, 320e-9);
    assert.ok(Math.abs(r - 1) < 0.01, `${c} mM: ${r} of TMS`); // (0.9925 at 1 mM, 0.9998 at 1 M)
  }
  // The plateau: a thousandfold less salt, the conductance hardly falls (bulk KCl's would fall
  // a thousandfold): the counter-ions are the wall's, not the salt's.
  assert.ok(G(1, X, 320e-9) / G(1000, X, 320e-9) > 0.4);
  // Shorter pores fall short of TMS by the layers at each end, over a fixed length: the shortfall
  // times L is the same.
  const short = [20e-9, 80e-9, 320e-9].map((L) => (1 - G(30, X, L) / tmsG(30, X, L)) * L);
  assert.ok(short.every((d) => Math.abs(d / short[2] - 1) < 0.1), short.join(', '));
});

test('across a salt gradient, the zero-current potential is TMS: towards a K⁺ electrode as the charge grows', () => {
  // 100 mM | pore | 10 mM: the voltage between Ag/AgCl electrodes in the two reservoirs (each
  // reads Cl⁻'s level), 2t₊V_T ln 10 for a perfectly K⁺-selective pore.
  const Dp = D['K+'], Dm = D['Cl-'];
  const tms = (c1, c2, X) => {
    const s = (c) => (Math.sqrt(X * X + 4 * c * c) - X) / 2, s1 = s(c1), s2 = s(c2);
    return VT * (((Dm - Dp) / (Dp + Dm)) * Math.log(((Dp + Dm) * s2 + Dp * X) / ((Dp + Dm) * s1 + Dp * X)) - Math.log(s2 / s1));
  };
  for (const [X, L, tol] of [[100, 100e-9, 5e-3], [300, 400e-9, 5e-4], [1000, 100e-9, 1e-4]]) {
    const E = solved(pore({ cl: 100, cr: 10, X1: X, L })).terminals.right.V;
    assert.ok(Math.abs(E / tms(100, 10, X) - 1) < tol, `X ${X}: ${E} vs TMS ${tms(100, 10, X)}`); // (3.9e-3, 1.3e-4, 3.9e-5 off)
  }
  // With 1 M of charge K⁺ is in equilibrium across the pore (its level flat), Cl⁻ all but shut out.
  const s = solved(pore({ cl: 100, cr: 10, X1: 1000, L: 100e-9 })), g = s.x.length - 1;
  assert.ok(Math.abs(s.V['K+'][g] - s.V['K+'][0]) < 2e-3);
  assert.ok(Math.abs(s.terminals.right.V / (2 * VT * Math.log(10)) - 1) < 0.01);
});

test('a symmetric pore conducts the same both ways; charge on one side rectifies, and a bipolar pore is a diode', () => {
  const I = (X1, X2, V) => solved(pore({ cl: 100, X1, X2, L: 20e-9, V })).terminals.right.current;
  const sym = [I(1000, 1000, 0.1), I(1000, 1000, -0.1)];
  assert.ok(Math.abs(sym[0] + sym[1]) < 1e-9 * Math.abs(sym[0]));
  // Current one way and the other through charge on the left half only, or − then + (cation-
  // selective on the left, anion-selective on the right): one way the pore fills with salt, the
  // other it empties. (3.19 and 25.5 on 1 Dec 2026)
  const half = Math.abs(I(1000, 0, -0.1) / I(1000, 0, 0.1)), bipolar = Math.abs(I(1000, -1000, -0.1) / I(1000, -1000, 0.1));
  assert.ok(half > 2 && bipolar > 10 && bipolar > half, `${half}, ${bipolar}`);
});
