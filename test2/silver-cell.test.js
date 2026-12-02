// Ag | AgNO₃ | Ag on 2.0 (1.x's test/circuit.test.js and test/impedance.test.js's finite Warburg):
// Ag⁺ reversible at both electrodes, NO₃⁻ blocked there (a conserved spectator). With the anion
// blocked its μ̄ is flat, the salt profile linear, and the cation's current −2F·D₊·∂c/∂x, so the
// depletion saturates at i_lim = 4F·D₊·c₀/L and the current into the right electrode is
// i_lim·tanh(V/4V_T). Linearised in an ε = 0 electrolyte, the impedance is the bulk resistance
// plus a finite-length Warburg element of the salt's diffusion,
//   Z = (RT/F²c₀)·[L/(D₊ + D₋) + 2D₋/(D₊(D₊ + D₋))·tanh(qL/2)/q],  q = √(iω/D_s), D_s = 2D₊D₋/(D₊ + D₋).
//
// 2.0 differs from 1.x here in spelling only: a terminal's current is into the device (1.x's
// sol.current ran toward +x, so its −i_lim·tanh is 2.0's +i_lim·tanh at the right terminal), and T is
// given. 1.x's Warburg test also read the impedance's profiles (the electrolyte neutral, the salt
// profile linear at low frequency); impedance profiles are 2.x (docs/migration.md), so the
// impedance is checked here and the profiles wait for them. The drives' refusals are
// test2/drives.test.js's. On 1 Dec 2026 1.x and 2.0 gave the same currents on these devices to 1e-12.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT } from '../src2/index.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / F;
const Dp = 1.65e-9, Dm = 1.9e-9, c0 = 10, L = 20e-6;
const links = { terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' };
// (beside ε > 0 each electrode is 'uncharged', zero field at it, the quasi-neutral end the closed forms
// describe: a 'bulk' end there, NO₃⁻ loose in its box, let φ at the end float off V, the equilibrium
// claim's Break 1, refused since its piece; at ε = 0, 'bulk')
const cell = (right = { V: 0, ...links }, { epsr = 78.5, grid = { hmin: 0.2e-9, hmax: 100e-9, ratio: 1.15 } } = {}) => compile({
  T,
  species: [{ name: 'Ag+', z: 1, cRef: 1000 }, { name: 'NO3-', z: -1, cRef: 1000 }],
  materials: { water: { epsr, species: { 'Ag+': { D: Dp, mu0: 77.1e3 }, 'NO3-': { D: Dm, mu0: -111.3e3 } } } },
  regions: [{ name: 'cell', material: 'water', length: L, c0: { 'NO3-': c0 } }],
  contacts: { left: { V: 0, ...links, phi: epsr > 0 ? 'uncharged' : 'bulk' }, right: { ...right, phi: epsr > 0 ? 'uncharged' : 'bulk' } },
  grid,
});
const iLim = (4 * F * Dp * c0) / L;
const solved = (dev, controls) => {
  const r = dev.solve(controls);
  assert.ok(r.ok, r.reason);
  return r;
};

test('concentration polarization: the current into the right electrode is i_lim·tanh(V/4V_T), the anion a conserved spectator', () => {
  const dev = cell();
  for (const V of [-0.1, 0.01, 0.05, 0.1, 0.2]) {
    const r = solved(dev, { V: { right: V } }), { left, right } = r.terminals;
    const want = iLim * Math.tanh(V / (4 * VT));
    // (1.3e-5 of i_lim at 0.1 V and 1e-4 at 0.2 V on this grid: the quasi-neutral closed form's own
    // error, its double layers left out)
    assert.ok(Math.abs(right.current - want) < 2e-4 * iLim, `V ${V}: ${right.current} vs ${want} A/m²`);
    assert.ok(Math.abs(left.current + right.current) < 1e-9 * iLim, `V ${V}: Kirchhoff`);
    assert.equal(right.supply['NO3-'] ?? 0, 0, 'the anion is blocked');
    // (the anion's amount, Σ c·(box), stays the c₀·L it started with)
    const box = (g) => ((r.x[Math.min(g + 1, r.x.length - 1)] - r.x[Math.max(g - 1, 0)]) / 2);
    const no3 = r.c['NO3-'].reduce((a, c, g) => a + c * box(g), 0);
    assert.ok(Math.abs(no3 / (c0 * L) - 1) < 1e-12, `V ${V}: NO₃⁻ ${no3} mol/m²`);
  }
});

test('a current-driven terminal inverts the I–V, V = 4V_T·atanh(I/i_lim); at open circuit the cell reads 0 V', () => {
  // (I is into the device: −i_lim/2 at the right is i_lim/2 toward +x)
  const r = solved(cell({ ...links, I: -0.5 * iLim }));
  assert.ok(Math.abs(r.terminals.right.V - -4 * VT * Math.atanh(0.5)) < 1e-4 * VT, `${r.terminals.right.V} V`);
  assert.ok(Math.abs(r.terminals.right.current / (-0.5 * iLim) - 1) < 1e-12);
  assert.ok(Math.abs(solved(cell({ ...links, I: 0 })).terminals.right.V) < 1e-12);
});

test('a source behind a resistance: I = (V_source − V)/R into the device, on the cell\'s own I–V curve', () => {
  for (const [R, Vs] of [[1e-3, 0.1], [1e-4, -0.05]]) {
    const { V, current } = solved(cell({ ...links, V: Vs, R })).terminals.right;
    assert.ok(Math.abs(current - (Vs - V) / R) < 1e-9 * Math.abs(current), `R ${R}: Ohm's law`);
    assert.ok(Math.abs(current - iLim * Math.tanh(V / (4 * VT))) < 2e-4 * iLim, `R ${R}: ${current} at ${V} V, off the tanh`);
  }
});

test('reversible electrodes: the finite-length Warburg of Ag | AgNO₃ | Ag, at a held voltage and a held current', () => {
  const Ds = (2 * Dp * Dm) / (Dp + Dm), pre = VT / (F * c0), RD = (2 * Dm) / (Dp * (Dp + Dm));
  const exact = (f) => {
    // q = a(1 + i), a = √(ω/2D_s); tanh(x + ix) = (sinh 2x + i sin 2x)/(cosh 2x + cos 2x), over q
    const a = Math.sqrt((2 * Math.PI * f) / (2 * Ds)), x = (a * L) / 2, den = Math.cosh(2 * x) + Math.cos(2 * x);
    const th = [Math.sinh(2 * x) / den, Math.sin(2 * x) / den], tq = [(th[0] + th[1]) / (2 * a), (th[1] - th[0]) / (2 * a)];
    return [pre * (L / (Dp + Dm) + RD * tq[0]), pre * RD * tq[1]];
  };
  const fs = [1e-3, 0.1, 1, 10, 100];
  for (const right of [{ ...links, V: 0 }, { ...links, I: 0 }]) {
    const dev = cell(right, { epsr: 0, grid: { minCells: 400 } });
    const Z = dev.impedance({ from: solved(dev), terminal: 'right', f: fs });
    assert.ok(Z.ok, Z.reason);
    fs.forEach((f, q) => {
      const e = exact(f), err = Math.hypot(Z.Z.re[q] - e[0], Z.Z.im[q] - e[1]) / Math.hypot(e[0], e[1]);
      // (1.9e-5 at 100 Hz, 8e-10 at 1 mHz: the grid's error in the diffusion layer)
      assert.ok(err < 3e-5, `${right.I === undefined ? 'held' : 'driven'}, f = ${f}: ${err}`);
    });
  }
});
