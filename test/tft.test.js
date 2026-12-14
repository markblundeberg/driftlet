// A thin-film transistor on 2.0 (1.x's test/capacitance.test.js, its TFT): an undoped film t thick
// (no body, no holes), its electrons from the source and drain contacts, a gate along its length
// through C per area of the channel: a port of capacitance over the whole region, area 1/t per
// volume. Strictly neutral across the film's section, F n = σ/t, the charge-sheet model, whose
// current is exact from below threshold to saturation:
//   I/W = (μ/L) [(σ_s² − σ_d²)/(2C) + V_T (σ_s − σ_d)],
// with σ = C (V_G − zeroCharge − φ) at each end set by neutrality against that contact's electron level.
//
// 2.0 differs from 1.x here in spelling, and in one readout: the current is into the device (1.x's
// −sol.current is 2.0's right terminal current), a contact that passes no displacement is phi:
// 'uncharged' (1.x's 'neutral'), ports are keyed by name, and 1.x's per-node ports[k].sigma is not a
// 2.0 readout. σ is read here from φ and the gate's V, its definition, and the gate's stored charge
// (terminals.gate.charge, new in 2.0) is checked against ∫ aσ dx and against the channel's electrons,
// ∫ F n dx, two routes that don't pass through it. On 1 Dec 2026 2.0's currents were 1.x's
// closed-form error, 1e-7 to 2.6e-4 of it, at every point.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT } from '../src/index.js';

const T = 298.15, VT = (GAS_CONSTANT * T) / F;
const t = 10e-9, L = 10e-6, Cg = 1e-3, mu = 1e-2, Nc = 46, Z0 = 0.3; // m, m, F/m², m²/(V·s), mol/m³ (2.8e19 cm⁻³), V
const end = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' });
const tft = (Vg, Vd) => compile({
  T,
  species: [{ name: 'e-', z: -1, cRef: Nc }],
  materials: { film: { epsr: 0, species: { 'e-': { D: mu * VT, mu0: 0 } } } },
  regions: [{ name: 'channel', material: 'film', length: L }],
  contacts: { left: end(0), right: end(Vd) },
  ports: { gate: { region: 'channel', V: Vg, area: 1 / t, capacitance: { C: Cg, zeroCharge: Z0 } } },
  grid: { hmin: L / 4000, hmax: L / 200, ratio: 1.05 }, // (second order: 1e-3 at twice these, deep in saturation)
});
// σ at a contact holding the electrons at level V (V_e⁻ = V): F n(φ) = σ/t, n = N_c e^((φ − V)/V_T), by bisection.
const sigmaAt = (Vg, V) => {
  let lo = -5, hi = 5;
  for (let k = 0; k < 200; k++) {
    const phi = (lo + hi) / 2, s = Cg * (Vg - Z0 - phi);
    if (F * Nc * Math.exp((phi - V) / VT) * t > s) hi = phi;
    else lo = phi;
  }
  return Cg * (Vg - Z0 - (lo + hi) / 2);
};
const box = (x, g) => (x[Math.min(g + 1, x.length - 1)] - x[Math.max(g - 1, 0)]) / 2;
const solved = (dev) => {
  const r = dev.solve();
  assert.ok(r.ok, r.reason);
  return r;
};

test('a thin-film transistor with its gate along the channel: the charge-sheet current, linear to saturated, above and below threshold; the gate\'s charge is the channel\'s', () => {
  for (const Vg of [0.2, 1, 2]) {
    const I = [0.05, 0.5, 2.5, 3].map((Vd) => {
      const r = solved(tft(Vg, Vd)), ss = sigmaAt(Vg, 0), sd = sigmaAt(Vg, Vd);
      const want = ((mu / L) * ((ss * ss - sd * sd) / (2 * Cg) + VT * (ss - sd))) / t; // A per m² of the film's section
      const { left, right, gate } = r.terminals;
      // (2.6e-4 at V_G 2 V in saturation, 1e-7 to 3e-5 elsewhere)
      assert.ok(Math.abs(right.current / want - 1) < 5e-4, `Vg ${Vg}, Vd ${Vd}: ${right.current} vs ${want} A/m²`);
      assert.ok(Math.abs(left.current + right.current) < 1e-9 * right.current, 'the gate passes no steady current');
      // σ at each end, from φ: (deep in saturation σ_d is 0 to the last bit)
      const sigma = (g) => Cg * (Vg - Z0 - r.phi[g]), near = (x, y) => Math.abs(x - y) <= 1e-6 * Math.abs(y) + 1e-12;
      assert.ok(near(sigma(0), ss) && near(sigma(r.x.length - 1), sd), `σ ${sigma(0)} vs ${ss}, ${sigma(r.x.length - 1)} vs ${sd}`);
      // the gate's stored charge (C per m² of the film's section) is ∫ aσ dx, and the electrons' ∫ F n dx
      let Qs = 0, Qn = 0;
      for (let g = 0; g < r.x.length; g++) {
        Qs += (sigma(g) / t) * box(r.x, g);
        Qn += F * r.c['e-'][g] * box(r.x, g);
      }
      assert.ok(Math.abs(gate.charge / Qs - 1) < 1e-12 && Math.abs(gate.charge / Qn - 1) < 1e-12, `gate ${gate.charge} vs ∫aσ ${Qs}, ∫Fn ${Qn} C/m²`);
      return right.current;
    });
    // Saturation: past V_D ≈ V_G − V_T the current hardly grows.
    if (Vg === 2) assert.ok(I[3] / I[2] < 1.01 && I[2] / I[0] > 10, `${I}`);
  }
});

test('the gate\'s impedance at low frequency is its charge capacitance, dQ/dV_G from two steady states', () => {
  // The gate charges the channel through the channel's own resistance: at low frequency that's a
  // pure capacitance, the quasi-static one (the gate in series with the channel's chemical
  // capacitance, integrated along it).
  const Q = (Vg) => solved(tft(Vg, 0.5)).terminals.gate.charge, dV = 1e-4;
  const Cqs = (Q(1 + dV) - Q(1 - dV)) / (2 * dV);
  const fs = [1, 100], dev = tft(1, 0.5);
  const Z = dev.impedance({ from: solved(dev), terminal: 'gate', f: fs });
  assert.ok(Z.ok, Z.reason);
  fs.forEach((f, q) => {
    const want = -1 / (2 * Math.PI * f * Cqs);
    assert.ok(Math.abs(Z.Z.im[q] / want - 1) < 1e-6, `f = ${f}: ${Z.Z.im[q]} vs ${want} Ω·m²`);
    assert.ok(Math.abs(Z.Z.re[q]) < 1e-3 * Math.abs(want), 'nearly lossless this slowly');
  });
});

// The gate stepped from well below threshold: the film's end nodes fill to what the contacts give them at once, so φ there
// stops some 50 V_T short of where the plate alone would take it, and the jump's Newton, which overshoots to it, came down
// an RT an iteration and ran out: "ramp the drive", on a page that only stepped a gate.
test('the gate stepped from 0 V to above threshold, at once: the film\'s electrons as they were, its ends\' in closed form, then the charge-sheet current', () => {
  const dev = tft(0, 0.5), off = solved(dev), ends = [0, off.x.length - 1];
  for (const Vg of [1, 5, -3]) {
    const r = dev.advance({ from: off, by: 0, V: { gate: Vg } });
    assert.ok(r.ok, `${Vg} V: ${r.detail}`);
    const sigma = (g) => Cg * (Vg - Z0 - r.phi[g]);
    for (const g of ends) { const want = sigmaAt(Vg, g ? 0.5 : 0), n = (F * r.c['e-'][g] * t); assert.ok(Math.abs(sigma(g) - want) <= 1e-9 * Cg * Math.abs(Vg) && Math.abs(n - want) <= 1e-6 * Math.abs(want) + 1e-9 * Cg, `${Vg} V, node ${g}: σ ${sigma(g)}, F n t ${n}, closed form ${want}`); }
    for (let g = 1; g < ends[1]; g++) {
      assert.ok(Math.abs(r.phi[g] - off.phi[g] - Vg) < 1e-9, `${Vg} V, node ${g}: φ moved ${r.phi[g] - off.phi[g]}`);
      assert.ok(Math.abs(r.c['e-'][g] - off.c['e-'][g]) <= 1e-9 * off.c['e-'][g], `${Vg} V, node ${g}: its electrons kept`);
    }
    // what came in at the gate left at the contacts
    const passed = r.impulses[0].terminals, sum = Object.values(passed).reduce((q, p) => q + p.charge, 0);
    assert.ok(Math.abs(sum) < 1e-9 * Math.abs(passed.gate.charge) + 1e-15, JSON.stringify(passed));
  }
  // (L²/μV is 1e-8 s)
  for (const promise of [false, true]) {
    const on = dev.advance({ from: off, by: 1e-6, V: { gate: 1 }, promise });
    assert.ok(on.ok, on.detail);
    const ss = sigmaAt(1, 0), sd = sigmaAt(1, 0.5), want = ((mu / L) * ((ss * ss - sd * sd) / (2 * Cg) + VT * (ss - sd))) / t;
    assert.ok(Math.abs(on.terminals.right.current / want - 1) < 3e-3, `promise ${promise}: ${on.terminals.right.current} against ${want}`);
  }
});

test('a mobility edited past pinch-off: the channel carried as it is, and the current goes as the mobility', () => {
  const dev = tft(2, 5), r = solved(dev);
  for (const f of [0.1, 2]) {
    const next = dev.edit({ 'materials/film/species/e-/D': f * mu * VT }), c = next.carry(r);
    assert.ok(c.ok, `×${f}: ${c.detail}`);
    r.c['e-'].forEach((n, g) => assert.ok(Math.abs(c.c['e-'][g] - n) <= 1e-9 * n, `×${f}, node ${g}: ${c.c['e-'][g]} for ${n}`));
    const s = next.solve({ from: c });
    assert.ok(s.ok && Math.abs(s.terminals.right.current / (f * r.terminals.right.current) - 1) < 1e-9, `×${f}: ${s.terminals.right.current} against ${f} × ${r.terminals.right.current}`);
  }
});
