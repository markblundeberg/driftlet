// Impedance's binding checks (src2/impedance.js): the second law at equilibrium, reciprocity and
// Kirchhoff in the readbacks, the DC and geometric limits by second routes, Kramers–Kronig, a step
// response through advance, mirror and permutation, cancellation at extreme ω, and converge or
// say why. Each was shown failing on a broken copy of the module first (the report lists which).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { advance } from '../src2/advance.js';
import { impedance } from '../src2/impedance.js';
import { solution } from '../src2/readout.js';
import * as fx from './slice-fixtures.js';
import { steady, Z, dIdV, c, dissipation, stateWorkspace, kkImag, transform, sternElectrode, F, R, EPS0 } from './impedance-helpers.js';

const decades = (from, to, perDecade) => Array.from({ length: Math.round((to - from) * perDecade) + 1 }, (_, k) => 10 ** (from + k / perDecade));
const wellAtRest = (B) => { const d = fx.chargedWell(B); return { ...d, contacts: { left: d.contacts.left, right: { ...d.contacts.right, V: 0 } } }; };
const equilibria = () => ({
  'resistor': fx.resistor({ V: 0 }),
  'two-carrier resistor': fx.resistor({ V: 0, carriers: ['e-', 'h+'] }),
  'pn diode': fx.diode(),
  'salt cell': fx.salt({ V: 0 }),
  'salt cell at 0.1 V (charged layers, μ̄ flat)': fx.salt({ V: 0.1 }),
  'isomer cell': fx.isomers({ V: 0 }),
  'charged well, B = 8': wellAtRest(8),
  'reversible electrode behind a Stern layer': sternElectrode(),
});

test('passivity at equilibrium: Re Z ≥ 0 at every ω, the Hermitian part of Y positive semidefinite, and Re Y the dissipation Σ g·|δA|²', () => {
  // The second law in the small signal. At equilibrium every passive channel's δr = g·δA with
  // g ≥ 0, and the small signal's energy balance (exact for the discrete system: its stores are a
  // free energy's gradient) is Re(conj(δV)·δI) = RT·Σ Re(conj(δA)·δr): Re Y = (F²/RT)·Σ g|δA|²,
  // each term ≥ 0. A sum of positive terms, so it is also a route to Re Y that subtracts nothing.
  const omegas = decades(-2, 22, 0.5);
  for (const [name, def] of Object.entries(equilibria())) {
    const { model, state } = steady(def), ws = stateWorkspace(model, state);
    const energy = [];
    const one = Z(model, state, omegas, { response: ({ q, x, xLo, pins }) => { energy[q] = dissipation(model, ws, x, xLo, pins); } });
    const both = Z(model, state, omegas, { terminals: ['left', 'right'] });
    for (let q = 0; q < omegas.length; q++) {
      const zr = one.Z.re[q], yr = one.Y.re[q], yi = one.Y.im[q], d = (F * F / model.RT) * energy[q].total;
      assert.ok(zr >= 0, `${name}, ω ${omegas[q]}: Re Z ${zr}`);
      assert.ok(Math.abs(yr - d) <= 1e-12 * Math.abs(yr) + 1e-15 * Math.hypot(yr, yi), `${name}, ω ${omegas[q]}: Re Y ${yr} vs the dissipation ${d}`);
      assert.ok(energy[q].least >= -1e-14 * Math.abs(energy[q].total), `${name}, ω ${omegas[q]}: a channel dissipates ${energy[q].least} of ${energy[q].total}`);
      // H = (Y + Yᴴ)/2, 2×2: trace and determinant ≥ 0
      const y = (a, b) => [both.Y.re[(q * 2 + a) * 2 + b], both.Y.im[(q * 2 + a) * 2 + b]];
      const h11 = y(0, 0)[0], h22 = y(1, 1)[0], h12 = [(y(0, 1)[0] + y(1, 0)[0]) / 2, (y(0, 1)[1] - y(1, 0)[1]) / 2];
      const size = Math.abs(h11) + Math.abs(h22) + c.abs(y(0, 1)) + c.abs(y(1, 1));
      assert.ok(h11 + h22 >= -1e-14 * size && h11 * h22 - (h12[0] ** 2 + h12[1] ** 2) >= -1e-12 * size * size, `${name}, ω ${omegas[q]}: Hermitian part of Y ${h11}, ${h22}, |h12| ${c.abs(h12)}`);
    }
  }
});

test('reciprocity and Kirchhoff: Y symmetric, each column\'s two readbacks equal and opposite, the gauge passing nothing', () => {
  // With two terminals, Y_LR = Y_RL follows from Kirchhoff (I_L + I_R = 0 for each drive) and the
  // gauge (moving both terminals together passes nothing: Y_LL + Y_LR = 0), so this checks those
  // two, each read from the readbacks alone; Onsager's content proper needs a third terminal,
  // which the slice doesn't have. Away from equilibrium too (the diode forward, the resistor at
  // 0.01 V), where the same two identities still hold.
  const omegas = decades(-2, 20, 0.5);
  for (const [name, def] of Object.entries({ ...equilibria(), 'diode at 0.3 V': fx.diode({ Va: 0.3 }), 'resistor at 0.01 V': fx.resistor(), 'Stern electrode at 0.05 V': sternElectrode(0.05) })) {
    const { model, state } = steady(def);
    const r = Z(model, state, omegas, { terminals: ['left', 'right'] }), rb = r.diagnostics.readbacks;
    for (let q = 0; q < omegas.length; q++) {
      const y = (a, b) => [r.Y.re[(q * 2 + a) * 2 + b], r.Y.im[(q * 2 + a) * 2 + b]];
      const big = Math.max(c.abs(y(0, 0)), c.abs(y(1, 1)));
      assert.ok(c.abs(c.sub(y(0, 1), y(1, 0))) <= 1e-12 * big, `${name}, ω ${omegas[q]}: Y_LR ${y(0, 1)} vs Y_RL ${y(1, 0)}`);
      assert.ok(c.abs(c.add(y(0, 0), y(0, 1))) <= 1e-12 * big, `${name}, ω ${omegas[q]}: Y_LL + Y_LR`);
      for (let col = 0; col < 2; col++) {
        const at = (a) => [rb.re[(q * 2 + a) * 2 + col], rb.im[(q * 2 + a) * 2 + col]];
        assert.ok(c.abs(c.add(at(0), at(1))) <= 1e-10 * c.abs(at(0)) + 1e-15 * big, `${name}, ω ${omegas[q]}, driven ${col}: readbacks ${at(0)} and ${at(1)}`);
      }
    }
  }
});

test('limits: as ω → 0, Z is 1/(dI/dV) of two steady solves; at high ω, the geometric capacitance', () => {
  // DC: ω = 0 itself (the fixed-amount manifold) and ω a millionth of the slowest rate, against
  // the steady current's slope by central differences (two solves at V ± 1 µV: their own error
  // ~(dV/V_T)² of the curvature, 1e-9). High ω: ω/ω_relax ≥ 1e4, where every carrier is frozen
  // and the device is its dielectric between the plates (each Stern layer in series).
  const cases = [
    ['resistor at 0.01 V', fx.resistor(), 'right', 1e6, 11.7 * EPS0 / 1e-6, 1e18],
    ['two-carrier resistor', fx.resistor({ carriers: ['e-', 'h+'] }), 'right', 1e6, 11.7 * EPS0 / 1e-6, 1e18],
    ['diode at 0.3 V', fx.diode({ Va: 0.3 }), 'left', 1e-3, 11.7 * EPS0 / 4e-6, 1e17],
    ['diode at 0.6 V', fx.diode({ Va: 0.6 }), 'left', 1e-3, 11.7 * EPS0 / 4e-6, 1e17],
  ];
  for (const [name, def, side, slow, Cgeo, fast] of cases) {
    const { model, state } = steady(def);
    const G = dIdV(model, state, side);
    const r = Z(model, state, [0, slow, fast], { terminals: [side] });
    for (const q of [0, 1]) {
      assert.ok(Math.abs(r.Z.re[q] * G - 1) <= 1e-8, `${name}, ω ${r.omega[q]}: Z ${r.Z.re[q]} vs 1/(dI/dV) ${1 / G}`);
      assert.ok(Math.abs(r.Z.im[q]) <= 1e-5 * r.Z.re[q], `${name}: Im Z at ω ${r.omega[q]}`);
    }
    const C = r.Y.im[2] / fast;
    assert.ok(Math.abs(C / Cgeo - 1) <= 1e-7, `${name}: C at ω ${fast}: ${C} vs ε/L ${Cgeo}`);
  }
  // blocking cells: the DC admittance is exactly 0 (an open port: its current is iω·δQ), and at
  // high ω the dielectric in series with both Stern layers
  for (const [name, def, Cinf] of [['salt cell', fx.salt({ V: 0 }), 1 / (1e-6 / (78.4 * EPS0) + 2 / 0.2)], ['isomer cell', fx.isomers({ V: 0 }), 10 * EPS0 / 1e-6]]) {
    const { model, state } = steady(def);
    const r = Z(model, state, [0, 1e14]);
    assert.ok(r.Y.re[0] === 0 && r.Y.im[0] === 0, `${name}: Y(0) ${r.Y.re[0]} ${r.Y.im[0]}, exactly 0`);
    assert.equal(r.Z.re[0], Infinity);
    assert.ok(Math.abs(r.Y.im[1] / 1e14 / Cinf - 1) <= 1e-7, `${name}: C(∞) ${r.Y.im[1] / 1e14} vs ${Cinf}`);
  }
});

test('Kramers–Kronig: Im from Re on a dense ω grid, to the transform\'s own accuracy', () => {
  // The transform (impedance-helpers.js kkImag: Im χ(ω) = (2ω/π)·P∫₀^∞ (Re χ(x) − Re χ(ω))/(x² − ω²)
  // dx, trapezoid in ln ω) reproduces 1/(1 + iωτ) and a two-pole sum to 1.7e-4 of |χ| at 20 points
  // per decade, two decades in from the grid's ends (kk-check.mjs in the report's scratch). Here:
  // the diode's Z at 0.3 V (finite at 0, → 0 at ∞), and the salt cell's capacitance Y/(iω)
  // (Z has a pole at 0; C(ω) runs from the double layers' to the geometric one), each to 5e-4.
  const sets = [
    ['diode at 0.3 V, Z', fx.diode({ Va: 0.3 }), 'left', decades(2, 18, 20), (r, q) => [r.Z.re[q], r.Z.im[q]]],
    ['salt cell, Y/(iω)', fx.salt({ V: 0 }), 'right', decades(0, 14, 20), (r, q) => c.div([r.Y.re[q], r.Y.im[q]], [0, r.omega[q]])],
  ];
  for (const [name, def, side, omegas, chi] of sets) {
    const { model, state } = steady(def);
    const r = Z(model, state, omegas, { terminals: [side] });
    const re = Float64Array.from(omegas, (_, q) => chi(r, q)[0]), im = Float64Array.from(omegas, (_, q) => chi(r, q)[1]);
    let worst = 0;
    for (let q = 40; q < omegas.length - 40; q++) worst = Math.max(worst, Math.abs(kkImag(r.omega, re, q) - im[q]) / Math.hypot(re[q], im[q]));
    assert.ok(worst <= 5e-4, `${name}: |Im_KK − Im|/|χ| reaches ${worst}`);
  }
});

test('time domain: a small step through advance, transformed, is Y on its band', () => {
  // The salt cell at rest, its right plate stepped by ±10 µV (the odd part: the step's second-order
  // response cancels), stepped by BDF2 at rtol 1e-7 through log-spaced times to 2 ms (its RC time
  // is 3.5 µs, its slowest diffusion L²/π²D ~ 0.1 ms). With the plate's charge Q0 taken at the
  // jump (state.impulses) and the regular current i(t) → 0:
  //   Y(iω) = iω·[Q0 + ∫₀^∞ i(t)·e^{−iωt} dt] / δV,
  // the integral exact for i piecewise linear between samples (Filon). A second route through
  // different code (time steps, the transient readback, no pencil), on the band the samples
  // resolve: 1e3 … 1e6 rad/s, to 2e-3 of |Y|.
  const { model, state } = steady(fx.salt({ V: 0 }));
  const dV = 1e-5, times = decades(-11, Math.log10(2e-3), 50);
  const run = (sign) => {
    const samples = [[0, 0]];
    let s = state, Q0 = 0;
    for (const t1 of times) {
      const step = advance(model, s, { V: { left: 0, right: sign * dV } }, { t1, rtol: 1e-7, method: 'bdf2' });
      assert.ok(step.ok, step.reason);
      if (step.state.impulses) for (const e of step.state.impulses) Q0 += e.terminals.right.charge;
      s = step.state;
      samples.push([t1, s.terminals.right.current]);
    }
    return { samples, Q0 };
  };
  const up = run(1), down = run(-1);
  const omegas = decades(3, 6, 4), r = Z(model, state, omegas);
  for (let q = 0; q < omegas.length; q++) {
    const w = omegas[q];
    // ∫ i e^{−iωt} dt of the odd part, exact for i linear between samples
    const odd = up.samples.map(([t, a], k) => [t, (a - down.samples[k][1]) / 2]);
    const [ir, ii] = transform(odd, w);
    const Q0 = (up.Q0 - down.Q0) / 2;
    const Yt = c.div(c.mul([0, w], [Q0 + ir, ii]), [dV, 0]), Yz = [r.Y.re[q], r.Y.im[q]];
    assert.ok(c.abs(c.sub(Yt, Yz)) <= 2e-3 * c.abs(Yz), `ω ${w}: step response ${Yt} vs impedance ${Yz}`);
  }
});

test('mirror and permutation: the reversed stack read at its other terminal, and species listed in another order, give the same Z', () => {
  const omegas = decades(-1, 16, 1);
  const same = (a, b, what) => {
    for (let q = 0; q < omegas.length; q++) {
      assert.ok(Math.abs(a.Z.re[q] - b.Z.re[q]) <= 1e-9 * Math.hypot(a.Z.re[q], a.Z.im[q]) && Math.abs(a.Z.im[q] - b.Z.im[q]) <= 1e-9 * Math.hypot(a.Z.re[q], a.Z.im[q]), `${what}, ω ${omegas[q]}: ${a.Z.re[q]} ${a.Z.im[q]} vs ${b.Z.re[q]} ${b.Z.im[q]}`);
    }
  };
  for (const Va of [0, 0.3]) {
    const a = steady(fx.diode({ Va })), b = steady(fx.diode({ Va, mirrored: true }));
    same(Z(a.model, a.state, omegas, { terminals: ['left'] }), Z(b.model, b.state, omegas, { terminals: ['right'] }), `diode at ${Va} V mirrored`);
  }
  {
    const def = fx.salt({ V: 0.05 }), mirror = { ...def, contacts: { left: def.contacts.right, right: def.contacts.left } };
    const a = steady(def), b = steady(mirror);
    same(Z(a.model, a.state, omegas, { terminals: ['right'] }), Z(b.model, b.state, omegas, { terminals: ['left'] }), 'salt at 0.05 V mirrored');
    const permuted = { ...def, species: [...def.species].reverse() };
    const p = steady(permuted);
    same(Z(a.model, a.state, omegas), Z(p.model, p.state, omegas), 'salt species reversed');
  }
  {
    const def = fx.resistor({ carriers: ['e-', 'h+'] }), permuted = { ...def, species: [...def.species].reverse() };
    const a = steady(def), p = steady(permuted);
    same(Z(a.model, a.state, omegas), Z(p.model, p.state, omegas), 'two-carrier resistor species reversed');
  }
});

test('cancellation: the resistor\'s exact R ∥ C at ωτ from 1e-10 to 1e10, each part to 1e-12 of itself', () => {
  // A uniform resistor at equilibrium between ohmic contacts is exactly G + iωC on its grid: the
  // response is a uniform field (δn = 0 at every node), so G = F²z²Dc/(RT·L), c = N_D, and C = ε/L,
  // both from the definition alone. At ωτ = 1e-10, Im Z is 1e-10 of Re Z; at 1e10, Re Z is 1e-20
  // of |Z|. Each is a small part beside a large one, read here to 1e-12 of itself: J and M are
  // bound from their own stencils (never as a difference of two assemblies, 1.x's (X(dt) − X(∞))·dt),
  // and the drive enters the forms, never a rounded right-hand side.
  const ND = fx.perCm3(1e16), L = 1e-6, RT = R * fx.T300;
  const { model, state } = steady(fx.resistor({ ND, L, V: 0 }));
  const G = (F * F * fx.si.Dn * ND) / (RT * L), C = (11.7 * EPS0) / L, tau = C / G;
  const omegas = decades(-10, 10, 1).map((x) => x / tau);
  const r = Z(model, state, omegas);
  for (let q = 0; q < omegas.length; q++) {
    const want = c.div([1, 0], [G, omegas[q] * C]);
    assert.ok(Math.abs(r.Z.re[q] / want[0] - 1) <= 1e-12, `ωτ ${omegas[q] * tau}: Re Z ${r.Z.re[q]} vs ${want[0]}`);
    assert.ok(Math.abs(r.Z.im[q] / want[1] - 1) <= 1e-12, `ωτ ${omegas[q] * tau}: Im Z ${r.Z.im[q]} vs ${want[1]}`);
  }
});

test('cancellation: a junction whose current is 1e-17 of its contacts\' terms, read where it is resolved', () => {
  // 1e18 cm⁻³ on both sides (1.x's test of the same name): what passes is minority carriers of
  // ~1e8 per m³ reaching the far contacts. Each contact's readback is a majority conductance times
  // a level difference 1e-17 of its size; the depletion region's cuts read it. Re Y at low ω is
  // the steady dI/dV (two solves), and C = Im Y/ω the junction's dQ/dV (its face's displacement in
  // two solves), with the same Z from the extended route (the pair solve refined to 1e-25).
  const NA = fx.perCm3(1e18);
  const def = fx.diode({ NA, ND: NA, L: 1e-6 });
  const { model, state } = steady(def);
  const G = dIdV(model, state, 'left', 1e-4);
  const charge = (V) => {
    const s = solve(model, state, { V: { left: V, right: 0 } });
    assert.ok(s.ok, s.reason);
    return solution(model, s.state).faces.find((f) => f.kind === 'D').value; // (C/m²: the multiplier, or a shared tie's readback)
  };
  const Cj = (charge(1e-4) - charge(-1e-4)) / 2e-4; // (the p side up: the depletion charge falls, D across the face with it)
  const omegas = [1e-6, 1e2];
  const r = Z(model, state, omegas, { terminals: ['left'] }), fine = Z(model, state, omegas, { terminals: ['left'], xtol: 1e-25 });
  assert.ok(Math.abs(r.Y.re[0] / G - 1) < 1e-4, `Re Y ${r.Y.re[0]} vs dI/dV ${G}`);
  for (let q = 0; q < 2; q++) {
    assert.ok(Math.abs(r.Y.im[q] / omegas[q] / Cj - 1) < 1e-6, `ω ${omegas[q]}: C ${r.Y.im[q] / omegas[q]} vs dQ/dV ${Cj}`);
    assert.ok(Math.abs(r.Y.re[q] - fine.Y.re[q]) <= 1e-10 * Math.abs(fine.Y.re[q]) && Math.abs(r.Y.im[q] - fine.Y.im[q]) <= 1e-10 * Math.abs(fine.Y.im[q]), `ω ${omegas[q]}: the default and the extended route`);
    assert.match(r.points[q].readAt, /cut/, 'read across the junction, not at a contact');
  }
});

test('a reverse-biased junction, drift and diffusion cancelling across its depletion region: every reading one current, Re Y the steady dI/dV', () => {
  // 1e17 cm⁻³ each side at −1 V: what passes is 1.3e-8 S/m², and across the depletion region each SG
  // flux's derivative is a difference of drift and diffusion terms far larger than it. A reading
  // whose coefficients were rounded per term (slope·F/V_T) carried ε of each of those into the net,
  // 1e-14 of the current: two cuts then disagreed beyond their resolutions and the point was refused
  // (the fool set's find). Read with the rows' own coefficients, every reading agrees.
  const N = fx.perCm3(1e17), { model, state } = steady(fx.diode({ NA: N, ND: N, L: 1e-6, Va: -1 }));
  const G = dIdV(model, state, 'left', 1e-4);
  const r = Z(model, state, [0, 1e-6, 1, 1e6], { terminals: ['left'] });
  for (const q of [0, 1]) assert.ok(Math.abs(r.Y.re[q] / G - 1) < 1e-6, `ω ${r.omega[q]}: Re Y ${r.Y.re[q]} vs dI/dV ${G}`);
  // (read with the rows' own coefficients the readings agree to rounding, where rounded ones left 1e-14)
  for (const p of r.points) assert.equal(p.spread, 0, `ω ${p.omega}: the readings disagree beyond their round-offs by ${p.spread} of the current`);
});

// a current that crosses a reaction: A⁺ held at the left Stern electrode, B⁺ at the right, A⁺ ⇌ B⁺
// between them (k = 1 s⁻¹, slow beside the transport); and Na⁺ held at pinned-φ electrodes with Cl⁻
// closed, where the conserved amount's row reads the held φ̂ beside it (the cold review's devices)
const relay = (k, V) => {
  const el = (v, sp) => ({ V: v, terminal: sp, species: { [sp]: 'equilibrium' }, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 });
  return { T: 298.15, species: [{ name: 'A+', z: 1 }, { name: 'B+', z: 1 }, { name: 'Cl-', z: -1 }],
    materials: { water: { epsr: 78.4, species: { 'A+': { D: 1e-9, mu0: 0, cRef: 1000 }, 'B+': { D: 1e-9, mu0: -1000, cRef: 1000 }, 'Cl-': { D: 1e-9, mu0: 0, cRef: 1000 } } } },
    regions: [{ material: 'water', length: 1e-6, c0: { 'A+': 0.4, 'B+': 0.6, 'Cl-': 1 } }], bulkReactions: [{ equation: 'A+ = B+', kf: { water: k } }],
    contacts: { left: el(0, 'A+'), right: el(V, 'B+') } };
};
const pinnedNa = (V, cells) => {
  const d = fx.salt({ V }), el = (v) => ({ V: v, terminal: 'Na+', species: { 'Na+': 'equilibrium' }, phi: 'pinned', zeroCharge: -0.177 });
  return { ...d, regions: [{ ...d.regions[0], ...(cells && { grid: { minCells: cells, hmax: 1 } }) }], contacts: { left: el(0), right: el(V) } };
};

test('DC against steady solves, which share no stencils with the small signal: a current through a reaction, a closed ion in pinned boxes', () => {
  // Y(0) is the steady current's slope. Two steady solves difference the residual's values, not its
  // slopes, so a wrong slope, a wrong stencil or a wrong law row moves Y(0) and not them (the
  // energy balance can't see these: both its sides move together). Central differences at 0.2 and
  // 0.1 mV, Richardson. And on the pinned cell, whose two terminals are alike, Y_LL = Y_RR.
  const fd = (model, state, side) => (4 * dIdV(model, state, side, 1e-4) - dIdV(model, state, side, 2e-4)) / 3;
  const cases = [
    ['a current through A⁺ ⇌ B⁺ (k = 1 s⁻¹) at 0.05 V', relay(1, 0.05), ['right', 'left']],
    ['the same at rest, k = 1e3 s⁻¹', relay(1e3, 0), ['right']],
    ['Na⁺ through pinned-φ electrodes, Cl⁻ closed, 3 cells, 0.05 V', pinnedNa(0.05, 3), ['right', 'left']],
    ['the same on its default grid', pinnedNa(0.05), ['right', 'left']],
    ['diode at 0.3 V', fx.diode({ Va: 0.3 }), ['left']],
    ['two-carrier resistor', fx.resistor({ carriers: ['e-', 'h+'] }), ['right']],
  ];
  for (const [name, def, sides] of cases) {
    const { model, state } = steady(def);
    const r = Z(model, state, [0], { terminals: sides });
    sides.forEach((side, a) => {
      const y = r.Y.re[(0 * sides.length + a) * sides.length + a], G = fd(model, state, side);
      assert.ok(Math.abs(y / G - 1) < 1e-6, `${name}, ${side}: Y(0) ${y} vs dI/dV ${G}`);
    });
    if (sides.length === 2 && name.startsWith('Na')) assert.ok(Math.abs(r.Y.re[0] / r.Y.re[3] - 1) < 1e-12, `${name}: Y_RR ${r.Y.re[0]} vs Y_LL ${r.Y.re[3]}`);
  }
});

test('the double range: an ω whose storage products would be subnormal is refused, an exact zero accepted only at DC or from nothing', () => {
  // The cold review's find: at ω = 1e-315 rad/s the salt cell's C·ω came back 30% off and 1e-320 as
  // an exact zero, both ok with a round-off of 0. ω times the smallest storage coefficient below
  // 2^-1022/ε is refused, with the DC limit offered; well above it, right.
  const { model, state } = steady(fx.salt({ V: 0 }));
  const r = impedance(model, state, { omegas: [1e-320, 1e-315, 1e-308, 1e-250, 0, 1] });
  for (const q of [0, 1, 2]) {
    assert.equal(r.points[q].ok, false, `ω ${r.omega[q]}`);
    assert.match(r.points[q].reason, /below what doubles carry/);
  }
  // (the cell's own capacitance, its grid's: at 1 rad/s it is already the low-frequency one)
  const C = r.Y.im[5] / 1;
  assert.ok(r.points[3].ok && Math.abs(r.Y.im[3] / 1e-250 / C - 1) < 1e-9, `ω 1e-250: C ${r.Y.im[3] / 1e-250} vs ${C} at 1 rad/s`);
  assert.ok(r.points[4].ok && r.Y.re[4] === 0 && r.Y.im[4] === 0, 'DC: a blocking cell\'s exact zero');
  // and an exact zero that is the answer at ω > 0: a contact whose voltage nothing reads (no species
  // held, φ held neutral) is open, its response exactly 0 (the cold review's helper's device)
  const open = steady({ ...fx.salt({}), contacts: { left: { V: 0, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 }, right: {} } });
  const ro = Z(open.model, open.state, [0, 1, 1e6], { terminals: ['right', 'left'] });
  for (let q = 0; q < 3; q++) assert.ok(ro.currents.re[(q * 2 + 0) * 2 + 0] === 0 && ro.currents.re[(q * 2 + 1) * 2 + 0] === 0, `ω ${ro.omega[q]}: driving the open contact moves nothing`);
});

test('laws: false is always probed: a closed amount\'s mode, held by iωM alone, is refused, never returned', () => {
  // With laws and the probe both off, Na⁺ held at two Stern electrodes (a DC path) beside closed Cl⁻
  // returned Y = 5840.55 S/m² at ω = 1e-32 for the true 3271.87, its round-off 9e-16 (each row's
  // floor hid the iωM part). laws: false now probes regardless: refused, or right.
  const d = fx.salt({ V: 0.05 }), el = (v) => ({ V: v, terminal: 'Na+', species: { 'Na+': 'equilibrium' }, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 });
  const { model, state } = steady({ ...d, contacts: { left: el(0), right: el(0.05) } });
  const omegas = [1e-32, 1e-24, 1e-16, 1e-8, 1];
  const ref = Z(model, state, omegas), off = impedance(model, state, { omegas, laws: false, probe: false });
  for (let q = 0; q < omegas.length; q++) {
    if (!off.points[q].ok) continue;
    const a = [off.Y.re[q], off.Y.im[q]], b = [ref.Y.re[q], ref.Y.im[q]];
    assert.ok(c.abs(c.sub(a, b)) <= 1e-6 * c.abs(b), `ω ${omegas[q]}: laws off ${a} vs ${b}`);
  }
  assert.equal(off.points[0].ok, false, 'ω = 1e-32 refused');
});

test('converge or say why: a singular pencil refused, a bad request, a state that isn\'t steady, an unresolved current', () => {
  const { model, state } = steady(fx.salt({ V: 0 }));
  // without its laws, the closed cell's DC pencil is singular: refused by the factor's probe, not solved
  const open = impedance(model, state, { omegas: [0, 1e3], laws: false });
  assert.equal(open.points[0].ok, false);
  assert.match(open.points[0].reason, /refused/);
  assert.equal(open.points[1].ok, true);
  assert.ok(Number.isNaN(open.Z.re[0]) && Number.isNaN(open.Y.re[0]), 'no number where it was refused');
  // the same answer with and without the laws at ω > 0: the law's row is implied by the others there
  const withLaws = Z(model, state, [1e3]);
  assert.ok(Math.abs(withLaws.Z.re[0] / open.Z.re[1] - 1) < 1e-10 && Math.abs(withLaws.Z.im[0] / open.Z.im[1] - 1) < 1e-10);
  assert.match(impedance(model, state, { omegas: [-1] }).reason, /≥ 0/);
  assert.match(impedance(model, state, { omegas: [1], terminals: ['nope'] }).reason, /no terminal/);
  assert.match(impedance(model, { ...state, status: 'stepped' }, { omegas: [1] }).reason, /steady/);
  const moved = { ...state, u: state.u.map((v, k) => (k === 7 ? v + 1e-3 : v)) };
  assert.match(impedance(model, moved, { omegas: [1] }).reason, /not steady/);
  // a readback stencil pointed at another slope after compile: the readings disagree, and the
  // point is refused with the two readings, never returned
  {
    const e = steady(fx.resistor());
    const src = e.model.layout.stencils.srcJr, saved = Int32Array.from(src);
    src.fill(e.model.layout.stores[0].offset);
    try {
      const bad = impedance(e.model, e.state, { omegas: [0, 1e9] });
      for (const p of bad.points) assert.match(p.reason ?? 'ok', /isn't one current/, 'a disagreement refused');
    } finally {
      src.set(saved);
    }
  }
  // a refused point leaves no finite number anywhere, the readbacks' twin included
  {
    const refusedPoint = impedance(model, state, { omegas: [0], laws: false });
    assert.equal(refusedPoint.points[0].ok, false);
    assert.ok([...refusedPoint.diagnostics.readbacks.re, ...refusedPoint.currents.re].every(Number.isNaN), 'NaN everywhere at a refused point');
  }
  // two cuts agreeing to 2.7e-14 of the current are one current (a 1e18 junction at −3 V, DC: it was
  // refused while its round-offs, estimates and not bounds, were 1e-24)
  {
    const j3 = steady(fx.diode({ NA: fx.perCm3(1e18), ND: fx.perCm3(1e18), L: 1e-6, Va: -3 }));
    // (and at 1e-6 rad/s, whose factor the first exchange budget leaves singular and another gives)
    const r3 = Z(j3.model, j3.state, [0, 1e-6], { terminals: ['left'] });
    const G3 = dIdV(j3.model, j3.state, 'left', 1e-3);
    for (const q of [0, 1]) assert.ok(Math.abs(r3.Y.re[q] / G3 - 1) < 1e-4, `−3 V, ω ${r3.omega[q]}: Y ${r3.Y.re[q]} vs dI/dV ${G3}`);
    assert.ok(r3.points[0].spread < 1e-8, `the readings' spread ${r3.points[0].spread}`);
  }
  // a current no reading resolves: the junction's at a looser currentTol passes, at an absurd one not
  const j = steady(fx.diode({ NA: fx.perCm3(1e18), ND: fx.perCm3(1e18), L: 1e-6 }));
  const strict = impedance(j.model, j.state, { omegas: [1e-6], terminals: ['left'], currentTol: 1e-30 });
  assert.equal(strict.points[0].ok, false);
  assert.match(strict.points[0].reason, /isn't resolved/);
});
