// The slice's four devices, each against an analytic prediction (test2/slice-fixtures.js), solved
// cold from their 1.x definitions through compile → records → facts → one assembler → Newton.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve, direction } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { FARADAY as F, GAS_CONSTANT as R, EPS0 } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';

const steady = (def, controls) => {
  const model = compile(def);
  const result = solve(model, null, controls);
  assert.ok(result.ok, result.reason);
  return { model, result, sol: solution(model, result.state) };
};
const spread = (values) => Math.max(...values.filter(Number.isFinite)) - Math.min(...values.filter(Number.isFinite));
const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} vs ${b} (${((a - b) / b).toExponential(2)})`);

test('resistor: I = σAΔV/L between ohmic contacts, one carrier and two', () => {
  for (const carriers of [['e-'], ['e-', 'h+']]) {
    const ND = fx.perCm3(1e16), L = 1e-6, V = 0.01;
    const { sol } = steady(fx.resistor({ ND, L, V, carriers }));
    const RT = R * fx.T300;
    // the uniform neutral bulk: n − p = N_D, n·p = n_i² where both carriers are held
    const n = carriers.length === 1 ? ND : ND / 2 + Math.sqrt((ND * ND) / 4 + fx.ni2());
    const p = carriers.length === 1 ? 0 : fx.ni2() / n;
    const sigma = (F * F * (fx.si.Dn * n + fx.si.Dp * p)) / RT;
    near(sol.terminals.right.current, (sigma * V) / L, 1e-12, `${carriers}: current into the higher-voltage terminal`);
    assert.ok(Math.abs(sol.terminals.left.current + sol.terminals.right.current) <= 1e-12 * sol.terminals.right.current, 'Kirchhoff');
  }
});

test('pn diode at equilibrium: every μ̄ flat, the built-in potential V_T ln(n_n p_p/n_i²), field-free bulks', () => {
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), RT = R * fx.T300, VT = RT / F;
  const { sol } = steady(fx.diode({ NA, ND }));
  for (const [name, mu] of Object.entries(sol.mu)) assert.ok(spread(mu) <= 1e-12 * RT, `${name}: μ̄ spread ${spread(mu) / RT} RT`);
  const pp = NA / 2 + Math.sqrt((NA * NA) / 4 + fx.ni2()), nn = ND / 2 + Math.sqrt((ND * ND) / 4 + fx.ni2());
  const vbi = sol.phi.at(-1) - sol.phi[0];
  // (exact at the neutral contacts; its quasi-neutral limit V_T ln(N_A N_D/n_i²) is the same number
  // to 3e-14 at N/n_i ~ 1e6, so it isn't a second check)
  near(vbi, VT * Math.log((nn * pp) / fx.ni2()), 1e-12, 'built-in potential, exact at the neutral contacts');
  // 1.5 µm from the junction (36 Debye lengths, 10 depletion widths), the bulk is field-free
  const at = (x) => sol.x.findIndex((v) => v >= x);
  assert.ok(Math.abs(sol.phi[at(0.5e-6)] - sol.phi[0]) < 1e-9 && Math.abs(sol.phi[at(3.5e-6)] - sol.phi.at(-1)) < 1e-9);
  assert.equal(sol.terminals.left.current, 0);
});

test('pn diode forward: converges at 0.3 and 0.6 V, the short-diode law at low injection, mirror-symmetric', () => {
  const N = fx.perCm3(1e16), L = 2e-6, RT = R * fx.T300, VT = RT / F;
  const vbi = VT * Math.log((N * N) / fx.ni2());
  for (const Va of [0.3, 0.6]) {
    const { sol } = steady(fx.diode({ Va, L }));
    const I = sol.terminals.left.current;
    assert.ok(I > 0 && Math.abs(I + sol.terminals.right.current) <= 1e-10 * I, `${Va} V: Kirchhoff (${I}, ${sol.terminals.right.current})`);
    if (Va === 0.3) {
      // low injection (p_n ≈ n_i²/N_D·e^{Va/V_T} ≈ 5e-8 N_D): diffusion across each quasi-neutral
      // bulk, short to its ohmic contact, the depletion approximation for its width
      const W = Math.sqrt(((2 * fx.si.epsr * EPS0 * (vbi - Va)) / F) * (2 / N));
      const shockley = F * fx.ni2() * (fx.si.Dp / (N * (L - W / 2)) + fx.si.Dn / (N * (L - W / 2))) * Math.expm1(Va / VT);
      // (measured 4.9e-3 below it: within the depletion approximation's own error, a sharp edge
      // and a quasi-Fermi level flat across the junction)
      near(I, shockley, 1e-2, 'short-diode Shockley current');
    }
    const mirror = steady(fx.diode({ Va, L, mirrored: true })).sol;
    near(mirror.terminals.right.current, I, 1e-9, `${Va} V: the mirrored junction's current, read at its p contact`);
    const n = sol.x.length;
    for (let k = 0; k < n; k++) assert.ok(Math.abs(mirror.phi[n - 1 - k] - (sol.phi[k] - sol.phi[0] + mirror.phi.at(-1))) < 1e-9, `φ mirrored at node ${k}`);
  }
});

test('salt between blocking plates: no current, each inventory held, μ̄ flat, Stern + Gouy–Chapman charge as the grid refines', () => {
  const c0 = 1, C = 0.2, V = 0.1, L = 1e-6, epsr = 78.4, RT = R * fx.T298, VT = RT / F;
  const errors = [];
  for (const grid of [{ hmin: 1e-9, hmax: 5e-9, ratio: 1.05 }, { hmin: 0.5e-9, hmax: 2.5e-9, ratio: 1.05 }]) {
    const { model, sol, result } = steady(fx.salt({ c0, C, V, L, epsr, grid }));
    // (over the two stretches, then the two terminals' charges, which a held voltage leaves free)
    assert.deepEqual(model.drive().conserved, [[1, 0, 0, 0], [0, 1, 0, 0]], 'two inventories, kept apart');
    assert.equal(result.diagnostics.laws, 2);
    for (const a of sol.amounts) near(a, c0 * L, 1e-12, 'inventory, to the law tolerance');
    for (const [name, mu] of Object.entries(sol.mu)) assert.ok(spread(mu) <= 1e-12 * RT, `${name}: μ̄ spread ${spread(mu) / RT} RT`);
    // (no species is held at a blocking plate, so its current is zero by construction: the check
    // that means something is that no terminal supplies a species at all)
    assert.ok(!model.layout.readbacks.some((rb) => rb.kind === 'supply'), 'nothing crosses a blocking plate');
    const ws = sol.workspace, qL = sol.terminals.left.charge, qR = sol.terminals.right.charge;
    assert.ok(model.layout.stores.filter((st) => st.terminal >= 0).length === 2, 'each plate\'s charge a store');
    assert.ok(Math.abs(qL + qR) <= 1e-12 * qR, 'the cell holds no net charge');
    // the bulk's own salt, which the layers drew on
    const mid = model.layout.stores.find((st) => st.box === sol.x.length >> 1 && st.species === 0);
    const cb = ws.amount[mid.index] / mid.measure, A = Math.sqrt(8 * epsr * EPS0 * RT * cb);
    let lo = 0, hi = C * V;
    for (let k = 0; k < 200; k++) {
      const m = (lo + hi) / 2;
      if (m / C + 2 * VT * Math.asinh(m / A) < V / 2) lo = m; else hi = m;
    }
    errors.push(qR / lo - 1);
  }
  // 2.4e-3 then 8.1e-4: the half-cell's charge lumped at the plate, which the box method makes O(h)
  assert.ok(errors[0] > 0 && errors[0] < 3e-3 && errors[1] > 0 && errors[1] < 1e-3 && errors[1] < errors[0] / 2, `${errors}`);
});

test('isomers A ⇌ B, closed: the equilibrium ratio from μ°, the total held, Laplace between the plates', () => {
  const muA = 0, muB = -2000, cA = 1, cB = 0.5, L = 1e-6, V = 0.1, RT = R * fx.T298;
  for (const D of [1e-9, 0]) {
    const def = fx.isomers({ muA, muB, cA, cB, L, V });
    for (const s of Object.values(def.materials.film.species)) s.D = D;
    const { model, sol } = steady(def);
    const K = Math.exp(-(muB - muA) / RT), total = (cA + cB) * L;
    // mobile: one law over the device; immobile: one per node, each its own box's total
    assert.equal(model.drive().conserved.length, D > 0 ? 1 : sol.x.length);
    const [nA, nB] = D > 0 ? sol.amounts : [0, 1].map((i) => sol.amounts.filter((_, s) => s % 2 === i).reduce((a, b) => a + b, 0));
    near(nB / nA, K, 1e-13, `D ${D}: c_B/c_A`);
    near(nA + nB, total, 1e-12, `D ${D}: the total, to the law tolerance`);
    for (let k = 0; k < sol.x.length; k++) assert.ok(Math.abs(sol.phi[k] - (V * sol.x[k]) / L) < 1e-12, 'φ linear');
  }
});

test('a floating base held only by leaks 1e-24 of its own conductance refuses, saying why, never converges wrong', () => {
  // 1.x's newton.test.js device: n/p⁺/n GaAs without recombination, the base's holes reaching the
  // contacts only through the n layers (n_i²/N ~ 1e-5 per cm³). Every row passes its own test with
  // the base at the emitter's level; where its leaks balance is 0.24 V below at −0.3 V (that test's
  // Slotboom check). Solving it needs the islands round, not in the slice: Kirchhoff says so.
  const GaAs = { T: 300, epsr: 13.1, species: { 'e-': { D: 0.021974199818470205, mu0: 0, cRef: 0.7804533615717079 }, 'h+': { D: 0.0010340799914574212, mu0: 137395.11294359344, cRef: 11.623773470216928 } } };
  const contact = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
  const def = {
    T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { GaAs },
    regions: [{ material: 'GaAs', length: 4e-7, fixedCharge: 16021.766339999998 }, { material: 'GaAs', length: 2e-7, fixedCharge: -801088.317 }, { material: 'GaAs', length: 9e-7, fixedCharge: 48065.29902 }],
    contacts: { left: contact(0), right: contact(-0.3) },
  };
  const model = compile(def), r = solve(model, null, {});
  assert.equal(r.ok, false);
  // (the base's hole stretch: its two exchanges, read back at the held boxes, don't balance;
  // Kirchhoff sees the same island in the currents, and refused first while each contact's supply
  // was a multiplier slot)
  assert.match(r.reason, /Kirchhoff fails|doesn't balance/);
  // without the correction and Kirchhoff tests, the same Newton "converges" there, wrongly; its
  // first factor's probe says the matrix is singular to working precision for a generic forcing
  const blind = solve(model, null, {}, { stepTol: 1e300, kirchhoffTol: 1e300 });
  assert.ok(blind.ok);
  assert.match(blind.diagnostics.matrix, /singular to working precision/);
  const { left, right } = solution(model, blind.state).terminals;
  assert.ok(Math.abs(left.current + right.current) > 0.1 * Math.abs(left.current), `${left.current}, ${right.current}`);
});

test('slow modes the rows can\'t see refuse, saying which identity fails: a charged well, a frozen reaction', () => {
  // The cold review's N6: one cation through lead | barrier | well | barrier | lead, 0.2 V across,
  // the barriers B·RT high. At B = 20 the well sits at V_X = 0.099980 V (1.26.0 agrees); at B = 88
  // every row, the correction and Kirchhoff passed with the well at 0 V, its barriers carrying
  // 2.8e-56 and −2.7e-33 A/m² into it. Now the cuts along its stretch disagree, and it says so.
  const RT = R * fx.T298;
  const well = (B) => {
    const mat = (mu) => ({ epsr: 78, species: { 'X+': { D: 1e-9, mu0: mu, cRef: 1000 } } });
    const reg = (material) => ({ material, length: 1e-7, fixedCharge: -1 * F });
    const contact = (V) => ({ V, terminal: 'X+', phi: 'bulk', species: { 'X+': 'equilibrium' } });
    return { T: fx.T298, species: [{ name: 'X+', z: 1 }], materials: { lead: mat(0), barrier: mat(B * RT) },
      regions: [reg('lead'), reg('barrier'), reg('lead'), reg('barrier'), reg('lead')], interfaces: Array(4).fill({ dipole: 0 }),
      contacts: { left: contact(0), right: contact(0.2) } };
  };
  const { model, sol } = steady(well(20)), g = model.spec.grid, mid = (g.regionStart[2] + g.regionEnd[2]) >> 1;
  near(sol.mu['X+'][mid] / F, 0.09998, 1e-5, 'the well at B = 20');
  // at B = 28 its Newton matrices lose 14 digits and refine slowly, but they refine: not refused
  // (solve-fix's probe once refused it, failing a budget spent with the rows still improving)
  const at28 = steady(well(28));
  near(at28.sol.mu['X+'][mid] / F, 0.09998, 1e-5, 'the well at B = 28');
  // (Since solve-fix's operator the linear solves are faithful to the e^−88 leaks, so Newton's
  // correction of the well's level grows tenfold a step until it overflows, and that refuses it;
  // the cuts' check, which refused the wrong "converged" state the old solve led to, is not reached.)
  const deep = solve(compile(well(88)), null, {});
  assert.equal(deep.ok, false);
  assert.match(deep.reason, /isn't one flux|overflows|singular/);
  // The review's N3: the isomer cell with k_f = 1e-18 s⁻¹ stays at n_B/n_A = 0.5, where it began
  // (K = 2.24): each row passes; the stretch's balance doesn't.
  // (since solve-fix's operator, refused at its first factor: the reaction's mode lost all its digits)
  const frozen = solve(compile(fx.isomers({ kf: 1e-18 })), null, {});
  assert.equal(frozen.ok, false);
  assert.match(frozen.reason, /doesn't balance|singular/);
});

test('Newton\'s direction: a refused factor or a solve that is not ok is a reason, never a step', () => {
  const opts = { solveTolerances: [1e-12, 1e-8] }, out = new Float64Array(2);
  const calls = [];
  const notOk = {
    factor: (o) => calls.push(['factor', o.probe]),
    solve: (rhs, x, o) => { calls.push(['solve', o.rtol, o.xtol]); return { ok: false, reason: 'stalled', steps: 3, backward: 0.5, forward: Infinity, digitsLost: 9 }; },
  };
  const reason = direction(notOk, out, out, 0, opts, true);
  assert.equal(typeof reason, 'string');
  assert.match(reason, /stalled after 3 steps, backward error 5\.00e-1, 9\.0 digits lost/);
  // each tolerance tried, the probe asked for, no forward stop (Newton's next residual is the true one)
  assert.deepEqual(calls, [['factor', true], ['solve', 1e-12, Infinity], ['solve', 1e-8, Infinity]]);
  const refused = { factor: () => { throw new Error('operator: singular Schur complement: 16.0 digits lost'); }, solve: () => assert.fail('solved a refused factor') };
  assert.match(direction(refused, out, out, 0, opts), /singular Schur complement/);
  const ok = { factor() {}, solve: (rhs, x, o) => ({ ok: o.rtol === 1e-8, reason: 'budget', steps: 8, backward: 1e-10, forward: Infinity, digitsLost: 3 }) };
  assert.equal(direction(ok, out, out, 0, opts), 1e-8, 'the looser tolerance, where the tighter is not met');
});
