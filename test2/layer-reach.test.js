// The analytic diffuse layer's reach (conditions.js): the isotherm is a semi-infinite layer, so it
// needs its bulk to reach well past it. Against a bath at d (a contact holding the salt), a layer
// holds coth(d/λ_D) of a semi-infinite one's charge at a small drop (linear Poisson–Boltzmann);
// against a midplane, tanh(d/λ_D): off by about reach = 2e^{−2d/λ_D}, read out per layer and refused
// past 1e-2. Its closed form, stated before testing: the analytic face's capacitance over the
// resolved one's, less 1, is (tanh(d/λ_D) − 1)·C_s/(C_s + εκ) at a small drop (the Stern C_s in
// series with the layer's εκ), for NaCl at 0.01 mol/m³ (λ_D 96 nm) across d = λ_D/0.1 to λ_D/0.35, at
// 10 mV, 25 °C. And a held current that hands the layers the bulk's ions: its refusal names them.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { impedance } from '../src2/impedance.js';
import { advance } from '../src2/advance.js';
import { solution } from '../src2/readout.js';
import { FARADAY as F, GAS_CONSTANT, EPS0 } from '../src2/constants.js';
import { saltCell, NACL } from './diffuse-fixtures.js';
import { metal, held, feSpecies } from './electrode-fixtures.js';

const T = 298.15, RT = GAS_CONSTANT * T, eps = 78.3 * EPS0;

test('a layer\'s reach across its bulk: the analytic capacitance off the resolved one\'s by tanh(d/λ_D) − 1 (the Stern gap in series), read out as 2e^{−2d/λ_D}, refused past 1e-2', () => {
  const c = 0.01, lam = Math.sqrt((eps * RT) / (2 * F * F * c)), Cd = eps / lam, Cs = 0.2;
  const C = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { C: impedance(m, s.state, { terminals: ['right'], omegas: [1e-3] }).Y.im[0], layers: solution(m, s.state).layers }; };
  for (const ratio of [0.1, 0.25, 0.3, 0.35]) {
    const L = lam / ratio, d = L;
    const a = C(saltCell({ ions: NACL(c), V: 0.01, L, grid: { hmin: L / 4, hmax: L / 2 } }));
    // the resolved face on two grids, Richardson's limit (second order)
    const [r1, r2] = [[2e-10, 40, 1.05], [1e-10, 80, 1.025]].map(([h, k, q]) => C(saltCell({ ions: NACL(c), V: 0.01, L, analytic: false, grid: { hmin: Math.min(h, lam / (h === 2e-10 ? 100 : 200)), hmax: L / k, ratio: q } })).C);
    const gap = a.C / (r2 + (r2 - r1) / 3) - 1, want = (Math.tanh(d / lam) - 1) * (Cs / (Cs + Cd));
    assert.ok(Math.abs(gap - want) <= 0.02 * Math.abs(want) + 5e-6, `λ_D/d ${ratio}: analytic/resolved − 1 = ${gap} vs ${want}`);
    for (const l of a.layers) {
      near(l.span, d, 1e-12, 'its bulk');
      near(l.reach, 2 * Math.exp((-2 * d) / l.debye), 1e-12, 'its reach');
      near(l.debye, lam, 1e-6, 'its λ_D');
    }
  }
  // past 1e-2 (d < 2.65 λ_D): refused by name, the state's λ_D and bulk in it
  const m = compile(saltCell({ ions: NACL(c), V: 0.01, L: lam / 0.38, grid: { hmin: lam / 1.6, hmax: lam / 0.8 } })), s = solve(m, null);
  assert.ok(!s.ok && /diffuse layer on its (left|right) side reaches across its bulk: λ_D 9\.6\d+e-8 m .* off by about 2e\^\{−2d\/λ_D\} = 0\.0104 \(past 0\.01\)/.test(s.reason), s.reason);
});

test('a held current that hands the layers the bulk\'s ions: refused where its path leaves the layers\' conditions, the thinned ions named', () => {
  // the review's low-salt cell (Fe³⁺/Fe²⁺ 0.1 mol/m³ in 1 mol/m³ NaCl, 1 µm, D 1e-7), stepped from 1e-5
  // to 3e-5 A/m², past Frumkin's fold (2.75e-5): V climbs as the layers charge, and they take the
  // bulk's ions (its NaCl at 0.09 mol/m³ by 5000 s; before the per-step check, the step underflowed
  // at 5261.24 s, 4e-4 mol/m³ left, with no word of why). Refused at the step where a layer's edge
  // cell no longer holds it (the mesh condition), its edge's ions in the reason
  const face = (k) => ({ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: k, alpha: 0.4 }], diffuse: { epsr: 78.3 } });
  const sp = { D: 1e-7, mu0: 0 }, contact = held({ I: 1e-5 });
  contact.V = undefined;
  const m = compile({ T, species: feSpecies(), materials: { water: { epsr: 0, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-6, c0: { 'Fe3+': 0.1, 'Fe2+': 0.1, 'Na+': 1, 'Cl-': 1.5 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face(1e-5), face(10)], contacts: { left: contact, right: held() }, grid: { hmin: 4e-7, hmax: 4e-7, ratio: 1.2 } });
  const s = solve(m, null);
  assert.ok(s.ok, s.reason);
  // (two layers in one region: each has half its bulk, to the midplane)
  for (const l of solution(m, s.state).layers) near(l.span, 5e-7, 1e-12, `${l.name}: its bulk`);
  const a = advance(m, s.state, { I: { left: 3e-5 } }, { t1: 1e4 });
  // the crossing converges to about 4620 s (4632, 4635, 4620 s at rtol 1e-4, 1e-5, 1e-6); the refusal
  // names the end of the step that crosses, so the default's coarser steps report it later (4863 s)
  const m2 = /^the step ending at t=(\d+\.\d+): .* is not a stable store .* \(its edge's ions at \d\.\d+ mol\/m³ of charge each way: a held current can thin them/.exec(a.reason ?? '');
  assert.ok(!a.ok && m2 && +m2[1] > 4600 && +m2[1] < 5200, a.reason);
});

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
