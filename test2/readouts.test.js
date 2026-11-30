// Readouts of a state (the Stage 3 draft's §6.3): c, V and Vstd per species and node; each terminal's
// supply by species; a bulk reaction's and a face reaction's rates (src2/readout.js solution()). Each
// against a second route: c against its level and φ through the ideal law; V at equilibrium against
// the contacts; Vstd's gap against the band data; the supplies and the reactions against each
// species' conservation, and the terminal currents against both; SRH's rate against its closed form
// in the c readouts; a face reaction's against the cell's current.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';
import { longDiode, ni2 } from './recombination-fixtures.js';
import { feSpec } from './electrode-fixtures.js';

const RT = GAS_CONSTANT * 300;
const solved = (def) => { const m = compile(def), s = solve(m, null); assert.ok(s.ok, s.reason); return { m, s, sol: solution(m, s.state) }; };
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);

test('c, V and Vstd per species and node: c from the stores is the ideal law of μ̄ and φ, V at equilibrium is the contacts\', and Vstd_h⁺ − Vstd_e⁻ is the gap', () => {
  for (const Va of [0, 0.4]) {
    const { m, sol } = solved(longDiode({ Va }).def), { si } = fx;
    let worst = 0, worstV = 0, worstGap = 0, worstLevel = 0;
    for (let g = 0; g < sol.x.length; g++) {
      for (const [name, z, cRef, mu0] of [['e-', -1, si.Nc, 0], ['h+', 1, si.Nv, si.Eg]]) {
        const c = sol.c[name][g], ideal = cRef * Math.exp((sol.mu[name][g] - z * F * sol.phi[g] - mu0) / RT);
        worst = Math.max(worst, rel(c, ideal));
        // V − Vstd = (RT/zF) ln(c/c_ref): the readouts agree with each other
        worstLevel = Math.max(worstLevel, Math.abs((sol.V[name][g] - sol.Vstd[name][g]) - (RT / (z * F)) * Math.log(c / cRef)));
        if (Va === 0) worstV = Math.max(worstV, Math.abs(sol.V[name][g]));
      }
      worstGap = Math.max(worstGap, Math.abs(sol.Vstd['h+'][g] - sol.Vstd['e-'][g] - si.Eg / F));
    }
    assert.ok(worst < 1e-12, `Va ${Va}: c against the ideal law, worst ${worst}`);
    assert.ok(worstLevel < 1e-12, `Va ${Va}: V − Vstd against ln(c/c_ref), worst ${worstLevel} V`);
    assert.ok(worstGap < 1e-12, `Va ${Va}: the gap, worst ${worstGap} V`);
    if (Va === 0) assert.ok(worstV < 1e-9, `at equilibrium V_e⁻ = V_h⁺ = 0 at every node: worst ${worstV} V`);
    assert.equal(m.spec.species.length, Object.keys(sol.c).length);
  }
});

test('each terminal\'s supply by species and the bulk reaction\'s rates: each species conserved through them, the currents F·Σz·supply, SRH\'s rate its closed form in c', () => {
  const tau = 1e-7, { m, sol } = solved(longDiode({ Va: 0.45, tau }).def), [rx] = sol.bulkReactions;
  assert.deepEqual([rx.path, rx.equation, rx.regions], ['bulkReactions[0]', 'e- + h+ = 0', ['p', 'n']]);
  // conservation: what the contacts supply of each carrier is what recombines (ν = −1 each)
  for (const name of ['e-', 'h+']) {
    const supplied = sol.terminals.left.supply[name] + sol.terminals.right.supply[name];
    assert.ok(rel(supplied, rx.total) < 1e-9 && rx.total > 0, `${name}: supplied ${supplied} against recombined ${rx.total} mol/(m²·s)`);
  }
  for (const [t, T] of Object.entries(sol.terminals)) {
    assert.ok(rel(F * (-T.supply['e-'] + T.supply['h+']), T.current) < 1e-9, `${t}: F·Σz·supply ${F * (-T.supply['e-'] + T.supply['h+'])} against its current ${T.current}`);
  }
  // SRH at each node from the c readouts, n1 = p1 = n_i: (np − n_i²)/(τ_p(n + n_i) + τ_n(p + n_i))
  let worst = 0, sum = 0;
  const ni = Math.sqrt(ni2);
  for (let g = 0; g < sol.x.length; g++) {
    const n = sol.c['e-'][g], p = sol.c['h+'][g], closed = (n * p - ni2) / (tau * (n + ni) + tau * (p + ni));
    worst = Math.max(worst, Math.abs(sol.bulkReactions[0].rate[g] - closed) / Math.max(Math.abs(closed), 1e-6 * Math.max(...rx.rate.map(Math.abs))));
    sum += rx.rate[g] * m.spec.grid.vol[g];
  }
  assert.ok(worst < 1e-9, `SRH's rate against its closed form, worst ${worst}`);
  assert.ok(rel(sum, rx.total) < 1e-12, `total ${rx.total} against Σ rate·vol ${sum}`);
});

test('a face reaction\'s rate: at each metal of the Fe³⁺/Fe²⁺ cell held at a current, F·rate is the terminal\'s current, and the two faces\' rates cancel', () => {
  const { sol } = solved(feSpec()), [a, b] = sol.faceReactions;
  assert.deepEqual([a.face, a.reaction, a.equation, b.face], [0, 0, 'Fe3+ + e- = Fe2+', 1]);
  // (Fe³⁺ + e⁻ = Fe²⁺ takes an electron from the metal: the supply of e⁻ into the device at a metal's
  // contact is its face's rate, and its current −F times that)
  assert.ok(rel(-F * a.total, sol.terminals.left.current) < 1e-9, `left: −F·rate ${-F * a.total} against ${sol.terminals.left.current} A/m²`);
  assert.ok(rel(-F * b.total, sol.terminals.right.current) < 1e-9, `right: −F·rate ${-F * b.total} against ${sol.terminals.right.current} A/m²`);
  assert.ok(Math.abs(a.total + b.total) < 1e-9 * Math.abs(a.total), `the cell is sealed: ${a.total} + ${b.total}`);
  assert.ok(rel(sol.terminals.right.current, -62.90054296647188) < 1e-9, 'the held current');
  assert.equal(a.rate, a.total, 'planar: per area is the total');
});
