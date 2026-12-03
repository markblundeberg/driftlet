import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, GAS_CONSTANT, FARADAY } from '../src2/index.js';
import { bath, check } from '../src2/kit.js';

test('the open bulk contact retains its held end half-box in a conserved ion pool', () => {
  const T = 300, VT = GAS_CONSTANT * T / FARADAY, L = 1e-5;
  const profile = { x: [L, 2 * L], values: [12, 48] }, c = 30;
  const dev = compile({
    T, species: [{ name: 'K', z: 1, cRef: 1000 }, { name: 'A', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { K: { D: 1e-9, mu0: 0 }, A: { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'bath', material: 'water', length: L, c0: { K: 10, A: 10 } },
      { name: 'pool', material: 'water', length: L, c0: { K: profile, A: profile } }],
    interfaces: { 'bath|pool': { phi: 'uncharged', species: { K: 'blocked' } } },
    contacts: { left: bath({ K: 10, A: 10 }, { reference: 'A', V: 0 }),
      right: { I: 0, terminal: 'K', phi: 'bulk', species: { K: 'equilibrium' } } },
    grid: { hmin: L / 8, hmax: L / 8 },
  });
  const rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  // The A level is zero throughout. Neutrality fixes both concentrations
  // at the mean of K's linear initial profile, including the held endpoint.
  assert.ok(Math.abs(rest.terminals.right.V - 2 * VT * Math.log(c / 1000)) < 1e-10);
  rest.c.K.forEach((v, i) => { if (rest.region[i] === 1) assert.ok(Math.abs(v - c) < 1e-8); });
  const t = 0.01, I = 3;
  const a = dev.advance({ from: rest, by: t, I: { right: I } });
  assert.ok(a.ok, a.reason);
  let inventory = 0;
  for (let i = 1; i < a.x.length; i++) if (a.region[i - 1] === 1)
    inventory += 0.5 * (a.c.K[i - 1] + a.c.K[i]) * (a.x[i] - a.x[i - 1]);
  assert.ok(Math.abs(inventory - c * L - I * t / FARADAY) < 1e-13);
  assert.equal(check(a, { refine: false }).items.find((it) => it.name === 'conservation').ok, true);
});

test('mirrored, with the law on the store beside the contact: no cut is left, and the uncut row finds the open circuit exactly', () => {
  // The pool and its bulk contact on the left, polarised by a held current so K⁺'s largest store, the
  // row its law takes, is node 1: every cut would sum that removed balance into the terminal's row,
  // so terminalCuts keeps none (the react family's review, M1). The uncut row is then the removed
  // balance's own equation, by the law's identity, and its rounding stays at the contact box: the open
  // circuit is the uniform pool at the inventory the current left, 2·V_T·ln(c̄/c_ref) with A's level 0.
  const T = 300, VT = GAS_CONSTANT * T / FARADAY, L = 1e-5, c = 30, I = 30, t = 0.02;
  const dev = compile({
    T, species: [{ name: 'K', z: 1, cRef: 1000 }, { name: 'A', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { K: { D: 1e-9, mu0: 0 }, A: { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'pool', material: 'water', length: L, c0: { K: c, A: c } },
      { name: 'bath', material: 'water', length: L, c0: { K: 10, A: 10 } }],
    interfaces: { 'pool|bath': { phi: 'uncharged', species: { K: 'blocked' } } },
    contacts: { left: { I: 0, terminal: 'K', phi: 'bulk', species: { K: 'equilibrium' } },
      right: bath({ K: 10, A: 10 }, { reference: 'A', V: 0 }) },
    grid: { hmin: L / 8, hmax: L / 8 },
  });
  const a = dev.advance({ from: dev.solve(), by: t, I: { left: I } });
  assert.ok(a.ok, a.reason);
  assert.ok(a.c.K[1] > Math.max(...a.c.K.slice(2, 8)), 'K⁺ piles up beside the contact');
  const open = dev.solve({ from: a, I: { left: 0 } });
  assert.ok(open.ok, open.reason);
  const cbar = (c * L + I * t / FARADAY) / L;
  assert.ok(Math.abs(open.terminals.left.V - 2 * VT * Math.log(cbar / 1000)) < 1e-12, `${open.terminals.left.V}`);
  open.c.K.forEach((v, i) => { if (open.region[i] === 0) assert.ok(Math.abs(v / cbar - 1) < 1e-10); });
});
