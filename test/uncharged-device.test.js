// A device that holds no charge anywhere (its species all neutral, no fixed charge, no φ law but
// 'uncharged' or none) has no φ to solve for, whatever its ε: Laplace's equation with zero field at both
// ends sets φ only to a constant that nothing reads. So it solves as its ε = 0 twin does, to the bit, and
// r.phi reads NaN. Before (the oracle's F7, 2.0/oracle-fixes-b; 124 corpus roots, all neutral-only),
// each was refused, "the electrostatic potential floats … nothing there is held against a terminal":
// true, and beside the point. The second routes: Fick's closed form, the ε = 0 twin, and A ⇌ B's
// equilibrium.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { describe } from '../src/kit.js';

const T = 300, RT = 8.314462618 * T, D = 1e-9, L = 1e-6;
// Fick's law: a neutral X through a 1 µm film between reservoirs at μ = 0 and −2RT (c = 1 and e⁻², cRef 1)
const fick = (epsr, phi) => ({
  T, species: [{ name: 'X', z: 0 }],
  materials: { m: { epsr, species: { X: { D, cRef: 1, mu0: 0 } } } },
  regions: [{ name: 'film', material: 'm', length: L }],
  contacts: {
    left: { species: { X: { type: 'equilibrium', mu: 0 } }, ...(phi && { phi }) },
    right: { species: { X: { type: 'equilibrium', mu: -2 * RT } }, ...(phi && { phi }) },
  },
  grid: { minCells: 16 },
});

test('Fick\'s law through a film at ε_r 10 solves: the closed form D·Δc/L, the ε = 0 twin to the bit, φ NaN', () => {
  const closed = (D * -Math.expm1(-2)) / L; // 8.6466e-4 mol/(m²·s)
  const twin = compile(fick(0, 'uncharged')).solve({});
  assert.ok(twin.ok, twin.reason);
  for (const phi of ['uncharged', undefined]) {
    const r = compile(fick(10, phi)).solve({});
    assert.ok(r.ok, `phi ${phi}: ${r.reason}`);
    const J = r.terminals.left.supply.X;
    assert.ok(Math.abs(J - closed) <= 1e-9 * closed, `flux ${J} against D·Δc/L = ${closed}`);
    assert.deepEqual(Array.from(r.c.X), Array.from(twin.c.X), 'c: the ε = 0 twin\'s, to the bit');
    assert.ok(r.phi.every(Number.isNaN), 'φ is not part of the answer: NaN');
  }
  // describe() says so, and doesn't call an ε_r 10 material strictly neutral
  const text = describe(fick(10, 'uncharged'));
  assert.match(text, /εr 10, but nothing in the device is charged, so φ decouples/);
  assert.doesNotMatch(text, /strictly neutral \(ε = 0\)/);
  assert.doesNotMatch(text, /of its metal/);
});

test('a closed film, A ⇌ B at ε_r 4: equilibrium A = B = 50, as its ε = 0 twin', () => {
  const film = (epsr) => ({
    T, species: [{ name: 'A', z: 0 }, { name: 'B', z: 0 }],
    materials: { film: { epsr, species: { A: { D, cRef: 1, mu0: 0 }, B: { D, cRef: 1, mu0: 0 } } } },
    regions: [{ name: 'film', material: 'film', length: L, c0: { A: 90, B: 10 } }],
    bulkReactions: [{ equation: 'A = B', kf: { film: 1 } }],
    contacts: {}, grid: { minCells: 8 },
  });
  const r = compile(film(4)).solve({}), twin = compile(film(0)).solve({});
  assert.ok(r.ok, r.reason);
  for (const s of ['A', 'B']) {
    assert.ok(r.c[s].every((c) => Math.abs(c - 50) <= 1e-9 * 50), `${s}: ${r.c[s][0]}`);
    assert.deepEqual(Array.from(r.c[s]), Array.from(twin.c[s]));
  }
});

test('a neutral device that writes a φ law keeps its φ: a pinned contact holds it (guard)', () => {
  const def = fick(10, 'uncharged');
  def.contacts.left.phi = { type: 'pinned', zeroCharge: 0 };
  const r = compile(def).solve({});
  assert.ok(r.ok, r.reason);
  assert.ok(r.phi.every(Number.isFinite), 'φ solved, set by the plate');
  assert.match(describe(def), /εr 10[;,]/);
});

test('a film of one neutral species across a Donnan face (phi: \'uncharged\', or planes: []) holds no charge either: X at equilibrium, its μ flat, its amount kept, the ε = 0 twin to the bit', () => {
  // The public oracle's F7 residue (corpus 002951/2, 1.x's round3 "profile warnings"): two regions of
  // one ε_r 4 material, X sealed, its μ° graded 0 → RT across the second; the face between them written
  // as a Donnan face was refused, "φ floats … a Donnan face ('a|b') ties no φ across it". At equilibrium
  // μ(X) is one level everywhere and c = c_a·e^(−μ°/RT): the sealed amount, 0.1·1 + 1·1 = 1.1 mol/m²,
  // fixes c_a. Checked on the discrete answer: μ flat, the amount kept, and the ε = 0 twin.
  const RTg = 8.314462618 * 298.15;
  const film = (epsr, face) => ({
    T: 298.15, species: [{ name: 'X', z: 0 }],
    materials: { f: { epsr, species: { X: { D, cRef: 1, mu0: 0 } } } },
    regions: [{ name: 'a', material: 'f', length: 0.1, c0: { X: 1 } }, { name: 'b', material: 'f', length: 1, c0: { X: 1 }, grade: { species: { X: { mu0: { x: [0, 1], values: [0, RTg] } } } } }],
    contacts: { left: { phi: 'uncharged', species: { X: 'blocked' } }, right: { phi: 'uncharged', species: { X: 'blocked' } } },
    interfaces: { 'a|b': { ...face, species: { X: 'equilibrium' } } }, grid: { minCells: 10 },
  });
  const twin = compile(film(0, {})).solve({});
  assert.ok(twin.ok, twin.reason);
  for (const face of [{ phi: 'uncharged' }, { planes: [] }]) {
    const r = compile(film(4, face)).solve({});
    assert.ok(r.ok, `${JSON.stringify(face)}: ${r.reason}`);
    const mu = r.mu.X, spread = Math.max(...mu) - Math.min(...mu);
    assert.ok(spread <= 1e-9 * RTg, `μ(X) spans ${spread} J/mol`);
    const amount = r.amounts.find((a) => a.closed)?.amount;
    assert.ok(Math.abs(amount - 1.1) <= 1e-12, `the sealed amount ${amount}`);
    assert.ok(r.c.X[0] / r.c.X.at(-1) > 2.6 && r.c.X[0] / r.c.X.at(-1) < 2.8, `c falls by e across b: ${r.c.X[0] / r.c.X.at(-1)}`);
    assert.deepEqual(Array.from(r.c.X), Array.from(twin.c.X), 'c: the ε = 0 twin\'s, to the bit');
  }
});
