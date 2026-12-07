// The refusal names depletion inside the device. The two currents below are limited by
// concentration polarization at a membrane and diffusion to a Faradaic face, respectively.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { bath } from '../src/kit.js';
import { FARADAY as F } from '../src/constants.js';
import { held, metal } from './electrode-fixtures.js';

const D = 1e-9, L = 10e-6, c = 10;
const K = { name: 'K+', z: 1, cRef: c }, A = { name: 'A-', z: -1, cRef: c };
const salt = { [K.name]: c, [A.name]: c };
const ideal = { D, mu0: 0 };
const ions = { [K.name]: ideal, [A.name]: ideal };
const reservoir = (drive, composition = salt) => bath(composition, { reference: A.name, ...drive });
const grid = (hmin) => ({ hmin, hmax: L / 16 });
const sand = (I, fluxShare) => {
  const q = F * c / (2 * fluxShare * Math.abs(I));
  return Math.PI * D * q * q;
};
const transition = (r) => Number(r.reason.match(/→ [-\d.e+]+ V at t=([\d.e+-]+)/)?.[1]);
const near = (x, ref, rel) => assert.ok(Math.abs(x / ref - 1) < rel, `${x} against ${ref} (relative tolerance ${rel})`);

function membrane(hmin) {
  return compile({
    T: 300, species: [K, A],
    materials: { salt: { epsr: 0, species: ions } },
    regions: [
      { name: 'feed', material: 'salt', length: L },
      { name: 'membrane', material: 'salt', length: L, fixedCharge: 1000 * F },
      { name: 'permeate', material: 'salt', length: L },
    ],
    contacts: { left: reservoir({ I: 0 }), right: reservoir({ V: 0 }) },
    grid: grid(hmin),
  });
}

function reactionFace(hmin, { length = L, initial = c, capacitance = 1e-5 } = {}) {
  const composition = { ...salt, X: c };
  return compile({
    T: 300, species: [K, A, { name: 'X', z: 0, cRef: c }, { name: 'e-', z: -1 }],
    materials: { Pt: metal(1e6), water: { epsr: 78.5, species: { ...ions, X: ideal } } },
    regions: [
      { name: 'metal', material: 'Pt', length: 1e-6 },
      { name: 'solution', material: 'water', length, c0: { ...composition, X: initial } },
    ],
    interfaces: { 'metal|solution': {
      capacitance: { C: capacitance, zeroCharge: 0 },
      reactions: [{ equation: 'X + e- = A-', k0: 0.01, alpha: 0.5 }],
    } },
    contacts: { left: held({ I: 0 }), right: reservoir({ V: 0 }, composition) },
    grid: grid(hmin),
  });
}

test('an anion exchanger names the co-ion depleted at the interior membrane face', () => {
  const I = 2000, tau = sand(I, 0.5); // ideal selectivity: half of I/F depletes the bath's salt
  let coarse;
  for (const h of [10e-9, 5e-9]) {
    const dev = membrane(h), rest = dev.solve();
    assert.ok(rest.ok, rest.reason);
    const hold = { from: rest, I: { left: I }, promise: false, numerics: { errorEstimate: 'halves' } };
    const before = dev.advance({ ...hold, by: 0.98 * tau });
    assert.ok(before.ok, before.reason);
    const g = before.x.indexOf(2 * L), a = before.c[A.name], k = before.c[K.name];
    // Donnan partition c_K(c_K + X_fixed) = c_bath². The interior K⁺ falls faster
    // than bath salt, even though A⁻ transports most of the current through that face.
    near(k[g] * a[g], k[g + 1] * a[g + 1], 1e-8);
    assert.ok(k[g] < rest.c[K.name][g] / 1000);
    assert.ok(k[0] > 0.99 * c && k.at(-1) > 0.99 * c);
    const j = before.interfaces['membrane|permeate'].flux;
    assert.ok(-F * j[A.name] > 0.99 * I && Math.abs(F * j[K.name]) < 0.01 * I);
    const past = dev.advance({ ...hold, by: 1.2 * tau });
    assert.equal(past.ok, false);
    assert.match(past.reason, /^left's V diverges under its held current: K\+ at x = 20 µm \(node \d+, the right end of region 'membrane'\).*transition time/);
    assert.match(past.reason, /from [\d.e+-]+ at t=0\.00\. The held current/);
    assert.doesNotMatch(past.reason, /past a fold of I\(V\)/);
    const at = transition(past);
    near(at, tau, 0.13);
    if (coarse !== undefined) near(at, coarse, 0.05);
    coarse = at;
  }
});

test('a current through a Faradaic face names its depleted neutral reactant', () => {
  for (const [I, h] of [[-1000, 2e-9], [-1000, 1e-9], [-1100, 2e-9]]) {
    const dev = reactionFace(h), rest = dev.solve();
    assert.ok(rest.ok, rest.reason);
    const tau = sand(I, 1); // neutral X, one mole per F, consumed from one side
    const hold = { from: rest, I: { left: I } };
    const before = dev.advance({ ...hold, by: 0.8 * tau });
    assert.ok(before.ok, before.reason);
    const g = before.x.lastIndexOf(1e-6);
    near(before.c.X[g], c * (1 - Math.sqrt(0.8)), 0.05);
    near(F * before.interfaces['metal|solution'].rates[0].rate, -I, 0.001);
    const past = dev.advance({ ...hold, by: 1.24 * tau });
    assert.equal(past.ok, false);
    assert.match(past.reason, /^left's V diverges under its held current: X at x = 1 µm \(node 2, the left end of region 'solution'\).*transition time/);
    assert.match(past.reason, /from [\d.e+-]+ at t=0\.00\. The held current/);
    assert.doesNotMatch(past.reason, /past a fold of I\(V\)/);
    // (the time the refusal names is where V had run to a kilovolt, past τ: 1.10, 1.11 and 1.13 τ, and
    // 1.10, 1.11 and 1.18 τ since the jump's start keeps the metal's charge behind its held current, which moved
    // V at 0.8 τ, 0.95 τ and τ not at all (the first case −0.2541, −0.3199 and −0.4500 V on both, to 4 digits) but the error carried through
    // the jump, so the steps that run away: 2.0/oracle-fixes-a)
    near(transition(past), tau, 0.2);
  }
});

test('a reactant that dips and then refills under the same held current converges', () => {
  const length = 2e-6, I = -200;
  const dev = reactionFace(4e-9, { length, initial: 1, capacitance: 0.002 });
  // X starts dilute. Electrolysis depletes it locally before the rich bath replenishes it.
  // A single call holds I through both the dip and the recovery.
  const run = dev.advance({
    by: 0.02, I: { left: I },
    record: { times: [0.00028], probes: [{ x: 1e-6, region: 'solution', species: 'X' }] },
  });
  assert.ok(run.ok, run.reason);
  // (row 0 the cold start, X at its initial 1; row 1 the dip)
  assert.ok(Math.abs(run.trace.probes[0][0] - 1) < 1e-12, `X at the start: ${run.trace.probes[0][0]}`);
  assert.ok(run.trace.probes[0][1] < 1e-3, `X at the dip: ${run.trace.probes[0][1]}`);
  assert.ok(run.warnings.every((w) => w.code !== 'advance.runaway'));
  const g = run.x.lastIndexOf(1e-6);
  near(run.c.X[g], c - Math.abs(I) * length / (F * D), 1e-4);
  near(F * run.interfaces['metal|solution'].rates[0].rate, -I, 1e-4);
});
