// A metal electrode (Wave 2A, A2): a conductor region, a capacitive face beside it, and
// Butler–Volmer across that face, aimed at 1.x's Fe³⁺/Fe²⁺ thin-layer cell and its fold.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, SliceError } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import * as P from '../src2/probe.js';

const near = (a, b, rel, what) => assert.ok(Math.abs(a - b) <= rel * Math.abs(b) + 1e-300, `${what}: ${a} vs ${b}`);
const refuses = (def, pattern) => assert.throws(() => compile(def), (e) => e instanceof SliceError && pattern.test(e.message), `expected ${pattern}`);
const metal = (sigma = 9.523809523809524e6) => ({ conductor: { species: 'e-', conductivity: sigma } });
const held = (c = { V: 0 }) => ({ terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk', ...c });

// a Pt wire between two contacts: its carrier's level linear across it, one cell
const wire = (right, { L = 1e-6, sigma } = {}) => ({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { Pt: metal(sigma) }, regions: [{ material: 'Pt', length: L }],
  contacts: { left: held(), right: held(right) } });

test('a conductor: one carrier at a conductivity, one cell, ohmic: V = I·L/σ at a held current, I = V/(R + L/σ) behind R', () => {
  const L = 1e-6, sigma = 9.523809523809524e6;
  const m = compile(wire({ I: 5e9 }));
  assert.equal(m.spec.grid.nNodes, 2, 'one cell, whatever its length');
  assert.deepEqual(m.layout.keys, ['V@right'], 'both nodes held: the terminal\'s V alone');
  for (const I of [5e9, -2e8]) {
    const mm = compile(wire({ I })), s = solve(mm, null);
    assert.ok(s.ok, s.reason);
    near(solution(mm, s.state).terminals.right.V, (I * L) / sigma, 1e-13, `I ${I}: V = I·L/σ`);
  }
  const Rs = 1e-12, mr = compile(wire({ V: 1e-3, R: Rs })), sr = solve(mr, null);
  near(solution(mr, sr.state).terminals.right.current, 1e-3 / (Rs + L / sigma), 1e-13, 'behind R');
  for (const mm of [m, mr]) {
    assert.deepEqual(P.derivatives(mm), []);
    assert.deepEqual(P.electricalGauge(mm), []);
    for (const [kind, v] of Object.entries(P.byKind(mm, { samples: 2 }))) assert.deepEqual(v.violations, [], kind);
  }
});

test('a conductor takes no ε, μ°, c0, fixed charge or grid, and its contact holds its carrier with no φ law', () => {
  refuses({ ...wire({ I: 1 }), materials: { Pt: { conductor: { species: 'e-', conductivity: 1e7 }, epsr: 1 } } }, /materials\.Pt\.epsr: not a field here \(conductor, T\)/);
  refuses({ ...wire({ I: 1 }), materials: { Pt: metal(0) } }, /materials\.Pt\.conductor\.conductivity \(S\/m\) must be a positive number/);
  refuses({ ...wire({ I: 1 }), regions: [{ material: 'Pt', length: 1e-6, c0: { 'e-': 1 } }] }, /regions\[0\]\.c0: a conductor region takes none/);
  refuses({ ...wire({ I: 1 }), regions: [{ material: 'Pt', length: 1e-6, grid: { hmin: 1e-9 } }] }, /regions\[0\]\.grid: a conductor region takes none/);
  refuses({ ...wire({ I: 1 }), contacts: { left: held({ V: 0, phi: 'pinned', zeroCharge: 0 }), right: held({ I: 1 }) } }, /contacts\.left\.phi: a conductor has no φ to hold/);
  refuses({ ...wire({ I: 1 }), contacts: { left: { V: 0 }, right: held({ I: 1 }) } }, /contacts\.left\.species: a conductor's contact holds its carrier, 'e-', in equilibrium/);
});
