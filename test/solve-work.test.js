// A solve's diagnostics count the work it did: iterations and factorizations over every Newton run of its
// policy, and runs, how many. The solar starter's open circuit at its dimmest light (G = 5) falls back
// from the direct solve to a 15-stage light ramp, and said 5 iterations, its last stage's alone (the
// solar port, demo-f5, 5 Dec 2026: 169 ms against 22 ms at G = 50, which said 23).
// The second route: the operator's own counter (operator.js operatorWork), which every factorization
// passes through. On this device each Newton iteration factors once, and each run factors once more
// outside its own count, so the counter's total is factorizations + runs.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
import { ohmic, semiconductor } from '../src/kit.js';
import { operatorWork } from '../src/operator.js';

// demos/solar-starter.html's cell with direct recombination, its light a uniform rate G (mol/(m³·s))
const cell = (G) => compile({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e18) }, { name: 'p', material: 'Si', length: 100e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  light: { sun: { material: 'Si', rate: G } }, grid: { hmin: 1e-9, hmax: 1e-6 },
});

test('a solve that falls back to a light ramp counts every stage: iterations and factorizations summed over its runs, against the operator\'s own count', () => {
  const dev = cell(5), before = operatorWork.factorizations, r = dev.solve({ I: { right: 0 } }), spent = operatorWork.factorizations - before;
  assert.ok(r.ok, r.reason);
  const d = r.diagnostics;
  assert.equal(d.light?.stages, 15, 'the dim cell falls back to the light ramp');
  assert.ok(d.runs >= d.light.stages + 2, `the direct attempt, the ramp's first solve and each stage: ${d.runs} runs`);
  assert.ok(d.iterations > d.history.length + d.light.stages, `${d.iterations} iterations, its last run's ${d.history.length}`);
  assert.equal(d.factorizations, d.iterations, 'one factorization an iteration here');
  assert.equal(d.factorizations + d.runs, spent, 'the operator counted each, and one more a run');
});

test('a solve of one run: its iterations its run\'s, and runs 1', () => {
  const dev = cell(50), before = operatorWork.factorizations, r = dev.solve({ I: { right: 0 } }), spent = operatorWork.factorizations - before;
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.runs, 1);
  assert.equal(r.diagnostics.iterations, r.diagnostics.history.length);
  assert.equal(r.diagnostics.factorizations + 1, spent);
});
