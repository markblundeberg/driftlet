// Grids under a strong field. A lit n-Si bar at 100 V on 25 µm cells (the photoconductor of the cold
// round of 10 Dec 2026) has a gain above its physical limit, and its minority carriers' recombination
// total moves 2% on a grid twice as fine: check()'s grid item fails it.
//
// 2.0 differs from 1.x here: 1.x compared a reaction's total above round-off alone; 2.0's first check
// floored every ledger term at 1e-6 of the largest current, which hid the minority carriers'
// recombination behind the majority's current (5e-6 against 83 mol/(m²·s)). A moving ledger's terms
// are now judged on that ledger's own scale.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units, AVOGADRO, FARADAY as F } from '../src/index.js';
import { ohmic, semiconductor, SEMICONDUCTORS, check } from '../src/kit.js';

const T = 300;
const mun = SEMICONDUCTORS.Si.mun * 1e-4, mup = SEMICONDUCTORS.Si.mup * 1e-4;

// A lit n-Si bar between ohmic contacts: G pairs, recombination at τ, holes swept to the left contact
// by the field. At large V every carrier is swept out before it recombines, and the gain saturates at
// (μ_n + μ_p)/(2μ_p) = 2.17.
const Lpc = 300e-6, ND = units.perCm3(1e15), tau = 1e-6, G = 1e24 / AVOGADRO;
const photoconductor = (V, grid, rate = G) => ({
  T, library: [semiconductor('Si')],
  regions: [{ name: 'bar', material: 'Si', length: Lpc, donors: ND }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1 / (tau * ND) } }],
  light: { lamp: { material: 'Si', rate } },
  grid,
});
const gainOf = (lit) => {
  const dark = compile(photoconductor(lit.terminals.right.V, ownGrid.get(lit), 0)).solve();
  assert.ok(dark.ok, dark.reason);
  return (lit.terminals.right.current - dark.terminals.right.current) / (F * lit.light.lamp.total);
};
const ownGrid = new WeakMap();
const litAt = (V, grid) => {
  const r = compile(photoconductor(V, grid)).solve();
  assert.ok(r.ok, r.reason);
  ownGrid.set(r, grid);
  return r;
};

test("a photoconductor at 100 V on 25 µm cells: its gain is past the physical limit, and check()'s grid item fails it on the minority carriers' recombination", () => {
  const limit = (mun + mup) / (2 * mup), coarse = litAt(100, { hmin: 10e-9, hmax: 30e-6 });
  // (2.2978 on 10 Dec 2026, against 2.1516 on a converged grid)
  assert.ok(gainOf(coarse) > limit, `gain ${gainOf(coarse)}, the limit ${limit}`);
  const report = check(coarse), grid = report.items.find((it) => it.name === 'grid');
  assert.equal(grid.ok, false, grid.summary);
  assert.match(grid.summary, /e- \+ h\+ = 0/, 'the recombination total is what moved');
  assert.equal(report.ok, false);
});
