// A grid's ratio given alone is the default sizes at that ratio. It was minCells equal cells, whatever the ratio: 8 for 54.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src/index.js';
import { check, ohmic, semiconductor } from '../src/kit.js';

const L = 2e-6, all = (ratio) => ({ hmin: L / 1000, hmax: L / 20, ...(ratio && { ratio }) });
const diode = (grid, own) => compile({ T: 300, library: [semiconductor('Si')], ...(grid && { grid }), regions: [{ name: 'n', material: 'Si', length: L, donors: 0.02, ...(own && { grid: own }) }, { name: 'p', material: 'Si', length: L, acceptors: 0.02 }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: 1e-7, tauP: 1e-7 } } }] });
const same = (a, b) => assert.deepEqual([...a.x], [...b.x]);

test('a ratio alone: the default sizes at it, the device\'s, a region\'s or a regrid\'s', () => {
  same(diode({ ratio: 1.1 }), diode(all(1.1)));
  same(diode({ ratio: 1.2 }), diode());
  same(diode(undefined, { ratio: 1.1 }), diode(undefined, all(1.1)));
  same(diode().regrid({ ratio: 1.1 }), diode(all(1.1)));
  same(diode({ hmin: 1e-9, hmax: 1e-7 }, { ratio: 1.1 }), diode({ hmin: 1e-9, hmax: 1e-7 }, { hmin: 1e-9, hmax: 1e-7, ratio: 1.1 })); // (the device's sizes, where it has them)
});

test('equal cells where they are what is asked for', () => {
  for (const [grid, cells] of [[{ minCells: 30 }, 30], [{ ratio: 1 }, 8], [{ minCells: 30, ratio: 1.2 }, 30]]) assert.equal(diode(grid).x.length, 2 * (cells + 1), JSON.stringify(grid));
});

test('the grid advice and check()\'s finer grid start from those sizes', () => {
  const dev = diode({ ratio: 1.5 }), r = dev.solve({ V: { right: 0.2 } }), w = r.warnings.find((x) => x.code === 'grid.error');
  const report = check(r), finer = diode({ hmin: L / 2000, hmax: L / 40, ratio: Math.sqrt(1.5), minCells: 16 }).solve({ V: { right: 0.2 } });
  assert.ok(report, 'it runs');
  assert.ok(Math.abs(r.terminals.right.current / finer.terminals.right.current - 1) < 0.1);
  if (w) assert.ok(dev.regrid(w.regrid).x.length > 2 * dev.x.length);
});
