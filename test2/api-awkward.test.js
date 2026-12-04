// What two docs ports found awkward in 2.0's API (docs/kit.md and docs/device.md, 3 Dec 2026), each
// fixed where the right answer was plain: a refusal that names the fix, a default that does the
// guessable thing, an export. One test per item, named for what a user would have tripped on.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as kit from '../src2/kit.js';

const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });

test('the kit\'s 1.x perovskite cell imports, and each name throws a KitError saying it is planned, not built (an import of a missing name was a module SyntaxError)', async () => {
  const { perovskiteCell, hysteresis, PEROVSKITE_SCANS } = await import('../src2/kit.js');
  kitError(() => perovskiteCell({ V: 1.2 }), /^perovskiteCell\(\) is planned for driftlet 2\.0\.0 and not built yet/);
  kitError(() => hysteresis([], 0), /^hysteresis\(\) is planned for driftlet 2\.0\.0 and not built yet/);
  kitError(() => PEROVSKITE_SCANS.full, /^PEROVSKITE_SCANS is planned for driftlet 2\.0\.0 and not built yet/);
  // (inspecting the kit's namespace doesn't trip it: only a named read throws)
  assert.doesNotThrow(() => String(Object.keys(kit)));
  assert.equal(typeof (await import('node:util')).inspect(kit), 'string');
});
