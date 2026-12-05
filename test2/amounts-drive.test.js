// r.amounts is what the device conserves at the state's drive, so a cold solve and an advance at one drive
// read the same list: [] where every species' stretch is open to a terminal held at a voltage. The
// insertion port (demo-f4, 5 Dec 2026) read amounts[0] off a cold rest and found [] where an advance's
// had an entry; the difference was the drive (the rest at V, the advance at I), not the verb: an
// advance at V reads [] too. Neither filled (it would invent a conserved amount) nor a throwing read
// (a Proxy can't be posted from a Worker, and an accessor at index 0 makes the array's length 1): said
// in the docs and types instead. A guard: this held before (it pins the reading, not a change).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src2/index.js';

// demos/insertion.html's host at Ω = 0: its Li open to the electrolyte port, its electrons to the collector
const T = 298.15, RT = GAS_CONSTANT * T, cMax = 20000, L = 2e-6, mu0 = -293.3e3, x0 = 0.03, skin = 5e-9;
const host = () => compile({
  T,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D: 1e-15, mu0, cMax, g: 0 } } } },
  regions: [{ name: 'host', material: 'host', length: L, c0: { Li: x0 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: -(mu0 + RT * Math.log(x0 / (1 - x0))) / FARADAY } },
  ports: { electrolyte: { region: 'host', window: [0, skin], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
  grid: { hmin: 5e-9, hmax: 40e-9, ratio: 1.1 },
});

test('r.amounts follows the drive, not the verb: a solve and an advance at one drive list the same conserved amounts ([] with every terminal at a voltage)', () => {
  const dev = host(), rest = dev.solve();
  assert.ok(rest.ok, rest.reason);
  assert.deepEqual(rest.amounts, [], 'the cold rest, both terminals at voltages: its Li open to the port, its electrons to the collector');
  const atV = dev.advance({ from: rest, by: 10 });
  assert.ok(atV.ok, atV.reason);
  assert.deepEqual(atV.amounts, [], 'an advance at the same drive: [] too');
  // the collector at I = 0: the host's lithium and electrons, less the collector's charge, kept
  const held = dev.solve({ from: rest, I: { right: 0 } }), stepped = dev.advance({ from: held, by: 10 });
  assert.ok(held.ok && stepped.ok, held.reason ?? stepped.reason);
  assert.deepEqual(held.amounts.map((a) => [a.label, a.closed]), [["−e- − Li in region 'host' + Q/F on contact 'right'", false]]);
  assert.deepEqual(stepped.amounts.map((a) => [a.label, a.closed]), held.amounts.map((a) => [a.label, a.closed]));
  assert.ok(Math.abs(stepped.amounts[0].amount - held.amounts[0].amount) <= 1e-9 * Math.abs(held.amounts[0].amount), 'at I = 0 its amount stays');
});
