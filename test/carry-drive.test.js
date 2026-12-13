// carry() keeps the drive of the state it carries: a terminal held at I, or at V behind R, stays so on the
// regridded or edited device, as a solve from the state on its own device does ("a terminal the call
// doesn't name keeps the drive of the state it starts from", api.js). Found 5 Dec 2026 by the solar port
// (demo-f5): a state held at I = 1 A/m², carried to dev.regrid() or dev.edit() and solved with nothing
// named, came back held at the state's V (I = 0.99936 after the regrid, 1.00027 after the edit), unsaid;
// at open circuit kit check()'s grid item then read 0 → 8e-3 A/m² as a change of 1 and said FAIL.
//
// The check that could disagree: the carried state solved with nothing named, against the same new device
// solved cold at the drive written out. Both are the new device's root at one drive; a dropped kind holds
// the old V instead, and its current moves by the grid's (or the edit's) own change.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, units } from '../src/index.js';
import { ohmic, semiconductor } from '../src/kit.js';

const junction = () => compile({
  T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
  bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: 1e-9, hmax: 20e-9 },
});

// the two routes onto another device: a regrid (the same physics) and an edit (a rate constant doubled)
const routes = {
  regrid: (d) => d.regrid({ hmin: 0.5e-9, hmax: 10e-9 }),
  edit: (d) => d.edit({ 'bulkReactions/0/kf/Si': 2e8 }),
};
const near = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.max(Math.abs(a), Math.abs(b), 1e-30), `${what}: ${a} against ${b}`);

for (const [route, make] of Object.entries(routes)) {
  test(`carry keeps a current drive across ${route === 'regrid' ? 'a regrid' : 'an edit'}: the carried state solved with nothing named is the new device's at I = 1, not held at the old V`, () => {
    const dev = junction(), on = dev.solve({ I: { right: 1 } });
    assert.ok(on.ok, on.reason);
    const next = make(dev), c = next.carry(on);
    assert.ok(c.ok, c.reason);
    assert.deepEqual(c.state.controls.I, { right: 1 }, 'the carried state is held at the state\'s current');
    assert.equal(c.state.controls.V?.right, undefined, 'and not at a voltage');
    const r = next.solve({ from: c }), cold = next.solve({ I: { right: 1 } });
    assert.ok(r.ok && cold.ok, r.reason ?? cold.reason);
    near(r.terminals.right.current, 1, 1e-9, 'its current');
    near(r.terminals.right.V, cold.terminals.right.V, 1e-9, 'its voltage, against the new device at I = 1 solved cold');
    // (a dropped kind holds the old V; the new device at I = 1 sits 5.6e-5 above it after the regrid, 2.3e-5
    // below it after the edit, and held at the old V its current was 0.99936 and 1.00027)
    assert.ok(Math.abs(r.terminals.right.V - on.terminals.right.V) > 1e-6 * on.terminals.right.V, `the voltage moved with the device (${on.terminals.right.V} → ${r.terminals.right.V})`);
    // and the call's own drive still wins over the state's
    const v = next.solve({ from: c, V: { right: 0.25 } });
    assert.ok(v.ok, v.reason);
    assert.equal(v.terminals.right.V, 0.25);
  });

  test(`carry keeps a voltage behind R across ${route === 'regrid' ? 'a regrid' : 'an edit'}: the carried state is the new device's at that source and R`, () => {
    const dev = junction(), drive = { V: { right: 0.7 }, R: { right: 2e-2 } }, on = dev.solve(drive);
    assert.ok(on.ok, on.reason);
    const next = make(dev), c = next.carry(on);
    assert.ok(c.ok, c.reason);
    const r = next.solve({ from: c }), cold = next.solve(drive);
    assert.ok(r.ok && cold.ok, r.reason ?? cold.reason);
    near(r.terminals.right.current, cold.terminals.right.current, 1e-8, 'its current, against the new device behind R solved cold');
    near(r.terminals.right.V, cold.terminals.right.V, 1e-9, 'its terminal voltage');
    // (behind R the terminal's own V is not the source's: 0.7 − I·R)
    assert.ok(Math.abs(r.terminals.right.V - 0.7) > 1e-3, `the terminal sits below its source (${r.terminals.right.V})`);
  });

  test(`carry keeps a held voltage across ${route === 'regrid' ? 'a regrid' : 'an edit'} (the definition's kind: a guard)`, () => {
    const dev = junction(), on = dev.solve({ V: { right: 0.3 } });
    const next = make(dev), r = next.solve({ from: next.carry(on) }), cold = next.solve({ V: { right: 0.3 } });
    assert.ok(r.ok && cold.ok, r.reason ?? cold.reason);
    assert.equal(r.terminals.right.V, 0.3);
    near(r.terminals.right.current, cold.terminals.right.current, 1e-8, 'its current');
  });
}

test('carry onto the same device returns the state as it is: its drive kept, held at I', () => {
  const dev = junction(), on = dev.solve({ I: { right: 1 } }), c = dev.carry(on);
  assert.ok(c.ok, c.reason);
  assert.deepEqual(c.state.controls.I, { right: 1 });
  assert.equal(c.state.modelKey, on.state.modelKey);
  // (an advance from it with nothing named holds the current: a light-free rest at I = 1 stays at I = 1)
  const a = dev.advance({ from: c, by: 1e-9 });
  assert.ok(a.ok, a.reason);
  near(a.terminals.right.current, 1, 1e-6, 'its current after an advance with nothing named');
});

test('carry keeps a port\'s current drive: a BJT\'s base held at I across a regrid', () => {
  const dev = compile({
    T: 300, library: [semiconductor('Si', { T: 300 })],
    regions: [
      { name: 'e', material: 'Si', length: units.nm(200), donors: units.perCm3(1e18) },
      { name: 'b', material: 'Si', length: units.nm(200), acceptors: units.perCm3(1e17) },
      { name: 'c', material: 'Si', length: units.nm(400), donors: units.perCm3(1e16) },
    ],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 1 }) },
    ports: { base: { region: 'b', terminal: 'h+', species: { 'h+': 'equilibrium' }, V: 0.6 } },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(2), hmax: units.nm(20) },
  });
  const at = dev.solve();
  assert.ok(at.ok, at.reason);
  const Ib = at.terminals.base.current, on = dev.solve({ from: at, I: { base: Ib } });
  assert.ok(on.ok, on.reason);
  const next = dev.regrid({ hmin: units.nm(1), hmax: units.nm(10) }), c = next.carry(on);
  assert.ok(c.ok, c.reason);
  assert.deepEqual(c.state.controls.I, { base: Ib });
  const r = next.solve({ from: c }), cold = next.solve({ I: { base: Ib } });
  assert.ok(r.ok && cold.ok, r.reason ?? cold.reason);
  near(r.terminals.base.current, Ib, 1e-9, 'the base current');
  near(r.terminals.base.V, cold.terminals.base.V, 1e-8, 'the base voltage, against the regridded device at that current solved cold');
});

test('two strictly neutral rooms no ion passes between, a porous plate filling one, at a held current and behind a resistance: its area edited, the next step goes on', () => {
  const L = 1e-5, dev = compile({ T: 300, species: [['K+', 1], ['Cl-', -1], ['M+', 1]].map(([name, z]) => ({ name, z, cRef: 1000 })).concat({ name: 'e-', z: -1 }), materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } } },
    regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }], interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } }, contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
    ports: { el: { region: 'r1', window: [L, 2 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 }, reactions: [{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: 2e-8, alpha: 0.5 }] } }, grid: { hmin: 4e-7, hmax: 3e-6 } });
  const ok = (r, what) => { assert.ok(r.ok, `${what}: ${r.reason}`); return r; }, s = ok(dev.solve(), 'at rest'), next = dev.edit({ 'ports/el/area': 5e4 });
  for (const [what, from] of [['open', s], ['1 A/m²', ok(dev.advance({ from: s, by: 1e-9, I: { el: 1 } }), '1 A/m²')], ['behind R', ok(dev.advance({ from: s, by: 1e-9, V: { el: s.terminals.el.V + 0.01 }, R: { el: 1e-3 } }), 'behind R')]]) {
    const c = ok(next.carry(from), what), V = c.terminals.el.V; for (const by of [1e-12, 1e-10]) ok(next.advance({ from: c, by, promise: false }), `${what}, ${by} s on`);
    assert.ok(Math.abs(V - from.terminals.el.V) < 0.2, `${what}: V ${V}`);
  }
});
