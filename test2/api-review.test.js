// The cold facade review's findings (~/.cache/driftlet-claude/2.0/review-facade/REPORT.md, F1–F11),
// each as the reviewer met it beside a use that is right and must keep working: a fix is checked
// against both, since three of the review's own first remedies fired on correct programs.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import * as kit from '../src2/kit.js';
import { semiconductor, ohmic, bath, aqueous, metal, AgAgCl, pulse, ramp, tabulate, units, IONS } from '../src2/kit.js';
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { compile as compile2 } from '../src2/compile.js';
import { solve as solve2 } from '../src2/steady.js';
import { impedance as impedance2 } from '../src2/impedance.js';
import { translate } from '../src2/api-definition.js';

const diodeDef = (over = {}) => ({
  version: 2, T: 300, library: [semiconductor('Si')],
  regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
  grid: { hmin: 2e-9, hmax: 40e-9 }, ...over,
});
const throwsAs = (name, fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, name, e.message); assert.match(e.message, re); return true; });

test('F2: a V on a contact that passes nothing is refused, and so is a drive, Z or a branch at a terminal nothing passes; a plate takes its V', () => {
  // the review's case: { V: 0.5 } alone "solved" the diode at 0.5 V passing 0 (ohmic passes 2198 A/m²)
  const dead = diodeDef();
  dead.contacts.right = { V: 0.5 };
  throwsAs('DefinitionError', () => compile(dead), /^contacts\.right\.V: nothing passes this contact .*ohmic\(\{ V \}\).*capacitance: \{ C, zeroCharge \}.*phi: \{ type: 'pinned', zeroCharge \}/);
  // the contact left out is a sealed end, still a terminal: a call's V or I there, Z or a branch along it
  const sealed = diodeDef();
  delete sealed.contacts.right;
  const dev = compile(sealed);
  assert.deepEqual(dev.terminals, ['left', 'right']);
  throwsAs('CallError', () => dev.solve({ V: { right: 0.5 } }), /^solve: V\.right: nothing passes it: .*its current is 0 at any drive.*ohmic\(\)/);
  throwsAs('CallError', () => dev.solve({ I: { right: 1 } }), /^solve: I\.right: nothing passes it/);
  const rest = dev.solve();
  assert.equal(rest.ok, true, rest.reason);
  throwsAs('CallError', () => dev.advance({ from: rest, by: 1e-9, V: { right: 0.5 } }), /^advance: V\.right: nothing passes it/);
  throwsAs('CallError', () => dev.impedance({ from: rest, f: [1e3] }), /^impedance: terminal right: nothing passes it: .*Y there is 0 at every ω by structure.*\(left\)/);
  throwsAs('CallError', () => dev.branch({ from: rest, to: 0.5 }), /^branch: terminal right: nothing passes it/);
  // Z at the other terminal is 0 by Kirchhoff too (before: ok, Y = 0, Z = ∞, which JSON prints as null)
  const zl = dev.impedance({ from: rest, terminal: 'left', f: [1e3] });
  assert.equal(zl.ok, false);
  assert.match(zl.reason, /every other terminal holds its current or passes nothing, so by Kirchhoff no current can change/);
  // src2's own impedance refuses the dead terminal as well
  const m = compile2(translate(sealed).def1), s = solve2(m, null);
  const z2 = impedance2(m, s.state, { terminals: ['right'], omegas: [1] });
  assert.equal(z2.ok, false);
  assert.match(z2.reason, /terminal right passes nothing/);
  // the right uses of a V on a contact that holds no carrier: a plate passes its displacement
  const gate = diodeDef();
  gate.contacts.right = { V: 0.2, capacitance: { C: 3.45e-3, zeroCharge: 0.9 } };
  const g = compile(gate), on = g.solve();
  assert.equal(on.ok, true, on.reason);
  assert.ok(Math.abs(on.terminals.right.V - 0.2) < 1e-12);
  const zg = g.impedance({ from: on, f: [1e3] });
  assert.equal(zg.ok, true, zg.reason);
  const C = zg.Y.im[0] / (2 * Math.PI * 1e3);
  assert.ok(C > 0 && C < 3.45e-3, `a plate in series with the depletion layer, C = ${C} below the plate's 3.45e-3 F/m²`);
  assert.equal(g.solve({ from: on, V: { right: 1 } }).ok, true, 'a call drives the plate');
  const pinned = diodeDef();
  pinned.contacts.right = { V: 0.2, phi: { type: 'pinned', zeroCharge: 0.5 } };
  const p = compile(pinned).solve();
  assert.equal(p.ok, true, p.reason);
  assert.equal(p.terminals.right.current, 0, 'a pinned φ with no carrier passes no steady current');
});

