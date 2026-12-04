// The refusals and messages the 2.0 docs ports found (refusal-round2): each refused where it
// shouldn't have, or said what its user can't act on.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile } from '../src2/index.js';
import { compile as compileSpec } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import * as fx from './slice-fixtures.js';

// api-decisions' D11 cell without its reaction: an ε = 0 two-region cell, a bath on the left, a
// plate port at I 0 on the right, nothing passing the r0 | r1 face
const L = 1e-5;
const portCell = () => compile({
  T: 300,
  species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'M+', z: 1, cRef: 1000 }, { name: 'e-', z: -1 }],
  materials: { water: { epsr: 0, species: { 'K+': { D: 1.96e-9, mu0: -283000 }, 'Cl-': { D: 2.03e-9, mu0: -131000 }, 'M+': { D: 1e-9, mu0: 70000 } } } },
  regions: [{ name: 'r0', material: 'water', length: L, c0: { 'K+': 30, 'M+': 50, 'Cl-': 80 } }, { name: 'r1', material: 'water', length: L, c0: { 'K+': 20, 'M+': 60, 'Cl-': 80 } }],
  interfaces: { 'r0|r1': { phi: 'uncharged', species: {} } },
  contacts: { left: { bath: { c: { 'K+': 20, 'Cl-': 20 }, reference: 'Cl-', sealed: ['M+'] }, V: 0 }, right: { phi: 'uncharged' } },
  ports: { el: { region: 'r1', window: [L, 2 * L], terminal: 'e-', I: 0, area: 4e4, capacitance: { C: 0.3, zeroCharge: 0 } } },
  grid: { hmin: 4e-7, hmax: 3e-6 },
});

test('Kirchhoff at rest admits its supplies\' rounding: a cell whose one held terminal reads 4e-28 A/m² solves (it was refused), and the charged well at B = 52 is still refused on 1.2e-17', () => {
  // the bath's two supplies carry 0.32 and 0.033 mol/(m²·s) one way at levels of up to 174 RT; their
  // net, 4.0408e-28 A/m², is the state's rounding (2.2e-25 A/m² of it), and the last correction moved
  // nothing (5e-35)
  const r = portCell().solve();
  assert.ok(r.ok, r.reason);
  assert.equal(r.diagnostics.identities.kirchhoff, null);
  const I = r.terminals;
  for (const t of ['left', 'right', 'el']) assert.ok(Math.abs(I[t].current) <= 1e-24, `${t}: ${I[t].current}`);
  // an island's leaks resolved above the rounding are still refused: the well at B = 52, solved blind,
  // 1.1688e-17 A/m² against 1.3e-23 (1e-6 of the currents, and a rounding of 1.5e-24; an ε-of-one-way
  // floor, 4.5e-10 there, would pass it)
  const blind = solve(compileSpec(fx.chargedWell(52)), null, {}, { identities: false });
  assert.ok(blind.ok, blind.reason);
  const k = blind.diagnostics.identities.kirchhoff;
  assert.match(k, /^Kirchhoff fails at the converged rows: the terminal currents -2\.91\d\de-25, 1\.168\de-17 A\/m² add to 1\.169e-17, where the state knows them to 1\.3e-23\. /);
  // in words its user can act on
  assert.doesNotMatch(k, /slice/);
  assert.match(k, /an island: a floating region, a well behind barriers, a face that all but blocks\) sits where the start left it.*solve\(\{ from, V \}\)/);
  assert.doesNotMatch(blind.diagnostics.identities.cuts, /slice/);
  assert.match(blind.diagnostics.identities.cuts, /isn't one flux .*solve\(\{ from, V \}\)/);
});
