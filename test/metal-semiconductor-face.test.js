// A metal region beside a semiconductor: nothing crosses a conductor's face but by a reaction, so the
// face blocks the metal's e⁻, and that is written, species: { 'e-': 'blocked' } (a gate, an insulator's
// capacitance). Left out, it is refused, naming the contact that passes e⁻ into a semiconductor. Before
// (the oracle's F2, 2.0/oracle-fixes-a): Au | n-Si with a double layer and no link was ok at 0 A/m² at
// any V, where its writer meant an ohmic contact (1.x passed the e⁻ across: 1.27e8 A/m² at 0.5 V, the
// n-Si's own resistance). The second route: the contact the refusal names, ohmic() on the n-Si's end,
// passes that resistance's current, ΔV·σ/L with σ = F·n·D/V_T.
import test from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT } from '../src/index.js';

const T = 300, VT = (GAS_CONSTANT * T) / FARADAY, n = 1e22 / 6.02214076e23, De = 0.0038777999679653298;
const Si = { epsr: 11.9, species: { 'e-': { D: De, mu0: 0, cRef: 46.495093880867714 }, 'h+': { D: 0.001163339990389599, mu0: 108063.57197810723, cRef: 17.269606298608004 } } };
const nSi = (length) => ({ name: 'n', material: 'Si', length, fixedCharge: FARADAY * n });
const ohmicEnd = (V) => ({ V, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
const auSi = (face) => ({
  T, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: { Au: { conductor: { species: 'e-', conductivity: 4.5e7 } }, Si },
  regions: [{ name: 'gate', material: 'Au', length: 1e-7 }, nSi(1e-6)],
  ...(face && { interfaces: { 'gate|n': face } }),
  contacts: { left: { V: 0.5, terminal: 'e-', species: { 'e-': 'equilibrium' } }, right: ohmicEnd(0) },
});
const layer = { capacitance: { C: 0.01, zeroCharge: 0 } };
const names = (e) => /species: \{ 'e-': 'blocked' \}/.test(e.message) && /ohmic\(\{ carriers, V \}\)/.test(e.message) && /Schottky/.test(e.message);

test('a metal region beside a semiconductor: the face that blocks its e⁻ is written, or refused naming the contact', () => {
  assert.throws(() => compile(auSi(layer)), (e) => e.name === 'DefinitionError' && /interfaces\["gate\|n"\]\.species: 'Au' is a conductor whose carrier e- is also a species of 'Si'/.test(e.message) && names(e), 'a double layer, no link');
  assert.throws(() => compile(auSi(null)), (e) => /interfaces\["gate\|n"\]\.phi: beside a conductor, choose/.test(e.message) && names(e), 'no face law: its refusal names the contact too');
  assert.throws(() => compile(auSi({ ...layer, species: { 'e-': 'equilibrium' } })), (e) => /nothing crosses a conductor's face but by a reaction/.test(e.message) && names(e), 'an equilibrium link');
  // written, it is a blocking capacitor: no steady current at any V
  const dev = compile(auSi({ ...layer, species: { 'e-': 'blocked' } }));
  for (const V of [0.5, -0.5]) {
    const r = dev.solve({ V: { left: V } });
    assert.ok(r.ok, r.reason);
    assert.equal(r.terminals.left.current, 0);
  }
});

test('the contact the refusal names: ohmic() on the n-Si passes its resistance\'s current', () => {
  const L = 1e-6, sigma = (FARADAY * n * De) / VT, dV = 0.5;
  const dev = compile({ T, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }], materials: { Si }, regions: [nSi(L)], contacts: { left: ohmicEnd(dV), right: ohmicEnd(0) } });
  const r = dev.solve({});
  assert.ok(r.ok, r.reason);
  // (σ = 240 S/m: 1.20e8 A/m², electrons flowing right to left, the current into the device at the left
  // positive; uniform n-type, its densities held at both ends, carries it by drift alone)
  const want = (dV * sigma) / L;
  assert.ok(Math.abs(r.terminals.left.current - want) <= 1e-6 * want, `${r.terminals.left.current} against ΔV·σ/L = ${want}`);
});
