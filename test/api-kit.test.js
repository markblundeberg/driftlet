// 2.0's kit (src/kit.js): plain data for definitions and controls, against 1.x's kit where the two
// share a source (units, waveforms, the aqueous and metal tables: 1.26's answers, recorded in
// fixtures/v126.json), and its refusals.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as kit from '../src/kit.js';
import { readFileSync } from 'node:fs';
import { FARADAY } from '../src/constants.js';

const V1 = JSON.parse(readFileSync(new URL('./fixtures/v126.json', import.meta.url), 'utf8')); // 1.26's answers (fixtures/v126.mjs)
const kitError = (fn, re) => assert.throws(fn, (e) => { assert.equal(e.name, 'KitError', e.message); assert.match(e.message, re); return true; });
const plain = (v) => assert.deepEqual(JSON.parse(JSON.stringify(v)), v);

test('units: 1.x\'s members give 1.x\'s numbers; the draft\'s added ones their SI', () => {
  for (const [k, v] of Object.entries(V1.units)) assert.equal(kit.units[k](3.7), v, k);
  assert.equal(kit.units.uAperCm2(20), 0.2);
  assert.equal(kit.units.uFperCm2(1), 0.01);
  assert.equal(kit.units.mSperCm2(120), 1200);
  assert.equal(kit.units.mV(65), 0.065);
  assert.equal(kit.units.eV(1), FARADAY);
});

test('ohmic and bath take options objects; 1.x\'s positional forms meet their 2.0 spelling', () => {
  const o = kit.ohmic({ V: 0.2 });
  plain(o);
  assert.deepEqual(o, { V: 0.2, terminal: 'e-', phi: 'bulk', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'equilibrium', offset: 0 } } });
  assert.deepEqual(kit.ohmic({ carriers: ['e-'], I: 1 }).species, { 'e-': { type: 'equilibrium', offset: 0 } });
  kitError(() => kit.ohmic(0.2, ['e-']), /^ohmic takes an options object in 2\.0: ohmic\(\{ carriers: \['e-'\], V \}\) \(1\.x's ohmic\(V, species\) was positional\)/);
  kitError(() => kit.ohmic({ V: kit.triangle({ from: 0, to: 1, period: 1 }) }), /^ohmic: V must be a voltage \(V\); a waveform is a control of advance\(\)/);
  assert.deepEqual(kit.bath({ 'K+': 5, 'Cl-': 5, 'A-': 1e-6 }, { reference: 'phi', sealed: ['A-'] }), kit.bath({ 'K+': 5, 'Cl-': 5 }, { reference: 'phi', sealed: ['A-'] }), 'a sealed trace stood for none');
  kitError(() => kit.bath({ 'K+': 5, 'Cl-': 4, 'A-': 1 }, { reference: 'phi', sealed: ['A-'] }), /^bath: sealed is a list of the species the bath holds back/);
  const b = kit.bath({ 'Na+': 1, 'Cl-': 1 }, { reference: kit.AgAgCl, I: 0 });
  plain(b);
  assert.deepEqual(b.bath.reference, { equation: 'AgCl + e- = Ag + Cl-', fixed: { AgCl: -109.789e3, Ag: 0 }, ion: 'Cl-', offset: 109.789e3 / FARADAY });
  kitError(() => kit.bath({ 'Na+': 1 }, 'Cl-', { V: 0 }), /^bath takes an options object in 2\.0: bath\(c, \{ reference, V \}\) \(1\.x's bath\(c, reference, drive\) was positional\)/);
  kitError(() => kit.bath({ 'Na+': 1, 'Cl-': 1 }, { V: 0 }), /^bath: give its reference, bath\(c, \{ reference, V \}\)/);
  // Ag/AgCl's 1.13788 V, the Fe cell's hand number (test/cv-fixtures.js)
  assert.ok(Math.abs(kit.AgAgCl.offset - 1.1378828012913678) < 1e-15);
});

test('waveforms are 1.x\'s plain { t, values, repeat }; tabulate makes the table a definition takes', () => {
  for (const { name, opts, w: w1 } of V1.waveforms) {
    const w = kit[name](opts);
    plain(w);
    assert.deepEqual(w, w1, name);
  }
  kitError(() => kit.triangle({ from: 0, to: 1, period: 1, phase: 0 }), /^triangle: "phase" is not an option \(from, to, period\)/);
  const t = kit.tabulate((x) => x * x, { x0: 0, x1: 2, n: 3 });
  assert.deepEqual(t, { x: [0, 1, 2], values: [0, 1, 4] });
  kitError(() => kit.tabulate((x) => (x > 1 ? NaN : x), { x0: 0, x1: 2, n: 3 }), /^tabulate: f\(2\) is NaN, not a finite number/);
});

test('aqueous keeps 1.x\'s transport data and uses μ° at T; metal keeps 1.x\'s table', () => {
  for (const { T, a: b } of V1.aqueous) {
    const a = kit.aqueous(['Na+', 'Cl-', 'K+'], { T });
    plain(a);
    const { data, ...water } = a.materials.water;
    assert.deepEqual(data, { solvent: 'water' });
    if (T === 298.15) assert.deepEqual({ ...a, materials: { water } }, b);
    else {
      const actual = a.materials.water, legacy = b.materials.water;
      assert.equal(actual.mu0T, T);
      assert.notDeepEqual(actual.species, legacy.species, 'μ° vary with temperature');
      for (const [name, ion] of Object.entries(actual.species)) {
        assert.equal(ion.D, legacy.species[name].D, name);
        assert.notEqual(ion.mu0, legacy.species[name].mu0, name);
      }
      assert.deepEqual(a.species, b.species);
      assert.equal(actual.epsr, legacy.epsr);
      assert.equal(actual.T, legacy.T);
    }
  }
  assert.deepEqual(kit.metal('Pt'), V1.metalPt);
  assert.equal(kit.semiconductor('Si').materials.Si.T, 300);
});

test('hodgkinHuxley({ T }): their gates and channels, fitted bath-to-bath, Q₁₀ 3; the baths it took in 1.x refused, naming gating.inside', () => {
  const hh = kit.hodgkinHuxley({ T: 279.45 });
  plain(hh);
  assert.deepEqual(hh.gating, { voltage: 'bath-to-bath' });
  assert.equal(hh.gates.m.alpha.rate, 1000);
  assert.equal(hh.gates.n.beta.midpoint, -0.065);
  assert.deepEqual(hh.species['Na+'], { type: 'conductance', G: 1200, gates: { m: 3, h: 1 } });
  assert.deepEqual(hh.species['K+'], { type: 'conductance', G: 360, gates: { n: 4 } });
  // 1.x's linear form (its own table), at another T
  const one = V1.hhRates; // (1.x's hodgkinHuxley({ T: 289.45, linear: true }): each gate's rates)
  const two = kit.hodgkinHuxley({ T: 289.45 });
  for (const g of ['m', 'h', 'n']) for (const r of ['alpha', 'beta']) assert.ok(Math.abs(two.gates[g][r].rate / one[g][r] - 1) < 1e-14, `${g}.${r}`);
  kitError(() => kit.hodgkinHuxley({ T: 279.45, inside: {}, outside: {} }), /^hodgkinHuxley no longer takes the baths: name the face's inside \(gating: \{ \.\.\.hh\.gating, inside: 'in' \}\)/);
  kitError(() => kit.hodgkinHuxley({}), /^hodgkinHuxley: T must be the device's temperature in K/);
});

test('1.x\'s retired kit pieces are stubs that throw their 2.0 form (D10)', () => {
  kitError(() => kit.build(), /^build\(\) became a plain definition in 2\.0: library: \[semiconductor\('Si'\), …\], regions: \[\{ name, material, length \}\], interfaces: \{ 'A\|B': … \}/);
  kitError(() => kit.layer(), /^layer\(\) became a region of a plain definition/);
  kitError(() => kit.combine(), /^combine\(\) became the definition's library/);
  kitError(() => kit.alloy(), /^alloy\(\) became a graded region/);
  kitError(() => kit.recorder(), /^recorder became advance's record option/);
  kitError(() => kit.injector(), /^injector\(\) became a port/);
  kitError(() => kit.photogeneration(), /^photogeneration\(\) became light/);
  kitError(() => kit.recombination(), /^recombination\(\) became bulkReactions/);
});

test('a metal\'s contact written uncharged is the metal\'s contact', async () => {
  const { compile } = await import('../src/index.js'), { ohmic } = await import('../src/kit.js');
  const R = (phi) => { const end = (V) => ohmic({ carriers: ['e-'], V, ...phi }); return compile({ T: 300, species: [{ name: 'e-', z: -1 }], materials: { m: { conductor: { species: 'e-', conductivity: 1e5 } } }, regions: [{ name: 'a', material: 'm', length: 1e-6 }], contacts: { left: end(0), right: end(1e-3) } }).solve().terminals.right.current; };
  assert.equal(R({ phi: 'uncharged' }), R({}));
  assert.ok(Math.abs(R({}) / 1e8 - 1) < 1e-9, 'σV/L');
});
