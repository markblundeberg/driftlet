import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { describe, ohmic, semiconductor } from '../src/kit.js';

const T = 300, length = units.um(2), density = units.perCm3(1e17), V = 0.01;
const resistor = (doping = { donors: density }) => ({
  T,
  library: [semiconductor('Si', { material: 'epitaxy' })],
  regions: [{ name: 'sample', material: 'epitaxy', length, ...doping }],
  contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
});
const bias = (dev) => dev.solve({ V: { right: V } });
const byCode = (r, code) => r.warnings.filter((w) => w.code === code);

test("the tabulated Si mobility cautions at high doping while preserving the slab's Einstein current", () => {
  const dev = compile(resistor()), r = bias(dev);
  assert.ok(r.ok, r.reason);
  const conductivity = FARADAY * density * 0.15;
  assert.ok(Math.abs(r.terminals.right.current / (conductivity * V / length) - 1) < 1e-10);
  const [w] = byCode(r, 'transport.doping-mobility');
  assert.equal(w?.where, 'regions[0]');
  assert.match(w.message, /sample.*1\.00e\+17 cm⁻³.*e- and h\+.*grade\.species/);
  assert.equal(byCode(r, 'transport.doping-mobility').length, 1);
  assert.equal(byCode(bias(compile(resistor({ donors: density * 0.9 }))), w.code).length, 0);

  const graded = dev.edit({ 'regions/sample/grade': { species: { 'e-': { D: units.cm2PerS(18) } } } });
  assert.match(byCode(bias(graded.regrid({ hmax: length / 10 })), w.code)[0]?.message ?? '', /\(h\+\)/);
  const both = graded.edit({ 'regions/sample/grade/species/h+': { D: units.cm2PerS(7) } });
  assert.equal(byCode(bias(both), w.code).length, 0);

  // A compensated region scatters off both impurities. The maximum over its own interval
  // includes an interior knot and excludes a larger value beyond its right edge.
  const donors = { x: [0, length / 2, length, 2 * length], values: [0, 0.6 * density, 0, 10 * density] };
  for (const [acceptors, count] of [[0.2 * density, 0], [0.5 * density, 1]]) {
    const r2 = bias(compile(resistor({ donors, acceptors })));
    assert.ok(r2.ok, r2.reason);
    assert.equal(byCode(r2, w.code).length, count);
  }
  assert.equal(byCode(bias(compile(resistor({ fixedCharge: -FARADAY * density }))), w.code).length, 1);
});

test('a cm²/s diffusivity entered as m²/s warns on the answer without rescaling its Einstein current', () => {
  const def = resistor({ donors: density / 10 });
  const material = def.library[0].materials.epitaxy;
  const D = 38.8, at = 'materials.epitaxy.species["e-"].D';
  material.species['e-'].D = D;
  const dev = compile(def), r = bias(dev);
  assert.ok(r.ok, r.reason);
  const current = (FARADAY * density / 10) * (D / (GAS_CONSTANT * T / FARADAY)) * V / length;
  assert.ok(Math.abs(r.terminals.right.current / current - 1) < 1e-10);
  assert.deepEqual(byCode(r, 'units.D').map((w) => w.where), [at]);
  assert.match(r.warnings.find((w) => w.where === at).message, /units\.cm2PerS/);
  assert.equal(describe(def).match(/beyond any real diffusivity/g)?.length, 1);
  const fixed = dev.edit({ 'materials/epitaxy/species/e-/D': units.cm2PerS(D) });
  const corrected = bias(fixed);
  assert.equal(byCode(corrected, 'units.D').length, 0);
  assert.ok(Math.abs(r.terminals.right.current / corrected.terminals.right.current / 1e4 - 1) < 1e-10);
  for (const gradeD of [D, { x: [0, length], values: [D, D / 2] }]) {
    const graded = fixed.edit({ 'regions/sample/grade': { species: { 'e-': { D: gradeD } } } });
    const result = bias(graded);
    assert.ok(result.ok, result.reason);
    assert.deepEqual(byCode(result, 'units.D').map((w) => w.where), ['regions[0].grade.species["e-"].D']);
  }
});
