import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY, units } from '../src/index.js';
import { KitError, ohmic, semiconductor, siliconSunlight, solarPhotonFlux, unitWarnings } from '../src/kit.js';

function near(actual, expected, tolerance, label) {
  assert.ok(Math.abs(actual - expected) <= tolerance, `${label}: ${actual} vs ${expected} (tolerance ${tolerance})`);
}

// ASTMG173.csv (pvlib v0.13.1), global tilt, all 2002 wavelengths. Integrate I(λ) λ / (hc N_A)
// with I linear between the original samples. The raw-grid trapezoid and Simpson integrations
// give 43.81081 and 43.83586 mA/cm² above 1.12 eV, with irradiances 1000.37066 and 1001.15938 W/m².
test('AM1.5G photon flux above a gap agrees with the complete reference spectrum', () => {
  const reference = [[0, 0.00714957691939], [0.5, 0.00691767201651], [0.66, 0.00633079550677],
    [1.12, 0.00454067072108], [1.42, 0.00332191263773], [2, 0.00151169578556],
    [3, 0.000192662346692], [4, 4.83979865402e-7]];
  for (const [gap, flux] of reference) {
    near(solarPhotonFlux(gap), flux, Math.max(0.002 * flux, 1e-9), `${gap} eV, mol/(m²·s)`);
  }
  near(FARADAY * solarPhotonFlux(1.12) / 10, 43.81081, 0.09, 'silicon photon current limit, mA/cm²');
  assert.equal(solarPhotonFlux(Number.MIN_VALUE), solarPhotonFlux(0), 'a cutoff beyond the table admits every photon');
  assert.equal(solarPhotonFlux(5), 0, 'no photons above the table');
  for (const gap of [-1, Infinity, NaN, '1.12', undefined]) {
    assert.throws(() => solarPhotonFlux(gap), { name: 'KitError', message: /band gap in eV/ });
  }
  const [warning] = unitWarnings({ light: { beam: { material: 'Si', flux: 14.3, alpha: 1e5 } } });
  assert.equal(warning.code, 'units.flux');
  assert.match(warning.message, /2000 suns by AM1\.5G photon count/);
});

// Integrate the same irradiance to hc/1.12 eV, with log-linear α between Green's 300 K data
// (refractiveindex.info Green-2008.yml, α = 4πk/λ). Simpson on subdivided source intervals
// of I(λ) λ [1 − exp(−α(λ)d)] / (hc N_A) gives the independent slab totals in mol/(m²·s).
const slabs = [[1, 0.00124947739981], [10, 0.00293406830704], [100, 0.00393603026967], [300, 0.00417865775491]];
const absorbed = (light, d) => Object.values(light).reduce((sum, { flux, alpha }) => sum - flux * Math.expm1(-alpha * d), 0);

test('Three contiguous AM1.5G bands reproduce full-spectrum silicon slab absorption', () => {
  const light = siliconSunlight();
  assert.equal(Object.keys(light).length, 3);
  const incident = Object.values(light).reduce((sum, { flux }) => sum + flux, 0);
  near(incident, solarPhotonFlux(1.12), 1e-8, 'total incident flux above the silicon gap');
  for (const [microns, reference] of slabs) {
    near(absorbed(light, units.um(microns)), reference, reference * 0.01, `${microns} µm slab, mol/(m²·s)`);
  }
  const dim = siliconSunlight({ material: 'base', suns: 0.25 });
  const dark = siliconSunlight({ suns: 0 });
  assert.deepEqual(Object.keys(dim), Object.keys(light));
  assert.deepEqual(Object.keys(dark), Object.keys(light), 'a slider can edit the same beams down to zero');
  for (const [name, beam] of Object.entries(light)) {
    assert.equal(beam.material, 'Si');
    assert.ok(beam.alpha > 0 && beam.flux > 0);
    assert.deepEqual(dim[name], { material: 'base', alpha: beam.alpha, flux: 0.25 * beam.flux });
    assert.equal(dark[name].flux, 0);
  }
  for (const opts of [null, { suns: -1 }, { suns: Infinity }, { material: '' }, { flux: 1 }]) {
    assert.throws(() => siliconSunlight(opts), KitError);
  }
});

test('A thick silicon junction with selective contacts collects the absorbed AM1.5G photon current', () => {
  // Each carrier can leave only at its collecting contact. With a 6 ms minority lifetime
  // in the base, the diffusion length (4.8 mm) is much longer than the cell. The exact
  // steady-state current is F times generation minus the pairs lost to bulk recombination.
  const emitter = units.um(1);
  const contact = (carrier) => ohmic({ V: 0, carriers: [carrier], phi: { type: 'pinned', zeroCharge: 'neutral' } });
  for (const [microns, reference] of slabs.slice(-2)) {
    const d = units.um(microns);
    const light = siliconSunlight();
    const r = compile({
      T: 300, library: [semiconductor('Si')],
      regions: [
        { name: 'n', material: 'Si', length: emitter, donors: units.perCm3(1e17) },
        { name: 'p', material: 'Si', length: d - emitter, acceptors: units.perCm3(1e16) },
      ],
      contacts: { left: contact('e-'), right: contact('h+') },
      bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e4 } }],
      light,
      grid: { hmin: units.nm(1), hmax: units.um(2) },
    }).solve();
    assert.ok(r.ok, r.reason);
    const jsc = -r.terminals.right.current;
    near(jsc, FARADAY * reference, 0.01 * FARADAY * reference, `${microns} µm full-spectrum J_sc, A/m²`);
    const generation = absorbed(light, d), loss = r.bulkReactions[0].total;
    assert.ok(loss > 0 && loss / generation < 0.005, `${microns} µm recombined fraction ${loss / generation}`);
    near(jsc, FARADAY * (generation - loss), 1e-6 * jsc, `${microns} µm pair balance, A/m²`);
  }
});
