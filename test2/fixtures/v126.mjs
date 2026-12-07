// 1.26's kit on the inputs of the 2.0 tests that compare against it (api-kit, kit-helpers, junction,
// trap, impedance-profiles), recorded once so the comparisons outlive 1.x's tree in this repo: each
// entry its inputs as the test writes them and 1.x's answer, as JSON.
// Run from the repository, with a 1.26.0 checkout (src/ is 1.x's there):
//   node test2/fixtures/v126.mjs <1.26.0 checkout> > test2/fixtures/v126.json
// (recorded from the v1.26.0 tag's files; next 2cfa8af's src/, still 1.x's, gave the same bytes)
import { pathToFileURL } from 'node:url';
import { join, resolve } from 'node:path';

const at = process.argv[2];
if (!at) throw new Error('usage: node test2/fixtures/v126.mjs <a 1.26.0 checkout>');
const from = (f) => import(pathToFileURL(join(resolve(at), 'src', f)).href);
const kit1 = await from('kit.js'), { Device, units: units1, FARADAY, GAS_CONSTANT } = await from('index.js');

const out = {};

// api-kit: units (each member at 3.7), the waveforms, the aqueous and metal tables, hodgkinHuxley's rates
out.units = Object.fromEntries(Object.entries(units1).map(([k, f]) => [k, f(3.7)]));
out.waveforms = [['pulse', { start: 1e-3, width: 1e-3, amplitude: 0.2 }], ['square', { high: 1, low: 0, period: 2 }], ['triangle', { from: -0.5, to: 0.5, period: 4 }], ['ramp', { from: 0, to: 1, duration: 1, start: 0.5 }]].map(([name, opts]) => ({ name, opts, w: kit1[name](opts) }));
out.aqueous = [298.15, 310.15].map((T) => ({ T, a: kit1.aqueous(['Na+', 'Cl-', 'K+'], { T }) }));
out.metalPt = kit1.metal('Pt');
const hh = kit1.hodgkinHuxley({ T: 289.45, linear: true });
out.hhRates = Object.fromEntries(['m', 'h', 'n'].map((g) => [g, { alpha: hh.gates[g].alpha.rate, beta: hh.gates[g].beta.rate }]));

// kit-helpers: ghkCurrent, and vacuumDipole on its heterojunction's library (B's tables shifted)
out.ghk = [[1, 140, 5, -0.065], [1, 140, 5, 0.04], [-1, 10, 110, -0.07], [2, 1e-4, 2, 0.02], [2, 1e-4, 2, -0.09]].map(([z, cin, cout, V]) => ({ args: [z, cin, cout, V, 310.15], I: kit1.ghkCurrent(z, cin, cout, V, 310.15) }));
const { eV, perCm3 } = units1;
const hetero = (shiftB = 0) => ({
  species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
  materials: {
    A: { epsr: 12.9, species: { 'e-': { D: 2e-2, mu0: eV(-4.07), cRef: perCm3(4.7e17) }, 'h+': { D: 1e-3, mu0: eV(4.07 + 1.42), cRef: perCm3(9e18) } } },
    B: { epsr: 12.2, species: { 'e-': { D: 1e-2, mu0: eV(-3.8 - shiftB), cRef: perCm3(5e17) }, 'h+': { D: 5e-4, mu0: eV(3.8 + 1.8 + shiftB), cRef: perCm3(1e19) } } },
  },
});
out.vacuumDipole = [0, 0.5].map((shift) => ({ lib: hetero(shift), dv: kit1.vacuumDipole(hetero(shift), { material: 'A', anchor: 'e-', offset: 4.07 }, { material: 'B', anchor: 'e-', offset: 3.8 }) }));

// junction: henderson and planck on LJPcalc's sets (the test's LAMBDA and SETS)
const LAMBDA = {
  K: [1, 73.5], Na: [1, 50.11], Li: [1, 38.69], Cs: [1, 77.3], Zn: [2, 52.8], Mg: [2, 53.06], Ca: [2, 59.5],
  Cl: [-1, 76.31], F: [-1, 55.4], HCO3: [-1, 44.5], H2PO4: [-1, 33], SO4: [-2, 80], Gluconate: [-1, 0.33 * 73.5], HEPES: [-1, 0.3 * 73.5],
};
const ionsAt = (T) => Object.fromEntries(Object.entries(LAMBDA).map(([n, [z, l]]) => [n, { z, D: (l * 1e-4 * GAS_CONSTANT * T) / (Math.abs(z) * FARADAY * FARADAY) }]));
const SETS = [
  ['ZnCl₂ | KCl (JLJP)', 25, { Zn: 9, Cl: 18 }, { Zn: 0.0284, K: 3, Cl: 3.0568 }],
  ['NaCl | KCl, 50 mM (Ng and Barry)', 25, { Na: 50, Cl: 50 }, { K: 50, Cl: 50 }],
  ['CaCl₂ + MgCl₂ | LiCl (Ng and Barry)', 25, { Ca: 50, Mg: 50, Cl: 200 }, { Li: 100, Cl: 100 }],
  ['CsF | NaCl (JPCalc manual)', 20, { Na: 10, Cl: 10, Cs: 135, F: 135 }, { Na: 145, Cl: 145 }],
  ['K-gluconate pipette | bath (Figl et al. 2003)', 20, { K: 145, Na: 13, Mg: 1, HEPES: 5, Gluconate: 145, Cl: 10 }, { K: 2.81, Na: 144.98, Mg: 2, Ca: 1, HEPES: 5, Cl: 148.79 }],
  ['K-gluconate pipette | bath (Figl et al. 2003), JPCalc', 20, { K: 145, Na: 13, Mg: 1, HEPES: 5, Gluconate: 145, Cl: 10 }, { K: 2.81, Na: 144.98, Mg: 2, Ca: 1, HEPES: 5, Cl: 148.79 }],
  ['K-gluconate pipette | ACSF (Walz)', 25, { K: 125, Na: 10, Mg: 1, Cl: 2, Gluconate: 125, HEPES: 10 }, { K: 3, Na: 152.2, Mg: 1.5, Ca: 2.4, Cl: 133.8, H2PO4: 1.2, HCO3: 25, SO4: 1.5 }],
];
out.junction = SETS.map(([name, C, left, right]) => {
  const T = 273.15 + C, ions = ionsAt(T);
  return { name, args: [left, right, ions, { T }], henderson: kit1.henderson(left, right, ions, { T }), planck: kit1.planck(left, right, ions, { T }) };
});

// trap: 1.x's silicon piece (an input the test passes to 2.0's trap), its trap on it with c0For at
// three dopings, and a donor trap's library, reactions and c0
const Si1 = kit1.semiconductor('Si'), t1 = kit1.trap(Si1, { density: perCm3(1e14), tauN: 1e-7, tauP: 2e-7 });
out.trapSi = { Si: Si1, opts: { density: perCm3(1e14), tauN: 1e-7, tauP: 2e-7 }, c0For: [{ donors: perCm3(1e16) }, { acceptors: perCm3(1e16) }, {}].map((dop) => ({ dop, c0: t1.c0For(dop) })) };
const Si2 = (await import(new URL('../../src2/kit.js', import.meta.url).href)).semiconductor('Si'); // (2.0's silicon: the test's Si)
const opts = { density: perCm3(1e15), tauN: 1e-6, tauP: 2e-6, n1: perCm3(1e10), charge: 'donor', name: 'Y' }, ty = kit1.trap(Si2, opts);
out.trapDonor = { Si: Si2, opts, library: ty.library, bulkReactions: ty.bulkReactions, c0: ty.c0 };

// impedance-profiles: demos/impedance.html's cell, 1.x's δφ, δμ̄ and δc per volt at the right, each
// node, at the spectrum's frequencies
{
  const L = 20e-6, c0 = 10;
  const silver1 = (V) => ({ V, terminal: 'Ag+', species: { 'Ag+': 'equilibrium', 'NO3-': 'blocked' }, phi: 'bulk' });
  const one = new Device(kit1.build({ library: [kit1.aqueous(['Ag+', 'NO3-'], { epsr: 0 })], stack: [silver1(0), kit1.layer('water', L, { c0: { 'NO3-': c0 } }), silver1(0)], grid: { hmin: 10e-9, hmax: 0.5e-6 } }));
  one.solve();
  const f = [...Array.from({ length: 29 }, (_, k) => 10 ** (-2 + k * 0.25)), 10 ** 5];
  const z = one.impedance(f, { profiles: true });
  const r12 = (x) => Number(x.toPrecision(12)); // (12 digits: the test holds 1e-8 of each panel's largest)
  const c = (v) => ({ re: Array.from(v.re, r12), im: Array.from(v.im, r12) });
  out.impedanceProfiles = { f, profiles: z.profiles.map((p) => ({ phi: c(p.phi), mu: { 'Ag+': c(p.mu['Ag+']), 'NO3-': c(p.mu['NO3-']) }, c: { 'Ag+': c(p.c['Ag+']), 'NO3-': c(p.c['NO3-']) } })) };
}

console.log(JSON.stringify(out));
