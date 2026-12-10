import { test } from 'node:test';
import assert from 'node:assert/strict';
import { AVOGADRO, FARADAY, GAS_CONSTANT, compile } from '../src/index.js';
import { H2O, IONS, METALS, aqueous, metal, ohmic, semiconductor, units } from '../src/kit.js';

const T25 = 298.15;
const RT25 = GAS_CONSTANT * T25;
const volts = (T) => (GAS_CONSTANT * T) / FARADAY;
const perCm3 = (c) => (c * AVOGADRO) / 1e6; // mol/m³ → cm⁻³
const waterAt = (names, T) => aqueous(names, { T }).materials.water;

function closeTo(actual, expected, tolerance, label) {
  assert.ok(Math.abs(actual - expected) <= tolerance, `${label}: ${actual} vs ${expected} (±${tolerance})`);
}

function closeRelative(actual, expected, tolerance, label) {
  closeTo(actual, expected, Math.abs(expected) * tolerance, label);
}

function intrinsic(name, T) {
  const { 'e-': e, 'h+': h } = semiconductor(name, { T }).materials[name].species;
  return perCm3(Math.sqrt(e.cRef * h.cRef) * Math.exp(-(e.mu0 + h.mu0) / (2 * GAS_CONSTANT * T)));
}

test('ion chemical potentials reproduce the standard electrochemical series', () => {
  // CRC Handbook, “Electrochemical series”: E° vs SHE, in V. The metals and Cl₂ have
  // zero formation Gibbs energy in their standard states. The E° for iron uses both ions.
  const series = { 'Li+': -3.0401, 'Na+': -2.71, 'K+': -2.931, 'Ag+': 0.7996, 'Cu2+': 0.3419, 'Zn2+': -0.7618 };
  for (const [name, E] of Object.entries(series)) {
    const { z, mu0 } = IONS[name];
    closeTo(mu0 / (z * FARADAY), E, 0.01, `${name} E° (V)`);
  }
  closeTo(-IONS['Cl-'].mu0 / FARADAY, 1.35827, 0.01, 'Cl₂/Cl⁻ E° (V)');
  closeTo((IONS['Fe3+'].mu0 - IONS['Fe2+'].mu0) / FARADAY, 0.771, 0.01, 'Fe³⁺/Fe²⁺ E° (V)');
});

test('water and ion chemical potentials give pKw = 14.00 at 25 °C', () => {
  // Water autoprotolysis, H₂O ⇌ H⁺ + OH⁻. Compare the usual pKw at 25 °C (14.00)
  // with ΔG° from the library's Wagman et al. NBS formation energies (1982).
  const pKw = (IONS['H+'].mu0 + IONS['OH-'].mu0 - H2O) / (RT25 * Math.LN10);
  closeTo(pKw, 14.0, 0.01, 'pKw');
});

test('ion diffusivities reproduce the equivalent limiting conductivities', () => {
  // P. Vanýsek, CRC Handbook, 97th ed., “Ionic Conductivity and Diffusion at Infinite
  // Dilution”, pp. 5-75–5-76. The column is per equivalent (e.g. ½Cu²⁺), in S·cm²/mol.
  // Divide the molar Nernst–Einstein conductivity z²F²D/RT by |z| to compare.
  const lambda = {
    'H+': 349.65, 'Li+': 38.66, 'Na+': 50.08, 'K+': 73.48, 'Ag+': 61.9, 'Cu2+': 53.6, 'Zn2+': 52.8,
    'Fe2+': 54, 'Fe3+': 68, 'OH-': 198, 'Cl-': 76.31, 'NO3-': 71.42, 'SO42-': 80.0, 'ClO4-': 67.3,
  };
  assert.deepEqual(Object.keys(IONS).sort(), Object.keys(lambda).sort());
  for (const [name, expected] of Object.entries(lambda)) {
    const { z, D } = IONS[name];
    const equivalent = (Math.abs(z) * FARADAY * FARADAY * D) / RT25 / 1e-4;
    closeRelative(equivalent, expected, 0.005, `${name} λ/|z| (S·cm²/mol)`);
  }
});

test('aqueous diffusivity scaling follows IAPWS water viscosity', () => {
  // IAPWS 2008, NIST Chemistry WebBook, water at 1 atm (µPa·s). Use the 25.01 °C
  // value (889.82) for the 25 °C reference, a difference within the 0.2% tolerance.
  // Stokes–Einstein gives (D(T)/D(25 °C))·(T25/T) = η(25 °C)/η(T).
  for (const [t, eta] of [[0.01, 1791.1], [20.01, 1001.4], [40.01, 652.61], [45.01, 595.66]]) {
    const T = 273.15 + t;
    const scaled = (waterAt(['Na+'], T).species['Na+'].D / IONS['Na+'].D) * (T25 / T);
    closeRelative(scaled, 889.82 / eta, 0.002, `viscosity ratio at ${t} °C`);
  }
});

test('aqueous diffusivity ratios agree with Boudreau’s measured-ion fits', () => {
  // Boudreau, Diagenetic Models (1997), ch. 4. Fits to measurements at 0, 18 and 25 °C:
  // D = m0 + m1·t, in 10⁻¹⁰ m²/s, compared as ratios to each fit's value at 25 °C.
  const fits = { 'Na+': [6.06, 0.297], 'Cl-': [9.6, 0.438], 'SO42-': [4.88, 0.232] };
  for (const [name, [m0, m1]] of Object.entries(fits)) {
    for (const [t, tolerance] of [[0, 0.03], [18, 0.04]]) {
      const ratio = waterAt([name], 273.15 + t).species[name].D / IONS[name].D;
      closeRelative(ratio, (m0 + m1 * t) / (m0 + m1 * 25), tolerance, `${name} D/D(25 °C) at ${t} °C`);
    }
  }
});

test('aqueous permittivity follows Malmberg–Maryott', () => {
  // Malmberg and Maryott, J. Res. NBS 56, 1 (1956). The fit is scaled to εr = 78.30
  // at 25 °C, as in the 1.x library. The other values are from that scaled fit.
  for (const [T, epsr] of [[273.15, 87.735], [298.15, 78.30], [310.15, 74.15]]) {
    closeTo(waterAt(['Na+'], T).epsr, epsr, 0.01, `water εr at ${T} K`);
  }
});

test('metal conductivities are the reciprocals of the CRC resistivities', () => {
  // CRC Handbook, “Electrical resistivity of pure metals”, 293 K, in 10⁻⁸ Ω·m.
  // The reference values are those cited by the 1.x table.
  const resistivity = { Ag: 1.587, Cu: 1.678, Au: 2.214, Al: 2.65, Zn: 5.90, Li: 9.28, Pt: 10.5 };
  for (const [name, rho] of Object.entries(resistivity)) {
    assert.equal(METALS[name].rho, rho, `${name} resistivity (10⁻⁸ Ω·m)`);
    const { conductivity } = metal(name).materials[name].conductor;
    closeRelative(conductivity, 1 / (rho * 1e-8), 1e-12, `${name} conductivity (S/m)`);
  }
});

test('germanium and gallium arsenide reproduce Sze’s room-temperature intrinsic concentrations', () => {
  // Sze, Physics of Semiconductor Devices, 2nd ed. (1981), appendix “Properties of Ge,
  // Si and GaAs at 300 K”, as cited by the 1.x check. Its band and n_i values are rounded.
  closeRelative(intrinsic('Ge', 300), 2.4e13, 0.1, 'Ge n_i at 300 K (cm⁻³)');
  closeRelative(intrinsic('GaAs', 300), 1.79e6, 0.15, 'GaAs n_i at 300 K (cm⁻³)');
});

test('Ge and GaAs band data and carrier mobilities follow their temperature laws', () => {
  // Varshni, Physica 34, 149 (1967), with Thurmond's parameters (J. Electrochem. Soc.
  // 122, 1133, 1975). Use the shift from 300 K, as in 1.x. Sze (1981), appendix and ch. 1,
  // gives the 300 K data and lattice-limited mobility laws. Fixed parabolic-band masses give T^1.5.
  const T = 400, ratio = T / 300;
  const laws = [
    { name: 'Ge', Eg: 0.66, alpha: 4.774e-4, beta: 235, Nc: 1.04e19, Nv: 6.0e18, mun: 3900, mup: 1900, gn: 1.66, gp: 2.33 },
    { name: 'GaAs', Eg: 1.424, alpha: 5.405e-4, beta: 204, Nc: 4.7e17, Nv: 7.0e18, mun: 8500, mup: 400, gn: 1.0, gp: 2.1 },
  ];
  for (const { name, Eg, alpha, beta, Nc, Nv, mun, mup, gn, gp } of laws) {
    const { 'e-': e, 'h+': h } = semiconductor(name, { T }).materials[name].species;
    const shift = alpha * (300 ** 2 / (300 + beta) - T ** 2 / (T + beta));
    closeRelative((e.mu0 + h.mu0) / FARADAY, Eg + shift, 1e-12, `${name} E_g (eV)`);
    closeRelative(perCm3(e.cRef), Nc * ratio ** 1.5, 1e-12, `${name} N_c (cm⁻³)`);
    closeRelative(perCm3(h.cRef), Nv * ratio ** 1.5, 1e-12, `${name} N_v (cm⁻³)`);
    closeRelative(e.D / (1e-4 * volts(T)), mun * ratio ** -gn, 1e-12, `${name} electron mobility (cm²/(V·s))`);
    closeRelative(h.D / (1e-4 * volts(T)), mup * ratio ** -gp, 1e-12, `${name} hole mobility (cm²/(V·s))`);
  }
});

test('silicon uses Green’s self-consistent band data at 300 K', () => {
  // M. A. Green, J. Appl. Phys. 67, 2944 (1990), Table I. 2.0 adopts Green's N_c, N_v
  // and E_g together. They imply 1.074e10 cm⁻³ (Table I prints 1.07e10); the 1.x Sze
  // band data implied 6.7e9 cm⁻³, well below Sze's own quoted intrinsic concentration.
  const { 'e-': e, 'h+': h } = semiconductor('Si').materials.Si.species;
  closeRelative(perCm3(e.cRef), 2.86e19, 1e-12, 'Si N_c at 300 K (cm⁻³)');
  closeRelative(perCm3(h.cRef), 3.10e19, 1e-12, 'Si N_v at 300 K (cm⁻³)');
  closeTo((e.mu0 + h.mu0) / FARADAY, 1.1242, 1e-12, 'Si E_g at 300 K (eV)');
  closeRelative(intrinsic('Si', 300), 1.074e10, 0.001, 'Si n_i at 300 K (cm⁻³)');
});

test('silicon intrinsic concentration follows Green’s Table I from 150 to 500 K', () => {
  // Green (1990), Table I, as transcribed in graded.test.js. Compare with the printed
  // values, independent of the density-of-states and gap fits in the implementation.
  const table = [[150, 3.16e-1], [200, 5.03e4], [250, 7.59e7], [300, 1.07e10], [350, 3.92e11], [400, 6.00e12], [450, 5.11e13], [500, 2.89e14]];
  for (const [T, ni] of table) {
    closeRelative(intrinsic('Si', T), ni, 0.01, `Si n_i at ${T} K (cm⁻³)`);
  }
});

test('a lit silicon cell’s voltage slope follows Green’s temperature coefficient', () => {
  // M. A. Green, Prog. Photovolt. 11, 333 (2003): dV_oc/dT = −(E_g0/q − V_oc + γkT/q)/T
  // for fixed J_sc. Subtract V_T·dln(J_sc)/dT for the small drift in this cell's J_sc.
  // 2.x uses Green's silicon data: N_c N_v ∝ T^3.43 and E_g0 = 1.206 eV near 300 K.
  // The 1.x Sze/Varshni data give a T^3 factor and E_g0 = 1.196 eV for the same cell.
  const T = 300, step = 5, VT = volts(T), Eg0 = 1.206, generation = 20;
  const NA = units.perCm3(1e16), ND = units.perCm3(1e19), tau = 100e-6;
  const Wb = units.um(200), We = units.um(0.3);
  const kf = 1 / (tau * NA);
  const solve = (T, controls) => {
    const r = compile({
      T,
      library: [semiconductor('Si', { T })],
      regions: [
        { name: 'emitter', material: 'Si', length: We, donors: ND },
        { name: 'base', material: 'Si', length: Wb, acceptors: NA },
      ],
      contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
      bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: kf } }],
      light: { lamp: { material: 'Si', rate: generation } },
      grid: { hmin: units.nm(1), hmax: units.um(2) },
    }).solve(controls);
    assert.ok(r.ok, `silicon cell at ${T} K: ${r.reason}`);
    return r.terminals.right;
  };
  const Voc = (T) => solve(T, { I: { right: 0 } }).V;
  const Jsc = (T) => solve(T).current;
  const V = Voc(T), slope = (Voc(T + step) - Voc(T - step)) / (2 * step);
  const dlnJ = Math.log(Jsc(T + step) / Jsc(T - step)) / (2 * step);
  const fixedJslope = slope - VT * dlnJ;
  // Low injection: each side contributes J₀ = F n_i² D·coth(W/L)/(N L), L = √(D/kf N).
  // The logarithmic derivative of D·coth(W/L)/L with respect to D is ½ + (W/L)/sinh(2W/L).
  const sides = [[Wb, NA, 1500, -1.42], [We, ND, 450, -1.20]].map(([W, N, mobility, power]) => {
    const D = mobility * 1e-4 * VT, L = Math.sqrt(D / (kf * N)), s = W / L;
    return {
      transport: D / (N * L * Math.tanh(s)),
      gamma: 3.43 + power * (0.5 + s / Math.sinh(2 * s)),
      // Uniform generation between absorbing edges: the collection flux at the junction.
      Jsc: FARADAY * generation * L * Math.tanh(s / 2),
    };
  });
  const transport = sides[0].transport + sides[1].transport;
  const expectedGamma = sides.reduce((sum, side) => sum + side.transport * side.gamma, 0) / transport;
  const green = (gamma) => -(Eg0 - V + gamma * VT) / T;
  assert.ok(fixedJslope < green(3.43 - 1.42) && fixedJslope > green(3.43), `fixed-J_sc dV_oc/dT = ${1e3 * fixedJslope} mV/K`);
  const gamma = (-fixedJslope * T - Eg0 + V) / VT;
  closeTo(gamma, expectedGamma, 0.1, 'silicon cell γ');
  const ni = units.perCm3(Math.sqrt(2.86e19 * 3.10e19) * Math.exp(-1.1242 / (2 * VT)));
  const J0 = FARADAY * ni * ni * transport;
  closeTo(V, VT * Math.log1p((sides[0].Jsc + sides[1].Jsc) / J0), 0.01, 'silicon cell V_oc (V)');
});

test("semiconductor() refuses an option it doesn't take and a temperature that isn't a number", () => {
  // (a misspelt option came back as the 300 K piece, and T: '350' as a material whose T was a string:
  // 1.x refused both; 2.0/data-test)
  assert.throws(() => semiconductor('Si', { Temprature: 350 }), /"Temprature" is not an option: did you mean T\?/);
  assert.throws(() => semiconductor('Si', { T: '350' }), /T is a number of kelvin, got the string '350'/);
  assert.equal(semiconductor('Si', { T: 350 }).materials.Si.T, 350);
});
