// A battery's particle on an ideal solution's curve, as particle_fem.py solves it: the template through 2.8.0, kept for pages.mjs.
import { compile, FARADAY, GAS_CONSTANT } from 'driftlet';

const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY;
// NMC811 in an LG M50 cell (Chen et al., J. Electrochem. Soc. 167, 080534 (2020), as PyBaMM has it): m, m²/s, mol/m³ of sites
const R = 5.22e-6, D = 4e-15, cMax = 63104, x0 = 0.1, skin = 10e-9; // (x0 the starting fill; skin the window's depth, m)
const k0 = (3.42e-6 * Math.sqrt(1000) * cMax) / FARADAY; // its i₀ = 3.42e-6 √(c_e c (cMax − c)), in 1 M Li⁺: 7.1e-5 mol/(m²·s)
const E = (x) => 4 - VT * Math.log(x / (1 - x)), xs = Array.from({ length: 99 }, (_, k) => (k + 1) / 100);
const ocv = { x: xs, E: xs.map(E) }; // V against Li: an ideal solution's
const dev = compile({
  T,
  species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
  materials: {
    // mu0 near μ on the curve (−F·E at half full): the reaction's rate reads the activity against it
    host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: { D, mu0: -4 * FARADAY, cMax, ocv } } },
  },
  geometry: { type: 'spherical', r0: 0 }, // x is the radius; currents are totals (A)
  regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: x0 * cMax } }],
  contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } }, // the collector; the centre sealed
  ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0 }] } },
  grid: { hmin: R / 400, hmax: R / 40 },
});
const volts = (r) => r.terminals.right.V - r.terminals.electrolyte.V; // the cell's voltage against Li
const rest = dev.solve(); // at open circuit, keeping its c0
console.log(`rest ${volts(rest).toFixed(4)} V, OCV ${E(x0).toFixed(4)}`); // => 4.0565, 4.0565
const Q = FARADAY * cMax * (4 / 3) * Math.PI * R ** 3, mV = (v) => (1e3 * v).toFixed(1); // C per unit x
for (const C of [0.2, 1, 5]) {
  const I = -(C * (1 - x0) * Q) / 3600, i = -I / (4 * Math.PI * R * R), q = i / FARADAY; // a C-rate; A/m² of its surface; the flux in, mol/(m²·s)
  const run = (from, to) => { // to a time, or to the cutoff if that comes first
    const r = dev.advance({ from, to, I: { right: I }, until: { V: { right: { below: 3.7 } } } });
    if (!r.ok) throw new Error(r.reason);
    return r;
  };
  let s = run(rest, 1800 / C), halfway = '';
  if (!s.stopped) {
    // Halfway: a constant flux q into a sphere of constant D makes a quasi-steady parabola, the surface qR/(5D)
    // above the mean, once t ≫ R²/(π²D) (700 s here), and i = 2 i₀ sinh(η/2V_T) crosses it. (An ideal host's chemical diffusivity is D.)
    const mean = (1 + x0) / 2, x = mean + (q * R) / (5 * D * cMax), eta = 2 * VT * Math.asinh(i / (2 * FARADAY * k0 * Math.sqrt(x * (1 - x))));
    halfway = `; halfway ${mV(E(mean) - volts(s))} mV down, ${mV(E(mean) - E(x))} of it diffusion and ${mV(eta)} the surface's reaction`;
    s = run(s, 7200 / C);
  }
  console.log(`${C}C: ${((100 * (-I * s.time)) / Q / (1 - x0)).toFixed(0)}% of the capacity${halfway}`); // => 97%, 6.4 mV, 2.4 of, 4.0 the, 87%, 32.7 mV, 12.3 of, 20.6 the, 48%
}
