// Fixtures for the facade's tests (test2/api-*.test.js): the Stage 3 draft's axon (§5.3) in 2.0's
// spelling, and Hodgkin and Huxley's ODE, its reference.
import { FARADAY, GAS_CONSTANT } from '../src2/constants.js';
import { bath, hodgkinHuxley, units } from '../src2/kit.js';

// Hodgkin and Huxley's space-clamped ODE as they wrote it (J. Physiol. 117, 500, 1952), no driftlet
// code: V in mV (rest near −65), t in ms, I in µA/cm², C_m 1 µF/cm², g in mS/cm², rates at 6.3 °C,
// E's the baths' Nernst levels (50, −77, −54.387 mV). RK4 at 1 µs. → { t, v, m, h, n } every `every`.
const xl = (x) => (Math.abs(x) < 1e-7 ? 1 + x / 2 : x / (1 - Math.exp(-x)));
const am = (V) => xl((V + 40) / 10), bm = (V) => 4 * Math.exp(-(V + 65) / 18);
const ah = (V) => 0.07 * Math.exp(-(V + 65) / 20), bh = (V) => 1 / (1 + Math.exp(-(V + 35) / 10));
const an = (V) => 0.1 * xl((V + 55) / 10), bn = (V) => 0.125 * Math.exp(-(V + 65) / 80);
export function hhOde({ I, V0, tEnd, every, dt = 1e-6 }) {
  const f = (t, [V, m, h, n]) => [I(t) - 120 * m * m * m * h * (V - 50) - 36 * n * n * n * n * (V + 77) - 0.3 * (V + 54.387), am(V) * (1 - m) - bm(V) * m, ah(V) * (1 - h) - bh(V) * h, an(V) * (1 - n) - bn(V) * n];
  let y = [V0, am(V0) / (am(V0) + bm(V0)), ah(V0) / (ah(V0) + bh(V0)), an(V0) / (an(V0) + bn(V0))];
  const h = dt * 1e3, out = { t: [], v: [], m: [], h: [], n: [] }, steps = Math.round(tEnd / dt), per = Math.round(every / dt);
  for (let s = 0; s < steps; s++) {
    const t = s * dt, k1 = f(t, y), k2 = f(t + dt / 2, y.map((v, i) => v + (h / 2) * k1[i])), k3 = f(t + dt / 2, y.map((v, i) => v + (h / 2) * k2[i])), k4 = f(t + dt, y.map((v, i) => v + h * k3[i]));
    y = y.map((v, i) => v + (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
    if ((s + 1) % per === 0) { out.t.push((s + 1) * dt); out.v.push(y[0]); out.m.push(y[1]); out.h.push(y[2]); out.n.push(y[3]); }
  }
  return out;
}
export const Tax = 279.45, VTax = (GAS_CONSTANT * Tax) / FARADAY;
export const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
export const outside = (() => {
  const o = { 'Na+': 50 * Math.exp(0.05 / VTax), 'K+': 400 * Math.exp(-0.077 / VTax), 'Cl-': 40 * Math.exp(0.054387 / VTax) };
  o['A-'] = o['Na+'] + o['K+'] - o['Cl-'];
  return o;
})();
export function axonDef({ mirrored = false, voltage = 'bath-to-bath' } = {}) {
  const hh = hodgkinHuxley({ T: Tax });
  const D = { 'Na+': 1.334e-9, 'K+': 1.957e-9, 'Cl-': 2.032e-9, 'A-': 0.5e-9 };
  const out = { name: 'out', material: 'water', length: 1e-6 }, inn = { name: 'in', material: 'water', length: 1e-6 };
  const face = { capacitance: { C: units.uFperCm2(1) }, diffuse: { epsr: 78.3 }, gates: hh.gates, gating: { ...hh.gating, voltage, inside: 'in' }, species: { ...hh.species, 'A-': 'blocked' } };
  const outBath = bath(outside, { reference: 'phi', V: 0 }), inBath = bath(inside, { reference: 'phi', I: 0 });
  return {
    version: 2,
    T: Tax,
    species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: Object.fromEntries(Object.entries(D).map(([s, d]) => [s, { D: d, mu0: 0 }])) } },
    regions: mirrored ? [inn, out] : [out, inn],
    interfaces: mirrored ? { 'in|out': face } : { 'out|in': face },
    contacts: mirrored ? { left: bath(inside, { reference: 'phi', I: 0 }), right: bath(outside, { reference: 'phi', V: 0 }) } : { left: outBath, right: inBath },
    grid: { hmin: 20e-9, hmax: 0.2e-6 },
  };
}


// The 1.x recorder test's transient with a closed form (test/recorder.test.js): KCl in a strictly
// neutral electrolyte between a bath (c̄) and a sealed end, laid down as c̄ + a·sin(πx/2L), its one
// diffusion mode, which decays as e^{−t/τ}, 1/τ = π²D/4L², D = 2D₊D₋/(D₊ + D₋) (the salt's).
const L = 100e-6, cbar = 10, amp = 5, Dp = 1.96e-9, Dm = 2.03e-9;
export const saltTau = (4 * L * L) / (Math.PI * Math.PI * ((2 * Dp * Dm) / (Dp + Dm)));
export const saltMode = (x) => Math.sin((Math.PI * x) / (2 * L));
export const saltDef = () => {
  const x = Array.from({ length: 401 }, (_, k) => (k * L) / 400), profile = { x, values: x.map((v) => cbar + amp * saltMode(v)) };
  return {
    version: 2,
    T: 298.15,
    species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: { 'K+': { D: Dp, mu0: 0 }, 'Cl-': { D: Dm, mu0: 0 } } } },
    regions: [{ name: 'water', material: 'water', length: L, c0: { 'K+': profile, 'Cl-': profile } }],
    contacts: { left: bath({ 'K+': cbar, 'Cl-': cbar }, { reference: 'phi', V: 0 }) },
    grid: { hmin: 2e-6, hmax: 2e-6 },
  };
};
export { L as saltL, cbar as saltBar, amp as saltAmp };
