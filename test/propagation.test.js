import { test } from 'node:test';
import assert from 'node:assert/strict';
import { compile, FARADAY as F, GAS_CONSTANT } from '../src/index.js';
import { hodgkinHuxley, pulse } from '../src/kit.js';
import { G, HH_GATES, z } from './hh-fixtures.js';

// Hodgkin and Huxley's squid axon at 18.5 °C (J. Physiol. 117, 500, 1952, p. 528).
const T = 273.15 + 18.5, RT = GAS_CONSTANT * T, VT = RT / F;
const radius = 238e-6, rho = 0.354, Cm = 0.01, area = 2 / radius, L = 0.06, dx = 2e-4;
const inside = { 'Na+': 50, 'K+': 400, 'Cl-': 52.5, 'A-': 397.5 };
const E = { 'Na+': 0.05, 'K+': -0.077, 'Cl-': -0.054387 };
const sites = [0.02, 0.04], stimWidth = 1e-3, amplitude = 30, delay = 1e-4;
const gates = ['m', 'h', 'n'];

function axon() {
  const DA = 1e-11;
  // Nernst–Einstein: choose D so the resting axoplasm has the measured resistivity.
  const D = (RT / (rho * F * F) - DA * inside['A-']) / (inside['Na+'] + inside['K+'] + inside['Cl-']);
  const outside = Object.fromEntries(Object.keys(E).map((s) => [s, inside[s] * Math.exp(z[s] * E[s] / VT)]));
  return compile({
    T,
    species: Object.entries(z).map(([name, z]) => ({ name, z })),
    materials: { axoplasm: { epsr: 0, species: Object.fromEntries(Object.keys(z).map((s) => [s, { D: s === 'A-' ? DA : D, mu0: 0, cRef: 1000 }])) } },
    regions: [{ name: 'axon', material: 'axoplasm', length: L, c0: inside }],
    ports: {
      membrane: {
        region: 'axon', V: 0, area, capacitance: { C: Cm, zeroCharge: 0 },
        bath: { c: outside, reference: 'phi' }, ...hodgkinHuxley({ T, area }),
      },
      // 2.x drives the K⁺ stimulus as a current through a conductance over the same window.
      stim: { region: 'axon', window: [0, stimWidth], terminal: 'K+', species: { 'K+': { type: 'conductance', G: amplitude / (2.5 * stimWidth) } }, I: 0 },
    },
    grid: { hmin: dx, hmax: dx }, // sealed ends
  });
}

const q10 = 3 ** ((18.5 - 6.3) / 10);
function rate({ type, rate, midpoint, scale }, v) {
  const y = (v - midpoint) / scale;
  if (type === 'exp') return q10 * rate * Math.exp(y);
  if (type === 'sigmoid') return q10 * rate / (1 + Math.exp(-y));
  return y === 0 ? q10 * rate : q10 * rate * y / -Math.expm1(-y);
}
const inf = ({ alpha, beta }, v) => rate(alpha, v) / (rate(alpha, v) + rate(beta, v));
const ionCurrent = (v, m, h, n) => G['Na+'] * m ** 3 * h * (v - E['Na+']) + G['K+'] * n ** 4 * (v - E['K+']) + G['Cl-'] * (v - E['Cl-']);
const crossing = (t, dt, v0, v1) => t - dt * v0 / (v1 - v0);

// C_m V_t = V_xx/(ρ a_m) − I_ion + I_stim. Integrate by centered differences and explicit
// midpoint, holding the reversal potentials fixed and reflecting at the sealed ends.
function cableSpeed(rest) {
  const n = Math.round(L / dx) + 1, diffusion = 1 / (rho * area * Cm);
  const ticks = Math.ceil(delay / (0.4 * dx * dx / diffusion)), dt = delay / ticks;
  const y = [rest, ...gates.map((g) => inf(HH_GATES[g], rest))].map((v) => new Float64Array(n).fill(v));
  const mid = y.map(() => new Float64Array(n)), slope = y.map(() => new Float64Array(n));
  const indices = sites.map((x) => Math.round(x / dx)), arrivals = sites.map(() => NaN);
  const lastStim = Math.round(stimWidth / dx);
  const rhs = ([v, m, h, k], inject) => {
    for (let i = 0; i < n; i++) {
      const left = v[i === 0 ? 1 : i - 1], right = v[i === n - 1 ? n - 2 : i + 1];
      // The last stimulated grid box has half its length inside the window.
      const current = i < lastStim ? inject : i === lastStim ? inject / 2 : 0;
      slope[0][i] = diffusion * (left - 2 * v[i] + right) / (dx * dx) + (current - ionCurrent(v[i], m[i], h[i], k[i])) / Cm;
    }
    gates.forEach((g, j) => {
      const { alpha, beta } = HH_GATES[g], x = [m, h, k][j];
      for (let i = 0; i < n; i++) slope[j + 1][i] = rate(alpha, v[i]) * (1 - x[i]) - rate(beta, v[i]) * x[i];
    });
  };
  for (let step = 0; step < 40 * ticks && arrivals.some(Number.isNaN); step++) {
    const inject = step >= ticks && step < 3 * ticks ? amplitude / (stimWidth * area) : 0;
    rhs(y, inject);
    for (let j = 0; j < y.length; j++) for (let i = 0; i < n; i++) mid[j][i] = y[j][i] + 0.5 * dt * slope[j][i];
    rhs(mid, inject);
    indices.forEach((i, j) => {
      const v = y[0][i], next = v + dt * slope[0][i];
      if (Number.isNaN(arrivals[j]) && v < 0 && next >= 0) arrivals[j] = crossing(step * dt, dt, v, next);
    });
    for (let j = 0; j < y.length; j++) for (let i = 0; i < n; i++) y[j][i] += dt * slope[j][i];
  }
  return (sites[1] - sites[0]) / (arrivals[1] - arrivals[0]);
}

test('an unmyelinated axon propagates at the cable equation’s speed', () => {
  const dev = axon(), settleTime = 30e-3;
  const rest = dev.advance({ to: settleTime, rtol: 1e-4, promise: false });
  assert.ok(rest.ok && rest.done, rest.reason);
  const membrane = rest.ports.membrane, mid = membrane.Vm.length >> 1, Vr = membrane.Vm[mid];
  const xInf = gates.map((g) => inf(HH_GATES[g], Vr));
  assert.ok(Math.abs(ionCurrent(Vr, ...xInf)) < 1e-3 && Math.abs(Vr + 0.065) < 1e-5, `rest at ${Vr} V`);
  gates.forEach((g, j) => assert.ok(Math.abs(membrane.gates[g][mid] - xInf[j]) < 1e-4, `${g} at rest`));

  const run = dev.advance({
    from: rest, by: 4e-3, rtol: 1e-4, maxStep: 5e-6, promise: false,
    I: { stim: pulse({ start: settleTime + delay, width: 2 * delay, amplitude }) },
    record: { every: 5e-6, probes: sites.map((x) => ({ x, quantity: 'phi' })) },
  });
  assert.ok(run.ok && run.done, run.reason);
  const { t, probes } = run.trace;
  const arrivals = probes.map((v) => {
    const i = v.findIndex((v1, j) => j > 0 && v[j - 1] < 0 && v1 >= 0);
    assert.ok(i > 0, 'an upstroke crosses 0 mV at each probe');
    return crossing(t[i - 1], t[i] - t[i - 1], v[i - 1], v[i]);
  });
  const speed = (sites[1] - sites[0]) / (arrivals[1] - arrivals[0]), reference = cableSpeed(Vr);
  assert.ok(Math.abs(speed / reference - 1) < 2e-3, `${speed} m/s against the cable equation’s ${reference} m/s`);
  assert.ok(Math.abs(speed / 18.8 - 1) < 0.01, `${speed} m/s against Hodgkin and Huxley’s 18.8 m/s`);
  assert.ok(Math.max(...probes[0]) > 0.020, 'the spike overshoots 20 mV');
  for (const s of ['Na+', 'K+']) assert.ok(run.c[s].every((c) => Math.abs(c / inside[s] - 1) < 1e-3), `${s} stays within 0.1% of its initial concentration`);
});
