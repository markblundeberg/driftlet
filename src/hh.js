// Hodgkin and Huxley's rates (J. Physiol. 117, 500, 1952) at their 6.3 °C, voltages in V, s⁻¹: what kit.js's hodgkinHuxley scales to a
// temperature (Q₁₀ = 3), and unit-warnings.js reads one back from.
const mV = 1e-3;
export const HH_T = 279.45;
export const HH_GATES = {
  m: { alpha: { type: 'expLinear', rate: 1000, midpoint: -40 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 4000, midpoint: -65 * mV, scale: -18 * mV } },
  h: { alpha: { type: 'exp', rate: 70, midpoint: -65 * mV, scale: -20 * mV }, beta: { type: 'sigmoid', rate: 1000, midpoint: -35 * mV, scale: 10 * mV } },
  n: { alpha: { type: 'expLinear', rate: 100, midpoint: -55 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 125, midpoint: -65 * mV, scale: -80 * mV } },
};
