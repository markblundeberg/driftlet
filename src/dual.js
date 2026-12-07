// Each caller-owned register holds one value followed by one slope per local
// input. All operands in an expression have the same width. Operations write
// out in place, may alias either operand, and allocate nothing.
import { bernoulli as B, bernoulliDerivative as dB } from './kernels/bernoulli.js';
import { mhcIntegral } from './kernels/marcus.js';

export function seed(out, value, lane = -1) {
  out.fill(0);
  out[0] = value;
  if (lane >= 0) out[lane + 1] = 1;
  return out;
}

export function add(out, x, y) {
  for (let i = 0; i < out.length; i++) out[i] = x[i] + y[i];
  return out;
}

export function subtract(out, x, y) {
  for (let i = 0; i < out.length; i++) out[i] = x[i] - y[i];
  return out;
}

export function scale(out, x, k) {
  for (let i = 0; i < out.length; i++) out[i] = k * x[i];
  return out;
}

export function multiply(out, x, y) {
  const a = x[0], b = y[0];
  for (let i = 1; i < out.length; i++) out[i] = b * x[i] + a * y[i];
  out[0] = a * b;
  return out;
}

function unary(out, x, value, slope) {
  for (let i = 1; i < out.length; i++) out[i] = slope * x[i];
  out[0] = value;
  return out;
}

export function exp(out, x) {
  const value = Math.exp(x[0]);
  return unary(out, x, value, value);
}

export function expm1(out, x) {
  return unary(out, x, Math.expm1(x[0]), Math.exp(x[0]));
}

export function log(out, x) {
  return unary(out, x, Math.log(x[0]), 1 / x[0]);
}

export function reciprocal(out, x) {
  const value = 1 / x[0];
  return unary(out, x, value, -value * value);
}

// φ(x) = expm1(x)/x = 1/B(x) (1 at 0) = Σ xⁿ/(n+1)!, and its slope (x·e^x − expm1(x))/x² =
// Σ n·xⁿ⁻¹/(n+1)!: by the series below |x| = 1/2 (the slope's closed form cancels to ε/x² there)
export function expm1x(x) {
  if (Math.abs(x) >= 0.5) return Math.expm1(x) / x;
  let term = 1, sum = 1;
  for (let n = 1; n < 30 && Math.abs(term) > 1e-18; n++) { term *= x / (n + 1); sum += term; }
  return sum;
}
export function expm1xSlope(x) {
  if (Math.abs(x) >= 0.5) return (x * Math.exp(x) - Math.expm1(x)) / (x * x);
  let term = 0.5, sum = 0.5; // n = 1: 1/2!
  for (let n = 2; n < 30 && Math.abs(term) > 1e-18; n++) { term *= (x * n) / ((n - 1) * (n + 1)); sum += term; }
  return sum;
}
export function phi(out, x) {
  return unary(out, x, expm1x(x[0]), expm1xSlope(x[0]));
}

// Marcus–Hush–Chidsey's integral I(λ, x) (kernels/marcus.js), λ = lam in RT; its slope ∂I/∂x the
// kernel's own (checked against mpmath there)
export function mhc(out, x, lam) {
  const { I, dI } = mhcIntegral(lam, x[0]);
  return unary(out, x, I, dI);
}

export function bernoulli(out, x) {
  return unary(out, x, B(x[0]), dB(x[0]));
}

export function bernoulliDerivative(out, x) {
  // B'' is even. Write its tail in exp(-|x|), and avoid cancellation
  // between the two terms of its numerator at the origin.
  const t = Math.abs(x[0]), t2 = t * t;
  let second;
  if (t < 0.25) {
    second = 1 / 6 + t2 * (-1 / 60 + t2 * (1 / 1008 + t2 * (-1 / 21600
      + t2 * (1 / 532224 - t2 * 691 / 9906624000))));
  } else {
    const q = Math.exp(-t), d = -Math.expm1(-t);
    second = q * (t * (1 + q) - 2 * d) / (d * d * d);
  }
  return unary(out, x, dB(x[0]), second);
}
