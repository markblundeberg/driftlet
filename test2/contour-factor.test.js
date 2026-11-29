import test from 'node:test';
import assert from 'node:assert/strict';
import { contourFactor } from '../src2/kernels/contour-factor.js';

const multiply = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c];
const subtract = ([a, b], [c, d]) => [a - c, b - d];
function quotient([a, b], [c, d]) {
  const norm = c * c + d * d;
  return [(a * c + b * d) / norm, (b * c - a * d) / norm];
}

test('the pivot Taylor models contain dense elimination over the parameter disk', () => {
  // The review's independent dense pivot check. Eliminate at each sample
  // in the certified order and recover the fixed positive row scales
  // from the unperturbed center, before comparing with each Taylor model.
  let seed = 987654321;
  const random = () => {
    seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5;
    return (seed >>> 0) / 4294967296;
  };
  let checks = 0;
  for (let trial = 0; trial < 320; trial++) {
    const n = 3 + Math.floor(random() * 6);
    const J = Array.from({ length: n }, () => Array.from({ length: n }, () => random() < 0.6 ? 2 * random() - 1 : 0));
    const M = Array.from({ length: n }, () => Array.from({ length: n }, () => random() < 0.5 ? 2 * random() - 1 : 0));
    for (let i = 0; i < n; i++) { J[i][i] += 2; M[i][i] += 1; }
    const entries = J.map((row, r) => row.map((j, c) => [c, j, M[r][c], 0, 0]).filter(([, j, m]) => j !== 0 || m !== 0));
    const center = 3 * random(), radius = 10 ** (-3 + 2.7 * random());
    const result = contourFactor(entries, center, radius);
    if (!result) continue;
    const scales = new Float64Array(n);
    for (let sample = 0; sample < 12; sample++) {
      const rho = sample === 0 ? 0 : sample < 6 ? 1 : Math.sqrt(random());
      const theta = 2 * Math.PI * random(), tau = [rho * Math.cos(theta), rho * Math.sin(theta)];
      const A = J.map((row, r) => row.map((j, c) => [j + M[r][c] * radius * tau[0], M[r][c] * (center + radius * tau[1])]));
      for (let c = 0; c < n; c++) {
        const row = A[result.order[c]], pivot = row[c], e = result.pivots[c];
        if (!sample) scales[c] = 2 ** Math.round(Math.log2(e.size / Math.hypot(...pivot)));
        const linear = multiply(e.slope, tau), quadratic = multiply(e.curve, multiply(tau, tau));
        const actual = pivot.map(x => x * scales[c]);
        const expected = e.high.map((x, i) => x + linear[i] + quadratic[i]);
        const miss = Math.hypot(...subtract(actual, expected));
        assert.ok(miss <= e.error + 1e-10 * e.size, `trial ${trial}, sample ${sample}, pivot ${c}: ${miss} > ${e.error}`);
        checks++;
        for (let k = c + 1; k < n; k++) {
          const other = A[result.order[k]], factor = quotient(other[c], pivot);
          for (let j = c; j < n; j++) other[j] = subtract(other[j], multiply(factor, row[j]));
        }
      }
    }
  }
  assert.ok(checks > 15_000, `only ${checks} verified pivots`);
});

test('the pivot enclosures include uncertainty in both affine coefficients', () => {
  const result = contourFactor([[[0, 1, 2, 0.01, 0.02]]], 1, 0.1);
  assert.ok(result);
  // Row scaling is 1/2. At the top of the disk choose the adverse
  // perturbations of the real intercept and the imaginary slope.
  assert.ok(result.pivots[0].error >= 0.5 * Math.hypot(0.01, 1.1 * 0.02));
});
