// Sparse Gaussian elimination of an affine pencil on a complex parameter disk.
// Each entry uses a first-order Taylor polynomial and a circular remainder.
// The linear term carries the common frequency displacement through elimination.
// Enclosing all pivots away from zero gives a continuous argument with a single
// permutation on the disk. The border uses the same elimination as the band.
import { inversePower } from '../border.js';

const EPS = Number.EPSILON;
const inflate = r => r * (1 + 64 * EPS) + 32 * Number.MIN_VALUE;
const abs = z => Math.hypot(z[0], z[1]);
const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1]];
const zero = [0, 0];
const ball = (high, slope, error) => ({ high, slope, error, size: abs(high), width: abs(slope) });

function subtractProduct(a, b, c) {
  const size = b.size * c.size, cross = b.size * c.width + b.width * c.size;
  const high = sub(a?.high ?? zero, mul(b.high, c.high));
  const slope = sub(sub(a?.slope ?? zero, mul(b.high, c.slope)), mul(b.slope, c.high));
  return ball(high, slope, inflate((a?.error ?? 0) + b.width * c.width +
    b.error * (c.size + c.width) + (b.size + b.width) * c.error + b.error * c.error +
    32 * EPS * ((a?.size ?? 0) + (a?.width ?? 0) + size + cross)));
}

function quotient(a, b) {
  const m = Math.max(Math.abs(b[0]), Math.abs(b[1]));
  const c = b[0] / m, d = b[1] / m, u = a[0] / m, v = a[1] / m;
  const den = c * c + d * d;
  return [(u * c + v * d) / den, (v * c - u * d) / den];
}

function divide(a, b) {
  const high = quotient(a.high, b.high);
  const slope = quotient(sub(a.slope, mul(high, b.slope)), b.high);
  const size = abs(high), width = abs(slope);
  const remainder = a.error + b.error * (size + width) + b.width * width +
    64 * EPS * (a.size + a.width + (size + width) * (b.size + b.width));
  return { high, slope, size, width, error: inflate(remainder / (b.size * (1 - 16 * EPS) - b.width - b.error)) };
}

// entries is the row-wise (column, intercept, slope) record of the real
// pencil. The two absolute entry-error bounds travel with each coefficient.
export function contourFactor(entries, center, radius, order, preferred) {
  const n = entries.length, rows = new Array(n);
  const columns = Array.from({ length: n }, () => new Set());
  const pivots = [], chosen = [];
  const centerSize = Math.abs(center);
  for (let r = 0; r < n; r++) {
    const row = rows[r] = new Map();
    let max = 0;
    for (const [c, j, m, ej, em] of entries[r]) {
      if (j === 0 && ej === 0 && (!(centerSize || radius) || m === 0 && em === 0)) continue;
      const ji = center * m, linear = m * radius;
      const error = inflate(ej + em * (centerSize + radius) +
        16 * EPS * (Math.abs(ji) + Math.abs(linear)));
      const a = ball([j, ji], [linear, 0], error);
      row.set(c, a);
      max = Math.max(max, a.size, a.width, error);
      columns[c].add(r);
    }
    if (!(max > 0 && Number.isFinite(max))) return null;
    // A positive power of two is constant across this disk. Any rounding
    // at the subnormal limit is covered by the scaled remainder.
    const scale = inversePower(max);
    for (const a of row.values()) {
      a.high[0] *= scale; a.high[1] *= scale; a.slope[0] *= scale; a.slope[1] *= scale;
      a.size *= scale; a.width *= scale;
      a.error = inflate(a.error * scale);
    }
  }

  for (let c = 0; c < n; c++) {
    let r = order?.[c] ?? -1, best = 0;
    if (!order) {
      for (const k of columns[c]) {
        const value = rows[k].get(c);
        const lower = value.size * (1 - 16 * EPS) - value.width - value.error;
        if (lower > best) { best = lower; r = k; }
      }
      // Prefer a local row to a dense border row when both have a usable
      // pivot. Pulling a law's row through the band spreads its fill.
      let fill = rows[r]?.size ?? Infinity;
      for (const k of columns[c]) {
        if (rows[k].size >= fill) continue;
        const value = rows[k].get(c);
        if (value.size * (1 - 16 * EPS) - value.width - value.error >= 0.25 * best) {
          fill = rows[k].size;
          r = k;
        }
      }
      const diagonal = rows[preferred?.[c]]?.get(c);
      if (diagonal && diagonal.size * (1 - 16 * EPS) - diagonal.width - diagonal.error >= 0.25 * best) r = preferred[c];
    }
    const pivot = rows[r]?.get(c);
    if (!pivot || !(pivot.width + pivot.error < 0.85 * pivot.size)) return null;
    const row = rows[r];
    chosen.push(r);
    pivots.push(pivot);
    for (const k of row.keys()) columns[k].delete(r);
    rows[r] = null;
    for (const k of columns[c]) {
      const target = rows[k], x = target.get(c);
      target.delete(c);
      const f = divide(x, pivot);
      for (const [j, y] of row) {
        if (j === c) continue;
        const value = subtractProduct(target.get(j), f, y);
        if (!Number.isFinite(value.error)) return null;
        target.set(j, value);
        columns[j].add(k);
      }
    }
    columns[c].clear();
  }
  return { order: chosen, pivots };
}
