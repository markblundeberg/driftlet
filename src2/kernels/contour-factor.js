// Sparse Gaussian elimination of an affine pencil on a complex disk.
// A pivot is a quadratic Taylor polynomial plus a circular remainder.
// With real J and M, its initial polynomial is j + i·center·m + radius·m·τ,
// |τ| ≤ 1. The imaginary-axis endpoints have imaginary τ. Keeping the same
// permutation and enclosing every pivot away from zero certifies the phase.
// Row and column adjacency lists share a reusable typed-array entry arena.
// Rows of entries have unique columns and contain [column, j, m, jError, mError].
import { inversePower } from '../border.js';

const EPS = Number.EPSILON;
const inflate = r => r * (1 + 64 * EPS) + 32 * Number.MIN_VALUE;

export const PIVOT_STRIDE = 11;
export const PIVOT_ERROR = 6, PIVOT_SIZE = 7, PIVOT_WIDTH = 10;
const LINEAR = 8, QUADRATIC = 9;

function modulus(re, im) {
  if (im === 0) return Math.abs(re);
  if (re === 0) return Math.abs(im);
  const square = re * re + im * im;
  // A normal squared magnitude needs no rescaling. The enclosure's
  // rounding margin covers the products, sum and square root.
  return square >= 2.2250738585072014e-308 && square < Infinity ? Math.sqrt(square) : Math.hypot(re, im);
}

function measure(a, at, error) {
  a[at + PIVOT_ERROR] = error;
  a[at + PIVOT_SIZE] = modulus(a[at], a[at + 1]);
  const linear = modulus(a[at + 2], a[at + 3]);
  const quadratic = modulus(a[at + 4], a[at + 5]);
  a[at + LINEAR] = linear;
  a[at + QUADRATIC] = quadratic;
  a[at + PIVOT_WIDTH] = linear + quadratic;
}

function subtractProduct(a, target, old, b, c, moving) {
  const bs = b[PIVOT_SIZE], bw = b[PIVOT_WIDTH], be = b[PIVOT_ERROR];
  const cs = a[c + PIVOT_SIZE], cw = a[c + PIVOT_WIDTH], ce = a[c + PIVOT_ERROR];
  const size = bs * cs, cross = bs * cw + bw * cs + bw * cw;
  const cubic = b[LINEAR] * a[c + QUADRATIC] + b[QUADRATIC] * cw;
  const error = inflate(a[old + PIVOT_ERROR] + cubic +
    be * (cs + cw) + (bs + bw) * ce + be * ce +
    64 * EPS * (a[old + PIVOT_SIZE] + a[old + PIVOT_WIDTH] + size + cross));
  a[target] = a[old] - (b[0] * a[c] - b[1] * a[c + 1]);
  a[target + 1] = a[old + 1] - (b[1] * a[c] + b[0] * a[c + 1]);
  if (moving) {
    a[target + 2] = a[old + 2] - (b[0] * a[c + 2] - b[1] * a[c + 3]) - (b[2] * a[c] - b[3] * a[c + 1]);
    a[target + 3] = a[old + 3] - (b[1] * a[c + 2] + b[0] * a[c + 3]) - (b[3] * a[c] + b[2] * a[c + 1]);
    a[target + 4] = a[old + 4] - (b[0] * a[c + 4] - b[1] * a[c + 5]) -
      (b[2] * a[c + 2] - b[3] * a[c + 3]) - (b[4] * a[c] - b[5] * a[c + 1]);
    a[target + 5] = a[old + 5] - (b[1] * a[c + 4] + b[0] * a[c + 5]) -
      (b[3] * a[c + 2] + b[2] * a[c + 3]) - (b[5] * a[c] + b[4] * a[c + 1]);
  } else {
    a.fill(0, target + 2, target + 6);
  }
  measure(a, target, error);
  return Number.isFinite(error);
}

function quotient(out, at, ar, ai, m, c, d, den) {
  const u = ar / m, v = ai / m;
  out[at] = (u * c + v * d) / den;
  out[at + 1] = (v * c - u * d) / den;
}

function divide(q, a, x, y, moving) {
  const m = Math.max(Math.abs(a[y]), Math.abs(a[y + 1]));
  const c = a[y] / m, d = a[y + 1] / m, den = c * c + d * d;
  quotient(q, 0, a[x], a[x + 1], m, c, d, den);
  if (moving) {
    quotient(q, 2,
      a[x + 2] - (q[0] * a[y + 2] - q[1] * a[y + 3]),
      a[x + 3] - (q[1] * a[y + 2] + q[0] * a[y + 3]), m, c, d, den);
    quotient(q, 4,
      a[x + 4] - (q[0] * a[y + 4] - q[1] * a[y + 5]) - (q[2] * a[y + 2] - q[3] * a[y + 3]),
      a[x + 5] - (q[1] * a[y + 4] + q[0] * a[y + 5]) - (q[3] * a[y + 2] + q[2] * a[y + 3]), m, c, d, den);
  } else {
    q.fill(0, 2, 6);
  }
  measure(q, 0, 0);
  // Bound A − QB, including the cubic and quartic terms, then divide by
  // the certified minimum |B|.
  const bs = a[y + PIVOT_SIZE], bw = a[y + PIVOT_WIDTH], be = a[y + PIVOT_ERROR];
  const qs = q[PIVOT_SIZE], qw = q[PIVOT_WIDTH];
  const cubic = q[LINEAR] * a[y + QUADRATIC] + q[QUADRATIC] * bw;
  const remainder = a[x + PIVOT_ERROR] + be * (qs + qw) + cubic +
    96 * EPS * (a[x + PIVOT_SIZE] + a[x + PIVOT_WIDTH] + (qs + qw) * (bs + bw));
  q[PIVOT_ERROR] = inflate(inflate(remainder) / (bs * (1 - 16 * EPS) - bw - be));
}

function pivotLower(a, slot) {
  const at = slot * PIVOT_STRIDE, size = a[at + PIVOT_SIZE];
  const rad = a[at + PIVOT_WIDTH] + a[at + PIVOT_ERROR];
  return rad < 0.85 * size ? size * (1 - 16 * EPS) - rad : 0;
}

function resize(a, length) {
  const next = new a.constructor(length);
  next.set(a);
  return next;
}

export function contourPivots(n) {
  return { order: new Int32Array(n), balls: new Float64Array(n * PIVOT_STRIDE) };
}

export function prepareContourFactor(entries) {
  const n = entries.length, offsets = new Int32Array(n + 1);
  for (let r = 0; r < n; r++) offsets[r + 1] = offsets[r] + entries[r].length;
  const colIndex = new Int32Array(offsets[n]), coefficients = new Float64Array(4 * offsets[n]);
  for (let r = 0; r < n; r++) for (const [j, term] of entries[r].entries()) {
    const i = offsets[r] + j;
    colIndex[i] = term[0];
    for (let k = 0; k < 4; k++) coefficients[4 * i + k] = term[k + 1];
  }

  const rowHead = new Int32Array(n), rowTail = new Int32Array(n), rowLength = new Int32Array(n);
  const columnHead = new Int32Array(n), columnTail = new Int32Array(n);
  const lookup = new Int32Array(n), seen = new Uint32Array(n);
  let capacity = Math.max(8, 2 * offsets[n] + 1), used = 0;
  let row = new Int32Array(capacity), col = new Int32Array(capacity);
  let rowNext = new Int32Array(capacity), rowPrev = new Int32Array(capacity);
  let columnNext = new Int32Array(capacity), columnPrev = new Int32Array(capacity);
  let balls = new Float64Array(capacity * PIVOT_STRIDE);
  const quotientBall = new Float64Array(PIVOT_STRIDE);

  function insert(r, c) {
    const i = ++used;
    if (i === capacity) {
      capacity *= 2;
      row = resize(row, capacity); col = resize(col, capacity);
      rowNext = resize(rowNext, capacity); rowPrev = resize(rowPrev, capacity);
      columnNext = resize(columnNext, capacity); columnPrev = resize(columnPrev, capacity);
      balls = resize(balls, capacity * PIVOT_STRIDE);
    }
    row[i] = r; col[i] = c;
    rowPrev[i] = rowTail[r]; rowNext[i] = 0;
    if (rowTail[r]) rowNext[rowTail[r]] = i;
    else rowHead[r] = i;
    rowTail[r] = i;
    rowLength[r]++;
    columnPrev[i] = columnTail[c]; columnNext[i] = 0;
    if (columnTail[c]) columnNext[columnTail[c]] = i;
    else columnHead[c] = i;
    columnTail[c] = i;
    return i;
  }

  function removeColumn(i) {
    const c = col[i], before = columnPrev[i], after = columnNext[i];
    if (before) columnNext[before] = after;
    else columnHead[c] = after;
    if (after) columnPrev[after] = before;
    else columnTail[c] = before;
  }

  function removeRow(i) {
    const r = row[i], before = rowPrev[i], after = rowNext[i];
    if (before) rowNext[before] = after;
    else rowHead[r] = after;
    if (after) rowPrev[after] = before;
    else rowTail[r] = before;
    rowLength[r]--;
  }

  return function factor(center, radius, order, preferred, out) {
    used = 0;
    rowHead.fill(0); rowTail.fill(0); rowLength.fill(0);
    columnHead.fill(0); columnTail.fill(0); seen.fill(0);
    const centerSize = Math.abs(center), moving = radius > 0;
    let stamp = 0;
    for (let r = 0; r < n; r++) {
      let max = 0;
      for (let j = offsets[r]; j < offsets[r + 1]; j++) {
        const k = 4 * j, a = coefficients[k], m = coefficients[k + 1];
        const ej = coefficients[k + 2], em = coefficients[k + 3];
        if (a === 0 && ej === 0 && (!(centerSize || radius) || m === 0 && em === 0)) continue;
        const im = center * m, linear = m * radius;
        const error = inflate(ej + em * (centerSize + radius) + 16 * EPS * (Math.abs(im) + Math.abs(linear)));
        const at = insert(r, colIndex[j]) * PIVOT_STRIDE;
        balls[at] = a;
        balls[at + 1] = im;
        balls[at + 2] = linear;
        balls.fill(0, at + 3, at + 6);
        measure(balls, at, error);
        max = Math.max(max, balls[at + PIVOT_SIZE], balls[at + PIVOT_WIDTH], error);
      }
      if (!(max > 0 && Number.isFinite(max))) return null;
      // A constant positive power of two preserves the phase. The inflated
      // scaled remainder also covers rounding at the subnormal limit.
      const scale = inversePower(max);
      for (let i = rowHead[r]; i; i = rowNext[i]) {
        const at = i * PIVOT_STRIDE;
        for (let k = 0; k < 6; k++) balls[at + k] *= scale;
        for (let k = PIVOT_SIZE; k < PIVOT_STRIDE; k++) balls[at + k] *= scale;
        balls[at + PIVOT_ERROR] = inflate(balls[at + PIVOT_ERROR] * scale);
      }
    }

    for (let c = 0; c < n; c++) {
      let pivot = 0, diagonal = 0, best = 0;
      if (order) {
        for (let i = columnHead[c]; i; i = columnNext[i]) if (row[i] === order[c]) { pivot = i; break; }
      } else {
        const desired = preferred?.[c];
        for (let i = columnHead[c]; i; i = columnNext[i]) {
          const lower = pivotLower(balls, i);
          if (lower > best) { best = lower; pivot = i; }
          if (row[i] === desired) diagonal = i;
        }
        if (!pivot) return null;
        // Prefer a local row when its pivot is strong enough. Pulling a
        // wide law row through the band spreads its fill.
        let fill = rowLength[row[pivot]];
        for (let i = columnHead[c]; i; i = columnNext[i]) {
          if (rowLength[row[i]] < fill && pivotLower(balls, i) >= 0.25 * best) {
            fill = rowLength[row[i]];
            pivot = i;
          }
        }
        if (diagonal && pivotLower(balls, diagonal) >= 0.25 * best) pivot = diagonal;
      }
      if (!pivot || !pivotLower(balls, pivot)) return null;
      const r = row[pivot], at = pivot * PIVOT_STRIDE;
      out.order[c] = r;
      const begin = c * PIVOT_STRIDE;
      for (let k = 0; k < PIVOT_STRIDE; k++) out.balls[begin + k] = balls[at + k];

      // Keep the pivot row readable while updating the rest of its column.
      for (let i = rowHead[r]; i; i = rowNext[i]) removeColumn(i);
      while (columnHead[c]) {
        const x = columnHead[c], target = row[x];
        removeColumn(x);
        removeRow(x);
        divide(quotientBall, balls, x * PIVOT_STRIDE, at, moving);
        stamp++;
        for (let j = rowHead[target]; j; j = rowNext[j]) {
          const k = col[j];
          seen[k] = stamp;
          lookup[k] = j;
        }
        for (let j = rowHead[r]; j; j = rowNext[j]) {
          if (j === pivot) continue;
          const k = col[j], old = seen[k] === stamp ? lookup[k] : 0;
          const into = old || insert(target, k);
          if (!subtractProduct(balls, into * PIVOT_STRIDE, old * PIVOT_STRIDE, quotientBall, j * PIVOT_STRIDE, moving)) return null;
        }
      }
    }
    return out;
  };
}

// Inspection adapter for tests and comparison with independent elimination.
export function contourFactor(entries, center, radius, order, preferred) {
  const out = prepareContourFactor(entries)(center, radius, order, preferred, contourPivots(entries.length));
  if (!out) return null;
  const pivots = Array.from(out.order, (_, i) => {
    const at = i * PIVOT_STRIDE, a = out.balls;
    return { high: [a[at], a[at + 1]], slope: [a[at + 2], a[at + 3]], curve: [a[at + 4], a[at + 5]],
      error: a[at + PIVOT_ERROR], size: a[at + PIVOT_SIZE], width: a[at + PIVOT_WIDTH] };
  });
  return { order: out.order, pivots };
}
