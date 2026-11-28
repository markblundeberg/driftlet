import { test } from 'node:test';
import assert from 'node:assert/strict';
import { BlockTridiagonal, ComplexBlockTridiagonal } from '../src2/kernels/blockTridiagonal.js';

// Small seeded PRNG (mulberry32) so failures are reproducible.
function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296 - 0.5;
  };
}

// Fill a random, block-diagonally dominant system; return the RHS.
function randomSystem(sys, rand) {
  const { n, m } = sys;
  const mm = m * m;
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < mm; k++) {
      if (i > 0) sys.A[i * mm + k] = rand();
      if (i < n - 1) sys.C[i * mm + k] = rand();
      sys.B[i * mm + k] = rand();
    }
    for (let r = 0; r < m; r++) sys.B[i * mm + r * m + r] += 2 * m + 1;
  }
  return Float64Array.from({ length: n * m }, rand);
}

// Dense reference: expand to a full matrix and solve by Gaussian elimination with pivoting.
function denseSolve(sys, d) {
  const { n, m, A, B, C } = sys;
  const N = n * m, mm = m * m;
  const M = Array.from({ length: N }, () => new Float64Array(N + 1));
  for (let i = 0; i < n; i++) {
    for (let r = 0; r < m; r++) {
      const row = M[i * m + r];
      for (let c = 0; c < m; c++) {
        row[i * m + c] = B[i * mm + r * m + c];
        if (i > 0) row[(i - 1) * m + c] = A[i * mm + r * m + c];
        if (i < n - 1) row[(i + 1) * m + c] = C[i * mm + r * m + c];
      }
      row[N] = d[i * m + r];
    }
  }
  for (let k = 0; k < N; k++) {
    let p = k;
    for (let r = k + 1; r < N; r++) if (Math.abs(M[r][k]) > Math.abs(M[p][k])) p = r;
    [M[k], M[p]] = [M[p], M[k]];
    for (let r = k + 1; r < N; r++) {
      const f = M[r][k] / M[k][k];
      for (let c = k; c <= N; c++) M[r][c] -= f * M[k][c];
    }
  }
  const x = new Float64Array(N);
  for (let r = N - 1; r >= 0; r--) {
    let s = M[r][N];
    for (let c = r + 1; c < N; c++) s -= M[r][c] * x[c];
    x[r] = s / M[r][r];
  }
  return x;
}

const maxAbsDiff = (a, b) => a.reduce((mx, v, k) => Math.max(mx, Math.abs(v - b[k])), 0);

test('matches a dense solve for many sizes', () => {
  const rand = rng(1);
  for (const n of [1, 2, 3, 7, 40]) {
    for (const m of [1, 2, 3, 5, 8]) {
      const sys = new BlockTridiagonal({}, n, m);
      const d = randomSystem(sys, rand);
      sys.factor();
      const x = sys.solve(d);
      const ref = denseSolve(sys, d);
      assert.ok(maxAbsDiff(x, ref) < 1e-12, `n=${n} m=${m}: ${maxAbsDiff(x, ref)}`);
      const resid = maxAbsDiff(sys.multiply(x), d);
      assert.ok(resid < 1e-12, `n=${n} m=${m} residual ${resid}`);
    }
  }
});

test('handles zero diagonal entries by pivoting within blocks', () => {
  // Permute the rows within every block row of a well-posed system. The solution is
  // unchanged, but the diagonal blocks now have zeros (or tiny values) on their diagonals.
  const rand = rng(2);
  const n = 20, m = 5, mm = m * m;
  const sys = new BlockTridiagonal({}, n, m);
  const d = randomSystem(sys, rand);
  const ref = denseSolve(sys, d);
  const perm = [3, 0, 4, 1, 2];
  for (const M of [sys.A, sys.B, sys.C]) {
    for (let i = 0; i < n; i++) {
      const blk = M.slice(i * mm, (i + 1) * mm);
      for (let r = 0; r < m; r++) for (let c = 0; c < m; c++) M[i * mm + r * m + c] = blk[perm[r] * m + c];
    }
  }
  const dp = new Float64Array(d.length);
  for (let i = 0; i < n; i++) for (let r = 0; r < m; r++) dp[i * m + r] = d[i * m + perm[r]];
  // Make some diagonal entries exactly zero.
  for (let i = 0; i < n; i++) sys.B[i * mm] = 0;
  const ref2 = denseSolve(sys, dp);
  sys.factor();
  const x = sys.solve(dp);
  assert.ok(maxAbsDiff(x, ref2) < 1e-11);
  assert.ok(maxAbsDiff(sys.multiply(x), dp) < 1e-11);
  assert.ok(ref.length === x.length);
});

test('solve may overwrite its right-hand side in place', () => {
  const rand = rng(3);
  const sys = new BlockTridiagonal({}, 10, 3);
  const d = randomSystem(sys, rand);
  sys.factor();
  const ref = sys.solve(d);
  const buf = Float64Array.from(d);
  sys.solve(buf, buf);
  assert.ok(maxAbsDiff(buf, ref) === 0);
});

test('refactoring after clear() and reassembly gives fresh results', () => {
  const rand = rng(4);
  const sys = new BlockTridiagonal({}, 8, 4);
  randomSystem(sys, rand);
  sys.factor();
  sys.clear();
  assert.equal(sys.factored, false);
  const d = randomSystem(sys, rand);
  sys.factor();
  assert.ok(maxAbsDiff(sys.solve(d), denseSolve(sys, d)) < 1e-12);
});

test('reports an exactly singular diagonal block', () => {
  const sys = new BlockTridiagonal({}, 3, 2);
  sys.B.set([1, 0, 0, 1], 0);
  sys.B.set([1, 2, 2, 4], 4); // singular
  sys.B.set([1, 0, 0, 1], 8);
  assert.throws(() => sys.factor(), /block 1 is singular/);
  assert.throws(() => sys.solve(new Float64Array(6)), /factor\(\) before solve/);
});

test('tracks the smallest pivot ratio as a conditioning hint', () => {
  const sys = new BlockTridiagonal({}, 2, 2);
  sys.B.set([1, 0, 0, 1e-9], 0);
  sys.B.set([1, 0, 0, 1], 4);
  sys.factor();
  assert.ok(Math.abs(sys.minPivotRatio - 1e-9) < 1e-24);
});

test('rejects bad sizes', () => {
  assert.throws(() => new BlockTridiagonal({}, 0, 2), RangeError);
  assert.throws(() => new BlockTridiagonal({}, 3, 1.5), RangeError);
});

test('complex solver: residual of random systems, including zero diagonal entries', () => {
  const rand = rng(7);
  for (const [n, m] of [[1, 1], [5, 3], [40, 7]]) {
    const sys = new ComplexBlockTridiagonal({}, n, m);
    const mm = m * m;
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < mm; k++) {
        for (const X of ['A', 'B', 'C']) {
          if ((X === 'A' && i === 0) || (X === 'C' && i === n - 1)) continue;
          sys[X + 'r'][i * mm + k] = rand();
          sys[X + 'i'][i * mm + k] = rand();
        }
      }
      for (let r = 0; r < m; r++) {
        sys.Br[i * mm + r * m + r] += 2 * m + 1;
        if (m > 1 && r === 0) sys.Br[i * mm] = sys.Bi[i * mm] = 0; // needs pivoting
      }
    }
    const br = Float64Array.from({ length: n * m }, rand), bi = Float64Array.from({ length: n * m }, rand);
    const xr = new Float64Array(n * m), xi = new Float64Array(n * m);
    sys.factor();
    sys.solve(br, bi, xr, xi);
    let worst = 0;
    for (let i = 0; i < n; i++) {
      for (let r = 0; r < m; r++) {
        let sr = 0, si = 0;
        for (const [X, j] of [['A', i - 1], ['B', i], ['C', i + 1]]) {
          if (j < 0 || j >= n) continue;
          for (let c = 0; c < m; c++) {
            const ar = sys[X + 'r'][i * mm + r * m + c], ai = sys[X + 'i'][i * mm + r * m + c];
            sr += ar * xr[j * m + c] - ai * xi[j * m + c];
            si += ar * xi[j * m + c] + ai * xr[j * m + c];
          }
        }
        worst = Math.max(worst, Math.abs(sr - br[i * m + r]), Math.abs(si - bi[i * m + r]));
      }
    }
    assert.ok(worst < 1e-12, `n=${n} m=${m}: residual ${worst}`);
  }
});

// Dense expansion of a system with per-node block sizes.
function dense(sys) {
  const { n, sizes, offA, offB, offC, offX, size } = sys;
  const D = Array.from({ length: size }, () => new Float64Array(size));
  for (let i = 0; i < n; i++) {
    const m = sizes[i];
    for (let r = 0; r < m; r++) {
      const row = D[offX[i] + r];
      for (let c = 0; c < m; c++) row[offX[i] + c] = sys.B[offB[i] + r * m + c];
      if (i > 0) for (let c = 0; c < sizes[i - 1]; c++) row[offX[i - 1] + c] = sys.A[offA[i] + r * sizes[i - 1] + c];
      if (i < n - 1) for (let c = 0; c < sizes[i + 1]; c++) row[offX[i + 1] + c] = sys.C[offC[i] + r * sizes[i + 1] + c];
    }
  }
  return D;
}

test('per-node block sizes (including empty blocks) match a dense solve', () => {
  const rand = rng(11);
  for (const sizes of [[3, 1, 2, 4, 1], [2, 0, 3, 3, 0, 1], [1], [0, 2], [5, 5, 5], Array.from({ length: 30 }, (_, k) => 1 + ((k * 7) % 4))]) {
    const sys = new BlockTridiagonal({}, sizes.length, sizes);
    for (const X of ['A', 'B', 'C']) for (let k = 0; k < sys[X].length; k++) sys[X][k] = rand();
    for (let i = 0; i < sizes.length; i++) for (let r = 0; r < sizes[i]; r++) sys.B[sys.offB[i] + r * sizes[i] + r] += 2 * Math.max(...sizes) + 3;
    const d = Float64Array.from({ length: sys.size }, rand);
    const D = dense(sys);
    sys.factor();
    const x = sys.solve(d);
    const Dx = D.map((row) => row.reduce((s, v, c) => s + v * x[c], 0));
    assert.ok(maxAbsDiff(Dx, d) < 1e-12, `${sizes}: residual ${maxAbsDiff(Dx, d)}`);
    assert.ok(maxAbsDiff(sys.multiply(x), d) < 1e-12);
  }
  // A uniform size keeps the uniform layout.
  const u = new BlockTridiagonal({}, 4, 3), v = new BlockTridiagonal({}, 4, [3, 3, 3, 3]);
  assert.deepEqual([u.m, v.m, u.A.length, v.A.length, u.offB[2], v.offC[3]], [3, null, 36, 36, 18, 27]);
  assert.throws(() => new BlockTridiagonal({}, 2, [1]), RangeError);
});

test('complex solver with per-node block sizes', () => {
  const rand = rng(12);
  const sizes = [2, 0, 3, 1, 4, 2];
  const sys = new ComplexBlockTridiagonal({}, sizes.length, sizes);
  for (const X of ['Ar', 'Ai', 'Br', 'Bi', 'Cr', 'Ci']) for (let k = 0; k < sys[X].length; k++) sys[X][k] = rand();
  for (let i = 0; i < sizes.length; i++) for (let r = 0; r < sizes[i]; r++) sys.Br[sys.offB[i] + r * sizes[i] + r] += 10;
  const br = Float64Array.from({ length: sys.size }, rand), bi = Float64Array.from({ length: sys.size }, rand);
  const xr = new Float64Array(sys.size), xi = new Float64Array(sys.size);
  sys.factor();
  sys.solve(br, bi, xr, xi);
  // Re and Im parts of (A x) through the real dense expansions of each part.
  const part = (key) => dense({ ...sys, A: sys['A' + key], B: sys['B' + key], C: sys['C' + key] });
  const R = part('r'), I = part('i');
  const mul = (D, x) => D.map((row) => row.reduce((s, v, c) => s + v * x[c], 0));
  const re = mul(R, xr).map((v, k) => v - mul(I, xi)[k]), im = mul(R, xi).map((v, k) => v + mul(I, xr)[k]);
  assert.ok(maxAbsDiff(re, br) < 1e-12 && maxAbsDiff(im, bi) < 1e-12);
});

test('cancellation: digits lost forming the pivots, through a weakly held stiff chain', () => {
  // A chain of conductances g held at its ends by G: the last pivot is g − g²/(g + G) ≈ G,
  // formed from terms of order g, so about log₁₀(g/G) digits are lost.
  for (const [g, G] of [[1, 1], [1e8, 1], [1e12, 1]]) {
    const n = 20, sys = new BlockTridiagonal({}, n, 1);
    for (let i = 0; i < n; i++) {
      sys.B[i] = (i > 0 ? g : 0) + (i < n - 1 ? g : 0) + (i === 0 || i === n - 1 ? G : 0);
      if (i > 0) sys.A[i] = -g;
      if (i < n - 1) sys.C[i] = -g;
    }
    sys.factor();
    const { digits, block } = sys.cancellation();
    assert.ok(Math.abs(digits - Math.log10((2 * g) / G)) < 0.5 || g === G, `g/G = ${g / G}: ${digits}`);
    if (g > G) assert.equal(block, n - 1);
  }
});

// The block solver itself: a chain whose first block is singular alone (its second unknown held
// only through the next block, as a closed region's level is held only through the face beyond
// it), the whole system regular. Eliminated from the left, the pivot is perturbed and the solve
// is off; with bothWays it's done from the right, to round-off.
test('BlockTridiagonal factorises from the right where the left leaves a pivot of round-off', () => {
  const sizes = [2, 3, 1, 2];
  const build = (bothWays) => {
    const sys = new BlockTridiagonal({}, sizes.length, sizes);
    sys.staticPivots = true;
    sys.bothWays = bothWays;
    let seed = 7;
    const rand = () => ((seed = (seed * 16807) % 2147483647) / 2147483647) - 0.5;
    for (let i = 0; i < sys.n; i++) {
      const m = sizes[i], mp = i > 0 ? sizes[i - 1] : m, mn = i < sys.n - 1 ? sizes[i + 1] : m;
      for (let k = 0; k < m * mp; k++) if (i > 0) sys.A[sys.offA[i] + k] = rand();
      for (let k = 0; k < m * mn; k++) if (i < sys.n - 1) sys.C[sys.offC[i] + k] = rand();
      for (let k = 0; k < m * m; k++) sys.B[sys.offB[i] + k] = rand();
      for (let r = 0; r < m; r++) sys.B[sys.offB[i] + r * m + r] += 3 * m;
    }
    // Block 0: its second unknown in no row of its own block, nor its second row in any column.
    sys.B.fill(0, sys.offB[0] + 1, sys.offB[0] + 4);
    sys.B[sys.offB[0]] = 5;
    return sys;
  };
  const x = Float64Array.from({ length: 8 }, (_, k) => k + 1);
  const ref = build(false), b = ref.multiply(x);
  const err = (sys) => {
    sys.factor();
    const y = sys.solve(b);
    return Math.max(...y.map((v, k) => Math.abs(v - x[k])));
  };
  const one = build(false), two = build(true);
  const e1 = err(one), e2 = err(two);
  assert.equal(one.fromRight, false);
  assert.equal(two.fromRight, true);
  assert.ok(one.perturbedPivots > 0 && e1 > 1e-3, `from the left alone: error ${e1}`);
  assert.ok(e2 < 1e-12, `both ways: error ${e2}`);
  assert.equal(two.perturbedPivots, 0);
  assert.ok(two.minPivotRatio > 1e-6);
  // and the cancellation it reports is the kept factorisation's
  assert.ok(two.cancellation().digits < 6);
});

function lcg(seed) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 2147483648 - 1;
  };
}
test('BlockTridiagonal.solveT matches Mᵀ x = b for non-uniform blocks (both left and right sweeps)', () => {
  const sizes = [2, 3, 1, 2];
  const rand = lcg(0x123456);
  for (const forceRight of [false, true]) {
    const bt = new BlockTridiagonal({}, sizes.length, sizes);
    bt.bothWays = forceRight;
    const N = bt.size;
    const M = Array.from({ length: N }, () => new Float64Array(N));
    for (let i = 0; i < sizes.length; i++) {
      const m = sizes[i];
      if (i > 0) {
        const mp = sizes[i - 1];
        for (let r = 0; r < m; r++) for (let c = 0; c < mp; c++) {
          const v = rand() * 0.4;
          bt.A[bt.offA[i] + r * mp + c] = v;
          M[bt.offX[i] + r][bt.offX[i - 1] + c] = v;
        }
      }
      for (let r = 0; r < m; r++) for (let c = 0; c < m; c++) {
        // With forceRight, block 0's second unknown is in no row of its own block, nor its
        // second row in any column: singular alone, held through block 1, so the left sweep
        // loses that column and bothWays keeps the factorisation from the right.
        const v = forceRight && i === 0 && (r === 1 || c === 1) ? 0 : (r === c ? 3 : 0) + rand() * 0.4;
        bt.B[bt.offB[i] + r * m + c] = v;
        M[bt.offX[i] + r][bt.offX[i] + c] = v;
      }
      if (i < sizes.length - 1) {
        const mn = sizes[i + 1];
        for (let r = 0; r < m; r++) for (let c = 0; c < mn; c++) {
          const v = rand() * 0.4;
          bt.C[bt.offC[i] + r * mn + c] = v;
          M[bt.offX[i] + r][bt.offX[i + 1] + c] = v;
        }
      }
    }
    bt.factor();
    assert.equal(bt.fromRight, forceRight);
    const b = Float64Array.from({ length: N }, () => rand());
    const x = bt.solveT(b);
    let maxErr = 0;
    for (let c = 0; c < N; c++) {
      let acc = 0;
      for (let r = 0; r < N; r++) acc += M[r][c] * x[r];
      maxErr = Math.max(maxErr, Math.abs(acc - b[c]));
    }
    assert.ok(maxErr < 1e-11, `solveT residual ${maxErr} (fromRight=${bt.fromRight})`);
  }
});

test('ComplexBlockTridiagonal.solveT and solveH match Mᵀ x = b and Mᴴ x = b', () => {
  const sizes = [2, 3, 1, 2];
  const rand = lcg(0x654321);
  const cbt = new ComplexBlockTridiagonal({}, sizes.length, sizes);
  const N = cbt.size;
  const Mr = Array.from({ length: N }, () => new Float64Array(N));
  const Mi = Array.from({ length: N }, () => new Float64Array(N));
  for (let i = 0; i < sizes.length; i++) {
    const m = sizes[i];
    if (i > 0) {
      const mp = sizes[i - 1];
      for (let r = 0; r < m; r++) for (let c = 0; c < mp; c++) {
        const vr = rand() * 0.3, vi = rand() * 0.3;
        cbt.Ar[cbt.offA[i] + r * mp + c] = vr;
        cbt.Ai[cbt.offA[i] + r * mp + c] = vi;
        Mr[cbt.offX[i] + r][cbt.offX[i - 1] + c] = vr;
        Mi[cbt.offX[i] + r][cbt.offX[i - 1] + c] = vi;
      }
    }
    for (let r = 0; r < m; r++) for (let c = 0; c < m; c++) {
      const vr = (r === c ? 3 : 0) + rand() * 0.3, vi = (r === c ? 1.5 : 0) + rand() * 0.3;
      cbt.Br[cbt.offB[i] + r * m + c] = vr;
      cbt.Bi[cbt.offB[i] + r * m + c] = vi;
      Mr[cbt.offX[i] + r][cbt.offX[i] + c] = vr;
      Mi[cbt.offX[i] + r][cbt.offX[i] + c] = vi;
    }
    if (i < sizes.length - 1) {
      const mn = sizes[i + 1];
      for (let r = 0; r < m; r++) for (let c = 0; c < mn; c++) {
        const vr = rand() * 0.3, vi = rand() * 0.3;
        cbt.Cr[cbt.offC[i] + r * mn + c] = vr;
        cbt.Ci[cbt.offC[i] + r * mn + c] = vi;
        Mr[cbt.offX[i] + r][cbt.offX[i + 1] + c] = vr;
        Mi[cbt.offX[i] + r][cbt.offX[i + 1] + c] = vi;
      }
    }
  }
  cbt.factor();
  const br = Float64Array.from({ length: N }, () => rand());
  const bi = Float64Array.from({ length: N }, () => rand());

  const [xtr, xti] = cbt.solveT(br, bi);
  let errT = 0;
  for (let c = 0; c < N; c++) {
    let ar = 0, ai = 0;
    for (let r = 0; r < N; r++) {
      ar += Mr[r][c] * xtr[r] - Mi[r][c] * xti[r];
      ai += Mr[r][c] * xti[r] + Mi[r][c] * xtr[r];
    }
    errT = Math.max(errT, Math.hypot(ar - br[c], ai - bi[c]));
  }
  assert.ok(errT < 1e-13, `solveT residual ${errT}`);

  const [xhr, xhi] = cbt.solveH(br, bi);
  let errH = 0;
  for (let c = 0; c < N; c++) {
    let ar = 0, ai = 0;
    for (let r = 0; r < N; r++) {
      // Mᴴ_{c,r} = conj(M_{r,c}) = Mr[r][c] - i Mi[r][c]
      ar += Mr[r][c] * xhr[r] + Mi[r][c] * xhi[r];
      ai += Mr[r][c] * xhi[r] - Mi[r][c] * xhr[r];
    }
    errH = Math.max(errH, Math.hypot(ar - br[c], ai - bi[c]));
  }
  assert.ok(errH < 1e-13, `solveH residual ${errH}`);
});

// A floating chain of width-1 blocks: every pivot is its whole block, so the in-block pivot ratio
// reads 1 throughout, while the last pivot is the rounding of g − g (all digits lost).
function chain(sys, g, leak) {
  const n = sys.n;
  for (let i = 0; i < n; i++) {
    sys.B[i] = (i > 0 ? g(i) : 0) + (i < n - 1 ? g(i + 1) : 0) + leak(i);
    if (i > 0) sys.A[i] = -g(i);
    if (i < n - 1) sys.C[i] = -g(i + 1);
  }
}
const uneven = i => 0.1 * (1 + 0.37 * Math.sin(i));

test('digits lost are measured in every factorisation, where the in-block pivot ratio is blind', () => {
  const floating = new BlockTridiagonal({}, 9, 1);
  chain(floating, uneven, () => 0);
  floating.factor();
  assert.equal(floating.minPivotRatio, 1);
  assert.ok(floating.digitsLost >= 15, `floating: ${floating.digitsLost}`);
  assert.equal(floating.worstBlock, 8);
  assert.equal(floating.worstColumn, 0);
  assert.ok(floating.lostColumns >= 1);
  assert.deepEqual(floating.cancellation(), { digits: floating.digitsLost, block: 8 });
  // held: a leak of 1e-3 of the conductances keeps all but about three digits
  const held = new BlockTridiagonal({}, 9, 1);
  chain(held, uneven, () => 1e-4);
  held.factor();
  assert.ok(held.digitsLost > 2 && held.digitsLost < 4.5, `held: ${held.digitsLost}`);
  assert.equal(held.lostColumns, 0);
});

test('bothWays: a column lost to rounding in a width-1 chain factorises the mirror image instead', () => {
  // A regular chain whose block 5, eliminated from the left, cancels to 2ε of its terms (b₅ set
  // to a₅·c₄/W₄ as the sweep computes it, times 1 + 2ε): all its digits lost. From the right that
  // block subtracts its other neighbour, and nothing cancels. The kept factorisation is the mirror
  // image's own, so solve and solveT agree bit for bit with the mirrored system solved from the left.
  const n = 12, rand = rng(31), a = [], b = [], c = [];
  for (let i = 0; i < n; i++) {
    a.push(0.5 + rand());
    b.push(3 + rand());
    c.push(0.5 + rand());
  }
  let w = b[0];
  for (let i = 1; i < 5; i++) w = b[i] - a[i] * (c[i - 1] / w);
  b[5] = a[5] * (c[4] / w) * (1 + 2 * Number.EPSILON);
  const fill = (sys, flip) => {
    for (let i = 0; i < n; i++) {
      const j = flip ? n - 1 - i : i;
      sys.B[j] = b[i];
      if (i > 0) (flip ? sys.C : sys.A)[j] = a[i];
      if (i < n - 1) (flip ? sys.A : sys.C)[j] = c[i];
    }
  };
  const sys = new BlockTridiagonal({}, n, 1), left = new BlockTridiagonal({}, n, 1), mirror = new BlockTridiagonal({}, n, 1);
  fill(sys, false);
  fill(left, false);
  fill(mirror, true);
  sys.bothWays = true;
  sys.factor();
  left.factor();
  mirror.factor();
  assert.ok(left.lostColumns > 0 && left.digitsLost >= 15, `left: ${left.digitsLost}`);
  assert.equal(left.worstBlock, 5);
  assert.equal(sys.fromRight, true);
  assert.equal(sys.lostColumns, 0);
  assert.ok(sys.digitsLost < 3, `kept: ${sys.digitsLost}`);
  const rhs = Float64Array.from({ length: n }, (_, k) => Math.sin(3 * k + 1));
  const flip = v => Float64Array.from(v).reverse();
  for (const method of ['solve', 'solveT']) {
    const x = sys[method](rhs), y = mirror[method](flip(rhs));
    assert.deepEqual(Array.from(x), Array.from(flip(y)), method);
  }
});

test('complex factorisation: digits lost, pivot ratio, and Smith division at extreme scales', () => {
  const sys = new ComplexBlockTridiagonal({}, 9, 1);
  for (let i = 0; i < 9; i++) {
    const g = uneven(i), h = uneven(i + 1);
    sys.Br[i] = (i > 0 ? g : 0) + (i < 8 ? h : 0);
    sys.Bi[i] = 0.5 * sys.Br[i];
    if (i > 0) { sys.Ar[i] = -g; sys.Ai[i] = -0.5 * g; }
    if (i < 8) { sys.Cr[i] = -h; sys.Ci[i] = -0.5 * h; }
  }
  sys.factor();
  assert.equal(sys.minPivotRatio, 1);
  assert.ok(sys.digitsLost >= 15, `complex floating: ${sys.digitsLost}`);
  assert.equal(sys.worstBlock, 8);
  // [[s(2+i)]] x = s(1+i): x = 0.6 + 0.2i, where |d|² would overflow or underflow
  for (const scale of [1, 1e-170, 1e160]) {
    const one = new ComplexBlockTridiagonal({}, 1, 1);
    one.Br[0] = 2 * scale;
    one.Bi[0] = scale;
    one.factor();
    const xr = new Float64Array(1), xi = new Float64Array(1);
    one.solve(Float64Array.of(scale), Float64Array.of(scale), xr, xi);
    assert.ok(Math.abs(xr[0] - 0.6) < 1e-15 && Math.abs(xi[0] - 0.2) < 1e-15, `scale ${scale}: ${xr[0]} + ${xi[0]}i`);
    const [tr, ti] = one.solveT(Float64Array.of(scale), Float64Array.of(scale));
    assert.ok(Math.abs(tr[0] - 0.6) < 1e-15 && Math.abs(ti[0] - 0.2) < 1e-15, `scale ${scale}, T`);
  }
  // a 2 × 2 block at the same scales: the elimination below its first pivot takes 1/d too
  for (const scale of [1e-170, 1e160]) {
    const two = new ComplexBlockTridiagonal({}, 1, 2);
    two.Br.set([2 * scale, scale, scale, 3 * scale]);
    two.Bi.set([scale, 0, 0, 0]);
    two.factor();
    // [[2+i, 1], [1, 3]] x = (3 + i, 4): x = (1, 1)
    const xr = new Float64Array(2), xi = new Float64Array(2);
    two.solve(Float64Array.of(3 * scale, 4 * scale), Float64Array.of(scale, 0), xr, xi);
    assert.ok(Math.abs(xr[0] - 1) < 1e-15 && Math.abs(xr[1] - 1) < 1e-15 && Math.abs(xi[0]) < 1e-15 && Math.abs(xi[1]) < 1e-15, `2 × 2 at ${scale}: ${xr} ${xi}`);
  }
});

test('storage views and the magnitudes B was formed from', () => {
  const sizes = [2, 1, 2], L = { A: new Float64Array(2 * 2 + 1 * 2 + 2 * 1), B: new Float64Array(4 + 1 + 4), C: new Float64Array(2 * 1 + 1 * 2 + 2 * 2) };
  const sys = new BlockTridiagonal({}, 3, sizes, L);
  assert.equal(sys.B, L.B);
  assert.throws(() => new BlockTridiagonal({}, 3, sizes, { ...L, B: new Float64Array(3) }), /storage.B/);
  L.B.set([4, 1, 1, 5, 6, 3, 0, 1, 4]);
  L.A.set([0, 0, 0, 0, 1, 1, 0.5, 0.5]);
  L.C.set([1, 0.5, 0.5, 1, 0, 0, 0, 0]);
  sys.factor();
  const x = Float64Array.of(1, -2, 3, 0.5, 2), b = sys.multiply(x);
  assert.ok(maxAbsDiff(sys.solve(b), x) < 1e-14);
  // one block formed elsewhere by a subtraction that cancelled: its entry 1, from terms of 1e12
  const one = new BlockTridiagonal({}, 1, 1);
  one.B[0] = 1;
  one.factor();
  assert.equal(one.digitsLost, 0);
  one.Bmag = Float64Array.of(1e12);
  one.factor();
  assert.ok(Math.abs(one.digitsLost - 12) < 1e-12);
});

test('a pivot of exactly zero has lost every digit, whatever formed it', () => {
  // [[1, 0], [0, 0]]: the second pivot is 0 against magnitudes of 0 (an unknown in no term)
  const sys = new BlockTridiagonal({}, 1, 2);
  sys.B.set([1, 0, 0, 0]);
  sys.staticPivots = true;
  sys.factor();
  assert.equal(sys.digitsLost, Infinity);
  assert.deepEqual([sys.worstBlock, sys.worstColumn, sys.perturbedPivots], [0, 1, 1]);
});

test('a multiplier carries the cancellation of its numerator into the pivots after it', () => {
  // a floating chain's last diagonal, cancelled to 1e-16 of the 2 it was formed from, beside an
  // auxiliary row −3·x + u: partial pivoting takes the auxiliary row, the rounding becomes the
  // multiplier, and the next pivot (1e-16/3) is that rounding again, all its digits lost
  const sys = new BlockTridiagonal({}, 1, 2);
  sys.B.set([1e-16, 0, -3, 1]);
  sys.Bmag = Float64Array.of(2, 0, 3, 1);
  sys.factor();
  assert.ok(sys.digitsLost > 15.9 && sys.digitsLost < 16.5, `${sys.digitsLost}`);
  assert.deepEqual([sys.worstBlock, sys.worstColumn], [0, 1]);
  const complex = new ComplexBlockTridiagonal({}, 1, 2);
  complex.Br.set([1e-16, 0, -3, 1]);
  complex.Bmag = Float64Array.of(2, 0, 3, 1);
  complex.factor();
  assert.ok(complex.digitsLost > 15.9, `complex: ${complex.digitsLost}`);
});
