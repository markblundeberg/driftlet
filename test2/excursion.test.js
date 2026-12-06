// advance's excursion weights by class of reference (src2/excursion.js) give the sweep's numbers, the
// one every reference was measured in before (advance.js, kept here word for word as the reference),
// while their work goes as rows × classes.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { excursions, excursionWork } from '../src2/excursion.js';

// the sweep over every reference, as advance.js had it
function sweep({ n, nT, gauge, potRow, counts, slotOf, termV, potFrom, refFrom, potMostT, potMost }) {
  const nRef = nT + 1, unknownV = (t) => slotOf(t) >= 0;
  const moved = (p, r, t) => Math.abs((p.u[r] + p.uLo[r] - potFrom[r]) - gauge[r] * (termV(p, t) - refFrom[t]));
  return {
    to(p) {
      for (let r = 0; r < n; r++) {
        if (!potRow[r]) continue;
        let least = Infinity;
        for (let t = 0; t < nRef; t++) {
          const k = r * nRef + t;
          if (!(t < nT && unknownV(t) && slotOf(t) === r)) potMostT[k] = Math.max(potMostT[k], moved(p, r, t));
          if (counts[t]) least = Math.min(least, potMostT[k]);
        }
        potMost[r] = least;
      }
    },
    mostWith(r, b) {
      let least = Infinity;
      for (let t = 0; t < nRef; t++) if (counts[t]) least = Math.min(least, Math.max(potMostT[r * nRef + t], moved(b, r, t)));
      return least;
    },
  };
}

// a seeded generator (mulberry32)
function rng(seed) {
  let a = seed >>> 0;
  return () => { a = (a + 0x6d2b79f5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}

function same(a, b, what) {
  assert.equal(a.length, b.length, what);
  for (let k = 0; k < a.length; k++) if (!Object.is(a[k], b[k])) assert.fail(`${what}: [${k}] ${a[k]} against the sweep's ${b[k]}`);
}

test('the excursion by class of reference is the sweep\'s, to the bit: classes that part, a current-held terminal\'s own row, a carried set', () => {
  for (let seed = 1; seed <= 12; seed++) {
    const R = rng(seed), n = 40, nT = 7, nRef = nT + 1;
    const pick = (list) => list[Math.floor(R() * list.length)];
    const gauge = Float64Array.from({ length: n }, () => pick([0, 1, -1, 2, -3, 0.5]));
    const potRow = Uint8Array.from({ length: n }, () => (R() < 0.85 ? 1 : 0));
    // terminals 0–3 held at voltages (0, 1 and 3 at one, 2 parting from them; 0 not counted, so its class's
    // first member isn't), 4 behind a source (its V an unknown on slot 9, counted), 5 a held current (slot
    // 17, not counted), 6 held, counted on odd seeds, its motion 0's from another start
    const slots = [-1, -1, -1, -1, 9, 17, -1], slotOf = (t) => slots[t];
    const counts = Uint8Array.from([0, 1, 1, 1, 1, 0, seed % 2, 1 - (seed % 2)]);
    const termV = (p, t) => (t === nT ? 0 : slotOf(t) >= 0 ? p.u[slotOf(t)] + p.uLo[slotOf(t)] : p.V[t]);
    const sample = (k) => {
      const u = Float64Array.from({ length: n }, () => (R() - 0.5) * 4), uLo = Float64Array.from({ length: n }, () => (R() - 0.5) * 1e-16);
      const common = k < 3 ? 0 : (R() - 0.5) * 0.2;
      // (2 parts at the sample 4 + seed % 3; 1 at 8, by a −0 against 3's +0 first and then for real; 6
      // follows 0 with its own offset: the same motion from another start)
      const V = Float64Array.from([common, k === 6 ? -0 : k >= 8 ? common + 0.01 * k : common, k >= 4 + (seed % 3) ? R() : common, common, 0, 0, common + 7]);
      if (k === 6) V[0] = V[3] = 0;
      return { u, uLo, V };
    };
    const start = sample(0);
    const make = (carried, potFrom, refFrom, most) => {
      const a = { n, nT, gauge, potRow, counts, slotOf, termV, potFrom, refFrom, potMostT: Float64Array.from(most), potMost: new Float64Array(n) };
      const b = { ...a, potMostT: Float64Array.from(most), potMost: new Float64Array(n) };
      return { mine: excursions({ ...a, carried }), mineArgs: a, ref: sweep(b), refArgs: b };
    };
    const potFrom = Float64Array.from({ length: n }, (_, r) => start.u[r] + start.uLo[r]);
    const refFrom = Float64Array.from({ length: nRef }, (_, t) => termV(start, t));
    let pair = make(false, potFrom, refFrom, new Float64Array(n * nRef));
    for (let k = 0; k < 14; k++) {
      // (a carried set halfway: a new tracker from the first one's columns, as the next call starts from them)
      if (k === 7) pair = make(true, potFrom, refFrom, pair.mine.columnsOut());
      const p = k === 0 ? start : sample(k);
      pair.mine.to(p); pair.ref.to(p);
      same(pair.mineArgs.potMost, pair.refArgs.potMost, `seed ${seed}, sample ${k}: potMost`);
      const b = sample(k + 100);
      pair.mine.prepare(b);
      for (let r = 0; r < n; r++) assert.ok(Object.is(pair.mine.mostWith(r, b), pair.ref.mostWith(r, b)), `seed ${seed}, sample ${k}: mostWith(${r})`);
      // (every column written out at the carry and the end only: between them, a split's new class has
      // only the column it was given)
      if (k === 6 || k === 13) same(Float64Array.from(pair.mine.columnsOut()), pair.refArgs.potMostT, `seed ${seed}, sample ${k}: every column`);
    }
  }
});

test('the excursion\'s work goes as rows × classes: fifty ports held at one voltage are one class', () => {
  const n = 200, nT = 50, nRef = nT + 1;
  const args = {
    n, nT, gauge: new Float64Array(n).fill(1), potRow: new Uint8Array(n).fill(1), counts: new Uint8Array(nRef).fill(1).fill(0, nT),
    slotOf: () => -1, termV: (p, t) => (t === nT ? 0 : p.V[t]), potFrom: new Float64Array(n), refFrom: new Float64Array(nRef),
    potMostT: new Float64Array(n * nRef), potMost: new Float64Array(n), carried: false,
  };
  const x = excursions(args), p = { u: Float64Array.from({ length: n }, (_, r) => r), uLo: new Float64Array(n), V: new Float64Array(nT) };
  const w0 = excursionWork.moved;
  x.to(p);
  x.prepare(p);
  for (let r = 0; r < n; r++) x.mostWith(r, p);
  assert.equal(excursionWork.moved - w0, 2 * n, 'one motion a row for the sample and one for the trial');
  // (two classes once one port's voltage parts)
  p.V[3] = 0.1;
  const w1 = excursionWork.moved;
  x.to(p);
  assert.equal(excursionWork.moved - w1, 2 * n, 'two classes');
});

import { chargeWorst, chargeRowsOf } from '../src2/advance.js';
test('Milne\'s charge floor over the Gauss and neutrality rows, its unweighted sum made once, is the sweep\'s', () => {
  // (advance.js chargeNoise's sweep, word for word: every row per terminal, its kind read at each)
  const sweep = (nT, rowKind, lambdaOf, cs, os, F, a, b) => {
    let worst = 0;
    for (let t = 0; t < nT; t++) {
      const lam = lambdaOf(t);
      let v = 0;
      for (let r = 0; r < rowKind.length; r++) {
        if (rowKind[r] !== 'gauss' && rowKind[r] !== 'neutrality') continue;
        const w = lam ? Math.abs(lam[r]) : 1;
        if (w) v += w * (16 * Number.EPSILON * (a * (cs[r] + os[r]) + 2 * b * os[r]) + 2 * (a + b) * Math.abs(F[r]));
      }
      worst = Math.max(worst, v);
    }
    return worst;
  };
  for (let seed = 1; seed <= 20; seed++) {
    const R = rng(seed), n = 60, nT = 1 + (seed % 6);
    const rowKind = Array.from({ length: n }, () => ['gauss', 'neutrality', 'balance', 'terminal', 'algebraic'][Math.floor(R() * 5)]);
    const vec = (s) => Float64Array.from({ length: n }, () => (R() - 0.3) * s);
    const cs = vec(1), os = vec(1), F = vec(1e-14);
    // (some terminals read, their λ with zeros; the rest unweighted, their sum one for all)
    const lams = Array.from({ length: nT }, () => (R() < 0.4 ? Float64Array.from({ length: n }, () => (R() < 0.3 ? 0 : R() - 0.5)) : null));
    const lambdaOf = (t) => lams[t], a = 1.5, b = 0.5;
    assert.ok(Object.is(chargeWorst(nT, chargeRowsOf({ rowKind }), lambdaOf, cs, os, F, a, b), sweep(nT, rowKind, lambdaOf, cs, os, F, a, b)), `seed ${seed}`);
  }
});
