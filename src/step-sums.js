// What a run adds up, judged step by step: each terminal's charge, ∫I dt, and the work done at them all, ∫ΣV·I dt.
//
// CONTRACT
//
// A step books a current's charge as its formula does a store's: h·I = a·ΔQ − b·ΔQ₋₁, a = (1 + 2q)/(1 + q), b = q²/(1 + q),
// q = h/h₋₁ (BE's q = 0: h·I at the step's end), so that a terminal whose current is all storage passes exactly its change of
// charge. For a current that stores nothing (a resistor's) the two solves that judge a step agree to the last digit whatever its
// length, and BE's h·I is first order: one step up a ramp books twice its charge. So the sums are judged themselves, on every
// step that has no history to be judged by (the first after a start, a jump or a corner) and, for the work, on those after it: V·I
// is quadratic on a ramp where I is linear, which BDF2 books exactly.
//
// - halves(h, q, q1, coarse, mid, fine, rest, floor): the gap between the step's sums and its two half steps', in units of what is
//   allowed: rtol of what the run has added up of late (mem: each leg's |sum|, halved at each corner, so that a corner's allowance
//   doesn't grow with the corners behind it), of MORE·h at the step's own rate, and, where the rate grows, of the rest of the
//   segment if it goes on so (a ramp from 0 has nothing behind it to be small beside).
// - smooth(h, h1, h2, x, rest, floor): the work's gap to its quadratic predictor (advance.js milneEstimate's, for ΔP), in units of
//   SMOOTH·rtol of the step's share, h times the rate now and its mean of late.
// At a tight rtol the sums are held to no less than CHARGE and WORK: a current read as a large charge's change is known to its
// rounding over h, so a step can't be had as short as the sums of a ramp would ask at 1e-6 (test/advance-opening.test.js).
// Both return the largest ratio; the sums are in A/m²·s and W/m²·s, the rates x = [I per terminal, ΣV·I].
const MORE = 10, SMOOTH = 10, CHARGE = 1e-5, WORK = 1e-3, SMOOTH_WORK = 1e-4;

export function stepSums(nT, rtol, carried = null) {
  const n = nT + 1, last = new Float64Array(n), before = new Float64Array(n), mem = new Float64Array(n);
  let known = 0, span = 0, rate = NaN;
  if (carried?.last?.length === n && carried.before?.length === n && carried.mem?.length === n && Number.isFinite(carried.span)) {
    last.set(carried.last); before.set(carried.before); mem.set(carried.mem); ({ known, span, rate } = carried);
  }
  const booked = (h, q, x, prev) => (h * x + ((q * q) / (1 + q)) * prev) / ((1 + 2 * q) / (1 + q));
  const share = (k, h, x, grows, rest) => Math.max(rtol, k === nT ? SMOOTH_WORK : CHARGE) * SMOOTH * (h * (Math.abs(x) + (span > 0 ? mem[k] / span : 0)) + (grows ? (Math.abs(x) * rest) / 10 : 0));
  return {
    halves(h, q, q1, coarse, mid, fine, rest, floor) {
      let worst = 0;
      for (let k = 0; k < n; k++) {
        const prev = q > 0 ? (known > 0 ? last[k] : (h * coarse[k]) / q) : 0;
        const first = booked(h / 2, q1, mid[k], prev), second = booked(h / 2, q > 0 ? 1 : 0, fine[k], first), gap = Math.abs(booked(h, q, coarse[k], prev) - first - second), size = Math.abs(fine[k]);
        const grows = size >= Math.abs(mid[k]), own = q > 0 ? share(k, h, fine[k], grows, rest) : Math.max(rtol, k === nT ? WORK : CHARGE) * (mem[k] + size * MORE * h + (grows ? (size + (Math.abs(fine[k] - mid[k]) * rest) / h) * rest : 0));
        worst = Math.max(worst, gap / (own + floor[k] || Number.MIN_VALUE));
      }
      return worst;
    },
    smooth(h, h1, h2, x, rest, floor) {
      if (known < 2) return 0;
      const H = h + h1, l1 = -(h * (H + h2)) / (h1 * h2), l0 = (h * H) / ((h1 + h2) * h2), k = nT;
      const gap = Math.abs(booked(h, h / h1, x[k], last[k]) + l1 * last[k] + l0 * (last[k] + before[k]));
      return gap / (share(k, h, x[k], Math.abs(x[k]) >= Math.abs(rate), rest) + floor[k] || Number.MIN_VALUE);
    },
    took(h, q, x) {
      for (let k = 0; k < n; k++) {
        const sum = booked(h, q, x[k], known > 0 ? last[k] : q > 0 ? (h * x[k]) / q : 0);
        before[k] = last[k]; last[k] = sum; mem[k] += Math.abs(sum);
      }
      known = Math.min(2, known + 1); span += h; rate = x[nT];
    },
    // (a corner of the drive, or a jump of it: the steps begin again)
    corner() { known = 0; rate = NaN; span /= 2; for (let k = 0; k < n; k++) mem[k] /= 2; },
    out: () => ({ last: Float64Array.from(last), before: Float64Array.from(before), mem: Float64Array.from(mem), known, span, rate }),
  };
}
