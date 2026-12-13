// The growing modes of a device one of whose terminals is driven behind a resistance or at a current, counted
// from what that terminal sees (Nyquist's criterion):
//
//   nyquistCount(model, p, ws, cache, { errorAt, storage, budget, maxExchanges })
//     → { unstable: number | null, terminal, behind (a resistance, not a current), reason?, centers?, radius?, work? }, or null
//     where no terminal is driven so. For a native device whose store is convex (storageInertia). centers: the frequencies
//     solved at, up to radius, rad/s; work: Σ m³ of its forms' pivot blocks
//
// Hold the terminal's V̂ at the state's own value. Where the dissipation form is positive definite on what is
// left (storage-inertia.js), every mode of the held device decays, those the terminal can't see among them.
// Then the driven device's growing modes are the zeros in Re s > 0 of F(s), the current (over F) the source
// must supply per unit of δV̂ e^{st}: 1/R + Y(s), or Y(s) at a held current, Y the held device's admittance at
// the terminal. Nothing cancels, F having no pole there, and F's turning along the imaginary axis counts its
// zeros. docs/internals.md, "Counting behind a resistance", has the argument; in brief:
//
//   between frequencies: with x and w the right and left responses at iω (δV̂ = 1 in each), F(i(ω + δ)) lies
//     within δ²·‖Mx‖·‖Mᵀw‖ of F + iδ·wᵀMx, the norms dual to the held device's dissipation, so one solve
//     speaks for a whole interval;
//   at infinity: where the Hermitian part of e^{−iθ}(J + iΩM) is positive definite, δV̂ free, it stays so for
//     every s with Re s ≥ 0 and Im s ≥ Ω, and turns into that of J + ΩtanθM: F has no zero outside the rectangle
//     [0, Ωtanθ] × [−Ω, Ω], and its argument there is the principal one;
//   rounding: |F| must exceed ten times what the pencil's coefficients, the solves and the state's distance
//     from its root move it by, to first order (stability-error.js), or nothing is said.
//
// null, with a reason, wherever one of these can't be shown.
import { accretiveForm, dissipationForms } from './storage-inertia.js';
import { compileOperator } from './operator.js';
import { vector } from './kernels/arnoldi.js';

const BARS = 10;        // |F| in error bars, as a mode's rate
const SLACK = 0.85;     // the share of |F| the enclosure may use
// the tail's turns: the widest first, which needs the least frequency, and less where the drift of carriers that store
// little outweighs their dissipation beside it; two tries each
const THETAS = [Math.PI / 4, 0.1, 0.01];
const AGAIN = 4;        // the frequency's growth between the forms made for it

export function nyquistCount(model, p, ws, cache, options) {
  const L = model.layout;
  const slots = [...L.terminalSlot].filter((s) => s >= 0);
  let first = null;
  for (const ts of slots) {
    const t = L.terminalSlot.indexOf(ts), about = { terminal: model.terminals[t].name, behind: model.terminals[t].drive === 'R' };
    let r;
    try { r = { ...about, ...countAt(model, p, ws, cache, ts, options) }; } catch (error) { r = { ...about, unstable: null, reason: error.message }; }
    if (r.unstable !== null) return r;
    first ??= r;
  }
  return first;
}

function countAt(model, p, ws, cache, ts, { errorAt, budget, maxExchanges }) {
  const L = model.layout, n = L.n, t = L.terminalSlot.indexOf(ts), size = p.plan.size;
  const fail = (reason, stats) => ({ unstable: null, reason, ...stats });
  if (L.kind.includes('velocity')) return fail("a mixture's velocity is in its dissipation, which this count doesn't cover");
  if (p.laws.some((law) => law.w.some(([s, weight]) => weight !== 0 && s === model.facts.ns + t) || law.row === ts)) return fail("the terminal's own charge is conserved");
  const forms = dissipationForms(model, ws, cache, p.laws, { pin: [ts] });
  const held = accretiveForm(forms);
  if (!held.ok) return fail(`with it held at its voltage the device isn't shown to settle by itself: its dissipation form ${held.reason ? `didn't conclude (${held.reason})` : `has ${held.nonpositive} direction${held.nonpositive > 1 ? 's' : ''} not positive beyond rounding${forms.gates ? `, a gate's state having no share in it` : ''}`}`);
  const stores = (r) => L.rowKind[r] === 'balance' || L.rowKind[r] === 'terminal';
  cache.rawStoragePlan ??= compileOperator({ sizes: L.sizes, border: L.border, M: L.stencils.M }).storage();
  const raw = cache.rawStoragePlan.bind({ M: ws.coefM });
  const unit = (slot) => { const v = vector(size, true); v.re[slot] = 1; return v; };
  const rhs = unit(ts), zero = () => vector(size, true), head = (v) => ({ re: v.re.subarray(0, n), im: v.im.subarray(0, n) });
  const x = zero(), xl = zero(), w = zero(), wl = zero(), Mx = zero(), Mw = zero(), r = zero();
  const squared = (form, f) => form.norm2((s) => f.re[s]) + form.norm2((s) => f.im[s]);
  const stats = { centers: 0, radius: 0, work: held.work };

  // the responses at iω, δV̂ = 1 in each, and F there with its slope and its bound over an interval
  function center(omega) {
    // (one attempt, as the state's radius takes: where DC is singular, a reverse diode at its current, more only cost)
    const op = p.plan.bind({ ...p.values, b: omega === 0 ? 0 : [0, omega] }).factor({ probe: true, maxExchanges });
    op.solve(rhs, x, { lo: xl });
    op.solveT(rhs, w, { lo: wl });
    const a = x.re[ts], b = x.im[ts], d = a * a + b * b, F = { re: a / d, im: -b / d };
    scaled(x, xl, F); scaled(w, wl, F);
    // (what each solve left undone, weighed by the other's: to first order, its share of F)
    let left = 0, right = 0;
    op.apply(x, r, xl); r.re[ts] -= F.re; r.im[ts] -= F.im;
    for (let i = 0; i < size; i++) right += Math.hypot(r.re[i], r.im[i]) * Math.hypot(w.re[i], w.im[i]);
    op.applyT(w, r, wl); r.re[ts] -= F.re; r.im[ts] -= F.im;
    for (let i = 0; i < size; i++) left += Math.hypot(r.re[i], r.im[i]) * Math.hypot(x.re[i], x.im[i]);
    const e = errorAt({ re: 0, im: omega, x, xl, w, wl, overlap: 1, error: Math.max(left, right) });
    p.storage.apply(x, Mx, xl);
    let sr = 0, si = 0;
    for (let i = 0; i < size; i++) { sr += w.re[i] * Mx.re[i] - w.im[i] * Mx.im[i]; si += w.re[i] * Mx.im[i] + w.im[i] * Mx.re[i]; }
    raw.apply(head(x), head(Mx), head(xl));
    for (let i = 0; i < n; i++) if (!stores(i)) Mx.re[i] = Mx.im[i] = 0;
    p.storage.applyT(w, Mw, wl);
    return { F, size: Math.hypot(F.re, F.im), error: e.iteration + e.coefficients + e.state, slope: { re: -si, im: sr },
      bend: Math.sqrt(squared(held, Mx)) * Math.sqrt(squared(held, Mw)) };
  }

  // how far ahead the enclosure excludes zero: the largest h with SLACK·|F + δ·slope| > δ²·bend + the bars on [0, h]
  function reach({ F, slope, bend, error }) {
    const s2 = slope.re * slope.re + slope.im * slope.im, turn = s2 > 0 ? Math.max(0, -(F.re * slope.re + F.im * slope.im) / s2) : 0;
    const clear = (h) => { const d = Math.min(h, turn); return SLACK * Math.hypot(F.re + d * slope.re, F.im + d * slope.im) - h * h * bend - BARS * error; };
    if (!(clear(0) > 0)) return 0;
    let hi = Math.sqrt(SLACK * Math.hypot(F.re, F.im) / bend);
    if (!(hi < Infinity)) hi = Number.MAX_VALUE;
    if (clear(hi) >= 0) return hi;
    let lo = 0;
    for (let k = 0; k < 40; k++) { const mid = (lo + hi) / 2; if (clear(mid) >= 0) lo = mid; else hi = mid; }
    return lo;
  }

  // whether F has no zero with Re s ≥ 0 past iω (the head): e^{−iθ}F is at least what the turned form is on
  // δV̂ = 1, which is its value at the response less a quarter of the dual norm squared of its slope there.
  // (the form only grows with the frequency, so one made at a lower one, at its own turn, bounds the norm from above)
  let form = null, theta = THETAS[0], tryAt = 0, misses = 0;
  function settled(omega, { F, error }) {
    const value = Math.cos(theta) * F.re + Math.sin(theta) * F.im;
    if (!(value * SLACK > BARS * error)) return false;
    if (omega >= tryAt) {
      const next = accretiveForm(forms, { theta, omega });
      stats.work += next.work ?? 0;
      if (next.ok) form = next;
      else if (!form) theta = THETAS[Math.min(++misses >> 1, THETAS.length - 1)];
      tryAt = AGAIN * omega;
    }
    if (!form) return false;
    const y = vector(n, true), f = vector(n, true);
    for (let i = 0; i < n; i++) if (stores(i)) { y.re[i] = x.re[i]; y.im[i] = -x.im[i]; }
    for (const [k, weight] of forms.unfold.get(ts) ?? []) y.re[k] -= weight;
    cache.inertiaPlan.bind({ J: ws.coefJ, M: ws.coefM, a: 1, b: [0, omega] }).applyT(y, f);
    return SLACK * value > form.norm2((s, part) => (part ? -f.im[s] : f.re[s])) / 4 + BARS * error;
  }

  let omega = 0, turned = 0, before = null;
  const last = 1e4 * Math.max(p.fastest, 1);
  for (;;) {
    if (omega > last) return fail(`no frequency up to ${omega.toExponential(3)} rad/s was shown to have nothing growing past it`, stats);
    if (stats.centers >= budget) return fail(`its budget of ${budget} frequencies ended at ${omega.toExponential(3)} rad/s`, stats);
    let c;
    try { c = center(omega); } catch (error) { return fail(`the response at ${omega.toExponential(3)} rad/s: ${error.message}`, stats); }
    stats.centers++;
    stats.radius = omega;
    if (!(c.error < Infinity)) return fail("the state's distance from its root isn't bounded", stats);
    const h = reach(c);
    if (!(h > 0 && omega + h > omega)) return fail(`at ${omega.toExponential(3)} rad/s the response is within its error of a mode on the axis`, { ...stats, margin: c.size / c.error });
    if (before) turned += angle(before, c.F);
    if (omega > 0 && settled(omega, c)) {
      const count = (Math.atan2(c.F.im, c.F.re) - turned) / Math.PI;
      const whole = Math.round(count);
      if (!(Math.abs(count - whole) < 1e-6) || whole < 0) return fail(`the response's turning, ${count.toFixed(4)} half-turns, isn't a count`, stats);
      return { unstable: whole || 0, ...stats };
    }
    // (no farther at once than the device's slowest rate, then tenfold: the tail may start well short of the reach, and
    // far past it what conducts is lost to rounding beside iωM)
    const next = Math.min(omega + h, Number.isFinite(p.slowest) ? Math.max(p.slowest, 10 * omega) : Infinity), d = next - omega;
    before = { re: c.F.re + d * c.slope.re, im: c.F.im + d * c.slope.im };
    turned += angle(c.F, before);
    omega = next;
  }
}

const angle = (a, b) => Math.atan2(a.re * b.im - a.im * b.re, a.re * b.re + a.im * b.im);

// v·(c.re + i·c.im), both words
function scaled(v, lo, c) {
  for (let i = 0; i < v.re.length; i++) for (const q of [v, lo]) {
    const a = q.re[i], b = q.im[i];
    q.re[i] = a * c.re - b * c.im;
    q.im[i] = a * c.im + b * c.re;
  }
}
