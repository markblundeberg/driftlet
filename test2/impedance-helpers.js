// Shared by the impedance tests: steady states, second routes (two steady solves, the dissipation
// sum, Macdonald's blocking cell, a Kramers–Kronig transform, a step response), complex helpers.
import assert from 'node:assert/strict';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { evaluate, workspace } from '../src2/assemble.js';
import { impedance } from '../src2/impedance.js';
import { FARADAY as F, GAS_CONSTANT as R, EPS0 } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';

export { F, R, EPS0 };

export function steady(def, controls) {
  const model = compile(def), result = solve(model, null, controls);
  assert.ok(result.ok, result.reason);
  return { model, state: result.state };
}

// Z and Y, asserted converged at every frequency
export function Z(model, state, omegas, options = {}) {
  const r = impedance(model, state, { omegas, ...options });
  assert.ok(r.points !== undefined, r.reason);
  for (const [q, p] of r.points.entries()) assert.ok(p.ok, `ω = ${omegas[q]}: ${p.reason}`);
  return r;
}

// dI/dV at one terminal by two steady solves V ± dV (the other held): a second route, through
// Newton and the readback, for the DC limit
export function dIdV(model, state, side, dV = 1e-6) {
  const V0 = state.controls.V[side];
  const at = (v) => {
    const s = solve(model, state, { V: { ...state.controls.V, [side]: V0 + v } });
    assert.ok(s.ok, s.reason);
    return solution(model, s.state).terminals[side].current;
  };
  return (at(dV) - at(-dV)) / (2 * dV);
}

// complex arithmetic on [re, im]
export const c = {
  add: (a, b) => [a[0] + b[0], a[1] + b[1]],
  sub: (a, b) => [a[0] - b[0], a[1] - b[1]],
  mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]],
  div: (a, b) => {
    const m = b[0] * b[0] + b[1] * b[1];
    return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m];
  },
  // (the principal root, stable: the smaller part as y/(2·the larger), never √((r − x)/2), which
  // cancels to 0 for 1 + 1e-19i and dropped Macdonald's −3λ/L·R_b at low ω)
  sqrt: ([x, y]) => {
    const r = Math.hypot(x, y);
    if (x >= 0) { const a = Math.sqrt((r + x) / 2); return a === 0 ? [0, 0] : [a, y / (2 * a)]; }
    const b = (y < 0 ? -1 : 1) * Math.sqrt((r - x) / 2);
    return [y / (2 * b), b];
  },
  tanh: ([x, y]) => {
    if (x > 20) return [1, 0];
    const d = Math.cosh(2 * x) + Math.cos(2 * y);
    return [Math.sinh(2 * x) / d, Math.sin(2 * y) / d];
  },
  coth: (z) => c.div([1, 0], c.tanh(z)),
  abs: ([x, y]) => Math.hypot(x, y),
};

// Linear PNP of a symmetric binary salt with equal D between blocking walls a gap L apart, each
// behind a Stern capacitance C_S (Macdonald 1953, as test/impedance.test.js writes it, with the
// two Stern layers in series): Z = 2d/(εDk²) + 2 tanh(kd)/(iωελ²k³) + 2/(iωC_S), d = L/2,
// k² = (1 + iωλ²/D)/λ².
export function macdonald({ w, eps, D, c0, L, Cs, T = 298.15 }) {
  const lam = Math.sqrt((eps * R * T) / (2 * F * F * c0)), d = L / 2;
  const k = c.div(c.sqrt([1, (w * lam * lam) / D]), [lam, 0]), k2 = c.mul(k, k), k3 = c.mul(k2, k);
  const z = c.add(c.div([2 * d, 0], c.mul([eps * D, 0], k2)), c.mul(c.div([2, 0], c.mul([0, w * eps * lam * lam], k3)), c.tanh(c.mul(k, [d, 0]))));
  return Cs ? c.add(z, [0, -2 / (w * Cs)]) : z;
}

// Σ over the passive species channels of Re(conj(δA)·δr)·(its cross-section), with each channel's own term, for one
// column's response (x + xLo, the pins from index `pins`): (F²/RT) times it is Re Y at a steady
// state (the small signal's energy balance), and at equilibrium each term is g·|δA|² ≥ 0.
export function dissipation(model, ws, x, xLo, pins) {
  const L = model.layout;
  const lin = (inp) => {
    let re = 0, im = 0;
    inp.form.slots.forEach((s, j) => { re += inp.form.weights[j] * (x.re[s] + xLo.re[s]); im += inp.form.weights[j] * (x.im[s] + xLo.im[s]); });
    for (const [t, w] of inp.drive) { re += w * (x.re[pins + t] + xLo.re[pins + t]); im += w * (x.im[pins + t] + xLo.im[pins + t]); }
    return [re, im];
  };
  let total = 0, least = Infinity;
  for (const ch of L.channels) {
    if (!(ch.carries === 'species' && ch.law && ch.passive)) continue;
    let rr = 0, ri = 0;
    ch.inputs.forEach((inp, k) => { const [a, b] = lin(inp); rr += ws.slopes[ch.offset + k] * a; ri += ws.slopes[ch.offset + k] * b; });
    // (times the cross-section its per-area rate acts through: 1 planar)
    const [ar, ai] = lin(ch.A), term = (ar * rr + ai * ri) * (ch.scale ?? 1);
    total += term;
    least = Math.min(least, term);
  }
  return { total, least };
}
export const stateWorkspace = (model, state) => evaluate(model, state.u, state.uLo, state.driveSample, workspace(model));

// Kramers–Kronig on a log grid: Im χ(ω) from Re χ, χ causal with e^{iωt} (Im χ(ω) =
// (2ω/π)·P∫₀^∞ (Re χ(x) − Re χ(ω))/(x² − ω²) dx, the subtraction making the integrand regular),
// trapezoid in ln x, with Re χ taken constant below the grid and above it (its two end values).
export function kkImag(omega, re, q) {
  const w = omega[q], f = re[q], m = omega.length;
  const g = (k) => {
    const x = omega[k];
    if (k === q) {
      // the removable point: (Re χ)'(ω)·x/(2ω)·…, by the neighbours' slope in x, times x dx/du
      const k0 = Math.max(0, q - 1), k1 = Math.min(m - 1, q + 1);
      return ((re[k1] - re[k0]) / (omega[k1] - omega[k0])) / (2 * w) * x;
    }
    return ((re[k] - f) / (x * x - w * w)) * x;
  };
  let sum = 0;
  for (let k = 0; k + 1 < m; k++) sum += 0.5 * (g(k) + g(k + 1)) * Math.log(omega[k + 1] / omega[k]);
  // the tails, Re χ constant there: ∫₀^a dx/(x² − ω²) = ln((ω − a)/(ω + a))/(2ω) for a < ω, and
  // ∫_b^∞ dx/(x² − ω²) = ln((b + ω)/(b − ω))/(2ω) for b > ω
  const a = omega[0], b = omega[m - 1];
  sum += (re[0] - f) * Math.log((w - a) / (w + a)) / (2 * w);
  sum += (re[m - 1] - f) * Math.log((b + w) / (b - w)) / (2 * w);
  return ((2 * w) / Math.PI) * sum;
}

// ∫ i(t)·e^{−iωt} dt over samples [[t, i], …], exact for i linear between samples (Filon): on each
// interval, with midpoint t_m and half width a, ∫ (i_m + s·u)·e^{−iω(t_m + u)} du over |u| ≤ a is
// e^{−iωt_m}·(i_m·2a·sinc(ωa) − 2i·s·(sin ωa − ωa·cos ωa)/ω²), the last by its series for small ωa.
export function transform(samples, w) {
  let re = 0, im = 0;
  for (let k = 0; k + 1 < samples.length; k++) {
    const [t0, i0] = samples[k], [t1, i1] = samples[k + 1];
    const a = (t1 - t0) / 2, tm = (t0 + t1) / 2, im_ = (i0 + i1) / 2, s = (i1 - i0) / (t1 - t0), x = w * a;
    const sinc = Math.abs(x) < 1e-4 ? 1 - (x * x) / 6 : Math.sin(x) / x;
    const odd = Math.abs(x) < 1e-2 ? 2 * a * a * a * w * (1 / 3 - (x * x) / 30) : (2 * (Math.sin(x) - x * Math.cos(x))) / (w * w);
    // e^{−iωt_m}·(P − i·Q), P = i_m·2a·sinc, Q = s·odd
    const P = im_ * 2 * a * sinc, Q = s * odd, cr = Math.cos(w * tm), ci = -Math.sin(w * tm);
    re += cr * P + ci * Q;
    im += ci * P - cr * Q;
  }
  return [re, im];
}

// a reversible Na⁺ electrode behind a Stern layer, facing a blocking plate: its held box's amounts
// move with its plate's φ̂, so its supply has a real iω·δSR (at a bulk or pinned contact η and φ̂
// slide together and the held box stores nothing new)
export const sternElectrode = (V = 0) => {
  const d = fx.salt({ V });
  return { ...d, contacts: { ...d.contacts, left: { V: 0, terminal: 'Na+', species: { 'Na+': 'equilibrium' }, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 } } };
};
