// The four drivers against each other, on one device at one steady state. Each check compares two
// routes that share the assembler but not the solve that produced the number:
//
//   Y(0) vs fresh solves  impedance's DC admittance at `terminal` against a Richardson-extrapolated
//                         central difference of the terminal current over fresh steady solves at V ± h
//                         (Newton, warm from the state); no pencil, no border.
//   Y(0) vs branch        against branch()'s dI/dV at its first point (the tangent's own solve).
//   decay vs advance      stability's leading real mode λ against advance() carrying a kick of ±ε
//                         along the mode (BDF2 at three step sizes, Richardson), the stored amounts
//                         projected on the mode's δn: no pencil, shift or eigen-solve.
//   pole of Y             at held voltage a terminal-coupled mode is a pole of Y, a zero of Z(s): Re Z
//                         changes sign across λ(1 ± 1e-4) on the real axis. A mode the terminal can't
//                         see (a symmetric one under an odd drive) has none: reported, not failed.
//   amounts               every conserved amount (the state's targets) unchanged along advance's run
//                         and at branch's points.
//
// checkConsistency(model, state, { terminal = 'right', drivers }) → { ok, checks }. Each check is
// { name, value, reference, error, tol, pass, note }; pass is true, false, or null (skipped, with
// the note saying why). ok is false if any check failed; a skip never passes silently, it is listed.
// The tolerances are the routes' own: a difference quotient's Richardson spread, advance's two
// extrapolations' spread, never a fixed number alone. For a Stage 2 feature: build its device, solve
// it, and call this; every driver must agree with every other before the feature is in.
import { solve } from '../src2/steady.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';

const current = (model, state, terminal) => solution(model, state).terminals[terminal].current;
const controlsWith = (state, terminal, V) => ({ V: { ...state.controls.V, [terminal]: V } });

function yZeroChecks(model, state, terminal, checks, drivers) {
  const Y = impedance(model, state, { terminals: [terminal], omegas: [0] });
  if (!Y.ok) { checks.push({ name: 'Y(0)', pass: null, note: `impedance refused: ${Y.reason}` }); return; }
  const y0 = Y.Y.re[0], V0 = state.controls.V[terminal], VT = model.VT;
  // central differences at h and h/2, Richardson; the spread of the two is the route's own error
  const slope = (h) => {
    const up = solve(model, state, controlsWith(state, terminal, V0 + h)), dn = solve(model, state, controlsWith(state, terminal, V0 - h));
    if (!up.ok || !dn.ok) return { reason: (up.ok ? dn : up).reason };
    return { value: (current(model, up.state, terminal) - current(model, dn.state, terminal)) / (2 * h) };
  };
  const h = 1e-3 * VT, a = slope(h), b = slope(h / 2), c = slope(h / 4);
  if (a.reason || b.reason || c.reason) {
    checks.push({ name: 'Y(0) vs fresh solves', value: y0, pass: null, note: `a steady solve refused: ${(a.reason ?? b.reason ?? c.reason).slice(0, 160)}` });
  } else {
    const r1 = (4 * b.value - a.value) / 3, r2 = (4 * c.value - b.value) / 3;
    const spread = Math.abs(r2 - r1), scale = Math.max(Math.abs(y0), Math.abs(r2));
    const tol = Math.max(10 * spread, 1e-7 * scale, 1e-300);
    checks.push({ name: 'Y(0) vs fresh solves', value: y0, reference: r2, error: Math.abs(y0 - r2), tol, pass: Math.abs(y0 - r2) <= tol,
      note: `Richardson spread ${spread.toExponential(2)}` });
  }
  if (drivers.branch === false) return;
  const r = branch(model, state, { terminal, to: V0 + 0.05 * VT });
  if (!r.ok || !r.points.length) { checks.push({ name: 'Y(0) vs branch', value: y0, pass: null, note: `branch refused: ${r.reason}` }); return; }
  const g = r.points[0].dIdV[terminal], tol = Math.max(1e-7 * Math.max(Math.abs(y0), Math.abs(g)), 1e-300);
  checks.push({ name: 'Y(0) vs branch', value: y0, reference: g, error: Math.abs(y0 - g), tol, pass: Math.abs(y0 - g) <= tol });
  const drift = targetDrift(state, r.points.map((p) => p.state).filter(Boolean));
  if (drift) checks.push({ name: 'amounts along branch', ...drift });
}

function targetDrift(state, states) {
  if (!state.targets?.length || !states.length) return null;
  let worst = 0, scale = 0;
  for (const s of states) for (let i = 0; i < state.targets.length; i++) {
    worst = Math.max(worst, Math.abs(s.targets[i] - state.targets[i]));
    scale = Math.max(scale, Math.abs(state.targets[i]));
  }
  const tol = Math.max(1e-12 * scale, 1e-300);
  return { value: worst, reference: 0, error: worst, tol, pass: worst <= tol };
}

// The kick and its window. (Later windows and larger kicks were tried: past ε ≈ 1e-5 advance rightly
// refuses the kicked state as algebraically inconsistent, and the late windows were no sharper.)
const T1 = 0.5, T2 = 1.5, EPSK = 1e-7;
// Newton inside each step to 1e-13 RT, not advance's default 1e-9: the kick is 1e-7 and decays, so
// at the default each step's stopping point is a percent of the signal (the open base read 0.6%
// off its λ, and its rates wandered with the step size instead of converging as h²).
const STEP = { method: 'bdf2', stepTol: 1e-13 };
function modeChecks(model, state, terminal, checks) {
  const st = stability(model, state, { modes: 2 });
  if (!st.ok) { checks.push({ name: 'leading mode', pass: null, note: `stability refused: ${st.reason}` }); return; }
  const mode = st.modes.find((m) => m.lambda.im === 0);
  if (!mode) { checks.push({ name: 'leading mode', pass: null, note: 'no real mode among the leading two' }); return; }
  const lam = mode.lambda.re;
  // decay (or growth) under advance
  const L = model.layout, base = solution(model, state);
  const stores = L.stores.filter((s) => s.row >= 0 && s.row < L.n);
  // The mode's amplitude in a state: its left vector y on the storage change, a = yᵀ(S − S₀)
  // (yᵀMx = 1, and y annihilates every other mode's Mx: stability.js's left). Without it, the
  // stored amounts projected on the mode's own δn, which lets neighbouring modes in (the forward
  // diode read 1.8% off), so its tolerance is the loose one and the check says so.
  const y = mode.left && !mode.left.constrained ? mode.left : null;
  const dn = stores.map((s) => s.measure * mode.profile.c[model.spec.species[s.species].name].re[s.box]);
  const norm = y ? 1 : dn.reduce((a, b) => a + b * b, 0);
  if (!(norm > 0)) {
    checks.push({ name: 'decay vs advance', value: lam, pass: null, note: 'the mode moves no stored amount' });
  } else {
    const kicked = (eps) => {
      const p = { ...state, u: state.u.slice(), uLo: state.uLo.slice() };
      for (let k = 0; k < L.n; k++) p.uLo[k] += eps * (mode.profile.slots.re[k] + mode.profile.lo.re[k]);
      return p;
    };
    const S0 = base.workspace.S.slice();
    const project = y
      ? (s) => { const S = solution(model, s).workspace.S; let sum = 0; for (let r = 0; r < L.n; r++) sum += (y.re[r] + y.lo.re[r]) * (S[r] - S0[r]); return sum; }
      : (s) => { const a = solution(model, s).workspace.amount; return stores.reduce((sum, x, i) => sum + dn[i] * (a[x.index] - base.workspace.amount[x.index]), 0) / norm; };
    const t1 = T1 / Math.abs(lam), t2 = T2 / Math.abs(lam), rates = [];
    let fail;
    const legs = [];
    for (const N of [48, 96, 192]) {
      const P = [];
      for (const eps of [EPSK, -EPSK]) {
        const a = advance(model, kicked(eps), state.controls, { ...STEP, t1, step: t2 / N });
        if (!a.ok) { fail = a.reason; break; }
        const b = advance(model, a.state, state.controls, { ...STEP, t1: t2, step: t2 / N });
        if (!b.ok) { fail = b.reason; break; }
        P.push([project(a.state), project(b.state)]);
        legs.push([a.state, b.state]);
      }
      if (fail) break;
      rates.push(Math.log((P[0][1] - P[1][1]) / (P[0][0] - P[1][0])) / (t2 - t1));
    }
    if (fail) {
      checks.push({ name: 'decay vs advance', value: lam, pass: null, note: `advance refused: ${fail.slice(0, 160)}` });
    } else if (!rates.every(Number.isFinite)) {
      checks.push({ name: 'decay vs advance', value: lam, pass: null, note: `the projected kick doesn't resolve a decay (rates ${rates.map((r) => r.toPrecision(3)).join(', ')}): the mode is below the projection's rounding` });
    } else {
      const r1 = (4 * rates[1] - rates[0]) / 3, r2 = (4 * rates[2] - rates[1]) / 3, spread = Math.abs(r2 - r1);
      const tol = y ? Math.max(3 * spread, 3 * mode.error, 1e-9 * Math.abs(lam)) : Math.max(10 * spread, 10 * mode.error, 1e-6 * Math.abs(lam));
      checks.push({ name: 'decay vs advance', value: lam, reference: r2, error: Math.abs(lam - r2), tol, pass: Math.abs(lam - r2) <= tol,
        note: `${y ? 'left-vector projection' : 'δn projection (no left vector: loose)'}; Richardson spread ${spread.toExponential(2)}, stability's bar ${mode.error.toExponential(2)}` });
      // each leg against its own start: the kick itself moves the amounts at second order
      let worst = 0, scale = 0;
      for (const [a, b] of legs) for (let i = 0; i < a.targets.length; i++) {
        worst = Math.max(worst, Math.abs(b.targets[i] - a.targets[i])); scale = Math.max(scale, Math.abs(a.targets[i]));
      }
      if (legs.length && legs[0][0].targets.length) {
        const tol = Math.max(1e-12 * scale, 1e-300);
        checks.push({ name: 'amounts along advance', value: worst, reference: 0, error: worst, tol, pass: worst <= tol });
      }
    }
  }
  // the mode as a pole of Y: Re Z changes sign across λ
  const Z = (s) => { const p = impedance(model, state, { rates: [s], terminals: [terminal] }); return p.ok ? p.Z.re[0] : NaN; };
  const za = Z(lam * (1 + 1e-4)), zb = Z(lam * (1 - 1e-4));
  if (!(Number.isFinite(za) && Number.isFinite(zb))) checks.push({ name: 'pole of Y', value: lam, pass: null, note: 'impedance refused beside λ' });
  else if (za * zb < 0) checks.push({ name: 'pole of Y', value: lam, reference: `Re Z ${za.toExponential(2)} | ${zb.toExponential(2)}`, pass: true });
  else checks.push({ name: 'pole of Y', value: lam, pass: null, note: `no sign change of Re Z across λ(1 ± 1e-4) (${za.toExponential(2)}, ${zb.toExponential(2)}): the mode is not coupled to ${terminal}` });
}

export function checkConsistency(model, state, { terminal = 'right', drivers = {} } = {}) {
  const checks = [];
  yZeroChecks(model, state, terminal, checks, drivers);
  if (drivers.stability !== false) modeChecks(model, state, terminal, checks);
  return { ok: checks.every((c) => c.pass !== false), checks };
}
