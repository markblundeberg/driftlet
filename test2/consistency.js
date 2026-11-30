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
//                         changes sign across λ(1 ± δ) on the real axis (δ the larger of 1e-4 and four
//                         of the mode's bars). A mode the terminal can't see (a symmetric one under an
//                         odd drive) has none: reported, not failed.
//   pole of Z             the modes swap roles: at a held current the mode is a pole of Z (Re Y changes
//                         sign across λ), and, given the voltage-held twin ({ twin: { model, state } },
//                         the device held at the voltage this state settles to),
//   zero of the voltage-held Y   a zero of the twin's Y(s) continued onto the real axis.
//   Z(0) vs fresh solves  at a held current, the DC impedance against dV/dI over fresh solves at I ± h.
//   amounts               every conserved amount (the state's targets) unchanged along advance's run
//                         and at branch's points.
//
// checkConsistency(model, state, { terminal = 'right', drivers, twin }) → { ok, checks }. Each check is
// { name, value, reference, error, tol, pass, note }; pass is true, false, or null (skipped, with
// the note saying why). ok is false if any check failed; a skip never passes silently, it is listed.
// The tolerances are the routes' own: a difference quotient's Richardson spread, advance's two
// extrapolations' spread, never a fixed number alone. For a Stage 2 feature: build its device, solve
// it, and call this; every driver must agree with every other before the feature is in.
import { solve, newton } from '../src2/steady.js';
import { compile } from '../src2/compile.js';
import { impedance } from '../src2/impedance.js';
import { stability } from '../src2/stability.js';
import { advance } from '../src2/advance.js';
import { branch } from '../src2/branch.js';
import { solution } from '../src2/readout.js';

const current = (model, state, terminal) => solution(model, state).terminals[terminal].current;
const voltage = (model, state, terminal) => solution(model, state).terminals[terminal].V;
const controlsWith = (state, terminal, V) => ({ ...state.controls, V: { ...state.controls.V, [terminal]: V } });
const controlsWithI = (state, terminal, I) => ({ ...state.controls, I: { ...state.controls.I, [terminal]: I } });
const kindOf = (model, terminal) => model.drive().terminalKinds[model.terminals.findIndex((t) => t.name === terminal)];

// at a held current: Z(0) against dV/dI over fresh solves at I ± h (Richardson), the voltage the
// terminal settles to read from each
function zZeroChecks(model, state, terminal, checks, drivers) {
  const Zp = impedance(model, state, { terminals: [terminal], omegas: [0] });
  if (!Zp.ok) { checks.push({ name: 'Z(0)', pass: null, note: `impedance refused: ${Zp.reason ?? Zp.points?.[0]?.reason}` }); return; }
  const z0 = Zp.Z.re[0], I0 = state.controls.I[terminal];
  const slope = (h) => {
    const up = solve(model, state, controlsWithI(state, terminal, I0 + h)), dn = solve(model, state, controlsWithI(state, terminal, I0 - h));
    if (!up.ok || !dn.ok) return { reason: (up.ok ? dn : up).reason };
    return { value: (voltage(model, up.state, terminal) - voltage(model, dn.state, terminal)) / (2 * h) };
  };
  const h = (1e-3 * model.VT) / Math.max(Math.abs(z0), 1e-300), a = slope(h), b = slope(h / 2), c = slope(h / 4);
  if (a.reason || b.reason || c.reason) {
    checks.push({ name: 'Z(0) vs fresh solves', value: z0, pass: null, note: `a steady solve refused: ${(a.reason ?? b.reason ?? c.reason).slice(0, 160)}` });
    return;
  }
  const r1 = (4 * b.value - a.value) / 3, r2 = (4 * c.value - b.value) / 3, spread = Math.abs(r2 - r1), scale = Math.max(Math.abs(z0), Math.abs(r2));
  const tol = Math.max(10 * spread, 1e-7 * scale, 1e-300);
  checks.push({ name: 'Z(0) vs fresh solves', value: z0, reference: r2, error: Math.abs(z0 - r2), tol, pass: Math.abs(z0 - r2) <= tol, note: `Richardson spread ${spread.toExponential(2)}` });
  // and against branch in the current: dV/dI at its first point (the tangent's own solve)
  if (drivers.branch === false) return;
  const r = branch(model, state, { terminal, to: I0 + 50 * h });
  if (!r.ok || !r.points.length) { checks.push({ name: 'Z(0) vs branch', value: z0, pass: null, note: `branch refused: ${r.reason}` }); return; }
  const g = 1 / r.points[0].dIdV[terminal], tolB = Math.max(1e-7 * Math.max(Math.abs(z0), Math.abs(g)), 1e-300);
  checks.push({ name: 'Z(0) vs branch', value: z0, reference: g, error: Math.abs(z0 - g), tol: tolB, pass: Math.abs(z0 - g) <= tolB });
}

function yZeroChecks(model, state, terminal, checks, drivers) {
  if (kindOf(model, terminal) === 'I') { zZeroChecks(model, state, terminal, checks, drivers); return; }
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
function modeChecks(model, state, terminal, checks, twin) {
  const st = stability(model, state, { modes: 2 });
  if (!st.ok) { checks.push({ name: 'leading mode', pass: null, note: `stability refused: ${st.reason}` }); return; }
  const mode = st.modes.find((m) => m.lambda.im === 0);
  if (!mode) { checks.push({ name: 'leading mode', pass: null, note: 'no real mode among the leading two' }); return; }
  const lam = mode.lambda.re;
  // decay (or growth) under advance
  const L = model.layout, base = solution(model, state);
  // (a gate's state stores no species; a port's surface species, past the device's, has no profile)
  const stores = L.stores.filter((s) => s.row >= 0 && s.row < L.n && s.of === 'species' && s.species < model.spec.species.length);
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
  // the modes swap roles. At a held voltage a terminal-coupled mode is a pole of Y: Re Z changes
  // sign across λ. At a held current it is a pole of Z (Re Y = Re 1/Z changes sign), and so a zero
  // of the same device's voltage-held Y(s), continued onto the real axis: given that twin (the
  // device held at the voltage this state settles to), its Re Y changes sign across λ too. The
  // window: λ(1 ± δ), δ the larger of 1e-4 and four of the mode's own bars.
  const atCurrent = kindOf(model, terminal) === 'I', delta = Math.max(1e-4, (4 * mode.error) / Math.abs(lam));
  const reZ = (m, s0, s) => { const p = impedance(m, s0, { rates: [s], terminals: [terminal] }); return p.ok ? p.Z.re[0] : NaN; };
  const reY = (m, s0, s) => { const p = impedance(m, s0, { rates: [s], terminals: [terminal] }); return p.ok ? p.Y.re[0] : NaN; };
  const crosses = (name, f, what) => {
    const a = f(lam * (1 + delta)), b = f(lam * (1 - delta));
    if (!(Number.isFinite(a) && Number.isFinite(b))) checks.push({ name, value: lam, pass: null, note: 'impedance refused beside λ' });
    else if (a * b < 0) checks.push({ name, value: lam, reference: `${what} ${a.toExponential(2)} | ${b.toExponential(2)}`, pass: true });
    else checks.push({ name, value: lam, pass: null, note: `no sign change of ${what} across λ(1 ± ${delta.toExponential(1)}) (${a.toExponential(2)}, ${b.toExponential(2)}): the mode is not coupled to ${terminal}` });
  };
  if (atCurrent) crosses('pole of Z', (s) => reY(model, state, s), 'Re Y');
  else crosses('pole of Y', (s) => reZ(model, state, s), 'Re Z');
  if (twin) crosses('zero of the voltage-held Y', (s) => reY(twin.model, twin.state, s), 'the twin\'s Re Y');
}

// zeros: k — at a held current with its twin, the same check for each real mode among the leading k
// ('zero of the voltage-held Y, mode i', i its index in stability's list): every terminal-coupled one
// must be a zero of the twin's Y (an uncoupled one is a skip). Two nearly equal ones are a pair the
// held current made of a mode weakly coupled to the terminal and its neighbour: the charged well's.
function zeroChecks(model, state, terminal, checks, twin, k) {
  const st = stability(model, state, { modes: k });
  if (!st.ok) { checks.push({ name: 'zeros of the voltage-held Y', pass: null, note: `stability refused: ${st.reason}` }); return; }
  const reY = (s) => { const p = impedance(twin.model, twin.state, { rates: [s], terminals: [terminal] }); return p.ok ? p.Y.re[0] : NaN; };
  st.modes.forEach((mode, i) => {
    if (mode.lambda.im !== 0) return;
    const lam = mode.lambda.re, delta = Math.max(1e-6, (4 * mode.error) / Math.abs(lam)), name = `zero of the voltage-held Y, mode ${i}`;
    const a = reY(lam * (1 + delta)), b = reY(lam * (1 - delta));
    if (!(Number.isFinite(a) && Number.isFinite(b))) checks.push({ name, value: lam, pass: null, note: 'impedance refused beside λ' });
    else if (a * b < 0) checks.push({ name, value: lam, reference: `the twin's Re Y ${a.toExponential(2)} | ${b.toExponential(2)}`, pass: true });
    else checks.push({ name, value: lam, pass: null, note: `no sign change of the twin's Re Y across λ(1 ± ${delta.toExponential(1)}): the mode is not coupled to ${terminal}` });
  });
}

// At a held current with its voltage-held twin: Z(ω) = 1/Y(ω) of the twin at every ω > 0, a decade
// apart from 1e-2 to 1e9 rad/s (a blocking cell's galvanostatic EIS among them, which has no DC
// point). Tolerance: ten times the two readings' round-off, plus the two states' error bounds in
// thermal units (a junction's Z moves by δV/V_T relative to it).
function zOmegaCheck(model, state, terminal, checks, twin) {
  const omegas = [1e-2, 1, 1e2, 1e4, 1e6, 1e9];
  const z = impedance(model, state, { terminals: [terminal], omegas }), y = impedance(twin.model, twin.state, { terminals: [terminal], omegas });
  const bad = [z, y].map((p) => p.points?.find((q) => !q.ok)).find(Boolean);
  if (!z.ok || !y.ok) { checks.push({ name: 'Z(ω) vs the twin\'s 1/Y', pass: null, note: `impedance refused: ${bad?.reason ?? z.reason ?? y.reason}` }); return; }
  let worst = 0, tolAt = 0, pass = true;
  omegas.forEach((w, q) => {
    const re = z.Z.re[q] * y.Y.re[q] - z.Z.im[q] * y.Y.im[q] - 1, im = z.Z.re[q] * y.Y.im[q] + z.Z.im[q] * y.Y.re[q];
    const err = Math.hypot(re, im), tol = 10 * (z.points[q].roundoff + y.points[q].roundoff) + (state.errorBound ?? Infinity) + (twin.state.errorBound ?? Infinity);
    if (err > worst) { worst = err; tolAt = tol; }
    if (!(err <= tol)) pass = false;
  });
  checks.push({ name: 'Z(ω) vs the twin\'s 1/Y', value: worst, reference: 0, error: worst, tol: tolAt, pass, note: `|Z·Y − 1| at ${omegas.length} ω from 1e-2 to 1e9 rad/s` });
}

// require: the names of checks this device must run and pass. A required check that is skipped, or
// never reached, fails (a skip is otherwise listed, not failed: the galvanostatic EIS of a blocking
// cell was refused at every ω with a false reason, and passed as "some check ran").
export function checkConsistency(model, state, { terminal = 'right', drivers = {}, twin, require = [], zeros } = {}) {
  const checks = [];
  yZeroChecks(model, state, terminal, checks, drivers);
  if (twin && kindOf(model, terminal) === 'I' && drivers.impedance !== false) zOmegaCheck(model, state, terminal, checks, twin);
  if (drivers.stability !== false) modeChecks(model, state, terminal, checks, twin);
  if (twin && zeros && kindOf(model, terminal) === 'I' && drivers.stability !== false) zeroChecks(model, state, terminal, checks, twin, zeros);
  for (const name of require) {
    const c = checks.find((x) => x.name === name);
    if (!c) checks.push({ name, pass: false, note: 'required, and never reached' });
    else if (c.pass === null) { c.pass = false; c.note = `required, and skipped: ${c.note}`; }
  }
  return { ok: checks.every((c) => c.pass !== false), checks };
}

// The scaled twin (the 2C review's instrument): the same device through a uniform cross-section a
// (m²), its held currents times a and its series resistances over a. Every state and verdict must be
// the planar one's, and every total a times the planar density: a tolerance or a threshold that
// reads a per-area number against a total shows here, at a far from 1 m².
export function scaledTwin(def, a) {
  const L = def.regions.reduce((s, r) => s + r.length, 0);
  const d = structuredClone(def);
  d.geometry = { area: { x: [0, L], values: [a, a] } };
  for (const c of [d.contacts.left, d.contacts.right, ...(d.ports ?? [])]) {
    if (c?.I !== undefined) c.I *= a;
    if (c?.R !== undefined) c.R /= a;
  }
  return d;
}

// checkScaledTwin(def, { areas, terminal, jump, branchTo, controls }) → { ok, checks }: every driver on the
// planar device and on its scaled twins (scaledTwin) — solve, newton from the planar-equivalent start,
// impedance at three ω, stability's verdict and leading mode, an advance across a jump, branch — the
// twin's verdicts the planar ones and its totals a times the planar densities: currents and Y to 1e-8,
// φ to 1e-9 V, the leading mode to 1e-6, advance's steps the same and its current to 1e-5 (Newton's
// resolution along two rounding paths), branch's points the same and its end to 1e-9 V. Each check
// { a, driver, pass, note }; a refused driver on the planar device is skipped for every twin.
export function checkScaledTwin(def, { areas = [1e-12, 1e-6, 1, 1e3], terminal = 'right', jump, branchTo, controls = {} } = {}) {
  const checks = [];
  const run = (d, a) => {
    const out = {}, m = compile(d), s = solve(m, null, controls);
    out.solve = s;
    if (!s.ok) return out;
    const sol = solution(m, s.state);
    out.I = Object.fromEntries(Object.entries(sol.terminals).map(([k, v]) => [k, v.current / a]));
    out.phi = sol.phi;
    out.newton = newton(m, s.state, controls);
    out.Y = impedance(m, s.state, { terminals: [terminal], omegas: [1, 1e4, 1e8] });
    out.stability = stability(m, s.state, { modes: 1 });
    if (jump) { const ad = advance(m, s.state, jump, { t1: 1e-6 }); out.advance = ad.ok ? { steps: ad.diagnostics.accepted, I: solution(m, ad.state).terminals[terminal].current / a } : { reason: ad.reason }; }
    if (branchTo !== undefined) { const b = branch(m, s.state, { terminal, to: branchTo * (model(m).kind === 'I' ? a : 1) }); out.branch = b.ok ? { n: b.points.length, V: b.points.at(-1).V } : { reason: b.reason }; }
    return out;
    function model(mm) { return { kind: mm.drive().terminalKinds[mm.terminals.findIndex((t) => t.name === terminal)] }; }
  };
  const base = run(def, 1);
  const rel = (x, y) => Math.abs(x - y) / (Math.abs(y) || 1e-300);
  for (const a of areas) {
    const r = run(scaledTwin(def, a), a), push = (driver, pass, note) => checks.push({ a, driver, pass, note });
    push('solve', r.solve.ok === base.solve.ok, r.solve.ok ? '' : r.solve.reason);
    if (!(r.solve.ok && base.solve.ok)) continue;
    // (a current below 1e-20 A/m² is rounding at a converged state, an equilibrium's: not compared)
    const dI = Math.max(0, ...Object.keys(base.I).filter((k) => Math.abs(base.I[k]) > 1e-20).map((k) => rel(r.I[k], base.I[k]))), dphi = Math.max(...base.phi.map((v, g) => (Number.isNaN(v) ? 0 : Math.abs(r.phi[g] - v))));
    push('solve: totals', dI < 1e-8, `I/a ${dI.toExponential(2)}`);
    push('solve: φ', dphi < 1e-9, `${dphi.toExponential(2)} V`);
    push('newton', r.newton.ok === base.newton.ok, r.newton.ok ? '' : r.newton.reason);
    if (base.Y.ok) push('impedance', r.Y.ok && [0, 1, 2].every((k) => Math.hypot(r.Y.Y.re[k] / a - base.Y.Y.re[k], r.Y.Y.im[k] / a - base.Y.Y.im[k]) <= 1e-8 * Math.hypot(base.Y.Y.re[k], base.Y.Y.im[k])), r.Y.ok ? '' : r.Y.reason);
    // (a device that stores nothing, a resistive bar, has no mode: its verdict alone)
    if (base.stability.ok) push('stability', r.stability.ok && r.stability.verdict === base.stability.verdict && (!base.stability.modes?.length || rel(r.stability.modes[0].lambda.re, base.stability.modes[0].lambda.re) < 1e-6), `${r.stability.verdict} ${r.stability.modes?.[0]?.lambda.re} vs ${base.stability.verdict} ${base.stability.modes?.[0]?.lambda.re}`);
    if (base.advance && !base.advance.reason) push('advance', !r.advance.reason && r.advance.steps === base.advance.steps && rel(r.advance.I, base.advance.I) < 1e-5, r.advance.reason ?? `${r.advance.steps} steps, I/a ${r.advance.I} vs ${base.advance.steps}, ${base.advance.I}`);
    if (base.branch && !base.branch.reason) push('branch', !r.branch.reason && r.branch.n === base.branch.n && Math.abs(r.branch.V - base.branch.V) < 1e-9, r.branch.reason ?? `${r.branch.n} points to ${r.branch.V} V vs ${base.branch.n}, ${base.branch.V}`);
  }
  return { ok: checks.every((c) => c.pass), checks };
}
