// A terminal's current read from the state alone: the discrete Shockley–Ramo theorem.
//
// The step's rows are d/dt S_r(x, V) + F_r(x, V) = 0 on the rate rows (balance, terminal, state) and
// G_r(x, V) = 0 on the algebraic ones (Gauss, neutrality, a cluster's continuity). So along the
// trajectory K·ẋ = −[F + S_V·V̇; G_V·V̇], with K = [∂S/∂x; ∂G/∂x] the step's matrix at h = 0. A held
// terminal's current is F·(Σ gauge·R + d/dt T), T its stored charge (its held boxes' storage,
// gauge-weighted, and its charge Q: plates and Gauss readbacks). With Kᵀ·λ = c = ∂T/∂x,
//   I/F = Σ gauge·R(x) − λ·[F(x) + S_V·V̇; G_V·V̇] + T_V·V̇,
// a smooth function of the state and the drive's rate: no storage difference over a step, no 1/h,
// so neither the Gauss rows' residual (repaired by the next solve, a·F·Δ/h in a contact reading)
// nor the time formula's derivative enters it. In a dielectric λ is the Ramo weight.
// (2.0/advance-current-design: on 14 devices it agrees with the contact reading within that
// reading's resolution, and both terminals of a two-terminal device agree to ~1e-8 where the
// contact readings disagree by up to 2%.)
// conduction is F·(Σ gauge·R − λ_box·(…)), displacement F·(T_Q part): c split into its boxes' storage
// and its charge Q, λ = λ_box + λ_Q.
// A terminal whose voltage is an unknown (a held current, a source behind R) reads its source's rate,
// as readout.js does: the drive's I, or (V_app − V)/R.
//
// stateCurrent(model, eqn) → { refresh(x) → {ok, usable, why}, read(x, into, vdot?, parts?) (A/m², each
//   terminal; parts {conduction, displacement} filled if given), gradient(x, t, into) (∂I_t/∂x,
//   A/m² per unit of each unknown, the drive's rate apart), held, lambda, rounding(x, t) }
// refresh binds and factors K at x (eqn.use(x, null, 0, 0): it leaves eqn there) and solves for λ:
// one factorization; usable where λ was found, or where Kirchhoff gives the current (below). It binds
// the equation's second plan (bindApart, where it has one), so the step Newton's last factor stays live;
// its own factor stays live as state.op until that plan is bound again. Every vector is taken from the layout's stencils (J, Jr, Mr, Mq and the drive
// families, assemble.js), never by differences over the state.
import { driveDerivative } from './assemble.js';
import { FARADAY } from './constants.js';

export function stateCurrent(model, eqn) {
  const L = model.layout, n = L.n, nt = model.terminals.length, S = L.stencils;
  const rate = Uint8Array.from(L.rowKind, (k) => Number(k === 'balance' || k === 'terminal' || k === 'state'));
  const held = model.terminals.map((_, t) => L.terminalSlot[t] < 0);
  // a terminal whose voltage is an unknown: its source's channel (readout.js)
  const sourced = model.terminals.map((_, t) => {
    const ts = L.terminalSlot[t];
    if (ts < 0) return null;
    for (const c of L.channels) for (const e of c.ends) if (e.row === ts && c.readback.length === 0) return { c, nu: e.nu };
    return null;
  });
  // each held terminal's supply readbacks (index into R, gauge)
  const supplies = model.terminals.map((_, t) => L.readbacks.filter((rb) => rb.kind === 'supply' && rb.gauge && rb.terminal === t).map((rb) => [rb.index - n, rb.gauge]));
  const gaugeOf = new Float64Array(L.readbacks.length), terminalOf = new Int32Array(L.readbacks.length).fill(-1);
  L.readbacks.forEach((rb, h) => { if (rb.kind === 'supply' && rb.gauge) { gaugeOf[h] = rb.gauge; terminalOf[h] = rb.terminal; } });
  const cBox = Array.from({ length: nt }, () => new Float64Array(n)), cQ = Array.from({ length: nt }, () => new Float64Array(n));
  const lambdaBox = Array.from({ length: nt }, () => new Float64Array(n)), lambdaQ = Array.from({ length: nt }, () => new Float64Array(n));
  const lambda = Array.from({ length: nt }, () => new Float64Array(n));
  const state = { ok: false, usable: false, why: null };
  const solveOptions = { rtol: 1e-13, atol: 0, xtol: Infinity };

  // add Σ_j scatter(j)·coef(j)·form(j) into a gradient over the scatter rows picked by pick(slot) → weight
  function stencilGradient(list, coef, pick, into) {
    for (let j = 0; j < list.length; j++) {
      const st = list[j], f = st.form;
      if (!f) continue;
      const sc = st.scatter;
      let w = 0;
      for (let q = 0; q < sc.slots.length; q++) w += pick(sc.slots[q]) * sc.weights[q];
      if (w === 0) continue;
      w *= coef[j];
      for (let k = 0; k < f.slots.length; k++) into[f.slots[k]] += w * f.weights[k];
    }
    return into;
  }

  function refresh(x) {
    state.ok = false; state.why = null;
    try {
      const ws = x.ws;
      for (let t = 0; t < nt; t++) {
        if (!held[t]) continue;
        cBox[t].fill(0); cQ[t].fill(0);
        stencilGradient(S.Mr, ws.coefMr, (h) => (terminalOf[h] === t ? gaugeOf[h] : 0), cBox[t]);
        stencilGradient(S.Mq, ws.coefMq, (s) => (s === t ? 1 : 0), cQ[t]);
      }
      eqn.use(x, null, 0, 0);
      // (on the form's second plan, where the equation has one: the step's last factor stays live)
      const op = eqn.bindApart ? eqn.bindApart(x) : eqn.bind(x);
      state.op = null;
      op.factor({ probe: false });
      state.op = op;
      for (let t = 0; t < nt; t++) {
        if (!held[t]) continue;
        for (const [c, into] of [[cBox[t], lambdaBox[t]], [cQ[t], lambdaQ[t]]]) {
          const report = op.solveT(c, into, solveOptions);
          if (!report.ok) { state.why = `the left solve for ${model.terminals[t].name}'s Ramo weight: ${report.reason}`; return state; }
          if (!into.every(Number.isFinite)) { state.why = `the left solve for ${model.terminals[t].name}'s Ramo weight is not finite`; return state; }
        }
        for (let k = 0; k < n; k++) lambda[t][k] = lambdaBox[t][k] + lambdaQ[t][k];
      }
      state.ok = true;
    } catch (error) {
      state.why = `the step's matrix at h = 0 (for the Ramo weight): ${error.message}`;
    }
    state.usable = state.ok || mirror !== null;
    return state;
  }
  // Where K is singular and the device has two terminals, one of them sourced, the other's current is
  // minus the source's: the device's total charge is zero at every instant (Gauss), so its terminal
  // currents sum to zero (the Fe cell at a held current, whose metal's balance row is folded into its
  // terminal's: at h = 0 both rows fix the face charge, and V enters only through the metal's
  // conduction, a rate). It needs that terminal's row read as its rate at h = 0, as a closed
  // cluster's continuity row is (step-equation.js); with two terminals Kirchhoff gives it exactly.
  const mirror = nt === 2 && held.filter(Boolean).length === 1 && sourced.some(Boolean) ? { held: held[0] ? 0 : 1, source: held[0] ? 1 : 0 } : null;
  const mirrored = (t) => !state.ok && mirror && mirror.held === t;

  // each moving held terminal s's ∂/∂V̂_s of S, F, SR and Q at ws, taken once a reading (driveRate asks
  // for them per terminal and part: they are functions of ws and s alone)
  const dOf = Array.from({ length: nt }, () => null);
  function driveDerivatives(ws, vdot) {
    for (let s = 0; s < nt; s++) {
      if (!vdot[s] || !held[s]) continue;
      const d = (dOf[s] ??= { S: new Float64Array(n), F: new Float64Array(n), SR: new Float64Array(L.readbacks.length), Q: new Float64Array(nt) });
      driveDerivative(model, ws, 'S', s, d.S); driveDerivative(model, ws, 'F', s, d.F);
      driveDerivative(model, ws, 'SR', s, d.SR); driveDerivative(model, ws, 'Q', s, d.Q);
    }
  }
  // −λ·[S_V·V̇; G_V·V̇] + T_V·V̇ for terminal t, the drive's rate in V̂ per second (vdot, per terminal;
  // driveDerivatives taken at ws first)
  function driveRate(ws, t, vdot, lam, box) {
    let v = 0;
    for (let s = 0; s < nt; s++) {
      if (!vdot[s] || !held[s]) continue;
      const { S: dS, F: dF, SR: dSR, Q: dQ } = dOf[s];
      let w = 0;
      for (let r = 0; r < n; r++) w -= lam[r] * (rate[r] ? dS[r] : dF[r]);
      if (box) { for (const [h, g] of supplies[t]) w += g * dSR[h]; } else w += dQ[t];
      v += w * vdot[s];
    }
    return v;
  }

  // the readings at an evaluated sample x (x.ws at x)
  function read(x, into, vdot = null, parts = null) {
    const ws = x.ws;
    if (vdot) driveDerivatives(ws, vdot);
    for (let t = 0; t < nt; t++) {
      if (mirrored(t)) continue;
      if (!held[t]) {
        const s = sourced[t];
        into[t] = s ? FARADAY * s.nu * (s.c.slot >= 0 ? x.u[s.c.slot] + x.uLo[s.c.slot] : ws.rate[s.c.index]) : NaN;
        if (parts) { parts.conduction[t] = into[t]; parts.displacement[t] = 0; }
        continue;
      }
      let box = 0, q = 0;
      for (const [h, g] of supplies[t]) box += g * ws.R[h];
      const lb = lambdaBox[t], lq = lambdaQ[t], F = ws.F;
      for (let r = 0; r < n; r++) if (rate[r]) { box -= lb[r] * F[r]; q -= lq[r] * F[r]; }
      if (vdot) { box += driveRate(ws, t, vdot, lb, true); q += driveRate(ws, t, vdot, lq, false); }
      into[t] = FARADAY * (box + q);
      if (parts) { parts.conduction[t] = FARADAY * box; parts.displacement[t] = FARADAY * q; }
    }
    if (mirror && mirrored(mirror.held)) {
      into[mirror.held] = -into[mirror.source];
      if (parts) { parts.conduction[mirror.held] = into[mirror.held]; parts.displacement[mirror.held] = 0; }
    }
    return into;
  }

  // ∂I_t/∂x at x (the drive's rate apart, which is first order in nothing a step resolves)
  function gradient(x, t, into) {
    if (mirrored(t)) { gradient(x, mirror.source, into); for (let k = 0; k < n; k++) into[k] = -into[k]; return into; }
    into.fill(0);
    const ws = x.ws;
    if (!held[t]) {
      const s = sourced[t];
      if (!s) return into;
      if (s.c.slot >= 0) into[s.c.slot] = FARADAY * s.nu;
      else s.c.inputs.forEach((input, k) => { const f = input.form, w = FARADAY * s.nu * ws.slopes[s.c.offset + k]; for (let j = 0; j < f.slots.length; j++) into[f.slots[j]] += w * f.weights[j]; });
      return into;
    }
    stencilGradient(S.Jr, ws.coefJr, (h) => (terminalOf[h] === t ? gaugeOf[h] : 0), into);
    const lam = lambda[t];
    stencilGradient(S.J, ws.coefJ, (r) => (rate[r] ? -lam[r] : 0), into);
    for (let k = 0; k < n; k++) into[k] *= FARADAY;
    return into;
  }

  // the reading's own rounding at x: each rate it sums is good to a few ε of its gross
  function rounding(x, t) {
    if (!held[t] || mirrored(t)) return 0;
    const ws = x.ws, lam = lambda[t];
    let v = 0;
    for (const [h, g] of supplies[t]) v += Math.abs(g) * ws.scaleR[h];
    for (let r = 0; r < n; r++) if (rate[r]) v += Math.abs(lam[r]) * ws.scale[r];
    return 8 * Number.EPSILON * FARADAY * v;
  }

  return { refresh, read, gradient, rounding, held, sourced, lambda, state };
}
