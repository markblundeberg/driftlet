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
// (Measured on 14 devices, it agrees with the contact reading within that reading's resolution,
// and both terminals of a two-terminal device agree to ~1e-8 where the contact readings disagree
// by up to 2%.)
// conduction is F·(Σ gauge·R − λ_box·(…)), displacement F·(T_Q part): c split into its boxes' storage
// and its charge Q, λ = λ_box + λ_Q.
// A terminal whose voltage is an unknown (a held current, a source behind R) reads its source's rate,
// as readout.js does: the drive's I, or (V_app − V)/R. Its split is its charge's rate, displacement
// F·dQ_t/dt by the same left vector (Kᵀ·λ_Q = ∂Q_t/∂x: its V an unknown, Q_t a function of the state
// alone but for the other terminals' drives), and conduction the rest, the source's rate less it: a
// capacitor port at a held current reads all displacement, as its step's ledger does (a placeholder,
// conduction = current and displacement 0, would read 1 and 0 where the ledger says 0 and 1). Where λ_Q
// can't be found but the terminal's conduction is its supplies' rates alone (no
// storage booked on them, no conductor folded into its row, no channel but its source on that row: a
// capacitor plate, a port's plate with its reactions), conduction is F·Σ gauge·R(x), a function of the
// state, and displacement the source's rate less it, by the terminal's charge balance (a plate behind
// R on a cell blocking at both ends, and a port with a reaction on one at a held current, which would
// read NaN where the reading form's electrolyte floats between the device's two ends).
// Elsewhere the split is NaN, never a guess, and advance warns (advance.split-unread); the current
// itself is the source's and stands. A terminal with no charge (no plate, c = 0) reads displacement 0 exactly,
// and so does one whose charge readbacks sit in strictly neutral boxes (chargelessTerminal), zero at every
// instant: its current is all conduction.
// K is the reading's equation (step-equation.js useReading): where the step's matrix at h = 0 is
// singular, each row the trajectory solves as a rate is read as one, H_x·ẋ = −H_t (a conductor's node
// that stores nothing, a terminal's row with a conductor's folded in, a closed charge cluster's
// continuity), so λ's sum over the rates leaves those rows out, and their drive part is their sources'
// (Σ w·∂F_r/∂V̂, a held current's or a source's behind R as well as a held voltage's). A terminal that
// stores nothing (c = 0: a metal's contact, a port on a conductor) has λ = 0 whatever K is.
//
// Kirchhoff, where it gives a current without the state: where every terminal but one is sourced, that one
// reads minus their sum (mirrored), its error theirs and its rounding none; and where every terminal but one
// passes and stores nothing by construction, that one reads 0 (zeroed), its error and resolution none.
// stateCurrent(model, eqn) → { refresh(x) → {ok, usable, lost, why, factored}, read(x, into, vdot?, parts?)
//   (A/m², each terminal; parts {conduction, displacement} filled if given: NaN where a split can't
//   be read, a sourced terminal's λ_Q or a mirrored one's λ lost), gradient(x, t, into, gross?)
//   (∂I_t/∂x, A/m² per unit of each unknown, the drive's rate apart; gross each entry's terms' magnitudes),
//   held, lambda, rounding(x, t) }
// refresh binds and factors K at x (eqn.useReading(x): it leaves eqn there), with the probe, which
// refuses a singular one, and solves for λ: one factorization, none where no held terminal stores
// anything (factored false); usable where λ was found at x, or where Kirchhoff gives the current
// (below), each refresh's own, never an earlier one's; lost where a left solve failed (stalled, or not
// finite), a fault of the solve where a singular K is the device's own; why names the terminal.
// Its plan is the reading form's own, never a step's, so the step Newton's last factor stays live (for
// a landing's resolution, advance.js); its factor stays live as state.op until that plan is bound
// again. Every vector is taken from the layout's stencils (J, Jr, Mr, Mq and the drive families,
// assemble.js), never by differences over the state.
import { driveDerivative } from './assemble.js';
import { FARADAY } from './constants.js';
import { chargelessTerminal } from './step-start.js';

export function stateCurrent(model, eqn) {
  const L = model.layout, n = L.n, nt = model.terminals.length, S = L.stencils;
  const rate = Uint8Array.from(L.rowKind, (k) => Number(k === 'balance' || k === 'terminal' || k === 'state'));
  // (the rows λ's rates are summed over: the rate rows less those the reading's equation reads as rates,
  // which the trajectory solves exactly; and the rows whose drive part is a sum of their sources')
  let rateNow = rate, rateRows = [];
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
  // (a sourced terminal whose conduction is its supplies' rates alone: no storage on its supplies, no
  // conductor folded in, no channel but its source on its row; its split by its charge balance, exactly)
  const bySupplies = model.terminals.map((_, t) => {
    const s = sourced[t], ts = L.terminalSlot[t];
    if (s === null || L.terminalFold[t]?.length > 0) return false;
    const mine = new Set(L.readbacks.flatMap((rb, h) => (rb.kind === 'supply' && rb.terminal === t ? [h] : [])));
    return S.Mr.every((st) => st.scatter.slots.every((h) => !mine.has(h)))
      && L.channels.every((c) => c === s.c || c.ends.every((e) => e.row !== ts));
  });
  const gaugeOf = new Float64Array(L.readbacks.length), terminalOf = new Int32Array(L.readbacks.length).fill(-1);
  L.readbacks.forEach((rb, h) => { if (rb.kind === 'supply' && rb.gauge) { gaugeOf[h] = rb.gauge; terminalOf[h] = rb.terminal; } });
  const cBox = Array.from({ length: nt }, () => new Float64Array(n)), cQ = Array.from({ length: nt }, () => new Float64Array(n));
  const lambdaBox = Array.from({ length: nt }, () => new Float64Array(n)), lambdaQ = Array.from({ length: nt }, () => new Float64Array(n));
  const lambda = Array.from({ length: nt }, () => new Float64Array(n));
  const state = { ok: false, usable: false, lost: false, why: null, factored: false };
  // (with its forward error checked, xtol: a componentwise backward error can pass the factor's first
  // answer where λ is 1e-9 off along a face's charge, its rates large there, and a three-terminal wire
  // would read its terminals ~1e-6 of its current apart where Kirchhoff holds them to 7e-14 once one
  // correction is made)
  // (and no row asked for less than rtol of c's largest entry, atol: a row of Kᵀ whose exact terms all
  // vanish has a backward error of 1 short of an exact 0, its residual its whole scale. A held current's
  // V behind a conductance is one: a myelinated axon's stimulus port at I 0, its row K_VV·λ_V = 0, where
  // the factor's rounding puts 3e-14 into λ_V, each correction takes digits off it, and the row would
  // never pass. Sound because a residual ρ of Kᵀλ = c moves the reading by F·ρ·ẋ
  // exactly: within rtol·max|c| a row, that is under rtol·max|c|·Σ|ẋ|, and xtol still holds λ itself)
  const solveRtol = 1e-13, solveOptions = { rtol: solveRtol, atol: 0, xtol: 1e-12 };

  // add Σ_j scatter(j)·coef(j)·form(j) into a gradient over the scatter rows picked by pick(slot) → weight;
  // and, where gross is given, each term's magnitude into it (what the sum's rounding is a few ε of)
  function stencilGradient(list, coef, pick, into, gross = null) {
    for (let j = 0; j < list.length; j++) {
      const st = list[j], f = st.form;
      if (!f) continue;
      const sc = st.scatter;
      let w = 0, g = 0;
      for (let q = 0; q < sc.slots.length; q++) { const p = pick(sc.slots[q]) * sc.weights[q]; w += p; g += Math.abs(p); }
      if (g === 0) continue;
      w *= coef[j];
      g *= Math.abs(coef[j]);
      if (w !== 0) for (let k = 0; k < f.slots.length; k++) into[f.slots[k]] += w * f.weights[k];
      if (gross) for (let k = 0; k < f.slots.length; k++) gross[f.slots[k]] += g * Math.abs(f.weights[k]);
    }
    return into;
  }

  // (a terminal that stores nothing, its supplies' storage and its charge zero, a metal contact's, a
  // port's on a conductor, has the weight λ = 0 whatever K is: its current is its supplies' rates alone,
  // and no factorization is needed where every held terminal is such)
  const nonzero = (v) => { for (let k = 0; k < v.length; k++) if (v[k] !== 0) return true; return false; };
  const largest = (v) => { let m = 0; for (let k = 0; k < v.length; k++) m = Math.max(m, Math.abs(v[k])); return m; };
  const weighs = new Uint8Array(nt);
  // (a sourced terminal with a charge, a plate: its split wants λ_Q, found where it can be. splitOk[t]:
  // this refresh found it, or the terminal has no charge, its displacement 0 exactly)
  const splitOk = new Uint8Array(nt);
  // (a terminal that stores no charge, its boxes and charge readbacks in strictly neutral regions with no
  // plate, step-start.js chargelessTerminal: its charge is zero at every instant, so its displacement is 0
  // and its current all conduction, by construction, with no λ_Q to find; an open-circuit electrode in a
  // strictly neutral cell, whose readbacks' λ_Q is the closed cell's floating continuity)
  const chargeless = model.terminals.map((_, t) => chargelessTerminal(model, t));
  // (every exit sets this refresh's usable: an earlier refresh's true, left standing where a left solve
  // failed, would have advance read every terminal after it on a zeroed λ, its current and its estimate 0,
  // ok and silent)
  const failed = (why, lost) => { state.why = why; state.lost = lost; state.usable = mirror !== null; return state; };
  function refresh(x) {
    state.ok = false; state.usable = false; state.lost = false; state.why = null; state.factored = false; state.op = null;
    try {
      const ws = x.ws;
      let weighed = false, charged = false;
      splitOk.fill(0);
      for (let t = 0; t < nt; t++) {
        if (!held[t]) {
          if (!sourced[t]) continue;
          cQ[t].fill(0); lambdaQ[t].fill(0);
          stencilGradient(S.Mq, ws.coefMq, (s) => (s === t ? 1 : 0), cQ[t]);
          if (nonzero(cQ[t]) && !chargeless[t]) charged = true; else splitOk[t] = 1;
          continue;
        }
        cBox[t].fill(0); cQ[t].fill(0);
        if (t === zeroed) { weighs[t] = 0; lambdaBox[t].fill(0); lambdaQ[t].fill(0); lambda[t].fill(0); continue; }
        stencilGradient(S.Mr, ws.coefMr, (h) => (terminalOf[h] === t ? gaugeOf[h] : 0), cBox[t]);
        stencilGradient(S.Mq, ws.coefMq, (s) => (s === t ? 1 : 0), cQ[t]);
        weighs[t] = Number(nonzero(cBox[t]) || nonzero(cQ[t]));
        if (weighs[t]) weighed = true;
        lambdaBox[t].fill(0); lambdaQ[t].fill(0); lambda[t].fill(0);
      }
      if (!weighed && !charged) { rateNow = rate; rateRows = []; state.ok = true; state.usable = true; return state; }
      // (only a sourced terminal's split wants the factor: its failure loses that split, never the reading)
      if (!weighed) return splitOnly(x);
      const part = eqn.useReading(x);
      rateNow = rate.map((v, r) => (part.asRate[r] ? 0 : v)); rateRows = part.rows;
      if (part.singular.length) { const g = part.singular[0]; return failed(`the step's matrix at h = 0 (for the Ramo weight) is singular: the closed charge cluster from ${L.keys[g[0]]} to ${L.keys[g[g.length - 1]]} (a field between conductors' faces) floats, its continuity coupling the device's two ends`, false); }
      // (the reading form's own plan: the step Newton's last factor stays live)
      const op = eqn.bind(x);
      // (with the probe, which refuses a singular operator: the Fe cell's h = 0 matrix at a held
      // voltage, its electrolyte floating between its metals, had factored on a pivot at rounding)
      op.factor({ probe: true });
      state.factored = true;
      state.op = op;
      for (let t = 0; t < nt; t++) {
        if (!held[t] || t === zeroed) continue;
        for (const [c, into] of [[cBox[t], lambdaBox[t]], [cQ[t], lambdaQ[t]]]) {
          if (!nonzero(c)) continue;
          solveOptions.atol = solveRtol * largest(c);
          const report = op.solveT(c, into, solveOptions);
          if (!report.ok) return failed(`the solve for ${model.terminals[t].name}'s Ramo weight (how its current reads the state): ${report.reason}`, true);
          if (!into.every(Number.isFinite)) return failed(`the solve for ${model.terminals[t].name}'s Ramo weight (how its current reads the state) is not finite`, true);
        }
        for (let k = 0; k < n; k++) lambda[t][k] = lambdaBox[t][k] + lambdaQ[t][k];
      }
      sourcedSplits(op);
      state.ok = true;
    } catch (error) {
      state.why = `the step's matrix at h = 0 (for the Ramo weight): ${error.message}`;
    }
    state.usable = state.ok || mirror !== null;
    return state;
  }
  // each sourced terminal's λ_Q with a factor in hand (a failed solve loses its split alone)
  function sourcedSplits(op) {
    for (let t = 0; t < nt; t++) {
      if (held[t] || !sourced[t] || splitOk[t]) continue;
      solveOptions.atol = solveRtol * largest(cQ[t]);
      const report = op.solveT(cQ[t], lambdaQ[t], solveOptions);
      splitOk[t] = Number(report.ok && lambdaQ[t].every(Number.isFinite));
    }
  }
  // the reading form bound and factored for the sourced terminals' splits alone, no held terminal
  // weighing (so the reading itself is ok whatever happens here: the supplies' rates, or Kirchhoff's)
  function splitOnly(x) {
    state.ok = true; state.usable = true;
    try {
      const part = eqn.useReading(x);
      rateNow = rate.map((v, r) => (part.asRate[r] ? 0 : v)); rateRows = part.rows;
      if (part.singular.length) return state;
      const op = eqn.bind(x);
      op.factor({ probe: true });
      state.factored = true;
      state.op = op;
      sourcedSplits(op);
    } catch {
      // (the split stays unread: NaN)
    }
    return state;
  }
  // Where every terminal but one is sourced (its current held, or a source's behind R), that one's current
  // is minus their sum: the device's total charge is zero at every instant (Gauss), so its terminal
  // currents sum to zero. The reading takes Kirchhoff's, exactly: its error theirs (none at held currents), its rounding
  // none. Through its Ramo weight, ∇I·E would read the carried error's inconsistent part, which no step's
  // state has (each holds Kirchhoff): at open circuit, thousands of times the zero current's scale, and the
  // resolution's first-order bound would be the weight's rows' rounding, not the source's. Where the
  // terminal stores something, its weight still gives the split: displacement from λ_Q, conduction the rest.
  const mirror = nt >= 2 && held.filter(Boolean).length === 1 && held.every((h, t) => h || sourced[t] !== null)
    ? { held: held.indexOf(true), sources: held.flatMap((h, t) => (h ? [] : [t])) } : null;
  const mirrored = (t) => mirror !== null && mirror.held === t;
  // (a mirrored terminal whose Ramo weight was found: its split is read through it)
  const splitByWeight = (t) => state.ok && weighs[t] === 1;
  // And where every terminal but one passes and stores nothing by construction (held at a voltage, no supply
  // or charge readback of its own, no store on it: an 'uncharged' far end of a strictly neutral device), that
  // one's current is minus their sum, zero at every instant: read as 0, its gradient 0, its rounding none.
  // Through its Ramo weight it would read the carried error's inconsistent part: a bath contact beside a far
  // end passing nothing, its current ~1e-15 A/m², would carry an estimate millions of times that, and a chain
  // of its frames be refused on it.
  const inert = model.terminals.map((_, t) => held[t] && !L.readbacks.some((rb) => rb.terminal === t) && !L.stores.some((st) => st.terminal === t));
  const zeroed = nt >= 2 && !mirror && inert.filter((x) => !x).length === 1 ? inert.indexOf(false) : -1;

  // each moving terminal s's ∂/∂V̂_s of S, F, SR and Q at ws, taken once a reading (driveRate asks for
  // them per terminal and part: they are functions of ws and s alone); H, F with each row the reading's
  // equation reads as a rate H summed over its sources (its drive part, Σ w·∂F_r/∂V̂). A terminal whose
  // V is an unknown (a held current's, a source's behind R) moves only those rows: its drive is in the
  // others' rates, not in any storage.
  const dOf = Array.from({ length: nt }, () => null);
  function driveDerivatives(ws, vdot) {
    for (let s = 0; s < nt; s++) {
      if (!vdot[s] || (!held[s] && !rateRows.length)) continue;
      const d = (dOf[s] ??= { S: new Float64Array(n), F: new Float64Array(n), H: new Float64Array(n), SR: new Float64Array(L.readbacks.length), Q: new Float64Array(nt) });
      driveDerivative(model, ws, 'F', s, d.F);
      d.H.set(d.F);
      for (const { row, sources } of rateRows) { let v = 0; for (const [r, w] of sources) v += w * d.F[r]; d.H[row] = v; }
      if (!held[s]) continue;
      driveDerivative(model, ws, 'S', s, d.S);
      driveDerivative(model, ws, 'SR', s, d.SR); driveDerivative(model, ws, 'Q', s, d.Q);
    }
  }
  // −λ·[S_V·V̇; G_V·V̇; H_V·V̇] + T_V·V̇ for terminal t, the drive's rate in V̂ per second (vdot, per
  // terminal; driveDerivatives taken at ws first)
  function driveRate(ws, t, vdot, lam, box) {
    let v = 0;
    for (let s = 0; s < nt; s++) {
      if (!vdot[s] || (!held[s] && !rateRows.length)) continue;
      const { S: dS, H: dH, SR: dSR, Q: dQ } = dOf[s];
      let w = 0;
      if (held[s]) {
        for (let r = 0; r < n; r++) w -= lam[r] * (rateNow[r] ? dS[r] : dH[r]);
        if (box) { for (const [h, g] of supplies[t]) w += g * dSR[h]; } else w += dQ[t];
      } else for (const { row } of rateRows) w -= lam[row] * dH[row];
      v += w * vdot[s];
    }
    return v;
  }

  // the readings at an evaluated sample x (x.ws at x)
  function read(x, into, vdot = null, parts = null) {
    const ws = x.ws;
    if (vdot) driveDerivatives(ws, vdot);
    for (let t = 0; t < nt; t++) {
      if (mirrored(t) && !(parts && splitByWeight(t))) continue;
      if (t === zeroed) { into[t] = 0; if (parts) { parts.conduction[t] = 0; parts.displacement[t] = 0; } continue; }
      if (!held[t]) {
        const s = sourced[t];
        into[t] = s ? FARADAY * s.nu * (s.c.slot >= 0 ? x.u[s.c.slot] + x.uLo[s.c.slot] : ws.rate[s.c.index]) : NaN;
        if (parts && s && !splitOk[t] && bySupplies[t]) {
          // (λ_Q not found: the split by the terminal's charge balance, its conduction its supplies'
          // rates. Second, since where displacement is a small part of the current λ_Q reads it to its
          // own digits and the difference to ε·|I|: the pinned diode's 5.5e-6 of 100 A/m²)
          let box = 0;
          for (const [h, g] of supplies[t]) box += g * ws.R[h];
          parts.conduction[t] = FARADAY * box;
          parts.displacement[t] = into[t] - parts.conduction[t];
        } else if (parts) {
          let q = NaN;
          if (s && splitOk[t]) {
            q = 0;
            if (nonzero(cQ[t]) && !chargeless[t]) {
              const lq = lambdaQ[t], F = ws.F;
              for (let r = 0; r < n; r++) if (rateNow[r]) q -= lq[r] * F[r];
              if (vdot) q += driveRate(ws, t, vdot, lq, false);
            }
          }
          parts.displacement[t] = FARADAY * q;
          parts.conduction[t] = into[t] - parts.displacement[t];
        }
        continue;
      }
      let box = 0, q = 0;
      for (const [h, g] of supplies[t]) box += g * ws.R[h];
      const lb = lambdaBox[t], lq = lambdaQ[t], F = ws.F;
      for (let r = 0; r < n; r++) if (rateNow[r]) { box -= lb[r] * F[r]; q -= lq[r] * F[r]; }
      if (vdot) { box += driveRate(ws, t, vdot, lb, true); q += driveRate(ws, t, vdot, lq, false); }
      into[t] = FARADAY * (box + q);
      if (parts) { parts.conduction[t] = FARADAY * box; parts.displacement[t] = FARADAY * q; }
    }
    if (mirror) {
      const t = mirror.held;
      let sum = 0;
      for (const s of mirror.sources) sum += into[s];
      into[t] = 0 - sum; // (+0 where they sum to zero)
      // (its split: displacement through its weight, read above, conduction the rest; a terminal that
      // stores nothing passes conduction alone; where λ was lost, unread)
      if (parts) {
        if (splitByWeight(t)) parts.conduction[t] = into[t] - parts.displacement[t];
        else { const known = state.ok || chargeless[t]; parts.conduction[t] = known ? into[t] : NaN; parts.displacement[t] = known ? 0 : NaN; }
      }
    }
    return into;
  }

  // ∂I_t/∂x at x (the drive's rate apart, which is first order in nothing a step resolves); and, where
  // gross is given, each entry's gross, Σ of its terms' magnitudes (A/m² per unit of the unknown): the
  // entry is known to a few ε of it. Where the reading is a difference of large terms that cancel at every
  // state (a held terminal's Ramo reading that Kirchhoff makes the source's, its rows' partials 1e4 a
  // thermal unit cancelling), the entry is that rounding, not a slope (advance.js errorsAt)
  let mirrorGrad = null, mirrorGross = null;
  function gradient(x, t, into, gross = null) {
    if (mirrored(t)) {
      const one = (mirrorGrad ??= new Float64Array(n)), oneGross = gross && (mirrorGross ??= new Float64Array(n));
      into.fill(0);
      if (gross) gross.fill(0);
      for (const s of mirror.sources) {
        gradient(x, s, one, oneGross);
        for (let k = 0; k < n; k++) into[k] -= one[k];
        if (gross) for (let k = 0; k < n; k++) gross[k] += oneGross[k];
      }
      return into;
    }
    into.fill(0);
    if (gross) gross.fill(0);
    if (t === zeroed) return into;
    const ws = x.ws;
    if (!held[t]) {
      const s = sourced[t];
      if (!s) return into;
      if (s.c.slot >= 0) { into[s.c.slot] = FARADAY * s.nu; if (gross) gross[s.c.slot] = Math.abs(FARADAY * s.nu); }
      else s.c.inputs.forEach((input, k) => { const f = input.form, w = FARADAY * s.nu * ws.slopes[s.c.offset + k]; for (let j = 0; j < f.slots.length; j++) { into[f.slots[j]] += w * f.weights[j]; if (gross) gross[f.slots[j]] += Math.abs(w * f.weights[j]); } });
      return into;
    }
    stencilGradient(S.Jr, ws.coefJr, (h) => (terminalOf[h] === t ? gaugeOf[h] : 0), into, gross);
    const lam = lambda[t];
    stencilGradient(S.J, ws.coefJ, (r) => (rateNow[r] ? -lam[r] : 0), into, gross);
    for (let k = 0; k < n; k++) into[k] *= FARADAY;
    if (gross) for (let k = 0; k < n; k++) gross[k] *= FARADAY;
    return into;
  }

  // the reading's own rounding at x: each rate it sums is good to a few ε of its gross
  function rounding(x, t) {
    if (!held[t] || mirrored(t) || t === zeroed) return 0;
    const ws = x.ws, lam = lambda[t];
    let v = 0;
    for (const [h, g] of supplies[t]) v += Math.abs(g) * ws.scaleR[h];
    for (let r = 0; r < n; r++) if (rateNow[r]) v += Math.abs(lam[r]) * ws.scale[r];
    return 8 * Number.EPSILON * FARADAY * v;
  }

  return { refresh, read, gradient, rounding, held, sourced, lambda, state, zeroed };
}
