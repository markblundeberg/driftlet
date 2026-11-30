// Physical rows for one BE or variable-step BDF2 solve. For balance rows, and a current- or
// resistance-driven terminal's row (its storage its supplies' storage and its charge Q), the
// residual is a·(S_new − S_old) − b·(S_old − S_older) + h·F_new. All other rows keep F_new. A
// conserved combination with a terminal's charge in it moves by h·Σ w·I/F where that current is held.
// At convergence audit Kirchhoff, conserved amounts, the individual stretch/process budgets
// and flux cuts with precisely the same time weights. Current readback includes held box
// storage and the terminal's Gauss/plate change; each shared face tie's flux (ties, in
// the face list's order) is read from a side's balance with the same storage change. The
// equation owns reusable work arrays.
// A stalled fixed step can retry with an equivalent island row. Its residual sums the
// weighted storage increments and the net channel rates, cancelling internal transfers
// before multiplying by the step length. A current- or resistance-driven terminal's row is read at
// a cut the same way (terminal-cuts.js: cutEquation, its cut chosen at the first step's state;
// at the contact box a 1% step of a reverse diode's held current stalled at a 100 s step). The
// final audit still uses the physical rows.
// Beside a conductor, each Gauss row is read as its change over the step (each displacement's and
// store's a stable difference, storage.js): its round-off is ε of what the step changes, not of the
// charge it holds, and the start's own Gauss residual (within Newton's floor, ~1e-20 mol/m²) is
// carried, not repaired. The electrolyte behind a metal is tied to its contact by the metal's
// conductance alone, h·g in the step's rows: its φ̂ is fixed by the island's charge balance. Summed
// from absolute charges, that balance jittered by ~1e-20 mol/m² from one iterate to the next, and
// at h below ~1e-4 of the metal's RC that was a correction of ~1e-2 V_T Newton never got under
// stepTol (the hold of the blocking cell at zero charge, every step at σ ≤ 1 S/m); repairing the
// start's residual instead pushed it through the metal in one step, a kick of the island's φ̂ ∝ 1/h
// that the error estimate refused (a start on the Fe cell's far leg, its edge box depleted, its
// first step 1.6e-23 s).
import { compileOperator } from './operator.js';
import { affineChange } from './storage.js';
import { islandBorder, islandsOf } from './linear-analysis.js';
import { form } from './forms.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { levelFloor, pairResolution, rowFloor } from './row-floor.js';
import { tieReader } from './ties.js';
import { terminalCuts, chooseCuts, cutTransform, cutPins } from './terminal-cuts.js';

const EPS = Number.EPSILON;
const rateAt = (x, c) => c.slot < 0 ? x.ws.rate[c.index] : x.u[c.slot] + x.uLo[c.slot];

// Gauss rows' contributors (each charge channel's end and each store booked there, with its weight
// in the row), where the device has a conductor's face (a signed store on a balance row); null
// elsewhere, or where a contributor's change isn't a stable difference (a law with no change).
function gaussIncrements(L) {
  if (!L.stores.some((st) => st.law.signed && st.row >= 0 && st.row < L.n)) return null;
  const out = new Map();
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'gauss') out.set(r, { row: r, channels: [], stores: [] });
  for (const c of L.channels) {
    for (const e of c.ends) {
      const g = out.get(e.row);
      if (!g) continue;
      if (c.slot < 0 && typeof c.law?.change !== 'function') return null;
      g.channels.push([c, -e.nu]);
    }
  }
  for (const st of L.stores) if (st.charge !== 0 && out.has(st.gauss)) out.get(st.gauss).stores.push([st, -st.charge]);
  return [...out.values()];
}

export function stepEquation(model, drive, changes, opts, diagnostics) {
  const L = model.layout, D = model.facts;
  const { n, nRows, stencils: S } = L;
  // (a terminal's row, where its voltage is an unknown, is a rate row with storage, as a balance; so
  // is a state's, a gate's)
  const balance = Uint8Array.from(L.rowKind, (kind) => Number(kind === 'balance' || kind === 'terminal' || kind === 'state'));
  const terminalRows = [];
  L.terminalSlot.forEach((ts, t) => {
    if (ts < 0) return;
    const supplies = [...L.readbacks.filter((rb) => rb.kind === 'supply' && rb.terminal === t).map((rb) => [rb.index, rb.gauge]), ...L.terminalFold[t]];
    const storing = [];
    S.M.forEach((st, j) => { if (st.scatter.slots.length === 1 && st.scatter.slots[0] === ts) storing.push([j, st.scatter.weights[0] * st.form.weights.reduce((q, w) => q + Math.abs(w), 0)]); });
    terminalRows.push({ ts, t, supplies, storing });
  });
  // Every compiled J stencil has homogeneous scatter (a particle channel, a charge channel,
  // or a single algebraic row). Continuity alone gets weight h, even when h is tiny.
  const dynamic = Uint8Array.from(S.J, (term) => {
    const b = balance[term.scatter.slots[0]];
    if (term.scatter.slots.some((r) => balance[r] !== b)) throw new RangeError('advance: mixed rows in a Jacobian scatter');
    return b;
  });
  const plan = compileOperator({ sizes: L.sizes, border: L.border, J: S.J, M: S.M });
  const bounds = { J: new Float64Array(S.J.length), M: null, b: 1 };
  const F = new Float64Array(n), scale = new Float64Array(n), sensitivity = new Float64Array(n);
  const amount = new Float64Array(L.stores.length), previousAmount = new Float64Array(amount.length);
  const plate = new Float64Array(D.nt), previousPlate = new Float64Array(D.nt);
  const acc = new Float64Array(2), compensation = new Float64Array(n);
  const rowStorage = new Float64Array(nRows), storageGross = new Float64Array(nRows);
  const rowStorageDrift = new Float64Array(nRows), source = new Float64Array(n), sourceDrift = new Float64Array(n);
  const sourceGross = new Float64Array(n), cutRate = new Float64Array(n), cutDrift = new Float64Array(n);
  const stretchHi = new Float64Array(D.ns), stretchLo = new Float64Array(D.ns);
  const stretchDrift = new Float64Array(D.ns), stretchGross = new Float64Array(D.ns);
  const stretchAmount = new Float64Array(D.ns);
  const channelDrift = new Float64Array(L.channels.length);
  const current = new Float64Array(D.nt), supply = new Float64Array(D.nt), displacement = new Float64Array(D.nt);
  // Terminal-current round-off from the Gauss ledger, in A/m².
  let currentFloor = 0, currentResolution = 0;
  const conserved = drive.conserved.map(sparse), kinds = drive.terminalKinds ?? drive.kinds;
  const processes = [];
  for (const g of drive.groups) {
    for (let k = 0; k < g.combinations.length; k++) {
      processes.push({
        name: g.key, weights: sparse(g.weights[k]),
        channels: g.members.flatMap(({ channel }, j) => g.combinations[k][j] ? [[channel, g.combinations[k][j]]] : []),
      });
    }
  }
  const ties = tieReader(model);
  // each Gauss row's contributions, for its increment beside a conductor (null: read absolute)
  const gaussIncrement = gaussIncrements(L);
  const incrementAcc = new Float64Array(2), incrementAcc2 = new Float64Array(2), storeChange = new Float64Array(L.stores.length);
  const changeInputs = Array.from({ length: L.arity + 1 }, (_, k) => new Float64Array(k));
  let old, h, a, b;

  function sparse(w) {
    return w.flatMap((v, s) => v ? [[s, v]] : []);
  }

  // A channel's change under the final Newton correction; scale the correction's rounding
  // against that channel's inputs rather than the fastest process in the block.
  function motion(c, ws, delta) {
    if (c.slot >= 0) return Math.abs(delta[c.slot]);
    acc.fill(0);
    let gross = 0, sensitivity = 0;
    for (let k = 0; k < c.inputs.length; k++) {
      const f = c.inputs[k].form;
      for (let j = 0; j < f.slots.length; j++) {
        const weight = ws.slopes[c.offset + k] * f.weights[j];
        addTerm(acc, weight, delta[f.slots[j]], 0);
        gross += Math.abs(weight * delta[f.slots[j]]);
        sensitivity += Math.abs(weight);
      }
    }
    return Math.abs(acc[0] + acc[1]) + 8 * EPS * gross + levelFloor(sensitivity, pairResolution);
  }

  function residual(x) {
    changes(old, x, amount, plate);
    if (gaussIncrement) storeChange.set(amount);
    compensation.fill(0);
    rowStorage.fill(0);
    storageGross.fill(0);
    for (const st of L.stores) {
      const row = st.row;
      if (row < 0) continue;
      const j = st.index, next = a * amount[j], past = b * previousAmount[j];
      rowStorage[row] += next - past;
      storageGross[row] += Math.abs(next) + Math.abs(past);
      amount[j] = next - past;
    }
    // a terminal's row: its supplies' storage changes and its charge's, by the same time formula
    for (const { ts, t, supplies } of terminalRows) {
      let d = 0, gross = Math.abs(a * plate[t]) + Math.abs(b * previousPlate[t]);
      for (const [r, g] of supplies) { d += g * rowStorage[r]; gross += Math.abs(g) * storageGross[r]; }
      rowStorage[ts] = d + (a * plate[t] - b * previousPlate[t]);
      storageGross[ts] = gross;
    }
    const { ws } = x;
    for (let r = 0; r < n; r++) {
      const w = balance[r] ? h : 1;
      F[r] = w * ws.Fhi[r];
      compensation[r] = w * ws.Flo[r];
      scale[r] = w * ws.scale[r] + storageGross[r];
      sensitivity[r] = w * ws.rowJ[r];
    }
    if (gaussIncrement) {
      for (const { row, channels, stores } of gaussIncrement) {
        const acc2 = incrementAcc;
        acc2[0] = 0; acc2[1] = 0;
        for (const [c, w] of channels) addTerm(acc2, w, channelChange(c, x), 0);
        for (const [st, w] of stores) addTerm(acc2, w, storeChange[st.index], 0);
        F[row] = acc2[0]; compensation[row] = acc2[1];
      }
    }
    for (const st of L.stores) {
      if (st.row < 0 || st.row >= n) continue;
      const r = st.row;
      acc[0] = F[r]; acc[1] = compensation[r];
      const j = st.index;
      // Keep the storage increment's cancellation with F. The identities use it too.
      addTerm(acc, 1, amount[j], 0);
      F[r] = acc[0]; compensation[r] = acc[1];
      for (let k = 0; k < st.inputs.length; k++) {
        const f = st.inputs[k].form;
        for (let i = 0; i < f.slots.length; i++) {
          sensitivity[r] += a * Math.abs(ws.slopes[st.offset + k] * f.weights[i]);
        }
      }
    }
    for (const { ts, storing } of terminalRows) {
      acc[0] = F[ts]; acc[1] = compensation[ts];
      addTerm(acc, 1, rowStorage[ts], 0);
      F[ts] = acc[0]; compensation[ts] = acc[1];
      for (const [j, w] of storing) sensitivity[ts] += a * Math.abs(ws.coefM[j] * w);
    }
    for (let r = 0; r < n; r++) F[r] += compensation[r];
  }

  // a charge channel's change over the step: a slot's compensated difference, a law's own change
  function channelChange(c, x) {
    if (c.slot >= 0) {
      incrementAcc2.fill(0);
      addTerm(incrementAcc2, 1, x.u[c.slot], x.uLo[c.slot]);
      addTerm(incrementAcc2, -1, old.u[c.slot], old.uLo[c.slot]);
      return incrementAcc2[0] + incrementAcc2[1];
    }
    const dx = changeInputs[c.inputs.length];
    for (let k = 0; k < dx.length; k++) dx[k] = affineChange(c.inputs[k], old, x, incrementAcc2);
    return c.law.change(c.params, dx, old.ws.rate[c.index], x.ws.rate[c.index]);
  }

  function coefficients(ws) {
    for (let j = 0; j < S.J.length; j++) bounds.J[j] = ws.coefJ[j] * (dynamic[j] ? h : 1);
    bounds.M = ws.coefM;
    bounds.b = a;
    return bounds;
  }

  // Rows transformed for a step: island rows (a stalled fixed step's retry) and each current- or
  // resistance-driven terminal's row read at a cut (terminal-cuts.js), its residual the w-sum of the
  // step's rows: h times the net rates of the channels the sum leaves, and the weighted storage
  // changes (the cut side's stores, the terminal's supplies and its charge), compensated.
  function rowEquation(ws, withIslands) {
    const islands = withIslands ? islandsOf(L, ws, new Set(), 1e-8) : [];
    const cuts = chooseCuts(model, cutTerminals, ws, n + islands.length);
    if (!islands.length && !cuts.length) return null;
    const { transform: islandT, pins: islandPins } = islandBorder(n, 0, islands), cutT = cutTransform(cuts);
    const transform = (sc) => islandT(cutT(sc));
    const lift = list => list.map(st => ({ ...st, scatter: transform(st.scatter) }));
    const J = lift(S.J), M = lift(S.M), nb = islands.length + cuts.length;
    const bordered = compileOperator({ sizes: L.sizes, border: L.border + nb, J, M, fixed: [...islandPins, ...cutPins(cuts)] });
    const finalF = new Float64Array(bordered.size), finalScale = new Float64Array(bordered.size);
    const finalSensitivity = new Float64Array(bordered.size);
    const terms = Array.from({ length: nb }, () => ({ channels: [], stores: [], J: [], M: [] }));
    const member = new Int32Array(n).fill(-1);
    islands.forEach(({ rows }, i) => { for (const r of rows) member[r] = i; });
    for (const st of L.stores) if (st.row >= 0 && st.row < n && member[st.row] >= 0) terms[member[st.row]].stores.push(st);
    for (const channel of L.channels) {
      if (channel.carries !== 'species') continue;
      const sc = islandT(form(channel.rows, channel.nu));
      sc.slots.forEach((r, j) => { if (r >= n) terms[r - n].channels.push([channel, -sc.weights[j]]); });
    }
    // a cut's row: its channels' net weights, and its weighted storage rows (each row's stores, the
    // terminal's charge apart)
    cuts.forEach((cut, k) => {
      const t = terms[islands.length + k];
      t.channels = cut.channels;
      t.rows = new Map();
      for (const st of L.stores) {
        if (st.row < 0 || st.row === cut.ts) continue;
        const w = cut.residualWeight(st.row);
        if (w !== 0) { t.stores.push([st, w]); t.rows.set(st.row, w); }
      }
    });
    function collect(list, part, weight) {
      list.forEach(({ scatter }, j) => scatter.slots.forEach((r, k) => {
        if (r >= n) terms[r - n][part].push([j, Math.abs(scatter.weights[k]) * weight(j)]);
      }));
    }
    collect(J, 'J', j => S.normJ[j]);
    collect(M, 'M', j => M[j].form.weights.reduce((sum, w) => sum + Math.abs(w), 0));
    return {
      size: bordered.size, F: finalF, scale: finalScale, sensitivity: finalSensitivity,
      replaced: { rows: [...islands.map(({ pin }) => pin), ...cuts.map((cut) => cut.ts)], F, scale, sensitivity },
      rowName: r => r < n ? L.keys[r] : r < n + islands.length ? `the island of ${L.keys[islands[r - n].pin]}`
        : `${cuts[r - n - islands.length].terminal}'s current at its cut`,
      cuts: cuts.map((cut) => ({ terminal: cut.terminal, between: [cut.at, cut.at + 1] })),
      bind: x => bordered.bind(coefficients(x.ws)),
      check,
      residual(x) {
        residual(x);
        finalF.set(F); finalScale.set(scale); finalSensitivity.set(sensitivity);
        islands.forEach(({ pin, rows }, i) => {
          const t = terms[i], row = n + i;
          let gross = 0, response = 0;
          acc.fill(0);
          for (const st of t.stores) addTerm(acc, 1, amount[st.index], 0);
          for (const r of rows) gross += storageGross[r];
          for (const [c, w] of t.channels) {
            const rate = c.slot < 0 ? x.ws.rate[c.index] : x.u[c.slot];
            const low = c.slot < 0 ? 0 : x.uLo[c.slot];
            addTerm(acc, h * w, rate, low);
            gross += h * Math.abs(w * rate);
          }
          for (const [j, w] of t.J) response += h * w * Math.abs(x.ws.coefJ[j]);
          for (const [j, w] of t.M) response += a * w * Math.abs(x.ws.coefM[j]);
          finalF[pin] = finalScale[pin] = 0; finalSensitivity[pin] = 1;
          finalF[row] = acc[0] + acc[1]; finalScale[row] = gross; finalSensitivity[row] = response;
        });
        cuts.forEach((cut, k) => {
          const t = terms[islands.length + k], row = cut.row;
          let gross = 0, response = 0;
          acc.fill(0);
          for (const [st, w] of t.stores) addTerm(acc, w, amount[st.index], 0);
          for (const [r, w] of t.rows) gross += Math.abs(w) * storageGross[r];
          const dq = a * plate[cut.t] - b * previousPlate[cut.t];
          addTerm(acc, 1, dq, 0);
          gross += Math.abs(a * plate[cut.t]) + Math.abs(b * previousPlate[cut.t]);
          for (const [c, w] of t.channels) {
            const rate = c.slot < 0 ? x.ws.rate[c.index] : x.u[c.slot];
            const low = c.slot < 0 ? 0 : x.uLo[c.slot];
            addTerm(acc, h * w, rate, low);
            gross += h * Math.abs(w * rate);
          }
          for (const [j, w] of t.J) response += h * w * Math.abs(x.ws.coefJ[j]);
          for (const [j, w] of t.M) response += a * w * Math.abs(x.ws.coefM[j]);
          finalF[cut.ts] = finalScale[cut.ts] = 0; finalSensitivity[cut.ts] = 1;
          finalF[row] = acc[0] + acc[1]; finalScale[row] = gross; finalSensitivity[row] = response;
        });
      },
    };
  }
  // a stalled fixed step's retry: island rows (with the cuts), where there are islands
  const islandEquation = (ws) => (islandsOf(L, ws, new Set(), 1e-8).length ? rowEquation(ws, true) : null);
  // the step's rows where a terminal's row is read at a cut: made once, at the first step's state
  const cutTerminals = terminalCuts(model);
  let cutEq;
  const cutEquation = (ws) => (cutTerminals.length ? (cutEq ??= rowEquation(ws, false)) : null);

  function check(x, correction) {
    const { ws } = x;
    stretchHi.fill(0); stretchLo.fill(0); stretchDrift.fill(0); stretchGross.fill(0); stretchAmount.fill(0);
    rowStorageDrift.fill(0); source.fill(0); sourceGross.fill(0); sourceDrift.fill(0);
    let mobile = 0, bulkCharge = 0, chargeGross = 0, mobileGross = 0, mobileDrift = 0;
    for (const st of L.stores) {
      if (st.row < 0) continue;
      const j = st.index, row = st.row, d = amount[j], s = row < n ? D.stretches.id[row] : -1;
      // The amount can move at the resolution of its compensated activity even
      // when both the increment and the computed correction vanish.
      let drift = levelFloor(a * Math.abs(ws.amount[j]) + (a + b) * Math.abs(old.ws.amount[j]), pairResolution);
      for (let k = 0; k < st.inputs.length; k++) {
        const f = st.inputs[k].form;
        let dInput = 0;
        for (let i = 0; i < f.slots.length; i++) dInput += f.weights[i] * correction[f.slots[i]];
        drift += a * Math.abs(ws.slopes[st.offset + k] * dInput);
      }
      rowStorageDrift[row] += drift;
      if (s >= 0) {
        acc[0] = stretchHi[s]; acc[1] = stretchLo[s];
        addTerm(acc, 1, d, 0);
        stretchHi[s] = acc[0]; stretchLo[s] = acc[1];
        stretchGross[s] += Math.abs(d);
        stretchAmount[s] += Math.abs(ws.amount[j]);
        stretchDrift[s] += drift;
        mobile += st.charge * d;
        mobileGross += Math.abs(st.charge * d);
        mobileDrift += Math.abs(st.charge) * drift;
      }
      // All physical species storage, held or solved, enters Gauss.
      bulkCharge += st.charge * d;
      chargeGross += Math.abs(st.charge) * storageGross[row];
    }

    for (const weights of conserved) {
      acc.fill(0);
      let size = 0, floor = 0;
      for (const [s, w] of weights) {
        if (s >= D.ns) {
          // a terminal's charge, where a held current leaves it in the combination: its change, less
          // what the held current brought in over the step (h·I/F, the drive sample)
          const t = s - D.ns, dq = a * plate[t] - b * previousPlate[t];
          addTerm(acc, w, dq, 0);
          if (kinds[t] === 'I') addTerm(acc, -w * h, x.V[t], 0);
          size += Math.abs(w) * (Math.abs(dq) + Math.abs(h * x.V[t]) + Math.abs(x.ws.Q[t]));
          // (held there by the terminal's row, solved to Newton's floor, not by a cancellation)
          const ts = L.terminalSlot[t];
          if (ts >= 0) floor += Math.abs(w) * rowFloor(scale[ts], sensitivity[ts], opts.rowTol, opts.levelTol);
          continue;
        }
        addTerm(acc, w, stretchHi[s], stretchLo[s]);
        size += Math.abs(w) * stretchAmount[s];
      }
      const gap = Math.abs(acc[0] + acc[1]);
      if (!(gap <= 128 * EPS * size + floor + Number.MIN_VALUE)) return 'a conserved combination moved beyond round-off';
      diagnostics.conservationError = Math.max(diagnostics.conservationError, size ? gap / size : 0);
    }
    for (const c of L.channels) channelDrift[c.index] = c.carries === 'species' ? h * motion(c, ws, correction) : 0;
    for (const { channel: c } of D.columns) {
      const transfer = h * rateAt(x, c);
      for (let j = 0; j < c.rows.length; j++) {
        const r = c.rows[j], weight = c.nu[j];
        source[r] += weight * transfer;
        sourceGross[r] += Math.abs(weight * transfer);
        sourceDrift[r] += Math.abs(weight) * channelDrift[c.index];
      }
    }
    for (let r = 0; r < n; r++) {
      source[r] -= rowStorage[r];
      sourceGross[r] += storageGross[r];
      sourceDrift[r] += rowStorageDrift[r];
    }

    for (const chain of D.chains) {
      if (!chain) continue;
      const { rows, edges } = chain, m = edges.length;
      let best = 0;
      for (let k = 0; k < m; k++) {
        let v = 0, drift = 0;
        for (const { channel: c, sign } of edges[k]) {
          const flux = h * rateAt(x, c);
          v += sign * flux;
          drift += Math.abs(sign) * (channelDrift[c.index] + 8 * EPS * Math.abs(flux));
        }
        cutRate[k] = v; cutDrift[k] = drift;
        if (drift < cutDrift[best]) best = k;
      }
      for (let direction = -1; direction <= 1; direction += 2) {
        let sourceSum = 0, gross = 0, drift = 0;
        for (let k = best + direction; k >= -1 && k <= m; k += direction) {
          const r = rows[direction < 0 ? k + 1 : k];
          sourceSum += source[r];
          gross += sourceGross[r];
          drift += sourceDrift[r];
          const endpoint = k < 0 || k === m;
          const flow = endpoint ? 0 : cutRate[k], error = endpoint ? 0 : cutDrift[k];
          const gap = Math.abs(direction * (flow - cutRate[best]) - sourceSum);
          if (!(gap <= opts.balanceTol * (Math.abs(flow) + Math.abs(cutRate[best]) + gross)
            + 10 * (error + cutDrift[best] + drift) + Number.MIN_VALUE)) {
            return `the storage and flux at a cut of ${L.keys[rows[0]]} do not balance`;
          }
        }
      }
    }
    for (const rows of D.stretches.lists) {
      acc.fill(0);
      let gross = 0, drift = 0;
      for (const r of rows) {
        addTerm(acc, 1, source[r], 0);
        gross += sourceGross[r]; drift += sourceDrift[r];
      }
      if (!(Math.abs(acc[0] + acc[1]) <= opts.balanceTol * gross + 10 * drift + Number.MIN_VALUE)) {
        return `the storage and sources in the stretch of ${L.keys[rows[0]]} do not balance`;
      }
    }
    for (const g of processes) {
      acc.fill(0);
      let gross = 0, drift = 0;
      for (const [s, w] of g.weights) {
        addTerm(acc, w, stretchHi[s], stretchLo[s]);
        gross += Math.abs(w) * stretchGross[s];
        drift += Math.abs(w) * stretchDrift[s];
      }
      for (const [c, w] of g.channels) {
        const v = h * rateAt(x, c);
        addTerm(acc, -w, v, 0);
        gross += Math.abs(w * v); drift += Math.abs(w) * channelDrift[c.index];
      }
      if (!(Math.abs(acc[0] + acc[1]) <= opts.balanceTol * gross + 10 * drift + Number.MIN_VALUE)) {
        return `the storage and sources of ${g.name} do not balance`;
      }
    }
    // Charge continuity for the free device, and the difference of its two Gauss ledgers.
    // Held boxes' mobile storage is part of their terminal supply, including in a contact
    // with a capacitor; it must cancel the held charge in the second identity.
    supply.fill(0);
    let supplied = 0, exchangeGross = 0, supplyDrift = 0, sumPlate = 0, net = 0, netGross = 0;
    for (const rb of L.readbacks) {
      if (rb.kind !== 'supply' || !rb.gauge) continue;
      const r = rb.index, f = h * ws.R[r - n], d = rowStorage[r];
      supply[rb.terminal] += rb.gauge * (f + d);
      supplied += rb.gauge * f;
      exchangeGross += Math.abs(rb.gauge * f);
    }
    for (const c of L.channels) {
      for (const { h: rbIndex, nu } of c.readback) {
        const rb = L.readbacks[rbIndex];
        if (rb.kind === 'supply') supplyDrift += Math.abs(rb.gauge * nu) * channelDrift[c.index];
      }
    }
    for (let t = 0; t < D.nt; t++) {
      const dq = a * plate[t] - b * previousPlate[t];
      sumPlate += dq;
      chargeGross += Math.abs(a * plate[t]) + Math.abs(b * previousPlate[t]);
      const through = supply[t] + dq;
      net += through;
      netGross += Math.abs(supply[t]) + Math.abs(dq);
      current[t] = FARADAY * through / h;
      displacement[t] = FARADAY * dq / h;
      supply[t] = FARADAY * supply[t] / h;
      if (!Number.isFinite(current[t]) || !Number.isFinite(displacement[t]) ||
        !Number.isFinite(supply[t])) return 'a terminal current overflows';
    }
    if (!(Math.abs(supplied - mobile) <= opts.balanceTol * (exchangeGross + mobileGross)
      + 10 * (mobileDrift + supplyDrift) + Number.MIN_VALUE)) return 'Kirchhoff does not balance the free boxes and terminal supplies';
    // Difference of near-identical Gauss rows can be smaller than their individual assembly
    // rounding. That floor is in charge units, independent of the step size.
    let gaussRoundoff = 0, gaussDrift = 0;
    for (let r = 0; r < n; r++) {
      if (L.rowKind[r] === 'gauss' || L.rowKind[r] === 'neutrality') {
        gaussRoundoff += EPS * (a * (ws.scale[r] + old.ws.scale[r]) + 2 * b * old.ws.scale[r]);
        gaussDrift += Math.abs(ws.F[r]);
      }
    }
    const chargeFloor = 16 * gaussRoundoff + 2 * (a + b) * gaussDrift + Number.MIN_VALUE;
    currentFloor = FARADAY * chargeFloor / h;
    currentResolution = currentFloor + FARADAY * (mobileDrift + supplyDrift) / h;
    if (!Number.isFinite(currentResolution)) return 'the terminal-current resolution overflows';
    if (!(Math.abs(bulkCharge + sumPlate) <= opts.balanceTol * chargeGross + chargeFloor)) {
      return 'Kirchhoff does not balance the plate and bulk charge changes';
    }
    if (!(Math.abs(net) <= opts.balanceTol * (netGross + exchangeGross + mobileGross)
      + 10 * (mobileDrift + supplyDrift) + chargeFloor)) return 'Kirchhoff does not balance the total terminal currents';
    // each shared tie's flux, read from a side's balance with its stores' change (amount: this
    // step's a·ΔS − b·ΔS_prev per store, from the residual at x)
    if (ties.size) ties.read(ws, amount, h);
    return null;
  }

  return {
    F, scale, sensitivity, current, displacement, supply, ties: ties.value,
    get currentFloor() { return currentFloor; },
    get currentResolution() { return currentResolution; },
    residual, check, islandEquation, cutEquation,
    use(before, older, dt, last) {
      old = before;
      h = dt;
      const q = older ? dt / last : 0;
      a = 1 + q / (1 + q);
      b = q * (q / (1 + q));
      if (older) changes(older, old, previousAmount, previousPlate);
      else { previousAmount.fill(0); previousPlate.fill(0); }
    },
    bind: x => plan.bind(coefficients(x.ws)),
  };
}
