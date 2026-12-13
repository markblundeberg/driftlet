// check(r) for driftlet/kit: is this answer right? Each verdict rests on a second route to the same
// numbers, never on the call's own say-so (1.x's src/checks.js, on 2.0's results).
//
// CONTRACT
//
// check(r, { refine = true, tol = 1e-2, order = true, stability = refine }) → { ok, items, text, gridErrors }. r is a result a
// device's call returned (the result knows its device: api.js ownerOf; a Worker's, driftlet/worker,
// solved again on the device compiled on this thread, owner.local), with a state: a solve's, an
// advance's, a branch's (its end) or a carry's. Anything else is refused by a KitError naming the fix:
// 1.x's check(dev, sol) (two arguments, or a Device), a copy of a result (spread or posted: it no
// longer knows its device), an impedance or stability result (they read the state they were given:
// check that), an unknown option. Items, each { name, ok (true, false, or null: look at it, a
// warning or a check that couldn't be made), summary (one line), details? }:
// - result: the call answered (r.ok), and with a solution: a failed result fails here and nothing
//   else is checked; a carried state (status 'carried') is a start, not a solution, and fails.
// - warnings: r.warnings and the definition's likely unit slips (unitWarnings); null when any but a note (plain-words.js).
// - balance (a steady state): each species' ledger, read from the compiled channels themselves at
//   the state (every feature's: transport, reactions bulk and at faces and ports, light, links),
//   so every way a species is made, used or brought in is a term (the terms sum, exactly, to its solved
//   balance rows' residuals). A compartment is a species' boxes
//   joined by transport and ties (a face it crosses freely, a port's or contact's held level);
//   a face it crosses only by a law (a permeability, a conductance) divides two, its flux a term on
//   each side; each terminal's held boxes supply it (a term, by the terminal's name). The terms
//   sum to zero, to 1e-6 of the largest, wherever anything moves, or within the sum of its rows'
//   floors (row-floor.js, at steady's rtol 1e-11 and atolRT 1e-13: what the solve accepts on them),
//   which is then said; where that floor is above the ledger's own terms the flow can't be told from
//   none, and the item is null, saying so (echem 13 behind 2e7 Ω·m²). A term that isn't a number fails it.
//   A ledger whose terms are all round-off (below 1e-10 of what its channels could carry one way,
//   unless they balance) is at rest; none moving: "nothing flows or reacts (equilibrium)".
// - power (a steady state): the second law's book (probe.js ledger): what the terminals and any light
//   bring in, at the levels they hold, = what the channels dissipate, to 1e-6 of the gross power.
//   Unlike the species ledgers, whose interior transport telescopes away, it weighs every box's
//   balance by its level, so a state that isn't steady inside fails it too.
// - stability (with stability; a steady state): stability()'s verdict at the state's own drive, its leading mode asked for
//   alone. Unstable fails, with how fast the device would leave; undecided is null (contour: true, which can settle it,
//   takes a few times as long as the whole check). It costs about a fifth of a check, so with refine: false, a check cheap
//   enough for every move, it is left out unless asked for.
// - grid (with refine; a steady state): the device regridded twice as fine (dev.regrid: each region
//   that isn't a conductor at half its hmin, hmax, hLeft and hRight, √ of its ratio, twice its
//   minCells; a region given no grid options at its default spacing's halves), r's state carried to
//   it (dev.carry) and solved from there (from cold if that fails and the state holds no conserved
//   amounts other than the definition's cold start's at its drive). Where the finer grid refuses, its
//   drive ramp having run a species toward zero concentration and stalled at a fraction f of r's
//   drive (steady's diagnostics.runaway), r's drive itself changes by 1 − f between the grids: over tol,
//   false (r is the coarser grid's own state, past a limit such as a limiting current that the finer
//   grid stops short of); within it, or any other refusal, null. Where the carry couldn't keep a conserved
//   amount (carry.js rule 2c) the two aren't one state: over tol is null, said (and in order).
//   Compared: every terminal's current and charge, every ledger term (a
//   terminal's supply of each species, each reaction's total, light, face links; a species that doesn't
//   move has a ledger a box, summed over its region, as the text shows them), each floating
//   terminal's voltage (against the span of the terminals' and V_T), each record's stored charge
//   (a region's, a face's layers and surface, a plate's, a port's). Each must agree to tol (relative,
//   1e-2 by default, a plot's accuracy), above floors at round-off (1e-16 of what the species could
//   carry outside metals, and 1e-6 of the largest current, for currents; for a ledger's terms, 1e-6 of
//   that ledger's largest where it moves, of the largest current where it doesn't; a thousandth of the
//   largest charge, and 1e-9 of the gross). The scheme is second order where cells are short against
//   kT/(qE) or the flux is constant across them, so the change estimates about 3/4 of this grid's
//   error; first order where a varying flux drifts through long cells (conditions.js, grid.drift),
//   about half. Nothing above its floor: null, "the grid is unchecked".
//   Beside it, the grid's error as the state itself shows it (grid-error.js, grid-voice.js: Newton once more from
//   the state, refine or not): its worst reading in words, and where it and the change part by over half of the
//   larger, which to believe. Where it is over 2·tol and the change passed, false, whether the two agree (both then say
//   the error is past tol) or part: the change can't see what the
//   coarse grid sampled wrong (a c0 profile's peak between two nodes), and falls short at first order. Where the
//   carry there moved a conserved amount it judges alone, false over 2·tol.
//   details.errors has each reading (grid-voice.js gridReadings); the report's gridErrors the same
//   numbers in the result's shape, null where there is no estimate or it means nothing.
//   In a transient, false where a wall half-box in a cell longer than λ_D screens the wall
//   displacement to within 1%. Otherwise null: only a finer run can judge the whole history.
// - order (with refine and order; a steady state of more than one species): the device with its
//   species listed in reverse (dev.edit), solved cold at r's drive (where r's conserved amounts are a
//   cold start's), or from r carried to it (where they came from a history), against r: each
//   terminal's V and current, each species' amount. Round-off (a µV, 1e-6 of an amount): ok; within a
//   thousand times that: null (a weakly held part not quite steady); beyond: the device solved cold as
//   listed decides, ok: false where it agrees with r (the listing changes the answer), null where it
//   agrees with the reversed one (r is another steady state than a cold solve finds: more than one, or
//   r not steady, which balance and power say).
// - conservation (a stepped state): each conserved combination of the call's drive (facts.js: a
//   stretch's amount, a closed salt's, a terminal's charge with what it exchanges), at the start the
//   call stepped from (its from, or the definition's cold start) and at r, changed by exactly what a
//   current drive prescribes (∫I dt/F, a waveform's integrated by its knots), to 1e-8 of its gross.
//   A drive through a cross-section that isn't planar, prescribed: null.
// ok is every item's ok !== false; text a line per item, marked ok, FAIL or ?.
import { ownerOf, fromAnotherCopy, anotherCopy, waveAt, knots } from './api.js';
import { stateModel } from './carry.js';
import { evaluate, workspace, affine } from './assemble.js';
import { solution } from './readout.js';
import { ledger as powerLedger } from './probe.js';
import { terminalWork } from './dissipation.js';
import { stateFacts, describeCombination } from './facts.js';
import { unitWarnings } from './unit-warnings.js';
import { FARADAY } from './constants.js';
import { floors } from './row-floor.js';
import { finerGrid } from './grid.js';
import { newton, ACCEPTED } from './steady.js';
import { gridError } from './grid-error.js';
import { stability } from './stability.js';
import { fig, written } from './plain-words.js';
import { gridReadings, trustOf, said, unsaid } from './grid-voice.js';
import { KitError, need, isObj, options } from './kit-error.js';

const sig = (v, p = 3) => (v === 0 || !Number.isFinite(v) ? String(v) : Math.abs(v) >= 1e4 || Math.abs(v) < 1e-2 ? v.toExponential(p - 1) : String(+v.toPrecision(p)));
const STATE_KINDS = ['solve', 'advance', 'branch', 'carry'];

const ONE_X = "check takes a result in 2.0: check(r) (1.x's check(dev, sol) took the device and its solution; a 2.0 result knows its device)";
/**
 * One verdict of check(r): ok true, false, or null (look at it: a warning, or a check that couldn't
 * be made), a one-line summary, and its numbers.
 * @typedef {{ name: string, ok: boolean | null, summary: string, details?: { lines?: string[], [detail: string]: unknown } }} CheckItem
 */
/**
 * How far each reading of a steady state is off on its grid, in the result's own shape: the grid's value
 * less the continuum's, estimated from the state. trust 'about' (the error) or 'at least' (it falls short of it);
 * each error in the reading's unit: V (V), current (A/m²), charge (C/m²), supply and total (mol/(m²·s)).
 * @typedef {object} GridErrors
 * @property {'about' | 'at least'} trust
 * @property {Record<string, { V: number, current: number, charge: number, supply: Record<string, number> }>} terminals
 * @property {{ total: number }[]} bulkReactions
 * @property {Record<string, { total: number }>} light
 * @property {Record<string, { rates: { total: number }[] }>} interfaces by 'A|B', each reaction's
 */
/**
 * check(r)'s report: ok where no item failed, the items, a line per item (ok, FAIL or ?), and the grid's
 * error in each reading of a steady state (null where it isn't estimated; the grid item says why).
 * @typedef {{ ok: boolean, items: CheckItem[], text: string, gridErrors: GridErrors | null }} CheckReport
 */
/**
 * Is this answer right? Each verdict on a second route: the species ledgers and the second law's
 * book at a steady state, the device regridded twice as fine with the state carried there, its
 * species listed in reverse; a transient's conserved amounts against the call's start.
 * @overload
 * @param {import('./types.js').SolveResult | import('./types.js').AdvanceResult | import('./types.js').BranchResult | import('./types.js').CarryResult} r
 *   a result a device's call returned (not a copy: it must know its device)
 * @param {{ refine?: boolean, tol?: number, order?: boolean, stability?: boolean }} [opts] refine true, tol 1e-2, order true, stability refine's by default
 * @returns {CheckReport}
 */
/** @param {any} r @param {any} [opts] */
export function check(r, opts) {
  need(arguments.length <= 2 && !(isObj(r) && typeof r.solve === 'function' && r.kind === undefined), ONE_X);
  need(isObj(r) && typeof r.kind === 'string', "check takes a result in 2.0: check(r), r = dev.solve(…) (or an advance's, a branch's, a carry's)");
  need(opts === undefined || isObj(opts), ONE_X);
  options('check', opts, ['refine', 'tol', 'order', 'stability']);
  const { refine = true, tol = 1e-2, order = true, stability: settles = refine } = opts ?? {};
  need(typeof refine === 'boolean' && typeof order === 'boolean' && typeof settles === 'boolean', 'check: refine, order and stability are true or false');
  need(typeof tol === 'number' && tol > 0 && Number.isFinite(tol), `check: tol is a relative tolerance > 0 (1e-2 by default), got ${tol}`);
  need(!['impedance', 'stability'].includes(r.kind), `check: a${r.kind === 'impedance' ? 'n' : ''} ${r.kind} result reads the state it was given and holds none: check that state's result (the solve it came from)`);
  need(STATE_KINDS.includes(r.kind), `check: a '${r.kind}' result: check reads a solve's, an advance's, a branch's or a carry's`);
  const owner = ownerOf(r);
  if (!owner && fromAnotherCopy(r)) throw new KitError(anotherCopy('check', r));
  need(owner, `check: this ${r.kind} result is a copy (spread, cloned or posted), which no longer knows its device: check the result the call returned`);

  const items = [];
  let estimate = null;
  const out = () => {
    const ok = items.every((it) => it.ok !== false);
    const mark = (it) => (it.ok === true ? 'ok  ' : it.ok === false ? 'FAIL' : '?   ');
    const text = items.map((it) => `${mark(it)} ${it.name}: ${it.summary}${it.details?.lines?.length ? `\n${it.details.lines.map((l) => `       ${l}`).join('\n')}` : ''}`).join('\n');
    return { ok, items, text, gridErrors: estimate?.errors ?? null };
  };
  if (!r.ok) {
    items.push({ name: 'result', ok: false, summary: `the ${r.kind} failed, so there is no answer to check: ${r.reason}` });
    items.push(warningsItem(r, owner));
    return out();
  }
  // (a state is read on its own drive's variant of the device: a held current's terminal V is an unknown
  // of its own layout; read on the voltage-held one, a solve at I read every ledger "not steady")
  const state = r.state, model = variantOf(owner.model, state);
  const status = state?.status;
  if (status === 'carried' || status === 'initial') {
    items.push({ name: 'result', ok: false, summary: `${status === 'carried' ? "a carried state is a start, not a solution" : 'an initial state is a start, not a solution'}: solve or advance from it (dev.solve({ from: r })), then check that` });
    items.push(warningsItem(r, owner));
    return out();
  }
  const steady = status === 'steady';
  const stopped = r.done === false ? ` (its budget stopped it short of ${r.kind === 'advance' ? 'to' : 'its end'}: the state it reached is checked)` : '';
  items.push({ name: 'result', ok: true, summary: `${steady ? 'a steady state' : `a transient at t = ${sig(state.time ?? 0)} s`}, ${r.kind === 'branch' ? "the branch's last point" : `the ${r.kind}'s`}${stopped}` });
  items.push(warningsItem(r, owner));

  const sol = solution(model, state);
  if (steady) {
    const book = balance(model, state, sol);
    items.push(book.item);
    items.push(power(model, state));
    if (settles) items.push(staying(owner.model, state));
    estimate = gridEstimate(owner, model, state);
    if (refine) {
      const finer = {}, item = gridCheck(owner, r, sol, book, tol, finer), errors = estimate.trust !== 'none' && estimate.readings, said = compared(estimate, finer, tol, item.ok === false);
      items.push({ ...item, ...(said.fails && item.ok !== false && { ok: false }), summary: item.summary + said.words, ...(errors && { details: { ...item.details, errors } }) });
    }
    if (refine && order && model.spec.species.length > 1) items.push(orderCheck(owner, r, sol, book));
  } else {
    items.push(conservation(owner, r));
    const wall = refine && sol.warnings.find((w) => w.code === 'grid.debye' && w.boxed), front = refine && sol.warnings.find((w) => w.code === 'grid.front');
    if (wall) items.push({ name: 'grid', ok: false, summary: `${wall.where}: the wall half-cell alone screens the wall charge to within 1% in a cell ${sig(wall.resolution, 3)} Debye lengths wide. Rerun with hmin well below ${sig(wall.debye, 3)} m to resolve the layer` });
    else if (front) items.push({ name: 'grid', ok: false, summary: `${front.where}: ${front.species}'s front is still inside the first cell, ${sig(front.cell, 3)} m long, so the flux there isn't resolved at this moment. Rerun with a finer hmin, or judge it once the front is a few cells deep` });
    else if (refine) items.push({ name: 'grid', ok: null, summary: 'not checked in a transient: its answer depends on its whole run, so run it again on a grid twice as fine (dev.regrid, hmin and hmax halved) with a tighter rtol, and compare' });
  }
  return out();
}

const variantOf = (model, state) => stateModel(model, state) ?? model;
// the largest of f over a list, as a loop (a spread of a list the grid sets into Math.max overflows the
// stack past ~1e5: test/guards.test.js); f(x, k), NaN passed over, from where nothing is larger
function maxOf(xs, f = (x) => x, from = -Infinity) {
  let m = from, k = 0;
  for (const x of xs) { const v = f(x, k++); if (v > m) m = v; }
  return m;
}
// the span of a result's terminal voltages, V: the scale a voltage is read against, whatever is 0 V
function spanOf(s) {
  let hi = -Infinity, lo = Infinity;
  for (const t of Object.values(s.terminals ?? {})) if (Number.isFinite(t.V)) { hi = Math.max(hi, t.V); lo = Math.min(lo, t.V); }
  return hi >= lo ? hi - lo : 0;
}

// --- warnings: the result's and the definition's unit slips, each once
function warningsItem(r, owner) {
  const seen = new Set(), list = [];
  for (const w of [...(r.warnings ?? []), ...unitWarnings(owner.device.definition)]) {
    const key = w.detail ?? w.message;
    if (seen.has(key)) continue;
    seen.add(key);
    list.push(w);
  }
  const said = list.filter((w) => !w.note), notes = list.filter((w) => w.note), words = (of) => of.map(written).join(' · ');
  return { name: 'warnings', ok: said.length === 0 ? true : null, summary: (said.length === 0 ? 'none' : `${said.length}: ${words(said)}`) + (notes.length ? ` (and to note: ${words(notes)})` : ''), details: { warnings: list } };
}

// --- the species ledgers, from the compiled channels at the state
const units = (model) => (model.spec.geometry?.type && model.spec.geometry.type !== 'planar' ? { rate: 'mol/s', current: 'A', charge: 'C', amount: 'mol' } : { rate: 'mol/(m²·s)', current: 'A/m²', charge: 'C/m²', amount: 'mol/m²' });

function evaluated(model, state) {
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model));
  return { ws, Vhat };
}

// A channel's rate (its own, before its ends' ν and scale) and what it carries one way, the scale its
// net rate is round-off of: for a law of an affinity a (in RT), the larger of |r|, |∂r/∂a| (a
// Butler–Volmer face's or a conductance's one-way rates, near equilibrium) and, where r has a finite
// limit f as a → ∞ (mass action, a permeability: r = f − b), f and f − r; with no law (a tie's
// multiplier) or none of an affinity (a light), |r|.
function channelRates(model, state, ws, Vhat) {
  const L = model.layout, acc = new Float64Array(2);
  const rate = new Float64Array(L.channels.length), gross = new Float64Array(L.channels.length);
  for (const c of L.channels) {
    const r = c.slot >= 0 ? state.u[c.slot] + state.uLo[c.slot] : ws.rate[c.index];
    rate[c.index] = r;
    let g = Math.abs(r);
    if (c.law && c.affinity && c.inputs?.length) {
      const x = c.inputs.map((q) => affine(q, state.u, state.uLo, Vhat, acc)), slope = new Float64Array(Math.max(x.length, c.law.arity > 0 ? c.law.arity : 0));
      const k = c.affinity.input < 0 ? x.length + c.affinity.input : c.affinity.input;
      try {
        c.law.value(c.params, x, slope);
        if (Number.isFinite(slope[k])) g = Math.max(g, Math.abs(slope[k]));
        x[k] = c.affinity.sign < 0 ? -Infinity : Infinity;
        const f = c.law.value(c.params, x, slope);
        if (Number.isFinite(f)) g = Math.max(Math.abs(f), Math.abs(f - r), g);
      } catch { /* (a law that can't be read so: its |r|) */ }
    }
    gross[c.index] = g;
  }
  return { rate, gross };
}

function labeller(model) {
  const { spec } = model;
  const unique = (labels, where) => labels.map((w, k) => (labels.indexOf(w) === labels.lastIndexOf(w) ? w : `${w} (${where}[${k}])`));
  const bulk = unique(spec.reactions.map((rx) => rx.equation ?? rx.path), 'bulkReactions');
  const faceRx = spec.faces.map((fc) => unique((fc.reactions ?? []).map((rx, k) => rx.equation ?? `reaction ${k}`), `interfaces['${fc.name}'].reactions`));
  const portRx = (spec.ports ?? []).map((p) => unique((p.reactions ?? []).map((rx, k) => rx.equation ?? `reaction ${k}`), `ports.${p.name}.reactions`));
  const portIndex = new Map((spec.ports ?? []).map((p, k) => [p.name, k]));
  return (c) => {
    let m = /^reaction:(\d+)@/.exec(c.record);
    if (m) return bulk[+m[1]];
    m = /^light:(.*)$/.exec(c.record);
    if (m) return `light '${m[1]}'`;
    m = /^face:(\d+)$/.exec(c.record);
    if (m) {
      const fc = spec.faces[+m[1]], k = /^bv(\d+)@/.exec(c.id);
      if (k) return `${faceRx[+m[1]][+k[1]]} at face '${fc.name}'`;
      if (/^link@/.test(c.id)) return `across face '${fc.name}'`;
      return `face '${fc.name}' (${c.id.replace(/@.*$/, '')})`;
    }
    m = /^port:(.*)$/.exec(c.record);
    if (m) {
      const q = /^pbv(\d+)@/.exec(c.id), k = portIndex.get(m[1]);
      if (q && k !== undefined) return `${portRx[k][+q[1]]} at port '${m[1]}'`;
      return `port '${m[1]}'`;
    }
    m = /^contact:(.*)$/.exec(c.record);
    if (m) return `${m[1]} contact`;
    return c.record;
  };
}

// The rows that balance a species (solved, or a held box's readback): { species, node, terminal }.
function balanceRows(L) {
  const rows = new Map();
  for (let row = 0; row < L.n; row++) if (L.rowKind[row] === 'balance') rows.set(row, { species: L.species[row], node: L.node[row], terminal: -1 });
  L.readbacks.forEach((rb) => { if (rb.kind === 'supply') rows.set(rb.index, { species: rb.species, node: rb.node, terminal: rb.terminal }); });
  return rows;
}

// What each species could carry outside the ledgers' terms, mol/(m²·s) (or mol/s): by transport, A·D·c/L in
// each region (a metal's carrier, Aσ·RT/(z²F²L), with conductors), and by each reaction, Σ|ν|·its
// channels' one-way rates. In equilibrium the net flows are round-off of these.
function naturalScales(model, sol, gross, conductors = true) {
  const { spec } = model, { grid, species } = spec;
  const area = spec.regions.map((_, r) => maxOf(grid.area.subarray(grid.regionStart[r], grid.regionEnd[r] + 1)));
  const S = species.map(() => 0);
  spec.regions.forEach((reg, r) => {
    const mat = spec.materials[reg.material];
    if (mat.conductor) {
      const i = mat.conductor.species, z = species[i]?.z ?? 0;
      if (conductors && z !== 0) S[i] = Math.max(S[i], (area[r] * mat.conductor.sigma * model.RT) / (z * z * FARADAY * FARADAY * reg.length));
      return;
    }
    species.forEach((sp, i) => {
      if (!mat.present?.[i] || !(mat.D?.[i] > 0)) return;
      const c = sol.c?.[sp.name];
      if (!c) return;
      let cmax = 0;
      for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) if (Number.isFinite(c[g])) cmax = Math.max(cmax, c[g]);
      const Dg = reg.grade?.[i]?.D?.values, Dmax = Dg ? maxOf(Dg) : mat.D[i];
      S[i] = Math.max(S[i], (area[r] * Dmax * cmax) / reg.length);
    });
  });
  const L = model.layout, rows = balanceRows(L), perReaction = new Map();
  for (const c of L.channels) {
    if (!/^reaction:/.test(c.record)) continue;
    for (const e of c.ends) {
      const b = rows.get(e.row);
      if (!b || b.species < 0) continue;
      const key = `${c.record.replace(/@.*/, '')}:${b.species}`;
      perReaction.set(key, (perReaction.get(key) ?? 0) + Math.abs(e.nu) * gross[c.index]);
    }
  }
  for (const [key, v] of perReaction) { const i = +key.split(':').at(-1); S[i] = Math.max(S[i], v); }
  return S;
}

// The ledgers of one title (a species that doesn't move, a trap's: a box each in its region) as one, its terms summed.
function gathered(ledgers) {
  const by = new Map();
  for (const l of ledgers) {
    if (!by.has(l.title)) by.set(l.title, { title: l.title, species: l.species, z: l.z, moving: false, boxes: 0, rates: new Map() });
    const all = by.get(l.title);
    all.moving ||= l.moving;
    all.boxes++;
    for (const { what, rate } of l.terms) all.rates.set(what, (all.rates.get(what) ?? 0) + rate);
  }
  return [...by.values()].map(({ rates, ...l }) => ({ ...l, terms: [...rates].map(([what, rate]) => ({ what, rate })) }));
}

const ROW_FLOOR = { rtol: 1e-11, atolRT: 1e-13 };
function balance(model, state, sol) {
  const L = model.layout, { spec } = model, u = units(model);
  const { ws, Vhat } = evaluated(model, state);
  const { rate, gross } = channelRates(model, state, ws, Vhat);
  const rows = balanceRows(L), label = labeller(model);
  // compartments: union-find over balance rows, joined by a channel with two ends of one species,
  // ν opposite, that isn't a face's law (link@: it divides)
  const parent = new Map([...rows.keys()].map((k) => [k, k]));
  const find = (a) => { while (parent.get(a) !== a) { parent.set(a, parent.get(parent.get(a))); a = parent.get(a); } return a; };
  const joins = (c) => c.carries === 'species' && c.ends.length === 2 && !/^link@/.test(c.id) && rows.has(c.ends[0].row) && rows.has(c.ends[1].row)
    && rows.get(c.ends[0].row).species === rows.get(c.ends[1].row).species && Math.sign(c.ends[0].stoich) === -Math.sign(c.ends[1].stoich);
  for (const c of L.channels) if (joins(c)) parent.set(find(c.ends[0].row), find(c.ends[1].row));
  const ledgers = new Map(); // root → { species, i, rows: [], terms: Map(what → rate), gross }
  for (const [row, b] of rows) {
    const root = find(row);
    if (!ledgers.has(root)) ledgers.set(root, { i: b.species, rowList: [], terms: new Map(), gross: 0, broken: [] });
    ledgers.get(root).rowList.push(row);
  }
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    const internal = joins(c) && find(c.ends[0].row) === find(c.ends[1].row);
    for (const e of c.ends) {
      if (!rows.has(e.row)) continue;
      const l = ledgers.get(find(e.row)), v = rate[c.index] * e.nu;
      l.gross += Math.abs(e.nu) * gross[c.index];
      if (internal) continue;
      const what = label(c);
      l.terms.set(what, (l.terms.get(what) ?? 0) + v);
    }
  }
  // each held box's supply: what comes in from outside to balance its channels (its readback, R: the
  // rows' F are each box's net loss, so a held box's is what the outside must make up, as
  // solution().terminals[name].supply reads it)
  for (const rb of L.readbacks) {
    if (rb.kind !== 'supply') continue;
    const l = ledgers.get(find(rb.index)), name = model.terminals[rb.terminal].name;
    const what = name === 'left' || name === 'right' ? `${name} contact` : `port '${name}'`;
    l.terms.set(what, (l.terms.get(what) ?? 0) + ws.R[rb.index - L.n]);
  }
  // names: a species in one compartment alone, else by where (its regions, a port's outside)
  const list = [...ledgers.values()];
  const regionsOf = (l) => [...new Set(l.rowList.map((row) => rows.get(row).node).filter((g) => g >= 0 && g !== undefined).map((g) => spec.regions[spec.grid.nodeRegion[g]].name))];
  const count = new Map();
  for (const l of list) count.set(l.i, (count.get(l.i) ?? 0) + 1);
  for (const l of list) {
    const name = spec.species[l.i]?.name ?? `species ${l.i}`, where = regionsOf(l);
    l.species = name;
    l.z = spec.species[l.i]?.z ?? 0;
    l.compartment = where.length ? (where.length === 1 ? where[0] : `${where[0]} to ${where.at(-1)}`) : 'outside';
    l.title = count.get(l.i) > 1 ? `${name} in ${l.compartment}` : name;
    l.termList = [...l.terms].map(([what, v]) => ({ what, rate: v }));
    for (const t of l.termList) if (!Number.isFinite(t.rate)) l.broken.push(t);
  }
  const size = (l) => maxOf(l.termList, (t) => (Number.isFinite(t.rate) ? Math.abs(t.rate) : 0), 0);
  const sum = (l) => l.termList.reduce((a, t) => a + t.rate, 0);
  // moving: above 1e-10 of what its channels carry one way; or smaller and balanced to 1e-9 (a diode
  // at 1 µV); a ledger whose terms another moving ledger carries as its own at a like rate (a
  // reaction's other species) moves too. (1.x's src/checks.js rules, on the channels' own scale.)
  const moving = list.filter((l) => size(l) > 1e-10 * l.gross || (size(l) > 1e-22 * l.gross && Math.abs(sum(l)) <= 1e-9 * size(l)));
  for (let more = true; more; ) {
    more = false;
    for (const l of list) {
      if (moving.includes(l)) continue;
      if (l.termList.some((t) => moving.some((m) => m.termList.some((s) => s.what === t.what && Math.abs(s.rate) >= 1e-3 * size(m) && Math.abs(t.rate) <= 10 * Math.abs(s.rate) && Math.abs(s.rate) <= 10 * Math.abs(t.rate))))) {
        moving.push(l);
        more = true;
      }
    }
  }
  // Each ledger's floor: its terms sum, exactly, to its solved balance rows' residuals (interior transport
  // telescopes, and a held box's supply is its balance), and the solve accepts each row within its own
  // floor (row-floor.js floors, at steady's rtol 1e-11 and atolRT 1e-13), so a ledger within their sum is
  // steady to the solve's own test: ok, the floor said, where it's below the ledger's terms. Where it isn't,
  // the ledger can't be told from no flow at all, and is unjudged (null, said): a cell behind 2e7 Ω·m²,
  // its current right, can close its counter's e⁻ ledger to 1e-4 of 1e-15 mol/(m²·s) with its rows'
  // floors summing to 5e-7 there (a metal's level resolved to 1e-13 RT across its conductance), and
  // judged it would be called "not a steady state".
  const limits = floors(L, ws, ROW_FLOOR, new Float64Array(L.n));
  for (const l of list) l.floor = l.rowList.reduce((a, row) => a + (row < L.n ? limits[row] : 0), 0);
  const broken = list.flatMap((l) => l.broken.map((t) => ({ l, ...t })));
  const unsure = list.filter((l) => !moving.includes(l) && size(l) > 1e-16 * l.gross && Math.abs(sum(l)) > 1e-9 * size(l)).sort((a, b) => size(b) / b.gross - size(a) / a.gross)[0];
  let worst = 0, worstPast = 0, floored = null, unjudged = null;
  const lines = [];
  const amp = (l, v) => (l.z !== 0 ? ` (${sig(FARADAY * Math.abs(l.z) * v)} ${u.current})` : '');
  for (const l of moving) {
    l.residual = sum(l) / size(l);
    if (Number.isFinite(l.residual)) worst = Math.max(worst, Math.abs(l.residual));
    // (past 1e-6 of its terms: within its rows' floor it's the solve's own tolerance, not unsteadiness)
    if (!(Math.abs(l.residual) < 1e-6)) {
      if (Math.abs(sum(l)) <= l.floor && l.floor >= size(l)) { if (!unjudged || l.floor / size(l) > unjudged.floor / size(unjudged)) unjudged = l; }
      else if (Math.abs(sum(l)) <= l.floor) { if (!floored || Math.abs(sum(l)) / l.floor > Math.abs(sum(floored)) / floored.floor) floored = l; }
      else worstPast = Math.max(worstPast, Number.isFinite(l.residual) ? Math.abs(l.residual) : Infinity);
    }
  }
  for (const l of gathered(moving.map((l) => ({ ...l, terms: l.termList })))) {
    const most = maxOf(l.terms, (t) => (Number.isFinite(t.rate) ? Math.abs(t.rate) : 0), 0), shown = l.terms.filter((t) => Math.abs(t.rate) > 1e-6 * most).sort((a, b) => Math.abs(b.rate) - Math.abs(a.rate));
    lines.push(`${l.title}${l.boxes > 1 ? ` (${l.boxes} boxes, summed)` : ''}: ${shown.map((t) => `${t.what}: ${t.rate > 0 ? '+' : ''}${sig(t.rate)}${amp(l, t.rate)}`).join('; ')}`);
  }
  const ok = worstPast > 0 || broken.length > 0 ? false : unjudged ? null : true;
  const flooredSaid = floored && `, ${floored.title}'s ${sig(Math.abs(sum(floored)), 2)} ${u.rate} within the solve's own tolerance on its rows, ${sig(floored.floor, 2)}`;
  const who = unsure && `${unsure.title} at ${sig(size(unsure))} ${u.rate}${amp(unsure, size(unsure))}`;
  const caveat = unsure && `is ${sig(size(unsure) / unsure.gross, 1)} of what its channels carry one way and doesn't balance (to ${sig(Math.abs(sum(unsure)) / size(unsure), 1)}), so it's round-off, or a flow too small for this check`;
  const summary = broken.length > 0
    ? `not a number: ${broken.map((b) => `${b.l.title}'s ${b.what} reads ${b.rate}`).join(', ')}, so its ledger can't be summed: something in the state is NaN or infinite`
    : moving.length === 0
      ? unsure ? `nothing flows that it can tell from round-off: the largest, ${who}, ${caveat}` : 'nothing flows or reacts (equilibrium)'
      : unjudged && worstPast === 0
        ? `${unjudged.title}'s ledger closes only to ${sig(Math.abs(unjudged.residual), 2)} of its terms, ${sig(size(unjudged), 2)} ${u.rate}${amp(unjudged, size(unjudged))}, which are below the solve's own tolerance on its rows, ${sig(unjudged.floor, 2)}: a flow too small for this check to judge${moving.length > 1 ? `; ${moving.length} ledgers in all, the worst to ${sig(worst, 1)}` : ''}`
      : `${moving.length === 1 ? 'one ledger sums' : `${moving.length} ledgers sum`} to zero ${worstPast === 0 ? `(to ${sig(worst, 1)}${flooredSaid || ''})` : `only to ${sig(worstPast, 2)}: not a steady state`}: each species' sources and sinks, ${u.rate}, + in or made${unsure ? `; besides them, ${who} ${caveat}` : ''}`;
  const grossI = maxOf(moving, (l) => (l.z !== 0 ? FARADAY * Math.abs(l.z) * size(l) : 0), 0);
  const shown = list.map((l) => ({ species: l.species, z: l.z, compartment: l.compartment, title: l.title, terms: l.termList, moving: moving.includes(l), residual: moving.includes(l) ? l.residual : null, gross: l.gross, floor: l.floor }));
  const natural = naturalScales(model, sol, gross), inSolution = naturalScales(model, sol, gross, false);
  return { item: { name: 'balance', ok, summary, details: { ledgers: shown, worst, lines } }, ledgers: shown, grossI, natural, inSolution, ws };
}

// --- the second law's book
function power(model, state) {
  const b = powerLedger(model, state);
  if (!b.ok) return { name: 'power', ok: null, summary: b.reason };
  const input = b.input.reduce((a, x) => a + x.power, 0), out = b.out.reduce((a, x) => a + x.power, 0);
  const W = model.spec.geometry?.type && model.spec.geometry.type !== 'planar' ? 'W' : 'W/m²';
  const size = Math.max(Math.abs(input), Math.abs(out), Math.abs(b.dissipation), Math.abs(b.ties));
  const finite = [input, out, b.dissipation, b.residual].every(Number.isFinite);
  if (!finite) return { name: 'power', ok: false, summary: `not a number: in ${input}, out ${out}, dissipated ${b.dissipation}: something in the state is NaN or infinite`, details: b };
  // (round-off: the book is Σ level·(each box's balance) summed over the channels, so its floor is ε of
  // what they carry one way at the levels they join, Σ gross·|ν|·(1 + max |level|)·RT, ×1e4 for the
  // solve's own tolerance on each balance. Against Σ|r·A| alone, an equilibrium's powers, each the
  // square of a round-off, read the residual as "not a steady state")
  const { ws, Vhat } = evaluated(model, state), { gross } = channelRates(model, state, ws, Vhat), L = model.layout;
  let carried = 0, level = 0;
  for (const c of L.channels) if (c.carries === 'species') for (const e of c.ends) carried += gross[c.index] * Math.abs(e.nu);
  for (let row = 0; row < L.n; row++) if (L.rowKind[row] === 'balance' && Number.isFinite(state.u[row])) level = Math.max(level, Math.abs(state.u[row]));
  for (const v of Vhat.subarray(0, model.terminals.length)) if (Number.isFinite(v)) level = Math.max(level, Math.abs(v));
  const floor = Math.max(1e-12 * b.scale, 1e-12 * carried * (1 + level) * model.RT);
  // (an equilibrium's powers are round-off, and so is their residual, as large as they are; a book under
  // the floor that closes to 1e-6 of itself is a real one the floor overestimates: a lit cell's on a 0.5 nm
  // grid, 146 W/m² in, its residual 4e-14, under a floor lifted by a degenerate emitter's c·D/h rates)
  const closes = size > 0 && Math.abs(b.residual) <= 1e-6 * size;
  if (size <= floor && Math.abs(b.residual) <= floor && !closes) return { name: 'power', ok: true, summary: 'nothing is dissipated (equilibrium)', details: b };
  const rel = Math.abs(b.residual) / Math.max(size, floor);
  const ok = rel <= 1e-6 && b.dissipation >= -floor;
  const named = (work) => work.replace(/^light: (light '.*')$/, '$1');
  // (a terminal whose species carry free energy beyond −I·V, a bath's ions, says both: the electrical
  // part is what a source between the wires supplies)
  const work = terminalWork(model, state, b.out), split = (x) => (Math.abs(x.chemical) > 1e-9 * size && Number.isFinite(x.electrical) ? ` (electrical ${sig(-x.electrical)}, its species' ${sig(-x.chemical)})` : '');
  const parts = [...b.input.map((x) => [named(x.work), x.power, '']), ...work.map((x) => [`the ${x.terminal} terminal`, -x.power, split(x)])].filter(([, p]) => Math.abs(p) > 1e-9 * size).map(([w, p, more]) => `${w} ${sig(p)}${more}`).join(', ');
  return {
    name: 'power', ok,
    summary: b.dissipation < -floor
      ? `the dissipation is negative (${sig(b.dissipation)} ${W}): not a state the second law allows`
      : `what comes in (${parts}) is what is dissipated, ${sig(b.dissipation)} ${W}, ${ok ? `to ${sig(rel, 1)}` : `only to ${sig(rel, 2)}: not a steady state`}`,
    details: b,
  };
}

// --- whether the device would stay in it
function staying(model, state) {
  const name = 'stability', s = stability(model, state, { modes: 1 }), lead = s.modes[0]?.lambda, details = { verdict: s.verdict, modes: s.modes.map(({ lambda, error }) => ({ re: lambda.re, im: lambda.im, error })), reason: s.reason };
  const time = (v) => { const [k, u] = v >= 1 ? [1, 's'] : v >= 1e-3 ? [1e3, 'ms'] : v >= 1e-6 ? [1e6, 'µs'] : v >= 1e-9 ? [1e9, 'ns'] : [1e12, 'ps']; return `${fig(v * k)} ${u}`; };
  if (s.verdict === 'unstable') {
    return { name, ok: false, details, summary: `the device would leave this state within about ${time(1 / lead.re)}: with its terminals held as they are, a small disturbance grows 2.7 times in that time${lead.im ? `, swinging at ${fig(Math.abs(lead.im) / (2 * Math.PI))} Hz` : ''}. It is a steady state, but not one a real device stays in (the middle leg of a folded curve is made of these). advance from another state (rest, say) shows where the device goes` };
  }
  if (s.verdict === 'stable') return { name, ok: true, details, summary: `the device stays in this state${s.window?.modesResolved && lead?.re < 0 ? `: a small disturbance dies out, the slowest over about ${time(-1 / lead.re)}` : ''}` };
  return { name, ok: null, details, summary: 'not decided: no small disturbance that grows was found, but one may have been missed. dev.stability({ from: r, contour: true }) counts them, in a few times this check\'s time' };
}

// --- the grid twice as fine
// (the state's drive, as a call names it: each terminal but one that passes nothing, a sealed end or a
// port of neutral species, which a call refuses to drive and the state holds at 0 by structure; named,
// the order item on a device sealed at its far end would read '?')
const controlsOfState = (state, model) => {
  const c = state.controls ?? {}, out = {};
  const dead = new Set((model?.terminals ?? []).filter((t) => t.passes === false).map((t) => t.name));
  for (const k of ['V', 'I', 'R']) {
    const kept = Object.entries(c[k] ?? {}).filter(([name]) => !dead.has(name));
    if (kept.length) out[k] = Object.fromEntries(kept);
  }
  if (c.light) out.light = { ...c.light };
  return out;
};

// the charge each record holds (C/m², or C): a region's (its species and fixed charge), a face's (its
// diffuse layers, its surface), a contact's plate, a port's
function charges(model, ws) {
  const { spec } = model, out = new Map();
  let content = 0;
  for (const st of model.layout.stores) {
    if (!(st.gauss >= 0 || st.terminal >= 0) || !st.charge) continue;
    const q = FARADAY * st.charge * ws.amount[st.index];
    if (!Number.isFinite(q)) continue;
    content += Math.abs(q);
    let m = /^region:(\d+)$/.exec(st.record), what;
    if (m) what = `region '${spec.regions[+m[1]].name}' charge`;
    else if ((m = /^face:(\d+)$/.exec(st.record))) what = `face '${spec.faces[+m[1]].name}' charge`;
    else if ((m = /^contact:(.*)$/.exec(st.record))) what = `the ${m[1]} contact's charge`;
    else if ((m = /^port:(.*)$/.exec(st.record))) what = `port '${m[1]}' charge`;
    else what = `${st.record} charge`;
    out.set(what, (out.get(what) ?? 0) + q);
  }
  return { by: out, content };
}

// Whether a cold solve holds r's amounts: none held (no law's target), or the definition's cold start
// at r's drive (an advance of no duration, as conservation's) holds the same, each to 1e-12 of itself. A
// steady solve from cold keeps the cold start's (a Stefan cell's closed salt, whose carry onto the
// finer grid would stall at 1e-55 of the bulk, the grid unjudged)
function coldHolds(device, state, model) {
  const held = state.targets;
  if (!(held?.length > 0)) return true;
  let s0;
  try { s0 = device.advance({ by: 0, ...controlsOfState(state, model) }); } catch { return false; }
  const cold = s0.ok ? s0.state.targets : null;
  return !!cold && cold.length === held.length && held.every((a, k) => Math.abs(a - cold[k]) <= 1e-12 * Math.max(Math.abs(a), Math.abs(cold[k])));
}

// The finer grid refused where its drive ramp ran a species toward zero concentration (steady's
// diagnostics.runaway) and stalled at a fraction f of the drive: it reached no state past f of it,
// so r's drive itself changes by 1 − f between the grids, and over tol that is a verdict: r is the
// coarser grid's own state, past a limit (a limiting current, where the species runs out) that the
// finer grid stops short of. (The stall is where Newton's steps from the ramp's last state failed, not a
// proven end of the finer grid's states; on a Stefan cell those lie within 1e-3 of it.)
// Within tol, or another refusal: null (no verdict)
function refusedFine(o, tol) {
  const f = o?.diagnostics?.rampStalled, run = o?.diagnostics?.runaway;
  if (!o || o.ok || !run || !(f >= 0 && f < 1)) return null;
  const pct = `${sig(100 * f, 4)}%`;
  if (!(1 - f > tol)) return { name: 'grid', ok: null, summary: `on a grid twice as fine the drive ramp stalled at ${pct} of this drive, within ${sig(tol, 1)} of it, Newton running ${run.species} at node ${run.node} toward zero concentration: not judged (${o.reason})` };
  return {
    name: 'grid', ok: false,
    summary: `on a grid twice as fine the drive ramp reached no state past ${pct} of this drive, Newton running ${run.species} at node ${run.node} toward zero concentration: the drive changes by ${sig(1 - f, 2)} between the grids, over ${sig(tol, 1)}. This state is likely the grid's own, past a limit (a limiting current, where ${run.species} runs out) that the finer grid stops short of: lower the drive, or refine the grid (dev.regrid: hmin, hmax) and see where its limit lies`,
    details: { fine: { rampStalled: f, runaway: run, reason: o.reason } },
  };
}

// The grid's own error in each reading (grid-error.js), from the state alone: Newton once more from it (it is
// steady, so this takes the factor and no step), the estimate read from that factor. { trust, readings (by
// key: grid-voice.js gridReadings), est (gridError's), words (why no number, where trust is 'none'), errors (the report's gridErrors) } or { reason }.
function gridEstimate(owner, model, state) {
  let est = null;
  try {
    // (a profile c0 is sampled at the nodes: where the state holds a cold start's amounts, what they miss of the
    // definition's is the grid's error too)
    const cold = model.spec.regions.some((q) => q.c0Profile?.some(Boolean)) && coldHolds(owner.local ?? owner.device, state, model);
    const n = newton(model, state, state.controls, { [ACCEPTED]: (a) => { est = gridError(a, { cold }); } });
    if (!n.ok || !est?.ok) return { reason: est?.reason ?? `no estimate: ${n.reason}` };
    const trust = trustOf(est), readings = gridReadings(model, state, est);
    return { est, trust, readings, ...(trust === 'none' && { words: unsaid(model, est).words }), errors: trust === 'none' ? null : shapedErrors(model, readings, trust) };
  } catch (error) {
    return { reason: `no estimate: ${error.message}` };
  }
}
// the errors in the result's own shape: gridErrors.terminals.right.current is how far r.terminals.right.current is off
function shapedErrors(model, readings, trust) {
  const { spec } = model, of = new Map(readings.map((q) => [q.key, q.error])), at = (key) => of.get(key) ?? 0;
  return {
    trust,
    terminals: Object.fromEntries(model.terminals.map(({ name }) => [name, { V: at(`${name} V`), current: at(`${name} current`), charge: at(`${name} charge`),
      supply: Object.fromEntries(readings.filter((q) => q.kind === 'supply' && q.key.startsWith(`${name} supply `)).map((q) => [q.key.slice(name.length + 8), q.error])) }])),
    bulkReactions: spec.reactions.map((_, k) => ({ total: at(`bulk ${k}`) })),
    light: Object.fromEntries((spec.light ?? []).map(({ name }) => [name, { total: at(`light ${name}`) }])),
    interfaces: Object.fromEntries(spec.faces.filter((fc) => fc.reactions?.length).map((fc) => [fc.name, { rates: fc.reactions.map((_, k) => ({ total: at(`face ${spec.faces.indexOf(fc)}:${k}`) })) }])),
  };
}
// The estimate beside the finer solve (finer, its { model, state }; empty where it gave none): { words, its worst
// reading and, where the two part, which to believe; fails, the estimate over twice tol where the finer solve passed }.
// Halving the cells of a second-order scheme moves a reading by 3/4 of its error.
function compared(estimate, finer, tol, failed) {
  const say = (words, fails = false) => ({ words, fails });
  if (estimate.reason) return say(`. This grid's own error isn't estimated (${estimate.reason.replace(/^no estimate: /, '')})`);
  const { trust, est, readings } = estimate;
  if (trust === 'none') return say(`. This grid's own error can't be estimated: ${estimate.words}. Go by the finer solve, which may itself be off`);
  const real = readings.filter((q) => Number.isFinite(q.relative));
  if (!real.length) return say('');
  const worst = real.reduce((m, q) => (Math.abs(q.relative) > Math.abs(m.relative) ? q : m));
  if (!(Math.abs(worst.relative) > 1e-9)) return say('');
  const own = `. By this grid's own estimate the worst is ${worst.name}, ${said(worst, trust)}`;
  // (a finer solve of another state judges nothing: the estimate, this state's own, judges alone)
  if (!finer.state) return say(finer.moved ? `${own}: that is from this state alone, and stands` : own, !!finer.moved && Math.abs(worst.relative) > 2 * tol);
  const b = new Map(gridReadings(finer.model, finer.state, est).map((q) => [q.key, q.value]));
  const rows = real.map((q) => ({ ...q, change: (q.value - b.get(q.key)) / q.scale })), size = (q) => Math.max(Math.abs(q.relative), (4 / 3) * Math.abs(q.change));
  // (apart by over half of the larger, where that is past half of tol)
  const apart = rows.filter((q) => size(q) > tol / 2 && Math.abs(q.relative - (4 / 3) * q.change) > 0.5 * size(q));
  if (!apart.length) {
    const over = Math.abs(worst.relative) > 2 * tol;
    return say(`${own}, and the finer solve agrees${over && !failed ? `: that is over ${sig(2 * tol, 1)}, so refine the grid (dev.regrid: hmin, hmax), most likely where profiles are steepest` : ''}`, over);
  }
  const q = apart.reduce((m, x) => (size(x) > size(m) ? x : m)), less = Math.abs(q.change) < Math.abs(q.relative);
  const both = `. The two part over ${q.name}: ${said(q, trust)} by the estimate, ${said({ ...q, error: (4 / 3) * q.change * q.scale }, 'about')} by the finer solve's change. `;
  return say(own + both + (less
    ? `Believe the estimate: ${est.target === 'c0' ? "the finer solve was given this grid's own sample of the definition's c0, so it can't show what the sample missed (solve the finer device cold to see it)" : est.layers.length ? 'a layer of charge inside one cell looks much the same from a cell half as long' : 'the change falls short of the error where the scheme is first order'}`
    : trust === 'at least' ? 'Believe the change: the cells at a wall are long for the layer there, where the estimate falls short'
      : est.layers.length ? 'Believe the change, or compare with a cold solve on each grid: the estimate can miss a reaction that runs inside the layer of charge'
      : "That is more than these cells' error, so the finer solve is likely another steady state: compare with a cold solve on each grid"),
  less && Math.abs(q.relative) > 2 * tol);
}

// What a carry that couldn't keep a conserved amount (carry.js rule 2c) leaves a comparison worth: nothing, said
function movedSaid(carried) {
  const [m] = carried.warnings.flatMap((w) => w.amounts ?? []);
  return m ? `but the carry there changed what the device conserves (${m.what}, ${sig(m.before, 5)} → ${sig(m.after, 5)}), so the two aren't one state: not judged. Hold the terminal at its voltage and check that` : null;
}

function gridCheck(owner, r, sol, book, tol, finer) {
  const device = owner.local ?? owner.device, def = device.definition, state = r.state, model = variantOf(owner.model, state), u = units(model);
  const regions = finerGrid(def, model.spec, 2);
  let fine, other, first, moved = null;
  try {
    fine = device.regrid({ regions });
    const carried = fine.carry(r);
    if (carried.ok) { other = first = fine.solve({ from: carried }); moved = movedSaid(carried); }
    if (!other?.ok) {
      if (!coldHolds(device, state, model)) return refusedFine(first, tol) ?? { name: 'grid', ok: null, summary: `couldn't solve from this state on a grid twice as fine (${other?.reason ?? carried.reason}), and from cold it would hold the definition's amounts, not this state's: check resolution by hand` };
      other = fine.solve(controlsOfState(state, model));
      moved = null;
    }
  } catch (error) {
    return { name: 'grid', ok: null, summary: `couldn't solve the device on a grid twice as fine (${error.message})` };
  }
  if (!other.ok) return refusedFine(first, tol) ?? refusedFine(other, tol) ?? { name: 'grid', ok: null, summary: `the device on a grid twice as fine didn't solve (${other.reason}): check resolution by hand` };
  const fineModel = variantOf(ownerOf(other).model, other.state), fineSol = solution(fineModel, other.state);
  Object.assign(finer, moved ? { moved } : { model: fineModel, state: other.state });
  const fineBook = balance(fineModel, other.state, fineSol);
  const diffs = [];
  // floors: 1e-16 of what the charged species carry outside metals (with them, where nothing else
  // carries a current), 1e-6 of the largest current any species carries
  const { natural, inSolution, grossI } = book, sp = model.spec.species;
  const charged = (S) => maxOf(sp, (s, i) => (Number.isFinite(S[i]) ? Math.abs(s.z) * S[i] : 0), 0);
  const scales = charged(inSolution) > 0 ? inSolution : natural, floorI = 1e-16 * FARADAY * charged(scales), floorN = floorI / FARADAY;
  for (const t of model.terminals) {
    const a = sol.terminals[t.name]?.current, b = fineSol.terminals[t.name]?.current;
    if (!Number.isFinite(a) || !Number.isFinite(b) || !(Math.max(Math.abs(a), Math.abs(b)) > Math.max(floorI, 1e-6 * grossI))) continue;
    diffs.push({ what: `${t.name} current`, a, b, rel: Math.abs(b - a) / Math.max(Math.abs(a), Math.abs(b), 1e-6 * grossI, floorI), unit: u.current });
  }
  // each ledger's terms: a terminal's supply of each species, each reaction's total, light, links. A
  // moving charged ledger's floor is 1e-6 of its own largest term (the scale balance closes it to), not
  // of the largest current: a minority carrier's recombination, a millionth of the majority's current,
  // is resolved on the minority's own scale; a ledger at rest keeps the current's
  const speciesFloor = (i, l) => {
    const z = sp[i]?.z ?? 0;
    if (z === 0) return natural[i] > 0 ? 1e-16 * natural[i] : floorN;
    const own = l.moving ? maxOf(l.terms, (t) => (Number.isFinite(t.rate) ? Math.abs(t.rate) : 0), 0) : grossI / (FARADAY * Math.abs(z));
    return Math.max(floorN, 1e-6 * own);
  };
  // (an immobile species' boxes, each a ledger of its own, gathered by region: a box has no counterpart on another grid)
  const fineByTitle = new Map(gathered(fineBook.ledgers).map((l) => [l.title, l]));
  for (const l of gathered(book.ledgers)) {
    const m = fineByTitle.get(l.title), i = sp.findIndex((s) => s.name === l.species);
    if (!m) continue;
    const floor = i >= 0 ? speciesFloor(i, l) : floorN;
    for (const t of l.terms) {
      const a = t.rate, b = m.terms.find((x) => x.what === t.what)?.rate ?? 0;
      if (!Number.isFinite(a) || !Number.isFinite(b) || !(Math.max(Math.abs(a), Math.abs(b)) > floor)) continue;
      diffs.push({ what: `${l.title}: ${t.what}`, a, b, rel: Math.abs(b - a) / Math.max(Math.abs(a), Math.abs(b), floor), unit: u.rate });
    }
  }
  // floating terminals' voltages, against the span of the terminals' and V_T
  const span = spanOf;
  const spanV = Math.max(model.VT, span(sol), span(fineSol)), kinds = model.drive(state.controls ?? {}).terminalKinds ?? [];
  model.terminals.forEach((t, k) => {
    if (kinds[k] === 'V') return;
    const a = sol.terminals[t.name]?.V, b = fineSol.terminals[t.name]?.V;
    if (Number.isFinite(a) && Number.isFinite(b)) diffs.push({ what: `${t.name} voltage`, a, b, rel: Math.abs(b - a) / spanV, unit: 'V' });
  });
  // the charge each record holds, against itself, a floor at a thousandth of the largest and 1e-9 of the gross
  const qa = charges(model, book.ws), qb = charges(fineModel, fineBook.ws);
  // (and each terminal's own, a plate's whose φ is pinned held by no store)
  for (const t of model.terminals) {
    const what = t.name === 'left' || t.name === 'right' ? `the ${t.name} contact's charge` : `port '${t.name}' charge`, a = sol.terminals[t.name]?.charge, b = fineSol.terminals[t.name]?.charge;
    if (Number.isFinite(a) && Number.isFinite(b)) { qa.by.set(what, a); qb.by.set(what, b); }
  }
  const scaleQ = Math.max(maxOf(qa.by.values(), Math.abs, 0), maxOf(qb.by.values(), Math.abs, 0));
  const floorQ = Math.max(1e-3 * scaleQ, 1e-9 * qa.content);
  if (scaleQ > floorQ) for (const [what, a] of qa.by) {
    const b = qb.by.get(what) ?? 0;
    diffs.push({ what, a, b, rel: Math.abs(b - a) / Math.max(Math.abs(a), Math.abs(b), floorQ), unit: u.charge });
  }
  const worst = diffs.reduce((w, d) => (d.rel > (w?.rel ?? -1) ? d : w), null);
  const nodes = [sol.x.length, fineSol.x.length];
  // (a grid no finer than this one checks nothing: said, not passed)
  if (!(nodes[1] > nodes[0])) return { name: 'grid', ok: null, summary: `the grid twice as fine has no more nodes than this one (${nodes[0]} → ${nodes[1]}): the grid is unchecked`, details: { diffs, nodes, grids: regions } };
  if (!worst) return { name: 'grid', ok: null, summary: 'nothing to compare (no current, flux, charge or floating voltage above round-off): the grid is unchecked', details: { diffs, nodes, grids: regions } };
  const ok = worst.rel <= tol;
  if (!ok && moved) return { name: 'grid', ok: null, summary: `on a grid twice as fine (${nodes[0]} → ${nodes[1]} nodes), ${worst.what} changes by ${sig(worst.rel, 2)}, ${moved}`, details: { diffs, nodes, grids: regions } };
  return {
    name: 'grid', ok,
    summary: `on a grid twice as fine (${nodes[0]} → ${nodes[1]} nodes), the largest change is ${worst.what}, ${sig(worst.a, 5)} → ${sig(worst.b, 5)} ${worst.unit} (${sig(worst.rel, 2)}${ok ? '' : `, over ${sig(tol, 1)}: refine the grid (dev.regrid: hmin, hmax), most likely where profiles are steepest`})`,
    details: { diffs, nodes, grids: regions },
  };
}

// --- the species listed in reverse
function amountsOf(model, sol) {
  // each species' amount over the device, from its stores (its regions', a face's layers and adsorbates)
  const ws = sol.workspace, out = new Map();
  for (const st of model.layout.stores) {
    if (st.of !== 'species') continue;
    const i = st.species ?? model.layout.species[st.row];
    const name = model.spec.species[i]?.name;
    if (name === undefined) continue;
    const a = ws.amount[st.index];
    if (Number.isFinite(a)) out.set(name, (out.get(name) ?? 0) + a);
  }
  return out;
}

function orderCheck(owner, r, sol, book) {
  const device = owner.local ?? owner.device, def = device.definition, state = r.state, model = variantOf(owner.model, state), ctl = controlsOfState(state, model), u = units(model);
  let reversed, b, a = null, via, moved = null;
  try {
    reversed = device.edit({ species: [...def.species].reverse() });
    // r's conserved amounts a cold start's (none, or the same as a cold solve's): solved cold, the
    // stronger route; else from r carried to it
    let history = false;
    if ((state.targets?.length ?? 0) > 0) {
      a = device.solve(ctl);
      history = !a.ok || a.state.targets.some((t, k) => !(Math.abs(t - state.targets[k]) <= 1e-9 * Math.max(Math.abs(t), Math.abs(state.targets[k]))));
    }
    if (history) {
      via = 'from this state carried to it';
      const carried = reversed.carry(r);
      if (carried.ok) moved = movedSaid(carried);
      b = reversed.solve({ from: carried });
    } else {
      via = 'solved cold';
      b = reversed.solve(ctl);
    }
  } catch (error) {
    return { name: 'order', ok: null, summary: `couldn't solve the device with its species listed in reverse (${error.message})` };
  }
  if (!b.ok) return { name: 'order', ok: null, summary: `the device with its species listed in reverse (${via}) didn't solve (${b.reason}): compare with a long advance() by hand` };
  const otherModel = variantOf(ownerOf(b).model, b.state), other = solution(otherModel, b.state);
  const compare = (x, y) => {
    const diffs = [], VT = model.VT;
    const span = spanOf;
    const spanV = Math.max(VT, span(x), span(y));
    const sp = model.spec.species, charged = (S) => maxOf(sp, (s, i) => (Number.isFinite(S[i]) ? Math.abs(s.z) * S[i] : 0), 0);
    const floorI = 1e-16 * FARADAY * charged(charged(book.inSolution) > 0 ? book.inSolution : book.natural);
    for (const t of model.terminals) {
      const p = x.terminals[t.name], q = y.terminals[t.name];
      diffs.push({ what: `${t.name} voltage`, a: p.V, b: q.V, rel: Math.abs(q.V - p.V) / (1e-6 * spanV), unit: 'V' });
      if (book.grossI > 0 && Math.max(Math.abs(p.current), Math.abs(q.current), book.grossI) > floorI) diffs.push({ what: `${t.name} current`, a: p.current, b: q.current, rel: Math.abs(q.current - p.current) / Math.max(1e-6 * Math.max(Math.abs(p.current), Math.abs(q.current)), 1e-8 * book.grossI, floorI), unit: u.current });
    }
    const ax = amountsOf(model, x), ay = amountsOf(otherModel, y);
    const most = Math.max(maxOf(ax.values(), Math.abs, 0), maxOf(ay.values(), Math.abs, 0));
    for (const [name, p] of ax) {
      const q = ay.get(name) ?? 0;
      diffs.push({ what: `${name} amount`, a: p, b: q, rel: Math.abs(q - p) / (1e-6 * Math.max(Math.abs(p), Math.abs(q)) + 1e-12 * most), unit: u.amount });
    }
    return diffs.reduce((w, d) => (!(d.rel <= (w?.rel ?? -1)) ? d : w), null);
  };
  const worst = compare(sol, other), said = (w) => `${w.what} ${sig(w.a, 6)} → ${sig(w.b, 6)} ${w.unit}`;
  if (!(worst.rel > 1)) return { name: 'order', ok: true, summary: `the same steady state with the species listed in reverse (${via})`, details: { worst } };
  if (!(worst.rel > 1e3)) return { name: 'order', ok: null, summary: `listed in reverse (${via}), the species give nearly the same steady state (${said(worst)}): not to round-off, so some weakly held part is not quite steady in one of them`, details: { worst } };
  if (moved) return { name: 'order', ok: null, summary: `listed in reverse (${via}), the species give ${said(worst)}, ${moved}`, details: { worst } };
  // beyond: which of the two does a cold solve as listed agree with?
  if (via === 'solved cold') {
    try { a ??= device.solve(ctl); } catch { a = null; }
    if (a?.ok) {
      const asListed = compare(solution(variantOf(model, a.state), a.state), other);
      if (!(asListed.rel > 1e3)) return { name: 'order', ok: null, summary: `this state is not the steady state a cold solve finds in either listing (${said(worst)}): the device has more than one steady state (one perhaps unstable), or this state isn't steady (see balance and power)`, details: { worst } };
    }
  }
  return {
    name: 'order', ok: false,
    summary: `listed in reverse (${via}), the species give a different steady state: ${said(worst)}. One of them is not steady, though its solve converged, or the device has more than one steady state (one of them perhaps unstable): compare with a long advance() from the start, and please report the device`,
    details: { worst },
  };
}

// --- a transient's conserved amounts
function conservation(owner, r) {
  const { from, controls = {}, waves = [], t0 = 0, t1 } = owner, device = owner.local ?? owner.device, model = variantOf(owner.model, r.state);
  if (r.kind !== 'advance') return { name: 'conservation', ok: null, summary: `a ${r.kind}'s stepped state: what it conserves is checked on the advance that made it` };
  // (a light on at any time in the call made what it makes: what is conserved is the lit device's, unless it was
  // off throughout)
  const lit = waves.some((w) => w.k === 'light') ? model.whole ?? model : model, D = lit.facts, drive = lit.drive(r.state.controls ?? {});
  if (!drive.conserved?.length) return { name: 'conservation', ok: true, summary: 'nothing to conserve (every amount is open to a terminal held at a voltage, or reacts)' };
  let start = from;
  if (!start) {
    // the definition's cold start at the call's drive: an advance of no duration
    const call = {};
    for (const k of ['V', 'I', 'R', 'light']) if (controls[k]) call[k] = { ...controls[k] };
    for (const { k, name, w } of waves) (call[k] ??= {})[name] = w;
    let s0;
    try { s0 = device.advance({ by: 0, ...call }); } catch (error) { return { name: 'conservation', ok: null, summary: `couldn't make the cold start to compare with (${error.message})` }; }
    if (!s0.ok) return { name: 'conservation', ok: null, summary: `couldn't make the cold start to compare with: ${s0.reason}` };
    start = s0.state;
  }
  // (each state on its own drive's variant: a start held at V before a call at I is the V variant's)
  const amounts = (s) => {
    const m = variantOf(model, s), { ws } = evaluated(m, s);
    return m.facts.ns === D.ns && m.facts.nt === D.nt ? stateFacts(m.layout, m.facts, ws).amounts : null;
  };
  const A0 = amounts(start), A1 = amounts(r.state);
  if (!A0 || !A1) return { name: 'conservation', ok: null, summary: "the call's start and its end are laid out apart (another drive's stretches): not checked" };
  const planar = !(model.spec.geometry?.type && model.spec.geometry.type !== 'planar');
  // ∫ I dt over the call, a terminal's: its constant, or its waveform's trapezoids between knots
  // (and ∫|I| dt, the charge that went through, the scale a combination it moves is read against: a
  // square wave's whole periods bring in nothing, and a plate at rest holds nothing either)
  const passed = (t, abs = false) => {
    const name = model.terminals[t].name, wave = waves.find((w) => w.k === 'I' && w.name === name);
    const f = abs ? Math.abs : (x) => x;
    if (!wave) return f(controls.I?.[name] ?? r.state.controls?.I?.[name] ?? 0) * (t1 - t0);
    const pts = [t0, ...knots(wave.w, t0, t1), t1];
    let q = 0;
    for (let k = 1; k < pts.length; k++) q += ((f(waveAt(wave.w, pts[k - 1], 'right')) + f(waveAt(wave.w, pts[k], 'left'))) / 2) * (pts[k] - pts[k - 1]);
    return q;
  };
  let worst = null, moved = null, skipped = 0;
  drive.conserved.forEach((w, k) => {
    const pre = drive.prescribed[k] ?? [];
    if (pre.length && !planar) { skipped++; return; }
    let a = 0, b = 0, gross = 0;
    for (const [s, x] of pairsOf(w)) {
      a += x * A0[s];
      b += x * A1[s];
      gross = Math.max(gross, Math.abs(x * A0[s]), Math.abs(x * A1[s]));
    }
    const change = pre.reduce((q, [t, wt]) => q + (wt * passed(t)) / FARADAY, 0), through = pre.reduce((q, [t, wt]) => q + Math.abs(wt * passed(t, true)) / FARADAY, 0);
    const off = Math.abs(b - a - change), rel = off / Math.max(gross, through, 1e-300);
    const what = describeCombination(model, w, D);
    if (!Number.isFinite(off)) worst = { what, rel: Infinity, a, b, change };
    // (a tie, every amount kept to the bit, names one a current moved: what the summary says it read against)
    else if (!worst || rel > worst.rel || (rel === worst.rel && pre.length > 0 && !worst.prescribed)) worst = { what, rel, a, b, change, prescribed: pre.length > 0 };
    if (Number.isFinite(off) && pre.length > 0 && (!moved || rel > moved.rel)) moved = { what, rel, a, b, change, prescribed: true };
  });
  // (every amount kept to round-off: name one a current moved, as a tie does, at the worst's rel. Kept to
  // the bit alone, a salt's 2e-16 beside a plate's 0 would name the salt, and a change in a jump's start
  // that moved neither amount would change what the summary said)
  if (worst && !worst.prescribed && worst.rel <= 8 * Number.EPSILON && moved && moved.rel <= 8 * Number.EPSILON) worst = { ...moved, rel: worst.rel };
  if (!worst) return { name: 'conservation', ok: null, summary: `${skipped} conserved amount${skipped > 1 ? 's' : ''} driven by a current through a cross-section that isn't planar: not checked` };
  const ok = worst.rel <= 1e-8;
  const n = drive.conserved.length - skipped;
  return {
    name: 'conservation', ok,
    summary: `${n} conserved amount${n > 1 ? 's' : ''} (${worst.what}${n > 1 ? ', the worst' : ''}) kept from the call's start${worst.prescribed ? ', less what its current brought in,' : ''} ${ok ? `to ${sig(worst.rel, 1)}` : `only to ${sig(worst.rel, 2)}: matter or charge was made or lost`}${skipped ? `; ${skipped} through a cross-section that isn't planar not checked` : ''}`,
    details: { worst },
  };
}

// a conserved combination's [index, weight] pairs (facts.js: stretches, then the terminals' charges)
// in index order; a dense vector (src before perf-traces' 72a5612) read the same
const pairsOf = (w) => (w.length === 0 || Array.isArray(w[0]) ? [...w].sort((p, q) => p[0] - q[0]) : Array.from(w, (x, s) => [s, x]).filter(([, x]) => x));

