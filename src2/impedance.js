// Small signal about a certified steady state: the admittance Y(ω) of the held terminals, and the
// impedance Z(ω) = 1/Y at one of them, on the pencil J + iω·M of the one assembler (assemble.js).
//
// impedance(model, state, { terminals = ['right'], omegas, ...options })
//   → { ok, omega, terminals, Y: { re, im }, currents: { re, im }, Z?: { re, im }, points,
//       diagnostics } | { ok: false, reason }
//
// The state is a steady state Newton certified (steady.js: status 'steady', this model's), and is
// checked again here: evaluated at its drive sample, every row within Newton's own floor (a row of
// a conserved stretch within its stretch's summed floors, since the row a law replaced telescopes).
// The drives are frozen there. Every terminal is held at a voltage (the slice has no other drive):
// each named one in turn is excited by a unit δV, the others at AC ground (δV = 0). omegas are
// angular frequencies (rad/s), finite and ≥ 0; ω = 0 is the DC limit, on the fixed-amount manifold.
//
// The equations, at each ω, on the solved rows:
//   (J + iωM)·δx + (∂F/∂V̂ + iω·∂S/∂V̂)·δV̂ = 0,        V̂ = V/V_T,
// J and M bound from their own stencils (never a difference of two assemblies), and the drive's
// columns from the same stencils' drive parts (layout.js): the perturbation enters through the held
// levels' values and the plates' voltages, never through a multiplier. Each terminal's δV̂ is a
// border unknown of the pencil, pinned by its own row (1 at the driven terminal, 0 elsewhere), so
// that a stencil's drive part stays in its form: coef·(δη_1 − z·δV̂) is contracted as one
// compensated difference (a forcing column moved to the right-hand side would sum a majority
// conductance's terms in doubles and round away what passes: 3e-7 of a diode's current at 0.3 V,
// its balance rows "satisfied" to 1e-32 of the rounded forcing). Each conserved combination
// w of the drive's facts takes a balance row of its support, as in the steady solve, written as
// its amount's change: wᵀM·δx = −wᵀ∂S/∂V̂·δV̂ (zero for a closed stretch's amount). That is the
// same answer at every ω > 0, exactly: wᵀJ = 0 and wᵀ∂F/∂V̂ = 0 hold identically (the
// combination is conserved by every column), so the replaced row is implied by the others and the
// law. It also keeps the pencil regular as ω → 0, where without it a closed amount is an
// eigenvalue of order iω (options.laws: false drops it, for a twin; then ω = 0 is refused, and the
// factor is always probed: without the law that mode is held by iωM alone, which no row's floor
// sees below ω ~ 1e-23 rad/s).
//
// Islands. A region a junction's leak alone connects to the rest (a transistor's open base, a MOS
// inversion layer fed through the bulk by minority carriers, a well behind barriers, two species a
// fast reaction joins beside a slow one) makes the pencil singular to working precision at low ω:
// eliminated toward the region, the last pivot is a large conductance less itself, the leak left,
// 17 digits down in an inversion layer. Such a set S of balance rows (islandsOf: rows joined by
// channels within ratio 1e-8 of their group's strongest, not its whole group, held by no exchange
// and holding no law's row) is given a border unknown s, its level: one row k of S becomes the pin
// x_k − s = 0, and k's equation moves to a border row that sums every row of S. Internal transfers
// and reactions cancel there exactly (their scatter weights are ±1 on two of its rows), leaving
// the leaks and iω times the island's storage: its charge balance. An invertible row operation and
// a renaming, so exact at every ω, and the factor no longer subtracts the island's conductances
// from themselves (a MOS capacitor's C(ω) from 1e-12 rad/s up, and Y(0) = 0, where every ω ≤ 1
// rad/s was refused). A refused factor is tried again with other exchange budgets (the operator's
// exchanges are a heuristic, and a face's multiplier, its block's diagonal zero until its
// neighbour is eliminated, can be left singular by exchanges made for digits lost elsewhere).
//
// The current at terminal a, positive into the device, per volt of δV_b:
//   δI_a = (F/V_T)·[ Σ over a's held boxes of z·(δR + iω·δSR) + iω·δQ_a ],
// the derivative of the readback (readout.js): each held box's completed balance R with its
// storage SR, and the terminal's charge Q (its plate stores and its boxes' Gauss readbacks), from
// the readback stencils Jr, Mr, Mq and their drive-only twins, each term evaluated in difference
// form: coef·(form·δx + drive·δV̂) as one compensated sum, δx with its low word (the solve's pair),
// so that a level beside a held one keeps its digits.
//
// Readings. With two terminals, one at each end, every cut between neighbouring nodes carries the
// same total current (conduction F·Σ z·δN plus displacement iω·F·δD, every channel crossing it):
// Σ_i z_i·(each balance row) + iω·(Gauss row) is zero at every node. So the left terminal's
// current is read at its readback, at minus the right one's, and at each cut, each from the same
// channel slopes. A reading's terms carry the operator's own coefficients (a slope times small
// integers: exact), its conduction and its iω parts summed apart, compensated, and multiplied by
// ω and F/V_T once at the end, so it is exactly the functional the rows hold to. Its round-off is
// the same functional applied term by term in absolute value to the solve's last correction
// (operator.js: the correction at the returned iterate, its error estimate component by
// component), plus its rounding: an estimate, not a bound. The reading of least round-off is
// reported (points[q].readAt), and every other must agree with it within ten times their two
// round-offs plus 1e-2·currentTol of the current. With more terminals each is read at its readback
// alone. (Every reading is a functional of one δx with one set of slopes, so the agreement sees an
// error in one family, not one they share.)
//
// The solve refines a (hi, lo) pair against the operator's exact action, each row to its own floor
// (atol): what the pair can resolve, 64ε² of the row's sensitivity to the potentials per unit drive
// (Σ|J| + ω·Σ|M| on its level and φ̂ columns, from the pencil's own stencils; a law's from its
// coefficients; an island's pin likewise), since a row whose terms all vanish at the solution can't
// pass a relative test on rounding dust (at DC an equilibrium shifts as a whole, every flux term
// zero); a terminal's pin's floor is ε of a thermal volt.
//
// Only voltages drive here. A chemical drive (a reservoir's μ holding a species at a contact)
// would enter the same way: its hold's level reading a μ control as it reads V̂ now, that control a
// pinned border unknown beside the terminals', its response the hold's supply per δμ. The slice's
// holds read terminal voltages alone, so it isn't built.
//
// Each frequency is ok when its factor (probed: a singular pencil is refused, never solved) and
// every column's solve converged, each current's round-off is within currentTol of its size, and
// the readings agree. An exact zero is an answer at DC from a reading with no conduction terms (a
// blocking terminal's iω·δQ: exactly 0 whatever δx, so the other readings' disagreement is δx's,
// not the current's), and at any ω from a reading with no terms at all (nothing charged reaches
// the terminal) or from a response that is exactly zero (a terminal whose voltage nothing reads);
// anywhere else it is underflow, refused. An ω > 0 whose product with the device's
// smallest storage coefficient is below 2^-1022/ε (~1e-292) is refused: products there lose their
// digits to the subnormal range (1e-315 rad/s read the salt cell's C·ω 30% off). A Z = 1/Y beyond
// the double range is refused too (Y is kept). Otherwise points[q] says why, and its Y, Z, currents
// and readbacks are NaN: never a silent number.
//
// What ok doesn't promise. It is the current to currentTol (1e-6) of |I|, in |I|'s scale: a part of
// Z far smaller than |Z| (the loss of a nearly ideal capacitor, Re Z at 1e-13 of |Z|) carries no
// promise of its own, though it is usually right far below that. And roundoff is the round-off of
// this linear solve and its readings alone: it knows nothing of the grid's error (the salt cell's
// default grid is 3.8e-3 from Macdonald's Z beside a roundoff of 9e-16) or of the steady state's
// (a level certified 2e-8 RT from its root moves Y by 3e-10 of itself).
//
// Outputs: omega (Float64Array); terminals (the driven ones' names); Y (k×k per ω, flat, index
// (q·k + a)·k + b: S/m², δI_a per δV_b, a and b over the driven terminals); currents (every
// terminal's, nt×k per ω, index (q·nt + a)·k + b); Z (one driven terminal: 1/Y, Ω·m²; a zero
// admittance has Z = Infinity + 0i); points[q] = { omega, ok, reason?, readAt, roundoff (the
// reported reading's round-off over its current, the worst column's), spread (the readings'
// largest disagreement beyond ten times their round-offs, over the current: what only the floor
// let through, 0 where every reading agrees within its own round-off), solve: { steps, backward, forward, digitsLost } (the
// worst column's) }; diagnostics: { laws, islands (each island's row count and pin), readings (the
// name of each reading), readbacks (each column's readback current at every terminal, the same
// layout as currents: the twin a Kirchhoff check reads), factorizations, refinementSteps,
// exchanges }.
//
// Options: terminals, omegas; laws (true), islands (true), islandRatio (1e-8), probe (true),
// maxExchanges (4, the first budget tried), rtol (1e-13), xtol (1e-12), maxSteps (8) for the solve;
// currentTol (1e-6); stateRtol (1e-11) and stateAtolRT (1e-13), the steady state's check (Newton's
// own), each at most 1e-6.
//
// Hooks, for profiles and tests: options.response({ q, omega, terminal, x, xLo, correction, pins })
// after each column's solve (x + xLo the response per unit δV̂ of that terminal: the first n
// entries the layout's slots, then each terminal's δV̂ from index pins, then each island's level;
// views of the call's own work arrays, valid only inside the hook); options.trace({ q, omega,
// terminal, readings }) with every reading of every current, its value and round-off.
//
// Cost: one complex factor per frequency (probed), one refined solve per driven terminal. All
// work arrays are made at the call's start and reused for every frequency; the operator's factor
// storage is the plan's, reused by every bind.
import { compileOperator } from './operator.js';
import { evaluate, workspace } from './assemble.js';
import { form } from './forms.js';
import { lawsOf, floors } from './steady.js';
import { stateFacts } from './facts.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { pairResolution } from './row-floor.js';

const OPTIONS = {
  terminals: ['right'], laws: true, probe: true, rtol: 1e-13, xtol: 1e-12, maxSteps: 8, currentTol: 1e-6,
  islands: true, islandRatio: 1e-8, maxExchanges: 4,
  // the steady state's check: Newton's own row test (steady.js)
  stateRtol: 1e-11, stateAtolRT: 1e-13,
};
const EPS = Number.EPSILON;
const NORMAL = 2.2250738585072014e-308 / EPS; // (products below it have lost digits to the subnormal range)

// (a + ib)/(c + id), Smith's scaling
function cdiv(a, b, c, d, out) {
  if (Math.abs(c) >= Math.abs(d)) {
    const r = d / c, den = c + d * r;
    out[0] = (a + b * r) / den; out[1] = (b - a * r) / den;
  } else {
    const r = c / d, den = c * r + d;
    out[0] = (a * r + b) / den; out[1] = (b * r - a) / den;
  }
  return out;
}

// Islands: sets of balance rows coupled strongly among themselves and only weakly to the rest (a
// transistor's open base, an inversion layer fed by minority carriers through the bulk, a well
// behind barriers, two species a fast reaction joins beside a slow one). Rows joined by any species
// channel form groups; within a group, the channels weaker than ratio·(its strongest) are cut, and
// the strong channels left join its rows into pieces. A piece of two rows or more that isn't its
// whole group, that holds no law's row (the law's amount fixes that mode) and that no exchange
// holds as strongly as ratio·(its weakest internal channel) is an island. Its pin is its row of
// strongest channels. A channel's strength is its conductance |∂rate/∂affinity| (an ideal link's
// is infinite, and a piece joined by ideal links alone is no island: nothing large cancels in it).
function islandsOf(L, D, ws, lawRows, ratio) {
  const n = L.n, conductance = (c) => (c.slot >= 0 ? Infinity : c.affinity ? Math.abs(ws.slopes[c.offset + c.affinity.input]) : 0);
  const find = (parent, a) => { while (parent[a] !== a) a = parent[a] = parent[parent[a]]; return a; };
  const internal = L.channels.filter((c) => c.carries === 'species' && c.rows.length >= 2 && c.readback.length === 0 && conductance(c) > 0).map((c) => ({ c, g: conductance(c) }));
  const group = Int32Array.from({ length: n }, (_, k) => k), piece = Int32Array.from({ length: n }, (_, k) => k);
  for (const { c } of internal) for (let j = 1; j < c.rows.length; j++) group[find(group, c.rows[j])] = find(group, c.rows[0]);
  const gmax = new Float64Array(n);
  for (const { c, g } of internal) { const r = find(group, c.rows[0]); if (g < Infinity && g > gmax[r]) gmax[r] = g; }
  const strong = internal.filter(({ c, g }) => g >= ratio * gmax[find(group, c.rows[0])]);
  for (const { c } of strong) for (let j = 1; j < c.rows.length; j++) piece[find(piece, c.rows[j])] = find(piece, c.rows[0]);
  const members = new Map(), weakest = new Map(), around = new Float64Array(n);
  for (let r = 0; r < n; r++) {
    if (L.rowKind[r] !== 'balance') continue;
    const p = find(piece, r);
    if (!members.has(p)) members.set(p, []);
    members.get(p).push(r);
  }
  for (const { c, g } of strong) {
    const p = find(piece, c.rows[0]);
    if (g < Infinity) weakest.set(p, Math.min(weakest.get(p) ?? Infinity, g));
    for (const r of c.rows) around[r] += g < Infinity ? g : 0;
  }
  const groupSize = new Map();
  for (let r = 0; r < n; r++) if (L.rowKind[r] === 'balance') { const gr = find(group, r); groupSize.set(gr, (groupSize.get(gr) ?? 0) + 1); }
  const out = [];
  for (const [p, rows] of members) {
    if (rows.length < 2 || rows.length === groupSize.get(find(group, rows[0])) || rows.some((r) => lawRows.has(r))) continue;
    // (a piece joined only by ideal links, a face's two edge rows in a weak region, holds no large
    // conductance to cancel: not an island)
    if (!weakest.has(p)) continue;
    const set = new Set(rows), wk = weakest.get(p);
    if (L.channels.some((c) => c.readback.length && c.rows.some((r) => set.has(r)) && conductance(c) >= ratio * wk)) continue;
    let pin = rows[0];
    for (const r of rows) if (around[r] > around[pin]) pin = r;
    out.push({ rows, pin });
  }
  return out;
}

function refuse(reason) {
  return { ok: false, reason };
}

export function impedance(model, state, options = {}) {
  const opts = { ...OPTIONS, ...options };
  const L = model.layout, D = model.facts, { n } = L, nt = model.terminals.length;
  // --- the request
  const names = typeof opts.terminals === 'string' ? [opts.terminals] : opts.terminals;
  if (!Array.isArray(names) || !names.length) return refuse('impedance: terminals must name at least one terminal');
  const driven = [];
  for (const name of names) {
    const t = model.terminals.findIndex((term) => term.name === name);
    if (t < 0) return refuse(`impedance: no terminal ${JSON.stringify(name)} (this device has ${model.terminals.map((term) => term.name).join(', ')})`);
    if (driven.includes(t)) return refuse(`impedance: terminal ${name} is named twice`);
    driven.push(t);
  }
  const k = driven.length;
  const omegas = opts.omegas;
  if (!(Array.isArray(omegas) || ArrayBuffer.isView(omegas)) || !omegas.length) return refuse('impedance: omegas must be a non-empty list of angular frequencies (rad/s)');
  for (const w of omegas) if (!(typeof w === 'number' && Number.isFinite(w) && w >= 0)) return refuse(`impedance: an angular frequency must be finite and ≥ 0, got ${w}`);
  for (const key of ['rtol', 'xtol', 'currentTol']) if (!(opts[key] >= 0 && opts[key] < Infinity)) return refuse(`impedance: ${key} must be finite and ≥ 0`);
  if (!Number.isSafeInteger(opts.maxSteps) || opts.maxSteps < 0) return refuse('impedance: maxSteps must be an integer ≥ 0');
  if (!Number.isSafeInteger(opts.maxExchanges) || opts.maxExchanges < 0) return refuse('impedance: maxExchanges must be an integer ≥ 0');
  for (const key of ['stateRtol', 'stateAtolRT']) if (!(opts[key] >= 0 && opts[key] <= 1e-6)) return refuse(`impedance: ${key} must be in [0, 1e-6] (the steady state's check)`);
  if (!(opts.islandRatio > 0 && opts.islandRatio < 1)) return refuse('impedance: islandRatio must be in (0, 1)');

  // --- the steady state
  if (!state || state.modelKey !== model.key) return refuse('impedance: the state is not this model\'s');
  if (state.status !== 'steady') return refuse(`impedance: the state must be a steady state Newton certified (status 'steady'; this one is ${JSON.stringify(state.status)})`);
  if (!(state.u instanceof Float64Array && state.uLo instanceof Float64Array && state.u.length === n && state.uLo.length === n)) return refuse('impedance: the state\'s unknowns don\'t match the model');
  if (!(state.driveSample instanceof Float64Array) || state.driveSample.length !== nt || !state.driveSample.every(Number.isFinite)) return refuse('impedance: the state has no drive sample');
  if (model.drive(state.controls ?? {}).kinds.some((kind) => kind !== 'V')) return refuse('impedance: a current drive is not in the 2.0 slice');
  const Vhat = Float64Array.from(state.driveSample), u = state.u, uLo = state.uLo;
  const ws = evaluate(model, u, uLo, Vhat, workspace(model));
  for (const a of [ws.F, ws.amount, ws.rate, ws.slopes]) if (!a.every(Number.isFinite)) return refuse('impedance: the state overflows a rate or an amount');
  const drive = model.drive();
  const conservedStretch = new Uint8Array(D.ns);
  for (const w of drive.conserved) for (let s = 0; s < D.ns; s++) if (w[s] !== 0) conservedStretch[s] = 1;
  {
    const limit = floors(L, ws, { rtol: opts.stateRtol, atolRT: opts.stateAtolRT }, new Float64Array(n));
    const stretchLimit = new Float64Array(D.ns);
    for (let r = 0; r < n; r++) if (L.rowKind[r] === 'balance') stretchLimit[D.stretches.id[r]] += limit[r];
    for (let r = 0; r < n; r++) {
      const s = L.rowKind[r] === 'balance' ? D.stretches.id[r] : -1;
      const allowed = s >= 0 && conservedStretch[s] ? stretchLimit[s] : limit[r];
      if (!(Math.abs(ws.F[r]) <= allowed)) {
        return refuse(`impedance: the state is not steady at ${L.keys[r]} (residual ${ws.F[r].toExponential(3)}, Newton's floor ${allowed.toExponential(3)}): solve it first`);
      }
    }
  }

  // --- the pencil: the solved rows, then each terminal's V̂ as a border unknown pinned by its own
  // row, so that every stencil's drive part is in its form (the operator contracts form·x in
  // difference form, compensated: a level beside a held one keeps its digits, where a forcing
  // column summed into a right-hand side would round a majority conductance's term at its own ulp
  // and lose the small ones beside it, 3e-7 of a diode's current); the right-hand side is then the
  // unit pin alone. Each conserved combination takes a row as in the steady solve, its forms with
  // their drive parts too (bordered where they read one).
  const amounts = stateFacts(L, D, ws).amounts;
  let laws = [];
  if (opts.laws && drive.conserved.length) {
    try {
      laws = lawsOf(model, drive, amounts, ws.amount);
    } catch (error) {
      return refuse(`impedance: the conserved amounts can't take rows: ${error.message}`);
    }
  }
  const S = L.stencils;
  const withDrive = (f, d) => (d ? form([...f.slots, ...Array.from(d.slots, (t) => n + t)], [...f.weights, ...d.weights]) : f);
  const driveForm = (x) => (x.drive.length ? form(x.drive.map(([t]) => t), x.drive.map(([, w]) => w)) : null);
  const islands = opts.islands ? islandsOf(L, D, ws, new Set(laws.map((law) => law.row)), opts.islandRatio) : [];
  const nb = nt + islands.length; // the border: each terminal's V̂, then each island's level
  const pinned = new Map(islands.map((isl, i) => [isl.pin, i]));
  const member = new Map();
  islands.forEach((isl, i) => { for (const r of isl.rows) member.set(r, i); });
  // a stencil's scatter on the transformed rows: an island's pinned row gives its equation to the
  // island's border row, which sums every row of the island (internal transfers cancel exactly:
  // their weights are ±1 on two of its rows)
  const sums = new Float64Array(islands.length);
  const transform = (sc) => {
    if (!islands.length) return sc;
    sums.fill(0);
    let touched = false;
    const rows = [], weights = [];
    for (let k = 0; k < sc.slots.length; k++) {
      const r = sc.slots[k], i = member.get(r);
      if (i !== undefined) { sums[i] += sc.weights[k]; touched = true; }
      if (!pinned.has(r)) { rows.push(r); weights.push(sc.weights[k]); }
    }
    if (!touched) return sc;
    for (let i = 0; i < islands.length; i++) if (sums[i] !== 0) { rows.push(n + nt + i); weights.push(sums[i]); }
    return form(rows, weights);
  };
  const pencilJ = [...S.J.map((st) => ({ scatter: transform(st.scatter), form: withDrive(st.form, st.drive) })), ...S.JV.map((st) => ({ scatter: transform(st.scatter), form: withDrive(form([], []), st.drive) }))];
  const pencilM = [...S.M.map((st) => ({ scatter: transform(st.scatter), form: withDrive(st.form, st.drive) })), ...S.MV.map((st) => ({ scatter: transform(st.scatter), form: withDrive(form([], []), st.drive) }))];
  const pins = [
    ...model.terminals.map((_, t) => ({ scatter: form([n + t], [1]), form: form([n + t], [1]) })),
    ...islands.map((isl, i) => ({ scatter: form([isl.pin], [1]), form: form([isl.pin, n + nt + i], [1, -1]) })),
  ];
  const lawForms = laws.map((law) => law.terms.flatMap(({ store }) => store.inputs.map((x) => withDrive(x.form, driveForm(x)))));
  const lawLocal = laws.map((law, j) => law.local && lawForms[j].every((f) => f.slots.every((sl) => sl < n)));
  const plan = compileOperator({
    sizes: L.sizes, border: nb, J: pencilJ, M: pencilM, fixed: pins,
    laws: laws.map((law, j) => ({ row: law.row, local: lawLocal[j], forms: lawForms[j] })),
  });
  const coefJ = Float64Array.from([...ws.coefJ, ...ws.coefJV]), coefM = Float64Array.from([...ws.coefM, ...ws.coefMV]);
  const lawCoef = [];
  for (const law of laws) for (const { store, weight } of law.terms) for (let j = 0; j < store.inputs.length; j++) lawCoef.push(weight * ws.slopes[store.offset + j]);
  // each row's sensitivity to the potentials per unit drive, J and M apart, from the pencil's own
  // stencils (its floor below: the island rows and pins included)
  const rowJ = new Float64Array(n + nb), rowM = new Float64Array(n + nb);
  {
    const potential = (sl) => sl >= n || L.kind[sl] === 'phi' || L.kind[sl] === 'level';
    for (const [list, coef, sens] of [[pencilJ, coefJ, rowJ], [pencilM, coefM, rowM]]) {
      list.forEach((st, j) => {
        let f = 0;
        for (let q = 0; q < st.form.slots.length; q++) if (potential(st.form.slots[q])) f += Math.abs(st.form.weights[q]);
        for (let q = 0; q < st.scatter.slots.length; q++) sens[st.scatter.slots[q]] += Math.abs(st.scatter.weights[q] * coef[j]) * f;
      });
    }
  }

  // --- the readings, compiled once: each a list of terms coef·(form·δx + drive·δV̂), each term's
  // value multiplied by factor (real) or iω·factor (storage and displacement: im = 1), into one
  // current (A/m² per volt); a term with a slot alone (a multiplier's rate) is that slot
  const per = FARADAY / model.VT;
  const terms = []; // { reading, coef(ws) index into a coefficient array, list, form, drive, factor, im }
  const readings = []; // { kind: 'readback' | 'cut', terminal, sign, g? }
  const families = [
    ['Jr', 'coefJr', 0], ['JrV', 'coefJrV', 0], ['Mr', 'coefMr', 1], ['MrV', 'coefMrV', 1],
  ];
  for (let a = 0; a < nt; a++) {
    const index = readings.length;
    readings.push({ kind: 'readback', terminal: a, sign: 1, at: `${model.terminals[a].name}'s readback` });
    for (const [list, coef, im] of families) {
      S[list].forEach((st, j) => {
        for (let q = 0; q < st.scatter.slots.length; q++) {
          const rb = L.readbacks[st.scatter.slots[q]];
          if (rb.terminal !== a || rb.kind !== 'supply' || rb.gauge === 0) continue;
          terms.push({ reading: index, coef: ws[coef], j, form: st.form ?? null, drive: st.drive ?? null, factor: rb.gauge * st.scatter.weights[q], im });
        }
      });
    }
    for (const [list, coef] of [['Mq', 'coefMq'], ['MqV', 'coefMqV']]) {
      S[list].forEach((st, j) => {
        for (let q = 0; q < st.scatter.slots.length; q++) {
          if (st.scatter.slots[q] !== a) continue;
          terms.push({ reading: index, coef: ws[coef], j, form: st.form ?? null, drive: st.drive ?? null, factor: st.scatter.weights[q], im: 1 });
        }
      });
    }
  }
  // cuts: with two terminals at the two ends, between each pair of neighbouring nodes
  const nodeOf = (row) => (row < n ? L.node[row] : L.readbacks[row - n].node);
  const terminalNodes = model.terminals.map(() => []);
  for (const rb of L.readbacks) terminalNodes[rb.terminal].push(rb.node);
  for (const st of L.stores) if (st.terminal >= 0) terminalNodes[st.terminal].push(st.box);
  const span = terminalNodes.map((list) => [Math.min(...list), Math.max(...list)]);
  const ends = nt === 2 && span[0][1] < span[1][0] ? [0, 1] : nt === 2 && span[1][1] < span[0][0] ? [1, 0] : null;
  const unitConst = Float64Array.of(1);
  if (ends) {
    // (the left terminal's current is minus the right one's readback: a reading of the same current)
    readings[ends[1]].sign = -1;
    readings[ends[1]].of = ends[0];
    const last = model.spec.grid.nNodes - 1, byCut = new Map();
    for (const c of L.channels) {
      const nodes = c.ends.map(({ row }) => nodeOf(row));
      const lo = Math.min(...nodes), hi = Math.max(...nodes);
      for (let g = Math.max(lo, span[ends[0]][1]); g < Math.min(hi, span[ends[1]][0]); g++) {
        // the charge it carries to the right of the cut, per unit rate
        let w = 0;
        c.ends.forEach(({ row, nu }, e) => { if (nodes[e] > g) w += nu * (c.carries === 'species' ? (row < n ? L.gauge[row] : L.readbacks[row - n].gauge) : 1); });
        if (w === 0) continue;
        if (!byCut.has(g)) byCut.set(g, []);
        byCut.get(g).push({ c, w });
      }
    }
    for (let g = 0; g < last; g++) {
      const list = byCut.get(g);
      if (!list) continue;
      const index = readings.length;
      readings.push({ kind: 'cut', terminal: ends[0], sign: 1, g, at: `the cut between nodes ${g} and ${g + 1}` });
      for (const { c, w } of list) {
        const im = c.carries === 'charge' ? 1 : 0;
        if (c.slot >= 0) terms.push({ reading: index, coef: unitConst, j: 0, form: { slots: Int32Array.of(c.slot), weights: Float64Array.of(1) }, drive: null, factor: w, im });
        else c.inputs.forEach((x, q) => terms.push({ reading: index, coef: ws.slopes, j: c.offset + q, form: x.form.slots.length ? x.form : null, drive: x.drive.length ? { slots: Int32Array.from(x.drive, ([t]) => t), weights: Float64Array.from(x.drive, ([, v]) => v) } : null, factor: w, im }));
      }
    }
  }
  const nr = readings.length;
  const noTerms = new Uint8Array(nr).fill(1), conductionFree = new Uint8Array(nr).fill(1);
  for (const t of terms) { noTerms[t.reading] = 0; if (!t.im) conductionFree[t.reading] = 0; }
  // flatten the terms for the loop
  const T = terms.length;
  // (each term's coefficient is the operator's own, a slope times a small integer, the charge it
  // carries and its scatter weight: exact, so the readings are the functionals the rows hold to;
  // F/V_T and ω multiply each reading once, at the end. A coefficient rounded per term, slope·F/V_T,
  // left ε of every term in the net: 1e-14 of a reverse junction's current, where drift and
  // diffusion cancel across its depletion region)
  for (const t of terms) if (!Number.isInteger(t.factor)) throw new Error(`impedance: a reading's weight ${t.factor} isn't an integer`);
  const tReading = Int32Array.from(terms, (t) => t.reading), tCoef = Float64Array.from(terms, (t) => t.coef[t.j] * t.factor), tIm = Uint8Array.from(terms, (t) => t.im);
  const tFormStart = new Int32Array(T + 1), tDriveStart = new Int32Array(T + 1);
  for (let j = 0; j < T; j++) {
    tFormStart[j + 1] = tFormStart[j] + (terms[j].form ? terms[j].form.slots.length : 0);
    tDriveStart[j + 1] = tDriveStart[j] + (terms[j].drive ? terms[j].drive.slots.length : 0);
  }
  const tFormSlot = new Int32Array(tFormStart[T]), tFormW = new Float64Array(tFormStart[T]);
  const tDriveT = new Int32Array(tDriveStart[T]), tDriveW = new Float64Array(tDriveStart[T]);
  terms.forEach((t, j) => {
    if (t.form) { tFormSlot.set(t.form.slots, tFormStart[j]); tFormW.set(t.form.weights, tFormStart[j]); }
    if (t.drive) { tDriveT.set(t.drive.slots, tDriveStart[j]); tDriveW.set(t.drive.weights, tDriveStart[j]); }
  });

  // --- work arrays, once
  const size = plan.size;
  const rhs = { re: new Float64Array(size), im: new Float64Array(size) };
  const x = { re: new Float64Array(size), im: new Float64Array(size) };
  const xLo = { re: new Float64Array(size), im: new Float64Array(size) };
  const dx = { re: new Float64Array(size), im: new Float64Array(size) };
  const balRe = new Float64Array(n + nb), balIm = new Float64Array(n + nb), lawZero = new Float64Array(laws.length);
  const value = new Float64Array(4 * nr), parts = new Float64Array(8 * nr), gross = new Float64Array(nr), resolution = new Float64Array(nr);
  const accRe = new Float64Array(2), accIm = new Float64Array(2), cur = new Float64Array(2), pair = new Float64Array(2);
  // Each row's floor (the solve's per-row atol): what the pair iterate can resolve, 64ε² of the
  // row's sensitivity to the potentials per unit drive (Σ|J| + ω·Σ|M| on the level and φ̂ columns).
  // A row whose terms all vanish at the solution can't pass a relative test on rounding dust: at
  // DC an equilibrium shifts as a whole, every flux term zero (a blocking plate driven at ω = 0).
  // A law's row likewise, from its coefficients. A pin's: the drive vector is known to ε of a
  // thermal volt (an AC-grounded terminal's pin, exactly 0, kept 2e-27 of a Schur
  // back-substitution's dust in the blocking cell).
  const atol = new Float64Array(size), fixedFloor = new Uint8Array(size);
  for (let t = 0; t < nt; t++) { atol[n + t] = EPS; fixedFloor[n + t] = 1; }
  islands.forEach((isl) => { atol[isl.pin] = pairResolution; fixedFloor[isl.pin] = 1; });
  {
    const isPotential = (sl) => sl >= n || L.kind[sl] === 'phi' || L.kind[sl] === 'level';
    let at = 0, y = n + nb;
    laws.forEach((law, j) => {
      let sens = 0;
      for (const f of lawForms[j]) {
        let w = 0;
        for (let k = 0; k < f.slots.length; k++) if (isPotential(f.slots[k])) w += Math.abs(f.weights[k]);
        sens += Math.abs(lawCoef[at++]) * w;
      }
      const row = lawLocal[j] ? law.row : y++; // (a law's equation: its row, or its border y)
      atol[row] = pairResolution * sens;
      fixedFloor[row] = 1;
    });
  }
  const bWeight = [0, 0], solveOptions = { rtol: opts.rtol, atol, xtol: opts.xtol, maxSteps: opts.maxSteps, lo: xLo, correction: dx };
  // (without its laws a closed amount's mode is held by iωM alone, which each row's floor can't see
  // below ω ~ 1e-23: the factor's probe is then the only check, so laws: false always probes)
  const factorOptions = { probe: opts.laws ? opts.probe : true, maxExchanges: opts.maxExchanges };
  const m = omegas.length;
  const omega = Float64Array.from(omegas);
  const Y = { re: new Float64Array(m * k * k).fill(NaN), im: new Float64Array(m * k * k).fill(NaN) };
  const currents = { re: new Float64Array(m * nt * k).fill(NaN), im: new Float64Array(m * nt * k).fill(NaN) };
  const readbackCurrents = { re: new Float64Array(m * nt * k).fill(NaN), im: new Float64Array(m * nt * k).fill(NaN) };
  const Z = k === 1 ? { re: new Float64Array(m).fill(NaN), im: new Float64Array(m).fill(NaN) } : undefined;
  const points = new Array(m);
  const diagnostics = { laws: laws.length, islands: islands.map((isl) => ({ rows: isl.rows.length, pin: L.keys[isl.pin] })), readings: readings.map((r) => r.at), factorizations: 0, refinementSteps: 0, exchanges: 0, readbacks: readbackCurrents };

  // every reading at (x + xLo, e_b), with its gross and its resolution (|d| through the same terms)
  function read(w) {
    // per reading, two compensated complex sums: A, the conduction terms, and B, the storage and
    // displacement terms; the current is (F/V_T)·(A + iω·B), rounded once
    parts.fill(0); gross.fill(0); resolution.fill(0);
    for (let j = 0; j < T; j++) {
      // the term's input, compensated: re and im of form·(x + xLo) + drive·(the pins)
      accRe[0] = accRe[1] = accIm[0] = accIm[1] = 0;
      let dRe = 0, dIm = 0;
      for (let q = tFormStart[j]; q < tFormStart[j + 1]; q++) {
        const s = tFormSlot[q], v = tFormW[q];
        addTerm(accRe, v, x.re[s], xLo.re[s]);
        addTerm(accIm, v, x.im[s], xLo.im[s]);
        dRe += v * dx.re[s]; dIm += v * dx.im[s];
      }
      for (let q = tDriveStart[j]; q < tDriveStart[j + 1]; q++) {
        const s = n + tDriveT[q], v = tDriveW[q];
        addTerm(accRe, v, x.re[s], xLo.re[s]);
        addTerm(accIm, v, x.im[s], xLo.im[s]);
        dRe += v * dx.re[s]; dIm += v * dx.im[s];
      }
      const c = tCoef[j], r = tReading[j], o = 8 * r + (tIm[j] ? 4 : 0), scale = tIm[j] ? w : 1;
      pair[0] = parts[o]; pair[1] = parts[o + 1]; addTerm(pair, c, accRe[0], accRe[1]); parts[o] = pair[0]; parts[o + 1] = pair[1];
      pair[0] = parts[o + 2]; pair[1] = parts[o + 3]; addTerm(pair, c, accIm[0], accIm[1]); parts[o + 2] = pair[0]; parts[o + 3] = pair[1];
      gross[r] += scale * Math.abs(c) * (Math.abs(accRe[0]) + Math.abs(accIm[0]));
      resolution[r] += scale * Math.abs(c) * (Math.abs(dRe) + Math.abs(dIm));
    }
    // each reading: (F/V_T)·(A + iω·B), with its rounding (the final products and sum, and what the
    // compensated terms leave) beside the correction's reach
    for (let r = 0; r < nr; r++) {
      const o = 8 * r, aRe = parts[o] + parts[o + 1], aIm = parts[o + 2] + parts[o + 3], bRe = parts[o + 4] + parts[o + 5], bIm = parts[o + 6] + parts[o + 7];
      const re = per * (aRe - w * bIm), im = per * (aIm + w * bRe);
      value[4 * r] = re; value[4 * r + 2] = im;
      resolution[r] = per * resolution[r] + 4 * EPS * per * (Math.abs(aRe) + Math.abs(aIm) + w * (Math.abs(bRe) + Math.abs(bIm))) + 8 * EPS * EPS * per * gross[r];
    }
  }

  // the smallest storage coefficient ω multiplies, in the pencil or a reading: below NORMAL its
  // product with ω has lost digits to the subnormal range (an ω of 1e-315 rad/s read the salt cell's
  // C·ω 30% off, and 1e-320 as an exact zero)
  let smallestM = Infinity;
  for (const c of coefM) if (c !== 0 && Math.abs(c) < smallestM) smallestM = Math.abs(c);
  for (let j = 0; j < T; j++) if (tIm[j] && tCoef[j] !== 0 && Math.abs(tCoef[j]) < smallestM) smallestM = Math.abs(tCoef[j]); // (a reading's iω part: ω multiplies its sum before F/V_T)
  const zq = new Float64Array(2);
  for (let q = 0; q < m; q++) {
    const w = omega[q];
    const point = { omega: w, ok: false };
    points[q] = point;
    if (w > 0 && w * smallestM < NORMAL) {
      point.reason = `ω = ${w} rad/s is below what doubles carry for this device: ω times its smallest storage coefficient (${smallestM.toExponential(2)}) is under ${NORMAL.toExponential(1)}, where products lose their digits (give ω = 0 for the DC limit)`;
      continue;
    }
    for (let r = 0; r < n + nb; r++) if (!fixedFloor[r]) atol[r] = pairResolution * (rowJ[r] + w * rowM[r]);
    bWeight[1] = w;
    let op, refusal = null;
    // (the operator's exchanges are a heuristic: a face's multiplier, its block's diagonal zero
    // until its neighbour is eliminated, can be left singular by exchanges made for lost digits
    // elsewhere, where fewer or more succeed: a well behind B = 28 barriers factors at 1e-12 rad/s
    // with one exchange or eight and not with four. A refused factor is tried again on the other
    // budgets before the point is refused; each that succeeds is probed as the first was)
    for (const budget of [factorOptions.maxExchanges, 1, 8, 16]) {
      try {
        op = plan.bind({ J: coefJ, M: coefM, laws: lawCoef, a: 1, b: w === 0 ? 0 : bWeight });
        op.factor({ ...factorOptions, maxExchanges: budget });
        refusal = null;
        break;
      } catch (error) {
        refusal ??= error.message;
      }
    }
    if (refusal) {
      point.reason = `the pencil at ω = ${w} rad/s is refused: ${refusal}`;
      continue;
    }
    let worst = null, why = null, readAt = null, worstRes = 0, worstSpread = 0;
    for (let col = 0; col < k && !why; col++) {
      const b = driven[col];
      // (the solved rows' forcing is in the forms; only the driven terminal's pin reads 1)
      balRe.fill(0); balRe[n + b] = 1;
      plan.packRhs(balRe, lawZero, rhs.re);
      plan.packRhs(balIm, lawZero, rhs.im);
      let report;
      try {
        report = op.solve(rhs, x, solveOptions);
      } catch (error) {
        why = `the solve at ω = ${w} rad/s (terminal ${model.terminals[b].name}) failed: ${error.message}`;
        break;
      }
      if (!worst || report.forward > worst.forward || !report.ok) worst = { steps: report.steps, backward: report.backward, forward: report.forward, digitsLost: report.digitsLost };
      if (!report.ok) {
        why = `the solve at ω = ${w} rad/s (terminal ${model.terminals[b].name}) did not converge: ${report.reason} after ${report.steps} steps, backward ${report.backward.toExponential(2)}, forward ${report.forward}, ${report.digitsLost.toFixed(1)} digits lost`;
        break;
      }
      read(w);
      // (a response that is exactly zero, a terminal nothing reads the voltage of, carries exactly
      // zero current: no product underflowed to make it)
      let silent = true;
      for (let i = 0; i < n && silent; i++) if (x.re[i] !== 0 || x.im[i] !== 0 || xLo.re[i] !== 0 || xLo.im[i] !== 0) silent = false; // (the device's slots: the driven pin is 1)
      if (opts.response) opts.response({ q, omega: w, terminal: model.terminals[b].name, x, xLo, correction: dx, pins: n });
      if (opts.trace) opts.trace({ q, omega: w, terminal: model.terminals[b].name, readings: readings.map((R, r) => ({ at: R.at, re: R.sign * value[4 * r], im: R.sign * value[4 * r + 2], roundoff: resolution[r] })) });
      // the readback at every terminal (the twin a Kirchhoff check reads)
      for (let a = 0; a < nt; a++) {
        const o = (q * nt + a) * k + col;
        readbackCurrents.re[o] = value[4 * a];
        readbackCurrents.im[o] = value[4 * a + 2];
      }
      // each terminal's current: its best-resolved reading; the others must agree with it
      for (let a = 0; a < nt; a++) {
        if (ends && a === ends[1]) continue; // (read with the other end: its negative)
        let best = -1;
        for (let r = 0; r < nr; r++) {
          const R = readings[r];
          if (!(R.terminal === a || (ends && R.of === a))) continue;
          if (best < 0 || resolution[r] < resolution[best]) best = r;
        }
        const sb = readings[best].sign, re = sb * value[4 * best], im = sb * value[4 * best + 2], res = resolution[best];
        const size = Math.hypot(re, im);
        // (at DC a reading with no conduction terms, a blocking terminal's iω·δQ, is exactly 0 by its
        // structure, whatever δx: the other readings' disagreement is then δx's error, not the current's)
        const structural = w === 0 && conductionFree[best] && !noTerms[best];
        for (let r = 0; r < nr && !structural; r++) {
          const R = readings[r];
          if (r === best || !(R.terminal === a || (ends && R.of === a))) continue;
          const vr = R.sign * value[4 * r], vi = R.sign * value[4 * r + 2], gap = Math.hypot(vr - re, vi - im);
          // (each resolution is the reading of one signed correction, an estimate, not a bound: the
          // true error has been 5 times it on accepted points; so ten times both, and a floor well
          // below what ok promises, 1e-2·currentTol of the current: two cuts 2.7e-14 apart of a
          // reverse junction's current were refused without it)
          const allowed = 10 * (resolution[r] + res) + 1e-2 * opts.currentTol * Math.max(size, Math.hypot(vr, vi));
          if (!(gap <= allowed)) {
            why = `the current at ω = ${w} rad/s isn't one current: ${R.at} reads ${vr.toExponential(6)} + ${vi.toExponential(6)}i A/(V·m²) ` +
              `where ${readings[best].at} reads ${re.toExponential(6)} + ${im.toExponential(6)}i, ${gap.toExponential(2)} apart beyond what their round-off allows (${allowed.toExponential(2)})`;
            break;
          }
          // (what only the floor allowed: the disagreement beyond ten times their round-offs)
          if (size > 0) worstSpread = Math.max(worstSpread, Math.max(0, gap - 10 * (resolution[r] + res)) / size);
        }
        if (why) break;
        // an exact zero is an answer only at DC (a blocking port's readback is iω·δQ alone) or from a
        // reading with no terms at all (nothing charged reaches the terminal); elsewhere it is underflow
        const exactZero = res === 0 && size === 0 && (w === 0 || noTerms[best] || silent);
        if (!(res <= opts.currentTol * size && size > 0) && !exactZero) {
          why = size === 0
            ? `the current at ω = ${w} rad/s (terminal ${model.terminals[a].name}, driven at ${model.terminals[b].name}) reads exactly 0 (${readings[best].at}), which only a terminal nothing charged reaches can carry at ω > 0: its terms underflow`
            : `the current at ω = ${w} rad/s (terminal ${model.terminals[a].name}, driven at ${model.terminals[b].name}) isn't resolved: ${re.toExponential(4)} + ${im.toExponential(4)}i A/(V·m²) ` +
              `at best to ${res.toExponential(2)} (${readings[best].at})`;
          break;
        }
        worstRes = Math.max(worstRes, size > 0 ? res / size : 0);
        if (a === b || readAt === null) readAt = readings[best].at;
        const o = (q * nt + a) * k + col;
        currents.re[o] = re; currents.im[o] = im;
        if (ends) {
          const o2 = (q * nt + ends[1]) * k + col;
          currents.re[o2] = -re; currents.im[o2] = -im;
        }
      }
    }
    const d = op.diagnostics;
    diagnostics.factorizations += d.factorizations;
    diagnostics.refinementSteps += d.refinementSteps;
    diagnostics.exchanges = Math.max(diagnostics.exchanges, d.exchanges.length);
    point.solve = worst;
    if (why) {
      point.reason = why;
      for (let a = 0; a < nt; a++) {
        for (let col = 0; col < k; col++) {
          const o = (q * nt + a) * k + col;
          currents.re[o] = currents.im[o] = readbackCurrents.re[o] = readbackCurrents.im[o] = NaN;
        }
      }
      continue;
    }
    point.ok = true;
    point.readAt = readAt;
    point.roundoff = worstRes;
    point.spread = worstSpread;
    for (let a = 0; a < k; a++) {
      for (let col = 0; col < k; col++) {
        Y.re[(q * k + a) * k + col] = currents.re[(q * nt + driven[a]) * k + col];
        Y.im[(q * k + a) * k + col] = currents.im[(q * nt + driven[a]) * k + col];
      }
    }
    if (Z) {
      const yr = Y.re[q], yi = Y.im[q];
      if (yr === 0 && yi === 0) { Z.re[q] = Infinity; Z.im[q] = 0; }
      else {
        cdiv(1, 0, yr, yi, zq);
        if (Number.isFinite(zq[0]) && Number.isFinite(zq[1])) { Z.re[q] = zq[0]; Z.im[q] = zq[1]; }
        else {
          // (Y is right, and kept; its reciprocal is beyond the double range)
          point.ok = false;
          point.reason = `Z = 1/Y overflows at ω = ${w} rad/s (|Y| = ${Math.hypot(yr, yi).toExponential(3)} S/m²): read Y`;
        }
      }
    }
  }
  const out = { ok: points.every((p) => p.ok), omega, terminals: driven.map((t) => model.terminals[t].name), Y, currents, points, diagnostics };
  if (Z) out.Z = Z;
  return out;
}
