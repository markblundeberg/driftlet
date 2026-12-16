// Small signal about a certified steady state: the admittance Y(ω) of the held terminals, and the
// impedance Z(ω) = 1/Y at one of them, on the pencil J + iω·M of the one assembler (assemble.js).
//
// impedance(model, state, { terminals = ['right'], omegas, rates, ...options })
//   → { ok, omega, terminals, Y: { re, im }, currents: { re, im }, Z?: { re, im }, points,
//       diagnostics } | { ok: false, reason }
//
// The state is a steady state Newton certified (steady.js: status 'steady', this model's), and is
// checked again here: evaluated at its drive sample, every row within Newton's own floor (a row of
// a conserved stretch within its stretch's summed floors, since the row a law replaced telescopes).
// The drives are frozen there. Each named terminal in turn is excited by a unit δ of what drives
// it, the others' drives held (δ = 0): a held voltage's δV̂ (the others at AC ground), a source's
// behind its resistance (Y then per volt of the source: the resistance in series with the
// device), a held current's δ(I/F) (its voltage moving: Z = δV/δI read directly, every current
// of that column per volt of its δV, Y = 1/Z). (A held voltage where every other terminal holds its
// current is refused: by Kirchhoff its Y is 0 identically; and, one terminal driven, so is a terminal
// that passes nothing, a sealed end or a port of neutral species, or one whose every other terminal
// passes nothing or holds its current.) omegas are
// angular frequencies (rad/s), finite and ≥ 0; ω = 0 is the DC limit, on the fixed-amount manifold.
// Alternatively rates holds real numbers or {re, im} Laplace rates s (s⁻¹), continuing
// the same calculation from s = iω to J + sM and the current A + sB. With rates, result.s
// holds the split complex samples, each point has s, and omega is their imaginary part.
// At held voltages, terminal-coupled eigenvalues are poles of Y (zeros of Z); at a held current,
// poles of Z (zeros of the voltage-held Y).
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
// law. A held current's column is the exception (B's current column, +1 on its terminal's charge
// row): driven there, the law's amount changes by w[ns + t]·δ(I/F)/s, its right-hand side, and at
// DC there is no response (a blocking cell's plate charges; galvanostatic EIS at ω > 0 is fine). It also keeps the pencil regular as ω → 0, where without it a closed amount is an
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
// exchanges are a heuristic: a face's multiplier, where a tie is kept as one, its block's diagonal
// zero until its neighbour is eliminated, or a pivot elsewhere, can be left singular by exchanges
// made for digits lost elsewhere).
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
// same total current (conduction F·Σ z·δN plus displacement iω·F·δD, every channel crossing it,
// and iω·F·z·δn of a store whose balance and Gauss rows sit on either side: a conductor's surface charge):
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
// alone, or, where that is under its rounding and only one other passes anything, at that one's. (Every reading is a functional of one δx with one set of slopes, so the agreement sees an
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
// not the current's), and at DC for a terminal whose conduction reaches no other terminal's
// (dcReach: its dc current charges a closed region, 0 in any state; its readings must sit within
// ten times their round-off of 0, or it is refused as a misread structure), and at any ω from a
// reading with no terms at all (nothing charged reaches the terminal) or from a response that is
// exactly zero (a terminal whose voltage nothing reads); and at any ω at a terminal held at a current
// other than the one driven (its row holds δI = 0: a reference electrode's open circuit; its readings
// must sit within ten times their round-off of 0, as dcReach's); anywhere else it is underflow, refused.
// At DC an entry no dc path carries, between terminals that each share their conduction with
// another, is the field's alone (across a blocking face, a capacitor): 0 at an equilibrium but not
// by structure, so where it is the state's rounding it is refused naming that. An ω > 0 whose product with the device's
// smallest storage coefficient is below 2^-1022/ε (~1e-292) is refused: products there lose their
// digits to the subnormal range (1e-315 rad/s read the salt cell's C·ω 30% off). A Z = 1/Y beyond
// the double range is refused too (Y is kept). Otherwise points[q] says why, and its Y, Z, currents
// and readbacks are NaN: never a silent number. The call is then not ok, its reason the first refused
// point's, with how many were.
//
// For one driven terminal, grid.error with signal: true flags current crowding under a finite pad
// where the cell losses put the response in doubt (judgePads). It gives no numerical correction.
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
// Profiles (options.profiles, one driven terminal): each ok point carries profile, its response in
// the result's own readouts (mode-shapes.js impedanceShapes: phi, mu, c per node, terminals,
// interfaces, electrodes, ports, as a stability mode's profile), per volt of the driven terminal's
// δV at that ω (a held voltage's column as solved, per δV̂ = 1 over V_T; a held current's column
// divided by the δV it makes, so both are one response: the current reads Y per volt either way, and
// per unit current a profile is profile·Z), or behind a resistance per volt of its source, as Y is
// (the terminal's own δV then 1 − R·Y). Each terminal's charge where it has one: a current-held
// terminal's from its row's storage, a voltage-held one's (its plate's) from the readback's Mq
// stencils. A failed point has none (its reason says why).
//
// Hooks, for tests: options.response({ q, omega, terminal, x, xLo, correction, pins })
// after each column's solve (x + xLo the response per unit δV̂ of that terminal: the first n
// entries the layout's slots, then each terminal's δV̂ from index pins, then each island's level;
// views of the call's own work arrays, valid only inside the hook); options.trace({ q, omega,
// terminal, readings }) with every reading of every current, its value and round-off.
//
// Cost: one complex factor per frequency (probed), one refined solve per driven terminal. All
// work arrays are made at the call's start and reused for every frequency; the operator's factor
// storage is the plan's, reused by every bind.
import { told, namedError } from './names.js';
import { optionsProblem } from './options.js';
import { atCall } from './carry.js';
import { outside, cautions, frontCells } from './conditions.js';
import { solution } from './readout.js';
import { compileOperator } from './operator.js';
import { form, evaluateForm } from './forms.js';
import { FLOW_ERROR } from './grid-voice.js';
import { cutCells } from './grid.js';
import { lawsOf } from './steady.js';
import { stateFacts, weightOf } from './facts.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { pairResolution, lendFlow } from './row-floor.js';
import { islandsOf, islandBorder, factorPencil, steadyLinearization } from './linear-analysis.js';
import { slotReadouts, impedanceShapes } from './mode-shapes.js';
import { fig } from './plain-words.js';
import { signalLayers, layerCharge, signalError, signalWarning, signalFront, frontWarning, SIGNAL_ERROR } from './signal-layer.js';

const OPTIONS = {
  terminals: ['right'], profiles: false, laws: true, probe: true, rtol: 1e-13, xtol: 1e-12, maxSteps: 8, currentTol: 1e-6,
  islands: true, islandRatio: 1e-8, maxExchanges: 4,
  // the steady state's check: Newton's own row test (steady.js)
  stateRtol: 1e-11, stateAtolRT: 1e-13,
};
const EPS = Number.EPSILON;
const NORMAL = 2.2250738585072014e-308 / EPS; // (products below it have lost digits to the subnormal range)

// The dc reach (ω = 0), by structure. At DC a balance row's storage drops out, leaving Σ ν·δrate over
// the channels that feed it = 0; a row only one channel feeds (an adsorbate on its sites, an immobile
// reactant) forces that channel's δrate to 0, so it carries nothing at DC: pruned, repeatedly. The
// channels left that carry species and have slopes (a constant rate, a light's, has no δrate) join
// rows into components, through which a dc current can pass. By charge conservation per channel
// (Σ z·ν = 0 over its ends, checked), Σ over a component's charged supplies of z·δR is −Σ over its
// solved rows of z·(their balance), 0 at DC. So a terminal whose charged supplies share no component
// with another terminal's carries no dc current, in any state, whatever drives the device: its row
// of Y(0) is exactly 0 (a blocking face's far side, a pseudo-capacitance). Returns { alone[t], apart(a, b) }.
function dcReach(L, n, nt) {
  const rows = n + L.readbacks.length;
  const gauge = (r) => (r < n ? L.gauge[r] : L.readbacks[r - n].gauge);
  const live = L.channels.map((c) => c.carries === 'species' && (c.slot >= 0 || (c.inputs?.length ?? 0) > 0) && c.ends.some(({ nu }) => nu !== 0));
  const feeds = new Map();
  L.channels.forEach((c, i) => {
    if (!live[i]) return;
    for (const { row, nu } of c.ends) {
      if (nu === 0 || row >= n || L.rowKind[row] !== 'balance') continue;
      if (!feeds.has(row)) feeds.set(row, new Set());
      feeds.get(row).add(i);
    }
  });
  const queue = [...feeds.keys()].filter((r) => feeds.get(r).size === 1);
  while (queue.length) {
    const r = queue.pop(), set = feeds.get(r);
    if (set.size !== 1) continue;
    const [i] = set;
    live[i] = false;
    for (const { row } of L.channels[i].ends) {
      const f = feeds.get(row);
      if (f?.delete(i) && f.size === 1) queue.push(row);
    }
  }
  const parent = Int32Array.from({ length: rows }, (_, r) => r);
  const find = (r) => { while (parent[r] !== r) r = parent[r] = parent[parent[r]]; return r; };
  const conserving = new Uint8Array(rows).fill(1);
  L.channels.forEach((c, i) => {
    if (!live[i]) return;
    let charge = 0;
    for (const { row, nu } of c.ends) charge += gauge(row) * nu;
    const root = find(c.ends[0].row);
    for (const { row } of c.ends) parent[find(row)] = root;
    if (charge !== 0) conserving[root] = 0;
  });
  // (a non-conserving channel taints its component, whichever root it ends up under)
  const tainted = new Set();
  for (let r = 0; r < rows; r++) if (!conserving[r]) tainted.add(find(r));
  const supplies = new Map(), drivenFrom = new Map();
  const add = (m, k, t) => { if (!m.has(k)) m.set(k, new Set()); m.get(k).add(t); };
  L.readbacks.forEach((rb, k) => { if (rb.kind === 'supply' && rb.gauge !== 0) add(supplies, find(n + k), rb.terminal); });
  L.channels.forEach((c, i) => {
    if (!live[i]) return;
    const root = find(c.ends[0].row);
    // (a multiplier's channel, a shared tie's, has its slot and no inputs: its rate is read where its
    // tie is, a slot no terminal's drive is)
    for (const x of c.inputs ?? []) {
      for (const [t] of x.drive ?? []) add(drivenFrom, root, t);
      for (const sl of x.form.slots) { const t = L.terminalSlot.indexOf(sl); if (t >= 0) add(drivenFrom, root, t); }
    }
  });
  // (a terminal with no charged supply is read by its charge alone, conduction-free: the readings' own rule)
  const own = (t) => [...supplies].filter(([, set]) => set.has(t)).map(([root]) => root);
  const alone = Array.from({ length: nt }, (_, t) => own(t).length > 0 && own(t).every((root) => supplies.get(root).size === 1 && !tainted.has(root)));
  // apart(a, b): no component a supplies is supplied or driven by b (b reaches a at DC only through
  // the field: φ across a blocking face or a capacitor, which moves no current at an equilibrium)
  const apart = (a, b) => own(a).every((root) => !tainted.has(root) && !supplies.get(root).has(b) && !drivenFrom.get(root)?.has(b));
  return { alone, apart };
}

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

function refuse(reason, fault) {
  return { ok: false, reason, ...(fault && { fault }) };
}

// The excess loss of a cell under a pad, to leading order in h/ell. Read the signal's drop
// across each link, in RT, so a steady state with no drop still has a test.
function padCells({ spec, layout, VT }, ws, input) {
  const { ports, materials, regions, species, grid } = spec;
  const pads = ports.filter((p) => !p.wire && !p.gates.length && p.nodes.length > 1 && p.links.some((l) => l?.G));
  if (!pads.length) return [];
  const links = new Map(), concentrations = new Map(), cells = [];
  for (const c of layout.channels) if (c.id.startsWith('plink@')) links.set(c.id, c.inputs[0]);
  for (const s of layout.stores) if (s.id.startsWith('amount@')) concentrations.set(s.id, ws.amount[s.index] / s.measure);
  for (const p of pads) for (const [i, link] of p.links.entries()) {
    if (!link?.G) continue;
    const D = materials[regions[p.region].material].D[i], z = species[i].z, rate = link.G * VT / (z * z * FARADAY);
    let last;
    for (const { g } of p.nodes) {
      const drop = input(links.get(`plink@${p.name}:${i}:${g}`)), c = concentrations.get(`amount@${g}:${i}`);
      if (last) {
        const h = grid.segLength[g - 1], ell = Math.sqrt(D * (c + last.c) / (2 * rate));
        if (ell > 0) cells.push({ left: last.drop, right: drop, node: g - 1, name: p.name, h, ell, weight: rate * h * grid.segArea[g - 1] });
      }
      last = { c, drop };
    }
  }
  return cells;
}

function judgePads(signal, cells, x, lo, power, acc) {
  if (!(power > 0)) return;
  const square = (v) => v * v;
  let sum = 0, largest = 0, worst;
  for (const cell of cells) {
    const { left, right, weight, h, ell } = cell;
    let loss = 0;
    for (const part of ['re', 'im']) {
      const a = evaluateForm(left, x[part], lo[part], acc), b = evaluateForm(right, x[part], lo[part], acc);
      loss += square(a - b) / 6 + square((h / ell) * (a + b)) / 48;
    }
    sum += weight * loss;
    if (weight * loss > largest) { largest = weight * loss; worst = cell; }
  }
  const severity = sum / power;
  if (worst && severity > (signal.pad?.severity ?? FLOW_ERROR)) signal.pad = { ...worst, severity };
}

// Its warnings (names.js names them): what the model can't describe at the state it reads (conditions.js
// cautions), and frequencies near or past where a strictly neutral (ε = 0) bulk's own displacement would set
// in (readout.js neutralBulk: κ/ε at its least conductive node), which the model leaves out: there an
// admittance isn't the resolved one's (on 10 mol/m³ NaCl, 9% off at a tenth of the onset and 68% at it). A
// tenth of the onset is the line.
function impedanceWarnings(model, state, out, signal) {
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const warnings = cautions(model, state.u, state.uLo, Vhat);
  if (model.layers?.length) {
    let top = 0;
    for (let q = 0; q < out.omega.length; q++) top = Math.max(top, Math.hypot(out.omega[q], out.s?.re[q] ?? 0));
    for (const b of solution(model, state).neutralBulk) {
      if (!(top > 0.1 * b.onset)) continue;
      warnings.push({ code: 'impedance.neutral-bulk', region: b.name, onset: b.onset, f: Number(fig((0.095 * b.onset) / (2 * Math.PI))), where: `region:${b.region}`,
        message: `Above about ${fig((0.095 * b.onset) / (2 * Math.PI))} Hz the impedance is off, by some 10% there and more beyond: the model of region:${b.region} leaves out its own capacitance.`,
        fix: `Stop below that frequency, or give the material of region:${b.region} an epsr, 0 now (its faces then take no diffuse, and hmin must resolve their layers).`,
        detail: `region:${b.region} is strictly neutral (ε = 0), and its own displacement, which the model leaves out, sets in near κ/ε = ${b.onset.toPrecision(3)} rad/s; the highest rate asked, ${top.toPrecision(3)} rad/s, is past a tenth of that, where the admittance isn't a resolved bulk's (9% off at a tenth, 68% at the onset, in the case measured): resolve the region (ε > 0) for those frequencies` });
    }
  }
  if (signal?.pad) {
    const { name, node, h, ell, severity } = signal.pad, where = `port '${name}'`;
    const cut = cutCells(model.definition, model.spec, node, Math.max(h / 32, Math.min(h / 2, ell / 5)), true);
    warnings.push({ code: 'grid.error', signal: true, trust: 'none', where, node, severity, regrid: cut.regrid,
      message: `The impedance may be off. The grid is too coarse to show where the current enters through ${where}.`,
      fix: `${cut.words} and compare the impedance again.`,
      detail: `The current can crowd into a strip about ${fig(ell)} m wide at ${where}. A cell there is ${fig(h)} m long.` });
  }
  if (signal?.worst) {
    const { worst, upTo, layers } = signal, hertz = (w) => `${fig(w / (2 * Math.PI))} Hz`, laplace = !!out.s;
    const layered = signalWarning(model, layers, worst, warnings, { what: 'The impedance reads', reads: ['small', 'large'], at: laplace ? '' : ` at ${hertz(worst.omega)}`, more: laplace || !(upTo > worst.omega) ? '' : `, and is over ${100 * SIGNAL_ERROR}% off up to ${hertz(upTo)}` });
    if (layered) warnings.push(layered);
  }
  for (const front of signal?.fronts.values() ?? []) warnings.push(frontWarning(model, front));
  return warnings;
}

// (its refusals, warnings and throws in the definition's names: names.js)
export function impedance(model, state, options) {
  try {
    // (the state's own drive variant: a terminal's kind travels with its state, carry.js)
    const at = atCall(model, state, {}, 'impedance');
    if (at.reason) return told(model?.spec, refuse(at.reason));
    ({ model, state } = at);
    const { signal, causes, ...out } = heldToo(model, state, options, impedanceRun(model, state, options));
    return told(model?.spec, out.omega ? { ...out, warnings: impedanceWarnings(model, state, out, signal) } : out);
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

// A held current's points that were refused, read at the voltage it has there: one response either way (the head), so Z is
// 1/Y with that terminal held. What its own pencil loses at low ω is the leak: the region behind the terminal floats with it,
// joined to the rest by a junction alone (a diode at open circuit) or by a reaction beside a metal's conductance (a Daniell
// cell), a large conductance less itself, where held, it is pinned. At ω = 0 the two aren't one, a stored charge having no
// DC response, and with every other terminal at a current nothing holds the device: those keep their refusal, as does a
// point the voltage can't read either.
function heldToo(model, state, options, out) {
  const t = model?.terminals && out.points && out.terminals.length === 1 ? model.terminals.findIndex((term) => term.name === out.terminals[0]) : -1;
  if (out.ok || t < 0 || out.s) return out;
  const kinds = model.drive().terminalKinds ?? [], again = out.points.flatMap((p, q) => (!p.ok && p.omega > 0 ? [q] : []));
  if (kinds[t] !== 'I' || !again.length || !model.terminals.some((term, a) => a !== t && kinds[a] !== 'I' && term.passes !== false)) return out;
  const sl = model.layout.terminalSlot[t], at = atCall(model, state, { V: { [out.terminals[0]]: (state.u[sl] + state.uLo[sl]) * model.VT } }, 'impedance');
  if (at.reason) return out;
  // (steady as it was: which of its terminals is held moves nothing, and the run checks every row again)
  const held = impedanceRun(at.model, { ...at.state, status: state.status }, { ...options, omegas: again.map((q) => out.points[q].omega) });
  if (!held.points) return out;
  const nt = model.terminals.length;
  again.forEach((q, k) => {
    if (!held.points[k].ok) return;
    out.points[q] = held.points[k];
    for (const [to, from, width] of [[out.Y, held.Y, 1], [out.Z, held.Z, 1], [out.currents, held.currents, nt], [out.diagnostics.readbacks, held.diagnostics.readbacks, nt]]) {
      for (const part of ['re', 'im']) to[part].set(from[part].subarray(k * width, (k + 1) * width), q * width);
    }
    out.diagnostics.held = (out.diagnostics.held ?? 0) + 1;
  });
  for (const key of ['factorizations', 'refinementSteps']) out.diagnostics[key] += held.diagnostics[key];
  const { fault, reason, ...rest } = out, a = out.signal, b = held.signal;
  const fronts = new Map(a.fronts);
  for (const [r, front] of b.fronts) if (!(front.depth <= fronts.get(r)?.depth)) fronts.set(r, front);
  const pad = b.pad && !(b.pad.severity <= a.pad?.severity) ? b.pad : a.pad;
  return { ...rest, signal: { ...(b.worst && !(b.worst.size <= a.worst?.size) ? b : a), pad, fronts, upTo: Math.max(a.upTo, b.upTo) }, ...verdict(out.points, out.causes) };
}

// whether every point is ok, and where one isn't, the first's reason, and how many (without it the public result said only
// "impedance: refused"). causes: a failed point's cause, where it is a known one
function verdict(points, causes) {
  const failed = points.filter((p) => !p.ok), m = points.length;
  if (!failed.length) return { ok: true };
  return { ok: false, fault: { kind: 'points', failed: failed.length, of: m, omega: failed[0].omega, rate: failed[0].s?.re, cause: causes[points.indexOf(failed[0])] },
    reason: `impedance: ${failed.length === 1 ? (m > 1 ? `1 of ${m} frequencies refused: ` : '') : `${failed.length} of ${m} frequencies refused, the first: `}${failed[0].reason}` };
}

export const IMPEDANCE_KEYS = new Set([...Object.keys(OPTIONS), 'omegas', 'rates', 'response', 'trace']);
function impedanceRun(model, state, options = {}) {
  const unknown = optionsProblem('impedance', options, IMPEDANCE_KEYS);
  if (unknown) return refuse(unknown);
  const opts = { ...OPTIONS, ...options };
  const L = model.layout, D = model.facts, { n } = L, nt = model.terminals.length;
  // (a diffuse layer below its mesh condition is no passive store: conditions.js)
  const inadmissible = state?.u && outside(model, state.u, state.uLo, state.driveSample ?? model.driveSample(state.controls ?? {}));
  if (inadmissible) return refuse(`impedance: ${inadmissible.why}`, inadmissible.fault);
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
  // a terminal held at a voltage while every other holds its current: by Kirchhoff no current can change, so
  // Y there is 0 at every ω. Where Z is read, one terminal driven, a terminal that passes nothing holds its
  // current (0) as surely as a held one, and Z at it is refused too: its Y is 0 by structure (read, it would
  // be ok with Y = 0 and Z = ∞). Driven among others, its zero row and column are Y's answer.
  const kinds0 = model.drive().terminalKinds ?? [];
  if (driven.length === 1 && model.terminals[driven[0]].passes === false) return refuse(`impedance: terminal ${model.terminals[driven[0]].name} passes nothing (no connected charged species, no capacitive or pinned plate), so Y there is 0 at every ω by structure and Z unbounded: drive a terminal that conducts`);
  for (const t of driven) {
    if (nt > 1 && kinds0[t] === 'V' && model.terminals.every((term, a) => a === t || kinds0[a] === 'I' || (driven.length === 1 && term.passes === false))) {
      const open = model.terminals.some((term, a) => a !== t && kinds0[a] !== 'I');
      return refuse(`impedance: terminal ${model.terminals[t].name} is held at a voltage and every other terminal holds its current${open ? ' or passes nothing' : ''}, so by Kirchhoff no current can change: Y there is 0 at every ω and Z unbounded. ${open ? 'Give the device a second terminal that conducts (Z is read between two)' : 'Drive a current-held terminal (Z there is δV/δI)'}`);
    }
  }
  const k = driven.length;
  const { omegas, rates } = opts;
  const sequence = rates ?? omegas;
  if (rates !== undefined && omegas !== undefined) return refuse('impedance: give either omegas or rates');
  if (!(Array.isArray(sequence) || ArrayBuffer.isView(sequence)) || !sequence.length) {
    return refuse(rates === undefined ? 'impedance: omegas must be a non-empty list of angular frequencies (rad/s)'
      : 'impedance: rates must be a non-empty list of Laplace rates (s⁻¹)');
  }
  const m = sequence.length, omega = new Float64Array(m);
  const rateRe = rates === undefined ? null : new Float64Array(m);
  for (let q = 0; q < m; q++) {
    const value = sequence[q];
    if (rateRe) {
      const re = typeof value === 'number' ? value : value?.re, im = typeof value === 'number' ? 0 : value?.im;
      if (!Number.isFinite(re) || !Number.isFinite(im) || !Number.isFinite(Math.hypot(re, im))) {
        return refuse('impedance: a Laplace rate must be a finite number or {re, im}');
      }
      rateRe[q] = re; omega[q] = im;
    } else {
      if (!(typeof value === 'number' && Number.isFinite(value) && value >= 0)) {
        return refuse(`impedance: an angular frequency must be finite and ≥ 0, got ${value}`);
      }
      omega[q] = value;
    }
  }
  for (const key of ['rtol', 'xtol', 'currentTol']) if (!(opts[key] >= 0 && opts[key] < Infinity)) return refuse(`impedance: ${key} must be finite and ≥ 0`);
  if (!Number.isSafeInteger(opts.maxSteps) || opts.maxSteps < 0) return refuse('impedance: maxSteps must be an integer ≥ 0');
  if (!Number.isSafeInteger(opts.maxExchanges) || opts.maxExchanges < 0) return refuse('impedance: maxExchanges must be an integer ≥ 0');
  for (const key of ['stateRtol', 'stateAtolRT']) if (!(opts[key] >= 0 && opts[key] <= 1e-6)) return refuse(`impedance: ${key} must be in [0, 1e-6] (the steady state's check)`);
  if (!(opts.islandRatio > 0 && opts.islandRatio < 1)) return refuse('impedance: islandRatio must be in (0, 1)');
  if (typeof opts.profiles !== 'boolean') return refuse('impedance: profiles is true or false');
  if (opts.profiles && k !== 1) return refuse('impedance: profiles are per volt of one driven terminal: drive one');

  // --- the steady state
  const { ws, drive, reason } = steadyLinearization(model, state, opts);
  if (reason) return refuse(`impedance: ${reason}`, { kind: 'unsteady' });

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
      return refuse(`impedance: the conserved amounts can't take rows: ${error.message}`, error.fault ?? { kind: 'unsupported' });
    }
  }
  const S = L.stencils;
  const withDrive = (f, d) => (d ? form([...f.slots, ...Array.from(d.slots, (t) => n + t)], [...f.weights, ...d.weights]) : f);
  const driveForm = (x) => (x.drive.length ? form(x.drive.map(([t]) => t), x.drive.map(([, w]) => w)) : null);
  const islands = opts.islands ? islandsOf(L, ws, new Set(laws.map((law) => law.row)), opts.islandRatio) : [];
  const nb = nt + islands.length; // the border: each terminal's V̂, then each island's level
  const { transform, pins: islandPins } = islandBorder(n, nt, islands);
  const pencilJ = [...S.J.map((st) => ({ scatter: transform(st.scatter), form: withDrive(st.form, st.drive) })), ...S.JV.map((st) => ({ scatter: transform(st.scatter), form: withDrive(form([], []), st.drive) }))];
  const pencilM = [...S.M.map((st) => ({ scatter: transform(st.scatter), form: withDrive(st.form, st.drive) })), ...S.MV.map((st) => ({ scatter: transform(st.scatter), form: withDrive(form([], []), st.drive) }))];
  const pins = [
    ...model.terminals.map((_, t) => ({ scatter: form([n + t], [1]), form: form([n + t], [1]) })),
    ...islandPins,
  ];
  const lawForms = laws.map((law) => law.terms.flatMap(({ store }) => store.inputs.map((x) => withDrive(x.form, driveForm(x)))));
  const lawLocal = laws.map((law, j) => law.local && lawForms[j].every((f) => f.slots.every((sl) => sl < n)));
  const plan = compileOperator({
    sizes: L.sizes, border: L.border + nb, J: pencilJ, M: pencilM, fixed: pins,
    laws: laws.map((law, j) => ({ row: law.row, local: lawLocal[j], forms: lawForms[j] })),
  });
  const coefJ = Float64Array.from([...ws.coefJ, ...ws.coefJV]), coefM = Float64Array.from([...ws.coefM, ...ws.coefMV]);
  const lawCoef = [];
  for (const law of laws) for (const { store, weight } of law.terms) for (let j = 0; j < store.inputs.length; j++) lawCoef.push(weight * ws.slopes[store.offset + j]);
  // each row's sensitivity to the potentials per unit drive, J and M apart, from the pencil's own
  // stencils (its floor below: the island rows and pins included)
  const rowJ = new Float64Array(n + nb), rowM = new Float64Array(n + nb);
  {
    const potential = (sl) => sl >= n || L.kind[sl] === 'phi' || L.kind[sl] === 'level' || L.kind[sl] === 'V';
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
  // (by a loop: a port's window is a node list, which spread into Math.min overflows the stack past
  // ~1e5 arguments, as layout.js's chemical gauge did at a 9-ion junction's 2,000 cells)
  const span = terminalNodes.map((list) => { let lo = Infinity, hi = -Infinity; for (const g of list) { lo = Math.min(lo, g); hi = Math.max(hi, g); } return [lo, hi]; });
  const ends = nt === 2 && span[0][1] < span[1][0] ? [0, 1] : nt === 2 && span[1][1] < span[0][0] ? [1, 0] : null;
  const unitConst = Float64Array.of(1);
  // (where only two of three terminals or more pass anything, a battery's particle, its far end a contact on nothing, each's current is minus the other's at
  // every ω: read at its collector, a reaction 1e-15 of the metal's conductance is under the rounding, and at the electrolyte's port it isn't)
  const passing = model.terminals.flatMap((t, a) => (t.passes === false ? [] : [a])), partners = model.terminals.map((_, a) => (!ends && passing.length === 2 && passing.includes(a) ? passing.find((b) => b !== a) : -1));
  if (ends) {
    // (the left terminal's current is minus the right one's readback: a reading of the same current)
    readings[ends[1]].sign = -1;
    readings[ends[1]].of = ends[0];
    const last = model.spec.grid.nNodes - 1, byCut = new Map();
    for (const c of L.channels) {
      const nodes = c.ends.map(({ row }) => nodeOf(row));
      let lo = Infinity, hi = -Infinity;
      for (const g of nodes) { lo = Math.min(lo, g); hi = Math.max(hi, g); }
      for (let g = Math.max(lo, span[ends[0]][1]); g < Math.min(hi, span[ends[1]][0]); g++) {
        // the charge it carries to the right of the cut, per unit rate
        let w = 0;
        c.ends.forEach(({ row, nu }, e) => { if (nodes[e] > g) w += nu * (c.carries === 'species' ? (row < n ? L.gauge[row] : L.readbacks[row - n].gauge) : 1); });
        if (w === 0) continue;
        if (!byCut.has(g)) byCut.set(g, []);
        byCut.get(g).push({ c, w });
      }
    }
    // a store whose balance and Gauss rows sit at different nodes (a conductor's surface charge, its
    // carriers at the metal's edge and their charge booked in the electrolyte's): the displacement
    // across every cut between them, iω·z·δn rightward with the metal on the left
    const crossing = new Map();
    for (const st of L.stores) {
      if (st.of !== 'species' || st.row < 0 || st.gauss < 0) continue;
      const a = nodeOf(st.row), b = nodeOf(st.gauss);
      if (a === b) continue;
      for (let g = Math.min(a, b); g < Math.max(a, b); g++) {
        if (!crossing.has(g)) crossing.set(g, []);
        crossing.get(g).push({ st, w: (a < b ? 1 : -1) * st.charge });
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
      for (const { st, w } of crossing.get(g) ?? []) {
        st.inputs.forEach((x, q) => terms.push({ reading: index, coef: ws.slopes, j: st.offset + q, form: x.form.slots.length ? x.form : null, drive: x.drive.length ? { slots: Int32Array.from(x.drive, ([t]) => t), weights: Float64Array.from(x.drive, ([, v]) => v) } : null, factor: w, im: 1 }));
      }
    }
  }
  const nr = readings.length;
  const noTerms = new Uint8Array(nr).fill(1), conductionFree = new Uint8Array(nr).fill(1);
  for (const t of terms) { noTerms[t.reading] = 0; if (!t.im) conductionFree[t.reading] = 0; }
  // flatten the terms for the loop
  const dc = dcReach(L, n, nt);
  const T = terms.length;
  // (each term's coefficient is the operator's own, a slope times a small integer, the charge it
  // carries and its scatter weight: exact, so the readings are the functionals the rows hold to;
  // F/V_T and ω multiply each reading once, at the end. A coefficient rounded per term, slope·F/V_T,
  // left ε of every term in the net: 1e-14 of a reverse junction's current, where drift and
  // diffusion cancel across its depletion region. Through a cross-section a channel's ν is scaled by
  // it, and its weight is that scattered ν times an integer, the operator's own still: checked as an
  // integer where every scale is 1)
  if (L.channels.every((c) => c.scale === 1)) for (const t of terms) if (!Number.isInteger(t.factor)) throw new Error(`impedance: a reading's weight ${t.factor} isn't an integer`);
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
  // (the rows a closure's velocity alone feeds, lent v's resolution at each ω below)
  const flowRows = (L.closures ?? []).filter((cl) => cl.flow && cl.free >= 0).map((cl) => cl.free);
  const lent = flowRows.length ? new Float64Array(L.n) : null;
  const bWeight = [0, 0], solveOptions = { rtol: opts.rtol, atol, xtol: opts.xtol, maxSteps: opts.maxSteps, lo: xLo, correction: dx };
  // (without its laws a closed amount's mode is held by iωM alone, which each row's floor can't see
  // below ω ~ 1e-23: the factor's probe is then the only check, so laws: false always probes)
  const factorOptions = { probe: opts.laws ? opts.probe : true, maxExchanges: opts.maxExchanges };
  const Y = { re: new Float64Array(m * k * k).fill(NaN), im: new Float64Array(m * k * k).fill(NaN) };
  const currents = { re: new Float64Array(m * nt * k).fill(NaN), im: new Float64Array(m * nt * k).fill(NaN) };
  const readbackCurrents = { re: new Float64Array(m * nt * k).fill(NaN), im: new Float64Array(m * nt * k).fill(NaN) };
  const Z = k === 1 ? { re: new Float64Array(m).fill(NaN), im: new Float64Array(m).fill(NaN) } : undefined;
  // a terminal driven by a current: its pin is δ(I/F), its response's δV̂ in its own slot, so its
  // column is read per volt of that δV (every current divided by it) and Z = δV/δI directly
  const kinds = drive.terminalKinds, held = driven.map((b) => (kinds[b] === 'I' ? L.terminalSlot[b] : -1));
  // A held current moves the conserved combinations its own column isn't conserved by (the plate's
  // charge, a law at held current): B's current column for terminal t is +1 on t's charge row
  // (facts.js: I_t/F = the charge it exchanges + dQ_t/dt), so a law's amount changes at
  // w[ns + t]·I_t/F, and at a Laplace rate s by w[ns + t]·δ(I_t/F)/s. That is the law's equation
  // when terminal t is the one driven (its pin δ(I/F) = 1): the w-sum of the rows it stands for,
  // exactly. Zero for a held voltage's column (none in B), so a voltage-held pencil is unchanged.
  // At DC there is no answer: the current charges the amount.
  const lawDrive = laws.map((law) => Float64Array.from(model.terminals, (_, t) => (kinds[t] === 'I' ? weightOf(law.w, D.ns + t) : 0)));
  const lawRe = new Float64Array(laws.length), lawIm = new Float64Array(laws.length);
  const Zdirect = new Float64Array(2);
  const points = new Array(m);
  const diagnostics = { laws: laws.length, islands: islands.map((isl) => ({ rows: isl.rows.length, pin: L.keys[isl.pin] })), readings: readings.map((r) => r.at), factorizations: 0, refinementSteps: 0, exchanges: 0, signalError: 0, readbacks: readbackCurrents };

  // every reading at (x + xLo, e_b), with its gross and its resolution (|d| through the same terms)
  function read(sr, si, sAbs) {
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
      const c = tCoef[j], r = tReading[j], o = 8 * r + (tIm[j] ? 4 : 0), scale = tIm[j] ? sAbs : 1;
      pair[0] = parts[o]; pair[1] = parts[o + 1]; addTerm(pair, c, accRe[0], accRe[1]); parts[o] = pair[0]; parts[o + 1] = pair[1];
      pair[0] = parts[o + 2]; pair[1] = parts[o + 3]; addTerm(pair, c, accIm[0], accIm[1]); parts[o + 2] = pair[0]; parts[o + 3] = pair[1];
      gross[r] += scale * Math.abs(c) * (Math.abs(accRe[0]) + Math.abs(accIm[0]));
      resolution[r] += scale * Math.abs(c) * (Math.abs(dRe) + Math.abs(dIm));
    }
    // each reading: (F/V_T)·(A + iω·B), with its rounding (the final products and sum, and what the
    // compensated terms leave) beside the correction's reach
    for (let r = 0; r < nr; r++) {
      const o = 8 * r, aRe = parts[o] + parts[o + 1], aIm = parts[o + 2] + parts[o + 3], bRe = parts[o + 4] + parts[o + 5], bIm = parts[o + 6] + parts[o + 7];
      const re = per * ((aRe + sr * bRe) - si * bIm), im = per * ((aIm + sr * bIm) + si * bRe);
      value[4 * r] = re; value[4 * r + 2] = im;
      resolution[r] = per * resolution[r] + 4 * EPS * per * (Math.abs(aRe) + Math.abs(aIm) + sAbs * (Math.abs(bRe) + Math.abs(bIm))) + 8 * EPS * EPS * per * gross[r];
    }
  }

  // the smallest storage coefficient ω multiplies, in the pencil or a reading: below NORMAL its
  // product with ω has lost digits to the subnormal range (an ω of 1e-315 rad/s read the salt cell's
  // C·ω 30% off, and 1e-320 as an exact zero)
  let smallestM = Infinity;
  for (const c of coefM) if (c !== 0 && Math.abs(c) < smallestM) smallestM = Math.abs(c);
  for (let j = 0; j < T; j++) if (tIm[j] && tCoef[j] !== 0 && Math.abs(tCoef[j]) < smallestM) smallestM = Math.abs(tCoef[j]); // (a reading's iω part: ω multiplies its sum before F/V_T)
  // The response at this ω per volt of the driven terminal b's δV (a held current's slot sl ≥ 0 holds
  // the δV̂ its column makes; a held voltage's pin is 1), in the readouts: the slots and the pins
  // scaled by 1/(V_T·δV̂), each store's amount with its drive part, and the storage Mx (the pencil's
  // own M and MV stencils, drive parts on the pins) that a current-held terminal's charge reads.
  const profileAt = (b, sl) => {
    const dr = sl >= 0 ? x.re[sl] + xLo.re[sl] : 1, di = sl >= 0 ? x.im[sl] + xLo.im[sl] : 0;
    if (dr === 0 && di === 0) return undefined; // (refused below: the voltage doesn't move)
    cdiv(1, 0, model.VT * dr, model.VT * di, zq);
    const sr = zq[0], si = zq[1];
    const scaled = (len, at) => {
      const re = new Float64Array(len), im = new Float64Array(len);
      for (let i = 0; i < len; i++) { const a = at(i, 're'), c = at(i, 'im'); re[i] = a * sr - c * si; im[i] = a * si + c * sr; }
      return { re, im };
    };
    const slots = scaled(n, (i, p) => x[p][i]), lo = scaled(n, (i, p) => xLo[p][i]);
    const pins = scaled(nt, (t, p) => x[p][n + t] + xLo[p][n + t]);
    const { phi, mu, c, amounts } = slotReadouts(model, ws, slots, lo, pins);
    const storage = { re: new Float64Array(n), im: new Float64Array(n) };
    for (const [list, coef] of [[S.M, ws.coefM], [S.MV, ws.coefMV]]) {
      list.forEach((st, j) => {
        let vr = 0, vi = 0;
        const f = st.form, d = st.drive;
        if (f) for (let q = 0; q < f.slots.length; q++) { const r = f.slots[q]; vr += f.weights[q] * (slots.re[r] + lo.re[r]); vi += f.weights[q] * (slots.im[r] + lo.im[r]); }
        if (d) for (let q = 0; q < d.slots.length; q++) { vr += d.weights[q] * pins.re[d.slots[q]]; vi += d.weights[q] * pins.im[d.slots[q]]; }
        for (let q = 0; q < st.scatter.slots.length; q++) {
          const r = st.scatter.slots[q];
          if (r < n) { storage.re[r] += coef[j] * st.scatter.weights[q] * vr; storage.im[r] += coef[j] * st.scatter.weights[q] * vi; }
        }
      });
    }
    // a terminal held at a voltage has no row of its own: its charge (its plate's) is the readback's,
    // Q from the Mq and MqV stencils, the iω·δQ every reading of its current carries
    const charges = model.terminals.map(() => null);
    for (const [list, coef] of [[S.Mq, ws.coefMq], [S.MqV, ws.coefMqV]]) {
      list.forEach((st, j) => {
        let vr = 0, vi = 0;
        const f = st.form, d = st.drive;
        if (f) for (let q = 0; q < f.slots.length; q++) { const r = f.slots[q]; vr += f.weights[q] * (slots.re[r] + lo.re[r]); vi += f.weights[q] * (slots.im[r] + lo.im[r]); }
        if (d) for (let q = 0; q < d.slots.length; q++) { vr += d.weights[q] * pins.re[d.slots[q]]; vi += d.weights[q] * pins.im[d.slots[q]]; }
        for (let q = 0; q < st.scatter.slots.length; q++) {
          const a = st.scatter.slots[q];
          if (L.terminalSlot[a] >= 0) continue;
          charges[a] ??= { re: 0, im: 0 };
          charges[a].re += FARADAY * coef[j] * st.scatter.weights[q] * vr; charges[a].im += FARADAY * coef[j] * st.scatter.weights[q] * vi;
        }
      });
    }
    return impedanceShapes(model, { phi, mu, c, slots, lo, amounts, storage, pins }, b, kinds[b], charges);
  };
  const zq = new Float64Array(2);
  // How far the layers of charge the response drives put Z off where the grid is too coarse for them (signal-layer.js):
  // its worst frequency's, and the highest it passes SIGNAL_ERROR at. (At a rate left of the axis Z can be at a pole, its
  // share of anything there no error: not judged.)
  const layers = k === 1 ? signalLayers(model, ws) : [], signal = { layers, worst: null, upTo: 0, fronts: new Map() }, held0 = held[0];
  const pads = k === 1 ? padCells(model, ws, (v) => withDrive(v.form, driveForm(v))) : [];
  const pairs = k === 1 && !rateRe ? frontCells(model) : [];
  const judgeLayers = (q, sr, w) => {
    const over = [sr, w], dr = held0 >= 0 ? x.re[held0] + xLo.re[held0] : 1, di = held0 >= 0 ? x.im[held0] + xLo.im[held0] : 0;
    cdiv(1, 0, dr, di, zq);
    const [a, b] = zq, per = FARADAY / model.VT, charges = layers.map((layer) => { const [re, im] = layerCharge(layer, ws, x, xLo, n); return [per * (re * a - im * b), per * (re * b + im * a)]; });
    cdiv(Y.re[q], Y.im[q], over[0], over[1], zq);
    const e = signalError(layers, charges, [zq[0], zq[1]]), size = Math.hypot(e.re, e.im);
    diagnostics.signalError = Math.max(diagnostics.signalError, size);
    if (!(size > SIGNAL_ERROR)) return;
    signal.upTo = Math.max(signal.upTo, w);
    if (!(size <= signal.worst?.size)) signal.worst = { ...e, size, omega: w };
  };
  const causes = []; // (a failed point's cause, where it is a known one: 'dc', 'slow', 'still', or { behind } the terminal's name)
  for (let q = 0; q < m; q++) {
    const w = omega[q], sr = rateRe?.[q] ?? 0, sAbs = rateRe ? Math.hypot(sr, w) : w;
    const s = rateRe ? { re: sr, im: w } : undefined;
    const at = rateRe ? `s = ${sr} + ${w}i s⁻¹` : `ω = ${w} rad/s`;
    const point = { omega: w, ok: false };
    if (s) point.s = s;
    points[q] = point;
    if (sAbs > 0 && sAbs * smallestM < NORMAL) {
      causes[q] = 'slow';
      point.reason = `${at} is below what doubles carry for this device: its magnitude times the smallest storage coefficient (${smallestM.toExponential(2)}) is under ${NORMAL.toExponential(1)}, where products lose their digits (give zero for the DC limit)`;
      continue;
    }
    for (let r = 0; r < n + nb; r++) if (!fixedFloor[r]) atol[r] = pairResolution * (rowJ[r] + sAbs * rowM[r]);
    // A balance fed by a closure's velocity alone (a liquid's solvent that alone takes room: its
    // diffusive flux is identically 0, its flux c·v) reads no potential, so at ω = 0 its floor above
    // is 0 and the factor's rounding in δv (1e-21 m/s where δv is exactly 0: a sealed cell's dc
    // response moves no volume) is all of its terms, backward 1 at every step ("stalled after 0
    // steps"). It is known as well as v is, which the other rows resolve: row-floor.js lendFlow,
    // Newton's and branch's floor, here from these floors
    if (lent) {
      lendFlow(L, ws, atol, lent.fill(0));
      for (const r of flowRows) if (!fixedFloor[r]) atol[r] = Math.max(atol[r], lent[r]);
    }
    bWeight[0] = sr; bWeight[1] = w;
    let op;
    try {
      op = factorPencil(() => plan.bind({ J: coefJ, M: coefM, laws: lawCoef, a: 1, b: w === 0 ? sr : bWeight }), factorOptions);
    } catch (error) {
      const beside = behindR(model, kinds, driven, error.message);
      if (beside) causes[q] = { behind: beside.name };
      point.reason = `the pencil at ${at} is refused: ${error.message}${beside?.why ?? ''}`;
      continue;
    }
    let worst = null, why = null, readAt = null, worstRes = 0, worstSpread = 0;
    for (let col = 0; col < k && !why; col++) {
      const b = driven[col];
      // (the solved rows' forcing is in the forms; only the driven terminal's pin reads 1, and a
      // law whose amount a held current moves its g/s)
      balRe.fill(0); balRe[n + b] = 1;
      let charged = false;
      laws.forEach((law, j) => {
        const g = lawDrive[j][b], d = sr * sr + w * w; // g/s = g·(sr − iw)/|s|²
        lawRe[j] = g === 0 ? 0 : g * sr / d; lawIm[j] = g === 0 ? 0 : -g * w / d;
        if (g !== 0) charged = true;
      });
      if (charged && sAbs === 0) {
        causes[q] = 'dc';
        why = `at DC a held current at ${model.terminals[b].name} would charge a conserved amount (its plate's charge, a law here): there is no DC response (Z(0) is infinite)`;
        break;
      }
      plan.packRhs(balRe, charged ? lawRe : lawZero, rhs.re);
      plan.packRhs(balIm, charged ? lawIm : lawZero, rhs.im);
      let report;
      try {
        report = op.solve(rhs, x, solveOptions);
      } catch (error) {
        why = `the solve at ${at} (terminal ${model.terminals[b].name}) failed: ${error.message}`;
        break;
      }
      if (!worst || report.forward > worst.forward || !report.ok) worst = { steps: report.steps, backward: report.backward, forward: report.forward, digitsLost: report.digitsLost };
      if (!report.ok) {
        why = `the solve at ${at} (terminal ${model.terminals[b].name}) did not converge: ${report.reason} after ${report.steps} steps, backward ${report.backward.toExponential(2)}, forward ${report.forward}, ${report.digitsLost.toFixed(1)} digits lost`;
        break;
      }
      read(sr, w, sAbs);
      // (a response that is exactly zero, a terminal nothing reads the voltage of, carries exactly
      // zero current: no product underflowed to make it)
      let silent = true;
      for (let i = 0; i < n && silent; i++) if (x.re[i] !== 0 || x.im[i] !== 0 || xLo.re[i] !== 0 || xLo.im[i] !== 0) silent = false; // (the device's slots: the driven pin is 1)
      if (opts.profiles) point.profile = profileAt(b, held[col]);
      if (opts.response) opts.response({ q, omega: w, ...(s && { s }), terminal: model.terminals[b].name, x, xLo, correction: dx, pins: n });
      if (opts.trace) opts.trace({ q, omega: w, ...(s && { s }), terminal: model.terminals[b].name, readings: readings.map((R, r) => ({ at: R.at, re: R.sign * value[4 * r], im: R.sign * value[4 * r + 2], roundoff: resolution[r] })) });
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
        // (its own reading under its rounding: the current its partner passes, the other way)
        const own = best, partner = partners[a] >= 0 && !(resolution[best] <= opts.currentTol * Math.hypot(value[4 * best], value[4 * best + 2])) ? readings.findIndex((R) => R.terminal === partners[a]) : -1;
        if (partner >= 0 && resolution[partner] < resolution[best]) best = partner;
        const sb = (best === own ? 1 : -1) * readings[best].sign, res = resolution[best];
        let re = sb * value[4 * best], im = sb * value[4 * best + 2];
        const size = Math.hypot(re, im);
        // At DC a terminal alone in its dc components (dcReach) carries exactly 0, in any state: what
        // its readings hold is δx's error, which must be within its round-off of 0 (beyond it, the
        // structure was misread: refused, never zeroed)
        const dcZero = sAbs === 0 && dc.alone[a];
        if (dcZero && !(size <= 10 * res)) {
          why = `the current at ${at} (terminal ${model.terminals[a].name}, driven at ${model.terminals[b].name}) is 0 by structure (no dc path joins ${model.terminals[a].name} to another terminal), but ${readings[best].at} reads ${re.toExponential(4)} + ${im.toExponential(4)}i A/(V·m²), beyond ten times its round-off ${res.toExponential(2)}`;
          break;
        }
        // A terminal held at a current, not the one driven, carries δI = 0 by its own row, at every ω: an
        // open circuit at AC, a reference electrode's (its V moving). Its readings hold δx's error, which
        // must be within ten times its round-off of 0, as dcZero's. (Read as any other, its exact 0 would be
        // refused as underflow, and every impedance beside a reference port with it.)
        const heldZero = a !== b && kinds[a] === 'I';
        if (heldZero && !(size <= 10 * res)) {
          why = `the current at ${at} (terminal ${model.terminals[a].name}, held at a current) is 0 by its own row, but ${readings[best].at} reads ${re.toExponential(4)} + ${im.toExponential(4)}i A/(V·m²) driven at ${model.terminals[b].name}, beyond ten times its round-off ${res.toExponential(2)}`;
          break;
        }
        if (dcZero || heldZero) { re = 0; im = 0; }
        // (at DC a reading with no conduction terms, a blocking terminal's iω·δQ, is exactly 0 by its
        // structure, whatever δx: the other readings' disagreement is then δx's error, not the current's)
        const structural = dcZero || heldZero || (sAbs === 0 && conductionFree[best] && !noTerms[best]);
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
            why = `the current at ${at} isn't one current: ${R.at} reads ${vr.toExponential(6)} + ${vi.toExponential(6)}i A/(V·m²) ` +
              `where ${readings[best].at} reads ${re.toExponential(6)} + ${im.toExponential(6)}i, ${gap.toExponential(2)} apart beyond what their round-off allows (${allowed.toExponential(2)})`;
            break;
          }
          // (what only the floor allowed: the disagreement beyond ten times their round-offs)
          if (size > 0) worstSpread = Math.max(worstSpread, Math.max(0, gap - 10 * (resolution[r] + res)) / size);
        }
        if (why) break;
        // an exact zero is an answer only at DC (a blocking port's readback is iω·δQ alone) or from a
        // reading with no terms at all (nothing charged reaches the terminal); elsewhere it is underflow
        const exactZero = dcZero || heldZero || (res === 0 && size === 0 && (sAbs === 0 || noTerms[best] || silent));
        if (!(res <= opts.currentTol * size && size > 0) && !exactZero) {
          // (at DC between terminals no dc path joins, the field alone couples them: across a blocking
          // face or a capacitor, a change of φ that moves a current only off equilibrium, through rates
          // whose affinities aren't 0. At an equilibrium it is 0, but that rests on the state, not the
          // structure: a transconductance far smaller than the device's scale isn't told from the state's
          // rounding, so the number is refused with its cause, never zeroed)
          const field = sAbs === 0 && a !== b && dc.apart(a, b) && size <= 10 * res;
          why = field
            ? `Y_${model.terminals[a].name},${model.terminals[b].name} at ${at} isn't resolved: no dc path reaches ${model.terminals[a].name}'s conduction from ${model.terminals[b].name}, so the two couple through the field alone (across a blocking face or a capacitor), which moves a dc current only off equilibrium: at an equilibrium it is 0, and here it reads ${re.toExponential(4)} A/(V·m²) to ${res.toExponential(2)}, the state's rounding, not resolvable against itself. Read it as 0 if the device is at equilibrium, or take Y at a small ω > 0`
            : size === 0
            ? `the current at ${at} (terminal ${model.terminals[a].name}, driven at ${model.terminals[b].name}) reads exactly 0 (${readings[best].at}), which only a terminal nothing charged reaches can carry at nonzero rate: its terms underflow`
            : `the current at ${at} (terminal ${model.terminals[a].name}, driven at ${model.terminals[b].name}) isn't resolved: ${re.toExponential(4)} + ${im.toExponential(4)}i A/(V·m²) ` +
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
      if (!why && held[col] >= 0) {
        const sl = held[col], vr = x.re[sl] + xLo.re[sl], vi = x.im[sl] + xLo.im[sl];
        if (vr === 0 && vi === 0) {
          causes[q] = laws.some((law) => law.row === sl) && sAbs === 0 ? 'dc' : 'still';
          why = laws.some((law) => law.row === sl) && sAbs === 0
            ? `at DC a held current at ${model.terminals[b].name} would charge a conserved amount (its plate's charge, a law here): there is no DC response (Z(0) is infinite)`
            : `the voltage at ${at} (terminal ${model.terminals[b].name}, held at a current) doesn't move: Z = 0, and Y = 1/Z overflows`;
          break;
        }
        if (k === 1) { Zdirect[0] = (vr * model.VT) / FARADAY; Zdirect[1] = (vi * model.VT) / FARADAY; }
        for (let a = 0; a < nt; a++) {
          const o = (q * nt + a) * k + col;
          for (const arr of [currents, readbackCurrents]) { cdiv(arr.re[o], arr.im[o], vr, vi, zq); arr.re[o] = zq[0]; arr.im[o] = zq[1]; }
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
      delete point.profile;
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
    if (layers.length && sAbs > 0 && sr >= 0) judgeLayers(q, sr, w);
    if ((pairs.length && w > 0) || (pads.length && sr >= 0)) {
      const voltage = held0 < 0 ? 1 : Math.hypot(x.re[held0] + xLo.re[held0], x.im[held0] + xLo.im[held0]);
      const power = voltage * voltage * Math.hypot(Y.re[q], Y.im[q]) * model.VT / FARADAY;
      if (pads.length && sr >= 0) judgePads(signal, pads, x, xLo, power, accRe);
      if (pairs.length && w > 0) signalFront(signal.fronts, pairs, ws, x, xLo, n, w, power);
    }
    if (Z && held[0] >= 0) { Z.re[q] = Zdirect[0]; Z.im[q] = Zdirect[1]; } // (δV/δI itself)
    else if (Z) {
      const yr = Y.re[q], yi = Y.im[q];
      if (yr === 0 && yi === 0) { Z.re[q] = Infinity; Z.im[q] = 0; }
      else {
        cdiv(1, 0, yr, yi, zq);
        if (Number.isFinite(zq[0]) && Number.isFinite(zq[1])) { Z.re[q] = zq[0]; Z.im[q] = zq[1]; }
        else {
          // (Y is right, and kept; its reciprocal is beyond the double range)
          point.ok = false;
          point.reason = `Z = 1/Y overflows at ${at} (|Y| = ${Math.hypot(yr, yi).toExponential(3)} S/m²): read Y`;
          delete point.profile;
        }
      }
    }
  }
  const out = { signal, causes, omega, terminals: driven.map((t) => model.terminals[t].name), Y, currents, points, diagnostics, ...verdict(points, causes) };
  if (Z) out.Z = Z;
  if (rateRe) out.s = { re: rateRe, im: omega };
  return out;
}

// A pencil refused singular beside a terminal behind a resistance, not one driven: at low ω the region its
// contact holds moves with its V, joined to the rest by the resistance and the displacement alone, and
// eliminating toward it is a large conductance less itself (a Pt | SiO₂ | Ge MOS capacitor read at its gate
// with the Ge's contact behind 10 Ω·m² loses every digit from 0.01 to 100 Hz). The route that works, said:
// that terminal held at its voltage measures the device alone, and the resistance adds in series (exact for
// two terminals; with more, Y's Schur complement over them). null where it doesn't apply.
function behindR(model, kinds, driven, message) {
  if (!/singular/.test(message)) return null;
  const names = model.terminals.filter((_, t) => kinds[t] === 'R' && !driven.includes(t)).map((t) => t.name);
  if (!names.length) return null;
  const [a] = names;
  return { name: a, why: `. Beside ${names.map((x) => `'${x}'`).join(', ')}, behind a resistance: at low ω the region its contact holds moves with its V, joined to the rest by that resistance and the displacement alone, which this pencil can lose to rounding. Held at its voltage instead, the device is measured alone and the resistance adds in series, Z + R for two terminals (dev.impedance({ from: dev.solve({ from: r, V: { ${a}: r.terminals.${a}.V }, R: { ${a}: 0 } }), … }))` };
}
