// Algebraic projection at the accepted initial controls. Preserve the specified seed in each
// independently storing compartment (otherwise its cold guess's amount). Across an ideal
// link, prescribe the sum and solve the tie. The remaining balance rows in that compartment
// set its link fluxes to zero for this projection. Those fluxes are recomputed in the first
// real step. Gauss, plate stores, neutrality and the non-species algebraic rows are unchanged.
// With a pre-jump sample, constrain finite storage changes instead of imposing cold seeds. A
// terminal driven by a current or through a resistance keeps its storage (its supplies' and its
// charge), the cold start's at t0, the sample's before a jump: it passes no impulse (behind a
// conductor its row is the current through the metal instead, the metal's charge its face node's;
// one whose boxes are held neutral stores nothing, and its row is those boxes' charge continuity,
// I/F = Σ z·F over every species there, chargelessTerminal).
// A cold start may pin current-held terminals' V̂ (pins: Map terminal → V̂): advance's prepared start,
// a c0 profile at a held current, each at the device's rest V; a terminal that stores nothing takes its
// pin as its guess only, its V solved from its current's balance at the seeds. A compartment whose only stores are a conductor's face charges is set by its level, not its
// amount: the electrolyte behind it would float. At a jump it moves rigidly with the contact that
// holds the conductor (its ohmic drop, so its current, carries across): the metal's RC (~1e-14 s for
// 1 µm of Pt on 0.28 F/m²) is booked as an impulse, its face's charge change, as 1.x books an ideal
// metal's. (Kept at its level instead, the step had to resolve the RC spike, ΔV/R_metal, to its
// rtol at h ~ 1e-4·RC, where the electrolyte's φ̂, tied to the contact by h·g alone, is lost to
// Gauss's round-off: Pt at σ = 1e12 and 1e15, and every jump on a 100 µm cell, were refused.) Cold,
// a conductor no contact holds at a voltage keeps its level. At a jump, one no contact holds through
// the metal's own cell (behind a port's conductance, behind its contact's resistance, or floating) keeps
// its charge, its face nodes' sum, their levels moved together (conductorIslands): no finite resistance
// passes an impulse. A state (a gate's fraction) keeps its amount: a gate
// doesn't jump. A closed charge cluster of a strictly neutral device (Gauss rows joined by face
// charge channels, no bulk displacement, no terminal but a floating plate, every store's amount kept)
// has one Gauss row redundant: current continuity, Σ z·F over its balance rows, takes its place. With
// a floating plate in it (clusters.js floatingPlateSlots: a capacitive terminal whose V is a border
// unknown, no held store, no folded conductor), continuity goes on the plate's terminal row instead,
// every Gauss row kept, and the plate's ΔQ is checked after, not imposed twice (react 1). At each box of a
// Maxwell–Stefan mixture's closure (layout's closures) its free species keeps no amount: the
// closure's row sets it, and its balance row pins the closure's slot (a segment's volume-averaged
// velocity, or the region's compression) at its value before (0 cold), as a link's flux: the
// velocities are recomputed in the first real step, and the compression is the amounts' already.
import { evaluate } from './assemble.js';
import { affineChange } from './storage.js';
import { compileOperator } from './operator.js';
import { form } from './forms.js';
import { coldStart } from './start.js';
import { closedClusters, floatingPlateSlots } from './clusters.js';
import { gaussIncrements, channelChange } from './step-equation.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';

// A conductor's face node's link into the contact box that holds its conductor: a species channel
// with a law on that one solved row and a readback, the held box (a node of the device: the metal's
// own ohmic cell into its contact's end), its input reading the terminal's drive (held at a voltage).
// Returns its input and the row's weight in it, or null. (A port's link holds no box, its outside
// level has no node: a conductance from the outside, an external resistance whose RC is the
// device's, 30 µs on a 5 nm oxide's gate behind 566 S/m², not the metal's 1e-14 s. Taken for the
// metal's own, the gate would move rigidly with its port's drive, its whole C·ΔV passing through the
// conductance as an impulse, and the RC would never happen.)
export function conductorLink(L, row) {
  for (const c of L.channels) {
    if (c.carries !== 'species' || !c.law || c.rows.length !== 1 || c.rows[0] !== row || !c.readback.length || c.inputs.length !== 1) continue;
    const rb = L.readbacks[c.readback[0].h];
    if (!(rb.node >= 0)) continue;
    const input = c.inputs[0], j = input.form.slots.indexOf(row);
    if (j >= 0 && input.drive.length) return { input, weight: input.form.weights[j], terminal: rb.terminal };
  }
  return null;
}

// At a jump, the conductors no contact holds at a voltage through the metal's own cell: behind a
// port's conductance, behind its contact's resistance, or with no contact at all. Each is one cell
// (a conductor region's two nodes, joined by its ohmic channel), and its face nodes' compartments,
// each of straddling stores alone, are one island: its charge, their stores' sum, is kept (no finite
// resistance passes an impulse, and a floating metal has nowhere to send one), its face nodes' levels
// moved together, the cell's ohmic drop carried across as a held conductor's is (its current
// changes by ΔI, its drop by ΔI·h/σ, nanovolts: the step relaxes that at the metal's own RC).
// conductorOf(j) → whether compartment j is such a conductor's; → arrays of compartment indices.
function conductorIslands(L, lists, id, conductorOf) {
  const parent = new Map();
  for (let j = 0; j < lists.length; j++) if (conductorOf(j)) parent.set(j, j);
  const root = (j) => { while (parent.get(j) !== j) j = parent.get(j); return j; };
  for (const c of L.channels) {
    if (c.carries !== 'species' || c.rows.length !== 2 || c.readback.length) continue;
    const a = id[c.rows[0]], b = id[c.rows[1]];
    if (a === b || !parent.has(a) || !parent.has(b)) continue;
    parent.set(root(a), root(b));
  }
  const islands = new Map();
  for (const j of parent.keys()) { const r = root(j); if (!islands.has(r)) islands.set(r, []); islands.get(r).push(j); }
  return [...islands.values()];
}

// The projection's compartments: the facts' (a stretch's rows that share a box's amount), and a
// state's row (a gate's) one of its own, keeping its amount, a gate's fraction, through the projection,
// as a closed compartment keeps its inventory; each with its stores, and the rows a closure frees.
function compartmentsOf(L, D) {
  const lists = [...D.compartments.lists], id = Int32Array.from(D.compartments.id);
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'state') { id[r] = lists.length; lists.push([r]); }
  const groups = lists.map(() => []);
  for (const st of L.stores) if (st.row >= 0 && st.row < L.n) groups[id[st.row]].push(st);
  const closedRows = new Set((L.closures ?? []).filter((cl) => cl.free >= 0).map((cl) => cl.free));
  return { lists, id, groups, closedRows };
}

// At a jump (or a carry's projection, levels its open rows), the conductors whose charge is kept:
// conductorIslands' compartments, each a list of compartment indices into parts.lists
function jumpIslands(L, parts, levels) {
  const { lists, id, groups, closedRows } = parts;
  const conductorOf = (j) => groups[j].length > 0 && groups[j].every((st) => st.straddles) && lists[j].every((r) => r < L.n && !closedRows.has(r))
    && !(levels && lists[j].some((r) => levels[r])) && !conductorLink(L, lists[j][0]);
  return conductorIslands(L, lists, id, conductorOf);
}

// The floating conductors a carry's projection keeps the charge of (carry.js, rule 3): each island as
// { rows, stores }, its compartments' solved rows and their stores (the faces' charges, each a
// straddling store of the metal's carrier), as projectStart finds them at a jump with these levels.
export function floatingConductors(model, levels = null) {
  const L = model.layout, parts = compartmentsOf(L, model.facts);
  return jumpIslands(L, parts, levels).map((island) => ({
    rows: island.flatMap((j) => parts.lists[j]),
    stores: island.flatMap((j) => parts.groups[j]),
  }));
}

// The jump's Newton starts from the sample before it, but where a store's input reads a held
// level (a contact box's carrier, η from the drive) beside one potential (its node's φ̂), φ̂ starts
// moved with the drive so that input, the carrier's ζ, is unchanged. From φ̂ as it was the box's
// carrier was e^{±ΔV/V_T} off, and Newton climbs an exponential's side about 1 RT an iteration: a
// 0.2 → −2 V step on a diode (85 RT) exceeded its 24 at phi@0. Only the start: the projected
// equations, so their solution, are the same. A store beside it that reads its own level and that
// φ̂ (a trap's, an amount the jump keeps) starts with its level moved too, keeping its ζ. (A slot
// two inputs would move differently, an ill-matched pair of held levels, keeps its value.)
function followHeldLevels(L, x, before) {
  const shift = new Map();
  for (const st of L.stores) for (const { form: f, drive } of st.inputs) {
    if (f.slots.length !== 1 || !drive.length || L.kind[f.slots[0]] !== 'phi') continue;
    let d = 0;
    for (const [t, w] of drive) d += w * (x.V[t] - before.V[t]);
    const slot = f.slots[0], move = -d / f.weights[0], seen = shift.get(slot);
    if (!Number.isFinite(move) || move === 0) continue;
    shift.set(slot, seen === undefined ? move : Math.abs(seen - move) <= 1e-12 * Math.abs(move) ? seen : NaN);
  }
  for (const [slot, move] of shift) if (!Number.isFinite(move)) shift.delete(slot);
  const level = new Map();
  for (const st of L.stores) for (const { form: f, drive } of st.inputs) {
    if (f.slots.length !== 2 || drive.length) continue;
    const j = shift.has(f.slots[0]) ? 0 : shift.has(f.slots[1]) ? 1 : -1, other = f.slots[1 - j];
    if (j < 0 || L.kind[other] === 'phi' || shift.has(other)) continue;
    const move = (-f.weights[j] * shift.get(f.slots[j])) / f.weights[1 - j], seen = level.get(other);
    level.set(other, seen === undefined ? move : Math.abs(seen - move) <= 1e-12 * Math.abs(move) ? seen : NaN);
  }
  // (and a store that reads its own level beside a held φ̂, a pinned contact's end box: a trap there,
  // or an ion the contact blocks, starts with its level moved by the drive's change, keeping its ζ;
  // left as it was, a 0.2 → −2 V jump on the trapped junction's pinned contact stalled at X⁻'s level,
  // 85 RT off, as the 'bulk' contact's had before the rule above)
  for (const st of L.stores) for (const { form: f, drive } of st.inputs) {
    if (f.slots.length !== 1 || !drive.length || L.kind[f.slots[0]] === 'phi' || shift.has(f.slots[0])) continue;
    let d = 0;
    for (const [t, w] of drive) d += w * (x.V[t] - before.V[t]);
    const slot = f.slots[0], move = -d / f.weights[0], seen = level.get(slot);
    if (!Number.isFinite(move) || move === 0) continue;
    level.set(slot, seen === undefined ? move : Math.abs(seen - move) <= 1e-12 * Math.abs(move) ? seen : NaN);
  }
  for (const map of [shift, level]) for (const [slot, move] of map) if (Number.isFinite(move)) x.u[slot] += move;
}

// A terminal whose stored charge is identically zero: no plate, and every box it holds in a strictly
// neutral (ε = 0) region, where a box's charge is zero (held neutral). A hold with no node (a
// port's outside level) is no such box, and its terminal keeps its storage. Its storage is no scale and
// no constraint: the projection keeps its physical row, the current's balance (as a wire's), and
// advance's starting step skips it. (Kept as storage, a held current's jump on an analytic axon
// would be singular, and its first step 1e-24 s, from a box charge of 5e-22 mol/m².) A box that holds
// another terminal's plate (a port's window reaching the contact's end box) is no such box: its
// ions carry the plate's countercharge, which moves with the terminal's V, so the terminal keeps
// it. (Called chargeless, a cable's injecting contact would let it move at a jump in its current, an
// impulse a·C·(h/2)·ΔI·h/κ, and the spike would come early.) A rate link's outside level (a 'bulk' end whose
// every carrier
// passes by a conductance or a velocity) is a supply with no node on which nothing is stored: it
// stores nothing, and the terminal's charge is its end box's, held neutral. (Kept as storage there,
// its target, the box's charge unchanged, repeated neutrality and nothing set V̂: every held-current
// jump and every jump behind R was "singular Schur complement", and a velocity's ramp underflowed.)
export function chargelessTerminal(model, t) {
  const L = model.layout, { grid, regions, materials } = model.spec;
  if (L.stores.some((st) => st.terminal === t)) return false;
  if (L.stores.some((st) => st.terminal >= 0 && st.gauss >= L.n && L.readbacks[st.gauss - L.n].terminal === t)) return false;
  const neutral = (g) => { if (g < 0) return false; const m = materials[regions[grid.nodeRegion[g]].material]; return m.epsr === 0 && !m.conductor; };
  const boxes = L.readbacks.filter((rb) => rb.terminal === t && rb.kind === 'supply');
  const charges = L.readbacks.filter((rb) => rb.terminal === t && rb.kind === 'charge');
  const empty = (rb) => !L.stores.some((st) => st.row === rb.index);
  return boxes.some((rb) => rb.node >= 0 || charges.length > 0) && boxes.every((rb) => (rb.node >= 0 ? neutral(rb.node) : empty(rb) && charges.length > 0)) && charges.every((rb) => neutral(rb.node));
}

// Where no terminal is held at a voltage, the charges kept say nothing of one level, the whole device's, on which no
// charge depends. The currents set it, in no time: Σ I + Σ (V_s − V)/R = 0. So one terminal behind a resistance is held
// at its V̂ through a jump's projection, its charge what the others leave, and every potential is then moved together
// until that holds. (Left where it was, its resistance would pass what no other terminal takes, the first step jump it
// whatever its length, and a start sized by that rate be 1e-27 s.)
export const grounding = (model) => (model.terminals.some(({ drive }) => drive === 'V') ? -1 : model.terminals.findIndex(({ drive }, t) => drive === 'R' && model.layout.terminalSlot[t] >= 0));
function ground(model, x) {
  const { terminalSlot, gauge, n } = model.layout, two = new Float64Array(2);
  let into = 0, g = 0;
  model.terminals.forEach((t, k) => { const c = t.drive === 'R' ? model.VT / (t.R * FARADAY) : 0, v = terminalSlot[k]; g += c; into += c ? c * (x.V[k] - x.u[v] - x.uLo[v]) : x.V[k]; });
  for (let r = 0; r < n; r++) if (gauge[r]) { two[0] = x.u[r]; two[1] = x.uLo[r]; addTerm(two, gauge[r], into / g, 0); x.u[r] = two[0]; x.uLo[r] = two[1]; }
  evaluate(model, x.u, x.uLo, x.V, x.ws);
}

// ψ for which Σ z·b·exp(−zwψ) = want (b, w > 0): the sum falls as ψ rises. Newton's, kept between its bounds. Where no ψ does, null.
export function shiftFor(ions, want) {
  if (!ions.length || (want <= 0 && ions.every(([, z]) => z > 0)) || (want >= 0 && ions.every(([, z]) => z < 0))) return null;
  let psi = 0, lo = -700, hi = 700;
  for (let it = 0; it < 200; it++) {
    let f = -want, slope = 0, size = Math.abs(want);
    for (const [b, z, w = 1] of ions) { const a = b * Math.exp(-z * w * psi); f += z * a; slope += z * z * w * a; size += Math.abs(z * a); }
    if (Math.abs(f) <= 2 * Number.EPSILON * size) break;
    if (f > 0) lo = psi; else hi = psi;
    let to = psi + f / slope;
    if (it >= 120 || !(to > lo && to < hi)) to = 0.5 * (lo + hi); // (past 120 rounds every one bisects, so that the cap is never an answer)
    else if (Math.abs(to - psi) > 5) to = psi + 5 * Math.sign(to - psi);
    if (to === psi) break;
    psi = to;
  }
  return psi;
}

// Cold, beside a diffuse layer: a charge a face's plane holds of its own (a membrane's sheet, an adsorbed ion at its seed) starts with its counter-ions in the layer,
// drawn from its edge box (the box's ions at the ψ that leaves them that much charge), as any conducting solution has them within a dielectric time. A c0 says what the
// solution is, not its layers; and a closed cluster holds no net charge, so without them the start is none. Amends the edges' targets in Drows.
function drawCounterIons(L, ws, gauss, Drows) {
  const layered = new Map(L.stores.filter((st) => st.isotherm).map((st) => [st.box, st.gauss])), at = new Map(Drows.flatMap((d) => d.stores.map((st, k) => [st.index, [d, k]]))), own = new Map();
  const start = (st) => { const q = at.get(st.index); return q ? q[0].targets[q[1]] : ws.amount[st.index]; };
  for (const g of gauss) for (const st of L.chargeBox.get(g) ?? []) if (layered.has(st.box) && layered.get(st.box) !== g) own.set(st.box, (own.get(st.box) ?? 0) + st.charge * start(st));
  for (const [box, charge] of own) {
    const ions = (L.chargeBox.get(layered.get(box)) ?? []).filter((st) => !st.isotherm && at.has(st.index) && start(st) > 0), z = ions.map((st) => st.charge), was = ions.map(start);
    const psi = shiftFor(was.map((n, j) => [n, z[j]]), was.reduce((t, n, j) => t + z[j] * n, -charge));
    if (psi !== null) ions.forEach((st, j) => { const [d, k] = at.get(st.index), more = was[j] * Math.expm1(-z[j] * psi); d.targets[k] += more; d.target += more; });
  }
}

// levels (a carry's, carry.js: Uint8Array over the solved rows, or null): from a sample before, each
// compartment one of whose rows it marks keeps that row's level instead of its amount (a stretch open
// to a reservoir, whose amount nothing conserves), its φ̂ found by Gauss at those levels.
// differenced (advance's jump, from a sample its steps or a qualified state left consistent): each Gauss row
// it keeps is read as its change from the sample, its channels' and stores' stable differences
// (step-equation.js gaussIncrements, the stable form's), the sample's residual carried, not repaired: read
// absolutely, the repair moved the mode ε alone holds by ε_mach·Δx·ℓ/λ_D² RT at any jump (advance's head).
// A carry's sample, mapped onto a new grid, isn't consistent there, and its projection stays absolute.
// implied (Float64Array(n), filled): each closed cluster's Gauss row that its continuity replaced, so one no
// equation here sets, at how far the cluster's other rows leave it: their rounding, the amounts' kept to
// 128ε (check, below) of every store's in the cluster. 1 M of salt in 1 µm boxes rounds at 1e-19 mol/m² and a
// plane's own floor beside it is 3e-20, so it isn't judged by that (advance.js, the allowance).
// gain (a carry's: { charges: Map terminal → mol/m², amounts: Float64Array over the stores }): how much more a driven
// terminal's charge and each store's amount are to come out than the sample's, which the new device's laws make of
// unknowns that aren't on its rows yet.
export function projectStart(model, x, newton, before, changes, pins = null, levels = null, differenced = false, implied = null, gain = null, across = false) {
  const L = model.layout, D = model.facts, acc = new Float64Array(2), grounds = before ? grounding(model) : -1;
  if (grounds >= 0 && !pins?.has(grounds)) pins = new Map([...(pins ?? []), [grounds, before.u[L.terminalSlot[grounds]] + before.uLo[L.terminalSlot[grounds]]]]);
  if (before) {
    x.u.set(before.u);
    x.uLo.set(before.uLo);
    followHeldLevels(L, x, before);
  } else {
    // (each seeded store at its seed: what the projection keeps; a pinned terminal at its pin, so the
    // levels its holds feed start from the V̂ the projection holds. From the cold guess's own V̂, a held
    // terminal's, a sealed cell's stimulus port fed K⁺ at a level 25 RT off its rest, neutrality put
    // the cytoplasm's φ̂ at 11 RT against its 0.41 at rest, and its sealed A⁻, flat at its seeds'
    // total, started e^-47 below its seed beside the membrane: "Newton stalled at the level of A-")
    const voltages = pins && model.terminals.map((_, t) => pins.get(t));
    const cold = coldStart(model, x.V, { seeds: true, across, voltages });
    // (a terminal that stores nothing is pinned nowhere: its V is algebraic, set at once by its current's
    // balance at the seeds, so its pin only starts the guess. Held at its V at rest, a closed cell's
    // electrode read the mixed rest's voltage at t0 against the c0 written, and the first steps had to
    // jump it there)
    if (pins) pins = new Map([...pins].filter(([t]) => !chargelessTerminal(model, t)));
    x.u.set(cold.u);
    x.uLo.set(cold.uLo);
    evaluate(model, x.u, x.uLo, x.V, x.ws);
  }
  const increment = before && new Float64Array(L.stores.length);
  const plate = before && new Float64Array(D.nt);
  const { lists, id, groups, closedRows } = compartmentsOf(L, D);
  const keep = new Uint8Array(L.n).fill(1), owner = new Int32Array(L.n).fill(-1);
  const Drows = [], Prows = [], terms = [], merge = new Uint8Array(L.sizes.length);
  // (at a jump, each conductor no contact holds through the metal's own cell: conductorIslands)
  const islandOf = new Map(), Lrows = [], islanded = new Set();
  if (before) for (const island of jumpIslands(L, { lists, id, groups, closedRows }, levels)) for (const j of island) islandOf.set(j, island);
  for (let j = 0; j < groups.length; j++) {
    const stores = groups[j];
    if (!stores.length) continue;
    const rows = lists[j];
    for (const row of rows) if (row < L.n) keep[row] = 0;
    if (rows.some((row) => row >= L.n)) continue; // this compartment's level is held
    if (rows.some((row) => closedRows.has(row))) continue; // (a closure's free species: its closure's)
    const row = rows[0];
    const one = form([row], [1]);
    if (before && levels && rows.some((r) => levels[r])) {
      const r = rows.find((q) => levels[q]);
      Prows.push({ row: r, level: before.u[r] + before.uLo[r] });
      terms.push({ stencil: { scatter: form([r], [1]), form: form([r], [1]) }, unit: true });
      continue;
    }
    // a conductor's carrier, which stores nothing in its bulk: its compartment's only stores are its
    // faces' surface charges, each booked in the electrolyte edge's Gauss row (straddling two
    // nodes). Its level is set, not its amount. Behind it the electrolyte would float, its φ̂ fixed
    // only up to a constant once every amount is, its one tie to the contact the metal's ohmic
    // link, a rate. (Straddling as declared, layout's straddles: a face's far-side stores book their
    // charge in the near side's Gauss row across a shared tie of φ̂, and a compartment holding them
    // keeps its amount. Read from the slots' nodes, those would be pinned too, and the traps'
    // inventory at a pn junction's face would come out hundreds of times its seed.)
    if (stores.every((st) => st.straddles)) {
      const island = islandOf.get(j);
      if (island) {
        // (its charge kept, the sum over its face nodes, on its first; each other face node's level
        // moved with the first's, their difference before kept)
        if (j !== island[0]) continue;
        // (its charge's own scale beside |Q|: its capacity, Σ|∂Q/∂input| over its stores, the amount one RT of
        // input moves, as a terminal's. A face's charge passes through 0, where |Q| is rounding: against it
        // alone a MOS gate behind R at rest near its zero charge stalls at its level)
        const all = island.flatMap((k) => groups[k]), targets = Float64Array.from(all, (st) => before.ws.amount[st.index]);
        let capacity = 0;
        for (const st of all) for (let k = 0; k < st.inputs.length; k++) capacity += Math.abs(before.ws.slopes[st.offset + k]);
        Drows.push({ row, stores: all, targets, target: targets.reduce((total, a) => total + a, 0), capacity });
        let lo = L.block[row], hi = lo;
        const span = (s) => { if (L.block[s] < 0) return; lo = Math.min(lo, L.block[s]); hi = Math.max(hi, L.block[s]); };
        for (const st of all) {
          islanded.add(st.index);
          for (let k = 0; k < st.inputs.length; k++) {
            const f = st.inputs[k].form;
            if (!f.slots.length) continue;
            terms.push({ stencil: { scatter: one, form: f }, slope: st.offset + k });
            for (const s of f.slots) span(s);
          }
        }
        for (const k of island.slice(1)) {
          const other = lists[k][0];
          for (const r of lists[k]) keep[r] = 0;
          Lrows.push({ row: other, ref: row });
          terms.push({ stencil: { scatter: form([other], [1]), form: form([other, row], [1, -1]) }, unit: true });
          span(other);
        }
        for (let b = lo; b < hi; b++) merge[b] = 1;
        owner[row] = j;
        continue;
      }
      let level = before ? before.u[row] + before.uLo[row] : x.u[row] + x.uLo[row];
      // (at a jump: by its contact's held level's change, the drive part of its ohmic link into the
      // held contact box, read as the link's input reads it)
      const link = before && conductorLink(L, row);
      if (link) level -= affineChange(link.input, before, { u: before.u, uLo: before.uLo, V: x.V }, acc) / link.weight;
      Prows.push({ row, level });
      terms.push({ stencil: { scatter: one, form: one }, unit: true });
      continue;
    }
    // (cold, a diffuse layer's excess has no seed of its own: it forms from its edge's, which holds
    // the compartment's ions. At its cold guess's drop instead, the cluster's target charge was
    // q_L + q_R ≠ 0, which no state meets: the salt cell's null start refused at every V)
    const targets = Float64Array.from(stores, (s) => before ? before.ws.amount[s.index] :
      Number.isFinite(s.seed) ? s.seed : s.isotherm ? 0 : x.ws.amount[s.index]);
    const target = targets.reduce((total, a) => total + a, 0);
    Drows.push({ row, stores, targets, target });
    let lo = L.block[row], hi = lo;
    for (const st of stores) {
      for (let k = 0; k < st.inputs.length; k++) {
        const f = st.inputs[k].form;
        if (!f.slots.length) continue;
        terms.push({ stencil: { scatter: one, form: f }, slope: st.offset + k });
        for (const s of f.slots) { if (L.block[s] < 0) continue; lo = Math.min(lo, L.block[s]); hi = Math.max(hi, L.block[s]); }
      }
    }
    for (let b = lo; b < hi; b++) merge[b] = 1;
    owner[row] = j;
  }
  // A terminal driven by a current or through a resistance: its row stores (its held boxes'
  // supplies' storage and its charge Q, both moving with its V), so it keeps its storage, the cold
  // start's (its V at equilibrium's, a plate at that charge) or, at a jump, the sample's before
  // it: a held current charges it from there, through the first steps.
  const Trows = [], { terminalSlot } = L;
  // (a terminal behind a conductor, its row folded: the metal's charge is its face node's store,
  // held there, so the terminal's own row is the unfolded one, the current through the metal, an
  // algebraic row: at a jump its V moves by the metal's ohmic drop alone. A conductor that reaches an end with no contact on it,
  // an insertion host fed through a port, stores nothing and has no face: there the row is folded whole, that end's balance
  // in it too, and reads the reaction. Through the metal a reaction 1e15 times slower than it would be lost, the matrix singular)
  // (summed here channel by channel, not from layout's copies, so that the metal's links cancel before the reaction is added)
  const unfold = terminalSlot.map((ts, t) => ts >= 0 && L.terminalFold[t].length > 0), into = new Map();
  terminalSlot.forEach((ts, t) => {
    const all = ts >= 0 && L.terminalEnd[t] ? [...L.terminalFold[t], L.terminalEnd[t]] : [];
    if (all.every(([r]) => keep[r])) for (const [r, w] of all) into.set(r, [ts, w]);
  });
  // (a terminal that stores nothing, a wire's, whose boxes hold no amount and no plate, keeps its
  // physical row, the current's balance: a storage target there was the identity 0 = 0, and every
  // step of a lone wire was refused, "singular Schur complement")
  terminalSlot.forEach((ts, t) => {
    if (ts < 0 || unfold[t]) return;
    // (pins: a cold start's current-held terminal at a given V̂, the rest state's, advance.js: its
    // storage is then what the Gauss rows make of the seeds there, not the cold guess's)
    if (pins?.has(t)) {
      keep[ts] = 0;
      Prows.push({ row: ts, level: pins.get(t) });
      terms.push({ stencil: { scatter: form([ts], [1]), form: form([ts], [1]) }, unit: true });
      return;
    }
    const stencils = [];
    L.stencils.M.forEach((st, j) => { if (st.scatter.slots.length === 1 && st.scatter.slots[0] === ts) stencils.push(j); });
    const rows = new Map([...L.readbacks.filter((rb) => rb.kind === 'supply' && rb.terminal === t).map((rb) => [rb.index, rb.gauge]), ...L.terminalFold[t]]);
    const held = L.stores.filter((st) => rows.has(st.row));
    if ((!stencils.length && !held.length) || chargelessTerminal(model, t)) return;
    keep[ts] = 0;
    // (its charge's own scale, the terminal's capacitance at the state, Σ|∂Q/∂input| over its plates,
    // for a unit of input: an uncharged plate's Q is rounding, and against |Q| alone a jump that keeps
    // a double-layer pore's charge to 1e-80 mol/m² would be refused)
    let capacitance = 0;
    const sw = (before ?? x).ws;
    for (const st of L.stores) if (st.terminal === t) for (let k = 0; k < st.inputs.length; k++) capacitance += Math.abs(st.charge * sw.slopes[st.offset + k]);
    // (and, where a carry asks for a charge, a pinned plate's, read from the field in its first cell: ε/h of that cell, against
    // which a charge near zero on a wall cell of 1e-15 m is rounding)
    if (gain) for (const rb of L.readbacks) if (rb.kind === 'charge' && rb.terminal === t) capacitance += sw.rowJr[rb.index - L.n];
    Trows.push({ ts, t, stencils, held, gauge: held.map((st) => rows.get(st.row)), target: x.ws.S[ts], capacitance });
    for (const j of stencils) {
      const f = L.stencils.M[j].form;
      terms.push({ stencil: { scatter: L.stencils.M[j].scatter, form: f }, coefM: j });
      // (a global terminal voltage is the border's, in no block)
      for (const s of f.slots) { if (L.block[ts] < 0 || L.block[s] < 0) continue; const lo = Math.min(L.block[ts], L.block[s]), hi = Math.max(L.block[ts], L.block[s]); for (let b = lo; b < hi; b++) merge[b] = 1; }
    }
  });
  // A closed charge cluster (clusters.js: Gauss rows that face charge channels join, no bulk
  // displacement, no terminal) whose charge kept amounts fix: one of its Gauss rows is redundant, and
  // nothing there sets the current through it (every jump on an ε = 0 device, "singular Schur
  // complement"). Its charge continuity, Σ z·F over the balance rows whose stores book charge in the
  // cluster, takes that row's place: the h = 0 case of the step's rule.
  const cont = new Map(), Crows = [], incrementGauss = [];
  {
    // (a store whose amount the projection doesn't keep, a plate's, a held box's, a conductor's face
    // charge set by its level, frees its cluster's charge; a fixed charge, a store with no inputs,
    // never changes and frees nothing: counted as unkept, every doped strictly neutral node's cluster
    // was open, its Gauss row kept beside amounts that already fix its charge, and every jump and cold
    // start of an ε = 0 semiconductor was refused, "singular Schur complement", as the step's rule
    // (step-equation.js) already knew)
    const kept = new Set([...Drows.map((d) => d.row), ...Lrows.map((d) => d.row)].flatMap((row) => lists[id[row]]));
    // A floating plate passes no impulse. If its charge and all mobile amounts
    // under it are kept, summed Gauss already fixes its total charge. Use charge
    // continuity to determine its instantaneous voltage. Its border row can
    // read sources over the whole window without coupling distant node blocks.
    // (Every floating plate, a blocking gate's too, where a step keeps a blocking gate's own row,
    // step-equation.js: at h = 0 that row, ΔQ = 0, is redundant, and without continuity the jump beside
    // a blocking gate stalls; at h > 0 it carries h·I exactly, where the window's summed ionic fluxes
    // lose a small current to cancellation)
    const floating = before ? floatingPlateSlots(L) : new Map();
    const storedTerminals = new Set(Trows.map(({ t }) => t));
    const clusters = closedClusters(L, {
      joins: (st) => storedTerminals.has(st.terminal) ? floating.get(st.terminal) ?? null : null,
      eligible: (g) => keep[g] === 1,
      frees: (st) => st.terminal >= 0 || (st.straddles && !islanded.has(st.index)) || (st.inputs.length > 0 && !(st.row >= 0 && st.row < L.n && kept.has(st.row))),
      counts: (st) => st.of === 'species' && st.charge !== 0 && st.row >= 0 && st.row < L.n && !keep[st.row],
    });
    if (!before) for (const { gauss } of clusters) drawCounterIons(L, x.ws, gauss, Drows);
    for (const { row, sources, gauss } of clusters) {
      const g = sources.find(([r]) => L.kind[r] === 'V')?.[0] ?? row;
      if (g !== row) {
        const terminal = Trows.find((tr) => tr.ts === g);
        terminal.continuity = true;
        // Keep the pre-jump Gauss balance to its own precision. Reassembling
        // the bulk's absolute ionic charges can swamp this plate's increment.
        for (const g of gauss) {
          const box = D.chargeBoxes.get(g);
          if (box && !box.channels.length) incrementGauss.push([g, box.stores]);
        }
        for (let j = terms.length - 1; j >= 0; j--) if (terms[j].coefM !== undefined && terms[j].stencil.scatter.slots[0] === g) terms.splice(j, 1);
      }
      keep[g] = 0;
      Crows.push({ g, rows: sources.map(([r]) => r), gauss });
      for (const [r, z] of sources) cont.set(r, [g, z]);
    }
  }
  // A chargeless terminal (chargelessTerminal, above) keeps its physical row, the current's balance:
  // I/F = Σ z·(R + dS_R/dt) over its held boxes' supplies. At h = 0 the amounts are kept, but a held
  // box's supply storage rate isn't zero: the box stays neutral, so its held species store what its
  // other charged species, each a kept amount and a solved balance, bring in, Σ_held z·dS/dt =
  // Σ_other z·F_r. Its row is the box's charge continuity, I/F = Σ z·F over every species there: those
  // balance rows, z-weighted, join it (as a closed cluster's join its continuity row). Read from the
  // held supply alone, the held species would carry the whole current out of the box at its own
  // concentration, and the device carry I/t_held: an anion exchanger's 'bulk' K⁺ contact (X = 1000
  // mol/m³, K⁺ 0.1 mM, t_K = 5.0e-5) at a held 1 A/m² would jump every potential ~70 RT, the ohmic drop
  // of 2e4 A/m², where its true drop is 3.5e-3 RT per A/m²; at 10 A/m² the first step's Newton, at 10
  // RT an iteration, can't undo it.
  terminalSlot.forEach((ts, t) => {
    if (ts < 0 || unfold[t] || keep[ts] !== 1 || pins?.has(t) || !chargelessTerminal(model, t)) return;
    const boxes = new Set(L.readbacks.filter((rb) => rb.terminal === t && rb.kind === 'supply' && rb.node >= 0).map((rb) => rb.node));
    const rows = [];
    for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'balance' && boxes.has(L.node[r]) && L.gauge[r] !== 0 && !keep[r] && !cont.has(r)) rows.push(r);
    if (!rows.length) return;
    Crows.push({ g: ts, rows });
    for (const r of rows) cont.set(r, [ts, L.gauge[r]]);
  });
  // (differenced, advance's jump: each Gauss row it keeps read as its change from the sample before, the
  // sample's residual carried; the head's paragraph on the jump's rounding)
  const plateGauss = new Set(incrementGauss.map(([g]) => g));
  const gaussChange = before && differenced ? gaussIncrements(L, (r) => keep[r] === 1 && !plateGauss.has(r)) : null;
  const dxs = gaussChange && Array.from({ length: L.arity + 1 }, (_, k) => new Float64Array(k)), accG = new Float64Array(2), accC = new Float64Array(2);
  const sizes = [];
  for (let b = 0, n = 0; b < L.sizes.length; b++) {
    n += L.sizes[b];
    if (!merge[b]) { sizes.push(n); n = 0; }
  }

  const links = new Map(L.channels.filter((c) => c.join === 'equilibrium' && c.carries === 'species').map((c) => [c.slot, c]));
  // each closure's slot, pinned in its free species' balance row (above); a relation (free −1, a liquid's
  // closure's pressure) is an algebraic row like Gauss, kept, and sets its slot itself
  const Vpins = (L.closures ?? []).filter((cl) => cl.free >= 0).map((cl) => ({ row: cl.free, slot: cl.slot, level: before ? before.u[cl.slot] + before.uLo[cl.slot] : 0 }));
  for (const { row, slot } of Vpins) terms.push({ stencil: { scatter: form([row], [1]), form: form([slot], [1]) }, unit: true });
  const J = [], indices = [], foldJ = new Set(L.stencils.foldJ ?? []);
  for (let j = 0; j < L.stencils.J.length; j++) {
    if (foldJ.has(j)) continue;
    const stencil = L.stencils.J[j], { slots, weights } = stencil.scatter;
    const isLink = L.stencils.srcJ[j] < 0 && stencil.form.slots.length === 1 && links.has(stencil.form.slots[0]);
    const onto = new Map();
    for (let k = 0; k < slots.length; k++) {
      const row = slots[k];
      if (keep[row] || (isLink && owner[row] < 0)) onto.set(row, (onto.get(row) ?? 0) + weights[k]);
      else if (cont.has(row)) { const [g, z] = cont.get(row); onto.set(g, (onto.get(g) ?? 0) + z * weights[k]); }
      if (into.has(row)) { const [ts, w] = into.get(row); onto.set(ts, (onto.get(ts) ?? 0) + w * weights[k]); }
    }
    const rows = [...onto.keys()], w = rows.map((r) => onto.get(r));
    if (rows.length) {
      J.push({ form: stencil.form, scatter: form(rows, w) });
      indices.push(j);
    }
  }
  const plan = compileOperator({ sizes, border: L.border, J, fixed: terms.map((t) => t.stencil) });
  const F = new Float64Array(L.n), scale = new Float64Array(L.n), sensitivity = new Float64Array(L.n);
  const coefficients = { J: new Float64Array(J.length), fixed: new Float64Array(terms.length) };
  const equation = {
    F, scale, sensitivity,
    residual(point) {
      const { ws, u, uLo } = point;
      if (before) changes(before, point, increment, plate);
      for (let r = 0; r < L.n; r++) {
        F[r] = keep[r] ? ws.F[r] : 0;
        scale[r] = keep[r] ? ws.scale[r] : 0;
        sensitivity[r] = keep[r] ? ws.rowJ[r] : 0;
      }
      terminalSlot.forEach((ts, t) => { if (unfold[t]) for (const [r, w] of L.terminalFold[t]) F[ts] -= w * ws.F[r]; });
      for (const [r, [ts, w]] of into) F[ts] += w * ws.F[r];
      for (const c of links.values()) {
        const rate = u[c.slot] + uLo[c.slot];
        for (let k = 0; k < c.rows.length; k++) {
          const r = c.rows[k];
          if (keep[r] || owner[r] >= 0) continue;
          F[r] -= c.nu[k] * rate;
          scale[r] += Math.abs(c.nu[k] * rate);
        }
      }
      if (gaussChange) for (const { row, channels, stores } of gaussChange) {
        accG.fill(0);
        for (const [c, w] of channels) addTerm(accG, w, channelChange(c, before, point, accC, dxs), 0);
        for (const [st, w] of stores) addTerm(accG, w, increment[st.index], 0);
        F[row] = accG[0] + accG[1];
      }
      for (const [g, stores] of incrementGauss) {
        // (from a carry's sample, which isn't on the rows yet, with what it leaves there)
        let delta = gain ? before.ws.F[g] : 0;
        for (const st of stores) delta -= st.charge * increment[st.index];
        F[g] = delta;
      }
      for (const { g, rows } of Crows) {
        for (const r of rows) {
          const z = L.gauge[r];
          F[g] += z * ws.F[r];
          scale[g] += Math.abs(z) * ws.scale[r];
          sensitivity[g] += Math.abs(z) * ws.rowJ[r];
        }
      }
      for (const { row, level } of Prows) {
        F[row] = (u[row] - level) + uLo[row];
        scale[row] = Math.abs(level) + 1;
        sensitivity[row] = 1;
      }
      for (const { row, ref } of Lrows) {
        F[row] = ((u[row] - before.u[row]) - (u[ref] - before.u[ref])) + ((uLo[row] - before.uLo[row]) - (uLo[ref] - before.uLo[ref]));
        scale[row] = Math.abs(u[row]) + Math.abs(u[ref]) + 1;
        sensitivity[row] = 1;
      }
      for (const { row, slot, level } of Vpins) {
        F[row] = (u[slot] - level) + uLo[slot];
        scale[row] = Math.abs(level) + 1;
        sensitivity[row] = 1;
      }
      for (const { ts, t, held, gauge, target, capacitance, continuity } of Trows) {
        if (continuity) continue;
        if (before) {
          let d = plate[t];
          held.forEach((st, k) => { d += gauge[k] * increment[st.index]; });
          F[ts] = d - (gain?.charges.get(t) ?? 0);
        } else F[ts] = ws.S[ts] - target;
        scale[ts] = Math.abs(target) + Math.abs(ws.S[ts]) + capacitance;
        sensitivity[ts] = Math.abs(ws.S[ts]);
      }
      // (a diffuse layer's surface excess may be negative, a depleted ion's: the inventory's
      // round-off scale is its stores' magnitudes)
      for (const { row, stores, targets, target, capacity = 0 } of Drows) {
        scale[row] = Math.abs(target) + capacity;
        for (let k = 0; k < stores.length; k++) {
          const amount = ws.amount[stores[k].index];
          F[row] += before ? increment[stores[k].index] - (gain ? gain.amounts[stores[k].index] : 0) : amount - targets[k];
          scale[row] += Math.abs(amount);
          sensitivity[row] += Math.abs(amount);
        }
      }
    },
    // A held current set through a reaction: from where it passes e^{−20} of it, Newton's first correction is the current over that conductance, 1e5 RT and more (1e18, a
    // host above a cliff of its voltage curve), and no store's input (reach, below) says so. Its line search goes on down to where the exponential is met.
    halvings: 72,
    // how far a correction moves the laws' inputs (each an affine form of the unknowns: ζ, a
    // level difference, a potential drop), its largest: a jump moves every potential together,
    // by up to ΔV/V_T, but the amounts it keeps fix each ζ, and the drop across a segment is a
    // share of ΔV. (Capped in the potentials, Newton would take 10 RT an iteration, and a 0.2 → −20 V
    // step on a diode exceed its iterations.)
    reach(delta) {
      let most = 0;
      for (const c of L.stores) for (const { form: f } of c.inputs) {
        let d = 0;
        for (let k = 0; k < f.slots.length; k++) d += f.weights[k] * delta[f.slots[k]];
        if (!(Math.abs(d) <= most)) most = Math.abs(d);
      }
      return most;
    },
    bind({ ws }) {
      for (let j = 0; j < J.length; j++) coefficients.J[j] = ws.coefJ[indices[j]];
      for (let j = 0; j < terms.length; j++) coefficients.fixed[j] = terms[j].unit ? 1 : terms[j].coefM !== undefined ? ws.coefM[terms[j].coefM] : ws.slopes[terms[j].slope];
      return plan.bind(coefficients);
    },
    check() {
      if (!before) return null;
      for (const { row } of Drows) {
        if (Math.abs(F[row]) > 128 * Number.EPSILON * scale[row] + Number.MIN_VALUE) {
          return `the jump changes the independent inventory at ${L.keys[row]}`;
        }
      }
      for (const { ts, t, continuity, capacitance, held, gauge } of Trows) {
        const change = continuity ? plate[t] : F[ts];
        let size = continuity ? capacitance + Math.abs(before.ws.Q[t]) : scale[ts];
        // A bath's charge is a sum of opposing ionic inventories. Bound its
        // roundoff using those inventories as well as the net charge.
        if (!continuity) held.forEach((st, k) => { size += Math.abs(gauge[k] * before.ws.amount[st.index]); });
        // (and a carry's floating plate, its charge what continuity leaves of the amounts asked of the ions under it: theirs)
        else if (gain) for (const c of Crows) if (c.g === ts) for (const q of c.gauss) for (const st of L.chargeBox.get(q) ?? []) size += Math.abs(st.charge * before.ws.amount[st.index]);
        if (Math.abs(change) > 128 * Number.EPSILON * size + Number.MIN_VALUE) return `the jump changes terminal ${model.terminals[t].name}'s charge (a held current, or a resistance, passes no impulse)`;
      }
      return null;
    },
  };
  const why = newton(equation, x);
  if (!why && implied) for (const { g, gauss } of Crows) {
    if (L.kind[g] !== 'phi' || !gauss) continue;
    for (const q of gauss) implied[g] += 128 * Number.EPSILON * x.ws.scale[q];
  }
  if (!why && grounds >= 0) ground(model, x);
  if (why || before) return why;
  // (cold: a closed cluster's Gauss row, replaced by its continuity, holds only if the seeds it keeps
  // are neutral. Where c0 isn't, Σ z·c0 ≠ 0 in a strictly neutral region, the projection kept the seeds
  // and the charge with them, and the first steps relaxed it at no dielectric time: K⁺ 10, Cl⁻ 11 in
  // water at ε = 0 refused 611 steps later as a current over its promise, naming nothing of c0.
  // 1.x refused the definition. The cluster's net charge, its Gauss rows' sum, against their
  // round-off scale, Σ|z|·amount over every store in them: a face's plane holds none of its own.)
  for (const { g, gauss } of Crows) {
    if (L.kind[g] !== 'phi') continue;
    let net = 0, size = 0, measure = 0;
    for (const q of gauss) {
      net += x.ws.F[q];
      let box = 0;
      for (const st of L.chargeBox.get(q) ?? []) {
        size += Math.abs(st.charge * x.ws.amount[st.index]);
        if (st.row >= 0 && st.measure > box) box = st.measure;
      }
      measure += box;
    }
    if (Math.abs(net) > 1e-9 * size + Number.MIN_VALUE) {
      const density = measure > 0 ? ` (Σ z·c ${(-net / measure).toPrecision(3)} mol/m³ there)` : '';
      return `the c0 written is charged at ${L.keys[g]}${density}, in a strictly neutral region (ε = 0), which holds no charge: a cold advance keeps each node's c0, so it must be neutral there, Σ z·c0 = 0 with the region's fixed charge`;
    }
  }
  return null;
}
