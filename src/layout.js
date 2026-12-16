// Records → a compiled layout. layout(records, blockOrder, terminals) resolves every key a record
// names, takes each held level out of the unknowns (its value is the drive's: every input reading
// it reads its hold's level), allocates one slot per remaining unknown in geometric block order
// (a block left empty drops out), pairs each slot with its row (a level's row is its species
// balance, φ̂'s its Gauss row or, held neutral, the box's charge, any other slot's the row its
// owner writes), and compiles each channel, store, hold and tie into indexed inputs. It also emits
// the operator's stencils from the same compiled terms the assembler evaluates, so the matrix, the
// exact action and the residual come from one source. Its options: checkGauge; global (unknowns
// compiled after the blocks); straddling, the stores compile found booking their charge at another
// node than their level's as the records declared them (each store's straddles).
//
// A terminal driven by a current, or through a series resistance, declares its voltage as an
// unknown (kind 'V', in its end node's block); every input's drive term for that terminal reads
// it, and its applied term what's driven there (the drive sample: I/F, or the source's V̂). Its
// row, kind 'terminal', is fed by its source's channel and by Σ z·(its held boxes' supplies),
// whose stencils (Jr, JrV, Mr, MrV, Mq, MqV) are copied onto it, its storage those supplies'
// storage and the terminal's charge Q. M's stencils carry a multiplier (multM) for that copy.
//
// The row space: the n solved rows, then one readback row per hold, the held box's physical row
// (the species balance of a held level; the Gauss row of a held or neutral φ̂). A channel's
// endpoint or a store on a held box writes into its readback row, never a solved one: the
// terminal's supply (a species' flux into the device, a plate's charge) is that row's completed
// balance, evaluated by the same assembler (assemble.js) and never an unknown.
//
// A face's record lists the face's unknowns, typed (features.js: face); layout resolves the list
// into L.faces (each entry's slot and what its row stores, refusing an entry outside the face's
// block or not of the kind it says), the one description of a face anything downstream reads.
// A face's tie reaches layout as compile made it (ties.js): shared (by default), R's unknown gone
// and every input, endpoint and store that named it naming L's, so the two sides' rows are one
// row, and nothing here is face-specific but an endpoint's offset in the affinity check
// (affinityConstant, a φ̂ across a dipole); or kept as a multiplier (a slot whose row is its tie,
// its channel an ideal link: the conjugacy check below).
//
// A channel's scale (its record's, 1 by default; a cross-section, features.js) multiplies its ν where
// it is scattered (ends, rows, readback, the stencils), never its affinity, which is its declared ν's;
// each compiled end keeps that declared ν as stoich (integer where declared so: facts.js's conserved
// combinations, a reaction's key, the step's and steady's process checks multiply back by scale).
//
// Derived, never declared (a record that declares them is refused): a store's charge per amount
// (its row's gauge weight, or 1 for an amount of charge), a store's species (its row's), a
// channel's join (a multiplier slot with no law is an ideal link), a channel's passivity (a
// species channel is passive unless it names what does its work).
//
// Static checks at compile, each refusing with the record's name:
//   - the electrical gauge: every input is invariant under φ̂ + s, η_i + z_i·s, V̂_t + s, a
//     driven species channel's affinity included, which is its charge balance (Σν·z = 0 over what
//     it passes, a terminal's applied level counted: its work moves charge, never makes it; a
//     current source, a charge channel onto its terminal's row, has the circuit at its other end);
//   - the chemical gauge (not a driven channel's affinity: its work is outside): every input's net weight on the species references (its slots' chem
//     weights and its declared refs) lies in the span of the device's reaction stoichiometry, so
//     a reference shift λ ⊥ every reaction leaves it unchanged (an input that reads η_i without
//     its μ°_i refuses here);
//   - affinity: a species channel with a law names its affinity input (law.affinity or the
//     channel's own), which must equal sign × (−Σν·level) over the channel's endpoints, held
//     levels included (a law reading another reservoir level than the hold's refuses here); a
//     charge channel's, up to a constant (its gap's dipole);
//   - the second law's kind: every channel declares one (secondLaw: dissipative, store, tie,
//     driven, modulating) and it must be what the channel is: a tie is
//     an ideal link (a slot, no law) and an ideal link a tie; a driven channel names its work
//     and a channel naming work is driven; dissipative channels are species channels with laws,
//     or a series resistance into a terminal; a charge channel with a law between Gauss rows is
//     a store (a displacement); a modulating channel is a state's (a gate's) with one endpoint, no
//     affinity and bounds [lo, hi]. probe.js byKind runs each kind's check;
//   - conjugacy: a tie on a multiplier channel's slot is that channel's −Σν·level up to a
//     factor, with a constant only for a charge channel (a dipole): an ideal link can't hold a
//     step in a level (a current from nothing);
//   - a closure (closures: { slot, stores: [[id, w]], constant, terms, free }) writes its slot's row
//     as Σ w·amount + Σ w·u + constant over one box's species stores (a Maxwell–Stefan mixture's
//     volume, features.js: Σ v̄_k n_k = vol·(1 + ε) over v̄_max), terms on its region's compression
//     or a liquid's pressures; its slot is a velocity (a segment's, which the flow's channels read),
//     the region's compression or a liquid's pressure (its node's λ̃ or its region's p̃); free, the row
//     of the species a start's closure sets, or −1 for a relation (free: null), a row that sets a
//     pressure (v̄_max·Σn + vol·λ̃ = vol·p̃, or a reservoir's Σ v̄n = vol), which Newton solves; flow:
//     true where that free species alone takes room, its balance fed by the velocity alone (row-floor.js);
//   - one writer per row, one hold per level, keys declared once and resolved, finite constants,
//     integer arity, a bare passive: false, a coupled group spread over records.
//
// The compiled model holds no evaluation state: rates, amounts and slopes live in a workspace
// (assemble.js), indexed by each channel's and store's `index` and slope `offset`.
//
// Stencil sources: the coefficient of stencil j is mult[j]·slopes[src[j]], or mult[j] where
// src[j] < 0 (M and Mr have no mult: 1). slopes holds every channel input slope, then every store
// input slope. J and M scatter onto solved rows (the operator's); Jr and Mr onto readback rows
// (index h for row n + h); Mq onto terminals: ∂Q_t, the terminal's charge (its plate stores and its
// boxes' Gauss readbacks). A stencil whose input reads a terminal's voltage (a held level, a
// plate's V) carries that part too, drive: a form over terminal indices, so its derivative is
// coef·(form·δx + drive·δV̂) with δV̂ = δV/V_T; an input reading the drive alone has its stencil
// in the family's twin, JV, MV, JrV, MrV, MqV ({ scatter, drive }, the same sources). Together
// they are ∂/∂V̂ of every residual row, storage, readback and terminal charge (the probe's
// derivatives checks them against differences in V̂): the drive enters a small signal through the
// held levels' values, never through a multiplier.
import { form } from './forms.js';
import { leftNullSpace } from './integer.js';

export class CompileError extends Error {
  constructor(message) {
    super(message);
    this.name = 'CompileError';
  }
}
// (a message with values in it is passed as a function, built only where it throws: built at every
// check, a compile would write megabytes of messages that never show)
const need = (ok, message) => {
  if (!ok) throw new CompileError(typeof message === 'function' ? message() : message);
};
const WORK = new Set(['drive', 'light', 'pump', 'flow', 'pressure']);
// the second law's five kinds, and a face's unknowns' kinds today
export const SECOND_LAW = new Set(['dissipative', 'store', 'tie', 'driven', 'modulating']);
const FACE_KINDS = new Set(['D', 'flux', 'phi', 'level', 'state']);

export function layout(records, blockOrder, terminals, { checkGauge = true, global = new Set(), straddling = new Set(), lights = [] } = {}) {
  // --- declarations: unknowns and raw stores, once each
  const unknowns = new Map(), owner = new Map(), rawStores = new Map();
  for (const rec of records) {
    for (const u of rec.unknowns) {
      need(!unknowns.has(u.key), () => `${rec.id}: unknown ${u.key} is already declared by ${owner.get(u.key)}`);
      unknowns.set(u.key, u);
      owner.set(u.key, rec.id);
    }
    for (const st of rec.stores) {
      need(!rawStores.has(st.id), () => `${rec.id}: store ${st.id} is already declared by ${rawStores.get(st.id)?.record}`);
      rawStores.set(st.id, { ...st, record: rec.id });
    }
  }
  const terminalIndex = new Map(terminals.map((t, k) => [t.name, k]));
  // (a light's channels: which entry of the drive sample multiplies their rate, after the terminals'; −1 for any other)
  const lampOf = (id) => { const k = lights.findIndex((name) => id === `light:${name}`); return k < 0 ? -1 : terminals.length + k; };
  // a terminal driven by a current, or through a series resistance, has its voltage as an unknown
  // (kind 'V', its row the terminal's: what its held boxes supply, less what its source sends);
  // every input reading its voltage (drive) reads that unknown, and what's driven there (the
  // current, or the source's voltage) is the input's applied part
  const terminalV = new Map(); // terminal name → its V key
  for (const u of unknowns.values()) {
    if (u.kind !== 'V') continue;
    const who = owner.get(u.key);
    need(terminalIndex.has(u.terminal), () => `${who}: the terminal voltage ${u.key} names no terminal (${JSON.stringify(u.terminal)})`);
    need(!terminalV.has(u.terminal), () => `${who}: terminal ${u.terminal} has two voltage unknowns (${terminalV.get(u.terminal)} and ${u.key})`);
    need(u.gauge === 1, () => `${who}: a terminal's voltage moves with the electrical gauge (gauge 1), got ${u.gauge}`);
    need((terminals[terminalIndex.get(u.terminal)].drive ?? 'V') !== 'V', () => `${who}: terminal ${u.terminal} is held at a voltage, so its voltage is the drive's, not an unknown`);
    terminalV.set(u.terminal, u.key);
  }
  for (const t of terminals) need((t.drive ?? 'V') === 'V' || terminalV.has(t.name), () => `terminal ${t.name}: driven by ${t.drive}, but no record declares its voltage as an unknown (kind 'V')`);
  // what a unit of each terminal's applied value moves the electrical gauge by: a voltage 1, a current 0
  const appliedGauge = terminals.map((t) => (t.drive === 'I' ? 0 : 1));

  // --- holds: a held level leaves the unknowns; a neutral hold keeps φ̂, its row the box's charge
  const held = new Map(); // key → { level (raw), terminal, record } for a held level
  const neutral = new Map(); // key → { terminal, record }
  // the terminals a raw input reads a voltage of, directly or through a held level
  const drivenBy = (a, out = new Set(), depth = 0) => {
    for (const [t, w] of a.drive ?? []) if (w !== 0) out.add(t);
    if (depth < 4) for (const [k] of a.terms ?? []) if (held.has(k)) drivenBy(held.get(k).level, out, depth + 1);
    return out;
  };
  const holdList = [];
  for (const rec of records) {
    for (const h of rec.holds) {
      const where = `${rec.id} › hold on ${h.key}`;
      need(h.slot === undefined && h.inputs === undefined && h.what === undefined,
        () => `${where}: a hold names the level it holds (key) and its value from the drive (level), or holds its box neutral (neutral: true); it takes no slot, and its supply is the held box's own balance`);
      need(typeof h.key === 'string' && unknowns.has(h.key), () => `${where}: no unknown ${h.key} to hold`);
      need(terminalIndex.has(h.terminal), () => `${where}: no terminal ${h.terminal}`);
      const prior = held.get(h.key) ?? neutral.get(h.key);
      need(!prior, () => `${where}: ${h.key} is already held by ${prior?.record}: two holds on one level`);
      const u = unknowns.get(h.key);
      if (h.neutral) {
        need(h.level === undefined, () => `${where}: a neutral hold has no level (its row is its box's charge)`);
        need(u.kind === 'phi', () => `${where}: a neutral hold holds a box's φ̂, not a ${u.kind}`);
        neutral.set(h.key, { terminal: h.terminal, record: rec.id });
      } else {
        need(u.kind === 'level' || u.kind === 'phi', () => `${where}: only a level (η or φ̂) can be held, not a ${u.kind}`);
        need(h.level && !(h.level.terms?.length) && !(h.level.activities?.length),
          () => `${where}: a held level's value comes from the drive alone (an input with no terms): it is the reservoir's level, declared once`);
        // its terminal is the one whose voltage it reads (a neutral species' μ reads none: declared)
        const reads = [...drivenBy(h.level)];
        need(reads.every((t) => t === h.terminal), () => `${where}: its level reads ${reads.join(', ')}'s voltage, but it names terminal ${h.terminal}: a hold supplies the terminal it reads`);
        held.set(h.key, { level: h.level, terminal: h.terminal, record: rec.id });
      }
      holdList.push({ ...h, record: rec.id });
    }
  }

  // --- slots, in block order (a held level isn't one; a block left empty drops out)
  const blockIndex = new Map(blockOrder.map((b, k) => [b, k]));
  const byBlock = blockOrder.map(() => []), globals = [];
  for (const u of unknowns.values()) {
    if (held.has(u.key)) continue;
    // (a terminal's voltage read beyond its own block's neighbours: a global unknown, after the
    // blocks, the operator's first border unknown; see the end of this function)
    // (a region's compression, read by every closure of the region: global as declared)
    if (global.has(u.key) || u.global) { globals.push(u); continue; }
    need(blockIndex.has(u.block), () => `${owner.get(u.key)}: unknown ${u.key} names block ${u.block}, which the device doesn't have`);
    byBlock[blockIndex.get(u.block)].push(u);
  }
  const kept = blockOrder.map((b, k) => k).filter((k) => byBlock[k].length > 0);
  const sizes = kept.map((k) => byBlock[k].length);
  const keys = [...kept.flatMap((k) => byBlock[k].map((u) => u.key)), ...globals.map((u) => u.key)];
  const n = keys.length;
  const slotOf = new Map(keys.map((k, s) => [k, s]));
  const meta = keys.map((k) => unknowns.get(k));
  const kind = meta.map((u) => u.kind);
  // A state (a gate's fraction) is the trace limit of a store, its density → 0 at a fixed charge per
  // gate: its own relaxation survives (its row divided by the density), its back-action on the device
  // doesn't. So it may enter only a kinetic prefactor, a rate's input other than its affinity, which
  // at A = 0 moves nothing (r = g(x)·h(A), h(0) = 0): its equilibrium is then the passive network's
  // whatever x reads. In a store, a tie, a hold, a closure or an affinity it would set an equilibrium,
  // or a charge, with no free energy behind it
  const readsState = (x) => x.form.slots.some((s) => kind[s] === 'state');
  const stateRule = (where, what) => `${where}: ${what} reads a state (a gate's fraction), which may enter only a rate's kinetic prefactor (an input other than its affinity): a state stores no free energy, so anywhere else it would shift an equilibrium with nothing behind it`;
  const gauge = Float64Array.from(meta, (u) => u.gauge);
  const chem = Int32Array.from(meta, (u) => (u.chem ?? -1));
  const species = Int32Array.from(meta, (u) => (u.species ?? -1));
  const node = Int32Array.from(meta, (u) => (u.node ?? -1));
  const block = new Int32Array(n).fill(-1); // (−1: a global unknown, in no block)
  {
    let s = 0;
    sizes.forEach((m, b) => block.fill(b, s, (s += m)));
  }
  // Row kinds: a level's row is its balance, φ̂'s its Gauss row (or, held neutral, the box's
  // charge), every other slot algebraic.
  const rowKind = meta.map((u) => (u.kind === 'level' ? 'balance' : u.kind === 'phi' ? (neutral.has(u.key) ? 'neutrality' : 'gauss') : u.kind === 'V' ? 'terminal' : u.kind === 'state' ? 'state' : 'algebraic'));
  // each terminal's voltage slot (−1: held at a voltage, its V̂ the drive's)
  const terminalSlot = Int32Array.from(terminals, (t) => (terminalV.has(t.name) ? slotOf.get(terminalV.get(t.name)) : -1));

  // --- readback rows: one per hold, the held box's physical row
  const readbacks = [], readbackOf = new Map(); // key → its readback (the balance, or the Gauss row)
  for (const h of holdList) {
    const u = unknowns.get(h.key), index = n + readbacks.length;
    const rb = {
      index, key: h.key, record: h.record, terminal: terminalIndex.get(h.terminal), kind: u.kind === 'level' ? 'supply' : 'charge',
      species: u.species ?? -1, gauge: u.gauge, chem: u.chem ?? -1, node: u.node ?? -1, neutral: !!h.neutral,
    };
    readbacks.push(rb);
    readbackOf.set(h.key, rb);
  }
  const nRows = n + readbacks.length;
  const extKind = (r) => (r < n ? rowKind[r] : readbacks[r - n].kind === 'supply' ? 'balance' : 'gauss');
  // The row a ν endpoint or a store names: a solved row, or the readback of a held box.
  function rowOf(k, want, where) {
    need(unknowns.has(k), () => `${where}: no unknown ${k}`);
    if (readbackOf.has(k) && (held.has(k) || want === 'gauss')) return readbackOf.get(k).index;
    const s = slotOf.get(k);
    return s;
  }
  const isLevel = (k) => unknowns.has(k) && ['level', 'phi', 'V', 'state'].includes(unknowns.get(k).kind);

  // --- inputs: held levels substituted, borrowed activities expanded, terms merged
  const compiledInputs = []; // { input, where } for the static chemical check
  function expand(a, w, acc, where, depth) {
    need(depth < 4, () => `${where}: activities borrowed in a loop`);
    const own = new Set();
    for (const [k, v] of a.terms ?? []) {
      if (depth === 0) {
        need(!own.has(k), () => `${where}: ${k} appears twice in one input`);
        own.add(k);
      }
      need(Number.isFinite(v), () => `${where}: ${k} has a nonfinite weight`);
      const hk = held.get(k);
      if (hk) {
        expand(hk.level, w * v, acc, `${where} (the hold on ${k})`, depth + 1);
        continue;
      }
      need(slotOf.has(k), () => `${where}: no unknown ${k}`);
      acc.terms.set(k, (acc.terms.get(k) ?? 0) + w * v);
    }
    need(Number.isFinite(a.constant ?? 0), () => `${where}: a nonfinite constant`);
    acc.constant += w * (a.constant ?? 0);
    for (const [t, v] of a.drive ?? []) {
      need(terminalIndex.has(t), () => `${where}: no terminal ${t}`);
      // (a terminal whose voltage is an unknown: the input reads that unknown)
      if (terminalV.has(t)) acc.terms.set(terminalV.get(t), (acc.terms.get(terminalV.get(t)) ?? 0) + w * v);
      else acc.drive.set(t, (acc.drive.get(t) ?? 0) + w * v);
    }
    for (const [t, v] of a.applied ?? []) {
      need(terminalIndex.has(t), () => `${where}: no terminal ${t}`);
      need(terminalV.has(t), () => `${where}: applied reads what's driven at a current- or resistance-driven terminal; ${t} is held at a voltage (read it as drive)`);
      acc.drive.set(t, (acc.drive.get(t) ?? 0) + w * v);
    }
    for (const [i, v] of a.refs ?? []) acc.refs.set(i, (acc.refs.get(i) ?? 0) + w * v);
    for (const [id, v] of a.activities ?? []) {
      const st = rawStores.get(id);
      need(st, () => `${where}: no store ${id} to borrow an activity from`);
      need(st.of === 'species' && st.inputs?.length === 1, () => `${where}: ${id} has no activity input to borrow (a species store of one input)`);
      expand(st.inputs[0], w * v, acc, `${where} (the activity of ${id})`, depth + 1);
    }
  }
  // (invariant: false for a held level, whose value moves with the gauge and the reference by
  // design: it is a reservoir's level, not a physical input)
  // (electrical: its gauge checked even where it isn't invariant chemically: a driven channel's)
  function input(a, where, invariant = true, electrical = invariant) {
    const acc = { terms: new Map(), constant: 0, drive: new Map(), refs: new Map() };
    expand(a, 1, acc, where, 0);
    // (its nonzero terms, in the order they were met)
    const slots = [], weights = [];
    for (const [k, w] of acc.terms) if (w !== 0) { slots.push(slotOf.get(k)); weights.push(w); }
    const f = form(slots, weights);
    const drive = [];
    for (const [t, w] of acc.drive) if (w !== 0) drive.push([terminalIndex.get(t), w]);
    // Electrical gauge covariance: under φ̂ + s, η_i + z_i·s, V̂_t + s every input is unchanged.
    let shift = 0, size = 0;
    for (let j = 0; j < f.slots.length; j++) { shift += f.weights[j] * gauge[f.slots[j]]; size += Math.abs(f.weights[j] * gauge[f.slots[j]]); }
    for (const [t, w] of drive) { shift += w * appliedGauge[t]; size += Math.abs(w * appliedGauge[t]); }
    need(!electrical || !checkGauge || Math.abs(shift) <= 1e-12 * size, () => (invariant
      ? `${where}: not invariant under the electrical gauge (it moves by ${shift} per unit shift of φ̂, η_i by z_i and the terminals' V/V_T)`
      : `${where}: it makes net charge, ${-shift > 0 ? '+' : ''}${-shift} e per event (Σν·z over what it passes, a terminal's included): a driven channel's work moves species, and charge only from one place to another (balance it: a counter-ion, or the terminal its charge goes to)`));
    // its net weight on each species' reference: its slots' chem weights and its refs
    const chemWeight = new Map(acc.refs);
    for (let j = 0; j < f.slots.length; j++) if (chem[f.slots[j]] >= 0) chemWeight.set(chem[f.slots[j]], (chemWeight.get(chem[f.slots[j]]) ?? 0) + f.weights[j]);
    const x = { form: f, constant: acc.constant, drive };
    if (invariant) compiledInputs.push({ x, chemWeight, where });
    return x;
  }
  // −Σν·level over a channel's endpoints, as a compiled input (held levels their holds').
  // (affinityConstant: a shared tie's offset on an endpoint, ties.js: −Σν·offset over the
  // endpoints read through an alias with one, a φ̂ across a face with a dipole)
  // (reservoir: a channel's endpoints on a terminal's applied level, a source's voltage: [[terminal, ν]])
  // (a driven channel's affinity isn't held to the chemical gauge: its work is the driver's, a
  // source's depending on where its other end is, and nothing reads it but the record. It is held
  // to the electrical one where it passes species, which is its charge balance: a pump making net
  // charge would compile, then stall Newton with no word why.
  // A current source is a charge channel onto its terminal's own row, its other end the circuit)
  const affinityOf = (c, where) => input({ terms: c.nu.map(([k, v]) => [k, -v]), constant: c.affinityConstant ?? 0, applied: (c.reservoir ?? []).map(([t, v]) => [t, -v]) }, `${where} (its affinity, −Σν·level)`, !c.work, !c.work || c.carries === 'species');

  // --- channels and stores, with their slope offsets
  let slopeCount = 0;
  // Only readouts keep a switched-off path, in definition order. It has no rate index or stencil.
  let readChannels;
  const channels = [], stores = [], holds = [], ties = [], closures = [];
  const rowOwner = new Map(); // algebraic or neutrality row → its owner's description
  const claim = (s, who) => {
    need(rowKind[s] === 'algebraic', () => `${who}: the row of ${keys[s]} is a physical ${rowKind[s]} row; only a slot's own row can be written`);
    need(!rowOwner.has(s), () => `${who}: the row of ${keys[s]} is already written by ${rowOwner.get(s)}`);
    rowOwner.set(s, who);
  };
  const stoichiometry = []; // per species channel, its net change of each species (for the chemical gauge)
  const groups = new Map(); // group name → record id
  const slotChannel = new Map(); // slot key → the one channel whose rate it is
  for (const rec of records) {
    const declared = new Set(rec.unknowns.map((u) => u.key));
    for (const c of rec.channels) {
      const where = `${rec.id} › ${c.id}`;
      need(c.carries === 'species' || c.carries === 'charge' || c.carries === 'state', () => `${where}: carries must be 'species', 'charge' or 'state' (a gate's)`);
      need(Array.isArray(c.nu) && c.nu.length > 0, () => `${where}: no endpoints`);
      need(c.terminal === undefined, () => `${where}: a channel exchanges with a terminal through a held level (an endpoint on the key a hold names); the terminal's charge is derived from the gauge weights, never declared`);
      const onTerminal = c.nu.some(([k]) => unknowns.get(k)?.kind === 'V');
      need(!onTerminal || (c.carries === 'charge' && c.nu.every(([k]) => unknowns.get(k)?.kind === 'V')), () => `${where}: a channel into a terminal's row (a source, a series resistance) carries charge, and all its endpoints are terminal voltages`);
      const want = onTerminal ? 'terminal' : c.carries === 'species' ? 'balance' : c.carries === 'state' ? 'state' : 'gauss';
      for (const [t] of c.reservoir ?? []) need(terminalV.has(t), () => `${where}: its reservoir is terminal ${t}'s applied level, which only a current- or resistance-driven terminal has`);
      // (scale: the cross-section where a per-area rate acts, its scatter's weight, never its affinity's)
      const scale = c.scale ?? 1;
      need(Number.isFinite(scale) && scale > 0, () => `${where}: scale (the cross-section its rate acts through) must be a positive number, got ${scale}`);
      need(scale === 1 || (c.law && c.slot === undefined), () => `${where}: only a rate law's channel takes a scale (a slot's rate is its own total)`);
      const ends = c.nu.map(([k, v]) => {
        need(unknowns.has(k), () => `${where}: no unknown ${k}`);
        need(isLevel(k), () => `${where}: endpoint ${k} is not a level (η, φ̂, a terminal's V or a state)`);
        const r = rowOf(k, want, where);
        need(extKind(r) === want, () => `${where}: endpoint ${k} is not a ${want} row`);
        need(Number.isFinite(v) && v !== 0, () => `${where}: endpoint ${k} has ν ${v}`);
        return [r, v * scale, v];
      });
      need(new Set(ends.map(([r]) => r)).size === ends.length, () => `${where}: an endpoint appears twice`);
      need(c.slot !== undefined || c.law, () => `${where}: a channel needs a rate, a slot or a law`);
      let rateSlot = -1;
      if (c.slot !== undefined) {
        need(declared.has(c.slot) && !held.has(c.slot), () => `${where}: its slot ${c.slot} must be one of ${rec.id}'s own unknowns`);
        rateSlot = slotOf.get(c.slot);
        need(!slotChannel.has(c.slot), () => `${where}: its slot ${c.slot} is already ${slotChannel.get(c.slot)}'s rate: a slot is one channel's (a process moving two species together is one channel with ν over both, or a coupled group)`);
        slotChannel.set(c.slot, `${rec.id} › ${c.id}`);
      }
      // passive, derived: a species channel is passive unless it names what does its work
      need(c.passive !== false || c.work, () => `${where}: passive: false needs what does its work (work: { by: 'drive' | 'light' | 'pump', name }); a bare passive: false is refused`);
      if (c.work !== undefined) {
        need(c.carries === 'species' || onTerminal, () => `${where}: only a species channel does work, or a source into a terminal (a charge channel between Gauss rows stores it)`);
        need(WORK.has(c.work?.by) && typeof c.work.name === 'string' && c.work.name.length > 0, () => `${where}: work must be { by: 'drive' | 'light' | 'pump' | 'flow' | 'pressure', name }`);
      }
      if (c.group !== undefined) {
        need(typeof c.group === 'string' && c.carries === 'species' && c.law, () => `${where}: a coupled group is of species channels with laws`);
        // (a group is one process, so one record's: its rates are evaluated and checked together)
        need(!groups.has(c.group) || groups.get(c.group) === rec.id, () => `${where}: its group spans records (${groups.get(c.group)} and ${rec.id})`);
        groups.set(c.group, rec.id);
      }
      const A = affinityOf(c, where);
      let compiled = null, aff = null;
      if (c.law) {
        const inputs = (c.inputs ?? []).map((a, k) => input(a, `${where} input ${k}`));
        need(c.law.arity < 0 ? inputs.length > 0 : inputs.length === c.law.arity, () => `${where}: law ${c.law.name} takes ${c.law.arity} inputs, got ${inputs.length}`);
        compiled = { law: c.law, params: Float64Array.from(c.params ?? []), inputs, offset: slopeCount };
        if (!c.off) slopeCount += inputs.length;
        if (rateSlot >= 0) claim(rateSlot, `${where} (its rate law)`);
        const declaredAff = c.affinity ?? c.law.affinity;
        need(c.carries !== 'species' || declaredAff || c.work || c.secondLaw === 'modulating', () => `${where}: a passive species channel's law names its affinity input (law.affinity or the channel's affinity: { input, sign })`);
        if (declaredAff) {
          const k = declaredAff.input < 0 ? inputs.length + declaredAff.input : declaredAff.input, sign = declaredAff.sign;
          need(Number.isInteger(k) && k >= 0 && k < inputs.length && (sign === 1 || sign === -1), () => `${where}: affinity { input: ${declaredAff.input}, sign: ${sign} } names no input`);
          // (a charge channel's drop may carry its gap's dipole, a constant: a capacitive face's
          // displacement C·(φ_L − φ_R + dipole), as a tie's conjugacy allows it)
          const why = differ(inputs[k], A, sign, c.carries === 'charge');
          need(!why, () => `${where}: its law's affinity input ${k} isn't ${sign < 0 ? '−' : ''}(−Σν·level) over its own endpoints (${why}): a rate reading another level than the one it moves (a reservoir's, a step) breaks the second law`);
          aff = { input: k, sign };
        }
        // (a state in a rate: its own gate's relaxation, or a prefactor beside a named affinity)
        if (c.secondLaw !== 'modulating') inputs.forEach((x, k) => need(!readsState(x) || (aff && k !== aff.input && (c.secondLaw === 'dissipative' || c.secondLaw === 'driven')), () => (stateRule(where, aff && k === aff.input ? `its affinity input ${k}` : `input ${k} of a ${c.secondLaw} channel${aff ? '' : ' with no named affinity'}`))));
      }
      const join = rateSlot >= 0 && !c.law && !c.work ? 'equilibrium' : 'rate';
      need(c.join === undefined || c.join === join, () => `${where}: join '${c.join}' contradicts its rate (${join === 'equilibrium' ? 'a multiplier slot with no law is an ideal link' : 'a constitutive law is a rate'})`);
      // its second-law kind, declared and checked against what it is
      const second = c.secondLaw;
      need(SECOND_LAW.has(second), () => `${where}: declares no second-law kind (secondLaw: one of ${[...SECOND_LAW].join(', ')}), got ${JSON.stringify(second)}`);
      need((second === 'tie') === (join === 'equilibrium'), () => (second === 'tie'
        ? `${where}: a tie is an ideal link, a slot with no law whose row is its tie (this one ${c.law ? 'has a law' : 'has no slot'})`
        : `${where}: a slot with no law is an ideal link, so its second-law kind is 'tie', not '${second}'`));
      need((second === 'driven') === !!c.work, () => (second === 'driven'
        ? `${where}: a driven channel names what does its work (work: { by, name }); a passive channel is 'dissipative'`
        : `${where}: a channel that names what does its work (${c.work?.by}) is 'driven' (by a declared reservoir), not '${second}'`));
      if (second === 'modulating') need(c.carries === 'state' && c.law, () => `${where}: a modulating channel is a state's channel (a gate's) with a law`);
      if (second === 'dissipative') need(c.law && (c.carries === 'species' || onTerminal), () => `${where}: a dissipative channel is a species channel with a law, or a series resistance into a terminal`);
      if (second === 'store') need(c.carries === 'charge' && c.law && !onTerminal, () => `${where}: a 'store' channel is a charge channel with a law between Gauss rows (a displacement: the field's energy); a species store is a store, not a channel`);
      if (c.carries === 'charge' && c.law && !onTerminal) need(second === 'store', () => `${where}: a charge channel with a law stores the field's energy: its second-law kind is 'store', not '${second}'`);
      let bounds = null;
      if (second === 'modulating') {
        need(c.affinity === undefined && !c.law.affinity, () => `${where}: a modulating channel (a gate) has no affinity: it relaxes a state within its bounds, and moves nothing downhill`);
        need(c.nu.length === 1, () => `${where}: a modulating channel relaxes one state (one endpoint), got ${c.nu.length}`);
        need(Array.isArray(c.bounds) && c.bounds.length === 2 && c.bounds.every(Number.isFinite) && c.bounds[0] < c.bounds[1], () => `${where}: a modulating channel's bounds are [lo, hi] on its state's level, lo < hi`);
        bounds = [c.bounds[0], c.bounds[1]];
      } else need(c.bounds === undefined, () => `${where}: bounds are a modulating channel's`);
      if (c.carries === 'species') {
        const net = new Map();
        for (const [k, v] of c.nu) { const i = unknowns.get(k).species; net.set(i, (net.get(i) ?? 0) + v); }
        stoichiometry.push(net);
      }
      const solved = ends.filter(([r]) => r < n), back = ends.filter(([r]) => r >= n);
      const rows = new Int32Array(solved.length), nus = new Float64Array(solved.length), stoich = new Float64Array(solved.length);
      for (let q = 0; q < solved.length; q++) { rows[q] = solved[q][0]; nus[q] = solved[q][1]; stoich[q] = solved[q][2]; }
      const channel = {
        id: c.id, record: rec.id, carries: c.carries, join, secondLaw: second, bounds, passive: c.carries === 'species' && !c.work, work: c.work ?? null, isotherm: c.isotherm ?? null,
        group: c.group ?? null, fixed: c.fixed ?? null, generation: c.generation === true, lamp: lampOf(rec.id),
        rows, nu: nus,
        readback: back.map(([r, v, v0]) => ({ h: r - n, nu: v, stoich: v0 })), ends: ends.map(([r, v, v0]) => ({ row: r, nu: v, stoich: v0 })),
        // (its declared stoichiometry, unscaled and so integer where declared so: facts.js's conserved
        // combinations; nu is it times scale, what it scatters)
        stoich,
        slot: rateSlot, A, affinity: aff, scale, support: c.support ?? [], ...(compiled ?? { law: null }), index: c.off ? -1 : channels.length,
      };
      if (c.off) {
        need(second === 'dissipative' && c.carries === 'species' && rateSlot < 0, () => `${where}: only a dissipative species rate with no slot can be switched off`);
        channel.off = true;
        readChannels ??= channels.slice();
      } else channels.push(channel);
      readChannels?.push(channel);
    }
    for (const st of rec.stores) {
      const where = `${rec.id} › ${st.id}`;
      need(st.of === 'species' || st.of === 'charge' || st.of === 'state', () => `${where}: of must be 'species', 'charge' or 'state' (a gate's fraction)`);
      need(st.charge === undefined && st.species === undefined, () => `${where}: a store's charge and species are derived from its row's unknown (z is declared once, as the level's gauge weight), never declared`);
      let row = -1, charge = 1, sp = -1;
      if (st.of === 'species') {
        need(typeof st.row === 'string' && unknowns.get(st.row)?.kind === 'level', () => `${where}: a species store names its level's balance row (row)`);
        row = rowOf(st.row, 'balance', where);
        charge = unknowns.get(st.row).gauge;
        sp = unknowns.get(st.row).species;
      } else if (st.of === 'state') {
        // a state's own amount (a gate's fraction): on its row, no charge, no Gauss box
        need(typeof st.row === 'string' && unknowns.get(st.row)?.kind === 'state', () => `${where}: a state store names its state's row (row)`);
        need(st.gauss === undefined, () => `${where}: a state holds no charge (no gauss)`);
        row = rowOf(st.row, 'state', where);
        charge = 0;
      } else need(st.row === undefined, () => `${where}: an amount of charge sits in a Gauss row, not a balance`);
      let gauss = -1;
      if (st.gauss !== undefined) {
        need(unknowns.get(st.gauss)?.kind === 'phi', () => `${where}: its box ${st.gauss} is not a Gauss row`);
        gauss = rowOf(st.gauss, 'gauss', where);
      }
      // the charge it books is the charge it reads: a species store's input reads its box's φ̂, and
      // no other, with −z times its own level's weight (the Maxwell relation between the amount's
      // φ̂-dependence and the charge in Gauss); one of charge z ≠ 0 names that box
      if (st.of === 'species') {
        const raw = (st.inputs ?? [])[0] ?? {}, w = new Map(raw.terms ?? []);
        const phis = (raw.terms ?? []).filter(([k]) => unknowns.get(k)?.kind === 'phi');
        need(charge === 0 || st.gauss !== undefined, () => `${where}: a species of charge ${charge} books it in a Gauss row (gauss): none named`);
        need(phis.every(([k]) => k === st.gauss), () => `${where}: its input reads ${phis.map(([k]) => k).join(', ')}, not its own box's φ̂ (${st.gauss ?? 'none'})`);
        const wEta = w.get(st.row) ?? 0, wPhi = st.gauss === undefined ? 0 : (w.get(st.gauss) ?? 0);
        need(raw.activities === undefined && Math.abs(wPhi + charge * wEta) <= 1e-12 * Math.abs(charge * wEta), () => `${where}: its input reads φ̂ with weight ${wPhi}, not −z (${-charge}) times its level's (${wEta}): the charge it books is not the charge its amount answers to`);
      }
      let terminal = -1;
      if (st.terminal !== undefined) {
        need(st.of === 'charge' && terminalIndex.has(st.terminal), () => `${where}: a terminal's store is an amount of charge, at a terminal of the device`);
        terminal = terminalIndex.get(st.terminal);
      }
      // a store reading a terminal's voltage is that terminal's charge (a plate), named
      const reads = [...(st.inputs ?? []).reduce((set, a) => drivenBy(a, set), new Set())];
      if (st.of === 'charge') need(reads.every((t) => t === st.terminal), () => `${where}: its amount reads ${reads.join(', ')}'s voltage, but it names ${st.terminal === undefined ? 'no terminal' : `terminal ${st.terminal}`}: a plate's charge is the terminal's whose voltage it reads`);
      const inputs = st.inputs.map((a, k) => input(a, `${where} input ${k}`));
      // (a state's store reads its own fraction, and no store reads another state)
      inputs.forEach((x, k) => need(!x.form.slots.some((q) => kind[q] === 'state' && !(st.of === 'state' && keys[q] === st.row)), () => (stateRule(where, `a ${st.of} store's input ${k}`))));
      need(st.law.arity < 0 ? inputs.length > 0 : inputs.length === st.law.arity, () => `${where}: law ${st.law.name} takes ${st.law.arity < 0 ? 'one or more' : st.law.arity} inputs, got ${inputs.length}`);
      // (its own level's weight in its input, before a hold substitutes the level: the probes'
      // ∂n/∂η where the level is the drive's)
      const etaWeight = st.of === 'species' ? (new Map(st.inputs?.[0]?.terms ?? []).get(st.row) ?? 0) : 0;
      // (whether it books its charge at another node than its level's, as the records declared it
      // before a shared tie merged two edges' unknowns: compile's straddling, a conductor's surface
      // charge, its carrier at the metal's edge and its charge in the electrolyte edge's Gauss row)
      const straddles = straddling.has(st.id);
      stores.push({
        id: st.id, record: rec.id, of: st.of, species: sp, row, gauss, charge, box: st.box, terminal, etaWeight, straddles, isotherm: st.isotherm ?? null, statistic: st.statistic ?? null,
        measure: st.measure, law: st.law, params: Float64Array.from(st.params), inputs, seed: st.seed ?? NaN,
        offset: slopeCount, index: stores.length,
      });
      slopeCount += inputs.length;
    }
    for (const t of rec.ties) {
      const where = `${rec.id} › tie on ${t.slot}`;
      need(declared.has(t.slot) && slotOf.has(t.slot), () => `${where}: a tie's slot must be one of ${rec.id}'s own unknowns`);
      const s = slotOf.get(t.slot);
      claim(s, where);
      need(t.inputs?.length === 1, () => `${where}: a tie has one input`);
      const tieInput = input(t.inputs[0], where);
      need(!readsState(tieInput), stateRule(where, 'a tie'));
      ties.push({ slot: s, record: rec.id, input: tieInput });
    }
    for (const cl of rec.closures ?? []) {
      const where = `${rec.id} › closure on ${cl.slot}`;
      need(declared.has(cl.slot) && slotOf.has(cl.slot), () => `${where}: a closure's slot must be one of ${rec.id}'s own unknowns`);
      const s = slotOf.get(cl.slot);
      need(kind[s] === 'velocity' || kind[s] === 'compression' || kind[s] === 'pressure', () => `${where}: its slot is a velocity, a compression or a pressure (the unknown its row finds), not a ${kind[s]}`);
      need(Array.isArray(cl.stores) && cl.stores.length > 0, () => `${where}: a closure sums a box's stores`);
      const list = cl.stores.map(([id, w]) => {
        const st = stores.find((x) => x.id === id);
        need(st && st.of === 'species', () => `${where}: ${id} is no species store of this record`);
        need(Number.isFinite(w), () => `${where}: ${id}'s weight ${w}`);
        return { store: st, w };
      });
      need(new Set(list.map((x) => x.store.box)).size === 1, () => `${where}: its stores are one box's`);
      need(Number.isFinite(cl.constant), () => `${where}: a nonfinite constant`);
      const terms = (cl.terms ?? []).map(([k, w]) => {
        need(slotOf.has(k) && (kind[slotOf.get(k)] === 'compression' || kind[slotOf.get(k)] === 'pressure') && Number.isFinite(w), () => `${where}: a term is a compression or a pressure with a finite weight, got ${k} (${w})`);
        return [slotOf.get(k), w];
      });
      // (free: null, a relation: a row that sets its slot, a liquid's closure's pressure, not a species'
      // amount; the start and the projection leave it to Newton)
      const free = cl.free === null ? null : list.find(({ store }) => store.id === cl.free);
      need(cl.free === null ? kind[s] === 'pressure' : free && free.w !== 0 && free.store.row >= 0 && free.store.row < n, () => (cl.free === null ? `${where}: a relation (free: null) sets a pressure` : `${where}: free (${cl.free}) names one of its stores, of a solved level, that takes room`));
      claim(s, where);
      need(cl.flow === undefined || (cl.flow === true && free), () => `${where}: flow is true or absent, and only on a closure with a free species`);
      closures.push({ slot: s, record: rec.id, stores: list, constant: cl.constant, terms, free: free ? free.store.row : -1, flow: cl.flow === true });
    }
  }
  for (const h of holdList) {
    const rb = readbackOf.get(h.key);
    if (h.neutral) {
      const s = slotOf.get(h.key), who = `${h.record} › neutral hold on ${h.key}`;
      need(!rowOwner.has(s), () => `${who}: the row of ${h.key} is already written by ${rowOwner.get(s)}`);
      rowOwner.set(s, who);
      holds.push({ key: h.key, record: h.record, terminal: rb.terminal, neutral: true, slot: s, box: rb.index, readback: rb.index - n });
    } else {
      const level = input(h.level, `${h.record} › hold on ${h.key}`, false);
      need(!readsState(level), () => (stateRule(`${h.record} › hold on ${h.key}`, 'its level')));
      holds.push({ key: h.key, record: h.record, terminal: rb.terminal, neutral: false, level, readback: rb.index - n, node: rb.node, kind: unknowns.get(h.key).kind });
    }
  }
  for (let s = 0; s < n; s++) {
    if (rowKind[s] === 'algebraic') need(rowOwner.has(s), () => `${owner.get(keys[s])}: nothing writes an equation for ${keys[s]} (a tie or a rate law)`);
  }

  // --- conjugacy: a tie on a multiplier channel's slot is that channel's affinity
  const bySlot = new Map(channels.filter((c) => c.slot >= 0 && !c.law).map((c) => [c.slot, c]));
  for (const t of ties) {
    const c = bySlot.get(t.slot);
    // (a link between two held boxes ties two drive values: the ledger refuses it, by name)
    if (!c || (!c.A.form.slots.length && !t.input.form.slots.length)) continue;
    const why = conjugacy(t, c);
    need(!why, () => `${t.record} › tie on ${keys[t.slot]}: its row isn't ${c.id}'s affinity −Σν·level up to a factor (${why}): an ideal link passes any flux, so the second law needs its affinity held at zero`);
  }

  // --- faces: each face record's typed list of its unknowns, resolved: each entry's slot (a solved
  // unknown of the kind it says, in the face's block: the interface block L ∪ face ∪ R once ties
  // share, the face's own block with multipliers) and what its row stores (derived: the species
  // stores whose balance it is, for a level; the charges in its Gauss row, for φ̂; nothing, for a
  // multiplier). Only this list says what a face is to anything downstream.
  const faces = [];
  for (const rec of records) {
    if (rec.face === undefined) continue;
    const fc = rec.face, where = `${rec.id} (face ${fc.name})`;
    need(Number.isInteger(fc.index) && typeof fc.name === 'string' && typeof fc.block === 'string' && Array.isArray(fc.unknowns), () => `${where}: a face says its index, name, block and unknowns`);
    need(blockIndex.has(fc.block), () => `${where}: its block ${fc.block} is not in the block order`);
    const planeNames = new Set((fc.planes ?? []).map((p) => p.name));
    const list = fc.unknowns.map((e) => {
      const at = `${where} › ${e.key}`;
      need(SECOND_LAW.has(e.secondLaw), () => `${at}: its second-law kind must be one of ${[...SECOND_LAW].join(', ')}, got ${JSON.stringify(e.secondLaw)}`);
      need(FACE_KINDS.has(e.kind), () => `${at}: a face's unknown is one of ${[...FACE_KINDS].join(', ')}, got ${JSON.stringify(e.kind)}`);
      need(e.tie === 'multiplier' || e.tie === 'shared' || e.tie === undefined, () => `${at}: tie is 'multiplier' or 'shared'`);
      // (on a face of no planes, a Donnan face's, an entry sits on the face as a whole: planes [])
      need(Array.isArray(e.planes) && (planeNames.size === 0 ? e.planes.length === 0 : e.planes.length > 0 && e.planes.every((p) => planeNames.has(p))), () => `${at}: names planes ${JSON.stringify(e.planes)}, not this face's (${[...planeNames].join(', ') || 'none: a Donnan face\'s entries name none'})`);
      need(slotOf.has(e.key), () => `${at}: not a solved unknown`);
      const slot = slotOf.get(e.key);
      need(kind[slot] === e.kind, () => `${at}: listed as a ${e.kind}, but it is a ${kind[slot]}`);
      const inBlock = blockOrder[kept[block[slot]]];
      need(inBlock === fc.block, () => `${at}: sits in block ${inBlock}, outside the face's ${fc.block}`);
      const booked = e.kind === 'level' || e.kind === 'state' ? stores.filter((st) => st.row === slot) : e.kind === 'phi' ? stores.filter((st) => st.gauss === slot) : [];
      return { ...e, slot, stores: booked.length ? { of: e.kind === 'level' ? 'species' : e.kind === 'state' ? 'state' : 'charge', ids: booked.map((st) => st.id) } : null };
    });
    faces.push({ index: fc.index, name: fc.name, structure: fc.structure, planes: fc.planes, gaps: fc.gaps, block: fc.block, record: rec.id, unknowns: list });
  }
  faces.sort((a, b) => a.index - b.index);

  // --- the chemical gauge, statically: each input's reference weights in the span of the reactions
  {
    // (by a loop: spread into Math.max, every unknown an argument, a 9-ion junction's 2000 cells
    // overflowed the stack and compile threw a RangeError; C1's ported junction test)
    let nSpecies = 0;
    for (const u of unknowns.values()) nSpecies = Math.max(nSpecies, (u.chem ?? -1) + 1);
    for (const { chemWeight } of compiledInputs) for (const i of chemWeight.keys()) nSpecies = Math.max(nSpecies, i + 1);
    const S = Array.from({ length: nSpecies }, (_, i) => stoichiometry.map((net) => net.get(i) ?? 0));
    const integer = S.every((row) => row.every(Number.isInteger));
    if (checkGauge && integer && nSpecies > 0) {
      const free = leftNullSpace(S.length && S[0].length ? S : S.map(() => [0])); // λ ⊥ every reaction
      for (const { chemWeight, where } of compiledInputs) {
        // (its weights in arrays, once, in the map's order)
        const ii = Int32Array.from(chemWeight.keys()), ww = Float64Array.from(chemWeight.values());
        for (const lambda of free) {
          let moved = 0, size = 0;
          for (let q = 0; q < ii.length; q++) { const i = ii[q], w = ww[q]; moved += lambda[i] * w; size += Math.abs(lambda[i] * w); }
          // (its message built only where it fails: built at every input and λ, a fifth of a compile)
          if (!(Math.abs(moved) <= 1e-12 * size)) need(false, () => `${where}: not invariant under a reference shift (species weights ${[...chemWeight].map(([i, w]) => `${i}: ${w}`).join(', ')}): an input reading a level without its μ° (name it in refs)`);
        }
      }
    }
  }

  // --- the operator's stencils, from the compiled terms (rule 3)
  // Each family is a list of { scatter, form } with a source and multiplier per entry. An input
  // that reads a terminal's voltage (a held level substituted, a plate's V) keeps that part on its
  // stencil as drive (a form over terminal indices: ∂input/∂V̂_t), so ∂/∂V̂ comes from the same
  // terms as ∂/∂x, and a readback can evaluate coef·(form·δx + drive·δV̂) in one compensated sum
  // (the difference of a level and the held level beside it keeps its digits). An input that reads
  // only the drive, no slot, has no place in the operator: its stencil goes into the family's
  // drive-only twin (JV, MV, JrV, MrV, MqV, each { scatter, drive }).
  const J = [], srcJ = [], multJ = [], M = [], srcM = [], multM = [];
  const Jr = [], srcJr = [], multJr = [], Mr = [], srcMr = [], Mq = [], srcMq = [], multMq = [];
  const JV = [], srcJV = [], multJV = [], MV = [], srcMV = [], multMV = [];
  const JrV = [], srcJrV = [], multJrV = [], MrV = [], srcMrV = [], MqV = [], srcMqV = [], multMqV = [];
  const unit = (s) => form([s], [1]);
  const driveOf = (x) => (x.drive?.length ? form(x.drive.map(([t]) => t), x.drive.map(([, w]) => w)) : null);
  // one input's stencil into a family (list, src, mult) or, reading the drive alone, its twin
  const put = (fam, twin, scatter, x, src, mult) => {
    const d = driveOf(x);
    if (x.form.slots.length) {
      fam[0].push(d ? { scatter, form: x.form, drive: d } : { scatter, form: x.form }); fam[1].push(src); fam[2]?.push(mult ?? 1);
    } else if (d) {
      twin[0].push({ scatter, drive: d }); twin[1].push(src); twin[2]?.push(mult ?? 1);
    }
  };
  const fJ = [J, srcJ, multJ], fJV = [JV, srcJV, multJV], fJr = [Jr, srcJr, multJr], fJrV = [JrV, srcJrV, multJrV];
  const fM = [M, srcM, multM], fMV = [MV, srcMV, multMV], fMr = [Mr, srcMr], fMrV = [MrV, srcMrV], fMq = [Mq, srcMq, multMq], fMqV = [MqV, srcMqV, multMqV];
  // a scatter over extended rows, split into the solved part and the readback part
  // (each part's typed arrays filled directly, checked as form() checks a list: the same form)
  const part = (pairs, back) => {
    let m = 0;
    for (const [r] of pairs) if ((r >= n) === back) m++;
    if (!m) return null;
    const slots = new Int32Array(m), weights = new Float64Array(m);
    let j = 0;
    for (const [r, w] of pairs) {
      if ((r >= n) !== back) continue;
      const k = back ? r - n : r;
      if (!Number.isInteger(k) || k < 0 || k > 0x7fffffff) throw new RangeError('form: invalid slot');
      slots[j] = k; weights[j++] = w;
    }
    for (let q = 0; q < m; q++) if (!Number.isFinite(weights[q])) throw new RangeError('form: invalid weight');
    return { slots, weights };
  };
  const split = (pairs) => [part(pairs, false), part(pairs, true)];
  const emit = (pairs, x, src, mult) => {
    const [a, b] = split(pairs);
    if (a) put(fJ, fJV, a, x, src, mult);
    if (b) put(fJr, fJrV, b, x, src, mult);
  };
  const slotInput = (s) => ({ form: unit(s), drive: [] });
  for (const c of channels) {
    const pairs = c.ends.map(({ row, nu }) => [row, -nu]); // F = −Σ ν·rate
    if (c.slot >= 0) {
      emit(pairs, slotInput(c.slot), -1, 1);
      if (c.law) {
        put(fJ, fJV, unit(c.slot), slotInput(c.slot), -1, 1);
        c.inputs.forEach((x, k) => put(fJ, fJV, unit(c.slot), x, c.offset + k, -1));
      }
    } else {
      c.inputs.forEach((x, k) => emit(pairs, x, c.offset + k, 1));
    }
  }
  const chargeBox = new Map(); // Gauss row (solved or readback) → stores holding charge there
  for (const st of stores) {
    if (st.gauss >= 0 && st.charge !== 0) {
      if (!chargeBox.has(st.gauss)) chargeBox.set(st.gauss, []);
      chargeBox.get(st.gauss).push(st);
      st.inputs.forEach((x, k) => emit([[st.gauss, -st.charge]], x, st.offset + k, 1));
    }
    if (st.row >= 0) {
      st.inputs.forEach((x, k) => {
        if (st.row < n) put(fM, fMV, unit(st.row), x, st.offset + k); else put(fMr, fMrV, unit(st.row - n), x, st.offset + k);
      });
    }
    if (st.terminal >= 0) st.inputs.forEach((x, k) => put(fMq, fMqV, unit(st.terminal), x, st.offset + k, st.charge));
  }
  for (const t of ties) put(fJ, fJV, unit(t.slot), t.input, -1, 1);
  for (const cl of closures) {
    for (const { store: st, w } of cl.stores) st.inputs.forEach((x, k) => put(fJ, fJV, form([cl.slot], [w]), x, st.offset + k, 1));
    for (const [t, w] of cl.terms) put(fJ, fJV, unit(cl.slot), { form: form([t], [w]), drive: [] }, -1, 1);
  }
  for (const h of holds) {
    if (!h.neutral) continue;
    for (const st of chargeBox.get(h.box) ?? []) {
      st.inputs.forEach((x, k) => put(fJ, fJV, form([h.slot], [st.charge]), x, st.offset + k, 1));
    }
  }
  // a terminal's charge: its boxes' Gauss readbacks too
  const chargeReadbacks = readbacks.filter((rb) => rb.kind === 'charge');
  const toCharge = (list, src, mult, slotted) => list.forEach((j, q) => {
    for (let k = 0; k < j.scatter.slots.length; k++) {
      const rb = readbacks[j.scatter.slots[k]];
      if (rb.kind !== 'charge') continue;
      const w = mult[q] * j.scatter.weights[k];
      if (slotted) { Mq.push(j.drive ? { scatter: unit(rb.terminal), form: j.form, drive: j.drive } : { scatter: unit(rb.terminal), form: j.form }); srcMq.push(src[q]); multMq.push(w); }
      else { MqV.push({ scatter: unit(rb.terminal), drive: j.drive }); srcMqV.push(src[q]); multMqV.push(w); }
    }
  });
  toCharge(Jr, srcJr, multJr, true);
  toCharge(JrV, srcJrV, multJrV, false);
  // a terminal's row, where its voltage is an unknown: Σ over its held boxes' supplies, each with
  // its gauge weight (the current into the device, per F), less its source; its storage, the
  // supplies' storage likewise and the terminal's charge Q (I/F = Σ z·(R + dSR/dt) + dQ/dt). Each
  // readback stencil is copied onto the row, so the row's J and M are the same terms' derivatives.
  const supplyWeight = (rbIndex) => { const rb = readbacks[rbIndex]; return rb.kind === 'supply' && terminalSlot[rb.terminal] >= 0 ? [terminalSlot[rb.terminal], rb.gauge] : null; };
  const onto = (list, src, mult, fam, weigh) => list.forEach((j, q) => {
    const rows = new Map();
    j.scatter.slots.forEach((r, k) => { const at = weigh(r); if (at) rows.set(at[0], (rows.get(at[0]) ?? 0) + at[1] * j.scatter.weights[k]); });
    for (const [ts, w] of rows) {
      if (w === 0) continue;
      const scatter = form([ts], [w]);
      fam[0].push(j.form ? (j.drive ? { scatter, form: j.form, drive: j.drive } : { scatter, form: j.form }) : { scatter, drive: j.drive });
      fam[1].push(src[q]); fam[2].push(mult ? mult[q] : 1);
    }
  });
  // A record may also fold solved rows into a terminal's row (terminalRows: { terminal, rows: [[key,
  // w]] }): a conductor behind its contact, whose nodes store nothing but at its face, adds its
  // carrier's balance rows weighted by z, exact at a solution (they are zero there), and its ohmic
  // fluxes cancel in the sum term by term: the row then reads the current at the face, where it's
  // resolved, not through a conductance 1e8 times the face's own terms (which cancelled to working
  // precision there: the Fe³⁺/Fe²⁺ cell at a held I = 0 was singular).
  const folded = new Map(), foldJ = []; // solved row → [terminal slot, w]; the J copies it made
  const foldOf = terminals.map(() => []), foldEnd = terminals.map(() => null); // (a conductor's far end with no contact on it: [its row, w], not folded)
  for (const rec of records) {
    if (!rec.terminalRows) continue;
    const { terminal, rows, end } = rec.terminalRows, t = terminalIndex.get(terminal), where = `${rec.id} › terminalRows`;
    need(t !== undefined && terminalSlot[t] >= 0, () => `${where}: terminal ${terminal} has no row of its own (held at a voltage)`);
    for (const [k, w] of rows) {
      need(slotOf.has(k) && rowKind[slotOf.get(k)] === 'balance', () => `${where}: ${k} is not a solved balance row`);
      need(!folded.has(slotOf.get(k)), () => `${where}: ${k} is folded twice`);
      need(Number.isFinite(w) && w !== 0, () => `${where}: ${k}'s weight ${w}`);
      folded.set(slotOf.get(k), [terminalSlot[t], w]);
      foldOf[t].push([slotOf.get(k), w]);
    }
    if (end) foldEnd[t] = [slotOf.get(end[0]), end[1]];
  }
  if (terminalSlot.some((s) => s >= 0)) {
    const toTerminal = (t) => (terminalSlot[t] >= 0 ? [terminalSlot[t], 1] : null);
    const foldWeight = (r) => folded.get(r) ?? null;
    if (folded.size) {
      const j0 = J.length;
      onto(J, srcJ, multJ, fJ, foldWeight);
      for (let j = j0; j < J.length; j++) foldJ.push(j); // (marked: the start's projection unfolds the row)
      onto(JV, srcJV, multJV, fJV, foldWeight); onto(M, srcM, multM, fM, foldWeight); onto(MV, srcMV, multMV, fMV, foldWeight);
    }
    onto(Jr, srcJr, multJr, fJ, supplyWeight); onto(JrV, srcJrV, multJrV, fJV, supplyWeight);
    onto(Mr, srcMr, null, fM, supplyWeight); onto(MrV, srcMrV, null, fMV, supplyWeight);
    onto(Mq, srcMq, multMq, fM, toTerminal); onto(MqV, srcMqV, multMqV, fMV, toTerminal);
  }
  // each stencil's weight on the potentials (φ̂, η), the RT-unit columns: a row's sensitivity
  // rowJ (assemble.js) is in its own units per RT, so a flux slot's coefficient 1 isn't in it
  const isPotential = (s) => kind[s] === 'phi' || kind[s] === 'level' || kind[s] === 'V';
  const potentialWeight = (list) => {
    const out = new Float64Array(list.length);
    for (let q = 0; q < list.length; q++) {
      const { slots, weights } = list[q].form;
      let t = 0;
      for (let k = 0; k < weights.length; k++) t = t + (isPotential(slots[k]) ? Math.abs(weights[k]) : 0);
      out[q] = t;
    }
    return out;
  };

  // a terminal's voltage that a stencil reads, or that writes, beyond its block's neighbours (a law
  // reading the applied voltage at every node): compiled again as a global unknown, the operator's
  // border, so the blocks stay tridiagonal (every plan's border adds L.border)
  if (terminalSlot.some((s) => s >= 0 && block[s] >= 0)) {
    const far = new Set();
    const look = (list) => list.forEach((st) => {
      if (!st.form) return;
      const rows = Array.from(st.scatter.slots);
      for (const s of st.form.slots) {
        if (kind[s] !== 'V' || block[s] < 0) continue;
        if (rows.some((r) => block[r] >= 0 && Math.abs(block[r] - block[s]) > 1)) far.add(keys[s]);
      }
      for (const r of rows) if (kind[r] === 'V' && block[r] >= 0 && Array.from(st.form.slots).some((s) => block[s] >= 0 && Math.abs(block[s] - block[r]) > 1)) far.add(keys[r]);
    });
    look(J); look(M);
    if (far.size) return layout(records, blockOrder, terminals, { checkGauge, global: new Set([...global, ...far]), straddling, lights });
  }
  return {
    n, nRows, sizes, keys, slotOf, kind, rowKind, gauge, chem, species, node, block, blockOrder: kept.map((k) => blockOrder[k]), terminals, lights, drives: terminals.length + lights.length, border: n - sizes.reduce((a, b) => a + b, 0),
    channels, readChannels: readChannels ?? channels, stores, holds, ties, closures, faces, readbacks, chargeReadbacks, terminalSlot, terminalFold: foldOf, terminalEnd: foldEnd, held: new Set(held.keys()), chargeBox, slopeCount,
    arity: Math.max(channels.reduce((m, c) => Math.max(m, c.inputs?.length ?? 0), 1), stores.reduce((m, st) => Math.max(m, st.inputs.length), 1)),
    stencils: {
      J, srcJ: Int32Array.from(srcJ), multJ: Float64Array.from(multJ), normJ: potentialWeight(J), foldJ: Int32Array.from(foldJ), M, srcM: Int32Array.from(srcM), multM: Float64Array.from(multM),
      Jr, srcJr: Int32Array.from(srcJr), multJr: Float64Array.from(multJr), normJr: potentialWeight(Jr), Mr, srcMr: Int32Array.from(srcMr),
      Mq, srcMq: Int32Array.from(srcMq), multMq: Float64Array.from(multMq),
      // the drive-only twins (see above), for ∂/∂V̂ with the drive parts the families carry
      JV, srcJV: Int32Array.from(srcJV), multJV: Float64Array.from(multJV), MV, srcMV: Int32Array.from(srcMV), multMV: Float64Array.from(multMV),
      JrV, srcJrV: Int32Array.from(srcJrV), multJrV: Float64Array.from(multJrV), MrV, srcMrV: Int32Array.from(srcMrV),
      MqV, srcMqV: Int32Array.from(srcMqV), multMqV: Float64Array.from(multMqV),
    },
  };
}

// Two compiled inputs as the same affine function, x = sign·y: a reason they differ, or null.
function differ(x, y, sign, constantFree = false) {
  const a = new Map(), b = new Map();
  x.form.slots.forEach((s, k) => a.set(s, x.form.weights[k]));
  y.form.slots.forEach((s, k) => b.set(s, sign * y.form.weights[k]));
  for (const s of new Set([...a.keys(), ...b.keys()])) {
    const p = a.get(s) ?? 0, q = b.get(s) ?? 0;
    if (!(Math.abs(p - q) <= 1e-12 * Math.max(Math.abs(p), Math.abs(q)))) return `slot ${s}: weight ${p} for ${q}`;
  }
  const da = new Map(x.drive), db = new Map(y.drive.map(([t, w]) => [t, sign * w]));
  for (const t of new Set([...da.keys(), ...db.keys()])) {
    const p = da.get(t) ?? 0, q = db.get(t) ?? 0;
    if (!(Math.abs(p - q) <= 1e-12 * Math.max(Math.abs(p), Math.abs(q)))) return `terminal ${t}: weight ${p} for ${q}`;
  }
  if (constantFree) return null;
  const p = x.constant, q = sign * y.constant;
  if (!(Math.abs(p - q) <= 1e-12 * Math.max(1, Math.abs(p), Math.abs(q)))) return `a constant ${p} for ${q}`;
  return null;
}

// x = k·y for one k ≠ 0 (and, where a constant is allowed, x's constant free): a reason, or null.
// a tie's conjugacy with its ideal link: its input is the link's affinity up to a factor (a
// reason, or null; the prober's tie check reads the same)
export const conjugacy = (tie, channel) => proportional(tie.input, channel.A, channel.carries === 'charge');
function proportional(x, y, constantFree) {
  if (x.form.slots.length !== y.form.slots.length || !x.form.slots.length) return 'not the same levels';
  const b = new Map();
  y.form.slots.forEach((s, k) => b.set(s, y.form.weights[k]));
  const k0 = x.form.slots[0];
  if (!b.has(k0)) return 'not the same levels';
  const ratio = x.form.weights[0] / b.get(k0);
  for (let k = 0; k < x.form.slots.length; k++) {
    const q = b.get(x.form.slots[k]);
    if (q === undefined || !(Math.abs(x.form.weights[k] / q - ratio) <= 1e-12 * Math.abs(ratio))) return 'weights not in proportion';
  }
  const scaled = { form: { slots: y.form.slots, weights: y.form.weights.map((w) => w * ratio) }, drive: y.drive.map(([t, w]) => [t, w * ratio]), constant: constantFree ? x.constant : y.constant * ratio };
  return differ(x, scaled, 1);
}

// a row's level: { node, species } of a solved level's row or a held one's readback (readout.js's)
export function levelAt(L, row) {
  if (row < L.n) return L.kind[row] === 'level' && L.species[row] >= 0 ? { node: L.node[row], species: L.species[row] } : null;
  const rb = L.readbacks[row - L.n];
  return rb.kind === 'supply' && rb.species >= 0 ? { node: rb.node, species: rb.species } : null;
}
