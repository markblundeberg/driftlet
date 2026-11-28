// Records → a compiled layout. layout(records, blockOrder, terminals) resolves every key a record
// names, allocates one slot per unknown in geometric block order, pairs each slot with its row
// (a level's row is its species balance, φ̂'s its Gauss row, any other slot's the row its owner
// writes), and compiles each channel, store, hold and tie into indexed inputs. It also emits the
// operator's stencils from the same compiled terms the assembler evaluates, so the matrix, the
// exact action and the residual come from one source.
//
// It refuses, naming the record: a key no record declares, a key declared twice, a ν row that is
// neither a balance nor a Gauss row, a slot nobody writes an equation for or two owners write one
// for, a channel without a rate (a slot or a law), and an input of the wrong arity for its law.
//
// The compiled model holds no evaluation state: rates, amounts and slopes live in a workspace
// (assemble.js), indexed by each channel's and store's `index` and slope `offset`.
//
// Stencil sources: the coefficient of stencil j is mult[j]·slopes[src[j]], or mult[j] where
// src[j] < 0. slopes holds every channel input slope, then every store input slope.
import { form } from './forms.js';

export class CompileError extends Error {
  constructor(message) {
    super(message);
    this.name = 'CompileError';
  }
}
const need = (ok, message) => {
  if (!ok) throw new CompileError(message);
};

export function layout(records, blockOrder, terminals, { checkGauge = true } = {}) {
  // --- slots, in block order
  const unknowns = new Map(), owner = new Map();
  for (const rec of records) {
    for (const u of rec.unknowns) {
      need(!unknowns.has(u.key), `${rec.id}: unknown ${u.key} is already declared by ${owner.get(u.key)}`);
      unknowns.set(u.key, u);
      owner.set(u.key, rec.id);
    }
  }
  const blockIndex = new Map(blockOrder.map((b, k) => [b, k]));
  const byBlock = blockOrder.map(() => []);
  for (const u of unknowns.values()) {
    need(blockIndex.has(u.block), `${owner.get(u.key)}: unknown ${u.key} names block ${u.block}, which the device doesn't have`);
    byBlock[blockIndex.get(u.block)].push(u);
  }
  const sizes = byBlock.map((list) => list.length);
  const keys = byBlock.flat().map((u) => u.key);
  const n = keys.length;
  const slotOf = new Map(keys.map((k, s) => [k, s]));
  const meta = keys.map((k) => unknowns.get(k));
  const kind = meta.map((u) => u.kind);
  const gauge = Float64Array.from(meta, (u) => u.gauge);
  const chem = Int32Array.from(meta, (u) => (u.chem ?? -1));
  const species = Int32Array.from(meta, (u) => (u.species ?? -1));
  const node = Int32Array.from(meta, (u) => (u.node ?? -1));
  const block = new Int32Array(n);
  {
    let s = 0;
    sizes.forEach((m, b) => block.fill(b, s, (s += m)));
  }
  const terminalIndex = new Map(terminals.map((t, k) => [t.name, k]));
  // Row kinds: a level's row is its balance, φ̂'s its Gauss row, every other slot algebraic.
  const rowKind = kind.map((k) => (k === 'level' ? 'balance' : k === 'phi' ? 'gauss' : 'algebraic'));

  const slot = (k, where) => {
    need(slotOf.has(k), `${where}: no unknown ${k}`);
    return slotOf.get(k);
  };
  function input(a, where) {
    const terms = a.terms ?? [];
    const seen = new Set();
    for (const [k] of terms) {
      need(!seen.has(k), `${where}: ${k} appears twice in one input`);
      seen.add(k);
    }
    const f = form(terms.map(([k]) => slot(k, where)), terms.map(([, w]) => w));
    const drive = (a.drive ?? []).map(([t, w]) => {
      need(terminalIndex.has(t), `${where}: no terminal ${t}`);
      return [terminalIndex.get(t), w];
    });
    need(Number.isFinite(a.constant ?? 0), `${where}: a nonfinite constant`);
    // Electrical gauge covariance: under φ̂ + s, η_i + z_i·s, V̂_t + s every input is unchanged.
    let shift = 0, size = 0;
    for (let j = 0; j < f.slots.length; j++) { shift += f.weights[j] * gauge[f.slots[j]]; size += Math.abs(f.weights[j] * gauge[f.slots[j]]); }
    for (const [, w] of drive) { shift += w; size += Math.abs(w); }
    need(!checkGauge || Math.abs(shift) <= 1e-12 * size,
      `${where}: not invariant under the electrical gauge (it moves by ${shift} per unit shift of φ̂, η_i by z_i and the terminals' V/V_T)`);
    return { form: f, constant: a.constant ?? 0, drive };
  }

  // --- channels and stores, with their slope offsets
  let slopeCount = 0;
  const channels = [], stores = [], holds = [], ties = [];
  const rowOwner = new Map(); // algebraic row → its owner's description
  const claim = (s, who) => {
    need(rowKind[s] === 'algebraic', `${who}: the row of ${keys[s]} is a physical ${rowKind[s]} row; only a slot's own row can be written`);
    need(!rowOwner.has(s), `${who}: the row of ${keys[s]} is already written by ${rowOwner.get(s)}`);
    rowOwner.set(s, who);
  };
  for (const rec of records) {
    const declared = new Set(rec.unknowns.map((u) => u.key));
    for (const c of rec.channels) {
      const where = `${rec.id} › ${c.id}`;
      need(c.carries === 'species' || c.carries === 'charge', `${where}: carries must be 'species' or 'charge'`);
      need(Array.isArray(c.nu) && c.nu.length > 0, `${where}: no endpoints`);
      const rows = c.nu.map(([k]) => slot(k, where));
      need(new Set(rows).size === rows.length, `${where}: an endpoint appears twice`);
      rows.forEach((r, j) => {
        const want = c.carries === 'species' ? 'balance' : 'gauss';
        need(rowKind[r] === want, `${where}: endpoint ${c.nu[j][0]} is not a ${want} row`);
        need(Number.isFinite(c.nu[j][1]) && c.nu[j][1] !== 0, `${where}: endpoint ${c.nu[j][0]} has ν ${c.nu[j][1]}`);
      });
      need(c.slot !== undefined || c.law, `${where}: a channel needs a rate, a slot or a law`);
      let rateSlot = -1;
      if (c.slot !== undefined) {
        need(declared.has(c.slot), `${where}: its slot ${c.slot} must be one of ${rec.id}'s own unknowns`);
        rateSlot = slot(c.slot, where);
      }
      let compiled = null;
      if (c.law) {
        const inputs = (c.inputs ?? []).map((a, k) => input(a, `${where} input ${k}`));
        need(c.law.arity < 0 ? inputs.length > 0 : inputs.length === c.law.arity, `${where}: law ${c.law.name} takes ${c.law.arity} inputs, got ${inputs.length}`);
        compiled = { law: c.law, params: Float64Array.from(c.params ?? []), inputs, offset: slopeCount };
        slopeCount += inputs.length;
        if (rateSlot >= 0) claim(rateSlot, `${where} (its rate law)`);
      }
      const terminal = c.terminal ? { index: terminalIndex.get(c.terminal.name), charge: c.terminal.charge ?? 0, displacement: c.terminal.displacement ?? 0 } : null;
      if (c.terminal) need(terminal.index !== undefined, `${where}: no terminal ${c.terminal.name}`);
      // join, derived: a rate that is a multiplier (a slot with no law) is an ideal link, joining
      // its endpoints into one compartment; anything with a law is a rate. A record may say so, not
      // otherwise (the ledger reads it: the cold review's finding 6)
      const join = rateSlot >= 0 && !c.law ? 'equilibrium' : 'rate';
      need(c.join === undefined || c.join === join, `${where}: join '${c.join}' contradicts its rate (${join === 'equilibrium' ? 'a multiplier slot with no law is an ideal link' : 'a constitutive law is a rate'})`);
      channels.push({
        id: c.id, record: rec.id, carries: c.carries, join, passive: !!c.passive,
        rows: Int32Array.from(rows), nu: Float64Array.from(c.nu, ([, v]) => v), slot: rateSlot, terminal,
        support: c.support ?? [], ...(compiled ?? { law: null }), index: channels.length,
      });
    }
    for (const st of rec.stores) {
      const where = `${rec.id} › ${st.id}`;
      const row = st.row === undefined ? -1 : slot(st.row, where);
      const gauss = st.gauss === undefined ? -1 : slot(st.gauss, where);
      if (row >= 0) need(rowKind[row] === 'balance', `${where}: its row ${st.row} is not a balance row`);
      if (gauss >= 0) need(rowKind[gauss] === 'gauss', `${where}: its box ${st.gauss} is not a Gauss row`);
      const inputs = st.inputs.map((a, k) => input(a, `${where} input ${k}`));
      need(inputs.length === st.law.arity, `${where}: law ${st.law.name} takes ${st.law.arity} inputs, got ${inputs.length}`);
      stores.push({
        id: st.id, record: rec.id, of: st.of, species: st.species ?? -1, row, gauss, charge: st.charge ?? 0, box: st.box,
        measure: st.measure, law: st.law, params: Float64Array.from(st.params), inputs, seed: st.seed ?? NaN,
        offset: slopeCount, index: stores.length,
      });
      slopeCount += inputs.length;
    }
    for (const h of rec.holds) {
      const where = `${rec.id} › hold on ${h.slot}`;
      need(declared.has(h.slot), `${where}: a hold's slot must be one of ${rec.id}'s own unknowns`);
      const s = slot(h.slot, where);
      claim(s, where);
      const w = h.what ?? {};
      need(['level', 'phi', 'neutrality'].includes(w.kind), `${where}: what.kind must be level, phi or neutrality`);
      if (w.kind === 'neutrality') need(rowKind[slot(w.box, where)] === 'gauss', `${where}: a neutrality hold names its box's Gauss row (what.box)`);
      need(w.kind === 'neutrality' ? !h.inputs : h.inputs?.length === 1, `${where}: a ${w.kind} hold has ${w.kind === 'neutrality' ? 'no inputs (its row is its box\'s charge)' : 'one input'}`);
      holds.push({ slot: s, record: rec.id, what: w, input: h.inputs ? input(h.inputs[0], where) : null, box: w.kind === 'neutrality' ? slot(w.box, where) : -1 });
    }
    for (const t of rec.ties) {
      const where = `${rec.id} › tie on ${t.slot}`;
      need(declared.has(t.slot), `${where}: a tie's slot must be one of ${rec.id}'s own unknowns`);
      const s = slot(t.slot, where);
      claim(s, where);
      need(t.inputs?.length === 1, `${where}: a tie has one input`);
      ties.push({ slot: s, record: rec.id, what: t.what, input: input(t.inputs[0], where) });
    }
  }
  for (let s = 0; s < n; s++) {
    if (rowKind[s] === 'algebraic') need(rowOwner.has(s), `${owner.get(keys[s])}: nothing writes an equation for ${keys[s]} (a hold, a tie or a rate law)`);
  }

  // --- the operator's stencils, from the compiled terms (rule 3)
  const J = [], srcJ = [], multJ = [], M = [], srcM = [];
  const unit = (s) => form([s], [1]);
  const scatterOf = (c) => form(Array.from(c.rows), Array.from(c.nu, (v) => -v)); // F = −Σ ν·rate
  for (const c of channels) {
    const scatter = scatterOf(c);
    if (c.slot >= 0) {
      J.push({ scatter, form: unit(c.slot) }); srcJ.push(-1); multJ.push(1);
      if (c.law) {
        J.push({ scatter: unit(c.slot), form: unit(c.slot) }); srcJ.push(-1); multJ.push(1);
        c.inputs.forEach((x, k) => { J.push({ scatter: unit(c.slot), form: x.form }); srcJ.push(c.offset + k); multJ.push(-1); });
      }
    } else {
      c.inputs.forEach((x, k) => { J.push({ scatter, form: x.form }); srcJ.push(c.offset + k); multJ.push(1); });
    }
  }
  const chargeBox = new Map(); // Gauss row → stores holding charge there
  for (const st of stores) {
    if (st.gauss >= 0 && st.charge !== 0) {
      if (!chargeBox.has(st.gauss)) chargeBox.set(st.gauss, []);
      chargeBox.get(st.gauss).push(st);
      st.inputs.forEach((x, k) => { J.push({ scatter: form([st.gauss], [-st.charge]), form: x.form }); srcJ.push(st.offset + k); multJ.push(1); });
    }
    if (st.row >= 0) st.inputs.forEach((x, k) => { M.push({ scatter: unit(st.row), form: x.form }); srcM.push(st.offset + k); });
  }
  for (const t of [...holds, ...ties]) {
    if (t.input) { J.push({ scatter: unit(t.slot), form: t.input.form }); srcJ.push(-1); multJ.push(1); continue; }
    for (const st of chargeBox.get(t.box) ?? []) {
      st.inputs.forEach((x, k) => { J.push({ scatter: form([t.slot], [st.charge]), form: x.form }); srcJ.push(st.offset + k); multJ.push(1); });
    }
  }
  for (const j of J) need(j.scatter.slots.length > 0, 'layout: an empty scatter');
  // each stencil's weight on the potentials (φ̂, η), the RT-unit columns: a row's sensitivity
  // rowJ (assemble.js) is in its own units per RT, so a flux slot's coefficient 1 isn't in it
  const isPotential = (s) => kind[s] === 'phi' || kind[s] === 'level';
  const normJ = Float64Array.from(J, (j) => j.form.weights.reduce((t, w, k) => t + (isPotential(j.form.slots[k]) ? Math.abs(w) : 0), 0));

  return {
    n, sizes, keys, slotOf, kind, rowKind, gauge, chem, species, node, block, blockOrder, terminals,
    channels, stores, holds, ties, chargeBox, slopeCount,
    arity: Math.max(1, ...channels.map((c) => c.inputs?.length ?? 0), ...stores.map((st) => st.inputs.length)),
    stencils: { J, srcJ: Int32Array.from(srcJ), multJ: Float64Array.from(multJ), normJ, M, srcM: Int32Array.from(srcM) },
  };
}
