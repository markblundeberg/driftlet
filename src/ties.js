// Face ties, two ways (compile's options.ties; the A0 face design, §4–§5).
//
// 'shared' (the default) is described below; 'multipliers' stays selectable for a release cycle,
// the twin to check it against.
// 'multipliers': each tie is a multiplier slot in the face's own block, its row the
//   tie (η_R − η_L = 0 for an equilibrium link; φ̂_R − φ̂_L − dipole/V_T = 0 for a pinned φ), its
//   channel moving the flux (or D) between the two edge nodes' balance (or Gauss) rows.
// 'grouped': the same records, with node L, the face's own unknowns and node R in one interface
//   block (L ∪ face ∪ R). Nothing else changes; the operator's blocks are fewer and wider.
// 'shared': grouped, and each shareable tie identified (shareTies): R's tied unknown becomes L's
//   (a level as it is; φ̂_R as φ̂_L + dipole/V_T), so every input that read R's reads L's, every
//   endpoint and store on R's row writes L's (the two sides' rows summed into one), and the
//   multiplier, its channel and its tie are gone. The flux, or D, is read back from either side's
//   completed balance (tieReader): at a steady state its channels and Gauss charges, over a step
//   with the step's storage change too (step-equation.js; solution().faces reports both).
//
// shareTies(records, spec) → { records, ties, kept }
//   ties: per identified tie { face, kind: 'level' | 'phi', species, keep, alias, offset, sides:
//   { L: { channels: [[id, ν]], stores: [[id, w]] }, R: … } }, each side the terms that wrote the
//   row before the sum (a store's w is its storage weight in a balance, or −charge in Gauss);
//   kept: the ties left as multipliers, each with why:
//   - a tie whose flux another law reads (an input names its slot);
//   - a tie of several species (an endpoint list that isn't one −1, +1 pair, or a tie input that
//     isn't the plain difference of those two keys, an offset);
//   - a slot more than one channel names, or a tie with a hold on one of its keys (layout's own
//     checks then refuse them, by name);
//   refused (CompileError): a pinned-φ tie beside a side with ε = 0 (summing a Gauss row with a
//   neutrality row books the charge in the mesh box again), and any alias it would chain.
import { CompileError } from './layout.js';

const sameTerms = (terms, a, b) => terms.length === 2 && terms.some(([k, w]) => k === b && w === 1) && terms.some(([k, w]) => k === a && w === -1);

export function shareTies(records, spec) {
  const unknownOf = new Map(), slotReaders = new Map();
  for (const rec of records) for (const u of rec.unknowns) unknownOf.set(u.key, u);
  // every key an input reads, so a tie whose flux slot is read is kept
  const visit = (x) => {
    for (const [k] of x?.terms ?? []) slotReaders.set(k, (slotReaders.get(k) ?? 0) + 1);
  };
  for (const rec of records) {
    for (const c of rec.channels) for (const x of c.inputs ?? []) visit(x);
    for (const st of rec.stores) for (const x of st.inputs ?? []) visit(x);
  }
  const slotUse = new Map(), heldKeys = new Set();
  for (const rec of records) {
    for (const c of rec.channels) if (c.slot !== undefined) slotUse.set(c.slot, (slotUse.get(c.slot) ?? 0) + 1);
    for (const h of rec.holds) heldKeys.add(h.key);
  }
  const alias = new Map(); // R's key → { keep, offset }
  const ties = [], kept = [], drop = new Set(); // drop: slot keys whose unknown, channel and tie go
  for (const rec of records) {
    for (const c of rec.channels) {
      if (c.slot === undefined || c.law) continue; // (an ideal link: a slot with no law)
      const tie = rec.ties.find((t) => t.slot === c.slot);
      if (!tie) continue;
      const where = `${rec.id} › ${c.id}`;
      const ends = c.nu;
      if (slotReaders.has(c.slot)) { kept.push({ id: where, why: 'another law reads its flux' }); continue; }
      if (slotUse.get(c.slot) !== 1) { kept.push({ id: where, why: 'its slot is more than one channel\'s (layout refuses it by name)' }); continue; }
      if (ends.length !== 2 || ends[0][1] !== -1 || ends[1][1] !== 1) { kept.push({ id: where, why: 'not one −1, +1 pair of endpoints (several species)' }); continue; }
      const [[kL], [kR]] = ends, x = tie.inputs?.[0];
      if (tie.inputs.length !== 1 || !sameTerms(x.terms ?? [], kL, kR) || (x.drive?.length ?? 0) || (x.refs?.length ?? 0) || (x.activities?.length ?? 0)) {
        kept.push({ id: where, why: 'its tie is not the plain difference of its two keys' }); continue;
      }
      if (heldKeys.has(kL) || heldKeys.has(kR)) { kept.push({ id: where, why: 'a hold on one of its keys (the ledger judges it)' }); continue; }
      const uL = unknownOf.get(kL), uR = unknownOf.get(kR);
      const kind = c.carries === 'species' ? 'level' : 'phi';
      if (!uL || !uR || uL.kind !== (kind === 'level' ? 'level' : 'phi') || uR.kind !== uL.kind) { kept.push({ id: where, why: 'its endpoints are not two unknowns of one kind' }); continue; }
      // the face's two sides' materials (a pinned φ next to ε = 0 is refused)
      const f = /^face:(\d+)$/.exec(rec.id)?.[1];
      if (kind === 'phi' && f !== undefined) {
        const mats = [spec.regions[+f], spec.regions[+f + 1]].map((r) => spec.materials[r.material]);
        if (mats.some((m) => !(m.epsr > 0))) throw new CompileError(`${where}: a pinned φ beside a side with ε = 0 can't be shared (a Gauss row summed with a neutrality row books the charge in the mesh box)`);
      }
      if (alias.has(kL) || alias.has(kR) || [...alias.values()].some((v) => v.keep === kR)) throw new CompileError(`${where}: its keys are already tied (a chain of ties)`);
      // φ̂_R − φ̂_L + constant = 0, so φ̂_R = φ̂_L − constant; a level tie has no constant
      const offset = -(x.constant ?? 0);
      if (kind === 'level' && offset !== 0) { kept.push({ id: where, why: 'a level tie with an offset' }); continue; }
      alias.set(kR, { keep: kL, offset });
      drop.add(c.slot);
      ties.push({ face: f === undefined ? null : +f, kind, species: uL.species ?? null, keep: kL, alias: kR, aliasNode: uR.node ?? null, offset, channel: c.id, slot: c.slot, sides: { L: { channels: [], stores: [] }, R: { channels: [], stores: [] } } });
    }
  }
  if (!ties.length) return { records, ties, kept };
  const tieOf = new Map(ties.map((t) => [t.alias, t])), tieOfKeep = new Map(ties.map((t) => [t.keep, t]));
  const tieOfSlot = new Map(ties.map((t) => [t.slot, t]));
  // a face's typed list: a shared tie's multiplier entry becomes the shared unknown's (L's key)
  const shareEntry = (e) => {
    const t = tieOfSlot.get(e.key);
    if (!t) return e;
    // (its declarations, its planes and second-law kind, carried as the entry gave them)
    return { ...e, key: t.keep, kind: t.kind, ...(t.species !== null && { species: t.species }), tie: 'shared', alias: t.alias, aliasNode: t.aliasNode, offset: t.offset, readback: t.sides };
  };
  // an input with R's keys read as L's (plus the offset); terms that meet are merged
  const rewriteInput = (x) => {
    if (!x || !x.terms?.length || !x.terms.some(([k]) => alias.has(k))) return x;
    const terms = new Map();
    let constant = x.constant ?? 0;
    for (const [k, w] of x.terms) {
      const a = alias.get(k), key = a ? a.keep : k;
      if (a) constant += w * a.offset;
      terms.set(key, (terms.get(key) ?? 0) + w);
    }
    return { ...x, terms: [...terms].filter(([, w]) => w !== 0), constant };
  };
  const out = records.map((rec) => {
    const unknowns = rec.unknowns.filter((u) => !alias.has(u.key) && !drop.has(u.key));
    const channels = [];
    for (const c of rec.channels) {
      if (c.slot !== undefined && drop.has(c.slot)) continue;
      // the sides' bookkeeping, before the endpoints merge
      if (!c.off) for (const [k, v] of c.nu) {
        if (tieOf.has(k)) tieOf.get(k).sides.R.channels.push([c.id, v]);
        else if (tieOfKeep.has(k)) tieOfKeep.get(k).sides.L.channels.push([c.id, v]);
      }
      let nu = c.nu, affinityConstant = c.affinityConstant ?? 0;
      if (c.nu.some(([k]) => alias.has(k))) {
        for (const [k, v] of c.nu) if (alias.has(k)) affinityConstant -= v * alias.get(k).offset;
        const merged = new Map();
        for (const [k, v] of c.nu) { const key = alias.get(k)?.keep ?? k; merged.set(key, (merged.get(key) ?? 0) + v); }
        nu = [...merged].filter(([, v]) => v !== 0);
      }
      channels.push({ ...c, nu, ...(affinityConstant !== 0 && { affinityConstant }), ...(c.inputs && { inputs: c.inputs.map(rewriteInput) }) });
    }
    const stores = rec.stores.map((st) => {
      const side = (k, w) => {
        if (tieOf.has(k)) tieOf.get(k).sides.R.stores.push([st.id, w]);
        else if (tieOfKeep.has(k)) tieOfKeep.get(k).sides.L.stores.push([st.id, w]);
      };
      if (st.row !== undefined) side(st.row, 1);
      if (st.gauss !== undefined) side(st.gauss, -1); // (its charge enters Gauss as −charge·amount)
      return {
        ...st,
        ...(st.row !== undefined && alias.has(st.row) && { row: alias.get(st.row).keep }),
        ...(st.gauss !== undefined && alias.has(st.gauss) && { gauss: alias.get(st.gauss).keep }),
        inputs: (st.inputs ?? []).map(rewriteInput),
      };
    });
    const tiesOut = rec.ties.filter((t) => !drop.has(t.slot)).map((t) => ({ ...t, inputs: t.inputs.map(rewriteInput) }));
    for (const h of rec.holds) if (alias.has(h.key)) throw new CompileError(`${rec.id}: a hold on ${h.key}, which a shared tie removes`);
    return { ...rec, unknowns, channels, stores, ties: tiesOut, ...(rec.face && { face: { ...rec.face, unknowns: rec.face.unknowns.map(shareEntry) } }) };
  });
  return { records: out, ties, kept };
}

// The interface blocks: for each face f, its edge nodes' blocks and its own, as one block.
export function interfaceBlocks(spec, records, blockOrder) {
  const { grid } = spec, rename = new Map();
  for (let f = 0; f < spec.regions.length - 1; f++) {
    const L = grid.regionEnd[f], R = grid.regionStart[f + 1];
    for (const b of [`n${L}`, `f${f}`, `n${R}`]) rename.set(b, `i${f}`);
  }
  const order = [];
  for (const b of blockOrder) { const nb = rename.get(b) ?? b; if (order.at(-1) !== nb) order.push(nb); }
  const recs = records.map((rec) => ({
    ...rec, unknowns: rec.unknowns.map((u) => (rename.has(u.block) ? { ...u, block: rename.get(u.block) } : u)),
    ...(rec.face && { face: { ...rec.face, block: rename.get(rec.face.block) ?? rec.face.block } }),
  }));
  return { records: recs, blockOrder: order };
}

// The flux (or D) of each shared tie at an evaluated workspace, from each side's completed balance
// before the sum: N = Σ over R's terms of their contribution to R's row (its other terms), and
// minus L's. Each side's gross; the reading of the smaller gross is the value, the two sides'
// difference its spread. At a steady state a balance's storage doesn't change; a step's balance
// adds its stores' change under the step's time formula (change: per store, a·ΔS − b·ΔS_prev in
// mol/m², over the step h), so a transient flux is read as its multiplier would have held it.
// tieReader(model) → { size, value, spread, R, L, grossR, grossL (Float64Arrays, one per shared
//   tie, in the layout's face list order: sharedEntries), read(ws, change?, h?) }: allocates once,
//   reads into those. It reads each shared entry's readback (its sides' channels and stores).
// tieReadback(model, ws) → [{ face, kind, species, value, fromSide, L, R, grossL, grossR, spread }]
export const sharedEntries = (L) => (L.faces ?? []).flatMap((fc) => fc.unknowns.filter((e) => e.tie === 'shared').map((e) => ({ ...e, face: fc.index })));
export function tieReader(model) {
  const L = model.layout, ties = sharedEntries(L);
  const chanById = new Map(), storeById = new Map();
  for (const c of L.channels) if (!chanById.has(c.id)) chanById.set(c.id, c);
  for (const st of L.stores) if (!storeById.has(st.id)) storeById.set(st.id, st);
  // per side: channels [index, ν·scale] (a channel through a slot has no rate here: NaN), stores
  // [index, charge, w] (w = 1 a balance store, −1 a charge in Gauss). (Each channel's rate times its
  // scale, the cross-section it acts through: a total, as the stores' amounts and the multiplier
  // are. By its declared ν alone, a segment's rate per its own cross-section was read as the total,
  // a cylinder's face flux 6e-4 off and its D a sum of totals and rates per area; planar, every
  // scale is 1: test/ties.test.js's cylinder)
  const side = (sd) => ({
    channels: sd.channels.map(([id, nu]) => { const c = chanById.get(id); return [c.slot >= 0 ? -1 : c.index, nu * c.scale]; }),
    stores: sd.stores.map(([id, w]) => { const st = storeById.get(id); return [st.index, st.charge, w]; }),
  });
  const sides = ties.map((t) => ({ phi: t.kind === 'phi', R: side(t.readback.R), L: side(t.readback.L) }));
  const k = ties.length, out = { size: k };
  for (const name of ['value', 'spread', 'R', 'L', 'grossR', 'grossL']) out[name] = new Float64Array(k);
  const two = new Float64Array(3); // hi, lo, gross
  const add = (v) => { const s = two[0] + v, z = s - two[0]; two[1] += (two[0] - (s - z)) + (v - z); two[0] = s; two[2] += Math.abs(v); };
  const sum = (sd, phi, ws, change, h) => {
    two.fill(0);
    for (const [index, nu] of sd.channels) add(-nu * (index < 0 ? NaN : ws.rate[index]));
    for (const [index, charge, w] of sd.stores) {
      if (w === -1 && phi) add(-charge * ws.amount[index]);
      else if (w === 1 && !phi && change) add(change[index] / h);
    }
    return two[0] + two[1];
  };
  out.read = (ws, change = null, h = 1) => {
    for (let j = 0; j < k; j++) {
      const { phi, R, L: Ls } = sides[j];
      // the tie's channel ran −1 at L, +1 at R: F_R = −N + R's others = 0, F_L = +N + L's others = 0
      const fromR = sum(R, phi, ws, change, h), gR = two[2];
      const fromL = -sum(Ls, phi, ws, change, h), gL = two[2];
      const useR = gR <= gL;
      out.value[j] = useR ? fromR : fromL;
      out.R[j] = fromR; out.L[j] = fromL; out.grossR[j] = gR; out.grossL[j] = gL;
      out.spread[j] = Math.abs(fromR - fromL);
    }
    return out;
  };
  return out;
}

export function tieReadback(model, ws) {
  const r = tieReader(model).read(ws);
  return sharedEntries(model.layout).map((t, j) => ({
    face: t.face, kind: t.kind, species: t.species ?? null, value: r.value[j], fromSide: r.grossR[j] <= r.grossL[j] ? 'R' : 'L',
    R: r.R[j], L: r.L[j], grossR: r.grossR[j], grossL: r.grossL[j], spread: r.spread[j],
  }));
}
