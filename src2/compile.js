// compile(def, options) → Model: a 1.x definition (the slice's subset, definition.js) compiled in
// the facts report's two phases. First resolve: the definition is normalised and each feature
// instance becomes a record (features.js); options.records(list, spec), where given, returns the
// records to compile in their place (an extension adds its own, a probe's test swaps one), and
// options.checkGauge: false skips layout's static gauge checks, electrical and chemical (for a
// probe's own test: the dynamic probe shown failing on a record compile would refuse). Then
// every key a record names is resolved, each slot paired with its row and each row checked to
// have one writer (layout.js). options.ties says what an interior face's tie is (ties.js):
// 'shared' (the default), each shareable tie R's unknown read as L's and the two sides' rows
// summed, with no multiplier (index 1 at the face; its flux read back, solution().faces); the
// others kept as multipliers, by name, in model.keptTies; 'multipliers', every tie a multiplier
// unknown and its row (the 1.x structure, index 2 for a level tie: kept for a release cycle as
// the twin to check against); 'grouped', multipliers in one block with the face's two nodes (a
// measurement of the prototype). DRIFTLET_TIES in the environment changes the default (a test run
// in another mode).
// The neighbour rules the report lists for resolve (a hold moving across an equality link, a face
// coupling nothing where φ is undefined on both sides, a layer's D slope) have no instance among
// the slice's features: a hold takes its own held box out of the solve (its level the drive's,
// its balance the terminal's readback), never a row another feature owns, and the ledger
// (facts.js) refuses two holds on one quantity, across an ideal link too.
// Then Facts: the definition's derived facts, once (facts.js), and the drive's, memoised per
// drive kind (model.drive(controls)).
//
// The model is frozen. It holds the normalised definition (spec), the records, the layout, the
// facts, whether the built-in records were used intact, the terminals (the two contacts, with their V from the definition) and a key that names
// the definition, its records and its layout for state checks. Nothing in it changes after compile.
import { normalize, SliceError } from './definition.js';
import { records as featureRecords } from './features.js';
import { layout, CompileError } from './layout.js';
import { definitionFacts, driveFacts } from './facts.js';
import { shareTies, interfaceBlocks } from './ties.js';
import { FARADAY } from './constants.js';
import { named, namedError } from './names.js';

// Controls name only what the device has: { V: { name: volts }, I: { name: A/m² }, kind } (kind:
// what a caller expects each terminal's drive to be, checked against the definition's). A key that
// names no terminal, a terminal named in both V and I, or a top-level key beside those is refused by
// name (it was accepted silently: controls.I.lfet = 7 changed nothing, the drives' cold review).
function checkControls(controls, terminals) {
  if (controls === null || typeof controls !== 'object') throw new RangeError('controls must be an object ({ V: { name: volts }, I: { name: A/m² } })');
  const names = terminals.map((t) => t.name);
  for (const key of Object.keys(controls)) {
    if (!['V', 'I', 'kind'].includes(key)) throw new RangeError(`controls.${key}: controls take V (volts), I (A/m²) and kind, by terminal`);
    const part = controls[key];
    if (part === undefined) continue;
    if (part === null || typeof part !== 'object') throw new RangeError(`controls.${key} must be an object by terminal name`);
    for (const name of Object.keys(part)) {
      if (!names.includes(name)) throw new RangeError(`controls.${key}.${name}: no terminal ${JSON.stringify(name)} (this device has ${names.join(', ')})`);
    }
  }
  for (const name of names) {
    if (controls.V?.[name] !== undefined && controls.I?.[name] !== undefined) throw new RangeError(`controls: terminal ${name} is named twice, in V and in I (a terminal holds one drive, its definition's)`);
  }
}

const DRIVE_NAME = { V: 'a voltage', I: 'a current', R: 'a source behind a series resistance' };

export { SliceError, CompileError };

const plain = (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v); // (a law's functions drop out; its name and parameters stay)
function hash(text) {
  let h = 0x811c9dc5;
  for (let k = 0; k < text.length; k++) h = Math.imul(h ^ text.charCodeAt(k), 0x01000193) >>> 0;
  return h.toString(16).padStart(8, '0');
}

// (the default for a forced test run: DRIFTLET_TIES=multipliers|grouped|shared; Worker-safe)
const envTies = typeof process !== 'undefined' ? process.env?.DRIFTLET_TIES : undefined;

export function compile(def, { records: rewrite, checkGauge = true, ties = envTies ?? 'shared' } = {}) {
  if (!['multipliers', 'grouped', 'shared'].includes(ties)) throw new RangeError(`compile: ties must be 'multipliers', 'grouped' or 'shared', got ${JSON.stringify(ties)}`);
  // (a refusal past normalize, in the records' keys, is named in the definition's: names.js;
  // normalize's own name their definition paths already)
  let spec;
  try {
    spec = normalize(def);
    return compileSpec(def, spec, { rewrite, checkGauge, ties });
  } catch (error) {
    throw namedError(spec, error);
  }
}

function compileSpec(def, spec, { rewrite, checkGauge, ties }) {
  let recs = featureRecords(spec);
  if (rewrite) recs = rewrite(recs, spec);
  // a closed solvent's level (a Maxwell–Stefan mixture's, features.js) is its closure's: a hold or an
  // ideal link on it would set it twice (definition.js refuses the contact's and the face's by name)
  const closed = new Set(recs.flatMap((rec) => (rec.closures ?? []).map((cl) => rec.channels.find((c) => c.slot === cl.slot)?.nu[0][0])));
  for (const rec of recs) {
    for (const h of rec.holds) if (closed.has(h.key)) throw new CompileError(`${rec.id}: holds ${h.key}, a stationary solvent's level, which its closure sets (maxwellStefan.closure): hold the solutes instead`);
    for (const c of rec.channels) if (c.slot !== undefined && !c.law && !c.work && c.nu.some(([k]) => closed.has(k))) throw new CompileError(`${rec.id} › ${c.id}: an ideal link on ${c.nu.map(([k]) => k).join(', ')}, a stationary solvent's level, which its closure sets (maxwellStefan.closure): block the solvent there`);
  }
  const { grid } = spec;
  let blockOrder = [];
  for (let r = 0; r < spec.regions.length; r++) {
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) blockOrder.push(`n${g}`);
    if (r < spec.regions.length - 1) blockOrder.push(`f${r}`);
  }
  // the stores booking their charge at another node than their level's, as the records declare
  // them (a conductor's surface charge), before a shared tie merges two edges' unknowns
  const nodeOf = new Map(recs.flatMap((rec) => rec.unknowns.map((u) => [u.key, u.node])));
  const straddling = new Set(recs.flatMap((rec) => rec.stores.filter((st) => st.of === 'species' && st.gauss !== undefined && nodeOf.has(st.gauss) && nodeOf.has(st.row) && nodeOf.get(st.gauss) !== nodeOf.get(st.row)).map((st) => st.id)));
  let shared = [], kept = [];
  if (ties === 'shared') ({ records: recs, ties: shared, kept } = shareTies(recs, spec));
  if (ties !== 'multipliers') ({ records: recs, blockOrder } = interfaceBlocks(spec, recs, blockOrder));
  const terminals = [...['left', 'right'].map((name) => spec.contacts[name]).map((c) => ({ name: c.side, drive: c.drive, V: c.V, I: c.I, R: c.R })),
    ...spec.ports.map((p) => ({ name: p.name, drive: p.drive, V: p.V, I: p.I, R: p.R, port: true }))];
  const L = layout(recs, blockOrder, terminals, { checkGauge, straddling });
  // (a conductor alone between two voltage-held contacts: both its nodes held, nothing to solve;
  // before, every driver threw a bare 'operator: invalid layout')
  if (L.n === 0) throw new CompileError(`nothing to solve: every unknown is held by a contact (${spec.regions.length === 1 && spec.materials[spec.regions[0].material].conductor ? 'a conductor between two contacts held at a voltage carries its ohmic current, σ·ΔV/L' : 'every node is a contact\'s'}): drive one contact by a current, or through a resistance`);
  const facts = definitionFacts(L);
  for (const c of facts.clusters) {
    if (!c.anchored) {
      throw new CompileError(`the electrostatic potential floats over ${L.keys[c.members[0]]} … ${L.keys[c.members.at(-1)]}: nothing there is held against a terminal (hold a charged species' level, or give a contact a bulk, pinned or capacitive φ law)`);
    }
  }
  const drives = new Map();
  const model = {
    // (the records too: two models of one definition whose records differ are two models)
    key: hash(JSON.stringify(def, plain) + JSON.stringify(recs, plain) + L.keys.join()),
    native: !rewrite && checkGauge, ties, sharedTies: shared, keptTies: kept, spec, records: recs, layout: L, facts, terminals, x: grid.x, T: spec.T, RT: spec.RT, VT: spec.VT,
    // (each diffuse layer's isotherm, its condition checked at every state: conditions.js)
    layers: recs.flatMap((rec) => rec.layers ?? []),
    // a message's internal keys in this definition's names (names.js; every verb's reason and
    // warnings already are)
    named: (text) => named(spec, text),
    // the drive's facts: each terminal's kind is the definition's (V, I, or V behind R; a
    // series resistance leaves the current free, as a held voltage does)
    drive(controls = {}) {
      checkControls(controls, terminals);
      for (const t of terminals) {
        const asked = controls.kind?.[t.name];
        if (asked !== undefined && asked !== t.drive) throw new CompileError(`contacts.${t.name}: driven by ${DRIVE_NAME[t.drive]} in its definition, not by ${DRIVE_NAME[asked] ?? JSON.stringify(asked)}: a terminal's drive is its definition's (compile the device with ${asked === 'I' ? 'I' : asked === 'R' ? 'V and R' : 'V'} on that contact)`);
      }
      const kinds = Object.fromEntries(terminals.map((t) => [t.name, t.drive === 'I' ? 'I' : 'V']));
      const k = JSON.stringify(kinds);
      if (!drives.has(k)) drives.set(k, Object.freeze({ ...driveFacts(L, facts, { kind: kinds }), terminalKinds: terminals.map((t) => t.drive) }));
      return drives.get(k);
    },
    // the drive sample: per terminal what's driven, in the units its inputs read it in: a held
    // voltage's V̂ = V/V_T, a source's behind R likewise, a held current's I/F (mol/(m²·s));
    // controls { V: { name: volts }, I: { name: A/m² } }, each defaulting to the definition's
    // and back: the controls a drive sample is
    controlsOf(sample) {
      const V = {}, I = {};
      terminals.forEach((t, k) => { if (t.drive === 'I') I[t.name] = sample[k] * FARADAY; else V[t.name] = sample[k] * spec.VT; });
      return Object.keys(I).length ? { V, I } : { V };
    },
    driveSample(controls = {}) {
      checkControls(controls, terminals);
      return Float64Array.from(terminals, (t) => {
        if (t.drive === 'I') {
          if (controls.V?.[t.name] !== undefined) throw new RangeError(`controls.V.${t.name}: ${t.name} is driven by a current (give controls.I.${t.name}, A/m²)`);
          const I = controls.I?.[t.name] ?? t.I;
          if (!Number.isFinite(I)) throw new RangeError(`controls.I.${t.name}: a current must be finite, got ${I}`);
          return I / FARADAY;
        }
        if (controls.I?.[t.name] !== undefined) throw new RangeError(`controls.I.${t.name}: ${t.name} is driven by a voltage${t.drive === 'R' ? ' behind a resistance' : ''} (give controls.V.${t.name})`);
        const V = controls.V?.[t.name] ?? t.V;
        if (!Number.isFinite(V)) throw new RangeError(`controls.V.${t.name}: a voltage must be finite, got ${V}`);
        return V / spec.VT;
      });
    },
  };
  return Object.freeze(model);
}
