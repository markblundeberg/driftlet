// compile(def, options) → Model: a 1.x definition (the slice's subset, definition.js) compiled in
// two phases. First resolve: the definition is normalised and each feature
// instance becomes a record (features.js); options.records(list, spec), where given, returns the
// records to compile in their place (an extension adds its own, a probe's test swaps one); a pinned
// contact at zeroCharge 'neutral' takes its alignment from those records' stores (alignment.js); and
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
// The model is frozen. It holds the normalised definition (spec), its own copy of the definition as
// given (definition) and the compile options (options), from which regrid, edit and a drive's variant
// compile (carry.js), the records, the layout, the facts, whether the built-in records were used
// intact, the terminals (the two contacts, with their V from the definition, and whether each passes a
// current: passes false where nothing can, a sealed end or a port of neutral species) and a key that names
// the definition, its records and its layout for state checks (a function counted by its source:
// two closures of one source over different values share a key). Nothing in it changes after
// compile. A state's controls (controlsOf) name each terminal's kind: V, I by name, and R by name
// with its resistance where a source is behind one; a call's controls may name R too (carry.js
// switches the variant; the model's own drive sample accepts only its own R, 0 for a held V).
//
// Light is a drive too: controls.light, { name: multiple of the definition's }, each 1 where it isn't named
// and left out of controlsOf where every one is 1 (the definition's light, a state's from before light was a
// control). The drive sample holds the multiples after the terminals' entries (layout.drives of them in all,
// a channel's its c.lamp), so whatever evaluates the model at a state's sample reads its light.
// at(controls) is the model as the drive leaves it: this one, or, where a light at 0 is all that made a
// species, a view of it whose facts conserve that species (facts.js darkFacts), as the device without the
// light does. A view shares the layout and the key, so a state is of both, read at its own controls.
import { normalize, SliceError, switchedOff } from './definition.js';
import { records as featureRecords } from './features.js';
import { alignNeutral } from './alignment.js';
import { layout, CompileError } from './layout.js';
import { definitionFacts, driveFacts, darkFacts } from './facts.js';
import { shareTies, interfaceBlocks } from './ties.js';
import { FARADAY } from './constants.js';
import { unscaled } from './unscale.js';
import { named, namedError } from './names.js';

// Controls name only what the device has: { V: { name: volts }, I: { name: A/m² }, light: { name: × }, kind } (kind:
// what a caller expects each terminal's drive to be, checked against the definition's). A key that
// names no terminal, a terminal named in both V and I, or a top-level key beside those is refused by
// name (accepted, controls.I.lfet = 7 would change nothing, silently).
function checkControls(controls, terminals, lights) {
  if (controls === null || typeof controls !== 'object') throw new RangeError('controls must be an object ({ V: { name: volts }, I: { name: A/m² } })');
  const names = terminals.map((t) => t.name);
  for (const key of Object.keys(controls)) {
    if (!['V', 'I', 'R', 'light', 'kind'].includes(key)) throw new RangeError(`controls.${key}: controls take V (volts), I (A/m²), R (Ω·m², a source V behind it) and kind, by terminal, and light (a multiple of the definition's), by source`);
    const part = controls[key];
    if (part === undefined) continue;
    if (part === null || typeof part !== 'object') throw new RangeError(`controls.${key} must be an object by ${key === 'light' ? 'light' : 'terminal'} name`);
    if (key === 'light') {
      for (const [name, x] of Object.entries(part)) {
        if (!lights.includes(name)) throw new RangeError(`controls.light.${name}: no light ${JSON.stringify(name)} (this device has ${lights.join(', ') || 'none'})`);
        if (!(typeof x === 'number' && Number.isFinite(x) && x >= 0)) throw new RangeError(`controls.light.${name}: a multiple of the definition's light, a number ≥ 0 (1 is the definition, 0 is dark), got ${x}`);
      }
      continue;
    }
    for (const name of Object.keys(part)) {
      if (!names.includes(name)) throw new RangeError(`controls.${key}.${name}: no terminal ${JSON.stringify(name)} (this device has ${names.join(', ')})`);
    }
  }
  for (const name of names) {
    if (controls.V?.[name] !== undefined && controls.I?.[name] !== undefined) throw new RangeError(`controls: terminal ${name} is named twice, in V and in I (a terminal holds one drive: a voltage, a current, or a voltage behind R)`);
    if (controls.R?.[name] !== undefined && controls.I?.[name] !== undefined) throw new RangeError(`controls: terminal ${name} is named in I and in R (a series resistance is behind a voltage source: give V and R, or I alone)`);
  }
}

const DRIVE_NAME = { V: 'a voltage', I: 'a current', R: 'a source behind a series resistance' };

export { SliceError, CompileError };

// (a function counts by its source: dropped, two extensions with one name and parameters but other
// code, or two c0 functions, would make one key, and a state of either be accepted by the other. Two
// closures of one source over different values still share one: say so.
// A law that states its version, as every library law does, counts by its name and version instead:
// by its source, an edit that changed no number (the speed build's to the diffuse layer's charge law)
// made every state saved before it foreign. Its values are what the version answers for:
// test/law-versions.test.js fingerprints each library law on a fixed probe set and fails where they
// moved and the version didn't. A law without one, a user's, counts by its source as before.)
const lawTag = (v) => v !== null && typeof v === 'object' && typeof v.value === 'function' && typeof v.name === 'string' && v.version !== undefined ? `law ${v.name}@${v.version}` : null;
const plain = (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : typeof v === 'function' ? `function ${v.toString()}` : (lawTag(v) ?? v));
// (what the kit notes on a material: that it's water, made without a T, which of its numbers were given by hand. It changes no
// state: a slider put back to the number it had, a state another 2.x saved)
function numbers(k, v) {
  if (k !== 'data' || v === null || typeof v !== 'object') return plain(k, v);
  const { T: _t, own: _o, solvent: _s, ...rest } = v;
  return Object.keys(rest).length ? rest : undefined;
}
function hash(text) {
  let h = 0x811c9dc5;
  for (let k = 0; k < text.length; k++) h = Math.imul(h ^ text.charCodeAt(k), 0x01000193) >>> 0;
  return h.toString(16).padStart(8, '0');
}

// (the default for a forced test run: DRIFTLET_TIES=multipliers|grouped|shared; Worker-safe)
const envTies = typeof process !== 'undefined' ? process.env?.DRIFTLET_TIES : undefined;

// A definition's own copy (plain data, its functions and typed arrays kept by reference to their
// values: a typed array copied, a function as it is): what a model keeps, so a caller's later change
// to its definition changes neither the model nor what regrid and edit (carry.js) compile from it.
export function copyDefinition(v) {
  if (ArrayBuffer.isView(v)) return v.slice();
  if (Array.isArray(v)) return v.map(copyDefinition);
  if (v && typeof v === 'object' && Object.getPrototypeOf(v) === Object.prototype) return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, copyDefinition(x)]));
  return v;
}

export function compile(def, { records: rewrite, checkGauge = true, ties = envTies ?? 'shared', cells = null } = {}) {
  if (!['multipliers', 'grouped', 'shared'].includes(ties)) throw new RangeError(`compile: ties must be 'multipliers', 'grouped' or 'shared', got ${JSON.stringify(ties)}`);
  // (a refusal past normalize, in the records' keys, is named in the definition's: names.js;
  // normalize's own name their definition paths already)
  let spec;
  try {
    spec = normalize(def, cells);
    return compileSpec(copyDefinition(def), spec, { rewrite, checkGauge, ties });
  } catch (error) {
    throw namedError(spec, error);
  }
}

function compileSpec(def, spec, { rewrite, checkGauge, ties }) {
  // (with every tie a multiplier, a Donnan face between two strictly neutral sides that links two
  // or more ions has two level ties fixing its one free jump once the amounts are kept, as a jump's
  // projection keeps them: its step matrix is singular there. Shared ties, the default, sum the
  // edges' rows and take it)
  if (ties !== 'shared') {
    spec.faces.forEach((fc, f) => {
      if (fc.structure !== 'donnan') return;
      const strict = [f, f + 1].every((r) => spec.materials[spec.regions[r].material].epsr === 0);
      const ions = spec.species.filter((sp, i) => sp.z !== 0 && fc.links[i] === 'equilibrium');
      if (strict && ions.length > 1) throw new CompileError(`face ${fc.name}: a Donnan face between two strictly neutral sides linking ${ions.map((sp) => sp.name).join(', ')} needs its ties shared (ties: '${ties}' makes each a multiplier, and with the amounts kept their ties fix its one free jump twice over: a singular step): compile it with ties: 'shared', the default`);
    });
  }
  let recs = featureRecords(spec);
  if (rewrite) recs = rewrite(recs, spec);
  // (a pinned contact at zeroCharge 'neutral': its alignment, once, from these records' stores)
  alignNeutral(spec, recs);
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
  const terminals = [...['left', 'right'].map((name) => spec.contacts[name]).map((c) => ({ name: c.side, drive: c.drive, V: c.V, I: c.I, R: c.R, passes: c.passes, shut: c.shut })),
    ...spec.ports.map((p) => ({ name: p.name, drive: p.drive, V: p.V, I: p.I, R: p.R, port: true, passes: p.passes }))];
  const lights = (spec.light ?? []).map(({ name }) => name);
  const L = layout(recs, blockOrder, terminals, { checkGauge, straddling, lights });
  if (L.n === 0) throw new CompileError("nothing to solve: every node is a contact's, its level held: drive one contact by a current, or through a resistance");
  const facts = definitionFacts(L);
  for (const c of facts.clusters) {
    if (!c.anchored) {
      // (a Donnan face beside it ties no φ across: say so, the likely cause)
      const nodes = new Set(c.members.map((s) => /^phi@(\d+)$/.exec(L.keys[s])?.[1]).filter(Boolean).map(Number));
      const free = spec.faces.filter((fc, f) => fc.structure === 'donnan' && (nodes.has(grid.regionEnd[f]) || nodes.has(grid.regionStart[f + 1]))).map((fc) => `'${fc.name}'`);
      const why = free.length ? `; a Donnan face (${free.join(', ')}) ties no φ across it, so a side holding no charged species is set by nothing there: give the face an alignment (a pinned face, its dipole)` : '';
      const off = spec.faces.filter((fc) => fc.reactions?.length && fc.reactions.every(switchedOff)).map((fc) => `'${fc.name}'`), over = `the electrostatic potential floats over ${L.keys[c.members[0]]} … ${L.keys[c.members.at(-1)]}`;
      if (off.length) throw new CompileError(`nothing sets the voltage across ${off.join(' and ')}: every reaction there has a rate of 0, so no current passes. Hold its V, or give a reaction a rate (${over})`);
      throw new CompileError(`${over}: nothing there is held against a terminal (hold a charged species' level, or give a contact a bulk, pinned or capacitive φ law; for a closed beaker, one end reading an ion it holds, the kit's ohmic({ carriers: ['Na+'], V: 0 }): alone, it passes no current)${why}`);
    }
  }
  // the drive's facts, from the definition's (D: a view's, at below): each terminal's kind is the definition's
  // (V, I, or V behind R; a series resistance leaves the current free, as a held voltage does)
  const driver = (D) => {
    const drives = new Map();
    return (controls = {}) => {
      checkControls(controls, terminals, lights);
      for (const t of terminals) {
        const asked = controls.kind?.[t.name];
        if (asked !== undefined && asked !== t.drive) throw new CompileError(`contacts.${t.name}: driven by ${DRIVE_NAME[t.drive]} in its definition, not by ${DRIVE_NAME[asked] ?? JSON.stringify(asked)}: a terminal's drive is its definition's (compile the device with ${asked === 'I' ? 'I' : asked === 'R' ? 'V and R' : 'V'} on that contact)`);
      }
      const kinds = Object.fromEntries(terminals.map((t) => [t.name, t.drive === 'I' ? 'I' : 'V']));
      const k = JSON.stringify(kinds);
      if (!drives.has(k)) drives.set(k, Object.freeze({ ...driveFacts(L, D, { kind: kinds }), terminalKinds: terminals.map((t) => t.drive) }));
      return drives.get(k);
    };
  };
  // (the lights that make anything: one the definition leaves dark has no channel)
  const lit = new Set(L.channels.map((c) => c.lamp).filter((k) => k >= 0)), viewsOf = new WeakMap();
  let key = null;
  const model = {
    // (the records too: two models of one definition whose records differ are two models. Made when first asked: a device a carry
    // passes through has no state anyone keeps, and the words are a quarter of a compile)
    get key() { return (key ??= hash(JSON.stringify(def, numbers) + JSON.stringify(recs, plain) + L.keys.join())); },
    // (the definition it was compiled from, its own copy, and the options: regrid, edit and a drive
    // kind's variant compile from them, carry.js)
    definition: def, options: Object.freeze({ records: rewrite, checkGauge, ties }),
    native: !rewrite && checkGauge, ties, sharedTies: shared, keptTies: kept, spec, records: recs, layout: L, facts, terminals, x: grid.x, T: spec.T, RT: spec.RT, VT: spec.VT,
    // (the definition's own warnings, a state's aside: definition.js mu0Warnings; the facade puts
    // them on every result)
    warnings: Object.freeze(spec.warnings ?? []),
    // (each diffuse layer's isotherm, its condition checked at every state: conditions.js)
    layers: recs.flatMap((rec) => rec.layers ?? []),
    // a message's internal keys in this definition's names (names.js; every verb's reason and
    // warnings already are)
    named: (text) => named(spec, text),
    drive: driver(facts),
    // the model with the lights the controls hold at 0 dark (the head); whole is a view's own model, null on it
    whole: null,
    at(controls) {
      const whole = this.whole ?? this, off = lights.map((name, k) => (controls?.light?.[name] === 0 ? terminals.length + k : -1)).filter((k) => lit.has(k));
      if (!off.length) return whole;
      const k = off.join(), views = viewsOf.get(whole) ?? viewsOf.set(whole, new Map()).get(whole);
      if (!views.has(k)) {
        const D = darkFacts(facts, new Set(off));
        views.set(k, D === facts ? whole : Object.freeze({ ...whole, facts: D, drive: driver(D), whole }));
      }
      return views.get(k);
    },
    // the drive sample: per terminal what's driven, in the units its inputs read it in: a held
    // voltage's V̂ = V/V_T, a source's behind R likewise, a held current's I/F (mol/(m²·s));
    // controls { V: { name: volts }, I: { name: A/m² } }, each defaulting to the definition's
    // (and each light's multiple after them, 1 where controls.light doesn't name it)
    // and back: the controls a drive sample is
    // (and R by terminal where a source is behind one: a state's controls name its every terminal's
    // kind, so a verb can tell which drive variant the state is of, carry.js)
    controlsOf(sample) {
      const V = {}, I = {}, R = {};
      // (each the value that scales to the sample with the shortest decimal: 0.5 V reads 0.5, unscale.js)
      terminals.forEach((t, k) => { if (t.drive === 'I') I[t.name] = unscaled(sample[k], FARADAY); else V[t.name] = unscaled(sample[k], spec.VT); if (t.drive === 'R') R[t.name] = t.R; });
      const light = Object.fromEntries(lights.map((name, k) => [name, sample[terminals.length + k]]));
      return { V, ...(Object.keys(I).length && { I }), ...(Object.keys(R).length && { R }), ...(Object.values(light).some((x) => x !== 1) && { light }) };
    },
    driveSample(controls = {}) {
      checkControls(controls, terminals, lights);
      const of = (t) => {
        // (R names the drive's kind with its value: this model's, or another variant's, which the verbs
        // switch to before they get here, carry.js; R: 0 is a held voltage)
        const R = controls.R?.[t.name];
        if (R !== undefined && R !== (t.drive === 'R' ? t.R : t.drive === 'V' ? 0 : NaN)) throw new RangeError(`controls.R.${t.name}: ${t.name} is driven by ${t.drive === 'R' ? `a source behind ${t.R} Ω·m²` : DRIVE_NAME[t.drive]} in this model, not behind ${R} Ω·m² (the verbs switch a drive's kind: carry.js)`);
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
      };
      return Float64Array.from([...terminals.map(of), ...lights.map((name) => controls.light?.[name] ?? 1)]);
    },
  };
  return Object.freeze(model);
}
