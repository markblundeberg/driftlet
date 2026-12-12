// A state onto another device: set() as three verbs.
//
// CONTRACT
//
// regrid(model, grid) → a new model, the same definition on a new grid. grid holds the device's grid
// options (hmin, hmax, ratio, minCells, hLeft, hRight), which replace the definition's grid whole, and
// regions: { name: options }, each replacing that region's own grid whole. Device options given, every
// region's own grid is dropped but those named in regions (regrid({ hmin }) on regions that each had
// their own grid would otherwise change nothing, unsaid); regions alone, the others keep theirs.
// Anything else is refused by name.
//
// edit(model, patch) → a new model with a hardware change. patch is { 'a/b/c': value }, paths by name
// and separated by '/': an array of regions or ports is entered by an element's name, a face by
// its key 'A|B' (interfaces given as an array or keyed), a contact by its side, a material, species
// list or other object by its key (species by name). Each value replaces what is at its path whole;
// undefined removes it. Refused by name: a path through nothing ("no region 'x'"), the grid (a
// regrid's job: regrid(model, grid)), a terminal's drive (V, I or R of a contact or port: a control of
// the call), and a region's c0 (a carried state keeps its own composition; a new c0 is a cold start's:
// compile the edited definition and solve it from null).
//
// carry(model, state, { from }?) → { ok, state, warnings, carried } or { ok: false, reason, warnings }:
// the state of another device (from, or found among the devices model was made from by regrid, edit
// or a drive variant) mapped onto model. A state of model itself comes back as it is. Onto another
// device each terminal keeps the kind of drive the state's device held it at (V, I, or V behind R with
// its R), as a call that names nothing keeps it (atCall): the state lands on the variant of model's
// family that drives it so, unless model is itself a variant that switched that terminal (keptDrive).
// The rules:
//   1. Every unknown of model is matched by what it means, never by its index: a node's (φ̂, a
//      species' level, a port's gate, surface level or coverage) by its region's name, its fraction
//      along that region and its species, port, gate or surface species by name, linear between the
//      old nodes (in the high and low words summed), copied exactly (both words) where it sits at an
//      old node to 1e-12 of the region; a face's own (a plane's φ, an inner plane's, an adsorbate's
//      level, a surface species' level, a gate, a kept tie's multiplier) by the face's key and its
//      own names; a terminal's voltage and a port's outside level by the terminal's and species'
//      names. A terminal voltage the old device held as a drive is that drive's value. Anything else
//      with no counterpart is refused, naming what carry would have had to invent; so are a species,
//      a region or a port added or removed, and regions reordered.
//   1a. Across a change of T the unknowns' thermal units change (η = μ̄/RT, φ̂ = φ/V_T), so the old
//      state is first put in the new T's units by what it means (atTemperature): each node's
//      composition (a level keeps its store's ζ = η − zφ̂ − μ°/RT), φ within a region and a terminal's
//      V in volts, and a conductor's carrier its μ̄. Levels use the new material's μ° and a Donnan
//      face's jump follows T and the new μ° difference at the carried composition. Gates and
//      multipliers are copied. A species under a statistics model and a Maxwell–Stefan mixture's
//      unknowns are refused there (planned). The
//      carried error is dropped (a lost estimate).
//   2. Each stretch the new device conserves (a weight in one of its drive's conserved
//      combinations) gets back its amount in the old state (2b: how, where a terminal is driven). One whose species moves there: the old stores'
//      amounts summed by what their rows mean (a region and species, a face's adsorbate), held boxes included,
//      over every one the stretch now holds. One that stands still (a species of D 0: a trap, a fixed ion, a
//      redox site; a port's surface), a stretch a box: the old amount that lies where its box does, a
//      place in a region (or a port's window) matched by the fraction of the volume before it and an old box's
//      amount spread evenly over the new boxes it overlaps, so the shares of a place sum to its old total
//      and a trap keeps its density. A stretch's levels are shifted together until it holds its amount,
//      jointly with φ̂ at each strictly neutral (ε = 0) node held to its box's neutrality: one Newton
//      solve, but for the still stretches of one ideal box away from those nodes, each in closed form
//      (shiftAlone).
//      Elsewhere levels are as interpolated. (So a region open to a bath keeps its levels, a sealed
//      one its amounts, a sealed region made longer the same amount at a lower concentration, its
//      fixed species too: at held voltages an edit can't make or destroy matter.)
//   2b. Where a terminal is held at a current or behind R (it passes no impulse), what the device keeps is a
//      whole: the ions in a stretch, those in the boxes of the contacts that feed it, and what those contacts
//      store. And each ion's amount met box by box, at the φ̂ it was mapped with, would leave a small
//      difference of two ions' totals as charge through the bulk (volts across a micrometre, kilovolts across a
//      millimetre). So there the ions that move keep their levels, as mapped, not their boxes' amounts: φ̂ follows by
//      Gauss, the ions screening one another, and the levels of each law's stretches are shifted together until
//      its total, read off the state on its rows, is the old one (meetLaws, a medium's net charge an unknown and an
//      equation of its own: movesOf). The laws (groupsOf): a sealed ion's own amount;
//      a driven contact's ion with the ions in its boxes, its voltage moving with their levels where it stores no
//      charge itself (two contacts of one stretch together, a port that holds every box by itself); where a contact passes
//      several ions, only what their exchange with it can't change (a salt's net charge, the salt being the
//      contact's to give); none where a contact at a voltage feeds the stretch too: its levels, and the driven
//      contact's voltage, stay as they are. Totals are the old state's, by place (ledgerOf). One the device can't be put at
//      to 1e-9 is refused, with both numbers; and every total the drive conserves is compared at the end, at
//      any drive, one that moved by more said: amounts [{ what, before, after }], what as r.amounts labels it,
//      on the 'carry.charge' warning where there is one, else on 'carry.amount'. An edit that changes nothing
//      the state reads (a diffusivity, a rate) leaves it as it is, to the bit (sameReadings).
//   2a. Onto a new cross-section (an edit of geometry), what the state means per unit of section is
//      kept: the old state is read in the new section first (inSection: the old definition and grid
//      compiled with the new geometry), so rules 2–3 keep each box's concentration (its amount
//      ∫A dx over it), a plate's charge per area, and a held current's density and a series R per
//      area (each terminal's section ratio: a contact's at its end, a port's over its window).
//   3. The state is then put on the new device's algebraic rows (Gauss, faces, terminals) as a
//      transient's jump is (step-start.js projectStart, before = the carried state): every box keeps
//      its amount to 128 ulps (2b's moving ions their levels), every terminal driven by a current or behind R its
//      whole charge, its plate's and the ions' in its boxes, and every floating conductor (a metal no contact
//      holds at a voltage through its own cell) its faces' charges summed. Those charges are the old state's: a
//      plate that holds no box (and a conductor's face levels, together) has its V̂ moved on the new device
//      before the projection until it stores it, to the projection's tolerance (restoreCharges), since an edit can change
//      how the carried unknowns make it (a plate's C doubled at its carried V doubles its charge); one with
//      boxes is given the total to keep (chargeTargets), so a pinned plate's own share follows its end box. A
//      charge that moves anyway is refused, never said as moved. (A driven contact whose voltage 2b keeps stores
//      what that makes.)
//      A terminal held at a voltage keeps its V; its stored charge (a plate's, a pinned contact's) is
//      what Gauss makes of the carried state there, so it can move (a regrid's charge profile, an edit
//      of a sealed region's fixed charge: its electrons kept, its donors doubled, the difference its
//      net charge, held against the plates). Each that moves by more than 1e-9 of the larger of its
//      own charge and the device's gross charge (Σ|charge| over its stores) is recorded (carried.charges
//      { name: { before, after } }, C/m²) and said (warning 'carry.charge', naming each region whose
//      fixed charge the change moved, and, for an edit, what each species gained or lost: a stretch
//      open to a reservoir keeps its levels (rule 2), so its reservoir supplied the charge's counterpart
//      at once, and the transient that would have brought it is skipped).
//   4. Clock kept. Its laws' targets are its own amounts' (each conserved combination of the new
//      drive), its controls and drive sample the old ones by terminal name. The BDF2 history, the
//      last step's terminal currents and tie fluxes are not carried: the next advance starts with a
//      backward-Euler step, and a carried state with history says so (warning 'carry.restart'; not
//      for a switch of a drive's kind that a call names, atCall, below, where the restart is the
//      call's own and the promise holds across it). Its
//      terminal currents are its own on the new device: the step's Shockley–Ramo reading at it
//      (state-current.js, the drive held still), which solution() reports and rule 5 holds (read as
//      a steady state's, its contact boxes' supplies, it would be wrong off a steady state; where the
//      reading can't be made, NaN, said by warning 'carry.current'). The
//      status is 'carried', which impedance, stability and branch refuse (solve from it first),
//      except across a drive's kind alone (rule 5). Where the state's steps took Gauss's rows as their
//      change over the step (advance's stable form, state.history.gaussFirst), the carried state's
//      steps begin in it (history { gaussFirst: true }, no step behind it): rule 3 leaves only the new
//      rows' rounding in its residual, which the form carries. (Not kept, the next steps would begin
//      on the ordinary rows and take them to their rounding: twin states a rounding apart, carried by
//      an edit or a regrid, would part by many times the promise, ok and silent.) The projection itself
//      stays absolute: onto a new grid the interpolated state's Gauss residual is the interpolation's,
//      not a rounding, and the form would carry it on (by reading, not measured); measured, the
//      absolute projection moves twin starts apart by at most ~1e-15 RT.
//   5. Between two drive variants of one definition (a terminal held at V, at I, or at V behind R:
//      variant(), below) nothing but the terminals changes: every unknown is copied exactly, a new
//      terminal voltage is the old drive's, and the switched terminal's drive is the state's own (a
//      current its readout, (V_src − V)/R behind R; a voltage its V; a source behind R' at V + I·R').
//      A steady state stays steady (its status and certificate kept, its last step's readings too),
//      but not its errorBound, which bounded the other problem's root (at a reverse diode a held
//      current's root moves 637× further per unit of residual than a held voltage's): a solve from it
//      bounds it again. The switch is a new steady problem only once a call names another value.
//   6. advance's carried error (state.carried) comes along, mapped as the unknowns are (rule 1): copied
//      by meaning across a drive's kind, interpolated between the old nodes onto a new grid; a
//      terminal voltage the old device held as a drive carries none (it was exact); its BDF2 part
//      (Eprevious) goes with the history. A lost estimate stays lost, and a promise: false call's
//      state stays unpromised (a start for the next promised call). (Dropped, a reverse diode after a
//      coarse first call, switched V → I → V, would come back ok far off its scale, saying it was
//      near.) The rest of rules 2–3's change isn't the time stepping's error, and isn't counted.
//
// variant(model, kinds) → the model with terminals driven otherwise: kinds { name: 'V' | 'I' | ['R',
// Ω·m²] }, the others as model's. Compiled once per kind set and held by its family (its root's
// definition and options), so a state of one names its variant by its key. stateModel(model, state) →
// the variant of model's family the state belongs to, or null. atCall(model, state, controls) → the
// variant a call runs on ({ model, state, controls }) or { reason }: the state's own variant, switched
// where the call names another kind (I on a terminal held at V; R; V on one held at I), the state
// carried across by rule 5; each terminal the call doesn't name keeps the state's drive (its value and
// kind), cold the definition's. A state no device of model's family or lineage has made is refused,
// naming carry. Every verb starts here (steady.js, advance.js, impedance.js, stability.js, branch.js,
// readout.js).
import { compile, copyDefinition } from './compile.js';
import { profileAt } from './definition.js';
import { evaluate, affine } from './assemble.js';
import { ideal } from './constitutive.js';
import { coverageStore } from './adsorption.js';
import { tableStore } from './host.js';
import { stateFacts, driveFacts, weightOf } from './facts.js';
import { leftNullSpace } from './integer.js';
import { sample, stepNewton } from './step-newton.js';
import { projectStart, floatingConductors, chargelessTerminal } from './step-start.js';
import { floatingPlateSlots } from './clusters.js';
import { storagePlan } from './storage.js';
import { addTerm } from './kernels/sum.js';
import { FARADAY } from './constants.js';
import { named, namedError, told } from './names.js';
import { solution, amountLabels, summedLabel } from './readout.js';
import { stepEquation } from './step-equation.js';
import { stateCurrent } from './state-current.js';

const GRID_KEYS = ['hmin', 'hmax', 'ratio', 'minCells', 'hLeft', 'hRight'];
const isObject = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);
export class CarryError extends Error {
  constructor(message) {
    super(message);
    this.name = 'CarryError';
  }
}
const need = (ok, message) => { if (!ok) throw new CarryError(message); };

// --- the devices a state can come from: each model's family (its drive variants) and lineage
const families = new WeakMap(); // model → { root, byKinds, byKey }
// model → a WeakRef to the model regrid or edit made it from: a chain of edits holds no model it came
// from (a state holds only its model's key), so one no longer held is gone from the chain
const parents = new WeakMap();
function familyOf(model) {
  let f = families.get(model);
  if (!f) {
    f = { root: model, byKinds: new Map([[kindsKey(model, {}), model]]), byKey: new Map([[model.key, model]]) };
    families.set(model, f);
  }
  return f;
}
const kindOf = (t) => (t.drive === 'R' ? ['R', t.R] : t.drive);
function kindsKey(model, kinds) {
  return JSON.stringify(model.terminals.map((t) => kinds[t.name] ?? kindOf(t)));
}
// whether model's family (it and the drive variants compiled of it so far) has a model of this key:
// compiling none
export const familyHas = (model, key) => model.key === key || (families.get(model)?.byKey.has(key) ?? false);
const sameKind = (a, b) => (Array.isArray(a) ? Array.isArray(b) && a[1] === b[1] : a === b);

// the definition with each named terminal driven as kinds says (a contact by its side, a port by
// name): V keeps the definition's V where it had one, I starts at 0, R keeps V
function variantDefinition(def, kinds) {
  const out = copyDefinition(def);
  for (const [name, kind] of Object.entries(kinds)) {
    const at = name === 'left' || name === 'right' ? out.contacts?.[name] : (out.ports ?? []).find((p) => p?.name === name);
    need(at, `variant: no terminal ${JSON.stringify(name)}`);
    const V = at.V ?? 0;
    delete at.V; delete at.I; delete at.R;
    if (kind === 'I') at.I = 0;
    else if (kind === 'V') at.V = V;
    else { need(Array.isArray(kind) && kind[0] === 'R' && kind[1] > 0 && Number.isFinite(kind[1]), `variant: terminal ${name}'s kind is 'V', 'I' or ['R', Ω·m² > 0], got ${JSON.stringify(kind)}`); at.V = V; at.R = kind[1]; }
  }
  return out;
}

export function variant(model, kinds) {
  const fam = familyOf(model), root = fam.root;
  // (relative to the root: model's own switches, then kinds')
  const full = {};
  model.terminals.forEach((t, k) => { const rk = kindOf(root.terminals[k]), mk = kindOf(t); if (!sameKind(rk, mk)) full[t.name] = mk; });
  for (const [name, kind] of Object.entries(kinds)) {
    const t = root.terminals.find((q) => q.name === name);
    need(t, `variant: no terminal ${JSON.stringify(name)} (this device has ${root.terminals.map((q) => q.name).join(', ')})`);
    if (sameKind(kind, kindOf(t))) delete full[name]; else full[name] = kind;
  }
  const key = kindsKey(root, full);
  let m = fam.byKinds.get(key);
  if (!m) {
    m = compile(variantDefinition(root.definition, full), root.options);
    fam.byKinds.set(key, m);
    fam.byKey.set(m.key, m);
    families.set(m, fam);
  }
  return m;
}

// the kinds a state's controls name: I by terminal, R by terminal with its value (controlsOf)
function kindsOfControls(model, controls = {}) {
  const kinds = {};
  for (const t of model.terminals) {
    if (controls.I?.[t.name] !== undefined) kinds[t.name] = 'I';
    else if (controls.R?.[t.name] !== undefined) kinds[t.name] = controls.R[t.name] === 0 ? 'V' : ['R', controls.R[t.name]];
    else if (controls.V?.[t.name] !== undefined) kinds[t.name] = 'V';
  }
  return kinds;
}

export function stateModel(model, state) {
  if (!state || !model) return null;
  if (state.modelKey === model.key) return model;
  const fam = familyOf(model);
  if (fam.byKey.has(state.modelKey)) return fam.byKey.get(state.modelKey);
  // (a variant compiled elsewhere, a Worker's: its controls name its kinds; the key decides)
  if (state.controls && typeof state.controls === 'object') {
    try {
      const m = variant(model, kindsOfControls(fam.root, state.controls));
      if (m.key === state.modelKey) return m;
    } catch (error) {
      if (!(error instanceof CarryError) && error.name !== 'SliceError' && error.name !== 'CompileError') throw error;
    }
  }
  return null;
}

// the model in model's lineage (it and its parents, each with its family) that made the state
function origin(model, state) {
  for (let m = model; m; m = (parents.get(familyOf(m).root) ?? parents.get(m))?.deref()) {
    const found = stateModel(m, state);
    if (found) return found;
  }
  return null;
}

export const FOREIGN = (verb, key) => `${verb ? `${verb}: ` : ''}the state is another device's (its key ${key}): a state moves to a new device by carry(model, state), which maps it by its rule, never by its index`;

// A verb's call: its model and state (the state's own drive variant, switched where the call names
// another kind), and its controls, every terminal named (the state's drive where the call names none)
export function atCall(model, state, controls = {}, verb = 'solve') {
  if (!model || typeof model !== 'object' || !model.layout) return { model, state, controls };
  let m = model, s = state ?? null, warned = [];
  if (s) {
    if (typeof s !== 'object') return { reason: `${verb ? `${verb}: ` : ''}a state is an object (a solve's, an advance's or a branch's), got ${String(s)}` };
    // (a start with no key, built by hand or by a driver from its own model's arrays, is model's)
    m = s.modelKey === undefined ? model : stateModel(model, s);
    if (!m) return { reason: FOREIGN(verb, s.modelKey) };
  }
  if (controls === null || typeof controls !== 'object') return { model: m, state: s, controls };
  // the kinds the call asks: I or R named switch a terminal to it, V named on one held at I to V
  const want = {};
  for (const t of m.terminals) {
    const now = kindOf(t);
    if (controls.I?.[t.name] !== undefined) { if (now !== 'I') want[t.name] = 'I'; }
    else if (controls.R?.[t.name] !== undefined) { const R = controls.R[t.name], k = R === 0 ? 'V' : ['R', R]; if (!sameKind(k, now)) want[t.name] = k; }
    else if (controls.V?.[t.name] !== undefined && now === 'I') want[t.name] = 'V';
  }
  if (Object.keys(want).length) {
    let m2;
    try {
      m2 = variant(m, want);
    } catch (error) {
      if (error instanceof CarryError) return { reason: `${verb ? `${verb}: ` : ''}${error.message}` };
      throw error;
    }
    if (s) {
      const c = carryBetween(m2, m, s);
      if (!c.ok) return { reason: `${verb ? `${verb}: ` : ''}switching ${Object.keys(want).join(', ')}'s drive: ${c.reason}` };
      s = c.state;
      // (a switch the call itself names restarts the steps with backward Euler, numerically, and the promise
      // holds across it: not said, as it is for a carry onto a new device. A V→I switch is the ordinary way
      // to start a current pulse from a held rest, and would read as if a carry happened)
      warned = c.warnings.filter((w) => w.code !== 'carry.restart');
    }
    m = m2;
  }
  return { model: m, state: s, controls: fillControls(m, controls, s?.controls), warnings: warned };
}

// controls with each terminal they don't name at the state's drive (own: the state's controls), R
// dropped (its kind is the model's now)
export function fillControls(model, controls, own) {
  if (controls === null || typeof controls !== 'object') return controls;
  const out = { ...controls };
  delete out.R;
  if (!own) return out;
  for (const t of model.terminals) {
    if (controls.V?.[t.name] !== undefined || controls.I?.[t.name] !== undefined) continue;
    const key = t.drive === 'I' ? 'I' : 'V', v = own[key]?.[t.name];
    if (v !== undefined) out[key] = { ...out[key], [t.name]: v };
  }
  return out;
}

// --- what each unknown means, apart from its index

// node families: [prefix, regex groups → { node, name }]
const NODE_KEYS = [
  [/^phi@(\d+)$/, (sp, g) => ({ node: +g, name: 'phi' })],
  [/^lam@(\d+)$/, (sp, g) => ({ node: +g, name: 'lam' })],
  [/^eta@(\d+):(\d+)$/, (sp, g, i) => ({ node: +g, name: `eta:${speciesName(sp, +i)}` })],
  [/^(pgate|psurf|pcov)@([^:]+):(\d+):(\d+)$/, (sp, fam, p, q, g) => ({ node: +g, name: `${fam}:${p}:${portPart(sp, p, fam === 'pgate' ? 'gates' : 'surface', +q)}` })],
  [/^plink@([^:]+):(\d+):(\d+)$/, (sp, p, i, g) => ({ node: +g, name: `plink:${p}:${speciesName(sp, +i)}` })],
  [/^(pcap|psurf)@([^:]+):(\d+)$/, (sp, fam, p, g) => ({ node: +g, name: `${fam}:${p}` })],
];
const speciesName = (sp, i) => sp.species[i]?.name ?? `#${i}`;
const portPart = (sp, p, part, q) => { const x = sp.ports.find((pt) => pt.name === p)?.[part]?.[q]; return x?.name ?? `#${q}`; };
const faceName = (sp, f) => sp.faces[f]?.name ?? `face ${f}`;

// a key's meaning: { name, region, w } for a node's (w its fraction along the region), { name } else
function meaningOf(model, key) {
  const sp = model.spec, { grid } = sp;
  // (a Maxwell–Stefan region's volume-averaged velocity on segment s, at the segment's midpoint; its
  // compression, the region's own: features.js mixturePlan)
  let v = /^vel@(\d+)$/.exec(key);
  if (v) {
    const g = +v[1], r = grid.nodeRegion[g], x0 = grid.x[grid.regionStart[r]], len = grid.x[grid.regionEnd[r]] - x0;
    return { name: 'vel', region: sp.regions[r].name, w: (0.5 * (grid.x[g] + grid.x[g + 1]) - x0) / len };
  }
  if ((v = /^compress@(\d+)$/.exec(key))) return { name: `compress:${sp.regions[+v[1]].name}` };
  if ((v = /^pres@(\d+)$/.exec(key))) return { name: `pres:${sp.regions[+v[1]].name}` };
  for (const [re, read] of NODE_KEYS) {
    const m = re.exec(key);
    if (!m) continue;
    const { node, name } = read(sp, ...m.slice(1));
    const r = grid.nodeRegion[node], x0 = grid.x[grid.regionStart[r]], len = grid.x[grid.regionEnd[r]] - x0;
    return { name, region: sp.regions[r].name, w: len > 0 ? (grid.x[node] - x0) / len : 0 };
  }
  let m;
  if ((m = /^V@(.+)$/.exec(key))) return { name: key };
  if ((m = /^port@([^:]+):(\d+)$/.exec(key))) return { name: `port:${m[1]}:${speciesName(sp, +m[2])}` };
  if ((m = /^face@(\d+):N:(\d+)$/.exec(key))) return { name: `face:${faceName(sp, +m[1])}:N:${speciesName(sp, +m[2])}` };
  if ((m = /^gate@(\d+):(\d+)$/.exec(key))) return { name: `gate:${faceName(sp, +m[1])}:${sp.faces[+m[1]]?.gates?.[+m[2]]?.name ?? `#${m[2]}`}` };
  if ((m = /^diffuse@(\d+):(left|right):(\d+)$/.exec(key))) return { name: `diffuse:${faceName(sp, +m[1])}:${m[2]}:${speciesName(sp, +m[3])}` };
  if ((m = /^link@(\d+):(\d+)$/.exec(key))) return { name: `link:${faceName(sp, +m[1])}:${speciesName(sp, +m[2])}` };
  // (a conductor face's surface species, by its name)
  if ((m = /^fsurf@(\d+):(\d+)$/.exec(key))) return { name: `fsurf:${faceName(sp, +m[1])}:${sp.faces[+m[1]]?.surface?.[+m[2]]?.name ?? `#${m[2]}`}` };
  // (an inner plane's adsorbate, by its species: another species on those sites is another amount)
  if ((m = /^ads@(\d+):(left|right)$/.exec(key))) return { name: `ads:${faceName(sp, +m[1])}:${m[2]}:${speciesName(sp, model.layout.species[model.layout.slotOf.get(key)])}` };
  if ((m = /^([A-Za-z]+)@(\d+)(:.*)?$/.exec(key))) return { name: `${m[1]}:${faceName(sp, +m[2])}${m[3] ?? ''}` };
  return { name: key };
}

// per meaning: a node family's old values by region, sorted along it, or a face's or terminal's slot
function meanings(model) {
  const L = model.layout, nodes = new Map(), named = new Map(), of = new Array(L.n);
  for (let s = 0; s < L.n; s++) {
    const m = meaningOf(model, L.keys[s]);
    of[s] = m;
    if (m.region !== undefined) {
      const id = `${m.name}@${m.region}`;
      if (!nodes.has(id)) nodes.set(id, []);
      nodes.get(id).push({ w: m.w, slot: s });
    } else named.set(m.name, s);
  }
  for (const list of nodes.values()) list.sort((a, b) => a.w - b.w);
  return { nodes, named, of };
}
const groupOf = (m) => (m.region !== undefined ? `${m.name}@${m.region}` : m.name);

// a node family's value at fraction w: copied at a node, linear between two, the end's past them
function along(list, w, u, uLo, out) {
  let k = 0;
  while (k < list.length - 1 && list[k + 1].w <= w) k++;
  const a = list[k];
  if (Math.abs(a.w - w) <= 1e-12 || list.length === 1 || w < a.w) { out[0] = u[a.slot]; out[1] = uLo[a.slot]; return a.w === w || Math.abs(a.w - w) <= 1e-12; }
  if (k === list.length - 1) { out[0] = u[a.slot]; out[1] = uLo[a.slot]; return false; }
  const b = list[k + 1];
  if (Math.abs(b.w - w) <= 1e-12) { out[0] = u[b.slot]; out[1] = uLo[b.slot]; return true; }
  const f = (w - a.w) / (b.w - a.w), va = u[a.slot] + uLo[a.slot], vb = u[b.slot] + uLo[b.slot];
  out[0] = va + f * (vb - va); out[1] = 0;
  return false;
}

// --- what a carry would have to invent or destroy, refused by name
function compareDevices(old, now) {
  const os = old.spec, ns = now.spec, names = (xs) => xs.map((x) => x.name);
  const lost = names(os.species).filter((n) => !names(ns.species).includes(n));
  need(!lost.length, `species ${lost.map((n) => `'${n}'`).join(', ')} ${lost.length > 1 ? 'are' : 'is'} gone from the new device: carry would destroy ${lost.length > 1 ? 'their amounts' : 'its amount'} (compile the new device and solve it cold, or keep the species)`);
  const added = names(ns.species).filter((n) => !names(os.species).includes(n));
  need(!added.length, `species ${added.map((n) => `'${n}'`).join(', ')} ${added.length > 1 ? 'are' : 'is'} new: carry would have to invent ${added.length > 1 ? 'their amounts and levels' : 'its amount and levels'} everywhere (compile the new device and solve it cold)`);
  const oldR = names(os.regions), newR = names(ns.regions);
  const goneR = oldR.filter((n) => !newR.includes(n)), newRegions = newR.filter((n) => !oldR.includes(n));
  need(!newRegions.length, `region ${newRegions.map((n) => `'${n}'`).join(', ')} is new${goneR.length ? ` (and ${goneR.map((n) => `'${n}'`).join(', ')} gone: a region is matched by its name)` : ''}: carry would have to invent ${newRegions.length > 1 ? 'their contents' : 'its contents'} (its c0 is a cold start's: compile the new device and solve it cold)`);
  need(!goneR.length, `region ${goneR.map((n) => `'${n}'`).join(', ')} is gone from the new device: carry would destroy what ${goneR.length > 1 ? 'they hold' : 'it holds'}`);
  need(oldR.every((n, r) => newR[r] === n), `the regions are in another order (${newR.join(', ')}, from ${oldR.join(', ')}): a region's faces and contacts are its neighbours', so carry can't map it`);
  const oldP = names(os.ports), newP = names(ns.ports);
  const pAdded = newP.filter((n) => !oldP.includes(n)), pGone = oldP.filter((n) => !newP.includes(n));
  need(!pAdded.length, `port ${pAdded.map((n) => `'${n}'`).join(', ')} is new: carry would have to invent its state (its gates, its surface, its charge)`);
  need(!pGone.length, `port ${pGone.map((n) => `'${n}'`).join(', ')} is gone from the new device: carry would destroy what it holds`);
}

// --- carry

const PROJECT = { rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, maxIterations: 24 };

export function carry(model, state, { from } = {}) {
  try {
    if (!model || !model.layout) return told(undefined, { ok: false, reason: 'carry: a compiled model is required' });
    if (!state || typeof state !== 'object' || !state.u) return told(model.spec, { ok: false, reason: `carry: a state is required (a solve's, an advance's or a branch's), got ${state === null ? 'null' : typeof state}` });
    const own = stateModel(model, state);
    if (own === model) return told(model.spec, { ok: true, state, warnings: [], carried: { same: true } });
    const said = (r) => told(model.spec, r.ok ? r : { ...r, reason: `carry: ${r.reason}` });
    if (own) return said(carryBetween(model, own, state));
    const old = from ? stateModel(from, state) : origin(model, state);
    if (!old) return told(model.spec, { ok: false, reason: `carry: the state's device (its key ${state.modelKey}) is not one this device was made from by regrid, edit or a drive's variant (or is one no longer held): pass it, carry(model, state, { from: itsModel })` });
    const shaped = inSection(old, model);
    return said(carryBetween(keptDrive(model, old, shaped), old, state, shaped));
  } catch (error) {
    if (error instanceof CarryError) return told(model?.spec, { ok: false, reason: `carry: ${error.message}` });
    throw namedError(model?.spec, error);
  }
}

// Onto another device, each terminal keeps the kind of drive the state's device held it at (I; V behind R,
// its R), as a call that names nothing keeps it: the variant of model's family that holds it so. A terminal
// model itself switched (a variant given by hand) keeps model's kind. (Onto model's root kind, a state held
// at I would come back held at its V, and kit check()'s grid item would read a false FAIL at every open
// circuit.)
function keptDrive(model, old, shaped = old) {
  const root = familyOf(model).root, kinds = {};
  model.terminals.forEach((t, k) => {
    const ot = old.terminals.find((q) => q.name === t.name);
    // (a series R onto a new cross-section: the same resistance per area, R·A, so R/scale in its new
    // units, a total's: inSection)
    const kept = ot && (ot.drive === 'R' ? ['R', sameR(t, ot, sectionScale(old, shaped, t.name)) ? t.R : ot.R / sectionScale(old, shaped, t.name)] : kindOf(ot));
    if (ot && sameKind(kindOf(t), kindOf(root.terminals[k])) && !sameKind(kept, kindOf(t))) kinds[t.name] = kept;
  });
  return Object.keys(kinds).length ? variant(model, kinds) : model;
}

// A state of old onto model (the contract's rules). Kinds alone (old and model one family's, the
// same definition otherwise): rule 5, exact. shaped: old in model's cross-section (inSection).
function carryBetween(model, old, state, shaped = old) {
  try {
    return carryRun(model, old, state, shaped);
  } catch (error) {
    if (error instanceof CarryError) return { ok: false, reason: error.message, warnings: [] };
    throw error;
  }
}

// Across a temperature change (an edit of T) a state means its composition and its potentials in volts,
// not its unknowns, which are in thermal units (η = μ̄/RT, φ̂ = φ/V_T): copied as they are, a salt beside
// its bath would come out at another concentration, and every frame after a temperature slider's edit
// would be a diffusion from the bath. So each node keeps its ζ = η − zφ̂ − μ°/RT (its composition), φ and a
// terminal's V keep their volts, and the level is rebuilt with the new material's μ° (which move with T
// for the kit's aqueous data). Gates and rates keep their values; what a composition can't carry (a
// statistics model's excess, a Maxwell–Stefan mixture) is refused below.
function atTemperature(old, model, state, oldDrive, s) {
  const OL = old.layout, u = new Float64Array(OL.n), acc = new Float64Array(2), cannot = [];
  const sp = old.spec, next = model.spec, { grid } = sp;
  const nextSpecies = sp.species.map(({ name }) => next.speciesIndex.get(name));
  const mu0At = (spec, reg, i, x) => {
    const grade = reg.grade?.[i]?.mu0;
    return grade ? profileAt(grade, x) : spec.materials[reg.material].mu0[i];
  };
  const cRefAt = (spec, reg, i, x) => { const grade = reg.grade?.[i]?.cRef; return grade ? profileAt(grade, x) : spec.materials[reg.material].cRef[i]; };
  // what a level gains at a kept concentration: μ°/RT's change, and ln c_ref's (ζ = ln c/c_ref)
  const mu0Shift = (g, i) => {
    const r = grid.nodeRegion[g], before = sp.regions[r], after = next.regions[r];
    const x = grid.x[g], x0 = grid.x[grid.regionStart[r]], nx0 = next.grid.x[next.grid.regionStart[r]];
    const nx = nx0 + ((x - x0) / before.length) * after.length;
    return (mu0At(next, after, nextSpecies[i], nx) - mu0At(sp, before, i, x)) / model.RT + Math.log(cRefAt(sp, before, i, x) / cRefAt(next, after, nextSpecies[i], nx));
  };
  // At a Donnan tie the tied ions share one level, so the jump in thermal units is
  // (ζ_L − ζ_R + (μ°_L − μ°_R)/RT)/z and moves with T and μ°; kept in volts, the far side's levels would
  // meet the near side's nowhere. Its change beyond the old volts goes to each region after the face.
  const zetaAt = (g, i) => {
    const st = OL.stores.find((q) => q.box === g && q.species === i && !q.isotherm && q.law === ideal);
    return st ? affine(st.inputs[0], state.u, state.uLo, oldDrive, acc) : NaN;
  };
  const offset = new Float64Array(sp.regions.length);
  sp.faces.forEach((fc, f) => {
    offset[f + 1] = offset[f];
    if (fc.structure !== 'donnan') return;
    const i = fc.links.findIndex((l, q) => l === 'equilibrium' && sp.species[q].z !== 0);
    if (i < 0) return;
    const left = grid.regionEnd[f], right = grid.regionStart[f + 1];
    const d = ((1 - s) * (zetaAt(left, i) - zetaAt(right, i)) + mu0Shift(left, i) - mu0Shift(right, i)) / sp.species[i].z;
    if (Number.isFinite(d)) offset[f + 1] += d;
  });
  const regionOfSlot = (r) => { const node = OL.node?.[r]; return node >= 0 ? grid.nodeRegion[node] : -1; };
  // (a level's own store: a diffuse layer's excess on the same row is its isotherm's, an equilibrium
  // of the state at either T, and follows)
  const storesOf = new Map();
  for (const st of OL.stores) if (st.row >= 0 && st.row < OL.n && !st.isotherm) { if (!storesOf.has(st.row)) storesOf.set(st.row, []); storesOf.get(st.row).push(st); }
  const conductorNode = (key) => { const m = /^eta@(\d+):/.exec(key); return m && old.spec.materials[old.spec.regions[old.spec.grid.nodeRegion[+m[1]]].material].conductor; };
  for (let r = 0; r < OL.n; r++) {
    const v = state.u[r] + state.uLo[r], kind = OL.kind[r];
    if (kind === 'V') { u[r] = v * s; continue; }
    if (kind === 'phi') { const g = regionOfSlot(r); u[r] = v * s + (g >= 0 ? offset[g] : 0); continue; }
    if (kind !== 'level') {
      if (kind === 'velocity' || kind === 'compression' || kind === 'pressure') cannot.push(r);
      u[r] = v;
      continue;
    }
    const list = storesOf.get(r);
    if (!list) { if (conductorNode(OL.keys[r])) u[r] = v * s; else cannot.push(r); continue; }
    const plain = (st) => [ideal, coverageStore, tableStore].includes(st.law) && st.inputs.length === 1 && !st.inputs[0].drive.length && st.inputs[0].form.slots.every((q) => q === r || OL.kind[q] === 'phi');
    // (a level two edges share, a shared tie's across a face, is either side's: with the jump's offset
    // their two readings agree)
    if (!list.every(plain)) { cannot.push(r); continue; }
    const st = list[0], zeta = affine(st.inputs[0], state.u, state.uLo, oldDrive, acc), z = sp.species[OL.species[r]]?.z ?? 0;
    const shift = st.law === ideal ? mu0Shift(st.box, st.species) : 0;
    u[r] = zeta + s * (v - zeta) + z * offset[grid.nodeRegion[st.box]] + shift;
  }
  need(!cannot.length, `a carry across a temperature change (${old.spec.T} K to ${old.spec.T / s} K) keeps each node's composition and its potentials in volts, and can't for ${cannot.slice(0, 3).map((r) => named(old.spec, OL.keys[r])).join('; ')}${cannot.length > 3 ? ` and ${cannot.length - 3} more` : ''} (under a statistics model, whose excess moves with T, or a Maxwell–Stefan mixture's: planned): solve the edited device afresh`);
  return u;
}

function carryRun(model, old, state, shaped = old) {
  const L = model.layout, OL = old.layout, warnings = [];
  need(state.u instanceof Float64Array && state.uLo instanceof Float64Array && state.u.length === OL.n && state.uLo.length === OL.n, 'the state\'s unknowns don\'t match its own device');
  const switchOnly = familyOf(model) === familyOf(old);
  if (!switchOnly) compareDevices(old, model);
  const oldDrive = state.driveSample instanceof Float64Array ? state.driveSample : old.driveSample(state.controls ?? {});
  const from = meanings(old), to = meanings(model);
  // (across a temperature change, the old state in the new T's units: atTemperature, above; its
  // carried error, a measure in the old units, is dropped, as a lost estimate. The old device's own
  // readings below (its amounts, its charges) read the state as it was)
  const sT = switchOnly ? 1 : old.spec.T / model.spec.T;
  const src = sT === 1 ? state : { u: atTemperature(old, model, state, oldDrive, sT), uLo: new Float64Array(OL.n) };
  const scaledDrive = (j) => (sT !== 1 && old.terminals[j].drive !== 'I' ? oldDrive[j] * sT : oldDrive[j]);
  if (sT !== 1) state = { ...state, carried: undefined };
  const u = new Float64Array(L.n), uLo = new Float64Array(L.n), two = new Float64Array(2);
  // (advance's carried error, mapped as the unknowns are: rule 6)
  const was = state.carried, E = was?.E instanceof Float64Array && was.E.length === OL.n ? new Float64Array(L.n) : null;
  const noLo = E && new Float64Array(OL.n), twoE = new Float64Array(2);
  // (and where the promise began, each potential's start and largest excursion: advance's head. A terminal
  // voltage the old device held as a drive starts its excursion here, from its drive)
  // (its largest motion against each terminal's V and against the ground, row by row, a column a terminal and
  // the ground's last: mapped by the terminal's name, and each column as the unknowns are)
  const oRef = old.terminals.length + 1, nRef = model.terminals.length + 1;
  const was2 = E && was.excursion?.from instanceof Float64Array && was.excursion.from.length === OL.n && was.excursion.refs instanceof Float64Array && was.excursion.refs.length === oRef &&
    was.excursion.most instanceof Float64Array && was.excursion.most.length === OL.n * oRef ? was.excursion : null;
  const exFrom = was2 && new Float64Array(L.n), exMost = was2 && new Float64Array(L.n * nRef), exRefs = was2 && new Float64Array(nRef);
  // (each new terminal's column in the old, by name; a terminal the old device didn't have leaves the excursion
  // behind, and the next advance measures it afresh)
  const colOf = was2 && Array.from({ length: nRef }, (_, t) => (t === nRef - 1 ? oRef - 1 : old.terminals.findIndex((q) => q.name === model.terminals[t].name)));
  const cols = was2 && colOf.map((j) => (j < 0 ? null : Float64Array.from({ length: OL.n }, (_, o) => was2.most[o * oRef + j])));
  if (was2) colOf.forEach((j, t) => { exRefs[t] = j >= 0 ? was2.refs[j] : NaN; });
  let exact = true;
  const invented = [];
  for (let s = 0; s < L.n; s++) {
    const m = to.of[s];
    if (m.region !== undefined) {
      const list = from.nodes.get(groupOf(m));
      if (!list) { invented.push(L.keys[s]); continue; }
      if (!along(list, m.w, src.u, src.uLo, two)) exact = false;
      u[s] = two[0]; uLo[s] = two[1];
      if (E) { along(list, m.w, was.E, noLo, twoE); E[s] = twoE[0]; }
      if (was2) { along(list, m.w, was2.from, noLo, twoE); exFrom[s] = twoE[0]; cols.forEach((c, t) => { if (c) { along(list, m.w, c, noLo, twoE); exMost[s * nRef + t] = twoE[0]; } }); }
      continue;
    }
    const o = from.named.get(m.name);
    if (o !== undefined) { u[s] = src.u[o]; uLo[s] = src.uLo[o]; if (E) E[s] = was.E[o]; if (was2) { exFrom[s] = was2.from[o]; cols.forEach((c, t) => { if (c) exMost[s * nRef + t] = c[o]; }); } continue; }
    const tv = /^V@(.+)$/.exec(L.keys[s]);
    const t = tv ? old.terminals.findIndex((q) => q.name === tv[1]) : -1;
    if (t >= 0) { u[s] = scaledDrive(t); uLo[s] = 0; if (was2) exFrom[s] = scaledDrive(t); continue; } // (a terminal the old device held at V: its drive)
    invented.push(L.keys[s]);
  }
  need(!invented.length, `the new device has ${invented.slice(0, 4).map((k) => named(model.spec, k)).join('; ')}${invented.length > 4 ? ` and ${invented.length - 4} more` : ''}, which the state has nothing to say about: carry would have to invent ${invented.length > 1 ? 'them' : 'it'}`);
  // (what the old device held that the new has no place for: a closed amount there would be lost)
  if (!switchOnly) {
    const kept = new Set(to.of.map(groupOf));
    const lost = [...new Set(from.of.map(groupOf))].filter((g) => !kept.has(g) && !g.startsWith('V@'));
    need(!lost.length, `the old device's ${lost.slice(0, 4).map((g) => JSON.stringify(g)).join(', ')} ${lost.length > 1 ? 'have' : 'has'} no place in the new one: carry would destroy ${lost.length > 1 ? 'them' : 'it'}`);
  }

  // the drive by terminal name: each terminal's own value, its kind the new device's (rule 5)
  const drive = Float64Array.from(model.terminals, (t, k) => {
    const j = old.terminals.findIndex((q) => q.name === t.name), ot = old.terminals[j];
    if (j < 0) return model.driveSample({})[k];
    // (a current onto a new cross-section: the same current density, so a total scaled with the
    // terminal's area, inSection; a voltage is a voltage)
    const kind = t.drive, was = ot.drive, scale = sectionScale(old, shaped, t.name), here = scaledDrive(j) * (was === 'I' ? scale : 1);
    if (kind === was && (kind !== 'R' || sameR(t, ot, scale))) return here;
    // a terminal switched: the state's own drive in the new kind
    const VT = model.VT, Vhat = was === 'V' ? here : src.u[OL.slotOf.get(`V@${t.name}`)] + src.uLo[OL.slotOf.get(`V@${t.name}`)];
    const I = currentOf(old, state, t.name) * scale; // A/m² into the device (a total, through a cross-section)
    if (kind === 'I') return I / FARADAY;
    if (kind === 'V') return Vhat;
    return Vhat + (I * t.R) / VT; // (behind R: the source that drives the state's current through it)
  });

  let out = { u, uLo }, laws = [], whole = null;
  if (switchOnly) {
    // rule 5: nothing moves
  } else {
    // (a floating conductor keeps its charge, not its level, though its carrier's stretch is open
    // through its face's reactions: they pass no impulse. Its level kept, a floating Pt's Stern
    // capacitance doubled doubled its charge: restoreCharges)
    const levels = openRows(model);
    for (const { rows } of floatingConductors(model)) for (const row of rows) levels[row] = 0;
    const had = oldAmountsOf(model, shaped, state, oldDrive, from, to);
    const total = ledgerOf(model, shaped, had, to), { conserved, driven } = keptOf(model);
    laws = conserved.map(total);
    whole = total;
    if (!(driven.length && exact && sameReadings(model, shaped, had.ows, u, uLo, drive))) {
      const groups = driven.length ? groupsOf(model) : null, charges = driven.length ? chargeTargets(model, total) : null;
      // the laws, read off the state put on the rows with each of moves' slots shifted by y
      const asked = groups ? groups.laws.map((g) => ({ ...g, ...total(g.w) })) : [], moves = groups ? movesOf(groups, asked, total) : [];
      let last = null;
      const kept = new Set(groups?.pinned.map((t) => L.terminalSlot[t]));
      const put = (y) => {
        const at = { u: Float64Array.from(u), uLo: Float64Array.from(uLo) };
        // (φ̂, and each V̂ the projection sets, from the trial before, φ̂ lifted with a medium's levels: from the mapped one a trial can
        // fail a hair from the answer)
        if (last) for (let q = 0; q < L.n; q++) if (L.kind[q] === 'phi' || (L.kind[q] === 'V' && !kept.has(q))) { at.u[q] = last.u[q]; at.uLo[q] = last.uLo[q]; }
        moves.forEach(({ dirs, phi }, i) => {
          if (y[i]) for (const [slot, x] of dirs) { two[0] = at.u[slot]; two[1] = at.uLo[slot]; addTerm(two, 1, x * y[i], 0); at.u[slot] = two[0]; at.uLo[slot] = two[1]; }
          for (const slot of phi) at.u[slot] += y[i] - (last?.y[i] ?? 0);
        });
        restoreAmounts(model, had, total, at.u, at.uLo, drive, to);
        restoreCharges(model, shaped, state, oldDrive, at.u, at.uLo, drive, from, to, levels);
        const done = project(model, at.u, at.uLo, drive, levels, charges, groups && new Map(groups.pinned.map((t) => [t, at.u[L.terminalSlot[t]] + at.uLo[L.terminalSlot[t]]])));
        last = { ...done, y };
        if (!asked.length) return { done, worst: 0 };
        const { amounts } = stateFacts(L, model.facts, evaluate(model, done.u, done.uLo, drive, sample(model).ws));
        const shortOf = ({ w, total: was }) => { two[0] = was; two[1] = 0; for (const [q, x] of w) addTerm(two, -x, amounts[q], 0); return two[0] + two[1]; }, short = Float64Array.from(asked, shortOf);
        return { done, short, of: Float64Array.from(moves, shortOf), worst: short.reduce((m, v, i) => Math.max(m, Math.abs(v) / (asked[i].gross || Number.MIN_VALUE)), 0) };
      };
      const met = meetLaws(put, moves);
      if (met.worst > LAW_KEPT) {
        const i = asked.reduce((m, g, k) => (Math.abs(met.short[k]) / g.gross > Math.abs(met.short[m]) / asked[m].gross ? k : m), 0), unit = model.spec.geometry.type === 'planar' ? 'mol/m²' : 'mol', at = (x) => Number(x.toPrecision(5)).toExponential();
        need(false, `the new device can't be put at the amounts the state holds: ${amountLabels(model)(asked[i].w).label} is ${at(asked[i].total)} ${unit} in the state, and the nearest the carry comes is ${at(asked[i].total - met.short[i])}. Solve the new device afresh, from no state, or make the change in smaller steps`);
      }
      out = met.done;
    }
  }
  // the laws' targets: the carried state's own amounts, by the new drive's conserved combinations
  const ws = evaluate(model, out.u, out.uLo, drive, sample(model).ws);
  const { amounts } = stateFacts(L, model.facts, ws);
  const targets = Float64Array.from(model.drive().conserved, (w) => {
    two.fill(0);
    for (const [s, x] of w) if (x) addTerm(two, x, amounts[s], 0);
    return two[0] + two[1];
  });
  if (state.history?.step !== undefined) warnings.push({ code: 'carry.restart', message: `the state's transient history (its last step, ${state.history.step} s) is not carried${switchOnly ? ' across a switch of a drive\'s kind' : ' onto a new device'}: the next advance starts with a backward-Euler step` });
  const steady = switchOnly && state.status === 'steady';
  // (a carried state's terminal currents: its own, the Shockley–Ramo reading on the new device; a
  // switch's, the state's readings as they were, by name)
  let terminals;
  if (switchOnly) {
    if (state.terminals) terminals = Object.fromEntries(model.terminals.filter((t) => state.terminals[t.name]).map((t) => [t.name, { ...state.terminals[t.name] }]));
  } else {
    const read = currentsAt(model, out.u, out.uLo, drive);
    if (read.why) warnings.push({ code: 'carry.current', message: `the carried state's terminal currents can't be read on the new device (${read.why}): they are NaN until a solve or a step` });
    terminals = read.terminals;
  }
  // rule 2b: each conserved total against the old state's, named and summed as r.amounts has it (a node's immobile
  // stores with the others of their name), and the species in those that moved
  // (and against the device's ions, 1e-3 of them: a plate's own charge, a law where it blocks, may be a rounded zero)
  let ions = 0;
  if (laws.length) for (const st of L.stores) if (st.charge) ions += Math.abs(st.charge * ws.amount[st.index]);
  const byName = new Map(), madeOrLost = new Set(), words = laws.length ? amountLabels(model) : null;
  for (const { w, total, gross } of laws) {
    two.fill(0);
    let size = 0;
    for (const [q, x] of w) if (x) { addTerm(two, x, amounts[q], 0); size += Math.abs(x * amounts[q]); }
    const after = two[0] + two[1], moved = !(Math.abs(after - total) <= LAW_KEPT * Math.max(gross, size, 1e-3 * ions)), { label, single } = words(w), name = `${single ? 'node:' : 'whole:'}${label}`;
    if (!byName.has(name)) byName.set(name, { label, single, nodes: 0, before: 0, after: 0, moved: false });
    const e = byName.get(name);
    e.nodes++; e.before += total; e.after += after; e.moved ||= moved;
    if (moved) for (const [q, x] of w) if (x && q < model.facts.ns) madeOrLost.add(speciesName(model.spec, L.species[model.facts.stretches.lists[q][0]]));
  }
  const part = ({ before, after }) => Math.abs((after - before) / (before || Number.MIN_VALUE));
  const amountsMoved = [...byName.values()].filter((e) => e.moved).map(({ label, single, nodes, before, after }) => ({ what: single ? summedLabel(label, nodes) : label, before, after })).sort((x, y) => part(y) - part(x));
  // rule 3 at a held voltage: each terminal's stored charge as Gauss makes it, recorded where it moved
  const charges = {};
  if (!switchOnly) {
    const ows = evaluate(shaped, state.u, state.uLo, oldDrive, sample(shaped).ws);
    let gross = 0;
    for (const st of L.stores) if (st.charge) gross += Math.abs(st.charge * ws.amount[st.index]);
    const moved = [];
    model.terminals.forEach((t, k) => {
      const j = old.terminals.findIndex((q) => q.name === t.name);
      if (j < 0) return;
      const before = FARADAY * ows.Q[j], after = FARADAY * ws.Q[k];
      // (past 1e-9 of the larger of its own charge and the device's gross charge: an ohmic contact's
      // box, 1.4e-13 C/m² in a diode whose charges are 6e-3, moves 2e-16 on a regrid, unsaid)
      const floor = 1e-9 * Math.max(Math.abs(before), Math.abs(after), FARADAY * gross);
      if (Math.abs(after - before) <= floor) return;
      // (driven by a current or behind R, what a terminal keeps is its whole charge, the ions in its boxes with it:
      // a pinned plate's own share follows its end box. Anything else that moved is a carry's fault, never a
      // word about the physics)
      if (t.drive !== 'V') {
        const { total: was, gross: size } = whole([[model.facts.ns + k, 1]]), is = amounts[model.facts.ns + k];
        need(uncharged(model, k) || groupsOf(model).pinned.includes(k) || Math.abs(is - was) <= LAW_KEPT * Math.max(size, Math.abs(is)) + floor / FARADAY, `${t.name}'s stored charge (${FARADAY * was} → ${FARADAY * is} ${model.spec.geometry.type === 'planar' ? 'C/m²' : 'C'}, the ions in its boxes with it) moved, though it is driven by a current or behind R, which keeps it: the carry couldn't keep it`);
        return;
      }
      charges[t.name] = { before, after }; moved.push(t.name);
    });
    const unit = model.spec.geometry.type === 'planar' ? 'C/m²' : 'C';
    if (moved.length) {
      const fixedOld = fixedCharges(shaped, ows), fixedNew = fixedCharges(model, ws);
      const changed = [...fixedNew].filter(([r, q]) => fixedOld.has(r) && !(Math.abs(q - fixedOld.get(r)) <= 1e-9 * Math.max(Math.abs(q), Math.abs(fixedOld.get(r)))));
      const at = (x) => Number(x.toPrecision(4)).toExponential();
      // (an edit's moved charge is matched by what the open stretches gained or lost, their levels kept
      // (rule 2): their reservoirs supplied it at once, where the device would have taken a transient)
      const regridOnly = sameButGrid(old.definition, model.definition);
      const supplied = regridOnly ? [] : suppliedAtOnce(model, ws, shaped, ows).filter(([name]) => !madeOrLost.has(name));
      const amountUnit = unit === 'C' ? 'mol' : 'mol/m²';
      warnings.push({
        code: 'carry.charge', terminals: charges,
        message: `the carry moved the stored charge of ${moved.map((n) => `${n} (${at(charges[n].before)} → ${at(charges[n].after)} ${unit})`).join(', ')}, held at a voltage: its charge is what Gauss makes of the carried state, not kept${changed.length ? `; region ${changed.map(([r, q]) => `'${r}''s fixed charge goes from ${at(fixedOld.get(r))} to ${at(q)} ${unit}`).join(', ')} while its sealed amounts are kept, so the difference is its net charge, held against the terminals (a cold start of the new device would neutralize it with c0)` : regridOnly ? ' (a regrid moves a charge profile by its grid error)' : ''}${supplied.length ? `; the stretches open to a reservoir keep their levels in a carry, so their reservoirs supplied ${supplied.map(([name, d]) => `${name} ${d > 0 ? '+' : ''}${at(d)}`).join(', ')} ${amountUnit} at once, and the transient that would bring it (the charge flowing through the device to its new place) is skipped: to see it, advance the state from before the edit under a drive that makes the change (a gate written as two ports, the part removed stepped to its zero-charge voltage)` : ''}`,
      });
    }
  }
  if (amountsMoved.length) {
    const unit = model.spec.geometry.type === 'planar' ? 'mol/m²' : 'mol', at = (x) => Number(x.toPrecision(5)).toExponential();
    const by = ({ before, after }) => { const p = 100 * Math.abs((after - before) / before); return p >= 1e-4 && p < 1e4 ? ` (${Number(p.toPrecision(2))}% ${Math.abs(after) > Math.abs(before) ? 'more' : 'less'})` : ''; };
    const many = amountsMoved.length > 1, message = `${amountsMoved.map((m) => `${m.what} went from ${at(m.before)} to ${at(m.after)} ${unit}${by(m)}`).join('; ')}. No process in the device can do that: the carry made or lost the difference, and a solve or an advance from this state keeps the new amount${many ? 's' : ''}. To have the right one${many ? 's' : ''}, solve the new device afresh, from no state`;
    const charged = warnings.find((w) => w.code === 'carry.charge');
    if (charged) Object.assign(charged, { amounts: amountsMoved, message: `${charged.message}. It also changed what the device conserves: ${message}` });
    else warnings.push({ code: 'carry.amount', amounts: amountsMoved, message: `the carry changed what the device conserves: ${message}` });
  }
  const next = {
    modelKey: model.key, u: out.u, uLo: out.uLo, targets, driveSample: drive, controls: model.controlsOf(drive),
    status: steady ? 'steady' : 'carried', ...(state.time !== undefined && { time: state.time }),
    ...(steady && state.certified && { certified: state.certified }), ...(terminals && { terminals }),
    // (rule 4: Gauss's stable form, where the state's steps were in it)
    ...(!steady && state.history?.gaussFirst === true && { history: { gaussFirst: true } }),
    // (a switch moves nothing, so each carried Gauss row keeps the allowance its residual came with,
    // advance.js state.gaussAllowance, by key; a projection sets the rows absolutely, and brings none.
    // Dropped, a switch at a point of zero charge would refuse the state it was handed)
    ...(switchOnly && state.gaussAllowance instanceof Float64Array && state.gaussAllowance.length === OL.n && {
      gaussAllowance: Float64Array.from(L.keys, (k) => (OL.slotOf.has(k) ? state.gaussAllowance[OL.slotOf.get(k)] : 0)) }),
    ...(E ? { carried: { E, efolds: was.efolds ?? 0, ...(was2 && !colOf.includes(-1) && { excursion: { from: exFrom, refs: exRefs, most: exMost } }), ...(was.capped && { capped: true }) } } : was?.lost ? { carried: { lost: was.lost } } : was?.unpromised && { carried: { unpromised: true } }),
  };
  return { ok: true, state: next, warnings, carried: { exact: switchOnly || exact, switched: switchOnly, ...(Object.keys(charges).length && { charges }) } };
}

// each terminal's current at a state of model (A/m², into the device), the drive held still: the
// step's Shockley–Ramo reading (state-current.js), as advance reads a step's; { terminals } or
// { terminals of NaN, why }
const READ = { rowTol: 2e-13, levelTol: 2e-14, balanceTol: 1e-8 };
function currentsAt(model, u, uLo, drive) {
  const x = sample(model), nt = model.terminals.length;
  x.u.set(u); x.uLo.set(uLo); x.V.set(drive);
  evaluate(model, x.u, x.uLo, x.V, x.ws);
  const into = new Float64Array(nt).fill(NaN), parts = { conduction: new Float64Array(nt).fill(NaN), displacement: new Float64Array(nt).fill(NaN) };
  let why = null, sc = null, eqn = null;
  // (the equation leases the model's symbolic part, released however this returns: held, every equation after
  // it on the model would rebuild the part and its reading's form, most of a carry's time, and so would each
  // advance call on a carried device)
  try {
    try {
      eqn = stepEquation(model, model.drive(), storagePlan(model), READ, { iterations: 0, factorizations: 0 });
      sc = stateCurrent(model, eqn);
      const r = sc.refresh(x);
      if (!r.usable) why = r.why ?? 'its reading is unusable here';
      else sc.read(x, into, null, parts);
    } catch (error) {
      why = error.message;
    }
    const terminals = Object.fromEntries(model.terminals.map((t, k) => [t.name, { current: into[k], conduction: parts.conduction[k], displacement: parts.displacement[k], ...(sc && !why && { currentResolution: sc.rounding(x, k) }) }]));
    return { terminals, ...(why && { why }) };
  } finally {
    eqn?.release();
  }
}

// each region's fixed charge (C/m², by name): its stores with no inputs ('fixed@g'), as evaluated
// each species' amount over the device, summed from its stores (mol/m², or mol through a cross-section)
function speciesAmounts(model, ws) {
  const out = new Map(), names = model.spec.species;
  for (const st of model.layout.stores) if (st.of === 'species' && st.species >= 0) {
    const name = names[st.species].name;
    out.set(name, (out.get(name) ?? 0) + ws.amount[st.index]);
  }
  return out;
}
// what a carry made or took of each species (new less old, its sealed amounts kept to rounding: the
// open stretches' change), past 1e-9 of the species' amount: [[name, change]]
function suppliedAtOnce(model, ws, old, ows) {
  const before = speciesAmounts(old, ows), after = speciesAmounts(model, ws);
  return [...after].filter(([name, a]) => before.has(name) && !(Math.abs(a - before.get(name)) <= 1e-9 * Math.max(Math.abs(a), Math.abs(before.get(name)))))
    .map(([name, a]) => [name, a - before.get(name)]);
}
// whether two definitions differ only in their grids (a regrid's pair)
function sameButGrid(a, b) {
  const strip = (def) => JSON.stringify({ ...def, grid: undefined, regions: def.regions?.map((r) => (r && typeof r === 'object' ? { ...r, grid: undefined } : r)) });
  return strip(a) === strip(b);
}

function fixedCharges(model, ws) {
  const out = new Map(), { grid, regions } = model.spec;
  for (const st of model.layout.stores) {
    const m = /^fixed@(\d+)$/.exec(st.id ?? '');
    if (!m) continue;
    const r = regions[grid.nodeRegion[+m[1]]].name;
    out.set(r, (out.get(r) ?? 0) + FARADAY * st.charge * ws.amount[st.index]);
  }
  return out;
}

// a terminal's current at a state (A/m², into the device): its readout
function currentOf(model, state, name) {
  const I = solution(model, state).terminals[name]?.current;
  need(Number.isFinite(I), `terminal ${name}'s current at the state isn't finite (${I})`);
  return I;
}

// --- the places a species' amount is spread over, box by box: a region's, a port's surface along its window. still:
// the places whose boxes pass nothing to each other (a species with no D there, a port's surface)
const placeName = (model, st) => `eta:${speciesName(model.spec, st.species)}@${model.spec.regions[model.spec.grid.nodeRegion[st.box]].name}`;
// { places: name → its boxes in order [{ box, row, lo, hi, amount }], still, boxOf(store) }: each box's extent the share
// of the place's measure (a region's volume) before and past it, 0 to 1; amount two words, to be summed into
function placesOf(model, means) {
  const L = model.layout, { regions, materials, grid } = model.spec, places = new Map(), still = new Set(), at = new Map();
  for (const st of L.stores) {
    if (st.of !== 'species' || st.isotherm || !(st.box >= 0) || !(st.measure > 0)) continue;
    const m = /^port:/.test(st.record) && st.row < L.n ? means.of[st.row] : null;
    const name = /^region:/.test(st.record) ? placeName(model, st) : m?.region !== undefined ? groupOf(m) : null;
    if (name === null) continue;
    if (!places.has(name)) {
      places.set(name, []);
      const mat = materials[regions[grid.nodeRegion[st.box]].material];
      if (m || (!mat.ms && !(mat.D[st.species] > 0))) still.add(name);
    }
    const b = { box: st.box, row: st.row, measure: st.measure, lo: 0, hi: 0, amount: new Float64Array(2) };
    places.get(name).push(b);
    at.set(st, b);
  }
  for (const boxes of places.values()) {
    boxes.sort((a, b) => a.box - b.box);
    let sum = 0;
    const total = boxes.reduce((v, b) => v + b.measure, 0);
    boxes.forEach((b, k) => { b.lo = sum / total; sum += b.measure; b.hi = k === boxes.length - 1 ? 1 : sum / total; });
  }
  return { places, still, boxOf: (st) => at.get(st) };
}

// Adds to two the old amount that lies in those of the new boxes take(b) picks: all of it where it picks them
// all, else each old box's spread evenly over the new boxes it overlaps.
function addShare(two, was, now, take) {
  if (now.every(take)) { for (const o of was) addTerm(two, 1, o.amount[0], o.amount[1]); return; }
  let first = 0;
  for (const b of now) {
    while (first < was.length - 1 && was[first].hi <= b.lo) first++;
    if (!take(b)) continue;
    for (let k = first; k < was.length && was[k].lo < b.hi; k++) {
      const o = was[k], part = Math.min((Math.min(b.hi, o.hi) - Math.max(b.lo, o.lo)) / (o.hi - o.lo), 1);
      if (part > 0) addTerm(two, part, o.amount[0], o.amount[1]);
    }
  }
}

// The closed stretches that stand still, each one box's ideal store (a trap's, a fixed ion's: one a node), shifted by
// ln(target/amount) each and taken from closed: nothing else there moves, and nothing else reads their levels
// (so rule 2's solve isn't a column and a row for each).
function shiftAlone(model, closed, neutral, u, uLo, drive) {
  const L = model.layout, readers = new Map(), ws = sample(model).ws, two = new Float64Array(2);
  for (const st of L.stores) for (const q of st.inputs) for (const slot of q.form.slots) {
    if (!readers.has(slot)) readers.set(slot, new Set());
    readers.get(slot).add(st);
  }
  const alone = [];
  for (let k = closed.length - 1; k >= 0; k--) {
    const { s, target, rows, still } = closed[k], [st, more] = still && rows.length === 1 && model.facts.stretches.lists[s].length === 1 ? readers.get(rows[0]) ?? [] : [];
    if (!st || more || st.law !== ideal || st.row !== rows[0] || !(target > 0) || st.inputs[0].form.slots.some((q) => neutral.has(q))) continue;
    alone.push({ st, row: rows[0], target });
    closed.splice(k, 1);
  }
  for (let it = 0; alone.length && it < 8; it++) {
    evaluate(model, u, uLo, drive, ws);
    let met = true;
    for (const { st, row, target } of alone) {
      const a = ws.amount[st.index];
      need(a > 0 && a < Infinity, `the amount of ${named(model.spec, L.keys[row])} in the new device is ${a}: its level can't be shifted to keep ${target}`);
      if (Math.abs(a - target) <= (64 + Math.abs(Math.log(target / st.params[0]))) * Number.EPSILON * target) continue; // (its level to an ulp of itself)
      met = false;
      two[0] = u[row]; two[1] = uLo[row];
      addTerm(two, 1, Math.log(target / a), 0);
      u[row] = two[0]; uLo[row] = two[1];
    }
    if (met) return;
  }
  need(!alone.length, `restoring the amounts of ${alone.slice(0, 3).map(({ row }) => named(model.spec, L.keys[row])).join(', ')} did not converge`);
}

// The old state's amounts: ows, its stores as evaluated; byGroup, what each region and species, face or conductor
// held, summed by what its rows mean (a held box's too, its readback's species at its node: a bath's edge box is the
// region's, and a bath replaced by a seal keeps what it held); was and now, the two devices' places, the old
// one's boxes with their amounts (a diffuse layer's excess its edge box's).
function oldAmountsOf(model, old, state, oldDrive, from, to) {
  const OL = old.layout, ows = evaluate(old, state.u, state.uLo, oldDrive, sample(old).ws), was = placesOf(old, from), now = placesOf(model, to), byGroup = new Map();
  const heldGroup = (rb) => (rb.kind === 'supply' && rb.node >= 0 ? groupOf(meaningOf(old, rb.key)) : null);
  for (const st of OL.stores) {
    let g = null;
    if (st.row >= 0 && st.row < OL.n && OL.rowKind[st.row] === 'balance') g = groupOf(from.of[st.row]);
    else if (st.row >= OL.n && st.of === 'species') g = heldGroup(OL.readbacks[st.row - OL.n]);
    if (g === null) continue;
    if (!byGroup.has(g)) byGroup.set(g, new Float64Array(2));
    addTerm(byGroup.get(g), 1, ows.amount[st.index], 0);
    const box = was.boxOf(st) ?? (st.isotherm ? was.places.get(placeName(old, st))?.find((x) => x.box === st.box) : null);
    if (box) addTerm(box.amount, 1, ows.amount[st.index], 0);
  }
  return { ows, byGroup, was, now };
}

// The old state read by place: (w) → { w, total, gross }, a combination over the new device's stretches and
// terminals (facts.js's pairs) with its total in the old state, gross its terms' sizes summed. A stretch's term is
// what lay in its own boxes; a terminal's is its stored charge and what lay in the boxes it holds now.
function ledgerOf(model, old, { ows, byGroup, was, now }, to) {
  const L = model.layout, OL = old.layout, D = model.facts, charges = stateFacts(OL, old.facts, ows).amounts, shares = new Map();
  const lay = (pick) => { const two = new Float64Array(2); for (const [g, boxes] of now.places) if (was.places.has(g) && boxes.some(pick)) addShare(two, was.places.get(g), boxes, pick); return two; };
  const shareOf = (s) => {
    if (!shares.has(s)) {
      const two = lay((b) => b.row < L.n && D.stretches.id[b.row] === s);
      for (const g of new Set(D.stretches.lists[s].map((r) => groupOf(to.of[r])))) if (!now.places.has(g) && byGroup.has(g)) addTerm(two, 1, byGroup.get(g)[0], byGroup.get(g)[1]);
      shares.set(s, two);
    }
    return shares.get(s);
  };
  return (w) => {
    const two = new Float64Array(2);
    let gross = 0;
    const add = (x, hi, lo = 0) => { addTerm(two, x, hi, lo); gross += Math.abs(x * (hi + lo)); };
    for (const [q, x] of w) {
      if (!x) continue;
      if (q < D.ns) { const v = shareOf(q); add(x, v[0], v[1]); continue; }
      const t = q - D.ns, j = old.terminals.findIndex((o) => o.name === model.terminals[t].name);
      if (j >= 0) {
        // (its charge, less that of the region boxes it held, which the places count)
        add(x, charges[old.facts.ns + j]);
        for (const list of was.places.values()) for (const b of list) { const rb = b.row >= OL.n && OL.readbacks[b.row - OL.n]; if (rb && rb.terminal === j && rb.gauge) add(-x * rb.gauge, b.amount[0], b.amount[1]); }
      }
      for (const rb of L.readbacks) if (rb.terminal === t && rb.gauge) { const v = lay((b) => b.row >= L.n && L.readbacks[b.row - L.n] === rb); add(x * rb.gauge, v[0], v[1]); }
    }
    return { w, total: two[0] + two[1], gross };
  };
}

// What nothing instantaneous changes, the terminals behind a resistance passing no impulse either: { conserved, the
// drive's combinations with each such terminal's current taken as held; driven, the terminals held at a
// current or behind R }
const keptFacts = new WeakMap();
function keptOf(model) {
  if (!keptFacts.has(model)) {
    const driven = model.terminals.map((t, k) => (t.drive === 'V' ? -1 : k)).filter((k) => k >= 0);
    const conserved = model.terminals.some((t) => t.drive === 'R') ? driveFacts(model.layout, model.facts, { kind: Object.fromEntries(model.terminals.map((t) => [t.name, t.drive === 'V' ? 'V' : 'I'])) }).conserved : model.drive().conserved;
    const member = new Uint8Array(model.facts.ns + model.facts.nt); // (of the stretches, then the terminals: in any of them)
    for (const w of conserved) for (const [s, x] of w) if (x !== 0) member[s] = 1;
    keptFacts.set(model, { conserved, member, driven });
  }
  return keptFacts.get(model);
}

// A driven terminal that holds boxes, and one of those with no charge of its own: an uncharged contact's, a port's
// tap (its whole charge the ions in its boxes), an end held neutral in a strictly neutral region
const holdsBoxes = (L, t) => L.terminalSlot[t] >= 0 && !L.terminalFold[t].length && L.readbacks.some((rb) => rb.kind === 'supply' && rb.terminal === t && rb.node >= 0);
const uncharged = (model, t) => chargelessTerminal(model, t) || (!model.layout.stores.some((st) => st.terminal === t) && !model.layout.readbacks.some((rb) => rb.kind === 'charge' && rb.terminal === t));
// Rule 2b, where a terminal is driven: what moves keeps its levels, shifted together, until its totals are met.
// Each driven terminal that holds boxes is joined with the stretches and the other such terminals its boxes
// exchange ions with: a group, whose laws are the combinations none of those exchanges changes. A moving stretch
// in no group is sealed, a law to itself. { laws [{ w, dirs }], open (the stretches whose levels are kept, not each
// box's amount), pinned (the terminals whose voltage is kept with them) }:
//   w: the combination, less a terminal with a charge of its own where the law has one stretch (it keeps that whole:
//     chargeTargets); where a law spans several, a contact that passes a salt's both ions, only their net charge is
//     kept, the salt being the contact's to give;
//   dirs: the slots (levels, V̂s) that move together for it and by how much: along w every exchange keeps its
//     affinity, so an uncharged contact's voltage goes with the levels of the stretch it feeds, two of them together.
// A group a reservoir at a voltage feeds has no law: its levels and voltages stay.
function groupsOf(model) {
  const kept = keptOf(model);
  return (kept.groups ??= makeGroups(model, kept));
}
function makeGroups(model, { member, driven }) {
  const L = model.layout, D = model.facts, on = new Set(driven.filter((t) => holdsBoxes(L, t)));
  const root = new Map(), find = (q) => { while (root.get(q) !== q) q = root.get(q); return q; }, at = (q) => { if (!root.has(q)) root.set(q, q); return find(q); };
  for (const t of on) at(D.ns + t); // (one that holds every box its ion has is a group alone)
  // the exchanges: a species' transfer between a held box and the stretch, or another terminal's box, beside it
  // (one at a voltage is a reservoir, and doesn't join)
  const columns = [];
  for (const { channel, col, terminals } of D.columns) {
    const species = new Set([...channel.rows].map((row) => L.species[row]).concat(channel.readback.map(({ h }) => L.readbacks[h].species)));
    if (!terminals.length || channel.ends.length !== 2 || species.size !== 1 || !terminals.every((t) => on.has(t)) || !channel.readback.every(({ h }) => L.readbacks[h].node >= 0) || !col.size) continue;
    const [first, ...others] = col.keys();
    for (const q of others) root.set(at(q), at(first));
    at(first);
    columns.push(col);
  }
  const groups = new Map();
  for (const q of root.keys()) { const g = find(q); if (!groups.has(g)) groups.set(g, []); groups.get(g).push(q); }
  const laws = [], open = new Set(), pinned = [], levelsOf = (q) => D.stretches.lists[q].filter((row) => L.kind[row] === 'level');
  for (const members of groups.values()) {
    const of = new Map(members.map((q, k) => [q, k]));
    // (a stretch or a box a reservoir feeds besides, which nothing conserves, takes part in none)
    const all = [...columns.filter((col) => [...col.keys()].every((q) => of.has(q))).map((col) => new Map([...col].map(([q, x]) => [of.get(q), x]))), ...members.filter((q) => !member[q]).map((q) => new Map([[of.get(q), 1]]))];
    const own = leftNullSpace({ rows: members.length, columns: all }, { pairs: true }).map((pairs) => pairs.map(([k, x]) => [members[k], x]).sort((a, b) => a[0] - b[0]));
    const whole = own.length === 0 || own.some((w) => w.filter(([q]) => q < D.ns).length > 1);
    for (const q of members) { if (q < D.ns) open.add(q); else if (whole || uncharged(model, q - D.ns)) pinned.push(q - D.ns); }
    for (const w0 of own) {
      const w = whole ? w0 : w0.filter(([q]) => q < D.ns || uncharged(model, q - D.ns));
      if (w.length) laws.push({ w, dirs: w.flatMap(([q, x]) => (q < D.ns ? levelsOf(q).map((row) => [row, x]) : [[L.terminalSlot[q - D.ns], x]])) });
    }
  }
  // (the sealed ones that move: ions a transfer carries between boxes, in a medium with no volume closure)
  const moves = new Uint8Array(D.ns);
  for (const c of L.channels) if (c.carries === 'species' && c.rows.length === 2 && D.stretches.id[c.rows[0]] >= 0 && D.stretches.id[c.rows[0]] === D.stretches.id[c.rows[1]] && L.node[c.rows[0]] !== L.node[c.rows[1]]) moves[D.stretches.id[c.rows[0]]] = 1;
  const closing = new Set((L.closures ?? []).flatMap((cl) => [cl.free, ...cl.stores.map(({ store }) => store.row)]).filter((row) => row >= 0 && row < L.n).map((row) => D.stretches.id[row]));
  for (let q = 0; q < D.ns; q++) {
    const rows = D.stretches.lists[q];
    if (!member[q] || open.has(q) || !moves[q] || closing.has(q) || !rows.every((row) => L.kind[row] === 'level' && !model.spec.materials[model.spec.regions[model.spec.grid.nodeRegion[L.node[row]]].material].conductor)) continue;
    open.add(q);
    laws.push({ w: [[q, 1]], dirs: rows.map((row) => [row, 1]) });
  }
  // (each medium's charged laws together: the charge number each counts its stretches' ions by, and the φ̂s there)
  const { nodeRegion } = model.spec.grid, regionsOf = (law) => new Set(law.w.flatMap(([q]) => (q < D.ns ? D.stretches.lists[q].map((row) => nodeRegion[L.node[row]]) : L.readbacks.filter((rb) => rb.terminal === q - D.ns && rb.node >= 0).map((rb) => nodeRegion[rb.node]))));
  const media = [];
  for (const law of laws) {
    const [s, x] = law.w.find(([q]) => q < D.ns) ?? [-1, 1];
    law.z = s < 0 ? 1 / law.w[0][1] : L.gauge[D.stretches.lists[s][0]] / x;
    if (!law.z) continue;
    const mine = { laws: [law], regions: regionsOf(law) };
    for (let k = media.length - 1; k >= 0; k--) if ([...mine.regions].some((g) => media[k].regions.has(g))) { for (const g of media[k].laws) mine.laws.push(g); for (const g of media[k].regions) mine.regions.add(g); media.splice(k, 1); }
    media.push(mine);
  }
  for (const m of media) { m.phi = []; for (let q = 0; q < L.n; q++) if (L.kind[q] === 'phi' && L.node[q] >= 0 && m.regions.has(nodeRegion[L.node[q]])) m.phi.push(q); }
  // (not where an ion no law counts, a reservoir's, is there to screen the others: their charge isn't the walls' alone)
  const screened = (m) => { for (let q = 0; q < D.ns; q++) { const row = D.stretches.lists[q][0]; if ((open.has(q) || !member[q]) && L.gauge[row] && m.regions.has(nodeRegion[L.node[row]]) && !m.laws.some((law) => law.w.some(([k]) => k === q))) return true; } return false; };
  return { laws, open, pinned, media: media.filter((m) => !screened(m)) };
}

// (how far of its terms a conserved total may move unsaid: past the rounding of its own sums and the projection's)
const LAW_KEPT = 1e-9;

// Rule 2: each conserved stretch's old amount, its levels shifted together, jointly with φ̂ at each
// strictly neutral node held to its box's neutrality (one Newton solve, its Jacobian by differences,
// φ̂'s diagonal eliminated: a Schur complement over the stretches)
function restoreAmounts(model, { byGroup, was, now }, total, u, uLo, drive, to) {
  const L = model.layout, D = model.facts, { member: conserved, driven } = keptOf(model), groups = driven.length ? groupsOf(model) : null;
  // (the stretches that store anything in the new device: a conductor's carrier stores none, its electrons'
  // amount the terminal's charge, so a conserved stretch of it alone, as under a held current, has no amount
  // to restore and no level that moves one; refused, every edit and regrid of a battery would fail)
  const storing = new Uint8Array(D.ns);
  for (const st of L.stores) if (st.row >= 0 && st.row < L.n) storing[D.stretches.id[st.row]] = 1;
  const closed = [], placesIn = Array.from({ length: D.ns }, () => new Set());
  for (const [g, boxes] of now.places) if (now.still.has(g)) for (const { row } of boxes) if (row < L.n) placesIn[D.stretches.id[row]].add(g);
  for (let s = 0; s < D.ns; s++) {
    if (!conserved[s] || groups?.open.has(s)) continue;
    const rows = D.stretches.lists[s], held = new Set(rows.map((r) => groupOf(to.of[r])));
    if (!storing[s]) {
      for (const g of held) need(!byGroup.has(g), `${named(model.spec, JSON.stringify(g))} held an amount in the state that the new device stores nowhere: carry would have to destroy it`);
      continue;
    }
    const two = new Float64Array(2);
    // (a row a face's tie shares is named by its left node, and stores in both regions' boxes)
    for (const g of placesIn[s]) held.add(g);
    for (const g of held) {
      need(byGroup.has(g), `${JSON.stringify(g)} is sealed in the new device, and the state holds no amount of it to keep: carry would have to invent it`);
      if (placesIn[s].has(g) && was.places.has(g)) addShare(two, was.places.get(g), now.places.get(g), (b) => b.row < L.n && D.stretches.id[b.row] === s);
      else addTerm(two, 1, byGroup.get(g)[0], byGroup.get(g)[1]);
    }
    // (beside a driven terminal's boxes, its own share of the place, not the whole)
    closed.push({ s, target: driven.length ? total([[s, 1]]).total : two[0] + two[1], rows: rows.filter((r) => L.kind[r] === 'level'), still: placesIn[s].size > 0 });
  }
  const neutral = [];
  for (let s = 0; s < L.n; s++) if (L.kind[s] === 'phi' && L.rowKind[s] === 'neutrality') neutral.push(s);
  shiftAlone(model, closed, new Set(neutral), u, uLo, drive);
  if (!closed.length && !neutral.length) return;
  const k = closed.length, nN = neutral.length, ws = sample(model).ws;
  const at = new Int32Array(L.n).fill(-1);
  neutral.forEach((s, j) => { at[s] = j; });
  // each store's φ̂ slot where that φ̂ is a neutral node's (its row's node), for the amounts' slopes
  const phiOfNode = new Map();
  for (let s = 0; s < L.n; s++) if (L.kind[s] === 'phi') phiOfNode.set(L.node[s], s);
  const storeOf = L.stores.map((st) => (st.row >= 0 && st.row < L.n ? at[phiOfNode.get(L.node[st.row]) ?? -1] ?? -1 : -1));
  const amountsOf = () => stateFacts(L, D, ws).amounts;
  const h = 1e-7;
  const r = new Float64Array(k), F = new Float64Array(nN);
  for (let it = 0; it < 60; it++) {
    evaluate(model, u, uLo, drive, ws);
    const a = amountsOf();
    let worst = 0;
    closed.forEach((c, i) => { r[i] = a[c.s] - c.target; worst = Math.max(worst, Math.abs(r[i]) / (64 * Number.EPSILON * Math.abs(c.target) + Number.MIN_VALUE)); });
    neutral.forEach((s, j) => { F[j] = ws.F[s]; worst = Math.max(worst, Math.abs(F[j]) / (PROJECT.rowTol * ws.scale[s] + Number.MIN_VALUE)); });
    if (worst <= 1) return;
    const base = Float64Array.from(ws.amount), baseF = Float64Array.from(neutral, (s) => ws.F[s]), baseA = Float64Array.from(a);
    // columns for each stretch's shift
    const A = closed.map(() => new Float64Array(k)), C = Array.from({ length: nN }, () => new Float64Array(k));
    closed.forEach((c, i) => {
      for (const row of c.rows) u[row] += h;
      evaluate(model, u, uLo, drive, ws);
      const a2 = amountsOf();
      closed.forEach((c2, i2) => { A[i2][i] = (a2[c2.s] - baseA[c2.s]) / h; });
      neutral.forEach((s, j) => { C[j][i] = (ws.F[s] - baseF[j]) / h; });
      for (const row of c.rows) u[row] -= h;
    });
    // φ̂'s: its own row's slope, and each stretch's amount's
    const P = new Float64Array(nN), B = closed.map(() => new Float64Array(nN));
    if (nN) {
      for (const s of neutral) u[s] += h;
      evaluate(model, u, uLo, drive, ws);
      neutral.forEach((s, j) => { P[j] = (ws.F[s] - baseF[j]) / h; });
      const stretchIndex = new Map(closed.map((c, i) => [c.s, i]));
      L.stores.forEach((st, q) => {
        const j = storeOf[q];
        if (j < 0 || L.rowKind[st.row] !== 'balance') return;
        const i = stretchIndex.get(D.stretches.id[st.row]);
        if (i !== undefined) B[i][j] += (ws.amount[st.index] - base[st.index]) / h;
      });
      for (const s of neutral) u[s] -= h;
    }
    // Schur: (A − B P⁻¹ C) dδ = −r + B P⁻¹ F; dφ = −P⁻¹ (F + C dδ)
    const M = closed.map((_, i) => Float64Array.from(A[i])), rhs = Float64Array.from(r, (v) => -v);
    for (let j = 0; j < nN; j++) {
      need(P[j] !== 0 && Number.isFinite(P[j]), `the neutrality of ${named(model.spec, L.keys[neutral[j]])} doesn't move with φ there`);
      for (let i = 0; i < k; i++) {
        if (B[i][j] === 0) continue;
        const f = B[i][j] / P[j];
        rhs[i] += f * F[j];
        for (let i2 = 0; i2 < k; i2++) M[i][i2] -= f * C[j][i2];
      }
    }
    const dd = solveDense(M, rhs);
    need(dd, `the closed amounts can't be met by shifting their levels (${closed.map((c) => named(model.spec, L.keys[c.rows[0]] ?? '')).join(', ')})`);
    // (a step capped at 4 RT, in the shifts and in φ̂)
    let big = 0;
    for (const v of dd) big = Math.max(big, Math.abs(v));
    const dphi = Float64Array.from(neutral, (_, j) => { let v = F[j]; for (let i = 0; i < k; i++) v += C[j][i] * dd[i]; return -v / P[j]; });
    for (const v of dphi) big = Math.max(big, Math.abs(v));
    const lambda = big > 4 ? 4 / big : 1;
    closed.forEach((c, i) => { for (const row of c.rows) u[row] += lambda * dd[i]; });
    neutral.forEach((s, j) => { u[s] += lambda * dphi[j]; });
  }
  throw new CarryError(`restoring the closed amounts${neutral.length ? ' at neutrality' : ''} did not converge in 60 iterations`);
}

// The unknowns and equations the laws are met in, as many as the laws: [{ w, total, gross, dirs, phi, charge }]. Each medium's
// largest charged law gives way to the medium's net charge (charge: true), and its shift to every ion's there together by
// its charge number, φ̂ with them (phi). Along that nothing changes but the charge on the walls, 1e-5 to 1e-9 of the ions,
// which a difference along one ion's own shift, good to a few percent of that ion, can't show.
function movesOf({ media }, asked, total) {
  const gone = new Set(), charges = media.map(({ laws, phi }) => {
    const on = asked.filter((a) => laws.some((g) => g.w === a.w)), most = on.reduce((m, a) => (a.gross > m.gross ? a : m)), w = new Map();
    gone.add(most);
    for (const a of on) for (const [q, x] of a.w) w.set(q, (w.get(q) ?? 0) + a.z * x);
    const pairs = [...w].filter(([, x]) => x !== 0).sort((a, b) => a[0] - b[0]);
    return { w: pairs, ...total(pairs), dirs: on.flatMap((a) => a.dirs.map(([slot, x]) => [slot, a.z * x])), phi, charge: true };
  });
  return [...asked.filter((a) => !gone.has(a)).map((a) => ({ ...a, phi: [], charge: false })), ...charges];
}

// The laws met on the projected state. put(y) → { done, short, of, worst }, y each of moves' shift (RT), of what each of
// their totals is short. Newton's method, its slopes by differences, then Broyden's: an amount on the logarithm of what it
// has over what it should (it goes as the exponential of its shift), a combination of them on its share of its terms, and
// a net charge over its own slope, so in RT. One that answers to nothing (a strictly neutral medium's, whose charge
// follows from its ions' totals) isn't taken. A step that can't be put on the rows, or brings nothing closer, is
// halved. The best it finds is returned.
const STEP = 0.05, LIFT = 0.5, DEAF = 1e-12, REACH = 20; // (RT, an ion's and a medium's difference; of a medium's ions; RT, an ion's largest step)
function meetLaws(put, moves) {
  const n = moves.length, amount = moves.map(({ w, total, charge }) => !charge && total > 0 && w.every(([, x]) => x > 0)), slope = new Float64Array(n).fill(1);
  const off = (q) => Float64Array.from(q.of, (v, i) => (moves[i].charge ? (slope[i] ? v / slope[i] : 0) : amount[i] ? -Math.log1p(-Math.min(v / moves[i].total, 1 - 1e-12)) : v / (moves[i].gross || 1)));
  const size = (f) => Math.sqrt(f.reduce((t, v) => t + v * v, 0)), met = (q) => q.worst <= 1e-12 && moves.every((m, i) => !m.charge || Math.abs(q.of[i]) <= Math.max(1e-7 * slope[i], 1e-14 * m.gross));
  const tried = (z) => { try { return put(z); } catch (error) { if (error instanceof CarryError) return null; throw error; } };
  let x = new Float64Array(n), at = put(x), best = at, J = null, stuck = 0;
  if (!n) return at;
  for (let it = 0; it < 40 && stuck < 5; it++) {
    const fresh = !J;
    if (fresh) {
      if (it && met(at)) return at;
      const columns = [];
      for (let k = 0; k < n; k++) {
        let h = moves[k].charge ? LIFT : STEP, q = null;
        for (let half = 0; half < 4 && !q; half++) { const z = Float64Array.from(x); z[k] += h; q = tried(z); if (!q) h /= -2; }
        if (!q) return best;
        columns.push([q, h]);
        if (moves[k].charge) { const v = Math.abs(q.of[k] - at.of[k]) / Math.abs(h); slope[k] = v > DEAF * moves[k].gross ? v : 0; }
      }
      const f = off(at);
      J = Array.from({ length: n }, () => new Float64Array(n));
      columns.forEach(([q, h], k) => { const g = off(q); for (let i = 0; i < n; i++) J[i][k] = (g[i] - f[i]) / h; });
    }
    if (met(at)) return at;
    const f = off(at), dx = solveSpare(J, Float64Array.from(f, (v) => -v), slope.map(() => 1), 1e-9);
    let big = 0, q = null, g = null, cut = 1;
    dx.forEach((v, k) => { if (!moves[k].charge) big = Math.max(big, Math.abs(v)); });
    if (dx.every((v) => v === 0)) break;
    if (big > REACH) cut = REACH / big;
    for (let half = 0; half < 8; half++, cut /= 2) {
      q = tried(Float64Array.from(x, (v, k) => v + cut * dx[k]));
      if (q && (size(g = off(q)) < size(f) || q.worst < at.worst)) break;
      q = null;
    }
    if (!q) { if (fresh) break; J = null; continue; }
    const step = dx.map((v) => cut * v), norm = step.reduce((t, v) => t + v * v, 0);
    for (let i = 0; i < n; i++) { let miss = g[i] - f[i]; for (let k = 0; k < n; k++) miss -= J[i][k] * step[k]; for (let k = 0; k < n; k++) J[i][k] += (miss * step[k]) / norm; }
    stuck = q.worst < 0.9 * best.worst || size(g) < Math.max(0.5 * size(f), size(f) - 1) ? 0 : stuck + 1;
    if (size(g) > 0.3 * size(f)) J = null;
    x = x.map((v, k) => v + step[k]); at = q;
    if (q.worst <= best.worst) best = q;
  }
  return best;
}

// Gaussian elimination, rows and columns both pivoted, M's rows in units of size; what is left below least is no
// equation, and its unknowns stay 0
function solveSpare(M, b, size, least) {
  const n = b.length, A = M.map((row, i) => Float64Array.from(row, (v) => v / (size[i] || 1))), y = Float64Array.from(b, (v, i) => v / (size[i] || 1)), x = new Float64Array(n), order = Array.from({ length: n }, (_, i) => i);
  let rank = n;
  for (let c = 0; c < n; c++) {
    let pr = c, pc = c;
    for (let r = c; r < n; r++) for (let q = c; q < n; q++) if (Math.abs(A[r][q]) > Math.abs(A[pr][pc])) { pr = r; pc = q; }
    if (!(Math.abs(A[pr][pc]) > least)) { rank = c; break; }
    [A[c], A[pr]] = [A[pr], A[c]]; [y[c], y[pr]] = [y[pr], y[c]];
    if (pc !== c) { for (const row of A) [row[c], row[pc]] = [row[pc], row[c]]; [order[c], order[pc]] = [order[pc], order[c]]; }
    for (let r = c + 1; r < n; r++) {
      const f = A[r][c] / A[c][c];
      if (f !== 0) { for (let q = c; q < n; q++) A[r][q] -= f * A[c][q]; y[r] -= f * y[c]; }
    }
  }
  for (let r = rank - 1; r >= 0; r--) { let v = y[r]; for (let q = r + 1; q < rank; q++) v -= A[r][q] * x[order[q]]; x[order[r]] = v / A[r][r]; }
  return x;
}

// The old device in model's cross-section: its own definition and grid, compiled with model's geometry. A
// carry keeps what a state means per unit of cross-section (a concentration, a charge per area, a current
// density), so every amount, charge and current of the old state is read here, in the new section's totals: a
// planar state's amounts are per m², and onto 1 µm² a sealed 1 mol/m³ kept as its per-m² amount read as a
// total would come out 1e6 mol/m³; onto an area that varies along x each box takes ∫A dx over itself, so its
// concentration is kept node by node. The same layout (the grid's nodes don't move with A): anything else is
// refused.
function inSection(old, model) {
  if (deepSame(old.spec.geometry, model.spec.geometry)) return old;
  const def = copyDefinition(old.definition);
  if (model.definition.geometry === undefined) delete def.geometry; else def.geometry = copyDefinition(model.definition.geometry);
  let shaped;
  try {
    shaped = compile(def, old.options);
  } catch (error) {
    if (!(error instanceof Error) || !['SliceError', 'CompileError', 'RangeError'].includes(error.name)) throw error;
    need(false, `onto a new cross-section a carry reads the state in it (the old device with the new geometry), which doesn't compile (${error.message}): edit the geometry alone, carry, then the rest`);
  }
  const OL = old.layout, SL = shaped.layout;
  need(SL.n === OL.n && SL.stores.length === OL.stores.length && SL.keys.every((k, s) => k === OL.keys[s]),
    'onto a new cross-section a carry reads the state in it (the old device with the new geometry), whose unknowns differ from the old device\'s: edit the geometry alone, carry, then the rest');
  return shaped;
}

// a terminal's cross-section in shaped over old's: a contact's at its end node, a port's over its
// window (each node's ∫A dx over its share); 1 in the same section (and where no area passes: a
// sphere's centre)
function sectionScale(old, shaped, name) {
  if (shaped === old) return 1;
  const a = old.spec, b = shaped.spec, last = a.grid.nNodes - 1;
  let r;
  if (name === 'left') r = b.grid.area[0] / a.grid.area[0];
  else if (name === 'right') r = b.grid.area[last] / a.grid.area[last];
  else {
    const p = a.ports.find((q) => q.name === name), q = b.ports.find((x) => x.name === name);
    const across = (port) => {
      if (port.nodes?.length) return port.nodes.reduce((sum, { w }) => sum + w, 0);
      // (a wire to a conductor region: the whole conductor)
      let v = 0;
      for (let g = port.grid.regionStart[port.region]; g <= port.grid.regionEnd[port.region]; g++) v += port.grid.vol[g];
      return v;
    };
    r = p && q ? across({ ...p, grid: a.grid }) / across({ ...q, grid: b.grid }) : NaN;
    r = 1 / r;
  }
  return Number.isFinite(r) && r > 0 ? r : 1;
}
// whether t's series R is ot's in t's section (scale: the terminal's area ratio, new over old)
const sameR = (t, ot, scale) => t.drive === 'R' && Math.abs(t.R - ot.R / scale) <= 1e-12 * t.R;

// Rule 3's kept charges, before the projection: each terminal driven by a current or behind R (a plate's, a
// pinned contact's, a capacitive port's) and each floating conductor (a metal no contact holds at a voltage
// through its own cell, projectStart's islands) holds the old state's charge on the new device, its V̂ (a
// conductor's face levels together) moved until it does. The projection keeps the charge of the state it is
// handed, and the carried unknowns on the new device are not the old charge where the edit changed how it is
// made: a floating plate's capacitance doubled at its carried V would double its charge, and the projection
// keep that. One Newton solve over them together (each a handful of unknowns, its Jacobian by differences).
function restoreCharges(model, shaped, state, oldDrive, u, uLo, drive, from, to, levels) {
  const L = model.layout, OL = shaped.layout, ws = sample(model).ws;
  const ows = evaluate(shaped, state.u, state.uLo, oldDrive, sample(shaped).ws);
  const kept = [];
  model.terminals.forEach((t, k) => {
    const ts = L.terminalSlot[k], j = shaped.terminals.findIndex((q) => q.name === t.name);
    if (t.drive === 'V' || ts < 0 || j < 0 || L.terminalFold[k].length || !floatingPlateSlots(L).has(k)) return;
    kept.push({ what: `${t.name}'s stored charge`, rows: [ts], target: ows.Q[j], read: (w) => w.Q[k] });
  });
  for (const { rows, stores } of floatingConductors(model, levels)) {
    const groups = new Set(rows.map((r) => groupOf(to.of[r])));
    let target = 0, found = 0;
    for (const st of OL.stores) if (st.straddles && st.row >= 0 && st.row < OL.n && groups.has(groupOf(from.of[st.row]))) { target += ows.amount[st.index]; found++; }
    if (!found) continue;
    const name = model.spec.regions[model.spec.grid.nodeRegion[L.node[rows[0]]]]?.name;
    kept.push({ what: `conductor '${name}''s charge`, rows: rows.filter((r) => L.kind[r] === 'level'), target, read: (w) => stores.reduce((q, st) => q + w.amount[st.index], 0) });
  }
  const k = kept.length;
  if (!k) return false;
  const h = 1e-7, r = new Float64Array(k), A = kept.map(() => new Float64Array(k));
  for (let it = 0; it < 60; it++) {
    evaluate(model, u, uLo, drive, ws);
    const base = kept.map((c) => c.read(ws));
    kept.forEach((c, i) => {
      for (const row of c.rows) u[row] += h;
      evaluate(model, u, uLo, drive, ws);
      kept.forEach((c2, i2) => { A[i2][i] = (c2.read(ws) - base[i2]) / h; });
      for (const row of c.rows) u[row] -= h;
    });
    let worst = 0;
    // (to the projection's tolerance, against the charge and what one RT of its V̂ moves)
    kept.forEach((c, i) => { r[i] = base[i] - c.target; worst = Math.max(worst, Math.abs(r[i]) / (PROJECT.rowTol * (Math.abs(c.target) + Math.abs(A[i][i])) + Number.MIN_VALUE)); });
    if (worst <= 1) return true;
    const dd = solveDense(A, Float64Array.from(r, (v) => -v));
    need(dd, `the old state's ${kept.map((c) => c.what).join(', ')} can't be kept by moving ${k > 1 ? 'their' : 'its'} voltage (it doesn't change with it)`);
    let big = 0;
    for (const v of dd) big = Math.max(big, Math.abs(v));
    const lambda = big > 4 ? 4 / big : 1;
    kept.forEach((c, i) => { for (const row of c.rows) u[row] += lambda * dd[i]; });
  }
  throw new CarryError(`keeping the old state's ${kept.map((c) => c.what).join(', ')} did not converge in 60 iterations`);
}

// Gaussian elimination with partial pivoting; null where singular
function solveDense(M, b) {
  const n = b.length, A = M.map((row) => Float64Array.from(row)), x = Float64Array.from(b);
  for (let c = 0; c < n; c++) {
    let p = c;
    for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
    if (!(Math.abs(A[p][c]) > 0)) return null;
    [A[c], A[p]] = [A[p], A[c]]; [x[c], x[p]] = [x[p], x[c]];
    for (let r = c + 1; r < n; r++) {
      const f = A[r][c] / A[c][c];
      if (f === 0) continue;
      for (let j = c; j < n; j++) A[r][j] -= f * A[c][j];
      x[r] -= f * x[c];
    }
  }
  for (let c = n - 1; c >= 0; c--) {
    let v = x[c];
    for (let j = c + 1; j < n; j++) v -= A[c][j] * x[j];
    x[c] = v / A[c][c];
  }
  return x.every(Number.isFinite) ? x : null;
}

// Rule 3: onto the algebraic rows at fixed amounts, as a transient's jump (projectStart, its start
// the carried state itself)
// the level rows of the stretches the new drive conserves nothing of (open to a reservoir)
function openRows(model) {
  const L = model.layout, D = model.facts, { member, driven } = keptOf(model), open = new Uint8Array(L.n), loose = driven.length ? groupsOf(model).open : null;
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'balance' && L.kind[r] === 'level' && D.stretches.id[r] >= 0 && (!member[D.stretches.id[r]] || loose?.has(D.stretches.id[r]))) open[r] = 1;
  return open;
}

// targets: each driven terminal's whole charge (its plate's and its boxes'), by place, where the projection is to
// keep that and not the one it is handed; one uncharged has it from rule 2b, a plate with no box from restoreCharges
function chargeTargets(model, total) {
  const L = model.layout, D = model.facts, plates = floatingPlateSlots(L), out = new Map();
  const { driven } = keptOf(model), pinned = new Set(groupsOf(model).pinned);
  for (const t of driven) if (!pinned.has(t) && L.terminalSlot[t] >= 0 && !L.terminalFold[t].length && !plates.has(t) && !uncharged(model, t)) out.set(t, total([[D.ns + t, 1]]).total);
  return out;
}

// Whether the new device reads the old state's unknowns, node for node, as the old one did: every store's amount and
// every algebraic row's residual the same bits. Then the state is the new device's as it stands.
function sameReadings(model, old, ows, u, uLo, drive) {
  const L = model.layout, OL = old.layout;
  if (L.n !== OL.n || L.stores.length !== OL.stores.length || L.keys.some((k, i) => k !== OL.keys[i])) return false;
  const ws = evaluate(model, u, uLo, drive, sample(model).ws);
  return ws.amount.every((v, i) => Object.is(v, ows.amount[i])) && ws.Q.every((v, i) => Object.is(v, ows.Q[i])) && L.rowKind.every((kind, r) => kind === 'balance' || L.kind[r] === 'V' || Object.is(ws.F[r], ows.F[r]));
}

function project(model, u, uLo, drive, levels, charges = null, pins = null) {
  const before = sample(model), x = sample(model);
  before.u.set(u); before.uLo.set(uLo); before.V.set(drive);
  evaluate(model, before.u, before.uLo, before.V, before.ws);
  x.V.set(drive);
  const diagnostics = { iterations: 0, factorizations: 0 };
  const gain = charges && new Map([...charges].map(([t, target]) => [t, target - before.ws.S[model.layout.terminalSlot[t]]]));
  const why = projectStart(model, x, stepNewton(model, PROJECT, diagnostics), before, storagePlan(model), pins?.size ? pins : null, levels, false, gain);
  need(!why, `putting the carried state on the new device's algebraic rows (Gauss, its faces, its terminals) at its amounts: ${why}`);
  return { u: Float64Array.from(x.u), uLo: Float64Array.from(x.uLo) };
}

// --- regrid and edit

export function regrid(model, grid) {
  try {
    need(model && model.layout && model.definition, 'regrid: a compiled model is required');
    need(isObject(grid), 'regrid: the grid is an object of grid options ({ hmin, hmax, ratio, minCells, hLeft, hRight }, and regions: { name: options })');
    const def = copyDefinition(model.definition);
    const { regions, ...top } = grid;
    for (const k of Object.keys(top)) need(GRID_KEYS.includes(k), `regrid: ${JSON.stringify(k)} is no grid option (${GRID_KEYS.join(', ')}, and regions by name)${['V', 'I', 'R', 'light'].includes(k) ? ': a drive is a control of the call' : ''}`);
    if (Object.keys(top).length) {
      def.grid = top;
      for (const reg of def.regions) if (reg && typeof reg === 'object') delete reg.grid;
    }
    if (regions !== undefined) {
      need(isObject(regions), 'regrid: regions is an object, { name: grid options }');
      for (const [name, g] of Object.entries(regions)) {
        const reg = def.regions.find((x) => x?.name === name);
        need(reg, `regrid: regions.${name}: no region named ${JSON.stringify(name)} (this device has ${def.regions.map((x) => JSON.stringify(x?.name)).join(', ')})`);
        need(isObject(g), `regrid: regions.${name} is an object of grid options`);
        for (const k of Object.keys(g)) need(GRID_KEYS.includes(k), `regrid: regions.${name}.${k} is no grid option (${GRID_KEYS.join(', ')})`);
        reg.grid = g;
      }
    }
    const out = compile(def, model.options);
    parents.set(out, new WeakRef(model));
    return out;
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

// the element of a definition's container a path segment names (arrays by name; the interfaces by
// face key; objects by key)
function entry(def, container, path, seg) {
  if (container === def.interfaces) {
    const f = def.regions.findIndex((r, k) => k + 1 < def.regions.length && `${r.name}|${def.regions[k + 1].name}` === seg);
    if (f < 0) return { missing: `no face '${seg}' (the faces are ${def.regions.slice(1).map((r, k) => `'${def.regions[k].name}|${r.name}'`).join(', ') || 'none'})` };
    if (Array.isArray(container)) {
      while (container.length <= f) container.push({});
      return { index: f };
    }
    return { key: seg };
  }
  if (Array.isArray(container)) {
    let k = container.findIndex((x) => x?.name === seg);
    // (an element with no name of its own by its position, as its definition path names it)
    if (k < 0 && /^\d+$/.test(seg) && +seg < container.length && container[+seg]?.name === undefined) k = +seg;
    return k < 0 ? { missing: `no ${path || 'element'} named ${JSON.stringify(seg)} (${container.map((x) => JSON.stringify(x?.name)).join(', ') || 'none'})` } : { index: k };
  }
  return { key: seg };
}

export function edit(model, patch) {
  try {
    need(model && model.layout && model.definition, 'edit: a compiled model is required');
    need(isObject(patch), "edit: the patch is an object of '/'-paths by name, each value replacing what is there whole ({ 'regions/n/length': 2e-6 })");
    const def = copyDefinition(model.definition);
    for (const [path, value] of Object.entries(patch)) {
      const segs = path.split('/');
      // (a face of a definition that set none: the interfaces keyed by face, from here)
      if (segs[0] === 'interfaces' && segs.length > 1 && def.interfaces === undefined) def.interfaces = {};
      need(segs.every((s) => s.length > 0), `edit: ${JSON.stringify(path)}: a path is names separated by '/', none empty`);
      const at = `edit: '${path}'`;
      need(segs[0] !== 'grid' && !(segs[0] === 'regions' && segs[2] === 'grid'), `${at}: that is a regrid, which keeps every physical quantity: regrid(model, grid)`);
      need(!((segs[0] === 'contacts' || segs[0] === 'ports') && segs.length === 3 && ['V', 'I', 'R'].includes(segs[2])), `${at}: a terminal's drive is a control of the call (solve(model, state, { ${segs[2]}: { ${segs[1]}: … } })), not hardware`);
      need(!(segs[0] === 'regions' && segs[2] === 'c0'), `${at}: a new c0 is a cold start's (a carried state keeps its own composition): compile the edited definition and solve it from null`);
      need(!(segs[0] === 'regions' && segs.length === 2 && isObject(value) && 'c0' in value && !deepSame(value.c0, def.regions.find((r) => r?.name === segs[1])?.c0)), `${at}: the region's c0 changes, which is a cold start's (a carried state keeps its own composition): compile the edited definition and solve it from null`);
      let container = def;
      for (let k = 0; k < segs.length - 1; k++) {
        const e = entry(def, container, segs.slice(0, k).join('/'), segs[k]);
        need(!e.missing, `${at}: ${e.missing}`);
        let next = e.index !== undefined ? container[e.index] : container[e.key];
        if (next === undefined && container === def.interfaces) next = container[e.index ?? e.key] = {}; // (a face its definition left at its defaults)
        need(next !== null && typeof next === 'object', `${at}: ${segs.slice(0, k + 1).join('/')} is ${next === undefined ? 'not there' : `not an object (${JSON.stringify(next)})`}`);
        container = next;
      }
      const last = segs.at(-1), e = entry(def, container, segs.slice(0, -1).join('/'), last);
      if (e.index !== undefined) {
        if (value === undefined) container.splice(e.index, 1); else container[e.index] = copyDefinition(value);
      } else {
        need(!e.missing || value !== undefined, `${at}: ${e.missing}`);
        need(!Array.isArray(container) || e.key !== undefined, `${at}: ${e.missing}`);
        if (e.missing) need(false, `${at}: ${e.missing} (an element is added by replacing its whole list)`);
        if (value === undefined) delete container[e.key]; else container[e.key] = copyDefinition(value);
      }
    }
    const out = compile(def, model.options);
    parents.set(out, new WeakRef(model));
    return out;
  } catch (error) {
    throw namedError(model?.spec, error);
  }
}

function deepSame(a, b) {
  if (a === b) return true;
  if (typeof a !== typeof b || a === null || b === null || typeof a !== 'object') return false;
  const ka = Object.keys(a), kb = Object.keys(b);
  return ka.length === kb.length && ka.every((k) => deepSame(a[k], b[k]));
}
