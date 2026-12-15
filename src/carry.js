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
// compile the edited definition and solve it from null; the API's edit takes one, and its carry names the regions: keepsItsOwn).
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
//   1a. Across a change of T the unknowns' thermal units change (η = μ̄/RT, φ̂ = φ/V_T), so the old state's potentials are first put in the new
//      T's in volts and its levels in J/mol (inUnitsOf). What its boxes hold is then put there as for any other edit (2), so T and
//      a μ° carry alike in one edit or two. (A Maxwell–Stefan mixture's flow is refused there: planned.) The carried error is dropped (a lost estimate).
//   2. What can't change in no time is the amount in each place; levels, φ and a driven terminal's voltage can. So
//      every store's amount is the old one's, box by box (a region's species, a trap, a port's surface, by place; a
//      face's own, an adsorbate, by name), and φ̂, the levels and the voltages follow from it on the new device's
//      rows (3), whatever its terminals are driven by. So a μ° or a c_ref changed in one region moves nothing through a
//      face (but between the two boxes a tie joins there), a dipole moves no ion, and an ion of D 1e-40 is carried as one of D 0.
//      (A length is no process: 2d. A fixed charge edited beside sealed ions is
//      a net charge, with its field: none has had time to go to it. Where the field can't be put on the rows, or the
//      region is strictly neutral, the carry is refused, naming the charge.) But:
//      - an ion a reservoir feeds, a contact or port held at a voltage, with nothing but diffusion between, is carried at the level that
//        holds its amount (follow), so that beside its reservoir it can screen: its boxes' amounts then move only as φ̂ asks on the new rows. φ̂ goes
//        with the contact's, which is read in the contact's own box: to where the ions held there have the net charge they had, whatever
//        was edited (the bath, its electrode, the material) and however the bath is written. At an end held at a voltage φ̂ goes there, and by
//        place between two such ends; at one a current or a source behind R drives, φ̂ stays and V̂ goes the other way. Behind a membrane's leak an ion keeps
//        its amounts, as behind a wall, and so do one that only a driven end feeds (a cell's A⁻, which its membrane blocks) and an adsorbate.
//      - electrons and holes (e-, h+, or any species its material gives a band) a contact feeds, itself or through recombination, keep their levels, and a wire that drives them its voltage (pinned). Their
//        amounts kept instead are right too, and raise nothing like a kilovolt, but the dielectric time then has to be stepped through after every edit,
//        with currents of 1e7 A/m² in the first frame, and a steady solve starts far from its answer. (classesOf)
//   2a. Onto new nodes (another grid; a length that changes the number of cells, or their places beside what they hold, 2d) the old device is put on them first, as it
//      is (onNodes), so that what changes there is the grid's error alone, and any edit then goes from node to node by
//      2. In that first step each ion that moves keeps its levels, as mapped, not its boxes' amounts: the interpolations of two
//      ions' amounts differ by a charge through the bulk, volts across a micrometre and kilovolts across a millimetre,
//      where φ̂ following at kept levels has them screen one another. Its total is kept all the same: each
//      stretch's levels (with a driven contact's voltage, where it stores no charge itself) are shifted together until what the
//      state on its rows holds is the old amount (meetLaws, a medium's net charge an unknown and an equation of its own:
//      movesOf), or the carry is refused, with both numbers. What doesn't move is spread by place, an old box's
//      amount evenly over the new ones it overlaps.
//   2b. Onto a new cross-section (an edit of geometry), what the state means per unit of section is
//      kept: the old state is read in the new section first (inSection: the old definition and grid
//      compiled with the new geometry), so rules 2–3 keep each box's concentration (its amount
//      ∫A dx over it), a plate's charge per area, and a held current's density and a series R per
//      area (each terminal's section ratio: a contact's at its end, a port's over its window).
//   2c. Every total the drive conserves is compared at the end with what it should be: c0's, summed from the new definition over the new device's boxes, where it was
//      c0's, else the old state's in the new section and lengths (ledgerOf). One that misses it by more than
//      1e-9 of its terms said: amounts [{ what, before, after }], what as r.amounts labels it, on the 'carry.charge' warning
//      where there is one, else on 'carry.amount'. A new device that reads the state as the old one did, bit for bit
//      (an edit of a diffusivity, a rate: sameReadings), has it as it is.
//   2d. Onto new lengths, or a new cross-section, a longer region holds more of the same material, a shorter one less: the definition writes densities, so its
//      fixed charge comes with the length, and what it holds must too, or the difference is a net charge nobody put there. The length goes in, or comes out, where the region is
//      neutral: a layer beside a face (a depletion, accumulation or double layer) is as wide as its charge and the voltage across it make it, whatever
//      lies past it, so it keeps its cells' widths (cellsBefore; stretched with the region, a depletion layer would be handed carriers where there can be none,
//      and at a contact held at a current or open its voltage would go by the stretch). Beside a port's window the length goes in past the window, which keeps what lay in it, and an
//      electrode spread through it the ions that answer its charge, place for place (atWindows, restock). The old state's amounts are put in the
//      new device first (restock), and rules 2 and 3 keep those. Each total nothing changes (a combination over stretches: an ion sealed in, a pair that reacts, sites and
//      what sits on them) that is still what c0 makes it in the state changes by what c0 makes of the new device beside what it made of the old
//      (writtenTotals): a cold start's, wherever the ions went and however often a length went out and back. (Still c0's: to a part in a hundred, asked once, and the difference
//      kept with the state, recipeOf, through every carry, solve and frame after.) What c0 makes is its integral, not its sample on some nodes (madeOf): a grid is no process, so onto new nodes alone every total is
//      kept, a salt's and a neutral species' alike. But a fixed charge's profile is read afresh there, and the ions c0 set beside it follow it by that much
//      charge (resampled). What can't move isn't moved. The
//      rest is the lengthened profile, every concentration as it was, and no more than the totals and charges need: one multiplier for each total,
//      so that a reaction at equilibrium stays there (but between ions one of which can't move), and one ψ in each box for its net charge, which stays what it was, the new
//      material being neutral. A total that isn't c0's any
//      more is the lengthened profile's. Where the totals ask another charge than the boxes' have (walls of another area), the layers at a wall held at a voltage make it up;
//      and what still can't be had is said (2c).
//   3. The state is then put on the new device's algebraic rows (Gauss, faces, terminals) as a
//      transient's jump is (step-start.js projectStart, before = the carried state): every box keeps
//      its amount to 128 ulps (2's fed ions their levels), every terminal driven by a current or behind R its
//      whole charge, its plate's and the ions' in its boxes, and every floating conductor (a metal no contact
//      holds at a voltage through its own cell) its faces' charges summed. Those charges are the old state's: a
//      plate that holds no box (and a conductor's face levels, together) has its V̂ moved on the new device
//      before the projection until it stores it, to the projection's tolerance (restoreCharges), since an edit can change
//      how the carried unknowns make it (a plate's C doubled at its carried V doubles its charge); one with
//      boxes is given the total to keep (chargeTargets), so a pinned plate's own share follows its end box. Where no terminal is at a voltage the charges
//      say nothing of the whole device's level, which the currents set, and they are what they were: one terminal behind R keeps its V instead (grounding, step-start.js). A
//      charge that moves anyway is refused, never said as moved. (A driven contact whose voltage 2 keeps stores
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
//   3a. In a strictly neutral region (ε = 0) no row of rule 3 sets φ̂ along it, the currents do: φ̂ there, and a driven end's V̂, are those of one
//      backward-Euler step on, of no length to speak of (instant), and they alone: no amount is the step's, or a fast reaction would have gone on in no time.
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
//      Each light keeps the state's multiple of its definition, by name, through any of these rules; one the
//      old device didn't have is at its definition.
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
import { profileAt, c0At } from './definition.js';
import { evaluate, affine } from './assemble.js';
import { ideal } from './constitutive.js';
import { coverageStore } from './adsorption.js';
import { tableStore } from './host.js';
import { stateFacts, driveFacts, weightOf, conservedTotals } from './facts.js';
import { leftNullSpace } from './integer.js';
import { sample, stepNewton } from './step-newton.js';
import { projectStart, floatingConductors, chargelessTerminal, grounding, shiftFor } from './step-start.js';
import { floatingPlateSlots } from './clusters.js';
import { storagePlan } from './storage.js';
import { addTerm } from './kernels/sum.js';
import { crossSection } from './grid.js';
import { FARADAY, EPS0 } from './constants.js';
import { named, namedError, speciesLabel, told } from './names.js';
import { VISIBLE, fig } from './plain-words.js';
import { solution, amountLabels, summedLabel } from './readout.js';
import { stepEquation, carriedGaussRows } from './step-equation.js';
import { stateCurrent } from './state-current.js';
import { advance } from './advance.js';
import { energyOnto } from './energy.js';

const GRID_KEYS = ['hmin', 'hmax', 'ratio', 'minCells', 'hLeft', 'hRight'];
const isObject = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);
export class CarryError extends Error {
  constructor(message, fault) {
    super(message);
    this.name = 'CarryError';
    if (fault) this.fault = fault; // (refusals.js: its facts, for a page's words)
  }
}
const need = (ok, message, fault) => { if (!ok) throw new CarryError(message, fault); };

// --- the devices a state can come from: each model's family (its drive variants) and lineage
const families = new WeakMap(); // model → { root, byKinds, byKey }
// model → a WeakRef to the model regrid or edit made it from: a chain of edits holds no model it came
// from (a state holds only its model's key), so one no longer held is gone from the chain
const parents = new WeakMap();
// (a model's view with its lights dark is of its family: compile.js at)
const wholeOf = (model) => model.whole ?? model;
function familyOf(model) {
  model = wholeOf(model);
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

// (as the state's own controls leave it: its lights at 0 dark, compile.js at)
export function stateModel(model, state) {
  return ofState(model, state)?.at(state.controls) ?? null;
}
function ofState(model, state) {
  if (!state || !model) return null;
  if (state.modelKey === model.key) return wholeOf(model);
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
  const full = fillControls(m, controls, s?.controls);
  return { model: m.at(full), state: s, controls: full, warnings: warned };
}

// controls with each terminal and light they don't name as the state has it (own: the state's controls), R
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
  if (own.light) out.light = { ...own.light, ...controls.light };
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

const PROJECT = { rowTol: 2e-13, levelTol: 2e-14, stepTol: 1e-9, maxIterations: 60 };
// The projection's Newton at its floor (step-newton.js), RT: every box at its amount in a strong neutral salt, φ there is held by the
// charge on its walls alone, against the rounding of the ions' sums. It speaks only where every row already passes.
const FLOOR = 1e-6;

// The regions given another c0 (restarted, by name): where a cold start begins, which a carried state doesn't read. What nothing feeds would
// keep the old one's amount through every solve after, unsaid: refused. What baths and contacts feed is said, and a solve brings it there.
function keepsItsOwn(old, from, now, to, restarted) {
  const at = (model, name) => model.spec.regions.find((reg) => reg.name === name), same = (a, b) => Object.is(a, b) || Math.abs(a - b) <= 1e-9 * Math.abs(a), shape = (p) => JSON.stringify(p && [p.x, p.values], (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v));
  const sealed = new Set();
  for (const [model, means] of [[old, from], [now, to]]) for (const w of keptOf(model).conserved) for (const part of writtenLaw(model, means, w).parts.keys()) {
    const cut = part.lastIndexOf('@'), name = part.slice(0, cut), region = part.slice(cut + 1);
    if (!restarted.includes(region)) continue;
    const [a, b] = [old, now].map((m) => at(m, region)), i = old.spec.species.findIndex((q, k) => speciesName(old.spec, k) === name), j = now.spec.species.findIndex((q, k) => speciesName(now.spec, k) === name);
    if (i < 0 || j < 0 || !same(a.c0[i], b.c0[j]) || shape(a.c0Profile?.[i]) !== shape(b.c0Profile?.[j])) sealed.add(part);
  }
  const places = restarted.map((n) => `'${n}'`).join(', ');
  need(!sealed.size, `the c0 of region ${places} is another, and a carried state keeps what it holds: nothing feeds ${[...sealed].map((s) => s.replace('@', ' in ')).join(', ')}, so every solve from it would hold the old amount. Solve the new device cold (no from)`);
  return { code: 'carry.c0', message: `The concentrations shown in ${places} are still those from before this change: a new starting concentration is read only where a run starts afresh.`, fix: 'Start from the new c0: solve or advance without from.', detail: `the c0 of ${places} changed, and a carried state keeps its composition at every node` };
}

// start: the state is for a solve alone (live()'s slider, api.js starts): what shows it or steps on from it, its terminals'
// currents and the φ they set in a strictly neutral region (rule 3a), is left out, as the solve replaces both. Its amounts,
// its refusals and its words are the carry's whole.
export function carry(model, state, { from, start = false, restarted = [] } = {}) {
  try {
    if (!model || !model.layout) return told(undefined, { ok: false, reason: 'carry: a compiled model is required' });
    if (!state || typeof state !== 'object' || !state.u) return told(model.spec, { ok: false, reason: `carry: a state is required (a solve's, an advance's or a branch's), got ${state === null ? 'null' : typeof state}` });
    const own = stateModel(model, state);
    if (own && wholeOf(own) === wholeOf(model)) return told(model.spec, { ok: true, state, warnings: [], carried: { same: true } });
    const said = (r) => told(model.spec, r.ok ? r : { ...r, reason: `carry: ${r.reason}` });
    if (own) return said(carryBetween(model, own, state));
    const old = from ? stateModel(from, state) : origin(model, state);
    if (!old) return told(model.spec, { ok: false, reason: `carry: the state's device (its key ${state.modelKey}) is not one this device was made from by regrid, edit or a drive's variant (or is one no longer held): pass it, carry(model, state, { from: itsModel })` });
    const shaped = inSection(old, model).at(state.controls);
    return said(carryBetween(keptDrive(model, old, shaped), old, state, shaped, start, restarted));
  } catch (error) {
    if (error instanceof CarryError) return told(model?.spec, { ok: false, reason: `carry: ${error.message}`, ...(error.fault && { fault: error.fault }) });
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
function carryBetween(model, old, state, shaped = old, start = false, restarted = []) {
  try {
    return carryRun(model, old, state, shaped, start, restarted);
  } catch (error) {
    if (error instanceof CarryError) return { ok: false, reason: error.message, ...(error.fault && { fault: error.fault }), warnings: [] };
    throw error;
  }
}

// Across a temperature change (an edit of T) the unknowns are in other thermal units (η = μ̄/RT, φ̂ = φ/V_T): the state's potentials in
// volts and its levels in J/mol, s the old T over the new. What its boxes hold is put there after, as for any other edit, so an ion's level here is where its
// amount is looked for from, and a carrier's, kept, is the level its contacts hold it near.
function inUnitsOf({ layout: OL, spec }, state, s) {
  const flow = OL.kind.findIndex((kind) => ['velocity', 'compression', 'pressure'].includes(kind));
  need(flow < 0, `a carry across a temperature change (${spec.T} K to ${spec.T / s} K) can't put ${flow < 0 ? '' : named(spec, OL.keys[flow])} in the new temperature's units (a Maxwell–Stefan mixture's: planned): solve the edited device afresh`);
  return { u: state.u.map((v, r) => (['V', 'phi', 'level'].includes(OL.kind[r]) ? (v + state.uLo[r]) * s : v + state.uLo[r])), uLo: new Float64Array(OL.n) };
}

// model's unknowns from old's by meaning (rule 1), into u and uLo: a node's along its region, a name's by name, a terminal's
// voltage from a drive. seen(slot, list, w, o) as each is read. { exact: every one at an old node, invented: those with nothing }
function mapOnto(model, to, old, from, src, driveOf, u, uLo, seen = null) {
  const L = model.layout, two = new Float64Array(2), invented = [];
  let exact = true;
  for (let s = 0; s < L.n; s++) {
    const m = to.of[s];
    if (m.region !== undefined) {
      const list = from.nodes.get(groupOf(m));
      if (!list) { invented.push(L.keys[s]); continue; }
      if (!along(list, m.w, src.u, src.uLo, two)) exact = false;
      u[s] = two[0]; uLo[s] = two[1];
      seen?.(s, list, m.w, -1);
      continue;
    }
    const o = from.named.get(m.name);
    if (o !== undefined) { u[s] = src.u[o]; uLo[s] = src.uLo[o]; seen?.(s, null, 0, o); continue; }
    const tv = /^V@(.+)$/.exec(L.keys[s]);
    const t = tv ? old.terminals.findIndex((q) => q.name === tv[1]) : -1;
    if (t >= 0) { u[s] = driveOf(t); uLo[s] = 0; seen?.(s, null, 0, -1); continue; } // (a terminal the old device held at V: its drive)
    invented.push(L.keys[s]);
  }
  return { exact, invented };
}

function carryRun(model, old, state, shaped = old, start = false, restarted = []) {
  const L = model.layout, OL = old.layout, warnings = [];
  need(state.u instanceof Float64Array && state.uLo instanceof Float64Array && state.u.length === OL.n && state.uLo.length === OL.n, 'the state\'s unknowns don\'t match its own device');
  const switchOnly = familyOf(model) === familyOf(old);
  if (!switchOnly) compareDevices(old, model);
  const oldDrive = state.driveSample instanceof Float64Array ? state.driveSample : old.driveSample(state.controls ?? {});
  // (each light at the state's multiple, by name; one the old device didn't have at its definition's)
  const lights = model.layout.lights.map((name) => { const k = old.layout.lights.indexOf(name); return k < 0 ? 1 : oldDrive[old.terminals.length + k]; });
  model = model.at({ light: Object.fromEntries(model.layout.lights.map((name, k) => [name, lights[k]])) });
  const from = meanings(old), to = meanings(model);
  if (!switchOnly && restarted.length) warnings.push(keepsItsOwn(old, from, model, to, restarted));
  // (across a temperature change, the old state in the new T's units: inUnitsOf, above; its
  // carried error, a measure in the old units, is dropped, as a lost estimate. The old device's own
  // readings below (its amounts, its charges) read the state as it was)
  const sT = switchOnly ? 1 : old.spec.T / model.spec.T;
  const src = sT === 1 ? state : inUnitsOf(old, state, sT);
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
  const { exact, invented } = mapOnto(model, to, old, from, src, scaledDrive, u, uLo, (s, list, w, o) => {
    if (list) {
      if (E) { along(list, w, was.E, noLo, twoE); E[s] = twoE[0]; }
      if (was2) { along(list, w, was2.from, noLo, twoE); exFrom[s] = twoE[0]; cols.forEach((c, t) => { if (c) { along(list, w, c, noLo, twoE); exMost[s * nRef + t] = twoE[0]; } }); }
    } else if (o >= 0) { if (E) E[s] = was.E[o]; if (was2) { exFrom[s] = was2.from[o]; cols.forEach((c, t) => { if (c) exMost[s * nRef + t] = c[o]; }); } } else if (was2) exFrom[s] = u[s];
  });
  need(!invented.length, `the new device has ${invented.slice(0, 4).map((k) => named(model.spec, k)).join('; ')}${invented.length > 4 ? ` and ${invented.length - 4} more` : ''}, which the state has nothing to say about: carry would have to invent ${invented.length > 1 ? 'them' : 'it'}`);
  // (what the old device held that the new has no place for: a closed amount there would be lost)
  if (!switchOnly) {
    const kept = new Set(to.of.map(groupOf));
    const lost = [...new Set(from.of.map(groupOf))].filter((g) => !kept.has(g) && !g.startsWith('V@'));
    need(!lost.length, `the old device's ${lost.slice(0, 4).map((g) => JSON.stringify(g)).join(', ')} ${lost.length > 1 ? 'have' : 'has'} no place in the new one: carry would destroy ${lost.length > 1 ? 'them' : 'it'}`);
  }

  // the drive by terminal name: each terminal's own value, its kind the new device's (rule 5)
  const drive = Float64Array.from([...model.terminals.map((t, k) => {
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
  }), ...lights]);

  // (rule 3a: in strictly neutral water the currents set φ, and at a driven end V̂)
  const stepped = !switchOnly && strict(model);
  let out = { u, uLo }, laws = [], whole = null, at = null, had = null, recipe;
  recipe = recipeOf({ old, state, drive: oldDrive, from });
  if (switchOnly) {
    // rule 5: nothing moves
  } else {
    at = { old: shaped, state, drive: oldDrive, from };
    const grows = !switchOnly && model.spec.regions.some((reg, r) => reg.length !== shaped.spec.regions[r].length) ? cellsBefore(model, shaped, state, oldDrive) : null, same = !grows && sameNodes(model, shaped), before = { old, state, drive: oldDrive, from }, regrid = !same && sT === 1 && shaped === old && sameButGrid(shaped.definition, model.definition), backed = backgrounds(before);
    let written = null;
    if (regrid) {
      // a regrid alone (rule 2a): the new device is the old one on other nodes
      const on = oldAmountsOf(model, shaped, state, oldDrive, from, to);
      on.backed = backed;
      written = resampled(model, to, at);
      restock(model, shaped, from, on, written, false);
      whole = ledgerOf(model, shaped, on, to, false);
      out = settle(model, at, to, u, uLo, drive, false, on);
    } else {
      if (!same) {
        // an edit onto other nodes: the old device on them first, as it is
        const mid = onNodes(old, shaped, model, grows).at(state.controls), means = meanings(mid), m = { u: new Float64Array(mid.layout.n), uLo: new Float64Array(mid.layout.n) };
        const midDrive = Float64Array.from([...mid.terminals.map(({ name }) => { const q = old.terminals.findIndex((x) => x.name === name); return oldDrive[q] * (old.terminals[q].drive === 'I' ? sectionScale(old, shaped, name) : 1); }), ...oldDrive.subarray(old.terminals.length)]);
        const { invented: none } = mapOnto(mid, means, old, from, state, (j) => oldDrive[j], m.u, m.uLo);
        need(!none.length, `on the new device's nodes the old one has ${none.slice(0, 3).map((k) => named(mid.spec, k)).join('; ')}, which the state has nothing to say about`);
        const on = oldAmountsOf(mid, shaped, state, oldDrive, from, means);
        on.backed = backed;
        restock(mid, shaped, from, on, resampled(mid, means, at), false);
        written = writtenTotals(model, to, before, recipe);
        at = { old: mid, state: settle(mid, at, means, m.u, m.uLo, midDrive, false, on, written), drive: midDrive, from: means };
        const again = sT === 1 ? at.state : inUnitsOf(mid, at.state, sT);
        // (node for node: theirs are the new one's, wherever each was)
        mapOnto(model, to, mid, meanings({ spec: { ...mid.spec, grid: model.spec.grid }, layout: mid.layout }), again, (j) => (sT !== 1 && mid.terminals[j].drive !== 'I' ? midDrive[j] * sT : midDrive[j]), u, uLo);
      }
      // the edit, from node to node (rule 2)
      written ??= writtenTotals(model, to, before, recipe);
      had = oldAmountsOf(model, at.old, at.state, at.drive, at.from, to);
      if (shaped !== old || model.spec.regions.some((reg, r) => reg.length !== old.spec.regions[r].length)) restock(model, at.old, at.from, had, written, true);
      whole = ledgerOf(model, at.old, had, to, true);
      if (stepped || !(sT === 1 && shaped === old && sameReadings(model, at.old, had.ows, u, uLo, drive))) out = settle(model, at, to, u, uLo, drive, true, had);
    }
    // (held to what c0 makes of it, summed from the definition, where it is c0's; else to what the state had)
    laws = keptOf(model).conserved.map((w) => { const law = whole(w), { key, moves, cold } = writtenLaw(model, to, w); return { ...law, total: moves ? written.get(key) ?? law.total : regrid && backed.has(key) ? cold : law.total }; });
  }
  // the laws' targets: the carried state's own amounts, by the new drive's conserved combinations
  const ws = evaluate(model, out.u, out.uLo, drive, sample(model).ws), gaussAllowance = allowanceOf(model, out, at ?? { old, state }, ws);
  const { amounts } = stateFacts(L, model.facts, ws);
  const targets = conservedTotals(model.drive().conserved, amounts, two);
  if (state.history?.step !== undefined) warnings.push({ code: 'carry.restart', note: true, message: `The time steps start afresh after this ${switchOnly ? 'switch' : 'edit'}: the next stretch opens with a simpler, shorter step.`, detail: `the state's transient history (its last step, ${state.history.step} s) is not carried${switchOnly ? ' across a switch of a drive\'s kind' : ' onto a new device'}: the next advance starts with a backward-Euler step` });
  const steady = switchOnly && state.status === 'steady';
  // (a carried state's terminal currents: its own, the Shockley–Ramo reading on the new device; a
  // switch's, the state's readings as they were, by name)
  let terminals;
  if (switchOnly) {
    if (state.terminals) terminals = Object.fromEntries(model.terminals.filter((t) => state.terminals[t.name]).map((t) => [t.name, { ...state.terminals[t.name] }]));
  } else if (!start) {
    const read = currentsAt(model, out.u, out.uLo, drive);
    if (read.why) warnings.push(currentUnread(read.why));
    terminals = read.terminals;
  }
  // rule 2c: each conserved total against the old state's, named and summed as r.amounts has it (a node's immobile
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
        need(uncharged(model, k) || classesOf(model, true).pinned.includes(k) || Math.abs(is - was) <= LAW_KEPT * Math.max(size, Math.abs(is)) + floor / FARADAY, `${t.name}'s stored charge (${FARADAY * was} → ${FARADAY * is} ${model.spec.geometry.type === 'planar' ? 'C/m²' : 'C'}, the ions in its boxes with it) moved, though it is driven by a current or behind R, which keeps it: the carry couldn't keep it`);
        return;
      }
      charges[t.name] = { before, after }; moved.push(t.name);
    });
    const unit = model.spec.geometry.type === 'planar' ? 'C/m²' : 'C';
    if (moved.length) {
      // (in the new lengths: a longer region brings its own)
      const fixedOld = had ? fixedCharges(at.old, had.ows, had.fixed) : fixedCharges(shaped, ows), fixedNew = fixedCharges(model, ws);
      const changed = [...fixedNew].filter(([r, q]) => fixedOld.has(r) && !(Math.abs(q - fixedOld.get(r)) <= 1e-9 * Math.max(Math.abs(q), Math.abs(fixedOld.get(r)))));
      const digits = (x) => Number(x.toPrecision(4)).toExponential();
      // (an edit's moved charge is matched by what the open stretches gained or lost, their levels kept
      // (rule 2): their reservoirs supplied it at once, where the device would have taken a transient)
      const regridOnly = sameButGrid(old.definition, model.definition);
      const supplied = regridOnly ? [] : suppliedAtOnce(model, ws, shaped, ows, had).filter(([name]) => !madeOrLost.has(name));
      const amountUnit = unit === 'C' ? 'mol' : 'mol/m²';
      const [first, ...rest] = moved, { before: q0, after: q1 } = charges[first], unseen = !changed.length && moved.every((n) => Math.abs(charges[n].after - charges[n].before) <= VISIBLE * Math.abs(charges[n].before)), also = rest.length ? ` (and on ${rest.join(', ')})` : '';
      warnings.push({
        code: 'carry.charge', terminals: charges, ...(amountsMoved.length && { amounts: amountsMoved }), ...((regridOnly || unseen) && { note: true }),
        message: regridOnly ? `On the new grid the charge on '${first}' reads ${fig(q1, 3)} ${unit} where it read ${fig(q0, 3)}${also}: one grid's error against the other's, the finer grid's the better.`
          : changed.length ? `This edit left ${fig(changed[0][1] - fixedOld.get(changed[0][0]), 3)} ${unit} of net charge in region '${changed[0][0]}': its fixed charge changed and the mobile charges sealed in with it did not.`
          : `This edit moved the charge on '${first}' from ${fig(q0, 3)} to ${fig(q1, 3)} ${unit} at once${also}, where a real device would pass a current for a moment, which isn't shown.`,
        ...(!regridOnly && { fix: changed.length ? `Give the mobile charges of region '${changed[0][0]}' the c0 that balances it, and solve cold (no from).` : 'An edit is at once; to see the current, change the drive in an advance instead.' }),
        detail: `the carry moved the stored charge of ${moved.map((n) => `${n} (${digits(charges[n].before)} → ${digits(charges[n].after)} ${unit})`).join(', ')}, held at a voltage: its charge is what Gauss makes of the carried state, not kept${changed.length ? `; region ${changed.map(([r, q]) => `'${r}''s fixed charge goes from ${digits(fixedOld.get(r))} to ${digits(q)} ${unit}`).join(', ')} while its sealed amounts are kept, so the difference is its net charge, held against the terminals (to have it neutral, give its sealed ions the c0 that balances the new charge, and solve afresh)` : regridOnly ? ' (a regrid moves a charge profile by its grid error)' : ''}${supplied.length ? `; the stretches open to a reservoir keep their levels in a carry, so their reservoirs supplied ${supplied.map(([name, d]) => `${name} ${d > 0 ? '+' : ''}${digits(d)}`).join(', ')} ${amountUnit} at once, and the transient that would bring it (the charge flowing through the device to its new place) is skipped: to see it, advance the state from before the edit under a drive that makes the change (a gate written as two ports, the part removed stepped to its zero-charge voltage)` : ''}`,
      });
    }
  }
  if (amountsMoved.length) {
    const unit = model.spec.geometry.type === 'planar' ? 'mol/m²' : 'mol', at = (x) => Number(x.toPrecision(5)).toExponential();
    const by = ({ before, after }) => { const p = 100 * Math.abs((after - before) / before); return p >= 1e-4 && p < 1e4 ? ` (${Number(p.toPrecision(2))}% ${Math.abs(after) > Math.abs(before) ? 'more' : 'less'})` : ''; };
    const many = amountsMoved.length > 1, message = `${amountsMoved.map((m) => `${m.what} went from ${at(m.before)} to ${at(m.after)} ${unit}${by(m)}`).join('; ')}. No process in the device can do that: the carry made or lost the difference, and a solve or an advance from this state keeps the new amount${many ? 's' : ''}. To have the right one${many ? 's' : ''}, solve the new device afresh, from no state`;
    const [worst] = amountsMoved;
    // (a doped bar's minority carrier, sealed in at its equilibrium: too few to pass a thousandth of the current)
    const few = [...madeOrLost].every((name) => name === 'e-' || name === 'h+') && amountsMoved.every(({ before, after }) => Math.max(Math.abs(before), Math.abs(after)) <= 1e-3 * ions);
    warnings.push({ code: 'carry.amount', amounts: amountsMoved, ...(few && { note: true }), message: `This edit changed the amount of ${worst.what} from ${at(worst.before)} to ${at(worst.after)} ${unit}${by(worst)}${many ? `, and ${amountsMoved.length - 1} more` : ''}, though nothing in the device could.`, fix: `Solve the new device cold (no from) for the right amount${many ? 's' : ''}.`, detail: `the carry changed what the device conserves: ${message}` });
  }
  const next = {
    modelKey: model.key, u: out.u, uLo: out.uLo, targets, driveSample: drive, controls: model.controlsOf(drive),
    ...(recipe && { recipe }), status: steady ? 'steady' : 'carried', ...(state.time !== undefined && { time: state.time }),
    ...(steady && state.certified && { certified: state.certified }), ...(terminals && { terminals }),
    // (rule 4: Gauss's stable form, where the state's steps were in it)
    ...(!steady && state.history?.gaussFirst === true && { history: { gaussFirst: true } }),
    ...(gaussAllowance && { gaussAllowance }),
    // (a switch of a terminal's drive is the same device, so its run goes on; an edit's or a regrid's begins one)
    ...(switchOnly && state.energy && { energy: energyOnto(model, old, state.energy) }),
    ...(E ? { carried: { E, efolds: was.efolds ?? 0, ...(was2 && !colOf.includes(-1) && { excursion: { from: exFrom, refs: exRefs, most: exMost } }), ...(was.largest && { largest: was.largest }), ...(was.capped && { capped: true }) } } : was?.lost ? { carried: { lost: was.lost } } : was?.unpromised && { carried: { unpromised: true } }),
  };
  // Rule 3a: nothing stores a charge there, so φ and V̂ answer to the currents. They are one step's, of no length to speak of, and they alone: every
  // amount stays, its level with the φ beside it, and the state goes on the rows again
  if (stepped && out.again && !start) {
    const t1 = instant(model), step = (from) => advance(model, { ...from, time: 0, carried: undefined }, {}, { t0: 0, t1, initialStep: t1, promise: false, rtol: 0.1, atol: 10, maxAttempts: 4 }), on = step(next);
    if (on.ok) {
      const by = new Float64Array(model.spec.grid.nNodes), x = { u: Float64Array.from(on.state.u), uLo: Float64Array.from(on.state.uLo) };
      for (let r = 0; r < L.n; r++) if (L.kind[r] === 'phi' && L.node[r] >= 0) by[L.node[r]] = x.u[r] - out.u[r] + (x.uLo[r] - out.uLo[r]);
      for (let r = 0; r < L.n; r++) if (L.kind[r] !== 'phi' && L.kind[r] !== 'V' && L.node[r] >= 0) { two[0] = out.u[r]; two[1] = out.uLo[r]; if (L.kind[r] === 'level') addTerm(two, 1, L.gauge[r] * by[L.node[r]], 0); x.u[r] = two[0]; x.uLo[r] = two[1]; }
      try {
        const done = out.again(x), ws = evaluate(model, done.u, done.uLo, drive, sample(model).ws), allowance = allowanceOf(model, done, at, ws);
        // (only where it is on the rows as advance asks them of a start, and a step goes on from it: a port's plate stores in every box, and what the step moved
        // there can stay a residual. Else the state as it was, whose φ the next step sets)
        const put = { ...next, u: done.u, uLo: done.uLo, gaussAllowance: allowance ?? undefined, ...(on.state.terminals && { terminals: on.state.terminals }) };
        if (ws.F.every((f, r) => ['balance', 'terminal', 'state'].includes(L.rowKind[r]) || Math.abs(f) <= Math.max(PROJECT.rowTol * ws.scale[r] + PROJECT.levelTol * ws.rowJ[r], allowance?.[r] ?? 0) + Number.MIN_VALUE) && step(put).ok) {
          Object.assign(next, put);
          if (!allowance) delete next.gaussAllowance;
          if (on.state.terminals) for (let k = warnings.length; k--;) if (warnings[k].code === 'carry.current') warnings.splice(k, 1);
        }
      } catch (error) { if (!(error instanceof CarryError)) throw error; }
    }
  }
  return { ok: true, state: next, warnings, carried: { exact: switchOnly || exact, switched: switchOnly, ...(Object.keys(charges).length && { charges }) } };
}

const strict = ({ spec }) => spec.regions.some((reg) => { const m = spec.materials[reg.material]; return m.epsr === 0 && !m.conductor; });
// (a ten-millionth of the time anything takes to cross the thinnest cell)
const instant = ({ spec: { grid, materials } }) => { let h = Infinity, D = 0; for (let g = 0; g < grid.segLength.length; g++) if (grid.segLength[g] > 0) h = Math.min(h, grid.segLength[g]); for (const m of materials) for (const d of m.D ?? []) D = Math.max(D, d || 0); return (1e-7 * h * h) / (D || 1); };

// each terminal's current at a state of model (A/m², into the device), the drive held still: the
// step's Shockley–Ramo reading (state-current.js), as advance reads a step's; { terminals } or
// { terminals of NaN, why }
const READ = { rowTol: 2e-13, levelTol: 2e-14, balanceTol: 1e-8 };
// its warning, where it can't be
export const currentUnread = (why) => ({ code: 'carry.current', message: `The currents just after this edit couldn't be read: what is shown for them is missing, or not theirs.`, fix: 'Solve or advance once from this state before showing a current; where neither goes, solve cold (no from).', detail: `the carried state's terminal currents can't be read on the new device (${why}): they are NaN until a solve or a step (in a strictly neutral device, the one instant's that settled its voltages)` });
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
  const out = new Map();
  for (const st of model.layout.stores) if (st.of === 'species' && st.species >= 0) {
    const name = speciesLabel(model.spec, st.species); // (a surface's too)
    out.set(name, (out.get(name) ?? 0) + ws.amount[st.index]);
  }
  return out;
}
// what a carry made or took of each species (new less old, its sealed amounts kept to rounding: the
// open stretches' change), past 1e-9 of the species' amount: [[name, change]]
function suppliedAtOnce(model, ws, old, ows, had) {
  const before = speciesAmounts(old, ows), after = speciesAmounts(model, ws);
  // (a longer region's own material isn't supplied)
  if (had?.fixed) for (const boxes of had.was.places.values()) for (const { st, amount, held } of boxes) if (held) { const name = speciesLabel(old.spec, st.species); before.set(name, before.get(name) + (amount[0] - held[0]) + (amount[1] - held[1])); }
  return [...after].filter(([name, a]) => before.has(name) && !(Math.abs(a - before.get(name)) <= 1e-9 * Math.max(Math.abs(a), Math.abs(before.get(name)))))
    .map(([name, a]) => [name, a - before.get(name)]);
}
// whether two definitions differ only in their grids (a regrid's pair)
function sameButGrid(a, b) {
  const strip = (def) => JSON.stringify({ ...def, grid: undefined, regions: def.regions?.map((r) => (r && typeof r === 'object' ? { ...r, grid: undefined } : r)) });
  return strip(a) === strip(b);
}

function fixedCharges(model, ws, fixed = null) {
  const out = new Map(), { grid, regions } = model.spec;
  for (const st of model.layout.stores) {
    const m = /^fixed@(\d+)$/.exec(st.id ?? '');
    if (!m) continue;
    const r = regions[grid.nodeRegion[+m[1]]].name;
    out.set(r, (out.get(r) ?? 0) + FARADAY * st.charge * (fixed ? fixed[+m[1]] : ws.amount[st.index]));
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
    const b = { st, box: st.box, row: st.row, measure: st.measure, lo: 0, hi: 0, amount: new Float64Array(2) };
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
    if (box) { addTerm(box.amount, 1, ows.amount[st.index], 0); if (st.isotherm) box.excess = (box.excess ?? 0) + ows.amount[st.index]; }
  }
  return { ows, byGroup, was, now };
}

// --- what a definition's c0 makes of each total nothing changes (rule 2d)
const still = (model, st) => { const mat = model.spec.materials[model.spec.regions[model.spec.grid.nodeRegion[st.box]].material]; return !mat.ms && !(mat.D?.[st.species] > 0); };
// a store's share of a combination w over stretches and terminals (facts.js's pairs): through its stretch, or the terminal that holds its box
function shareOfStore(model, w) {
  const of = new Map(w), { layout: L, facts: D } = model;
  return (st) => { if (st.row < L.n) return (st.row >= 0 && of.get(D.stretches.id[st.row])) || 0; const rb = L.readbacks[st.row - L.n]; return (rb.gauge && of.get(D.ns + rb.terminal) * rb.gauge) || 0; };
}
// What a definition's c0 makes of each species in each region, on any nodes, by 'species@region': { whole, ∫ c0 dV itself, beside, what a fixed charge's own
// sample asks of it }. A profile's sample on one grid or another differs (a pulse's, by its size), and a grid is no process, so nothing but whole is c0's. But a fixed charge is
// its sample, and the ions c0 set beside it are its counterpart: they differ from whole by as much charge in each region as c0's sample does, and no more than the
// fixed charge's does, each in proportion to z²c, as a potential would move them. A salt, a neutral species: none. Both are the device's own, so a state taken through any
// grids and lengths and back has what it had.
const PANELS = 1024, makes = new WeakMap();
function madeOf(model) {
  if (makes.has(model)) return makes.get(model);
  const { grid, regions, species, geometry } = model.spec, L = model.layout, out = new Map(), kept = new Set(), area = geometry && geometry.type !== 'planar' ? crossSection(geometry).at : () => 1, seen = new Map();
  for (const w of keptOf(model).conserved) { const share = shareOfStore(model, w); for (const st of L.stores) if (st.of === 'species' && !st.isotherm && /^region:/.test(st.record) && share(st)) kept.add(`${species[st.species].name}@${regions[grid.nodeRegion[st.box]].name}`); }
  regions.forEach((reg, r) => {
    const a = grid.x[grid.regionStart[r]], b = grid.x[grid.regionEnd[r]], size = grid.vol.slice(grid.regionStart[r], grid.regionEnd[r] + 1).reduce((v, x) => v + x, 0);
    const whole = (at, cuts = []) => {
      if (!at) return NaN;
      const ends = [a, ...[...new Set([...cuts, ...(geometry?.x ?? [])])].filter((x) => x > a && x < b).sort((p, q) => p - q), b]; // (each piece a cubic at most: a line of c0 through a sphere's shell)
      let sum = 0;
      for (let k = 1; k < ends.length; k++) { const n = cuts.length ? 2 : PANELS, h = (ends[k] - ends[k - 1]) / n; for (let j = 0; j < n; j++) { const x = ends[k - 1] + j * h; sum += (h / 6) * (at(x) * area(x) + 4 * at(x + h / 2) * area(x + h / 2) + at(x + h) * area(x + h)); } }
      return sum;
    };
    seen.set(reg.name, { fixed: reg.fixedProfile ? whole((x) => profileAt(reg.fixedProfile, x), reg.fixedProfile.x) : reg.fixedCharge * size, sampled: 0, ions: new Map(), whole: (i) => (reg.c0Profile?.[i] ? whole(reg.c0Profile[i].at, reg.c0Profile[i].x) : reg.c0?.[i] * size) });
  });
  for (const st of L.stores) {
    const reg = regions[grid.nodeRegion[st.box]], of = seen.get(reg?.name);
    if (/^fixed@/.test(st.id)) of.sampled += st.charge * st.measure * (reg.fixedProfile ? profileAt(reg.fixedProfile, grid.x[st.box]) : reg.fixedCharge);
    else if (st.of === 'species' && !st.isotherm && /^region:/.test(st.record)) { if (!of.ions.has(st.species)) of.ions.set(st.species, { sampled: 0, moves: false }); const q = of.ions.get(st.species); q.sampled += st.measure * c0At(reg, st.species, grid.x[st.box]); q.moves ||= !still(model, st); }
  }
  for (const [name, { ions, whole, ...charge0 }] of seen) {
    let { fixed, sampled } = charge0;
    const all = [...ions].map(([i, q]) => ({ i, z: species[i].z, n: whole(i), ...q }));
    // (a background written as ions that can't move is as fixed)
    for (const q of all) if (q.z && !q.moves && q.n > 0) { fixed += FARADAY * q.z * q.n; sampled += FARADAY * q.z * q.sampled; }
    const set = all.filter((q) => q.z && q.moves && q.n > 0 && kept.has(`${species[q.i].name}@${name}`));
    const most = (fixed - sampled) / FARADAY, asked = set.reduce((v, q) => v + q.z * (q.sampled - q.n), 0), charge = Math.sign(most) * Math.min(Math.abs(most), Math.max(0, Math.sign(most) * asked)), size = set.reduce((v, q) => v + q.z * q.z * q.n, 0);
    for (const q of all) out.set(`${species[q.i].name}@${name}`, { whole: q.n, beside: charge && set.includes(q) ? (q.z * q.n * charge) / size : 0 });
  }
  makes.set(model, out);
  return out;
}
// The combination's name on any nodes, its total by c0's sample on these and by c0 itself (cold, made: NaN where c0 doesn't say), what of made is a fixed charge's
// sample (beside), whether any of it moves, and whether it counts an ion
function writtenLaw(model, means, w) {
  const share = shareOfStore(model, w), { grid, regions } = model.spec, name = new Set(w.filter(([q]) => q >= model.facts.ns).map(([q, x]) => `${x}·${model.terminals[q - model.facts.ns].name}`)), two = new Float64Array(2), parts = new Map();
  let moves = false, known = true, charged = false, made = 0, beside = 0;
  for (const st of model.layout.stores) {
    const x = st.of === 'species' && !st.isotherm ? share(st) : 0;
    if (!x) continue;
    if (!/^region:/.test(st.record)) { known = false; continue; }
    const reg = regions[grid.nodeRegion[st.box]], at = `${speciesName(model.spec, st.species)}@${reg.name}`;
    name.add(`${x}·${at}`); parts.set(at, x); moves ||= !still(model, st); charged ||= st.charge !== 0;
    addTerm(two, x * st.measure, c0At(reg, st.species, grid.x[st.box]), 0);
  }
  for (const [at, x] of parts) { const of = madeOf(model).get(at); made += x * ((of?.whole ?? NaN) + (of?.beside ?? 0)); beside += x * (of?.beside ?? 0); }
  return { w, key: [...name].sort().join('\n'), parts, moves, charged, cold: known ? two[0] + two[1] : NaN, made: known ? made : NaN, beside };
}
// a state's total of a combination over its stretches and terminals, and its terms' sizes summed
function totalsOf({ old, state, drive }) {
  const { amounts } = stateFacts(old.layout, old.facts, evaluate(old, state.u, state.uLo, drive, sample(old).ws));
  return (w) => { let sum = 0, gross = 0; for (const [q, x] of w) { sum += x * amounts[q]; gross += Math.abs(x * amounts[q]); } return { sum, gross }; };
}
// How each total stands to what c0 makes (state.recipe, by name): how much more it is, over the shape's section, or null: a history. Asked once, of a state that has
// none, whether it is c0's still: to a part in a hundred of what c0 makes, or of its sample on these nodes, a cold start's own. Kept from then on, through carries, solves and
// frames, as long as the total is what it says; and asked again of none, since on other nodes or in another section the same amounts look like neither.
// One that isn't a total here, nor made up of those that are, is a history from here on, its ions having gone out or mixed with others, but for one that can't move here, which keeps its
// answer. One that is new is what those that make it up are, each as often as it counts them (two regions joined, 2 A = B switched on), and where they don't, a history: some of it
// came from outside, or was mixed with more.
function recipeOf({ old, state, drive, from }) {
  const sums = totalsOf({ old, state, drive }), had = state.recipe, out = {}, s = girth(old), laws = keptOf(old).conserved.map((v) => writtenLaw(old, from, v)).filter(({ moves }) => moves);
  if (!had) { for (const { w, key, cold, made } of laws) { const { sum, gross } = sums(w); out[key] = Number.isFinite(made) && Math.min(Math.abs(sum - made), Math.abs(sum - cold)) <= 1e-2 * gross ? (sum - made) / s : null; } return out; }
  const { regions, species, materials } = old.spec, stopped = new Set(regions.flatMap((reg) => species.filter((q, i) => !materials[reg.material].ms && materials[reg.material].D?.[i] === 0).map((q) => `${q.name}@${reg.name}`)));
  const live = Object.entries(had).filter(([, o]) => o !== null), here = laws.map(({ key }) => [key, 1]);
  for (const [key, o] of Object.entries(had)) out[key] = o !== null && ([...countsOf(key).keys()].some((x) => stopped.has(x)) || madeUpOf(key, here) !== null) ? o : null;
  for (const { w, key, made } of laws) {
    const { sum, gross } = sums(w), o = had[key] ?? madeUpOf(key, live);
    out[key] = o !== null && Math.abs(sum - (made + o * s)) <= 1e-6 * gross ? o : null;
  }
  return out;
}
// what a combination's name counts: how often each species in each region, and each terminal
const countsOf = (key) => new Map(key.split('\n').map((x) => [x.slice(x.indexOf('·') + 1), Number(x.slice(0, x.indexOf('·')))]));
// Σ a·value over the named ones, [name, value], that add up to key, each a times; null where none do
function madeUpOf(key, named) {
  const want = countsOf(key), rows = [...new Set([...want.keys(), ...named.flatMap(([n]) => [...countsOf(n).keys()])])], A = rows.map((x) => [...named.map(([n]) => countsOf(n).get(x) ?? 0), want.get(x) ?? 0]), n = named.length, at = [];
  for (let c = 0, r = 0; c < n && r < A.length; c++) {
    let p = r;
    for (let q = r + 1; q < A.length; q++) if (Math.abs(A[q][c]) > Math.abs(A[p][c])) p = q;
    if (Math.abs(A[p][c]) < 1e-9) continue;
    [A[r], A[p]] = [A[p], A[r]];
    for (let q = 0; q < A.length; q++) if (q !== r) { const f = A[q][c] / A[r][c]; if (f) for (let e = c; e <= n; e++) A[q][e] -= f * A[r][e]; }
    at.push(c); r++;
  }
  if (A.slice(at.length).some((row) => Math.abs(row[n]) > 1e-9)) return null;
  return at.reduce((v, c, r) => v + (A[r][n] / A[r][c]) * named[c][1], 0);
}
// (a section the shape alone gives, whatever the lengths: a length brings none of the difference)
const girth = ({ spec: { geometry } }) => { if (!geometry || geometry.type === 'planar') return 1; const A = crossSection(geometry), x = geometry.x; return x ? A.integral(x[0], x.at(-1)) / (x.at(-1) - x[0]) : A.at(0); };
// What each such total is to be in the new device's shape, by name: what c0 makes there of what it counts, and as much more. They are the old device's totals, whatever the
// new one joins or lets react besides: its shape is filled first, and one it makes of them comes out their sum. (Not one it parts in two: which of it went where is no matter of c0. One that would leave next to nothing is a history from here on)
function writtenTotals(model, to, { old, from }, recipe) {
  const totals = new Map(), s = girth(model), now = madeOf(model), here = keptOf(model).conserved.map((w) => writtenLaw(model, to, w)).filter(({ moves }) => moves).map(({ key }) => [key, 1]), same = new Set(here.map(([key]) => key));
  for (const { key, parts } of keptOf(old).conserved.map((w) => writtenLaw(old, from, w))) if (Number.isFinite(recipe[key]) && (same.has(key) || madeUpOf(key, here) === null)) {
    let made = 0;
    for (const [at, x] of parts) { const of = now.get(at); made += x * ((of?.whole ?? NaN) + (of?.beside ?? 0)); }
    if (!(made > 0)) continue;
    const total = made + recipe[key] * s;
    if (total > 1e-2 * made) totals.set(key, total); else recipe[key] = null;
  }
  return totals;
}
// The same on other nodes alone: what it is, but for what a fixed charge's sample there asks (madeOf)
function resampled(model, to, at) {
  if (!model.spec.regions.some((reg) => reg.fixedProfile || reg.c0Profile?.some((p, i) => p && model.spec.materials[reg.material].D?.[i] === 0))) return new Map();
  const sums = totalsOf(at), was = new Map(keptOf(at.old).conserved.map((v) => writtenLaw(at.old, at.from, v)).filter(({ moves }) => moves).map((law) => [law.key, law])), totals = new Map();
  for (const { key, beside } of keptOf(model).conserved.map((w) => writtenLaw(model, to, w))) { const then = was.get(key); if (then && beside !== then.beside) totals.set(key, sums(then.w).sum + (beside - then.beside)); }
  return totals;
}

// Of the totals each box has of its own, the names of those that count an ion and are c0's in every box
function backgrounds({ old, state, drive, from }) {
  const { amount } = evaluate(old, state.u, state.uLo, drive, sample(old).ws), out = new Set(), off = new Set();
  for (const { w, key, moves, charged, cold } of keptOf(old).conserved.map((v) => writtenLaw(old, from, v))) if (!moves && charged) {
    const share = shareOfStore(old, w);
    out.add(key);
    if (!(Math.abs(old.layout.stores.reduce((v, st) => v + (st.of === 'species' && !st.isotherm ? share(st) * amount[st.index] : 0), 0) - cold) <= 1e-9 * cold)) off.add(key);
  }
  for (const key of off) out.delete(key);
  return out;
}

// A port's surface goes with its window and not with its boxes, which the window's ends cut: as much on each length of electrode as was on that place (a box the window
// reaches only now as the nearest it reached). Each surface's list in was made one entry a box of now's, its amounts the old boxes' nearest it, and grown to what it comes to have.
function onWindows(was, now) {
  for (const [g, list] of was.places) {
    const to = now.places.get(g);
    if (!to?.length || !/^port:/.test(list[0].st.record)) continue;
    const nearest = (xs, box) => xs.reduce((m, x) => (Math.abs(x.box - box) < Math.abs(m.box - box) ? x : m)), on = to.map((b) => ({ ...nearest(list, b.box), box: b.box, measure: b.measure, amount: new Float64Array(2) }));
    const dense = to.map((b) => { const o = nearest(list, b.box); return (o.amount[0] + o.amount[1]) / o.measure; }), sum = (xs) => xs.reduce((v, x) => v + x, 0);
    for (const o of list) { const { amount } = nearest(on, o.box); addTerm(amount, 1, o.amount[0], o.amount[1]); }
    // (the whole goes as the window's electrode does: kept where that is kept)
    const held = on.map(({ amount }) => amount[0] + amount[1]), want = to.map((b, k) => dense[k] * b.measure), all = (sum(held) * sum(to.map((b) => b.measure))) / sum(list.map((o) => o.measure)) / sum(want);
    if (!Number.isFinite(all) || held.some((v) => !(v > 0))) continue;
    on.forEach((o, k) => { o.grown = (want[k] * all) / held[k]; });
    was.places.set(g, on);
  }
}

// Rule 2d. The old state's amounts (had), each box grown as the new device has it (its nodes the new one's; or, onto other nodes, as it was), put at the
// totals written: every concentration as it was, and then no more than that needs. What can't move isn't moved. The rest are f·b·exp(Σ xλ − zψw): one λ for
// each written total, x what the species counts in it (so a reaction at equilibrium stays there), and one ψ in each box, for its net charge, which stays
// what it was: the new material comes neutral. Fed ions and carriers count in that, and w is 1 for an ion that moves, and falls to
// 0 with its D, whatever its region: one that all but can't is carried as one that can't.
const FROZEN = 1e-30; // m²/s
function restock(model, old, from, had, totals, onto) {
  if (!onto && !totals.size) return;
  const { was, now, ows } = had, L = old.layout, n = L.n, { grid, regions, materials } = old.spec, next = model.spec, grown = grid.vol.map((v, g) => (onto && v > 0 ? next.grid.vol[g] / v : 1));
  const laws = keptOf(old).conserved.map((w) => writtenLaw(old, from, w)), asked = laws.filter((law) => totals.has(law.key)), shares = asked.map(({ w }) => shareOfStore(old, w)), boxes = new Map(), tied = new Map(old.spec.faces.flatMap((fc, f) => (fc.links?.some((l, i) => l === 'equilibrium' && old.spec.species[i].z) ? [[grid.regionStart[f + 1], grid.regionEnd[f]]] : []))), at = (b) => { const g = tied.get(b) ?? b; if (!boxes.has(g)) boxes.set(g, { in: [], charge: 0, net: 0 }); return boxes.get(g); };
  if (grown.every((f) => f === 1) && !asked.length) return;
  if (onto) onWindows(was, now);
  // (a dopant, a site and what sits on it: what can't move has its totals box by box, each as it was, but for what c0 is there now beside what it was)
  const apart = new Map(), cells = new Map();
  for (const [g, list] of was.places) list.forEach((o, k) => { const q = old.facts.stretches.id[o.row]; if (o.row < n) cells.set(q, [...(cells.get(q) ?? []), { o, to: now.places.get(g)?.[k] }]); });
  for (const { w, moves } of laws) if (!moves) {
    let then = 0, c0 = 0;
    if (onto) for (const [q, x] of w) for (const { o, to } of cells.get(q) ?? []) { then += x * o.measure * grown[o.box] * c0At(regions[grid.nodeRegion[o.box]], o.st.species, grid.x[o.box]); c0 += x * to.measure * c0At(next.regions[next.grid.nodeRegion[to.box]], to.st.species, next.grid.x[to.box]); }
    for (const [q] of w) apart.set(q, then > 0 && c0 > 0 ? c0 / then : 1);
  }
  const { amounts } = stateFacts(L, old.facts, ows), missing = asked.map(({ key, w }) => totals.get(key) - w.reduce((v, [q, x]) => v + x * amounts[q], 0));
  had.fixed = new Float64Array(grid.nNodes);
  for (const st of L.stores) if (/^fixed@/.test(st.id)) {
    const p = regions[grid.nodeRegion[st.box]].fixedProfile, a = ows.amount[st.index];
    had.fixed[st.box] = onto && p ? (profileAt(p, next.grid.x[st.box]) / FARADAY) * st.measure * grown[st.box] * st.charge : a * grown[st.box];
    at(st.box).charge += st.charge * (a - had.fixed[st.box]); at(st.box).net += st.charge * a;
  }
  const parts = [];
  for (const [g, list] of was.places) list.forEach((o, k) => {
    const { st } = o, f = o.grown ?? grown[o.box], excess = o.excess ?? 0, held = o.amount, b = f * (held[0] + held[1] - excess), reg = regions[grid.nodeRegion[o.box]], z = st.charge, unmoved = was.still.has(g);
    const lone = unmoved && st.row < n ? apart.get(old.facts.stretches.id[st.row]) : undefined, a = b * (lone ?? 1);
    o.held = held; o.amount = Float64Array.of(a, 0); addTerm(o.amount, 1, excess, 0);
    if (!/^region:/.test(st.record) || materials[reg.material].conductor) return;
    const x = lone !== undefined ? null : shares.map((share) => share(st)), mat = materials[reg.material], fast = unmoved ? 0 : mat.ms ? 1 : mat.D[st.species] / (mat.D[st.species] + FROZEN);
    shares.forEach((share, i) => { missing[i] -= share(st) * (a - (held[0] + held[1] - excess)); });
    at(o.box).charge += z * (held[0] + held[1] - excess - a); at(o.box).net += z * (held[0] + held[1] - excess);
    const e = { o, z, x, b, a, w: z && onto ? fast : 0, excess };
    if (x?.some((v) => v) || e.w) { at(o.box).in.push(e); parts.push(e); }
  });
  // (charge: by how much each box's ions are to make up, past f·b; missing: each total's)
  const line = [...boxes].sort((p, q) => p[0] - q[0]).map(([, b]) => b);
  for (const b of line) { b.in.ions = b.in.filter((e) => e.w); b.charge += b.in.ions.reduce((v, e) => v + e.z * e.b, 0); }
  // (whose charge can change: a layer's beside a wall held at a voltage, which takes up the rest; every layer's where none is)
  const free = new Map(model.terminals.map((t) => [t.name, t.drive === 'V'])), whole = grid.x.at(-1);
  for (const [g, b] of boxes) b.gives = Math.abs(b.net) * (free.get(grid.x[g] < whole / 2 ? 'left' : 'right') ? 1 : 0);
  if (!line.some((b) => b.gives)) for (const b of line) b.gives = Math.abs(b.net);
  // (a strictly neutral region's charge is what an electrode spread through a window of it holds there, so it goes with the window: as much on each length of it as was on that place, the
  // whole as it was, and none past its ends)
  const ML = model.layout, plates = onto ? next.ports.filter((p) => p.capacitance && next.materials[next.regions[p.region].material].epsr === 0) : [];
  for (const p of plates) {
    const was = new Map(old.spec.ports.find(({ name }) => name === p.name).nodes.map(({ g, w }) => [g, w])), now = new Map(p.nodes.map(({ g, w }) => [g, w])), on = [...new Set([...was.keys(), ...now.keys()])].sort((a, b) => a - b), share = on.map((g) => (now.get(g) ?? 0) / (was.get(g) ?? 0));
    if (share.every((v) => Math.abs(v - share[0]) <= 1e-9 * share[0]) || plates.some((q) => q !== p && q.region === p.region) || on.some((g) => model.facts.chargeBoxes.get(ML.slotOf.get(`phi@${g}`))?.channels.length !== 0)) continue;
    // (a box the window reaches only now has what the nearest it reached had)
    const list = on.map(at), then = list.map((b) => b.net), held = on.flatMap((g, k) => (was.has(g) ? [k] : [])), to = on.map((g, k) => { const j = held.reduce((m, q) => (Math.abs(q - k) < Math.abs(m - k) ? q : m)); return (then[j] / was.get(on[j])) * (now.get(g) ?? 0); }), all = then.reduce((v, q) => v + q, 0) / to.reduce((v, q) => v + q, 0);
    if (Number.isFinite(all)) list.forEach((b, k) => { b.charge += to[k] * all - then[k]; b.net = to[k] * all; });
  }
  // a box whose ions are all of one sign and can't give what is taken has its neighbour give it
  let owed = 0;
  for (const along of [line, [...line].reverse()]) for (const b of along) {
    const { ions } = b.in, sign = Math.sign(ions[0]?.z);
    if (!ions.length) continue;
    b.charge += owed; owed = 0;
    if (ions.some((e) => Math.sign(e.z) !== sign)) continue;
    const least = 1e-3 * ions.reduce((v, e) => v + Math.abs(e.z) * e.b, 0);
    if (sign * b.charge < least) { owed = b.charge - sign * least; b.charge = sign * least; }
  }
  const m = asked.length, size = asked.map(({ key }) => totals.get(key));
  // { y: each λ, and how much of its charge each such layer gains }, the amounts there, and what each total lacks
  const put = (y) => {
    for (const b of line) {
      for (const e of b.in) e.a = e.x ? e.b * Math.exp(e.x.reduce((v, x, i) => v + x * y[i], 0)) : e.b;
      const { ions } = b.in, psi = ions.length ? shiftFor(ions.map((e) => [e.a, e.z, e.w]), b.charge + y[m] * b.gives) ?? 0 : 0;
      for (const e of ions) e.a *= Math.exp(-e.z * e.w * psi);
    }
    const lacks = missing.map((v, i) => parts.reduce((t, e) => t - (e.x ? e.x[i] * (e.a - e.b) : 0), v));
    return { y, lacks, far: lacks.reduce((v, x, i) => Math.max(v, Math.abs(x) / size[i]), 0) };
  };
  const meet = (layers) => {
    let on = put(new Float64Array(m + 1));
    for (let it = 0, last = Infinity; it < 60 && on.far > 1e-14 && !(on.far <= 1e-11 && on.far > 0.5 * last); it++) {
      const J = Array.from({ length: m + 1 }, () => new Float64Array(m + 1));
      last = on.far;
      for (const { in: list, gives } of line) {
        const S = list.ions.reduce((v, e) => v + e.z * e.z * e.w * e.a, 0), to = asked.map((_, j) => list.ions.reduce((v, e) => v + (e.x ? e.x[j] * e.z * e.a : 0), 0) / (S || 1));
        for (const e of list) if (e.x) for (let i = 0; i < m; i++) if (e.x[i]) { for (let j = 0; j < m; j++) J[i][j] += e.x[i] * e.a * (e.x[j] - e.z * e.w * to[j]); if (layers && S) J[i][m] += (e.x[i] * e.z * e.w * e.a * gives) / S; }
      }
      const step = solveSpare(J, [...on.lacks, 0], [...size, 1], 1e-12), big = step.reduce((v, x) => Math.max(v, Math.abs(x)), 0);
      if (!(big > 0)) break;
      on = put(step.map((v, i) => on.y[i] + v * Math.min(1, 3 / big)));
    }
    return on;
  };
  // (totals that ask another charge than the boxes' have the layers grow by a share, as walls of another area do; and where that can't be, the
  // charges, and what that misses is said)
  const plain = meet(false).far;
  if (!(plain <= 1e-12)) { const grown = meet(true).far; if (!(grown <= LAW_KEPT && grown < plain)) { if (plain <= LAW_KEPT) meet(false); else put(new Float64Array(m + 1)); } }
  for (const { o, a, excess, x, w } of parts) if (x || w) { o.amount.fill(0); addTerm(o.amount, 1, a, 0); addTerm(o.amount, 1, excess, 0); }
}

// The old state read by place: (w) → { w, total, gross }, a combination over the new device's stretches and
// terminals (facts.js's pairs) with its total in the old state, gross its terms' sizes summed. A stretch's term is
// what lay in its own boxes; a terminal's is its stored charge and what lay in the boxes it holds now. place: the two
// devices have one set of nodes, box for box; else an old box's amount is spread over the new ones it overlaps.
function ledgerOf(model, old, { ows, byGroup, was, now }, to, place) {
  const L = model.layout, OL = old.layout, D = model.facts, charges = stateFacts(OL, old.facts, ows).amounts, shares = new Map();
  const lay = (pick) => {
    const two = new Float64Array(2);
    for (const [g, boxes] of now.places) {
      if (!was.places.has(g) || !boxes.some(pick)) continue;
      if (place) boxes.forEach((b, k) => { if (pick(b)) { const { amount } = was.places.get(g)[k]; addTerm(two, 1, amount[0], amount[1]); } });
      else addShare(two, was.places.get(g), boxes, pick);
    }
    return two;
  };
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
        for (const list of was.places.values()) for (const b of list) { const rb = b.row >= OL.n && OL.readbacks[b.row - OL.n]; if (rb && rb.terminal === j && rb.gauge) { const { amount, held = amount } = b; add(-x * rb.gauge, held[0], held[1]); } }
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
// How each stretch is carried (rule 2), by what feeds it. A reservoir: a contact or port held at a voltage, its ion
// itself (not what a reaction makes of it, whose rate takes time; a face it passes by a rate is one stretch, a membrane's
// leak and a heterojunction's emission alike): the stretch's levels are kept. A
// driven terminal's boxes: a group, that terminal with the stretches and other driven terminals' boxes it exchanges
// ions with. Nothing: sealed. { laws [{ w, dirs, z }], open, pinned, media }:
//   open: the stretches whose levels are kept, not each box's amount; pinned: the driven terminals whose voltage is kept with them;
//   laws: the totals levels can't keep by themselves, each w with its dirs, the slots (levels, V̂s) that move together for it
//     and by how much: along w every exchange in a group keeps its affinity.
// level(row): whether a balance row's level is kept, not its box's amount.
// A group whose law spans several stretches (a contact that passes a salt's both ions: only their net charge can't
// change, the salt being the contact's to give) is open, with that law, as is, with none, one a reservoir feeds too, itself or through
// a reaction (holes at an open contact, recombining with electrons the other one feeds: carried as at its held voltage). A group of one ion,
// and a sealed stretch, keep their amounts by box (place); onto new nodes (place false) the ones that move are open
// too, each with its own total for a law, so that φ̂ follows by Gauss and no two ions' interpolations differ by a charge.
function classesOf(model, place) {
  const kept = keptOf(model);
  kept.classes ??= new Map();
  if (!kept.classes.has(place)) kept.classes.set(place, makeClasses(model, kept, place));
  return kept.classes.get(place);
}
function makeClasses(model, { driven, member }, place) {
  const L = model.layout, D = model.facts, { nodeRegion } = model.spec.grid, on = new Set(driven.filter((t) => holdsBoxes(L, t))), fed = new Set();
  const root = new Map(), find = (q) => { while (root.get(q) !== q) q = root.get(q); return q; }, at = (q) => { if (!root.has(q)) root.set(q, q); return find(q); };
  for (const t of on) at(D.ns + t); // (one that holds every box its ion has is a group alone)
  // the exchanges: one species between a held box, or a contact's reservoir, and the stretch or the other box beside it
  const columns = [];
  for (const { channel, col, terminals } of D.columns) {
    const species = new Set([...channel.rows].map((row) => L.species[row]).concat(channel.readback.map(({ h }) => L.readbacks[h].species)));
    if (!terminals.length || channel.ends.length !== 2 || species.size !== 1 || !col.size) continue;
    const driving = terminals.filter((t) => model.terminals[t].drive !== 'V');
    if (driving.length < terminals.length) { for (const q of col.keys()) if (q < D.ns || on.has(q - D.ns)) { fed.add(q); if (q >= D.ns) at(q); } continue; }
    if (!terminals.every((t) => on.has(t)) || !channel.readback.every(({ h }) => L.readbacks[h].node >= 0)) continue;
    const [first, ...others] = col.keys();
    for (const q of others) root.set(at(q), at(first));
    at(first);
    columns.push(col);
  }
  const groups = new Map();
  for (const q of root.keys()) { const g = find(q); if (!groups.has(g)) groups.set(g, []); groups.get(g).push(q); }
  const laws = [], open = new Set([...fed].filter((q) => q < D.ns)), pinned = [grounding(model)].filter((t) => t >= 0), levelsOf = (q) => D.stretches.lists[q].filter((row) => L.kind[row] === 'level');
  const dirsOf = (w) => w.flatMap(([q, x]) => (q < D.ns ? levelsOf(q).map((row) => [row, x]) : [[L.terminalSlot[q - D.ns], x]]));
  // (what moves: ions a transfer carries between boxes, in a medium with no volume closure and not a conductor's)
  const goes = (r, i) => { const mat = model.spec.materials[model.spec.regions[r].material]; return mat.ms || mat.conductor || mat.D[i] > FROZEN; };
  const moves = new Uint8Array(D.ns), closing = new Set((L.closures ?? []).flatMap((cl) => [cl.free, ...cl.stores.map(({ store }) => store.row)]).filter((row) => row >= 0 && row < L.n).map((row) => D.stretches.id[row]));
  for (const c of L.channels) if (c.carries === 'species' && c.rows.length === 2 && D.stretches.id[c.rows[0]] >= 0 && D.stretches.id[c.rows[0]] === D.stretches.id[c.rows[1]] && L.node[c.rows[0]] !== L.node[c.rows[1]] && goes(nodeRegion[L.node[c.rows[0]]], L.species[c.rows[0]])) moves[D.stretches.id[c.rows[0]]] = 1;
  const loosens = (q) => !place && moves[q] && !closing.has(q) && D.stretches.lists[q].every((row) => L.kind[row] === 'level' && !model.spec.materials[model.spec.regions[nodeRegion[L.node[row]]].material].conductor);
  for (const members of groups.values()) {
    const of = new Map(members.map((q, k) => [q, k]));
    const all = [...columns.filter((col) => [...col.keys()].every((q) => of.has(q))).map((col) => new Map([...col].map(([q, x]) => [of.get(q), x]))), ...members.filter((q) => fed.has(q) || !member[q]).map((q) => new Map([[of.get(q), 1]]))];
    const own = leftNullSpace({ rows: members.length, columns: all }, { pairs: true }).map((pairs) => pairs.map(([k, x]) => [members[k], x]).sort((a, b) => a[0] - b[0]));
    const several = own.length === 0 || own.some((w) => w.filter(([q]) => q < D.ns).length > 1), loose = several || members.every((q) => q >= D.ns || loosens(q));
    // (node to node, what no reservoir at a voltage feeds keeps its amounts, its contact's voltage following from the contact's charge, or where it can hold none, kept)
    if (place && own.length) { if (several) for (const q of members) if (q >= D.ns && chargelessTerminal(model, q - D.ns)) pinned.push(q - D.ns); continue; }
    if (!loose) continue;
    for (const q of members) { if (q < D.ns) open.add(q); else if (several || uncharged(model, q - D.ns)) pinned.push(q - D.ns); }
    for (const w0 of own) {
      const w = several ? w0 : w0.filter(([q]) => q < D.ns || uncharged(model, q - D.ns));
      if (w.length) laws.push({ w, dirs: dirsOf(w) });
    }
  }
  if (!place) for (let q = 0; q < D.ns; q++) if (!open.has(q) && loosens(q)) { open.add(q); laws.push({ w: [[q, 1]], dirs: dirsOf([[q, 1]]) }); }
  // (each medium's charged laws together: the charge number each counts its stretches' ions by, and the φ̂s there)
  const regionsOf = (law) => new Set(law.w.flatMap(([q]) => (q < D.ns ? D.stretches.lists[q].map((row) => nodeRegion[L.node[row]]) : L.readbacks.filter((rb) => rb.terminal === q - D.ns && rb.node >= 0).map((rb) => nodeRegion[rb.node]))));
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
  const screened = (m) => { for (const q of open) { const row = D.stretches.lists[q][0]; if (L.gauge[row] && m.regions.has(nodeRegion[L.node[row]]) && !m.laws.some((law) => law.w.some(([k]) => k === q))) return true; } return false; };
  // (the other ions in a box held neutral by a driven contact whose own ion is kept: they keep their amounts too, for it to)
  const beside = new Uint8Array(L.n), ends = new Set(place ? [...on].filter((t) => !pinned.includes(t) && chargelessTerminal(model, t)).flatMap((t) => L.readbacks.filter((rb) => rb.terminal === t && rb.kind === 'supply' && rb.node >= 0).map((rb) => rb.node)) : []);
  for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'balance' && L.kind[r] === 'level' && ends.has(L.node[r])) beside[r] = 1;
  // (a neutral species makes no field, so nothing needs its level kept: its amount stays, and its reservoir brings the rest in its own time)
  if (place) for (const q of [...open]) if (D.stretches.lists[q].every((row) => !L.gauge[row] && L.kind[row] === 'level')) open.delete(q);
  // (node to node an ion's level is kept only where its reservoir reaches it with nothing but diffusion between: behind a membrane's leak it keeps its
  // amounts, as behind a wall. Carriers are let through: a transistor's base and collector want theirs whatever the emission between)
  const reach = new Map();
  if (place) for (const { channel, col, terminals } of D.columns) for (const t of terminals) for (const q of col.keys()) if (q < D.ns && open.has(q)) {
    const i = L.species[D.stretches.lists[q][0]], { name } = model.terminals[t], { faces, ports, regions } = model.spec, r = name === 'left' ? 0 : name === 'right' ? regions.length - 1 : ports.find((p) => p.name === name).region;
    if (carrier(model.spec, i)) continue;
    if (!reach.has(q)) reach.set(q, new Set());
    if (model.terminals[t].drive !== 'V') continue; // (one only a driven end feeds, a cell's A⁻ that its membrane blocks: its amounts)
    for (const step of [-1, 1]) for (let k = r; k >= 0 && k < regions.length; k += step) { reach.get(q).add(k); const f = faces[step < 0 ? k - 1 : k]; if (!f || typeof f.links?.[i] === 'object') break; }
  }
  // (and a face's own, an adsorbate, its amount: what it exchanges with the solution takes time)
  const level = (row) => L.rowKind[row] === 'balance' && open.has(D.stretches.id[row]) && !beside[row] && !(place && !/^eta@/.test(L.keys[row])) && (reach.get(D.stretches.id[row])?.has(nodeRegion[L.node[row]]) ?? true);
  return { laws, open, pinned, level, media: media.filter((m) => !screened(m)) };
}

// Every kept store's amount in the new device (NaN: not kept, its stretch open): its box's, from the same box (place) or
// spread by place over new ones; a face's own, an adsorbate's, by name.
function amountsFor(model, { byGroup, was, now, backed }, to, level, place) {
  const L = model.layout, out = new Float64Array(L.stores.length).fill(NaN), two = new Float64Array(2), named2 = new Set();
  const kept = (row) => row >= 0 && row < L.n && L.rowKind[row] === 'balance' && !level(row);
  const invent = (g) => `${JSON.stringify(g)} is sealed in the new device, and the state holds no amount of it to keep: carry would have to invent it`;
  for (const [g, boxes] of now.places) {
    if (!boxes.some((b) => kept(b.row))) continue;
    need(was.places.has(g), invent(g));
    const old = was.places.get(g);
    boxes.forEach((b, k) => {
      if (!kept(b.row)) return;
      two.fill(0);
      if (place) { two[0] = old[k].amount[0]; two[1] = old[k].amount[1]; } else addShare(two, old, boxes, (x) => x === b);
      out[b.st.index] = two[0] + two[1];
      // (a surface's coverage comes out no fuller and no barer than it was beside it: a sliver of a box, its share a difference of two, is 1e-10 of itself out, and a full one past full)
      if (!place && /^port:/.test(b.st.record)) {
        const beside = old.filter((o) => o.hi > b.lo && o.lo < b.hi).map((o) => (o.amount[0] + o.amount[1]) / o.measure);
        if (beside.length) out[b.st.index] = Math.min(Math.max(out[b.st.index], beside.reduce((m, v) => Math.min(m, v)) * b.measure), beside.reduce((m, v) => Math.max(m, v)) * b.measure);
      }
    });
  }
  for (const st of L.stores) {
    if (!kept(st.row) || now.boxOf(st) || st.straddles) continue;
    if (st.isotherm) { out[st.index] = 0; continue; } // (a diffuse layer's excess: counted in its edge box's)
    const m = to.of[st.row], g = groupOf(m);
    if (m.region !== undefined) continue;
    need(byGroup.has(g), invent(g));
    out[st.index] = named2.has(g) ? 0 : byGroup.get(g)[0] + byGroup.get(g)[1];
    named2.add(g);
  }
  // (onto new nodes, ions that can't move and are c0's still: c0's there, as a fixed charge is)
  if (!place) for (const law of keptOf(model).conserved.map((w) => writtenLaw(model, to, w))) if (!law.moves && law.charged && law.cold > 0) {
    const share = shareOfStore(model, law.w), on = L.stores.filter((st) => Number.isFinite(out[st.index]) && !st.isotherm && share(st)), has = on.reduce((v, st) => v + share(st) * out[st.index], 0);
    if (backed?.has(law.key)) for (const st of on) out[st.index] *= law.cold / has;
  }
  return out;
}

const SAME = 64 * Number.EPSILON; // an amount as it was, of itself
// Unknowns near those amounts and charges: each compartment's levels, and an uncharged terminal's V̂, moved by the logarithm of what
// it should hold over what it does, a few times over (an ideal store's is exact, a statistics model's near; a lone one on sites, a host's or a surface's, by its own
// inverse, its amount next to nothing to its level where it is all but full)
function start(model, amounts, charges, u, uLo, drive) {
  const L = model.layout, D = model.facts, ws = sample(model).ws, two = new Float64Array(2), lists = D.compartments.lists.map((rows) => ({ rows: rows.filter((r) => r < L.n && (L.kind[r] === 'level' || L.kind[r] === 'amount')), stores: [] }));
  for (const st of L.stores) if (Number.isFinite(amounts[st.index])) lists[D.compartments.id[st.row]].stores.push(st);
  const sets = lists.filter(({ rows, stores }) => rows.length && stores.length), by = (slot, d) => { two[0] = u[slot]; two[1] = uLo[slot]; addTerm(two, 1, d, 0); u[slot] = two[0]; uLo[slot] = two[1]; };
  for (let it = 0; it < 6; it++) {
    evaluate(model, u, uLo, drive, ws);
    let far = 0;
    for (const { rows, stores } of sets) {
      let want = 0, has = 0;
      for (const st of stores) { want += amounts[st.index]; has += ws.amount[st.index]; }
      if (!(want > 0 && has > 0 && has < Infinity)) continue;
      if (Math.abs(want - has) <= SAME * has) continue;
      const lone = stores.length === 1 && rows.length === 1 && L.kind[rows[0]] === 'level' && stores[0].law !== ideal && stores[0].law.inverse ? stores[0] : null, own = lone ? Array.from(lone.inputs[0].form.slots).indexOf(rows[0]) : -1;
      const exact = own < 0 ? NaN : (lone.law.inverse(lone.params, want) - affine(lone.inputs[0], u, uLo, drive, two)) / lone.inputs[0].form.weights[own];
      const d = Number.isFinite(exact) ? exact : Math.log(want / has);
      far = Math.max(far, Math.abs(d));
      for (const r of rows) if (L.kind[r] === 'level') by(r, d); else { u[r] *= want / has; uLo[r] *= want / has; }
    }
    for (const [t, want] of charges) {
      if (!uncharged(model, t)) continue;
      const psi = shiftFor(L.readbacks.filter((x) => x.terminal === t && x.kind === 'supply' && x.node >= 0 && x.gauge).map((x) => [L.stores.reduce((v, st) => (st.row === x.index ? v + ws.amount[st.index] : v), 0), x.gauge]).filter(([a]) => a > 0 && a < Infinity), want);
      if (psi === null) continue;
      far = Math.max(far, Math.abs(psi));
      by(L.terminalSlot[t], -psi);
    }
    if (far < 1e-14) break;
  }
}

// What a reservoir feeds, after an edit: its carriers keep their levels; its ions hold what they held, at the level that holds it there, beside a φ that goes
// with the reservoir's. Where a contact's φ goes is read in its own box: until the ions it holds there have the net charge they had (a carrier's contact,
// with its level). At an end held at a voltage φ goes there, and by place between two; where a current or a source behind R drives,
// φ stays and V̂ goes the other way. The metals beside go along.
const carrier = (spec, i) => ['e-', 'h+'].includes(spec.species[i]?.name) || spec.materials.some((m) => m.band?.[i]);
function follow(model, { old, state, drive: was0 }, { was, now }, levels, u, uLo, drive) {
  const L = model.layout, { grid, regions, materials, ports, species } = model.spec, acc = new Float64Array(2), wet = (g) => !materials[regions[grid.nodeRegion[g]].material].conductor, by = (slot, d) => { acc[0] = u[slot]; acc[1] = uLo[slot]; addTerm(acc, 1, d, 0); u[slot] = acc[0]; uLo[slot] = acc[1]; };
  const nodeOf = ({ name }) => (name === 'left' ? 0 : name === 'right' ? grid.nNodes - 1 : ports.find((p) => p.name === name)?.nodes?.at(0)?.g ?? 0), of = (o) => { const a = o.held ?? o.amount; return a[0] + a[1]; };
  const { amount } = evaluate(model, u, uLo, drive, sample(model).ws), boxes = model.terminals.map(() => []);
  for (const [name, list] of now.places) if (was.places.has(name)) list.forEach(({ st, row }, k) => { const rb = row >= L.n && L.readbacks[row - L.n], o = was.places.get(name)[k]; if (rb && st.charge) boxes[rb.terminal].push({ i: st.species, z: st.charge, a: amount[st.index], q: (st.charge * of(o) * st.measure) / o.measure }); });
  const moved = model.terminals.map((t, k) => {
    const ions = boxes[k], held = (m, name) => m.layout.holds.find((h) => !h.neutral && h.kind === 'level' && m.terminals[h.terminal]?.name === name && m.layout.readbacks[h.readback].gauge);
    if (ions.length && !ions.every(({ i }) => carrier(model.spec, i))) return shiftFor(ions.map(({ a, z }) => [a, z]), ions.reduce((v, { q }) => v + q, 0)) ?? 0;
    const [a, b] = [held(old, t.name), held(model, t.name)];
    return a && b ? (affine(b.level, u, uLo, drive, acc) - affine(a.level, state.u, state.uLo, was0, acc) * (old.spec.T / model.spec.T)) / model.layout.readbacks[b.readback].gauge : 0;
  });
  const ends = model.terminals.flatMap((t, k) => (t.drive === 'V' && wet(nodeOf(t)) && boxes[k].length ? [nodeOf(t), ports.find((p) => p.name === t.name)?.nodes?.at(-1).g ?? nodeOf(t)].map((g) => ({ g, x: grid.x[g], d: moved[k] })) : [])).sort((a, b) => a.x - b.x);
  // each ion's boxes by its level; and by how much each Donnan face's free jump moves for the ions it shares to stay on their sides
  const rows = new Map(), jump = new Float64Array(regions.length);
  for (const [name, list] of now.places) if (was.places.has(name)) list.forEach(({ st, row, box }, k) => {
    const { amount: o, excess = 0 } = was.places.get(name)[k];
    if (row < L.n && L.kind[row] === 'level' && !carrier(model.spec, st.species)) rows.set(row, [...(rows.get(row) ?? []), { st, box, want: o[0] + o[1] - excess }]);
  });
  model.spec.faces.forEach((fc, f) => {
    let pull = 0, size = 0;
    if (fc.structure === 'donnan') for (const list of rows.values()) if (list.length === 2 && list[0].box === grid.regionEnd[f]) { const [a, b] = list, z = a.st.charge, c = a.want + b.want, r = Math.log((b.want * amount[a.st.index]) / (a.want * amount[b.st.index])); if (Number.isFinite(r)) { pull -= z * c * r; size += z * z * c; } }
    jump[f + 1] = jump[f] + (size > 0 ? pull / size : 0);
  });
  // (each end where its contact has it, the faces' jumps between, and by place what is left)
  for (const e of ends) e.d -= jump[grid.nodeRegion[e.g]];
  const lift = grid.x.map((x, g) => { const k = ends.findIndex((e) => e.x >= x), b = ends[k], a = ends[k < 0 ? ends.length - 1 : k - 1]; return jump[grid.nodeRegion[g]] + (!a && !b ? 0 : !a || !b ? (a ?? b).d : a.d + ((b.d - a.d) * (x - a.x)) / (b.x - a.x || 1)); });
  for (let r = 0; r < L.n; r++) { const g = L.node[r]; if (g >= 0 && (L.kind[r] === 'phi' || (L.kind[r] === 'level' && !wet(g)))) by(r, (L.kind[r] === 'phi' ? 1 : L.gauge[r]) * lift[g]); }
  model.terminals.forEach((t, k) => { if (L.terminalSlot[k] >= 0 && t.drive !== 'V') by(L.terminalSlot[k], lift[nodeOf(t)] - moved[k]); });
  // (a level two boxes share, one on each side of a face: what the two held between them)
  for (let it = 0, far = 1; it < 30 && far > 1e-13; it++) {
    const { amount: is } = evaluate(model, u, uLo, drive, sample(model).ws);
    far = 0;
    for (const [row, list] of rows) { const d = Math.log(list.reduce((v, e) => v + e.want, 0) / list.reduce((v, e) => v + is[e.st.index], 0)); if (levels[row] && Number.isFinite(d)) { by(row, d); far = Math.max(far, Math.abs(d)); } }
  }
}

// Rule 2: model's state, from unknowns u that mean what the old state's do, with what each box stored in it (place), or, on new
// nodes, what each stretch did. at: the old device, its state, drive sample and meanings.
function settle(model, at, to, u, uLo, drive, place, had = oldAmountsOf(model, at.old, at.state, at.drive, at.from, to), written = null) {
  const L = model.layout, two = new Float64Array(2), total = ledgerOf(model, at.old, had, to, place), classes = classesOf(model, place), kept = new Set(classes.pinned.map((t) => L.terminalSlot[t]));
  // (a floating conductor keeps its charge, not its level, though its carrier's stretch is open
  // through its face's reactions: they pass no impulse. Its level kept, a floating Pt's Stern
  // capacitance doubled doubled its charge: restoreCharges)
  const levels = new Uint8Array(L.n);
  for (let r = 0; r < L.n; r++) if (L.kind[r] === 'level' && classes.level(r)) levels[r] = 1;
  for (const { rows } of floatingConductors(model)) for (const row of rows) levels[row] = 0;
  if (place) follow(model, at, had, levels, u, uLo, drive);
  const amounts = amountsFor(model, had, to, classes.level, place), charges = chargeTargets(model, total, classes.pinned, place);
  // the laws, read off the state put on the rows with each of moves' slots shifted by y
  const asked = classes.laws.map((g) => ({ ...g, ...total(g.w) })), moves = movesOf(classes, asked, total);
  let last = null;
  const put = (y) => {
    const x = { u: Float64Array.from(u), uLo: Float64Array.from(uLo) };
    // (φ̂, and each V̂ the projection sets, from the trial before, φ̂ lifted with a medium's levels: from the mapped one a trial can
    // fail a hair from the answer)
    if (last) for (let q = 0; q < L.n; q++) if (L.kind[q] === 'phi' || (L.kind[q] === 'V' && !kept.has(q))) { x.u[q] = last.u[q]; x.uLo[q] = last.uLo[q]; }
    moves.forEach(({ dirs, phi }, i) => {
      if (y[i]) for (const [slot, w] of dirs) { two[0] = x.u[slot]; two[1] = x.uLo[slot]; addTerm(two, 1, w * y[i], 0); x.u[slot] = two[0]; x.uLo[slot] = two[1]; }
      for (const slot of phi) x.u[slot] += y[i] - (last?.y[i] ?? 0);
    });
    start(model, amounts, charges, x.u, x.uLo, drive);
    restoreCharges(model, at.old, at.state, at.drive, x.u, x.uLo, drive, at.from, to, levels);
    const done = project(model, x.u, x.uLo, drive, levels, amounts, charges, new Map(classes.pinned.map((t) => [t, x.u[L.terminalSlot[t]] + x.uLo[L.terminalSlot[t]]])));
    last = { ...done, y };
    if (!asked.length) return { done, worst: 0 };
    const { amounts: sums } = stateFacts(L, model.facts, evaluate(model, done.u, done.uLo, drive, sample(model).ws));
    const shortOf = ({ w, total: was }) => { two[0] = was; two[1] = 0; for (const [q, x2] of w) addTerm(two, -x2, sums[q], 0); return two[0] + two[1]; }, short = Float64Array.from(asked, shortOf);
    return { done, short, of: Float64Array.from(moves, shortOf), worst: short.reduce((m, v, i) => Math.max(m, Math.abs(v) / (asked[i].gross || Number.MIN_VALUE)), 0) };
  };
  let met;
  // (on its way to an edit that writes every one of these totals afresh, near is enough)
  const near = written?.size && asked.every(({ w }) => written.has(writtenLaw(model, to, w).key)) ? LAW_KEPT : 0;
  try { met = meetLaws(put, moves, near); } catch (error) {
    // (a fixed charge the edit made, beside ions that can't have moved to it, is a field: over a thick region, hundreds of volts)
    const was = fixedCharges(at.old, had.ows, had.fixed), made = [...fixedCharges(model, evaluate(model, u, uLo, drive, sample(model).ws))].filter(([r, q]) => Math.abs(q - (was.get(r) ?? 0)) > 1e-9 * Math.max(Math.abs(q), Math.abs(was.get(r) ?? 0)));
    if (!(error instanceof CarryError) || !place || !made.length) throw error;
    need(false, `the edit changes the fixed charge of ${made.map(([r, q]) => `region '${r}' by ${Number((q - (was.get(r) ?? 0)).toPrecision(3)).toExponential()} C/m²`).join(', ')}, and no ion has had time to move to it: the field it makes there is more than a carried state can be put at (${error.message}). Solve the new device afresh, from no state, where its ions start neutral`, { kind: 'doping', regions: made.map(([r]) => r) });
  }
  if (met.worst > Math.max(near, LAW_KEPT)) {
    const i = asked.reduce((m, g, k) => (Math.abs(met.short[k]) / g.gross > Math.abs(met.short[m]) / asked[m].gross ? k : m), 0), unit = model.spec.geometry.type === 'planar' ? 'mol/m²' : 'mol', digits = (x) => Number(x.toPrecision(5)).toExponential();
    need(false, `the new device can't be put at the amounts the state holds: ${amountLabels(model)(asked[i].w).label} is ${digits(asked[i].total)} ${unit} in the state, and the nearest the carry comes is ${digits(asked[i].total - met.short[i])}. Solve the new device afresh, from no state`);
  }
  // (again: every amount as it came out, and the charges, from other φ̂, V̂ and the levels with them)
  return { ...met.done, again: (x) => {
    const ws = evaluate(model, met.done.u, met.done.uLo, drive, sample(model).ws), all = Float64Array.from(amounts), none = new Uint8Array(L.n);
    for (const st of L.stores) if (st.row >= 0 && st.row < L.n && levels[st.row] && Number.isNaN(all[st.index])) all[st.index] = ws.amount[st.index];
    for (let r = 0; r < L.n; r++) if (levels[r] && !L.stores.some((st) => st.row === r && Number.isFinite(all[st.index]))) none[r] = 1;
    start(model, all, charges, x.u, x.uLo, drive);
    restoreCharges(model, at.old, at.state, at.drive, x.u, x.uLo, drive, at.from, to, none);
    return project(model, x.u, x.uLo, drive, none, all, charges, new Map(classes.pinned.map((t) => [t, x.u[L.terminalSlot[t]] + x.uLo[L.terminalSlot[t]]])));
  } };
}
// (how far of its terms a conserved total may move: past the rounding of its own sums and the projection's)
const LAW_KEPT = 1e-9;

// Whether two devices have one set of nodes: each region's as many, at the same fractions of it
function sameNodes(a, b) {
  const p = a.spec.grid, q = b.spec.grid;
  return a.spec.regions.every((_, r) => {
    const i = p.regionStart[r], j = q.regionStart[r], n = p.regionEnd[r] - i;
    if (q.regionEnd[r] - j !== n) return false;
    const la = p.x[i + n] - p.x[i], lb = q.x[j + n] - q.x[j];
    for (let k = 0; k <= n; k++) if (!(Math.abs((p.x[i + k] - p.x[i]) / la - (q.x[j + k] - q.x[j]) / lb) <= 1e-9)) return false;
    return true;
  });
}
// Where a length is put in or taken out (rule 2d): each region's new cells as long as what was there in the old device, or null where that is the same
// share of every one. A region is neutral but for its layers, where the charge is a good part of the ions', or φ̂ goes by a good part of one RT in a Debye length. A
// layer keeps its width: each old cell grows by exp(m·w), w its neutrality. Where the layers leave less than a fifth of the region, in the old device or the new, they grow
// too, the more the less there is, and where nothing is neutral every cell alike. (And alike where a place has a meaning of its own: a fixed charge, or
// ions that can't move, in other amounts here and there.) A port's window is where it was written: what lay in it is in it, and what is new beside it is like what lay next to it.
const NEUTRAL = 0.02, STEEP = 0.5, ROOM = 0.2, SLIVER = 1e-9;
function cellsBefore(model, old, state, drive) {
  const { grid, regions, materials, ports } = old.spec, next = model.spec, L = old.layout, ws = evaluate(old, state.u, state.uLo, drive, sample(old).ws), n = grid.nNodes;
  const net = new Float64Array(n), gross = new Float64Array(n), ions = new Float64Array(n), set = new Float64Array(n), phi = new Float64Array(n);
  // (net and gross charge; what screens, Σz²; what can't move)
  for (const st of L.stores) if (/^fixed@/.test(st.id) || (st.of === 'species' && !st.isotherm && /^region:/.test(st.record))) {
    const a = ws.amount[st.index], q = st.charge * a, stuck = st.of !== 'species' || materials[regions[grid.nodeRegion[st.box]].material].D?.[st.species] <= FROZEN;
    net[st.box] += q; gross[st.box] += Math.abs(q);
    if (!stuck) ions[st.box] += Math.abs(q * st.charge); else if (st.of === 'species') set[st.box] += a / st.measure;
  }
  for (let r = 0; r < L.n; r++) if (L.kind[r] === 'phi' && L.node[r] >= 0) phi[L.node[r]] = state.u[r] + state.uLo[r];
  let any = false;
  // (the new cells, read along the old region: was and now, the same places there and here)
  const onto = (r, places, to, from) => {
    if (!places) return null;
    const { was, now } = places, b = next.grid.regionStart[r], count = next.grid.regionEnd[r] - b, full = now.at(-1);
    let k = 0, y = 0, last = 0;
    any = true;
    return Array.from({ length: count }, (_, c) => {
      y += next.grid.segLength[b + c];
      const at = (y / to) * full;
      while (k < now.length - 2 && now[k + 1] < at) k++;
      const x = c === count - 1 ? from : was[k] + ((at - now[k]) * (was[k + 1] - was[k])) / (now[k + 1] - now[k]), cell = x - last;
      last = x;
      return cell;
    });
  };
  const out = regions.map((reg, r) => {
    const to = next.regions[r].length, from = reg.length, a = grid.regionStart[r], cells = grid.regionEnd[r] - a, mat = materials[reg.material];
    if (to === from || mat.conductor) return null;
    const windows = ports.filter((p) => p.region === r);
    if (windows.length) return onto(r, atWindows(windows, next.ports, from, to), to, from);
    if (!(mat.epsr > 0) || reg.fixedProfile || next.regions[r].fixedProfile || set.slice(a, a + cells + 1).some((c) => !(Math.abs(c - set[a]) <= 1e-6 * set[a]))) return null;
    const h = Array.from({ length: cells }, (_, k) => grid.segLength[a + k]), half = (k, g) => { const on = net[g] / (gross[g] || 1); return on * on; };
    const free = h.map((x, k) => {
      const g = a + k, c = (ions[g] + ions[g + 1]) / (grid.vol[g] + grid.vol[g + 1]), fall = (phi[g + 1] - phi[g]) / x, debye2 = (mat.epsr * EPS0 * old.VT) / (FARADAY * c);
      return 1 / (1 + (half(k, g) + half(k, g + 1)) / (NEUTRAL * NEUTRAL) + (fall * fall * debye2) / (STEEP * STEEP)) || 0;
    });
    const width = h.reduce((v, x, k) => v + x * (1 - free[k]), 0), room = 1 - width / Math.min(from, to), low = Math.min(1, Math.max(0, 1 - room / ROOM)), w = free.map((v) => low + (1 - low) * v);
    if (w.every((v) => v >= 0.99 * w.reduce((m, x) => Math.max(m, x), 0))) return null;
    // Σ h·exp(m·w) = the new length
    let m = 0;
    for (let it = 0; it < 100; it++) { let sum = -to, slope = 0; h.forEach((x, k) => { const e = x * Math.exp(m * w[k]); sum += e; slope += w[k] * e; }); const step = Math.max(-1, Math.min(1, -sum / slope)); m += step; if (Math.abs(step) < 1e-15) break; }
    const was = [0], now = [0];
    h.forEach((x, k) => { was.push(was[k] + x); now.push(now[k] + x * Math.exp(m * w[k])); });
    return onto(r, { was, now }, to, from);
  });
  return any ? out : null;
}
// The ends of a region and of its ports' windows, in the old device and the new, in order: { was, now }, or null where they keep their shares of it or their order is another
function atWindows(windows, ports, from, to) {
  const at = windows.flatMap((p) => { const q = ports.find(({ name }) => name === p.name); return [[p.from, q.from], [p.to, q.to]]; }).sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  if (at.every(([x, y]) => Math.abs(x / from - y / to) <= 1e-9) || at.some(([, y], k) => k && y < at[k - 1][1])) return null;
  // (a piece with no length there or here has a sliver of its neighbour's: what is new is made of it, what is gone goes into it)
  const was = [0], now = [0], put = (list, x, whole, left) => list.push(Math.min(Math.max(x, list.at(-1) + SLIVER * whole), whole * (1 - SLIVER * left)));
  at.forEach(([x, y], k) => { if ((x > 0 || y > 0) && (x < from || y < to)) { put(was, x, from, at.length - k); put(now, y, to, at.length - k); } });
  was.push(from); now.push(to);
  return was.every((x, k) => !k || x > was[k - 1]) ? { was, now } : null;
}
// The old device, in the new one's cross-section (shaped), on the new one's nodes, its terminals driven as the state's are: what
// a state goes onto before an edit. The last one made is kept (a slider's next move may have the same nodes).
const lately = new WeakMap();
function onNodes(old, shaped, model, grows) {
  const { grid, regions } = model.spec, cells = regions.map((reg, r) => grows?.[r] ?? Array.from({ length: grid.regionEnd[r] - grid.regionStart[r] }, (_, k) => grid.segLength[grid.regionStart[r] + k] * (shaped.spec.regions[r].length / reg.length)));
  const id = JSON.stringify(cells), seen = lately.get(shaped);
  if (seen?.id === id) return seen.mid;
  const def = copyDefinition(shaped.definition);
  delete def.grid;
  for (const reg of def.regions) if (reg && typeof reg === 'object') delete reg.grid;
  let mid;
  try {
    mid = compile(def, { ...shaped.options, cells });
    if (!mid.terminals.every((t, k) => sameKind(kindOf(t), kindOf(old.terminals[k])))) mid = keptDrive(mid, old, shaped);
  } catch (error) {
    if (!(error instanceof Error) || !['SliceError', 'CompileError', 'RangeError'].includes(error.name)) throw error;
    need(false, `onto new nodes a carry puts the old device there first, and it doesn't compile on them (${error.message})`);
  }
  lately.set(shaped, { id, mid });
  return mid;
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
function meetLaws(put, moves, near = 0) {
  const n = moves.length, amount = moves.map(({ w, total, charge }) => !charge && total > 0 && w.every(([, x]) => x > 0)), slope = new Float64Array(n).fill(1);
  const off = (q) => Float64Array.from(q.of, (v, i) => (moves[i].charge ? (slope[i] ? v / slope[i] : 0) : amount[i] ? -Math.log1p(-Math.min(v / moves[i].total, 1 - 1e-12)) : v / (moves[i].gross || 1)));
  const size = (f) => Math.sqrt(f.reduce((t, v) => t + v * v, 0)), met = (q) => q.worst <= 1e-12 && moves.every((m, i) => !m.charge || Math.abs(q.of[i]) <= Math.max(1e-7 * slope[i], 1e-14 * m.gross));
  const tried = (z) => { try { return put(z); } catch (error) { if (error instanceof CarryError) return null; throw error; } };
  let x = new Float64Array(n), at = put(x), best = at, J = null, stuck = 0;
  if (!n || at.worst <= near) return at;
  for (let it = 0; it < 40 && stuck < 5; it++) {
    const fresh = !J;
    if (fresh) {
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
    // (met: one step more with the slopes in hand, to the rounding of the sums, if it is one closer)
    if (met(at)) {
      const dx = solveSpare(J, Float64Array.from(off(at), (v) => -v), slope.map(() => 1), 1e-9), q = at.worst > 4e-16 ? tried(Float64Array.from(x, (v, k) => v + dx[k])) : null;
      return q && q.worst < at.worst && met(q) ? q : at;
    }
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
  for (let it = 0, last = Infinity; it < 60; it++) {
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
    // (and as far under it as it goes: a slider's next edit keeps what this one left)
    if (worst <= 0.02 || (worst <= 1 && worst > 0.5 * last)) return true;
    last = worst;
    const dd = solveDense(A, Float64Array.from(r, (v) => -v));
    need(dd, `the old state's ${kept.map((c) => c.what).join(', ')} can't be kept by moving ${k > 1 ? 'their' : 'its'} voltage (it doesn't change with it)`);
    let big = 0;
    for (const v of dd) big = Math.max(big, Math.abs(v));
    const lambda = big > 4 ? 4 / big : 1;
    kept.forEach((c, i) => { for (const row of c.rows) u[row] += lambda * dd[i]; });
  }
  throw new CarryError(`keeping the old state's ${kept.map((c) => c.what).join(', ')} did not converge in 60 iterations`, { kind: 'unplaced' });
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

// each driven terminal's whole charge (its plate's and its boxes'), by place, for the projection to keep: not one whose voltage is
// kept (pinned), a plate with no box (restoreCharges), or an end held neutral, which stores none
function chargeTargets(model, total, pinned, place) {
  const L = model.layout, plates = floatingPlateSlots(L), out = new Map();
  for (const t of keptOf(model).driven) if (!pinned.includes(t) && L.terminalSlot[t] >= 0 && !L.terminalFold[t].length && !plates.has(t) && !chargelessTerminal(model, t) && (place || !uncharged(model, t))) out.set(t, total([[model.facts.ns + t, 1]]).total);
  return out;
}

// Whether the new device reads the old state's unknowns, node for node, as the old one did: every store's amount, and the
// residual of every row a state has to be on (Gauss, a face, a gate, the current at a terminal that stores nothing), the same
// bits. Then the state is the new device's as it stands.
function sameReadings(model, old, ows, u, uLo, drive) {
  const L = model.layout, OL = old.layout;
  if (L.n !== OL.n || L.stores.length !== OL.stores.length || L.keys.some((k, i) => k !== OL.keys[i])) return false;
  const ws = evaluate(model, u, uLo, drive, sample(model).ws), storing = new Set();
  // (a terminal that stores a charge: its row is that charge's rate)
  model.terminals.forEach((_, t) => { const ts = L.terminalSlot[t]; if (ts >= 0 && !L.terminalFold[t].length && !chargelessTerminal(model, t) && (holdsBoxes(L, t) || !uncharged(model, t))) storing.add(ts); });
  // (behind a conductor its row is the current through the metal: the rows folded into it left out)
  const through = (w) => model.terminals.map((_, t) => (L.terminalFold[t].length ? L.terminalFold[t].reduce((v, [r, x]) => v - x * w.F[r], w.F[L.terminalSlot[t]]) : 0));
  // (and in a strictly neutral box φ̂ is what makes the ions' currents into it one: their sum)
  const { grid, regions, materials } = model.spec, into = (w) => { const sum = new Float64Array(grid.nNodes); for (let r = 0; r < L.n; r++) if (L.rowKind[r] === 'balance' && L.node[r] >= 0 && L.gauge[r] && materials[regions[grid.nodeRegion[L.node[r]]].material].epsr === 0) sum[L.node[r]] += L.gauge[r] * w.F[r]; return sum; };
  const now = [...through(ws), ...into(ws)], then = [...through(ows), ...into(ows)];
  return ws.amount.every((v, i) => Object.is(v, ows.amount[i])) && ws.Q.every((v, i) => Object.is(v, ows.Q[i])) && now.every((v, t) => Object.is(v, then[t])) && L.rowKind.every((kind, r) => kind === 'balance' || storing.has(r) || Object.is(ws.F[r], ows.F[r]));
}

// The allowance each carried Gauss row starts the next advance with (advance.js, state.gaussAllowance). A state a projection put
// here (done.implied) brings one for the rows it took out of its equations: the residual the cluster's other rows left there, where
// that is their rounding. One nothing moved (a switch, an edit that reads it as it was) keeps its own, by key: dropped, a carry
// at a point of zero charge would refuse the state it was handed.
function allowanceOf(model, done, { old, state }, ws) {
  const L = model.layout, out = new Float64Array(L.n), put = done.implied ?? state.implied;
  const floor = (r) => PROJECT.rowTol * ws.scale[r] + PROJECT.levelTol * ws.rowJ[r], had = state.gaussAllowance;
  if (put ? !put.some((x) => x > 0) : !(had instanceof Float64Array)) return null;
  for (const r of carriedGaussRows(model)) {
    const q = done.implied ? r : old.layout.slotOf.get(L.keys[r]) ?? -1, left = Math.abs(ws.F[r]);
    if (put) { if (put[q] > 0 && left <= put[q]) out[r] = left + floor(r); } else if (had instanceof Float64Array && had.length === old.layout.n && q >= 0) out[r] = had[q];
  }
  return out.some((x) => x > 0) ? out : null;
}

// Rule 3: onto the algebraic rows as a transient's jump (projectStart, its start the carried state itself), each kept store at its
// amount (amounts, NaN where none is kept), each driven terminal at its charge (charges) or, pins, its voltage
function project(model, u, uLo, drive, levels, amounts, charges, pins) {
  const L = model.layout, before = sample(model), x = sample(model);
  before.u.set(u); before.uLo.set(uLo); before.V.set(drive);
  evaluate(model, before.u, before.uLo, before.V, before.ws);
  x.V.set(drive);
  const diagnostics = { iterations: 0, factorizations: 0 }, implied = new Float64Array(L.n);
  const gain = { charges: new Map([...charges].map(([t, target]) => [t, target - before.ws.S[L.terminalSlot[t]]])), amounts: Float64Array.from(amounts, (v, k) => (Number.isFinite(v) && Math.abs(v - before.ws.amount[k]) > SAME * Math.abs(v) ? v - before.ws.amount[k] : 0)) }; // (an amount's rounding asked of a full surface is its level at any height)
  const newton = stepNewton(model, PROJECT, diagnostics);
  const why = projectStart(model, x, (equation, at) => newton(equation, at, FLOOR), before, storagePlan(model), pins.size ? pins : null, levels, false, implied, gain);
  need(!why, `putting the carried state on the new device's algebraic rows (Gauss, its faces, its terminals) at its amounts: ${why}`, { kind: 'unplaced' });
  // (a strictly neutral box holds no charge: where every ion in it keeps its amount, one the edit made can't be matched there.
  // Measured in the box's own ions: a face near its zero of charge leaves the row itself no scale. And what φ̂ is held to can't
  // show is no charge of the edit's: a channel's pinched-off end has e^-100 of its ions, beside a gate's charge read to its rounding)
  const { grid, regions, materials } = model.spec, ions = new Float64Array(grid.nNodes);
  for (const st of L.stores) if (st.charge) ions[st.box] += Math.abs(st.charge * x.ws.amount[st.index]);
  for (let r = 0; r < L.n; r++) {
    const g = L.node[r], reg = L.kind[r] === 'phi' && g >= 0 ? regions[grid.nodeRegion[g]] : null;
    if (!reg || materials[reg.material].conductor || materials[reg.material].epsr !== 0) continue;
    const off = Math.abs(x.ws.F[r]), all = Math.max(ions[g], x.ws.scale[r]);
    need(off <= Math.max(1e-8 * all, PROJECT.levelTol * x.ws.rowJ[r]), `the edit charges the strictly neutral region '${reg.name}' (ε = 0, at x = ${grid.x[g]} m by ${(off / all).toPrecision(2)} of its ions), whose ions are sealed and can't have moved to match it: solve the new device afresh, or give the region its ε`);
  }
  return { u: Float64Array.from(x.u), uLo: Float64Array.from(x.uLo), implied };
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
