// The public definition and its translation onto src's compile.
//
// CONTRACT
//
// translate(def) → { def1, gating, warnings }: def is driftlet 2.0's definition, plain data (JSON-able,
// structured-cloneable), in SI; def1 is the same device in the spelling src's compile reads
// (definition.js: 1.x's subset), and gating the calibration of each gated face, { 'A|B': { k,
// inside, voltage } }. A definition that can't be translated throws a DefinitionError whose message
// starts with the path of the offending field in def's own spelling and names the fix; warnings are
// what the definition says that is likely not what it means and still compiles ('definition.profile':
// a region's table covering under half its region, not handed to a region it covers). What it
// translates:
// - plain data only: a function anywhere is refused (it can't go to a Worker or into a file, and a
//   model's key can't tell two apart), naming kit tabulate() for a profile; a waveform on a
//   terminal is refused as a control of advance();
// - version: 2 or absent; 1 (or anything else) refused, naming the migration table;
// - T required (K), no default; library: [pieces], each { species, materials }, merged by name (a
//   species given twice differently refused; a material given by two pieces merged where their
//   species are disjoint and their other fields agree, else refused by name: mergeMaterial);
// - regions: name required (a string with no '|' or '/', the separators of faces and edit paths),
//   donors/acceptors (mol/m³, each a number or a profile { x, values } in device x) → fixedCharge =
//   F·(N_D − N_A) (C/m³; tables on the union of their knots), one or the other; grade: {
//   species: { name: { mu0, cRef, D } }, epsr } → src's grade (its species at its top level);
// - interfaces: keyed 'A|B' (or an array, the positional spelling); capacitance: { C, zeroCharge }
//   → phi: { type: 'capacitive', C } and zeroCharge: at a metal's face zeroCharge is best an
//   electrode potential against a named couple, { E, vs: { equation, at } }; a number (and at a contact
//   or a port the only form) is V − φ_edge at zero charge, V the terminal's and φ_edge the
//   electrolyte's φ at the plate, in the model's gauge (μ̄ = μ° + RT ln(c/c_ref) + zFφ): zeroCharge 0
//   at a blocking plate holds it uncharged when the plate's V equals the φ the electrolyte's levels give
//   it, and between two such plates at one V the cell is at zero charge throughout; gates need gating: { inside, voltage }
//   inside, the region whose φ less the other's the rates read; voltage 'membrane' (the
//   membrane's own drop) or 'bath-to-bath' (the voltage between the two baths, Hodgkin and
//   Huxley's): the rates' midpoints and scales × k and C ÷ k, k = 1 − C·Σ_sides λ_D/ε, λ_D from each
//   side's composition (its contact's bath, or its region's c0), so the membrane in series with its
//   two diffuse layers is the fit's. An inside on the left flips each midpoint and scale (src's gates
//   read φ_right − φ_left);
// - contacts: capacitance → src's capacitive φ law with zeroCharge; phi: { type: 'pinned',
//   zeroCharge } → src's pinned law and zeroCharge (a number, or 'neutral': the neutral end's
//   alignment, computed at compile; a bath takes that one too); 'uncharged' → src's 'neutral' (1.x's 'neutral'
//   refused, naming the rename), at a contact and at a face (a Donnan face: no charge, a free jump); a
//   bath: { c, reference, offset?, material?, sealed? } → each species of c held at its level μ° +
//   RT·(ln(c/c_ref) + ex(c)), using the bath material's statistics (in a strictly neutral liquid
//   under a closure of volumes, plus RT·v̄·(1/v̄_S − c_T): its
//   full potential at the ambient pressure, the solvent S's pure liquid's: bathVolume; the end's grade there; with material, the bath's own material's, c neutral
//   alone and a species the end lacks unlinked: a solution outside, a Donnan step at the end node),
//   relative to the reference's: a species ('Cl-'), a kit electrode
//   ({ ion, offset }: AgAgCl puts Cl⁻ above the wire by its offset at T), or 'phi' (the bath's φ), allowed
//   only where it is exact (every bath of the device read so, in one material with no statistics
//   model); 1.x's guards ported: its composition neutral (to 1e-9 of its ionic sum, with the end
//   region's fixed charge), each species present in the bath material and above 0,
//   no φ law or capacitor beside it, no species links or terminal beside it; and each species that
//   moves in the end material listed in c (a trace for one it holds none of) or named in sealed, held
//   back there (blocked): a bath that left one out would seal it in silently;
// - ports: an object keyed by name (1.x's array refused), window: [x0, x1] in device x → src's
//   from/to in metres into the region (1.x's from/to refused: read in device x a copied window sits
//   silently elsewhere); light: an object keyed by name (an array refused);
// - every other key at the top, a region, a face, a contact or a port refused by name, with the
//   nearest spelling (1.x's renames first).
// Everything else passes through to src's compile, which validates it in the same paths.
//
// respell(text, meta) → text with src's spelling of the definition (ports[k], light[k], a
// contact's or face's phi.C and zeroCharge, φ law 'neutral') and its function-call hints
// (solve(model, null), carry(model, state), …) in the public API's, where src's message names
// them. meta is translate's.
//
// editDefinition(def, patch) and regridDefinition(def, grid) → a new definition: the edit's
// '/'-paths by name (a region by its name, a port, light source or contact by its key, a face by
// 'A|B', a species by its name, a bulk reaction by its index), each value replacing what is there
// whole; the grid, a terminal's drive (V, I, R) and a region's c0 refused as other verbs' jobs; a
// container keyed by names (contacts, interfaces, ports, materials, light, regions, species) replaced
// whole by a value that drops names it had is refused, naming them, unless the patch drops each by
// its path ('contacts/right': undefined).
// A regrid's top-level options replace the definition's grid and every region's own; regions: {
// name: options } replaces those regions' own.
import { FARADAY, GAS_CONSTANT, EPS0, AVOGADRO } from './constants.js';
import { semiconductor, SEMICONDUCTORS } from './data.js';
import { nearest } from './options.js';
import { bathExcesses, electrodeDisagrees, listToo, stoichiometry } from './definition.js';
import { ionNamed, referenceAt, T25, T_MAX, T_MIN, waterAt, waterMu0At } from './aqueous-data.js';
import { fig } from './plain-words.js';
import { ours } from './uncaught.js';

/** compile()'s refusal of a definition: its message starts with the path of the offending field and names the fix. */
export class DefinitionError extends Error {
  /** @param {string} message */
  constructor(message) {
    super(message);
    this.name = 'DefinitionError';
    ours(this);
  }
}
const need = (ok, message) => { if (!ok) throw new DefinitionError(message); };
export const isObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v) && !ArrayBuffer.isView(v);
const shown = (v) => (typeof v === 'string' ? JSON.stringify(v) : typeof v === 'function' ? 'a function' : JSON.stringify(v) ?? String(v));
export const isWave = (v) => isObj(v) && Array.isArray(v.t) && Array.isArray(v.values);

// --- keys: each level's, and 1.x's renames (a rename's message, or the 2.0 key it became)
const TOP = ['version', 'T', 'library', 'species', 'materials', 'regions', 'interfaces', 'contacts', 'ports', 'bulkReactions', 'light', 'grid', 'geometry'];
const TOP_RENAMES = { faces: 'interfaces', reactions: 'bulkReactions', temperature: 'T', layers: 'regions', terminals: 'contacts', mesh: 'grid' };
const REGION = ['name', 'material', 'length', 'c0', 'fixedCharge', 'donors', 'acceptors', 'grade', 'velocity', 'mixing', 'grid'];
const REGION_RENAMES = { thickness: 'length', width: 'length', doping: 'donors or acceptors (mol/m³)', Nd: 'donors', Na: 'acceptors', ND: 'donors', NA: 'acceptors' };
const FACE = ['capacitance', 'diffuse', 'inner', 'reactions', 'gates', 'gating', 'species', 'phi', 'dipole', 'step', 'planes', 'gaps', 'sheetCharge', 'surface'];
const CONTACT = ['V', 'I', 'R', 'terminal', 'species', 'phi', 'capacitance', 'bath'];
const PORT = ['region', 'window', 'V', 'I', 'R', 'terminal', 'offset', 'area', 'capacitance', 'reactions', 'species', 'surface', 'gates', 'bath'];
const BATH = ['c', 'reference', 'offset', 'material', 'sealed'];

function keysOf(obj, path, known, renames = {}, said = {}) {
  for (const k of Object.keys(obj)) {
    if (known.includes(k) || obj[k] === undefined) continue;
    if (said[k]) need(false, `${path}.${k}: ${said[k]}`);
    const near = renames[k] ?? nearest(k, new Set(known));
    need(false, `${path}.${k}: not a key here${near ? `: did you mean ${near}?` : ''} (${path === 'the definition' ? 'a definition' : path} takes ${known.join(', ')})`);
  }
}

// --- a profile, { x, values } in device x: read linearly, constant beyond its ends (definition.js)
const isTable = (v) => isObj(v) && (v.x !== undefined || v.values !== undefined);
function checkTable(v, path, what, ok) {
  keysOf(v, path, ['x', 'values']);
  need(Array.isArray(v.x) && Array.isArray(v.values) && v.x.length > 0 && v.x.length === v.values.length, `${path} must be a profile { x, values }: two arrays of one length, positions (m, device x) and ${what}`);
  v.x.forEach((x, k) => need(typeof x === 'number' && Number.isFinite(x) && (k === 0 || x > v.x[k - 1]), `${path}.x must be finite and strictly increasing, but x[${k}] is ${shown(x)}`));
  v.values.forEach((y, k) => need(typeof y === 'number' && Number.isFinite(y) && ok(y), `${path}.values[${k}] must be one of ${what}, got ${shown(y)}`));
}
export function valueAt(v, at) {
  if (v === undefined) return 0;
  if (!isTable(v)) return v;
  const { x, values } = v, n = x.length;
  if (at <= x[0]) return values[0];
  if (at >= x[n - 1]) return values[n - 1];
  const k = x.findLastIndex((t) => t <= at);
  return values[k] + ((values[k + 1] - values[k]) * (at - x[k])) / (x[k + 1] - x[k]);
}
// A profile is in device x, held at its end values beyond them, so one written in its region's own x on a
// region that doesn't start at 0 gives most of the region its last value, silently. Warned only where the
// table covers under half its region and the same table isn't given to a region it does cover (one implant
// table handed to every region, its tail the right value beyond, is a use that is right)
function profileWarnings(def) {
  const out = [], starts = [];
  def.regions.reduce((x, g) => { starts.push(x); return x + (typeof g?.length === 'number' ? g.length : 0); }, 0);
  const tables = [];
  def.regions.forEach((g, r) => {
    if (!isObj(g)) return;
    const visit = (v, path) => {
      if (isTable(v)) { if (Array.isArray(v.x) && v.x.length) tables.push({ r, path, v }); return; }
      if (isObj(v)) for (const [k, x] of Object.entries(v)) visit(x, `${path}.${k}`);
    };
    for (const k of ['fixedCharge', 'donors', 'acceptors', 'c0', 'grade']) if (g[k] !== undefined) visit(g[k], `regions[${r}].${k}`);
  });
  const covers = ({ r, v }) => {
    const a = starts[r], b = a + def.regions[r].length, lo = Math.max(a, v.x[0]), hi = Math.min(b, v.x.at(-1));
    return Math.max(0, hi - lo) / (b - a);
  };
  for (const t of tables) {
    const share = covers(t);
    if (!(share < 0.5) || tables.some((u) => u !== t && covers(u) >= 0.5 && deepSame(u.v.x, t.v.x) && deepSame(u.v.values, t.v.values))) continue;
    const a = starts[t.r], b = a + def.regions[t.r].length, reg = def.regions[t.r];
    out.push({
      code: 'definition.profile', where: t.path, region: reg.name, share, from: a, to: b,
      message: `Most of region '${reg.name}' may be wrong: the profile given for ${PROFILED[/^regions\[\d+\]\.(\w+)/.exec(t.path)?.[1]] ?? 'it'} covers ${fig(100 * share)}% of it, and the rest just takes its ${t.v.x[0] >= b ? 'first' : 'last'} value.`,
      fix: `The table ${t.path} is in the device's x (region '${reg.name}' is x = ${fig(a, 4)} to ${fig(b, 4)} m): ${t.v.x[0] < a ? `if you wrote this one from the region's start, add ${fig(a, 15)} to each x` : `to fill the region, take it from x = ${fig(a, 15)} to ${fig(b, 15)}`}.`,
      detail: `${t.path}: its table runs over x = ${t.v.x[0]} to ${t.v.x.at(-1)} m, ${(100 * share).toPrecision(2)}% of region '${reg.name}' (x = ${a} to ${b} m): a profile is in device x, held at its end values beyond them, so the rest of the region takes ${t.v.x[0] >= b ? 'its first value' : 'its last value'}. If it was written in the region's own x, shift it by the region's start: x: table.x.map((x) => x + ${a})`,
    });
  }
  return out;
}

// what a region's table gives, in a reader's words
const PROFILED = { fixedCharge: 'its fixed charge', donors: 'its doping', acceptors: 'its doping', c0: 'what it starts with', grade: 'its material' };

// The maximum of piecewise-linear doping is at a region edge or a knot within it.
export function siliconMobilityWarnings(def) {
  const out = [];
  if (!(def.T >= 150 && def.T <= 500)) return out;
  let start = 0, reference;
  def.regions.forEach((reg, r) => {
    const a = start, b = (start += reg.length), mat = def.materials[reg.material];
    if (mat?.data?.semiconductor !== 'Si') return;
    const { donors, acceptors, fixedCharge } = reg;
    const givenDopants = donors !== undefined || acceptors !== undefined;
    const dopingAt = (x) => givenDopants
      ? valueAt(donors, x) + valueAt(acceptors, x)
      : Math.abs(valueAt(fixedCharge, x)) / FARADAY;
    let peak = Math.max(dopingAt(a), dopingAt(b));
    for (const p of [donors, acceptors, fixedCharge]) {
      if (isTable(p)) for (const x of p.x) if (a < x && x < b) peak = Math.max(peak, dopingAt(x));
    }
    if (peak < 0.99e23 / AVOGADRO) return; // (1e17 cm⁻³, and 0.166 mol/m³ typed for it)
    reference ??= semiconductor('Si', { T: def.T }).materials.Si.species;
    const carriers = ['e-', 'h+'].filter((s) => (reg.grade?.species?.[s]?.D ?? mat.species?.[s]?.D) === reference[s].D);
    if (!carriers.length) return;
    const where = `regions[${r}]`, amount = (peak * (AVOGADRO * 1e-6)).toPrecision(3);
    out.push({
      code: 'transport.doping-mobility', where,
      message: `Currents through region '${reg.name}' may read too large: at ${amount} cm⁻³ of ${givenDopants ? 'dopants' : 'fixed charge'}, ${carriers.join(' and ')} move more slowly than in the lightly doped silicon assumed here.`,
      fix: `Give doping-specific D in ${where}.grade.species (m²/s).`,
      detail: `${where}: ${givenDopants ? 'ionized dopants reach' : 'fixed charge corresponds to'} ${amount} cm⁻³, and Si still uses its lightly doped mobility (${carriers.join(' and ')}): ionized impurities can lower mobility and change current`,
    });
  });
  return out;
}

// --- plain data: no function anywhere, and no waveform on a terminal
function plainData(v, path, seen = new Set()) {
  if (typeof v === 'function') {
    if (/statistics/.test(path)) need(false, `${path}: a function isn't data (it can't go to a Worker or into a file, and a model's key can't tell two apart): custom statistics will come through compile(def, { extensions }) named here by a string (planned for 2.x, not built yet)`);
    need(false, `${path}: a function isn't data (it can't go to a Worker or into a file, and a model's key can't tell two apart): give a table, { x, values } in device x (the kit's tabulate(f, { x0, x1, n }) makes one)`);
  }
  if (v === null || typeof v !== 'object' || ArrayBuffer.isView(v)) {
    need(typeof v !== 'symbol' && typeof v !== 'bigint', `${path}: ${typeof v} isn't plain data`);
    return;
  }
  need(!seen.has(v), `${path}: the definition refers to itself (it must be plain data, a tree)`);
  seen.add(v);
  if (Array.isArray(v)) v.forEach((x, k) => plainData(x, `${path}[${k}]`, seen));
  else {
    const proto = Object.getPrototypeOf(v);
    need(proto === Object.prototype || proto === null, `${path}: ${proto?.constructor?.name ?? 'an object'} isn't plain data (give a plain object)`);
    for (const [k, x] of Object.entries(v)) plainData(x, path ? `${path}.${k}` : k, seen);
  }
  seen.delete(v);
}

// Two pieces of one material, merged: aqueous(['H+', 'Cl-']) and a piece adding H₂ to 'water' are
// one water. Their species must be disjoint; every other field present on both must be equal (epsr, T,
// mu0T, data, and each statistics model and maxwellStefan's closure and frame where both state them),
// else refused by name; a field the add-on leaves out is the base's. Refused by name, too, what the
// merge would leave wrong in silence: a species added to a material that carries maxwellStefan (its
// pairs would leave the new species out) unless the add-on states its maxwellStefan with the new
// pairs (merged into the base's D, equal where both give a pair; its closure's volumes likewise); a
// charged species added to one carrying non-ideal statistics (Debye–Hückel's κ, or a lattice's sites,
// would leave the ion out, treating it as ideal beside them) unless the add-on states statistics for
// it (a model equal to one of the base's but for its species joins it; any other is added). A
// Debye–Hückel model is the solution's one ionic strength (definition.js takes one a material), so an
// add-on's joins the base's or is refused, naming the field that differs (ε_r 78.4000001 against 78.4
// would make two models, two κ, and move the concentrations by percents in silence); and one
// brought to a base without one would leave the base's ions out of κ unless the base states them. A
// conductor's material is given whole.
const canon = (v) => JSON.stringify(v, (_, x) => (isObj(x) ? Object.fromEntries(Object.keys(x).sort().map((k) => [k, x[k]])) : x));
const sameValue = (a, b) => canon(a) === canon(b);
const ofKit = (m) => Boolean(m.data?.solvent || m.data?.semiconductor);
function mergeMaterial(base, add, { name, at, first, species }) {
  const whole = `material '${name}' is given by two pieces (first in ${first})`;
  need(isObj(base) && isObj(add), `${at}: ${whole}; each must be an object`);
  need(base.conductor === undefined && add.conductor === undefined, `${at}: ${whole}, and a conductor's material is given whole: give it once, or rename one (metal('Pt', { material: 'Pt2' }))`);
  const a = isObj(base.species) ? base.species : {}, b = isObj(add.species) ? add.species : {};
  const both = Object.keys(b).filter((n) => n in a && !sameValue(a[n], b[n]));
  need(!both.length, `${at}: ${whole} that both give ${both.map((n) => `'${n}'`).join(', ')}, differently: merged pieces give disjoint species, or the same numbers (leave ${both.length > 1 ? 'them' : 'it'} out of one); for two different materials, rename one (aqueous([…], { material: '${name}2' }), semiconductor('Si', { material: 'Si2' }))`);
  const added = Object.keys(b).filter((n) => !(n in a)), z = (n) => species.find((sp) => sp.name === n)?.z ?? 0;
  const out = { ...base, species: { ...a, ...b } };
  for (const [key, v] of Object.entries(add)) {
    if (key === 'species' || v === undefined) continue;
    if (base[key] === undefined) { out[key] = v; continue; }
    if (key === 'maxwellStefan' || key === 'statistics') continue;
    if (key === 'data' && isObj(v) && isObj(base.data) && Object.keys(v).every((k) => k === 'T' || k === 'own' || !(k in base.data) || sameValue(v[k], base.data[k]))) {
      // (two notes on where the numbers came from stand together; the material follows the device's T where every piece the kit made does)
      const { T, ...rest } = { ...v, ...base.data, T: !ofKit(base) ? v.T ?? base.data.T : !ofKit(add) || base.data.T === v.T ? base.data.T : undefined };
      out.data = withOwn({ data: { ...rest, ...(T !== undefined && { T }) } }, ownOf({ data: v })).data;
      continue;
    }
    need(sameValue(base[key], v), `${at}: ${whole} that differ in ${key} (${canon(base[key])} in ${first}, ${canon(v)} here): one material has one ${key}, so give them equal, or leave it out of the add-on (it is then the base's)`);
  }
  // (a species written by hand beside the kit's is its writer's, whatever its numbers equal: followed, below)
  if (ofKit(base) !== ofKit(add)) {
    const [hand, kit] = ofKit(base) ? [b, a] : [a, b];
    out.data = withOwn(out, Object.entries(hand).flatMap(([n, p]) => (n in kit || !isObj(p) ? [] : Object.keys(p).filter((k) => k !== 'mu0' && typeof p[k] === 'number').map((k) => `species/${n}/${k}`)))).data;
  }
  // Maxwell–Stefan: every pair of the mixture's species has its Đ, so new species need theirs
  if (base.maxwellStefan !== undefined && (added.length || add.maxwellStefan !== undefined)) {
    const ms = add.maxwellStefan;
    need(ms !== undefined || !added.length, `${at}: ${whole}, and '${name}' carries maxwellStefan, whose pairs would leave ${added.map((n) => `'${n}'`).join(', ')} out: give the add-on maxwellStefan: { D: { '${added[0]}|${Object.keys(a)[0] ?? 'B'}': Đ, … } } with each new pair (and its closure's volume, where the closure gives volumes)`);
    need(isObj(ms) && isObj(base.maxwellStefan), `${at}.materials.${name}.maxwellStefan must be { closure, D }`);
    const merged = { ...base.maxwellStefan, D: { ...(base.maxwellStefan.D ?? {}) } };
    const pair = (key) => key.split('|').sort().join('|');
    const had = new Map(Object.entries(merged.D).map(([key, v]) => [pair(key), [key, v]]));
    for (const [key, v] of Object.entries(ms.D ?? {})) {
      const h = had.get(pair(key));
      need(!h || h[1] === v, `${at}: ${whole} that give Đ for '${key}' differently (${h?.[1]} in ${first}, ${v} here): give it once`);
      if (!h) merged.D[key] = v;
    }
    for (const k of Object.keys(ms)) {
      if (k === 'D') continue;
      if (k === 'closure' && isObj(ms.closure) && isObj(merged.closure) && isObj(ms.closure.volumes) && isObj(merged.closure.volumes)) {
        const { volumes: va, ...ra } = merged.closure, { volumes: vb, ...rb } = ms.closure;
        need(sameValue(ra, rb) && Object.keys(vb).every((n) => !(n in va) || va[n] === vb[n]), `${at}: ${whole} whose maxwellStefan closures differ (${canon(merged.closure)} in ${first}, ${canon(ms.closure)} here): give the new species' volumes alone`);
        merged.closure = { ...merged.closure, volumes: { ...va, ...vb } };
        continue;
      }
      need(merged[k] === undefined || sameValue(merged[k], ms[k]), `${at}: ${whole} whose maxwellStefan differ in ${k} (${canon(merged[k])} in ${first}, ${canon(ms[k])} here): give them equal, or leave it out of the add-on`);
      merged[k] = ms[k];
    }
    out.maxwellStefan = merged;
  }
  // Debye–Hückel: one model a solution, so the add-on's joins the base's (equal but for its species)
  // or is refused by the field that differs; onto a base with none it would leave the base's
  // ions out of κ, unless the base states statistics for them (ideal is then meant)
  const dhOf = (list) => (Array.isArray(list) ? list : []).filter((m) => isObj(m) && m.type === 'debye-huckel');
  const strip = (m) => { const { species: _s, ...r } = m; return r; };
  const [baseDH] = dhOf(base.statistics);
  for (const m of dhOf(add.statistics)) {
    if (baseDH) {
      const p = strip(baseDH), q = strip(m), keys = [...new Set([...Object.keys(p), ...Object.keys(q)])].filter((k) => !sameValue(p[k], q[k]));
      need(!keys.length, `${at}: ${whole}, whose Debye–Hückel models differ in ${keys.map((k) => `${k} (${p[k] === undefined ? 'left out, the material\'s' : canon(p[k])} in ${first}, ${q[k] === undefined ? 'left out, the material\'s' : canon(q[k])} here)`).join(' and ')}: a solution has one ionic strength, so one model covers its ions (two would part Debye–Hückel's κ). Give the add-on's model equal to the base's but for its species (it joins it), or leave ${keys.length > 1 ? 'them' : 'it'} out of both`);
    } else {
      const stated = new Set(dhOf(add.statistics).concat(Array.isArray(base.statistics) ? base.statistics : []).flatMap((q) => (isObj(q) && Array.isArray(q.species) ? q.species : [])));
      const left = Object.keys(a).filter((n) => z(n) !== 0 && !stated.has(n));
      need(!left.length, `${at}: ${whole}, and the add-on brings Debye–Hückel statistics that would leave the base's ion${left.length > 1 ? 's' : ''} ${left.map((n) => `'${n}'`).join(', ')} out of its κ (treated as ideal beside it): a solution has one ionic strength, so name ${left.length > 1 ? 'them' : 'it'} in the add-on's model (species: [${[...m.species ?? [], ...left].map((n) => `'${n}'`).join(', ')}]), or state ${left.length > 1 ? 'them' : 'it'} in the base's statistics ({ type: 'ideal', species: [${left.map((n) => `'${n}'`).join(', ')}] }) where ideal is meant`);
    }
  }
  // statistics: a charged species added beside non-ideal models would be left ideal, out of κ
  if (base.statistics !== undefined) {
    const nonIdeal = (Array.isArray(base.statistics) ? base.statistics : []).filter((m) => isObj(m) && m.type !== 'ideal');
    const ions = added.filter((n) => z(n) !== 0);
    const stated = new Set((Array.isArray(add.statistics) ? add.statistics : []).flatMap((m) => (isObj(m) && Array.isArray(m.species) ? m.species : [])));
    const left = ions.filter((n) => !stated.has(n));
    need(!nonIdeal.length || !left.length, `${at}: ${whole}, and '${name}' carries ${nonIdeal.map((m) => `${m.type} statistics`).join(' and ')}, which would leave the ion${left.length > 1 ? 's' : ''} ${left.map((n) => `'${n}'`).join(', ')} out (${nonIdeal.some((m) => m.type === 'debye-huckel') ? 'out of Debye–Hückel\'s κ, ' : ''}treated as ideal beside them): give the add-on statistics for ${left.length > 1 ? 'them' : 'it'}, a model like the base's with species: [${left.map((n) => `'${n}'`).join(', ')}] (it joins that model), or { type: 'ideal', species: [${left.map((n) => `'${n}'`).join(', ')}] } where ideal is meant`);
    if (add.statistics !== undefined) {
      need(Array.isArray(base.statistics) && Array.isArray(add.statistics), `${at}.materials.${name}.statistics must be a list of models ({ type, species, … })`);
      const models = base.statistics.map((m) => (isObj(m) ? { ...m, ...(Array.isArray(m.species) && { species: [...m.species] }) } : m));
      for (const m of add.statistics) {
        const { species: sp, ...rest } = isObj(m) ? m : {};
        const twin = models.find((q) => isObj(q) && (() => { const { species: _s, ...r } = q; return sameValue(r, rest); })());
        if (twin && Array.isArray(twin.species) && Array.isArray(sp)) { const had = new Set(twin.species); for (const n of sp) if (!had.has(n)) twin.species.push(n); }
        else models.push(m);
      }
      out.statistics = models;
    }
  } else if (add.statistics !== undefined) out.statistics = add.statistics;
  return out;
}

// A composition written neutral but for what rounding or a trace left over (a trace of K⁺ given no counter-ion's
// share): up to 1e-5 of its charge, under 0.3 µV at its level, goes to its most abundant ion. Anything more is the writer's.
function balanced(c, zOf, fixed = 0) {
  let net = fixed, scale = Math.abs(fixed), most = null;
  for (const [name, v] of Object.entries(c)) {
    const z = zOf(name) ?? 0;
    if (!(typeof v === 'number' && v >= 0)) return c;
    net += z * v;
    scale += Math.abs(z * v);
    if (z !== 0 && (most === null || Math.abs(z * v) > Math.abs(zOf(most) * c[most]))) most = name;
  }
  return most === null || Math.abs(net) <= 1e-9 * scale || !(Math.abs(net) <= 1e-5 * scale) ? c : { ...c, [most]: c[most] - net / zOf(most) };
}

// the library's pieces merged into species and materials, by name, and the electron and the hole known
// wherever a material names them
export const mergeLibrary = (def) => withCarriers(merged(atDeviceT(def)));
// A piece made without a T (data: { …, T: 'device' }) holds its table's numbers at the device's, and an edit of T moves
// every piece that was at the device's: each number still the table's at the T it is stamped with moves, and one its
// writer gave, changed or added stays. data.own lists those by path, so that one which happens to equal the table's at
// some T (a slider's D at its 25 °C default) isn't taken for it. A μ° of theirs that isn't 0 was worked out at that T (a trap's level, a gas's
// solubility), so then the piece moves by 2 K at most from its mu0T, which is left (a note where it's read), and past that stays, to be refused by its T.
const ownOf = (m) => new Set(typeof m.data?.own === 'string' && m.data.own ? m.data.own.split(', ') : []);
const withOwn = (m, paths) => { const own = new Set([...ownOf(m), ...paths]); return own.size ? { ...m, data: { ...m.data, own: [...own].sort().join(', ') } } : m; };
const STAMPS = ['T', 'mu0T', 'data'];
function follow(v, was, now, own, at = '') {
  if (own.has(at)) return v;
  if (isObj(v) && isObj(was) && isObj(now)) return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, k in was && k in now ? follow(x, was[k], now[k], own, at ? `${at}/${k}` : k) : x]));
  if (v === was) return now;
  if (typeof v === 'number' && !STAMPS.includes(at)) own.add(at);
  return v;
}
function followed(m, name, T) {
  if (!isObj(m) || !isObj(m.data) || typeof m.T !== 'number' || Math.abs(m.T - T) <= 0.01) return m;
  const { semiconductor: kind, solvent } = m.data, inRange = (lo, hi) => [m.T, T].every((t) => t >= lo && t <= hi);
  const at = SEMICONDUCTORS[kind] && inRange(150, 500) ? (t) => ({ ...semiconductor(kind, { T: t, material: name }).materials[name], data: m.data })
    : solvent === 'water' && inRange(T_MIN, T_MAX) ? (t) => waterAt(Object.keys(m.species ?? {}).filter(ionNamed), t)
    : null;
  if (!at) return m;
  const was = at(m.T), given = ownOf(m), own = Object.entries(m.species ?? {}).some(([n, p]) => p?.mu0 !== 0 && (given.has(`species/${n}/mu0`) || p?.mu0 !== was.species[n]?.mu0));
  const mu0T = m.mu0T ?? m.T, move = () => withOwn(follow(m, was, at(T), given), given);
  return !own ? move() : Math.abs(mu0T - T) <= 2 ? { ...move(), mu0T } : m;
}
// Liquid water's own μ°, fixed: { H2O }, is at its ions' T: the table's at 25 °C (the kit's H2O, or one typed by hand, within
// 100 J/mol) or at the T the ions were at moves to the device's, its difference from the table's kept; any other stays.
function liquidWater(mu, from, T) {
  if (typeof mu !== 'number' || !(T >= T_MIN && T <= T_MAX && from >= T_MIN && from <= T_MAX)) return mu;
  const off = (t) => mu - waterMu0At(t), at = Math.abs(off(T25)) < Math.abs(off(from)) ? T25 : from;
  return at === T || Math.abs(off(at)) > 100 ? mu : waterMu0At(T) + Math.round(1e3 * off(at)) / 1e3; // (rounded, so that every way to a T gives the same number)
}
function toDeviceT(def, follows) {
  if (typeof def.T !== 'number') return def;
  let from = null; // (the T water's numbers were at, where they are the table's at the device's now)
  const all = (materials) => (isObj(materials) ? Object.fromEntries(Object.entries(materials).map(([name, m]) => {
    const at = isObj(m) && follows(m) ? followed(m, name, def.T) : m;
    if (at?.data?.solvent === 'water' && Math.abs(at.T - def.T) <= 0.01 && (at !== m || Math.abs((at.mu0T ?? at.T) - def.T) <= 0.01)) from = at !== m ? m.T : from ?? m.T;
    return [name, at];
  })) : materials);
  const out = { ...def, ...(def.materials !== undefined && { materials: all(def.materials) }),
    ...(Array.isArray(def.library) && { library: def.library.map((piece) => (isObj(piece) && isObj(piece.materials) ? { ...piece, materials: all(piece.materials) } : piece)) }) };
  if (from === null) return out;
  // (an electrode with its offset written beside its couple keeps both: definition.js electrodeDisagrees)
  const water = (v) => (Array.isArray(v) ? v.map(water) : !isObj(v) ? v
    : Object.fromEntries(Object.entries(v).map(([k, x]) => [k, k === 'fixed' && isObj(x) && x.H2O !== undefined && v.offset === undefined ? { ...x, H2O: liquidWater(x.H2O, from, def.T) } : water(x)])));
  for (const key of ['interfaces', 'contacts', 'ports', 'bulkReactions']) if (out[key] !== undefined) out[key] = water(out[key]);
  return out;
}
const atDeviceT = (def) => toDeviceT(def, (m) => m.data?.T === 'device');
const CARRIERS = { 'e-': -1, 'h+': 1 };
function withCarriers(def) {
  if (!isObj(def.materials) || (def.species !== undefined && !Array.isArray(def.species))) return def;
  const named = new Set(Object.values(def.materials).filter(isObj).flatMap((m) => [m.conductor?.species, ...Object.keys(m.species ?? {})]));
  const left = Object.entries(CARRIERS).filter(([name]) => named.has(name) && !def.species?.some((s) => s?.name === name));
  return left.length ? { ...def, species: [...(def.species ?? []), ...left.map(([name, z]) => ({ name, z }))] } : def;
}
function merged(def) {
  if (def.library === undefined) return def;
  need(Array.isArray(def.library), "library must be an array of pieces ({ species, materials }), e.g. [semiconductor('Si')]");
  const species = [...(def.species ?? [])], materials = { ...(def.materials ?? {}) };
  const from = Object.fromEntries(Object.keys(materials).map((name) => [name, 'materials']));
  def.library.forEach((piece, k) => {
    need(isObj(piece), `library[${k}] must be a piece, { species, materials } (as the kit's semiconductor('Si') or aqueous([...]) return)`);
    keysOf(piece, `library[${k}]`, ['species', 'materials']);
    for (const sp of piece.species ?? []) {
      const i = species.findIndex((s) => s.name === sp.name), had = species[i];
      // (a metal's e⁻ has no cRef and may meet one that does: the one given is the species')
      if (had && had.z === sp.z && had.cRef === undefined && sp.cRef !== undefined) species[i] = { ...had, cRef: sp.cRef };
      else if (had) need(had.z === sp.z && (sp.cRef === undefined || had.cRef === sp.cRef), `library[${k}]: species '${sp.name}' is given twice, differently (z ${had.z}, cRef ${had.cRef} and z ${sp.z}, cRef ${sp.cRef}): give it once`);
      else species.push(sp);
    }
    for (const [name, m] of Object.entries(piece.materials ?? {})) {
      // (two pieces of one material is most often a species added to it, which a rename wouldn't do: merged
      // where they can be)
      if (materials[name]) materials[name] = mergeMaterial(materials[name], m, { name, at: `library[${k}]`, first: from[name], species });
      else materials[name] = m;
      from[name] ??= `library[${k}]`;
    }
  });
  const { library, ...rest } = def;
  return { ...rest, species, materials };
}

// --- a capacitor: capacitance: { C, zeroCharge }, 1.x's phi: { type: 'capacitive', C } refused
const capacitive1x = (obj, path) => need(!(obj.phi?.type === 'capacitive' || obj.phi === 'capacitive'), `${path}.phi: { type: 'capacitive', C } became capacitance: { C, zeroCharge } in 2.0 (zeroCharge inside it, as at a port)`);
function capacitor(obj, path, { zeroChargeNeeded }) {
  capacitive1x(obj, path);
  need(obj.zeroCharge === undefined, `${path}.zeroCharge: in 2.0 a zero charge sits inside what it belongs to: capacitance: { C, zeroCharge }, or a pinned φ law, phi: { type: 'pinned', zeroCharge }`);
  const out = { ...obj };
  if (out.phi?.type === 'pinned') {
    const { zeroCharge, ...phi } = out.phi;
    need(zeroCharge !== undefined, `${path}.phi.zeroCharge: a pinned φ law says where it holds zero charge, phi: { type: 'pinned', zeroCharge } (V − φ at the edge, V)`);
    out.phi = phi;
    out.zeroCharge = zeroCharge;
  }
  if (obj.capacitance === undefined) return out;
  const c = obj.capacitance;
  need(isObj(c), `${path}.capacitance must be { C (F/m²), zeroCharge }`);
  keysOf(c, `${path}.capacitance`, ['C', 'zeroCharge']);
  need(typeof c.C === 'number' && c.C > 0 && Number.isFinite(c.C), `${path}.capacitance.C must be a capacitance per area > 0 (F/m²), got ${shown(c.C)}`);
  need(out.phi === undefined, `${path}: a capacitor is its φ law: give capacitance or phi, not both`);
  need(!zeroChargeNeeded || c.zeroCharge !== undefined, `${path}.capacitance.zeroCharge: where the capacitor holds zero charge is physics, never defaulted: ${zeroChargeNeeded}`);
  delete out.capacitance;
  out.phi = { type: 'capacitive', C: c.C };
  if (c.zeroCharge !== undefined) out.zeroCharge = c.zeroCharge;
  return out;
}

// --- gates: which side is inside, and the voltage their rates were fitted in
function gating(face, path, def, f, left, right) {
  const g = face.gating;
  if (face.gates === undefined) {
    need(g === undefined, `${path}.gating: there are no gates to calibrate`);
    return { face, info: null };
  }
  need(isObj(g) && [left.name, right.name].includes(g.inside), `${path}.gating: gates read the membrane's voltage, inside less outside: give gating: { inside: '${right.name}' or '${left.name}', voltage: 'bath-to-bath' (the rates' fit, Hodgkin and Huxley's) or 'membrane' }`);
  keysOf(g, `${path}.gating`, ['inside', 'voltage']);
  need(['bath-to-bath', 'membrane'].includes(g.voltage), `${path}.gating.voltage: the voltage the rates were fitted in, 'bath-to-bath' (between two electrodes in the baths; Hodgkin and Huxley's) or 'membrane' (the membrane's own drop), got ${shown(g.voltage)}`);
  const C = face.capacitance?.C;
  need(typeof C === 'number' && C > 0, `${path}: gates sit on a membrane: give capacitance: { C }`);
  const sign = g.inside === right.name ? 1 : -1;
  let k = 1;
  if (g.voltage === 'bath-to-bath') {
    const RT = GAS_CONSTANT * def.T;
    const lambdaOverEps = (reg, r, side) => {
      const mat = def.materials?.[reg.material];
      const end = r === 0 ? 'left' : r === def.regions.length - 1 ? 'right' : null;
      const c = (end && def.contacts?.[end]?.bath?.c) ?? (isObj(reg.c0) ? reg.c0 : undefined);
      need(isObj(c) && Object.values(c).every((v) => typeof v === 'number'), `${path}.gating: translating the rates from the bath-to-bath voltage to the membrane's needs the ${side} side's composition (its contact's bath, or regions '${reg.name}' c0 as numbers)`);
      const eps = (face.diffuse?.epsr ?? mat?.epsr) * EPS0;
      need(eps > 0, `${path}.gating: the ${side} side is strictly neutral: give the face diffuse: { epsr }`);
      const zz = (def.species ?? []).reduce((q, sp) => q + sp.z * sp.z * (c[sp.name] ?? 0), 0);
      need(zz > 0, `${path}.gating: the ${side} side's composition holds no ions to screen with`);
      return Math.sqrt((eps * RT) / (FARADAY * FARADAY * zz)) / eps;
    };
    k = 1 - C * (lambdaOverEps(left, f, 'left') + lambdaOverEps(right, f + 1, 'right'));
    need(k > 0.5, `${path}.gating: the diffuse layers would take ${((1 - k) * 100).toFixed(0)}% of the bath-to-bath voltage, past where the translation (one series capacitance) holds: read the rates in the membrane's voltage, or resolve more salt`);
  }
  const tr = (r) => (isObj(r) ? { ...r, ...(r.midpoint !== undefined && { midpoint: sign * r.midpoint * k }), ...(r.scale !== undefined && { scale: sign * r.scale * k }) } : r);
  need(isObj(face.gates), `${path}.gates must map each gate's name to { alpha, beta }`);
  const gates = Object.fromEntries(Object.entries(face.gates).map(([n, x]) => [n, isObj(x) ? { ...x, alpha: tr(x.alpha), beta: tr(x.beta) } : x]));
  const { gating: _, ...rest } = face;
  return { face: { ...rest, gates, capacitance: { ...face.capacitance, C: C / k } }, info: { k, inside: g.inside, voltage: g.voltage } };
}

// The kit's SHE dipped in a bath is a hydrogen electrode at the bath's own pH, an RHE, where a chemist's is at unit activity:
// off it by the proton's own share, log (V, H⁺'s level less its standard one). An offset of that much in the bath puts the terminal on SHE's scale.
// Silent within SHE_OFF of 1 M, and for the kit's RHE, which says what it is by its name.
// (nor where every terminal is a hydrogen electrode: a cell of them reads its own voltage, whatever the scale's zero)
const hydrogenOnly = (def) => [def.contacts?.left, def.contacts?.right, ...Object.values(def.ports ?? {})].every((t) => t === undefined || t.bath?.reference === 'H+' || t.bath?.reference?.ion === 'H+');
const SHE_OFF = 5e-3, HYDROGEN = '2 H+ + 2 e- = H2';
function sheCaution(out, { reference: ref, c }, path, log) {
  if (!isObj(ref) || ref.equation !== HYDROGEN || ref.ion !== 'H+' || ref.name === 'RHE' || !(Math.abs(log) > SHE_OFF)) return;
  const pH = fig(-Math.log10(c['H+'] / 1000) + 0, 3), off = `${fig(Math.abs(log), 3)} V ${log < 0 ? 'higher' : 'lower'}`;
  out.push({
    code: 'definition.she', where: `${path}.reference`, offset: log,
    message: `Voltages against the hydrogen electrode here read ${off} than against the standard one (SHE): it is dipped in this solution, at pH ${pH}, which makes it a reversible one (RHE).`,
    fix: `For SHE, add offset: ${fig(log, 4)} to the bath; to keep this one, write reference: RHE.`,
    detail: `${path}.reference: SHE sits at the level of the bath's own H⁺ (${c['H+']} mol/m³), as a hydrogen electrode dipped in it does, ${log.toPrecision(4)} V from the standard one (RT/F·ln a(H⁺), ${fig((1e3 * Math.abs(log)) / (Math.abs(+pH) || 1), 3)} mV per pH unit), so a couple's E° read against it moves with pH. bath(c, { reference: SHE, offset: ${fig(log, 6)} }) puts the terminal on the SHE scale; the kit's RHE is the same electrode under its own name, and says nothing`,
  });
}

// --- a bath at a contact: each species of its composition at its level, read by its reference
function bathContact(c, path, def, side, cautions = []) {
  let bath = c.bath;
  need(isObj(bath) && isObj(bath.c), `${path}.bath must be { c: { species: mol/m³ }, reference } (the kit's bath(c, { reference, V }))`);
  keysOf(bath, `${path}.bath`, BATH);
  need(bath.reference !== undefined, `${path}.bath.reference: give the bath's reference, a species ('Cl-') or a half-reaction (AgAgCl), or 'phi' where it is exact: 2.0 no longer reads a reference-less bath's V as its φ (exact only between ideal solutions of one material)`);
  need(c.species === undefined && c.terminal === undefined, `${path}: a bath sets its species links and its terminal; give one or the other`);
  // (a bath is a neutral end, 'bulk', or the solution continuing past the contact, 'uncharged': zero
  // field there, what a bath that seals an ion beside ε > 0 needs, below)
  // (or a plate at the neutral end's alignment, phi: { type: 'pinned', zeroCharge: 'neutral' }: what
  // 'bulk' is with every species held, which a trap's states beside a bath aren't; a number there is a
  // face's alignment, not a bath's)
  const alignedPlate = isObj(c.phi) && c.phi.type === 'pinned' && c.phi.zeroCharge === 'neutral' && Object.keys(c.phi).length === 2;
  need(c.phi === undefined || c.phi === 'bulk' || c.phi === 'uncharged' || alignedPlate, `${path}: a bath is a neutral end ('bulk', the default), the solution continuing past the contact ('uncharged'), or a plate at its neutral end's alignment (phi: { type: 'pinned', zeroCharge: 'neutral' }), each species it lists at its level; another φ law or a capacitor beside it is a face's (put a region between)`);
  need(c.capacitance === undefined, `${path}.capacitance: a bath is a neutral end ('bulk'); a capacitor beside it is a face's (put a region between)`);
  const reg = def.regions[side === 'left' ? 0 : def.regions.length - 1];
  const mat = def.materials?.[reg.material];
  need(isObj(mat) && isObj(mat.species), `${path}.bath: the end material '${reg.material}' holds no species for a bath to set (a conductor's contact holds its carrier: the kit's ohmic())`);
  // A bath of its own material (bath.material): a solution outside the end region (an ion
  // exchanger's, a doped or host region's), its levels its composition's in that material, held at
  // the end node, which stays neutral with its region's fixed charge: a Donnan step at the contact
  // (1.x's). Its composition is then neutral alone, and a species it lists that the end lacks isn't
  // linked. Without it, the bath is the end material at that composition, neutral with the end's
  // fixed charge, its levels through the end's grade there.
  const own = bath.material !== undefined;
  if (own) {
    need(typeof bath.material === 'string' && isObj(def.materials?.[bath.material]), `${path}.bath.material: ${shown(bath.material)} names no material (the materials are ${Object.keys(def.materials ?? {}).map((m) => `'${m}'`).join(', ')})`);
    const bm = def.materials[bath.material];
    need(bm.conductor === undefined && isObj(bm.species) && Object.keys(bm.species).some((n) => (def.species ?? []).find((sp) => sp.name === n)?.z), `${path}.bath.material: '${bath.material}' holds no ions for a bath (a solution's material, with charged species)`);
  }
  const bm = own ? def.materials[bath.material] : mat, bmName = own ? bath.material : reg.material;
  const RT = GAS_CONSTANT * def.T, byName = new Map((def.species ?? []).map((s) => [s.name, s]));
  // A bath is a reservoir: a species it holds none of is held there at ~0, a trace, not walled in. One it
  // leaves out would be blocked (sealed in): HCl | KCl, each bath written without the other's cation, would
  // give E = 0 exactly where the junction is 26.85 mV. So each species that moves in the end material is
  // listed (a trace for none) or sealed by name
  const sealed = bath.sealed ?? [];
  need(Array.isArray(sealed) && sealed.every((n) => typeof n === 'string'), `${path}.bath.sealed is a list of species names the bath holds back (a wall to them), e.g. sealed: ['K+']`);
  // (one sealed and held at a trace besides is sealed, as the kit's bath() has it: an edit writes c alone)
  const all = Object.values(bath.c).reduce((sum, v) => sum + v, 0);
  if (sealed.some((n) => bath.c[n] <= 1e-5 * all)) bath = { ...bath, c: Object.fromEntries(Object.entries(bath.c).filter(([n, v]) => !(sealed.includes(n) && v <= 1e-5 * all))) };
  for (const n of sealed) {
    need(mat.species[n], `${path}.bath.sealed: '${n}' is no species of the end material '${reg.material}' (it has ${Object.keys(mat.species).join(', ')})`);
    need(bath.c[n] === undefined, `${path}.bath.sealed: '${n}' is in c too: a bath holds a species at its level or holds it back, not both`);
  }
  const moves = (n) => mat.maxwellStefan !== undefined || !(mat.species[n].D === 0);
  const left = Object.keys(mat.species).filter((n) => bath.c[n] === undefined && !sealed.includes(n) && moves(n));
  // (one its species list lacks is asked for there first)
  for (const n of left) need(byName.has(n), `materials.${reg.material}.species.${n}: unknown species '${n}'${listToo(n)}`);
  need(!left.length, `${path}.bath.c leaves out ${left.map((n) => `'${n}'`).join(', ')}, which ${left.length > 1 ? 'move' : 'moves'} in '${reg.material}' beside it: a bath is a reservoir, so a species it holds none of is held at ~0 there, not walled in. ` +
    `Give ${left.length > 1 ? 'each' : 'it'} a trace (${left.map((n) => `'${n}': 1e-6`).join(', ')} or so, with its counter-ions' share to keep the bath neutral: it stands for none), or, where the bath truly holds ${left.length > 1 ? 'them' : 'it'} back, say so: bath(c, { sealed: [${left.map((n) => `'${n}'`).join(', ')}], … })`);
  // A 'bulk' bath holds its end box neutral in place of its Gauss law, which at ε > 0 stays passive only
  // while every charged species there is held at its level (definition.js bulkContacts, the contact's
  // refusal). One it seals, or an immobile one it doesn't list, lets φ at the end float with it: HCl | KCl
  // with each bath sealing the other's cation is such an end
  const phiLaw = alignedPlate ? 'pinned' : c.phi ?? 'bulk';
  if (phiLaw === 'bulk' && mat.epsr > 0) {
    const loose = Object.keys(mat.species).filter((n) => bath.c[n] === undefined && byName.get(n)?.z);
    const list = loose.map((n) => `'${n}'`).join(', '), them = loose.length > 1 ? 'them' : 'it';
    need(!loose.length, `${path}.bath: it ${loose.every((n) => sealed.includes(n)) ? 'seals' : 'leaves out'} ${list}, ${loose.length > 1 ? 'charged species' : 'a charged species'} of '${reg.name ?? reg.material}' (ε > 0), so the bath's neutral end ('bulk', in place of its Gauss law there) would let φ at the end float with ${them}, and the contact would do work it doesn't book. ` +
      // (a plate at the neutral end's alignment first where it can place the end: the species left out
      // all immobile, a trap's states, fixed by the levels the bath holds; a sealed ion that moves is the
      // whole device's to place, definition.js neutralPlan)
      (loose.every((n) => !(mat.species[n]?.D > 0))
        ? `Give the contact a plate at its neutral end's alignment, { ...bath(c, { … }), phi: { type: 'pinned', zeroCharge: 'neutral' } } (computed once, at compile: what 'bulk' is with every species held), or phi: 'uncharged' (the solution continuing past the contact: zero field there)`
        : `Give the contact phi: 'uncharged' (the solution continuing past the contact: zero field there), { ...bath(c, { … }), phi: 'uncharged' }, or hold ${list} at a trace in c in place of sealing ${them} (a plate at the neutral end's alignment, phi: { type: 'pinned', zeroCharge: 'neutral' }, can't place a sealed ion that moves: its amount at the end is the whole device's to set)`));
  }
  // (neutral with the end region's fixed charge, as 1.x's bath: an unbalanced one shifted φ quietly)
  // (a profile's value at the bath's end)
  const end = side === 'left' ? 0 : def.regions.reduce((x, g) => x + g.length, 0);
  let fixed = 0;
  if (own) fixed = 0; // (the solution outside has none: the end's is balanced across the Donnan step)
  else if (typeof reg.fixedCharge === 'number' || isTable(reg.fixedCharge)) fixed = valueAt(reg.fixedCharge, end) / FARADAY;
  else if (reg.donors !== undefined || reg.acceptors !== undefined) fixed = valueAt(reg.donors, end) - valueAt(reg.acceptors, end);
  if (!Number.isFinite(fixed)) fixed = 0; // (a malformed one is src's to refuse, by its path)
  bath = { ...bath, c: balanced(bath.c, (n) => byName.get(n)?.z, fixed) };
  let charge = fixed, scale = Math.abs(fixed);
  const level = {};
  // (the end's grade at the end, when the bath is the end's material: its μ° and cRef there; read from the
  // material's, a graded end's bath would hold its levels off by the grade)
  const graded = (name, k) => (!own && reg.grade?.species?.[name]?.[k] !== undefined ? valueAt(reg.grade.species[name][k], end) : undefined);
  const cRefOf = (name) => graded(name, 'cRef') ?? bm.species[name]?.cRef ?? byName.get(name).cRef;
  // (a Maxwell–Stefan bath: its composition fills the material's volume, and in a strictly neutral liquid
  // its levels carry the closure's pressure at the ambient one: bathVolume, after each species is known)
  for (const [name, v] of Object.entries(bath.c)) {
    need(byName.get(name), `${path}.bath.c.${name}: no species '${name}' (the device has ${[...byName.keys()].join(', ')})${isObj(bm.species) && bm.species[name] ? listToo(name) : ''}`);
    need(bm.species[name], `${path}.bath.c.${name}: '${name}' is absent from ${own ? 'the bath\'s' : 'the end'} material '${bmName}'`);
    need(typeof v === 'number' && v > 0 && Number.isFinite(v), `${path}.bath.c.${name}: a bath holds each species it lists at its level, so give a concentration > 0 (mol/m³; a species the bath barely holds is a trace, 1e-6 of the rest or so), got ${shown(v)}`);
    const cRef = cRefOf(name);
    need(typeof cRef === 'number' && cRef > 0, `${path}.bath.c.${name}: '${name}' has no cRef in '${bmName}' (give it on the species or the material)`);
  }
  const liquid = isObj(bm.maxwellStefan?.closure) ? bathVolume(bath, sealed, bm, bmName, byName, path) : null;
  let excess;
  if (bm.statistics !== undefined) {
    try {
      excess = bathExcesses(bm, bmName, def.species, cRefOf, bath.c, RT, `${path}.bath.c`);
    } catch (error) {
      if (error?.name === 'SliceError') throw new DefinitionError(error.message);
      throw error;
    }
  }
  for (const [name, v] of Object.entries(bath.c)) {
    const sp = byName.get(name), m = bm.species[name];
    charge += sp.z * v;
    scale += Math.abs(sp.z) * v;
    const zeta = Math.log(v / cRefOf(name)) + (excess?.get(name) ?? 0);
    const pressure = liquid?.pressured ? liquid.vbar(name) * (liquid.ambient - liquid.cT) : 0;
    const mu = (graded(name, 'mu0') ?? m.mu0 ?? 0) + RT * (zeta + pressure);
    level[name] = sp.z === 0 ? { mu } : { V: mu / (sp.z * FARADAY), z: sp.z };
  }
  const net = `net ${charge} mol/m³ of charge`;
  need(Math.abs(charge) <= 1e-9 * scale, own
    ? `${path}.bath: its composition is not neutral (${net}): add the counter-ions' share (a bath of its own material, '${bmName}', is neutral alone: the end region's fixed charge is balanced across the step at the contact)`
    : fixed
      ? `${path}.bath: its composition is not neutral with region '${reg.name}''s fixed charge (${fixed} mol/m³ of charge; ${net}): add the counter-ions' share, or, for a solution outside a charged region, give the solution's material (bath.material), whose composition is then neutral alone`
      : `${path}.bath: its composition is not neutral (${net}): add the counter-ions' share`);
  const charged = Object.keys(level).filter((n) => level[n].V !== undefined);
  // (molecules alone, urea or sugar in water: each held at its level, and no φ for a reference to read)
  if (!charged.length && !fixed && !own && Object.keys(mat.species).every((n) => byName.get(n)?.z === 0)) {
    need(bath.reference === 'phi' || level[bath.reference] !== undefined, `${path}.bath.reference: this bath holds no ions, so it has nothing to read a voltage by: write reference: 'phi'`);
    const { bath: _, phi, ...rest } = c;
    return { ...rest, ...(phi !== undefined && { phi: phi === 'uncharged' ? 'neutral' : phi }), species: Object.fromEntries(Object.entries(level).map(([name, { mu }]) => [name, { type: 'equilibrium', mu }])) };
  }
  need(charged.length > 0, `${path}.bath: a bath beside ions needs a charged species`);
  // (the terminal, a placeholder where V is read by φ or by a reference the end lacks, is a charged
  // species the end holds: a bath of its own material may list ones it doesn't)
  const linked = charged.filter((n) => mat.species[n]);
  need(linked.length > 0, `${path}.bath: none of the bath's ions (${charged.join(', ')}) is in the end material '${reg.material}', so the bath holds nothing there`);
  let ref = bath.reference, electrode = 0, terminal, base;
  if (ref === 'phi') {
    need(bath.offset === undefined, `${path}.bath.offset: an offset places a reference species, and a bath read as φ has none`);
    // (V is the bath's φ: each species at V + (μ° + RT ln(c/c_ref))/(zF); the terminal is a charged
    // species it holds, a placeholder the cold start reads by φ)
    terminal = linked[0];
    base = 0;
  } else {
    if (isObj(ref)) {
      need(typeof ref.ion === 'string' && typeof ref.offset === 'number', `${path}.bath.reference: a reference electrode from the kit (AgAgCl, SHE), { ion, offset }, a species of the bath ('Cl-') or 'phi'`);
      // (its equation and fixed, where it carries them, must give its offset, or an edit would be dropped)
      const why = electrodeDisagrees(ref);
      need(why === null, `${path}.bath.reference ${why}`);
      electrode = referenceAt(ref, def.T).offset;
      ref = ref.ion;
    }
    need(typeof ref === 'string' && level[ref]?.V !== undefined, `${path}.bath.reference: ${shown(ref)} must be a charged species of the bath (${charged.join(', ')}), a kit electrode (AgAgCl, SHE) or 'phi'`);
    const offset = bath.offset === undefined ? 0 : bath.offset;
    need(typeof offset === 'number' && Number.isFinite(offset), `${path}.bath.offset must be a voltage (V), got ${shown(offset)}`);
    if (bath.offset === undefined) sheCaution(cautions, bath, `${path}.bath`, level[ref].V - (graded(ref, 'mu0') ?? bm.species[ref].mu0 ?? 0) / FARADAY);
    terminal = mat.species[ref] ? ref : linked[0];
    base = level[ref].V - electrode - offset;
  }
  const species = {};
  for (const [name, l] of Object.entries(level)) {
    if (!mat.species[name]) continue; // (a bath of its own may hold species the end lacks: no link for them)
    species[name] = l.V === undefined ? { type: 'equilibrium', mu: l.mu } : { type: 'equilibrium', offset: l.V - base };
  }
  const { bath: _, ...rest } = c;
  return { ...rest, terminal, phi: phiLaw === 'uncharged' ? 'neutral' : phiLaw, ...(phiLaw === 'pinned' && { zeroCharge: 'neutral' }), species };
}

// A Maxwell–Stefan bath's liquid (or gas): the material's closure kept by its composition, c and, where one
// species taking room is sealed (held back) or unlisted, that species at what fills the volume (a species of
// v̄ 0 the bath holds back isn't in it). Unchecked, a bath stated off its volume (water at 40000 mol/m³ of v̄
// 1.8e-5, Σ v̄c = 0.72) would hold another composition at the end, silently. In a strictly neutral liquid
// under a closure of volumes each level carries the closure's pressure, λ̂ = p̂ − c_T, at the ambient
// pressure p̂ = 1/v̄_S, the solvent S's pure liquid's (definition.js closure.ambient): μ_i = μ°_i +
// RT·(ln(c_i/c_ref) + v̄_i·(1/v̄_S − c_T)), so pure solvent reads its molar level, a level a hand writes at
// molar (λ̂ = 0) agrees in the dilute limit, a sealed region sits at it, and two baths of one liquid are at
// one pressure. (At p̂ = 0 every level would sit RT·v̄_i·c_T below a hand-written one, and pure water read
// e⁻¹; and c_T sums the bath's whole liquid, a sealed solvent included, not the listed species alone.) The
// solvent is the liquid's one neutral species taking room, or the one its closure names. { pressured,
// vbar(name), ambient, cT } or null where the closure is malformed (src's to refuse)
function bathVolume(bath, sealed, bm, bmName, byName, path) {
  const cl = bm.maxwellStefan.closure, names = Object.keys(bm.species);
  const vbar = (n) => (isObj(cl.volumes) ? cl.volumes[n] : typeof cl.total === 'number' && cl.total > 0 ? 1 / cl.total : undefined);
  if (!names.every((n) => typeof vbar(n) === 'number' && Number.isFinite(vbar(n)))) return null;
  const listed = Object.entries(bath.c).filter(([n, v]) => bm.species[n] && typeof v === 'number' && v > 0);
  const missing = names.filter((n) => vbar(n) !== 0 && bath.c[n] === undefined);
  const zOf = (n) => byName.get(n)?.z;
  let sum = 0, size = 0;
  for (const [n, v] of listed) { sum += vbar(n) * v; size += Math.abs(vbar(n) * v); }
  const fills = `'${bmName}''s volume (maxwellStefan.closure: Σ v̄_i c_i = 1${cl.total !== undefined ? `, Σ c_i = ${cl.total}` : ''})`;
  let fill = 0;
  need(missing.length <= 1, `${path}.bath: it leaves out ${missing.map((n) => `'${n}'`).join(', ')}, which take room in '${bmName}': a bath's liquid fills ${fills}, and with more than one of them left out its composition isn't known. List all but one`);
  if (missing.length === 1) {
    const n = missing[0];
    fill = (1 - sum) / vbar(n);
    need(fill > 0, `${path}.bath: with '${n}' ${sealed.includes(n) ? 'sealed' : 'left out'}, its liquid would be what fills ${fills}, but the species it lists already take ${sum.toPrecision(6)} of it: no '${n}' is left to fill it`);
  } else {
    // (the one to name: the named solvent, else the listed species taking the most room, a neutral one first)
    const most = listed.filter(([n]) => vbar(n) > 0).sort((a, b) => Number(zOf(b[0]) === 0) - Number(zOf(a[0]) === 0) || vbar(b[0]) * b[1] - vbar(a[0]) * a[1]);
    const k = typeof cl.solvent === 'string' && bath.c[cl.solvent] !== undefined ? cl.solvent : most[0]?.[0];
    const want = k === undefined ? NaN : (1 - (sum - vbar(k) * bath.c[k])) / vbar(k);
    need(Math.abs(sum - 1) <= 1e-9 * Math.max(size, 1), `${path}.bath.c: its composition doesn't fill ${fills}: it gives ${sum.toPrecision(10)}. A bath is a reservoir of that liquid, its levels the composition's, so the end would hold another (the closure taking what the levels give). ` +
      (want > 0 ? `'${k}' at ${want.toPrecision(10)} mol/m³ fills it` : `No concentration of ${k === undefined ? 'a species' : `'${k}'`} fills it: lower the others`) + (k !== undefined ? `, or seal '${k}' (sealed: ['${k}'], the bath's ${k} then what fills it)` : ''));
  }
  const pressured = bm.epsr === 0 && isObj(cl.volumes);
  if (!pressured) return { pressured, vbar, ambient: 0, cT: 0 };
  const neutral = names.filter((n) => zOf(n) === 0 && vbar(n) > 0);
  const solvent = typeof cl.solvent === 'string' ? cl.solvent : neutral.length === 1 ? neutral[0] : undefined;
  need(solvent !== undefined && vbar(solvent) > 0, `${path}.bath: '${bmName}' ${neutral.length ? `has several neutral species taking room (${neutral.map((n) => `'${n}'`).join(', ')})` : 'has no neutral species taking room'}, so its ambient pressure isn't known: a bath's levels are full potentials at the ambient pressure, its solvent's pure liquid's (p̂ = 1/v̄_solvent). ` +
    (neutral.length ? `Name the solvent: maxwellStefan.closure: { volumes, solvent: '${neutral[0]}' }` : 'Write the levels by hand (a contact holding each species at μ = μ° + RT·(ln(c/c_ref) − v̄·c_T) + v̄·p)'));
  let cT = fill;
  for (const [, v] of listed) cT += v;
  return { pressured, vbar, ambient: 1 / vbar(solvent), cT };
}

// the baths read as φ, the contacts' and the ports': exact only between ideal solutions of one material, so
// every bath of the device is read so, all in one material with no statistics model (or in two whose
// data are equal but for how fast things move: one zero of φ)
function phiReadBaths(def) {
  const baths = [];
  for (const s of ['left', 'right']) if (isObj(def.contacts?.[s]?.bath)) baths.push({ path: `contacts.${s}`, reference: def.contacts[s].bath.reference, material: def.contacts[s].bath.material ?? def.regions[s === 'left' ? 0 : def.regions.length - 1].material });
  if (isObj(def.ports)) {
    for (const [name, p] of Object.entries(def.ports)) {
      if (!isObj(p) || p.bath === undefined) continue;
      need(isObj(p.bath), `ports.${name}.bath must be { c: { species: mol/m³ }, reference } (the outside's composition, read by its reference)`);
      need(p.bath.reference !== undefined, `ports.${name}.bath.reference: give the bath's reference, a species ('Cl-') or a half-reaction (AgAgCl), or 'phi' where it is exact (every bath of the device read as its φ, in one material with no statistics model): the port's V is then that electrode's reading in the bath. 2.0 no longer reads a reference-less bath's V as its φ`);
      baths.push({ path: `ports.${name}`, reference: p.bath.reference, material: def.regions.find((g) => g?.name === p.region)?.material });
    }
  }
  const phi = baths.filter((b) => b.reference === 'phi');
  if (!phi.length) return;
  const levels = (name) => { const { data, ...m } = def.materials?.[name] ?? {}; return isObj(m.species) ? { ...m, species: Object.fromEntries(Object.entries(m.species).map(([n, v]) => [n, isObj(v) ? { ...v, D: 0 } : v])) } : name; };
  const named = new Set(phi.map((b) => b.material)), [first] = named, one = [...named].every((m) => m === first || sameValue(levels(m), levels(first)));
  const mats = one ? new Set([first]) : named, other = baths.find((b) => b.reference !== 'phi');
  if (other || mats.size > 1) need(false, `${phi[0].path}.bath.reference: a bath read as its φ ('phi') is a voltage only against another bath read as φ in the same material${mats.size > 1 ? ` (here ${[...mats].map((m) => `'${m}'`).join(' and ')})` : ` (${other.path}'s bath has a reference electrode)`}: give every bath reference: 'phi' in one material, or each a reference electrode (a species, AgAgCl)`);
  const [mat] = mats;
  need(!def.materials?.[mat]?.statistics?.length, `${phi[0].path}.bath.reference: 'phi' is exact only between ideal solutions, and '${mat}' has a statistics model: give each bath a reference electrode (a species, AgAgCl)`);
}

function contactOf(c, path, def, side, cautions) {
  need(isObj(c), `${path} must be an object (the kit's ohmic(), bath(), or { terminal, species, phi, V })`);
  capacitive1x(c, path);
  keysOf(c, path, CONTACT, {}, { zeroCharge: "in 2.0 a zero charge sits inside what it belongs to: capacitance: { C, zeroCharge }, or phi: { type: 'pinned', zeroCharge }", bulk: "a bath is bath: { c, reference } (the kit's bath(c, { reference, V }))" });
  for (const k of ['V', 'I', 'R']) {
    if (isWave(c[k])) need(false, `${path}.${k}: a waveform is a control in 2.0, not part of the device: pass it to advance(), e.g. dev.advance({ from, by: t, ${k}: { ${side}: triangle(…) } })`);
  }
  const phiType = typeof c.phi === 'string' ? c.phi : c.phi?.type;
  need(phiType !== 'neutral', `${path}.phi: 'neutral' became 'uncharged' in 2.0 (no displacement passes the contact; 'bulk' is the charge-neutral end)`);
  // (in the API's own words: the internal law's list says 'neutral' and 'capacitive')
  need(c.phi === undefined || ['bulk', 'uncharged', 'pinned'].includes(phiType), `${path}.phi: a contact's φ law is 'bulk' (the default: its end neutral), 'uncharged' (the material continuing past the contact), or a plate, phi: { type: 'pinned', zeroCharge } (a number, V, or 'neutral': aligned where the end is neutral at equilibrium); a capacitor is capacitance: { C, zeroCharge }. Got ${JSON.stringify(c.phi)}`);
  if (c.bath !== undefined) return bathContact(c, path, def, side, cautions);
  // (a plate says where it holds no charge: bare 'pinned' is refused here with the form, not later as
  // contacts.left.zeroCharge, a key 2.0 refuses)
  need(c.phi !== 'pinned', `${path}.phi: a plate says where it holds no charge, phi: { type: 'pinned', zeroCharge } (a number, V − φ at the edge, or 'neutral': aligned where the end is neutral at equilibrium)`);
  const out = capacitor(c, path, { zeroChargeNeeded: 'give capacitance: { C, zeroCharge } (V − φ at the edge where the plate holds no charge, V)' });
  if (out.phi === 'uncharged') out.phi = 'neutral';
  else if (out.phi?.type === 'uncharged') out.phi = { ...out.phi, type: 'neutral' };
  return out;
}

// A face's inner planes keyed by side: 'left' and 'right', or the side's region name (inner: { sol: … }, what
// a reader tries, as gating.inside and reaction labels name regions). Each region name is read as its side's,
// and the side's messages say it back as written (renamed, for respell); a key that names neither side, a
// side named twice, or a region named 'left' or 'right' on the other side (which then can't be read either
// way) is refused by name.
function innerSides(face, path, left, right) {
  if (!isObj(face.inner) || !left || !right) return { face, renamed: [] };
  const names = { left: left.name, right: right.name }, out = {}, renamed = [], from = {};
  for (const [k, v] of Object.entries(face.inner)) {
    const bySide = k === 'left' || k === 'right' ? k : null, byName = k === names.left ? 'left' : k === names.right ? 'right' : null;
    need(!(bySide && byName && bySide !== byName), `${path}.inner.${k}: '${k}' is a side and also the region on the ${byName} ('${names[byName]}'), so it can't be read; rename the region`);
    const side = bySide ?? byName;
    need(side !== null, `${path}.inner.${k}: an inner plane is keyed by its side, '${names.left}' or 'left' (the region on the left), '${names.right}' or 'right'`);
    need(from[side] === undefined, `${path}.inner: names the ${side} side twice, as '${from[side]}' and '${k}'`);
    from[side] = k;
    out[side] = v;
    if (k !== side) renamed.push({ at: `${path}.inner.${side}`, as: `${path}.inner.${k}` });
  }
  return { face: { ...face, inner: out }, renamed };
}

function faceOf(face0, path, def, f, left, right, renamed = []) {
  need(isObj(face0), `${path} must be an object (a face: {} for one material, or its capacitance, alignment, links, reactions, gates)`);
  const metal = [left, right].some((r) => r && def.materials?.[r.material]?.conductor !== undefined);
  // (a metal's face takes no alignment, and a dipole of 0 is none)
  const { dipole, ...bare } = face0;
  const { face, renamed: mine } = innerSides(metal && dipole === 0 ? bare : face0, path, left, right);
  for (const r of mine) renamed.push(r);
  capacitive1x(face, path);
  keysOf(face, path, FACE, {}, { zeroCharge: 'in 2.0 a zero charge sits inside what it belongs to: capacitance: { C, zeroCharge }' });
  const { face: g, info } = left && right ? gating(face, path, def, f, left, right) : { face, info: null };
  // a Donnan face (no charge on it, a free jump): 'uncharged', as at a contact (1.x's 'neutral')
  const phiType = typeof face.phi === 'string' ? face.phi : face.phi?.type;
  need(phiType !== 'neutral', metal
    ? `${path}.phi: 'neutral' became 'uncharged' in 2.0 (beside a metal, 1.x's bare face: no double layer, no charge on it and no displacement through it, its reactions carrying the whole current)`
    : `${path}.phi: 'neutral' became 'uncharged' in 2.0 (a Donnan face: no charge on it and no displacement through it, φ jumping freely; between two strictly neutral (ε = 0) sides it is the default)`);
  // (a face's pinned φ is its alignment, the string: { type: 'pinned' } would ask for a zeroCharge and then
  // refuse it)
  need(!(isObj(face.phi) && face.phi.type === 'pinned'), `${path}.phi: a face's pinned φ is phi: 'pinned' (the default between two materials with φ), its drop the face's dipole or step; a zero charge is a contact's plate or a capacitor's`);
  // (a capacitor between two materials with φ holds no charge where its drop is the face's dipole: the
  // displacement through it is −C·(Δφ − dipole). zeroCharge there is refused saying so, with the fix, not as
  // "not taken here in 2.0", which reads as planned)
  need(metal || !isObj(face.capacitance) || face.capacitance.zeroCharge === undefined, `${path}.capacitance.zeroCharge: a zero charge is a conductor's (V − φ at its edge where it holds none), and neither side here is one. Between two materials with φ the displacement through a capacitor is −C·(Δφ − dipole), Δφ its drop right minus left, so it holds no charge where Δφ is the face's dipole: leave zeroCharge out, and give dipole (V) for a zero charge at another drop`);
  const out = capacitor(g, path, { zeroChargeNeeded: metal && 'beside a metal give capacitance: { C, zeroCharge }, its zero charge an electrode potential against a named couple, { E, vs: { equation, at } }, or a number (V − φ at the edge, the model\'s own gauge)' });
  if (out.phi === 'uncharged') out.phi = 'neutral';
  else if (out.phi?.type === 'uncharged') out.phi = { ...out.phi, type: 'neutral' };
  return { face: out, info };
}

// 0 of an ion or a molecule in a bath or a c0 ("pure water: 0 salt", "clean dialysate: 0 urea") is a trace, since a level has no end at 0: TRACE
// of the most there is of that same one anywhere in the device, so that it's small beside any amount written, whichever side that is on; of one
// there is none of at all, the same everywhere, TRACE of the most of any ion, so that none of it diffuses. A c0's is by the c0s where they say, so
// that a bath's slider doesn't move what a region seals. What a bath seals it leaves out. Electrons and holes are left to be refused (their trace
// is n_i²/p, not a share), and a mixture that fills its volume. (The definition keeps the 0 as written.)
const TRACE = 1e-6;
// (a note, but said aloud where a voltage is likely read by it: the bath's reference, a bath of nothing else, an ion a membrane's or a port's link passes,
// an ion an electrode's reaction takes or makes: in a bath, or at the start where no bath has it)
const note = (where, what, names, t, aloud) => ({ code: 'definition.trace', ...(!aloud && { note: true }), where, species: names, concentration: t, message: `A trace of ${names.join(' and ')}, ${fig(t, 2)} mol/m³, stands for none in ${what}. A voltage set by how little is there depends on that choice.`, fix: `Give ${where}.${names[0]} the trace you mean.`, detail: `${where}: 0 is taken as ${TRACE} of the most of it anywhere in the device, or, where there is none, of the most of any ion: at 0 a species' level is −∞` });
function traced(def, notes) {
  const z = new Map((Array.isArray(def.species) ? def.species : []).map((s) => [s?.name, s?.z])), larger = (a, b) => (b > a ? b : a), most = (v) => (typeof v === 'number' ? v : isTable(v) && Array.isArray(v.values) ? v.values.reduce(larger, 0) : 0);
  const starts = (Array.isArray(def.regions) ? def.regions : []).map((r) => r?.c0).filter(isObj), baths = [def.contacts, def.ports].flatMap((o) => (isObj(o) ? Object.values(o) : [])).map((c) => c?.bath?.c).filter(isObj);
  const top = (places, want) => places.flatMap((p) => Object.keys(p).filter(want).map((n) => most(p[n]))).reduce(larger, 0), ion = (n) => Boolean(z.get(n)) && !CARRIERS[n], any = () => true;
  const sizeOf = (n, start) => (start ? top(starts, (k) => k === n) || top(baths, (k) => k === n) : top([...starts, ...baths], (k) => k === n))
    || (ion(n) ? top(starts, ion) || top(baths, ion) : 0) || top(starts, any) || top(baths, any);
  const linked = [...Object.values(isObj(def.interfaces) ? def.interfaces : {}), ...Object.values(isObj(def.ports) ? def.ports : {})].flatMap((f) => Object.entries(isObj(f?.species) ? f.species : {})).filter(([, l]) => l !== 'blocked' && l?.type !== 'blocked').map(([n]) => n);
  const reacting = new Set([def.interfaces, def.ports, def.contacts].flatMap((o) => (isObj(o) ? Object.values(o) : [])).flatMap((f) => (Array.isArray(f?.reactions) ? f.reactions : []))
    .flatMap((rx) => { try { return isObj(rx) ? stoichiometry(rx, 'reaction').map((t) => t.name) : []; } catch { return []; } }));
  const bathHas = (n) => baths.some((c) => n in c);
  const fill = (c, where, what, sealed = [], reference = null) => {
    if (!isObj(c)) return c;
    const has0 = (v) => v === 0 || (isTable(v) && Array.isArray(v.values) && v.values.includes(0)), back = (n) => Array.isArray(sealed) && sealed.includes(n);
    const zero = Object.keys(c).filter((n) => !CARRIERS[n] && z.has(n) && has0(c[n])), start = !where.includes('.bath.');
    const of = new Map(zero.filter((n) => !back(n)).map((n) => [n, TRACE * sizeOf(n, start)]).filter(([, t]) => t > 0)), dropped = zero.filter((n) => back(n) && c[n] === 0);
    if (!of.size && !dropped.length) return c;
    changed = true;
    const out = { ...c };
    for (const n of dropped) delete out[n];
    // (each with its counter-ions' share, at each knot: on the most abundant ion there, taken from one of its own sign)
    const knots = Object.values(c).filter(isTable).map((v) => v.x), xs = knots.length && knots.every((x) => deepSame(x, knots[0])) ? knots[0] : null;
    const at = (v, k) => (isTable(v) ? v.values[k] : v), whole = xs || !knots.length, count = xs ? xs.length : 1;
    const rows = whole ? Array.from({ length: count }, (_, k) => {
      const row = Object.fromEntries(Object.keys(out).map((n) => [n, at(out[n], k)])); let net = 0;
      for (const [n, t] of of) if (row[n] === 0) { row[n] = t; net += (z.get(n) ?? 0) * t; }
      const ions = Object.keys(row).filter((n) => ion(n) && row[n] > 0).sort((a, b) => row[b] - row[a] || (a < b ? -1 : 1)), first = ions[0];
      const on = net && first && z.get(first) * net > 0 && Math.abs(net / z.get(first)) > 1e-2 * row[first] ? ions.find((n) => z.get(n) * net < 0) : first;
      if (net && on) row[on] -= net / z.get(on);
      return row;
    }) : null;
    for (const n of Object.keys(out)) {
      if (!rows) { if (of.has(n)) out[n] = isTable(c[n]) ? { ...c[n], values: c[n].values.map((v) => v || of.get(n)) } : of.get(n); continue; }
      const values = rows.map((row) => row[n]);
      if (isTable(out[n])) out[n] = { ...out[n], values }; else if (values.some((v) => v !== out[n])) out[n] = values.every((v) => v === values[0]) ? values[0] : { x: xs, values };
    }
    const bare = !start && !Object.keys(c).some((n) => ion(n) && most(c[n]) > 0);
    const by = new Map(); for (const n of of.keys()) { const t = c[n] === 0 && typeof out[n] === 'number' ? out[n] : of.get(n); by.set(t, [...(by.get(t) ?? []), n]); }
    for (const [t, names] of by) notes.push(note(where, what, names, t, names.some((n) => ion(n) && (n === reference || bare || (!start && linked.includes(n)) || (reacting.has(n) && (!start || !bathHas(n)))))));
    return out;
  };
  let changed = false;
  const filled = (name) => def.materials?.[name]?.maxwellStefan !== undefined;
  const bathed = (c, path, material) => (isObj(c) && isObj(c.bath) && !filled(material) ? { ...c, bath: { ...c.bath, c: fill(c.bath.c, `${path}.bath.c`, `the bath at '${path.split('.').at(-1)}'`, c.bath.sealed, isObj(c.bath.reference) ? c.bath.reference.ion : c.bath.reference) } } : c);
  const out = { ...def };
  if (Array.isArray(def.regions)) out.regions = def.regions.map((r, k) => (isObj(r) && isObj(r.c0) && !filled(r.material) ? { ...r, c0: fill(r.c0, `regions[${k}].c0`, `region '${r.name}' at the start`) } : r));
  if (isObj(def.contacts)) out.contacts = Object.fromEntries(Object.entries(def.contacts).map(([side, c]) => [side, bathed(c, `contacts.${side}`, def.regions?.at?.(side === 'left' ? 0 : -1)?.material)]));
  if (isObj(def.ports)) out.ports = Object.fromEntries(Object.entries(def.ports).map(([name, p]) => [name, bathed(p, `ports.${name}`, def.regions?.find?.((r) => r?.name === p?.region)?.material)]));
  return changed ? out : def;
}
export function translate(input) {
  need(isObj(input), 'a device definition is a plain object ({ T, species, materials, regions, contacts, … })');
  plainData(input, '');
  keysOf(input, 'the definition', TOP, TOP_RENAMES);
  if (input.version !== undefined) {
    need(input.version !== 1, 'version: 1 is driftlet 1.x\'s; this is driftlet 2, and a 1.x definition is migrated by the table in docs/migration.md (each retired spelling also names its 2.0 form when compile meets it)');
    need(input.version === 2, `version: 2 (this is driftlet 2) or none, got ${shown(input.version)}`);
  }
  need(typeof input.T === 'number' && input.T > 0 && Number.isFinite(input.T), 'T: give the device\'s temperature in K (2.0 has no default: 298.15 K beside 300 K semiconductor data was a silent 0.6% in kT)');
  const merged = mergeLibrary(input), traces = [], def = traced(merged, traces);
  const { version, ...out } = def;
  need(Array.isArray(def.regions) && def.regions.length > 0, 'regions must be a non-empty array, left to right: [{ name, material, length }, …]');
  const names = new Set(), graded = [];
  out.regions = def.regions.map((r, k) => {
    const path = `regions[${k}]`;
    need(isObj(r), `${path} must be an object, { name, material, length, … }`);
    need(typeof r.name === 'string' && r.name.trim().length > 0, `${path}.name: give each region a name (faces, ports, edits and readouts are keyed by it)`);
    need(!/[|/]/.test(r.name), `${path}.name ${shown(r.name)} holds '${/[|]/.test(r.name) ? '|' : '/'}', which separates ${/[|]/.test(r.name) ? "a face's two regions ('A|B')" : "an edit path's names ('regions/n/length')"}: rename it`);
    need(!names.has(r.name), `${path}.name: '${r.name}' names two regions (each region's name is its own)`);
    names.add(r.name);
    keysOf(r, path, REGION, REGION_RENAMES);
    const { donors, acceptors, grade, ...rest } = r;
    if (donors !== undefined || acceptors !== undefined) {
      need(r.fixedCharge === undefined, `${path}: give donors/acceptors (mol/m³) or fixedCharge (C/m³), not both`);
      // (each a number or a profile { x, values } in device x, as the kit's tabulate() makes: an implant's.
      // Two tables meet on the union of their knots, where each is linear, so N_D − N_A is exact there)
      for (const [key, v] of [['donors', donors], ['acceptors', acceptors]]) {
        if (isTable(v)) checkTable(v, `${path}.${key}`, 'concentrations ≥ 0 (mol/m³)', (y) => y >= 0);
        else need(v === undefined || (typeof v === 'number' && v >= 0 && Number.isFinite(v)), `${path}.${key} must be a concentration ≥ 0 (mol/m³; units.perCm3(1e17) for 1e17 cm⁻³) or a profile { x, values } in device x (the kit's tabulate(f, { x0, x1, n })), got ${shown(v)}`);
      }
      if (isTable(donors) || isTable(acceptors)) {
        const xs = [...new Set([...(isTable(donors) ? donors.x : []), ...(isTable(acceptors) ? acceptors.x : [])])].sort((a, b) => a - b);
        rest.fixedCharge = { x: xs, values: xs.map((x) => FARADAY * (valueAt(donors, x) - valueAt(acceptors, x))) };
      } else rest.fixedCharge = FARADAY * ((donors ?? 0) - (acceptors ?? 0));
    }
    if (grade !== undefined) {
      need(isObj(grade), `${path}.grade must be { species: { name: { mu0, cRef, D } }, epsr } (each a number, or a profile { x, values } in device x)`);
      const stray = Object.keys(grade).filter((x) => x !== 'species' && x !== 'epsr');
      need(!stray.length, `${path}.grade.${stray[0]}: grade's species moved under grade.species in 2.0 (grade: { species: { '${stray[0]}': { mu0, cRef, D } }, epsr })`);
      need(grade.species === undefined || isObj(grade.species), `${path}.grade.species must map species names to { mu0, cRef, D }`);
      rest.grade = { ...(grade.species ?? {}), ...(grade.epsr !== undefined && { epsr: grade.epsr }) };
      for (const name of Object.keys(grade.species ?? {})) graded.push({ at: `${path}.grade.${name}`, as: `${path}.grade.species.${name}` });
    }
    // (a strictly neutral region written whole, which a cold advance starts from node by node)
    const mat = def.materials?.[r.material];
    if (mat?.epsr === 0 && isObj(mat.species) && isObj(r.c0) && !isTable(rest.fixedCharge)) {
      const zOf = (/** @type {string} */ n) => (mat.species[n] ? def.species?.find((s) => s.name === n)?.z : undefined);
      if (Object.keys(mat.species).every((n) => !zOf(n) || r.c0[n] !== undefined)) rest.c0 = balanced(r.c0, zOf, (rest.fixedCharge ?? 0) / FARADAY);
    }
    return rest;
  });
  const gatingOut = {}, innerNames = [];
  if (def.interfaces !== undefined) {
    const faces = def.interfaces;
    if (Array.isArray(faces)) {
      out.interfaces = faces.map((fdef, f) => {
        const { face, info } = faceOf(fdef, `interfaces[${f}]`, def, f, def.regions[f], def.regions[f + 1], innerNames);
        if (info) gatingOut[`${def.regions[f].name}|${def.regions[f + 1].name}`] = info;
        return face;
      });
    } else {
      need(isObj(faces), "interfaces must be an object keyed 'A|B' by the regions on each face's two sides (or an array, one per face in order)");
      out.interfaces = {};
      for (const [key, fdef] of Object.entries(faces)) {
        const [a, b] = key.split('|').map((x) => x.trim());
        const f = def.regions.findIndex((r, k) => r.name === a && def.regions[k + 1]?.name === b);
        if (f < 0) {
          const faces = def.regions.slice(1).map((r, k) => `${def.regions[k].name}|${r.name}`);
          need(!faces.includes(`${b}|${a}`), `interfaces[${shown(key)}]: names the face '${b}|${a}' in the wrong order: a face is named left to right, '${b}|${a}'`);
          need(false, `interfaces[${shown(key)}]: names no face: ${faces.length ? `the faces are ${faces.map((x) => `'${x}'`).join(', ')} (each 'A|B' by the regions on its two sides, left to right)` : `a device of one region has no faces (a face is between two regions, 'A|B')`}`);
        }
        const { face, info } = faceOf(fdef, `interfaces[${shown(key)}]`, def, f, f >= 0 ? def.regions[f] : null, f >= 0 ? def.regions[f + 1] : null, innerNames);
        if (info) gatingOut[`${a}|${b}`] = info;
        out.interfaces[key] = face;
      }
    }
  }
  need(def.contacts === undefined || isObj(def.contacts), "contacts must be { left, right } (the kit's ohmic(), bath(), …)");
  const cautions = []; // (what the baths' references read)
  phiReadBaths(def);
  if (def.contacts) {
    keysOf(def.contacts, 'contacts', ['left', 'right']);
    out.contacts = {};
    for (const side of ['left', 'right']) if (def.contacts[side] !== undefined) out.contacts[side] = contactOf(def.contacts[side], `contacts.${side}`, def, side, cautions);
  }
  if (def.ports !== undefined) {
    need(!Array.isArray(def.ports), "ports: in 2.0 ports are an object keyed by name, like contacts ({ base: { region, window, … } }); 1.x's array of { name, … } became that");
    need(isObj(def.ports), 'ports must be an object keyed by name');
    out.ports = Object.entries(def.ports).map(([name, p]) => {
      const path = `ports.${name}`;
      need(isObj(p), `${path} must be an object, { region, window: [x0, x1], terminal, … }`);
      need(p.from === undefined && p.to === undefined, `${path}.${p.from !== undefined ? 'from' : 'to'}: a port's window is window: [x0, x1] in device x in 2.0 (1.x's from/to were metres from its region's left end)`);
      need(p.name === undefined, `${path}.name: a port's name is its key in ports`);
      keysOf(p, path, PORT);
      for (const k of ['V', 'I', 'R']) if (isWave(p[k])) need(false, `${path}.${k}: a waveform is a control in 2.0, not part of the device: pass it to advance(), e.g. dev.advance({ from, by: t, ${k}: { ${name}: pulse(…) } })`);
      const { window, ...rest } = p;
      const r = def.regions.findIndex((g) => g.name === p.region);
      need(r >= 0, `${path}.region: no region ${shown(p.region)} (the regions are ${def.regions.map((g) => `'${g.name}'`).join(', ')})`);
      // (a port's bath is ideal: definition.js reads it, and refuses what it can't)
      if (p.bath?.offset === undefined && p.bath?.c?.['H+'] > 0) sheCaution(cautions, p.bath, `${path}.bath`, ((GAS_CONSTANT * def.T) / FARADAY) * Math.log(p.bath.c['H+'] / (def.materials?.[def.regions[r].material]?.species?.['H+']?.cRef ?? def.species?.find((s) => s.name === 'H+')?.cRef)));
      if (window === undefined) return { name, ...rest };
      need(Array.isArray(window) && window.length === 2 && window.every((x) => typeof x === 'number' && Number.isFinite(x)), `${path}.window must be [x0, x1], metres in device x`);
      const x0 = def.regions.slice(0, r).reduce((s, g) => s + g.length, 0);
      return { name, ...rest, from: window[0] - x0, to: window[1] - x0 };
    });
  }
  if (def.light !== undefined) {
    need(!Array.isArray(def.light), 'light: in 2.0 light sources are an object keyed by name, like ports ({ sun: { material, flux, alpha } })');
    need(isObj(def.light), 'light must be an object keyed by name');
    out.light = Object.entries(def.light).map(([name, l]) => {
      need(isObj(l), `light.${name} must be an object, { material, … }`);
      need(l.name === undefined, `light.${name}.name: a source's name is its key in light`);
      return { name, ...l };
    });
  }
  return { def1: out, merged, gating: gatingOut, ports: (out.ports ?? []).map((p) => p.name), light: (out.light ?? []).map((l) => l.name), capacitors: capacitorPaths(def), inner: [...graded, ...innerNames], warnings: [...traces, ...profileWarnings(def), ...(hydrogenOnly(def) ? [] : cautions)] };
}

// the paths whose capacitance src reads as phi.C and zeroCharge (for respell)
function capacitorPaths(def) {
  const out = [];
  for (const side of ['left', 'right']) if (def.contacts?.[side]?.capacitance) out.push(`contacts.${side}`);
  if (isObj(def.interfaces)) for (const [k, f] of Object.entries(def.interfaces)) if (f?.capacitance) out.push(`interfaces[${shown(k)}]`, `interfaces[${shown(k.split('|').map((x) => x.trim()).join('|'))}]`);
  if (Array.isArray(def.interfaces)) def.interfaces.forEach((f, k) => { if (f?.capacitance) out.push(`interfaces[${k}]`); });
  return out;
}

const escape = (s) => s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
// (a path's segment ends where a name can't go on: 'grade.Li' isn't the start of 'grade.Li+')
const END = '(?![\\w+-])';
// src's spelling and call hints in a message, in the public API's
export function respell(text, meta) {
  if (typeof text !== 'string') return text;
  let out = text;
  if (meta) {
    meta.ports.forEach((name, k) => { out = out.replace(new RegExp(`\\bports\\[${k}\\]`, 'g'), () => `ports.${name}`); });
    meta.light.forEach((name, k) => { out = out.replace(new RegExp(`\\blight\\[${k}\\]`, 'g'), () => `light.${name}`); });
    for (const { at, as } of meta.inner ?? []) out = out.replace(new RegExp(`${escape(at)}${END}`, 'g'), () => as);
    for (const p of meta.capacitors) {
      out = out.replace(new RegExp(`${escape(p)}\\.phi\\.C\\b`, 'g'), () => `${p}.capacitance.C`).replace(new RegExp(`${escape(p)}\\.zeroCharge\\b`, 'g'), () => `${p}.capacitance.zeroCharge`);
    }
  }
  return out
    // (a pinned plate's neutral alignment, before 'neutral' alone is read as 1.x's φ law)
    .replace(/phi: \{ type: 'pinned' \} with zeroCharge 'neutral'/g, "phi: { type: 'pinned', zeroCharge: 'neutral' }")
    .replace(/\b(contacts\.(?:left|right))\.zeroCharge: 'neutral'/g, "$1.phi.zeroCharge: 'neutral'")
    .replace(/zeroCharge 'neutral'/g, "zeroCharge: 'neutral'")
    .replace(/\{ phi: \{ type: 'capacitive', C \}, diffuse: \{ epsr \} \}/g, '{ capacitance: { C, zeroCharge }, diffuse: { epsr } }')
    .replace(/(give (?:it|the face) )?\{ type: 'capacitive', C \} with zeroCharge/g, '$1capacitance: { C, zeroCharge }')
    .replace(/phi: \{ type: 'capacitive', C \}/g, 'capacitance: { C }')
    .replace(/phi: \{ type: 'pinned' \} with zeroCharge/g, "phi: { type: 'pinned', zeroCharge }")
    .replace(/'neutral'(?= or none| \(| φ law|, capacitive)/g, "'uncharged'")
    .replace(/phi: 'neutral'/g, "phi: 'uncharged'")
    .replace(/\bsolve\(model, null\) at the drive and advance from its state/g, 'dev.solve({ V: … }) at the drive and advance from its result')
    .replace(/\bsolve\(model, null\)/g, 'dev.solve()')
    .replace(/\bsolve\(model, state, \{ ([^}]*) \}\)/g, 'dev.solve({ from, $1 })')
    .replace(/\bcarry\(model, state, \{ from: itsModel \}\)/g, 'dev.carry(state) on a device made from its own by regrid or edit')
    .replace(/\bcarry\(model, state\)/g, 'dev.carry(state)')
    .replace(/\bregrid\(model, grid\)/g, 'dev.regrid(grid)')
    .replace(/compile the edited definition and solve it from null/g, 'compile the edited definition and solve it cold (compile(def).solve())')
    .replace(/compile the new device and solve it cold/g, 'compile(def) and solve it cold (dev.solve())')
    .replace(/\bsolve\(\) at the drive/g, 'dev.solve() at the drive');
}

// --- edits and regrids, on a definition
const GRID_KEYS = ['hmin', 'hmax', 'ratio', 'minCells', 'hLeft', 'hRight'];
// each level's keys, for test/types.test.js, which holds the definition's types to them (internal)
export const DEFINITION_KEYS = { definition: TOP, region: REGION, interface: FACE, contact: CONTACT, port: PORT, bath: BATH, grid: GRID_KEYS };
const copy = (v) => (ArrayBuffer.isView(v) ? v.slice() : Array.isArray(v) ? v.map(copy) : isObj(v) ? Object.fromEntries(Object.entries(v).map(([k, x]) => [k, copy(x)])) : v);
export { copy as copyPlain };

export function regridDefinition(def, grid) {
  const at = 'regrid';
  if (!isObj(grid)) throw new DefinitionError(`${at}: the grid is an object of grid options ({ hmin, hmax, ratio, minCells, hLeft, hRight }, and regions: { name: options })`);
  const out = copy(def), { regions, ...top } = grid;
  for (const k of Object.keys(top)) need(GRID_KEYS.includes(k), `${at}: ${JSON.stringify(k)} is no grid option (${GRID_KEYS.join(', ')}, and regions by name)${['V', 'I', 'R', 'light'].includes(k) ? ': a drive is a control of the call (dev.solve({ from, V: { right: 0.4 } }))' : ['length', 'epsr', 'c0'].includes(k) ? ': that is a hardware edit, dev.edit(patch)' : ''}`);
  if (Object.keys(top).length) {
    out.grid = top;
    for (const reg of out.regions) if (isObj(reg)) delete reg.grid;
  }
  if (regions !== undefined) {
    need(isObj(regions), `${at}: regions is an object, { name: grid options }`);
    for (const [name, g] of Object.entries(regions)) {
      const reg = out.regions.find((x) => x?.name === name);
      need(reg, `${at}: regions.${name}: no region named ${JSON.stringify(name)} (the regions are ${out.regions.map((x) => JSON.stringify(x?.name)).join(', ')})`);
      need(isObj(g), `${at}: regions.${name} is an object of grid options`);
      for (const k of Object.keys(g)) need(GRID_KEYS.includes(k), `${at}: regions.${name}.${k} is no grid option (${GRID_KEYS.join(', ')})`);
      reg.grid = g;
    }
  }
  return out;
}

const deepSame = (a, b) => JSON.stringify(a) === JSON.stringify(b);
// A container keyed by names (contacts by side, faces by 'A|B', ports, materials and light by name, regions
// and species by name), replaced whole by its one-segment path: the names it had that the new value drops,
// unless the patch drops each by name ('contacts/right': undefined). A path replaces whole, so a nested
// patch, { contacts: { left: ohmic(…) } }, would drop the right contact and solve a dead terminal at 0 A/m²:
// refused, naming it
const CONTAINERS = ['contacts', 'interfaces', 'ports', 'materials', 'light', 'regions', 'species'];
const namesIn = (v) => (Array.isArray(v) ? v.map((x) => x?.name).filter((n) => typeof n === 'string') : isObj(v) ? Object.keys(v).filter((k) => v[k] !== undefined) : []);
function droppedNames(def, patch) {
  for (const [path, value] of Object.entries(patch)) {
    if (!CONTAINERS.includes(path) || value === undefined) continue;
    const norm = (n) => (path === 'interfaces' ? n.split('|').map((y) => y.trim()).join('|') : n);
    const now = new Set(namesIn(value).map(norm)), said = new Set(Object.keys(patch).filter((p) => p.startsWith(`${path}/`) && p.split('/').length === 2 && patch[p] === undefined).map((p) => norm(p.split('/')[1])));
    const lost = namesIn(def[path]).map(norm).filter((n) => !now.has(n) && !said.has(n));
    if (!lost.length) continue;
    const kept = namesIn(value).map(norm).filter((n) => namesIn(def[path]).map(norm).includes(n));
    need(false, `edit: '${path}': replaces ${path} whole (each value replaces what is there, D8), and drops ${lost.map((n) => `'${n}'`).join(', ')}, which it had: to change ${kept.length ? kept.map((n) => `'${n}'`).join(', ') : 'part of it'} alone, write ${kept.length ? kept.map((n) => `'${path}/${n}'`).join(', ') : `'${path}/<name>'`} as the path; to drop ${lost.length > 1 ? 'them' : 'it'} too, say so: ${lost.map((n) => `'${path}/${n}': undefined`).join(', ')}`);
  }
}
// The regions whose written c0 two definitions of one lineage give differently: where a cold start begins, which a carried state doesn't read (carry.js)
export const restarted = (was, now) => (was === now ? [] : (now.regions ?? []).filter((reg) => { const old = was.regions?.find((q) => q.name === reg.name); return old && !deepSame(old.c0, reg.c0); }).map((reg) => reg.name));
export function editDefinition(def, patch) {
  need(isObj(patch), "edit: the patch is an object of '/'-paths by name, each value replacing what is there whole ({ 'regions/n/length': 2e-6, 'contacts/left': bath(…) })");
  droppedNames(def, patch);
  const out = copy(def);
  for (const [path, value] of Object.entries(patch)) {
    const at = `edit: '${path}'`, segs = path.split('/');
    need(segs.every((s) => s.length > 0), `${at}: a path is names separated by '/', none empty (a dot is part of a name: 'materials/Al0.3Ga0.7As/epsr')`);
    plainData(value, path);
    need(segs[0] !== 'grid' && !(segs[0] === 'regions' && segs[2] === 'grid'), `${at}: that is a regrid, which keeps every physical quantity: dev.regrid(grid)`);
    need(!((segs[0] === 'contacts' || segs[0] === 'ports') && segs.length === 3 && ['V', 'I', 'R'].includes(segs[2])), `${at}: a terminal's drive is a control of the call (dev.solve({ from, ${segs[2]}: { ${segs[1]}: … } })), not hardware`);
    need(segs[0] !== 'library', `${at}: the library is merged into species and materials: edit those ('materials/Si/epsr', or a piece's material whole, 'materials/Si': semiconductor('Si', { T: 350 }).materials.Si)`);
    if (segs[0] === 'interfaces' && segs.length > 1 && out.interfaces === undefined) out.interfaces = {};
    let container = out;
    for (let k = 0; k < segs.length; k++) {
      const seg = segs[k], last = k === segs.length - 1, where = segs.slice(0, k).join('/');
      let key;
      if (k === 1 && segs[0] === 'interfaces') {
        // (a face by 'A|B', in an object or the positional array; one its definition left out is {})
        const faces = out.regions.slice(1).map((r, j) => `${out.regions[j].name}|${r.name}`), f = faces.indexOf(seg);
        need(f >= 0, `${at}: no face '${seg}' (the faces are ${faces.map((x) => `'${x}'`).join(', ') || 'none'})`);
        key = Array.isArray(container) ? f : Object.keys(container).find((x) => x.split('|').map((y) => y.trim()).join('|') === seg) ?? seg;
        if (!last && container[key] === undefined) container[key] = {};
      } else if (Array.isArray(container)) {
        let i = container.findIndex((x) => x?.name === seg);
        if (i < 0 && /^\d+$/.test(seg) && +seg < container.length && container[+seg]?.name === undefined) i = +seg;
        need(i >= 0, `${at}: no ${where || 'element'} named ${JSON.stringify(seg)} (${container.map((x, j) => JSON.stringify(x?.name ?? j)).join(', ') || 'none'})`);
        key = i;
      } else {
        key = seg;
        // (a drop of what isn't there is a no-op: { contacts: { left }, 'contacts/right': undefined }, the
        // drop said out loud beside the container that already lacks it)
        need(container[key] !== undefined || last, `${at}: ${segs.slice(0, k + 1).join('/')} is not there (an element is added by replacing what holds it whole)`);
      }
      if (last) {
        if (value === undefined) { if (Array.isArray(container)) container.splice(key, 1); else delete container[key]; } else container[key] = copy(value);
      } else {
        container = container[key];
        need(container !== null && typeof container === 'object', `${at}: ${segs.slice(0, k + 1).join('/')} is not an object (${JSON.stringify(container)})`);
      }
    }
  }
  // (a library material's number given by an edit is the page's from then on, whatever it equals)
  for (const path of Object.keys(patch)) {
    const [head, name, ...rest] = path.split('/'), m = head === 'materials' && rest.length && !STAMPS.includes(rest[0]) && patch[path] !== undefined ? out.materials?.[name] : null;
    if (m && ofKit(m)) out.materials[name] = withOwn(m, [rest.join('/')]);
  }
  return out.T === def.T ? out : toDeviceT(out, (m) => Math.abs(m.T - def.T) <= 0.01);
}
