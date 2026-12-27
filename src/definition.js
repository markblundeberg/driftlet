// The 1.x definition shape, read for the 2.0 slice. normalize(def) validates a plain 1.x device
// definition (docs/definition.md) and returns its normalised form, or throws a SliceError whose
// message starts with the path of the offending field. A field 1.x has but this slice doesn't
// is refused by name ("not in the 2.0 slice"), never ignored: a field dropped in silence would
// compile a different device than the one written.
//
// The subset: species with z (and cRef); materials with a finite ε ≥ 0 (ε = 0: strictly neutral,
// each node's charge zero, beside a Donnan face, a capacitive face with a diffuse layer, a
// conductor's face with one, or a 'bulk' contact only; φ-free where its species are all neutral), statistics (ideal,
// fermi-dirac, lattice, redlich-kister, debye-huckel: statisticsOf), and
// per species D, mu0, cRef, or a conductor ({ conductor: { species, conductivity } }: one carrier,
// ohmic, no ε, μ° or cRef, φ undefined inside; its regions one cell, with no c0, fixed charge or
// grid; its contact holds its carrier, with no φ law, 1.x's phi: 'bulk' accepted); regions with a material, length, numeric fixedCharge (C/m³), numeric
// c0 (mol/m³) and grid options; faces between regions (interfaces: an array by position, or an
// object keyed 'A|B' by the two regions' names, read left to right; each face's normalised name
// is that key) with the default links ('equilibrium' or
// 'blocked' per species, or a conductance { G } or an ungated permeability { P }, as a membrane's;
// φ 'pinned' with a dipole or step), or a Donnan face (phi: 'neutral' or planes: [], k = 0: no
// charge, φ free across it, the same links; the default between two strictly neutral sides and
// beside a φ-free one: donnanFace), or capacitive between two regions of
// ε > 0, or with a diffuse layer ({ diffuse: { epsr } }) on each strictly neutral side (a membrane:
// { phi: { type: 'capacitive', C } }, its links 'equilibrium', 'blocked',
// conductances { G } or GHK permeabilities { P }, each optionally gated by the face's gates,
// 1.x's NeuroML rates reading the gap's drop); a pinned or capacitive face's reactions (ion
// transfer, a pump, exciton splitting: Butler–Volmer, or interface SRH at a pinned face), each
// participant on its side, labelled 'Li+(left)' where it's on both (nonConductorReactions);
// contacts, each species 'equilibrium', 'blocked'
// or passed at a rate (conductance, exchange, velocity: rateLink), φ 'bulk', 'neutral', 'pinned' or
// capacitive (with zeroCharge; a pinned one's may be 'neutral', the end's neutral alignment at the
// common zero-drive reference, including port levels there: neutralPlan, alignment.js), each driven at a
// constant voltage V, by a constant current I (A/m², into the device) or by a source V behind a
// series resistance R (Ω·m²), at most one by a current; bulk reactions among the species:
// reversible mass action of any stoichiometry (kf per material; radiative recombination is
// 'e- + h+ = 0' so), or on 'e- + h+ = 0' SRH (srh: { tauN, tauP, n1 }, n1 by default the node's n_i) or
// Auger (auger: { Cn, Cp }) per material, each 1.x's (under a statistics model, the prefactor in
// concentrations, features.js kinetics); in mass action, at a face or at a port, 1.x's
// fixed participants (a solid, the solvent, a gas at a set pressure: fixed: { name: μ }, fixedOf); a cross-section
// (geometry: 1.x's spelling, spherical or cylindrical shells about r0, or { area: { x, values } }; A = 0
// only at an end, where a contact connects nothing), a region's flow (velocity, m/s toward +x, planar
// only) and eddy mixing (mixing, D_mix), under ideal statistics; and light (lightOf, below). A region's
// c0 per species is a number, a table { x, values } or a function of x (each node's seed its value
// there). A material may take Maxwell–Stefan transport (maxwellStefanOf, below; its species then
// without D), in the volume-averaged frame, under ideal statistics.
//
// Units are 1.x's: SI, μ in J/mol, V in volts, fixed charge in C/m³.
import { FARADAY, GAS_CONSTANT, EPS0, AVOGADRO } from './constants.js';
import { IONS, ionNamed, referenceAt, T25, T_MAX, T_MIN, waterAt } from './aqueous-data.js';
import { KIND, rkConvex, excessAt, dhCompositionAdmissible } from './statistics.js';
import { diffuseLayer, diffuseScratch, diffuseUnits } from './diffuse.js';
import { buildGrid, applyGeometry, crossSection, defaultSpacing, gridGiven, unsized } from './grid.js';
import { ocvTable, tableZeta } from './ocv.js';
import { mhcIntegral } from './kernels/marcus.js';
import { VISIBLE_VOLTS, fig } from './plain-words.js';

export class SliceError extends Error {
  constructor(message) {
    super(message);
    this.name = 'SliceError';
  }
}

const need = (ok, message) => {
  if (!ok) throw new SliceError(message);
};
const isObject = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);
// a V written on a contact that passes no current (why: what it lacks); 0, the default, is no drive (a
// sealed end's V reads 0), as at a port of neutral species (portsOf: passes || V === 0)
const deadV = (path, why) => `${path}.V: nothing passes this contact (${why}), so a voltage there drives nothing and its current is 0 at any V: ` +
  "a contact that conducts holds its species in equilibrium (the kit's ohmic({ V })); a gate is a plate, a capacitor { type: 'capacitive', C } with zeroCharge or a pinned φ law phi: { type: 'pinned' } with zeroCharge; a sealed end takes no V (or 0)";
// A port's or a light source's name is carried in the solver's keys (pcap@NAME:g, light@NAME:g: features.js),
// which names.js reads back into words; a name holding the keys' own punctuation or a space would read as
// another port and another node ('WE:1' at node 3 as 'WE' at node 1), so such a name is refused, naming the
// character.
const KEY_UNSAFE = /[\s:@,;()'"›|/]/;
const keyName = (name, path, what) => {
  const bad = KEY_UNSAFE.exec(name)?.[0];
  need(bad === undefined, `${path}: ${what} ${JSON.stringify(name)} holds ${/\s/.test(bad ?? '') ? 'a space' : JSON.stringify(bad)}, which the solver's keys can't carry: use letters, digits and - _ . + (as ${JSON.stringify(name.replace(/[\s:@,;()'"›|/]+/g, '_'))})`);
};
// (a value as a refusal says it back: a profile by its size, anything long cut short, so the refusal stays
// readable)
const shown = (v) => {
  if (typeof v === 'string') return JSON.stringify(v);
  if (typeof v === 'number') return String(v);
  if (isObject(v) && Array.isArray(v.x) && Array.isArray(v.values)) return `a profile { x, values } of ${v.values.length} points`;
  const s = JSON.stringify(v) ?? String(v);
  return s.length > 120 ? `${s.slice(0, 117)}…` : s;
};
const finite = (v, path) => {
  need(typeof v === 'number' && Number.isFinite(v), `${path} must be a finite number, got ${shown(v)}`);
  return v;
};
const positive = (v, path) => {
  need(typeof v === 'number' && v > 0 && Number.isFinite(v), `${path} must be a positive number, got ${shown(v)}`);
  return v;
};
const nonNegative = (v, path) => {
  need(typeof v === 'number' && v >= 0 && Number.isFinite(v), `${path} must be a number ≥ 0, got ${shown(v)}`);
  return v;
};

// a region's grid options where they aren't the definition's: its own, or the default sizes where neither gives one
const ownGrid = (own, all, length) => (unsized({ ...all, ...own }) ? { ...own, ...defaultSpacing(length) } : gridGiven(own) ? own : gridGiven(all) ? undefined : defaultSpacing(length));
/** How to mend a species that a material holds and the species list lacks. @param {string} name */
export const listToo = (name) => `. A material's species is listed in species too, with its charge: { name: '${name}', z: 0 } if it's neutral (beside aqueous()'s: lib.species.push(…))`;
// A normalised reaction or link at zero is shut in both directions, whatever its reverse limit.
export const switchedOff = (r) => r.k0 === 0 || r.vf === 0 || r.G === 0 || r.P === 0;

// Fields of an object: those of the slice, then those 1.x has that the slice refuses.
// Marcus–Hush–Chidsey kinetics (lambda, the reorganization energy, in place of alpha; 1.x's
// src/device.js): one electron to or from the metal (|ν z| = 1 for its carrier, the reaction's one
// participant from the metal's side), to or from a molecule or ion (no band carrier, e±/h±, among
// the rest). → { lam: λ/RT, I0: I(λ, 0) } for constitutive.js marcus, or null where no lambda.
function mhcOf(rdef, rp, RT, species, carrier, rest) {
  if (rdef.lambda === undefined) return null;
  need(rdef.alpha === undefined, `${rp}: give lambda (Marcus–Hush–Chidsey) or alpha (Butler–Volmer), not both`);
  const lam = positive(rdef.lambda, `${rp}.lambda (the reorganization energy, J/mol; units.eV(…) converts)`) / RT;
  need(lam <= 1000, `${rp}.lambda is ${shown(lam)} RT, past what the rate can be computed for (≤ 1000 RT); reorganization energies are 0.2 to 2 eV, units.eV(0.5) for 0.5 eV`);
  need(carrier.length === 1 && Math.abs(carrier[0].nu * species[carrier[0].i].z) === 1, `${rp}: Marcus–Hush–Chidsey kinetics is one electron to or from the metal, its carrier with |ν z| = 1 (for more, write the rate-determining one-electron step)`);
  need(!rest.some((t) => t.i !== undefined && Math.abs(species[t.i].z) === 1 && /^[eh][+-]$/.test(species[t.i].name)), `${rp}: Marcus–Hush–Chidsey kinetics is for an electron to or from a molecule or ion, not between a metal's band and a semiconductor's`);
  return { lam, I0: mhcIntegral(lam, 0).I };
}

// Saturating kinetics (constitutive.js saturating, a reversible two-state law), in place of k0:
// saturating: { vmax, K, vmaxReverse }, v_f = vmax and v_r = vmaxReverse (default vmax), mol/(m²·s)
// (of electrode at a port), and K a half-saturation concentration (mol/m³) for each reactant with
// a concentration, keyed as the equation writes it ('Na+(right)') or by its species where one
// reactant is that species: the forward step's X = Π (c/K)^{|ν|}. A fixed participant (ATP, held
// at its μ) takes none, its saturation in vmax, nor does a conductor's carrier (activity 1) or a
// port's outside phase. reactants: the reaction's [{ written (its name in the equation), name (its
// species'), entry (its participant) }] that take a K, each given its K here (entry.K); others: the
// rest of its participants' names, for the message. 1.x's one-sided vmax and K (r = vmax·Π(c/(c + K))^|ν|·
// (1 − e^{−a}), unbounded on reverse drive, its K independent sites') are refused by name
// (oneSided): a 1.x definition's numbers aren't this law's. → { vf, vr } or null where none.
function oneSided(rdef, rp) {
  for (const key of ['vmax', 'K']) need(rdef[key] === undefined, `${rp}.${key}: 1.x's vmax and K became saturating: { vmax, K, vmaxReverse } in 2.0, a reversible two-state law (Haldane's), bounded on reverse drive (at −vmaxReverse) where 1.x's grew without bound; its K are one joint binding step's, not 1.x's independent sites', so refit them (docs/migration.md)`);
}
function saturatingOf(rdef, rp, reactants, others) {
  oneSided(rdef, rp);
  if (rdef.saturating === undefined) return null;
  const sp = `${rp}.saturating`, s = rdef.saturating, list = reactants.map((q) => q.written).join(', ') || 'none here';
  for (const key of ['k0', 'alpha', 'lambda', 'srh']) need(rdef[key] === undefined, `${rp}: give saturating (a two-state law) or ${key === 'srh' ? 'srh' : 'k0 (Butler–Volmer, or Marcus–Hush–Chidsey with lambda)'}, not both`);
  need(isObject(s), `${sp} must be { vmax, K, vmaxReverse }: the forward and backward limits (mol/(m²·s)) and each reactant's half-saturation concentration (mol/m³)`);
  fields(s, sp, ['vmax', 'K', 'vmaxReverse']);
  const vf = nonNegative(s.vmax, `${sp}.vmax (mol/(m²·s), the forward limit)`);
  const reverse = vf === 0 ? nonNegative : positive;
  const vr = s.vmaxReverse === undefined ? vf : reverse(s.vmaxReverse, `${sp}.vmaxReverse (mol/(m²·s), the backward limit)`);
  need(isObject(s.K), `${sp}.K must map each reactant with a concentration (${list}) to its half-saturation concentration (mol/m³)`);
  const used = new Set();
  for (const q of reactants) {
    // (by the name the equation writes, or by its species' where one reactant is that species)
    const alias = q.written !== q.name && reactants.filter((o) => o.name === q.name).length === 1 ? q.name : null;
    need(alias === null || s.K[q.written] === undefined || s.K[alias] === undefined, `${sp}.K: '${q.written}' is given twice, as '${q.written}' and as '${alias}'`);
    const key = s.K[q.written] !== undefined || alias === null ? q.written : alias;
    need(s.K[key] !== undefined, `${sp}.K.${q.written}: give a half-saturation concentration (mol/m³) for each reactant with a concentration (${list})`);
    q.entry.K = positive(s.K[key], `${sp}.K.${key} (mol/m³)`);
    used.add(key);
  }
  for (const name of Object.keys(s.K)) {
    if (s.K[name] === undefined || used.has(name)) continue;
    need(false, `${sp}.K.${name}: not a reactant with a concentration (${list})${others.includes(name) ? `: '${name}' is a product, a fixed participant or a carrier at activity 1, its saturation Haldane's relation's or vmax's` : ''}`);
  }
  return { vf, vr };
}

function fields(obj, path, slice, later = []) {
  for (const k of Object.keys(obj)) {
    if (obj[k] === undefined || slice.includes(k)) continue;
    // (a field of another kind of face, side or contact than this one, said as such: "not taken here in 2.0"
    // would read as planned)
    need(!later.includes(k), `${path}.${k}: not taken by this kind of face, side or contact (it takes ${slice.join(', ')})`);
    need(false, `${path}.${k}: not a field here (${slice.join(', ')})`);
  }
}

// interfaces → per face (f = 0 … nf − 1) its definition and the path its messages name. An array
// gives them by position (at most nf; a face not given is {}). An object names each face by the
// regions on its two sides, 'A|B' read left to right (spaces around the bar are trimmed): every
// region then needs a distinct-enough name for its keys to name one face each, and a key naming no
// face, naming one in the wrong order, naming two, or naming a face another key names is refused.
function interfacesByFace(def, regions, nf) {
  const out = Array.from({ length: nf }, (_, f) => ({ path: `interfaces[${f}]`, def: undefined }));
  const given = def.interfaces;
  if (given === undefined) {
    // (none written: each face's messages name it by the key that would write it, 'A|B', where the regions'
    // names key it alone, not by 'interfaces[0]', a list the user never wrote)
    const named = def.regions.every((reg) => typeof reg?.name === 'string' && reg.name.trim().length > 0 && !reg.name.includes('|'));
    const keys = named ? Array.from({ length: nf }, (_, f) => `${regions[f].name.trim()}|${regions[f + 1].name.trim()}`) : [];
    keys.forEach((k, f) => { if (keys.indexOf(k) === keys.lastIndexOf(k)) out[f].path = `interfaces[${shown(k)}]`; });
    return out;
  }
  if (Array.isArray(given)) {
    need(given.length <= nf, `interfaces must be an array of at most ${nf} entries, one per face between regions, or an object keyed 'A|B' by their regions' names`);
    given.forEach((d, f) => { out[f].def = d; });
    return out;
  }
  need(isObject(given), `interfaces must be an array (one entry per face, in order) or an object keyed 'A|B' by the regions' names`);
  def.regions.forEach((reg, r) => {
    need(typeof reg.name === 'string' && reg.name.trim().length > 0, `interfaces is keyed by region names ('A|B'), but regions[${r}] has no name`);
    need(!reg.name.includes('|'), `regions[${r}].name ${shown(reg.name)} contains '|', which separates the two regions of an interface's key`);
  });
  const faceName = (f) => `${regions[f].name.trim()}|${regions[f + 1].name.trim()}`;
  const names = Array.from({ length: nf }, (_, f) => faceName(f)), by = new Map();
  names.forEach((x, f) => { out[f].path = `interfaces[${shown(x)}]`; }); // (a face no key names is {})
  for (const [k, d] of Object.entries(given)) {
    const path = `interfaces[${shown(k)}]`, parts = k.split('|').map((x) => x.trim());
    need(parts.length === 2 && parts.every((x) => x.length > 0), `${path}: a face is named 'A|B', by the regions on its two sides`);
    const name = parts.join('|'), at = names.flatMap((x, f) => (x === name ? [f] : []));
    if (!at.length) {
      const reversed = `${parts[1]}|${parts[0]}`;
      need(!names.includes(reversed), `${path}: names the face '${reversed}' in the wrong order: a face is named left to right, '${reversed}'`);
      need(false, `${path}: names no face (the faces are ${names.map((x) => `'${x}'`).join(', ')})`);
    }
    need(at.length === 1, `${path}: names ${at.length} faces (${at.join(', ')}): regions on more than one face need distinct names to key them`);
    const f = at[0];
    need(!by.has(f), `${path}: names face ${f} ('${names[f]}'), which ${by.get(f)} already names`);
    by.set(f, path);
    out[f] = { path, def: d };
  }
  return out;
}

// A face's cross-section, read left to right: k planes P_1 … P_k, each with a name and its fixed charge
// (C/m²), and k + 1 gaps between the neighbours of edge_L, P_1, …, P_k, edge_R, each with its dipole (V, φ's
// step across it, right minus left) and a capacitance C (F/m²) or none: a gap with none is thin, φ stepping
// by its dipole alone. Without planes the face is one unnamed plane, 'face', and dipole or step is its left
// gap's dipole.
// → { planes: [{ name, charge }], gaps: [{ dipole, C }] }, C null for a thin gap. Here, k = 1 with thin gaps
// and no charge on the plane: a pinned face, φ continuous but for the gaps' summed dipole (k = 0, no plane,
// is a Donnan face: donnanFace). The rest is refused by name, as planned: adding one is a case in this
// function and in features.js's face(), not a reshape.
const PLANNED = {
  multi: (k) => `a pinned face of ${k} planes is planned, not built yet: it takes one plane (a capacitor between the sides is capacitance: { C }, and an inner plane beside a diffuse layer inner)`,
  capacitive: 'a capacitive gap in a pinned face is planned, not built yet: its gaps are thin, a dipole each (a capacitor between the sides is capacitance: { C })',
  plane: (k) => `a plane's ${k} in a pinned face is planned, not built yet${k === 'adsorbates' ? ' (adsorbates on a plane beside a capacitor are its inner plane: inner)' : k === 'diffuse' ? " (a diffuse layer is a capacitive face's: capacitance: { C }, diffuse: { epsr })" : ''}`,
};
// A charge on the plane (1.x's sheetCharge, C/m²: an oxide's Q_ox, a colloid's surface groups, a
// polarization's jump) is a fixed store in its Gauss row (features.js face): sheetCharge on a
// one-plane face, or its plane's fixedCharge in the general form, not both.
function faceStack(idef, path, dipole) {
  const sheet = idef.sheetCharge === undefined ? 0 : finite(idef.sheetCharge, `${path}.sheetCharge (C/m²)`);
  need(idef.sheetCharge === undefined || idef.planes === undefined, `${path}.sheetCharge: with planes given, a charge is its plane's fixedCharge`);
  if (idef.planes === undefined && idef.gaps === undefined) return { planes: [{ name: 'face', charge: sheet }], gaps: [{ dipole, C: null }, { dipole: 0, C: null }] };
  need(idef.planes === undefined || Array.isArray(idef.planes), `${path}.planes must be an array of planes, left to right`);
  const given = idef.planes ?? [{ name: 'face' }], k = given.length;
  need(k === 1, `${path}.planes: ${PLANNED.multi(k)}`);
  const names = new Set();
  const planes = given.map((p, j) => {
    const at = `${path}.planes[${j}]`;
    need(isObject(p), `${at} must be { name, fixedCharge }`);
    for (const later of ['adsorbates', 'diffuse', 'states', 'isotherm']) need(p[later] === undefined, `${at}.${later}: ${PLANNED.plane(later)}`);
    fields(p, at, ['name', 'fixedCharge']);
    need(typeof p.name === 'string' && p.name.length > 0, `${at}.name must be a non-empty string`);
    need(!names.has(p.name), `${at}.name: '${p.name}' names two planes of this face`);
    names.add(p.name);
    const charge = p.fixedCharge === undefined ? 0 : finite(p.fixedCharge, `${at}.fixedCharge (C/m²)`);
    return { name: p.name, charge };
  });
  if (idef.planes === undefined) planes[0].charge = sheet;
  const gaps = idef.gaps === undefined ? Array.from({ length: k + 1 }, (_, j) => ({ dipole: j === 0 ? dipole : 0 })) : idef.gaps;
  need(Array.isArray(gaps) && gaps.length === k + 1,
    `${path}.gaps: a face of ${k} plane${k === 1 ? '' : 's'} has ${k + 1} gaps (edge|${planes.map((p) => p.name).join('|')}|edge), got ${Array.isArray(gaps) ? gaps.length : shown(gaps)}`);
  return {
    planes,
    gaps: gaps.map((g, j) => {
      const at = `${path}.gaps[${j}]`;
      need(isObject(g), `${at} must be { dipole, C }`);
      fields(g, at, ['dipole', 'C']);
      need(g.C === undefined, `${at}.C: ${PLANNED.capacitive}`);
      return { dipole: g.dipole === undefined ? 0 : finite(g.dipole, `${at}.dipole`), C: null };
    }),
  };
}

// A pinned or Donnan face's links: 'equilibrium' (a tie of the two edges' levels) where the species
// is present on both sides and moves on one, else 'blocked'; species: { name: link } overrides, and
// a rate (a conductance or an ungated permeability). At a Donnan face a rate's drop is the free jump,
// each side's φ̂ its own (GHK across a barrier between two solutions: Frankenhaeuser–Hodgkin's
// periaxonal space); at a pinned face it is the dipole.
function tieLinks(idef, path, matL, matR, species, speciesIndex, structure) {
  const moves = (mat, i) => mat.D[i] > 0;
  const links = species.map((_, i) => (matL.present[i] && matR.present[i] && (moves(matL, i) || moves(matR, i)) ? 'equilibrium' : 'blocked'));
  if (idef.species !== undefined) {
    need(isObject(idef.species), `${path}.species must map species names to links`);
    for (const [sname, raw] of Object.entries(idef.species)) {
      const lpath = `${path}.species.${sname}`;
      need(speciesIndex.has(sname), `${lpath}: unknown species '${sname}'`);
      const type = typeof raw === 'string' ? raw : isObject(raw) ? raw.type : undefined;
      need(['equilibrium', 'blocked', 'conductance', 'permeability'].includes(type), `${lpath}: a link is 'equilibrium', 'blocked', { type: 'conductance', G } or { type: 'permeability', P }`);
      const i = speciesIndex.get(sname);
      if (type === 'blocked' || type === 'equilibrium') {
        need(typeof raw === 'string' || Object.keys(raw).length === 1, `${lpath}: ${type === 'blocked' ? 'a blocked' : 'an equilibrium'} link takes no parameters`);
        if (type === 'equilibrium') need(matL.present[i] && matR.present[i], `${lpath}: '${sname}' must be present on both sides`);
        links[i] = type;
        continue;
      }
      // a rate across the face, as a membrane's (membraneFace): a conductance's current
      // G·(V_i,L − V_i,R), or GHK's flux through the face's step, Scharfetter–Gummel with D/h → P
      // (the step a pinned face's dipole, a Donnan face's free jump)
      const which = structure === 'pinned' ? 'a pinned face' : 'a Donnan face';
      need(matL.present[i] && matR.present[i], `${lpath}: '${sname}' must be present on both sides`);
      need(species[i].z !== 0 || type === 'permeability', `${lpath}: a conductance carries charge; '${sname}' is neutral (give it a permeability)`);
      need(raw.gates === undefined, structure === 'pinned'
        ? `${lpath}.gates: a pinned face's drop is its dipole, fixed, so a gate there never moves; gates are a membrane's (a capacitive face's, capacitance: { C, zeroCharge })`
        : `${lpath}.gates: a Donnan face (phi: 'neutral') holds no charge, so no membrane voltage for a gate to read; gates are a membrane's (a capacitive face's, capacitance: { C, zeroCharge })`);
      fields(raw, lpath, type === 'conductance' ? ['type', 'G'] : ['type', 'P']);
      need(!matL.ms && !matR.ms, `${lpath}: a ${type} beside a Maxwell–Stefan mixture is planned`);
      if (type === 'permeability') {
        need(matL.cRef[i] === matR.cRef[i], `${lpath}: a permeability between two cRef of '${sname}' is planned, not built yet: give its two sides one cRef`);
        need(!((matL.modelOf?.[i] ?? -1) >= 0 || (matR.modelOf?.[i] ?? -1) >= 0), `${lpath}: a permeability at ${which} under a statistics model is planned (as 1.x, ideal on both sides; a membrane's takes one)`);
      }
      links[i] = type === 'conductance' ? { type, G: nonNegative(raw.G, `${lpath}.G (S/m²)`), gates: [] } : { type, P: nonNegative(raw.P, `${lpath}.P (m/s)`), gates: [] };
    }
  }
  mixtureLinks(path, [matL, matR], links, species);
  return links;
}

// A Donnan face (k = 0, 1.x's phi: 'neutral'): no plane, no charge on it and no displacement through it (D =
// 0), so φ̂ jumps freely across its one gap, each side's φ̂ set by that side's own charge (Gauss, or at ε = 0
// the edge node's neutrality), its links tying the edges' levels: the macroscopic limit of a junction whose
// double layers are thinner than anything resolved, the jump Donnan's potential. Spelt phi: 'neutral' or
// planes: [] (the general form); the default between two strictly neutral (ε = 0) sides and beside a φ-free
// one (1.x's). An alignment (dipole, step, a gap's dipole) is refused: the jump is free, so it would have no
// effect, as is a plane or a sheet charge (a charged face is a capacitive one). → { structure: 'donnan',
// planes: [], gaps: [{ dipole: null, C: null }] (its one gap's step free), dipole: null, links }.
function donnanFace(idef, path, f, matL, matR, regions, species, speciesIndex) {
  const free = (k) => `${path}.${k}: a Donnan face (phi: 'neutral') has a free φ jump, set by each side's charge, so an alignment would have no effect: give none (or a pinned face, its dipole the jump)`;
  for (const k of ['dipole', 'step', 'gaps']) need(idef[k] === undefined, free(k));
  need(idef.sheetCharge === undefined, `${path}.sheetCharge: a Donnan face (phi: 'neutral') holds no charge; a charge on a face is a pinned face's plane (beside a side with a φ) or a capacitive face's`);
  need(idef.reactions === undefined, `${path}.reactions: a reaction across a Donnan face (phi: 'neutral') is not built yet; across a pinned face (an alignment, dipole or step) it is. One species crossing needs no reaction: species: { name: { type: 'conductance', G } } (S/m²) works here`);
  fields(idef, path, ['phi', 'species', 'planes'], ['reactions', 'gates', 'diffuse', 'surface', 'zeroCharge', 'inner']);
  if (idef.phi !== undefined) {
    const phi = typeof idef.phi === 'string' ? { type: idef.phi } : idef.phi;
    need(isObject(phi) && phi.type === 'neutral' && Object.keys(phi).length === 1, `${path}.phi: a face with no plane (planes: []) is a Donnan face, phi: 'neutral'`);
  }
  need(idef.planes === undefined || (Array.isArray(idef.planes) && idef.planes.length === 0),
    `${path}.planes: a Donnan face (phi: 'neutral') has no plane (planes: [], k = 0): a plane holding charge is a pinned or capacitive face's`);
  const links = tieLinks(idef, path, matL, matR, species, speciesIndex, 'donnan');
  return { name: `${regions[f].name}|${regions[f + 1].name}`, structure: 'donnan', planes: [], gaps: [{ dipole: null, C: null }], dipole: null, links };
}

// A face beside a conductor (1.x's): capacitive, with zeroCharge. The metal's plane carries its
// carrier's level, V_F = μ̄/(zF), not a φ of its own; the electrolyte's plane is its edge node
// (beside an ε = 0 electrolyte, a φ of its own with the diffuse layer on it, diffuse: { epsr },
// which it needs there and is refused beside a resolved one); the gap between them holds C, its
// displacement toward the electrolyte C·(V_F − zeroCharge − φ_plane), the metal's surface charge
// (k = 2: planes metal and edge, three gaps, the
// middle one C with dipole −zeroCharge, or +zeroCharge with the metal on the right). zeroCharge
// is 1.x's number, V_F − φ_edge at zero charge, or an electrode potential against a named
// reference (zeroChargeOf). With an inner plane on its electrolyte's side (inner: { side: { C,
// adsorbates } }, innerPlane), k = 3: planes metal, edge-inner (its adsorbate on it) and edge, the
// Stern gap C between the metal and the inner plane (its dipole as above: zeroCharge is then
// V_F − φ_inner at zero charge), C_i onward. Refused: two conductors, an alignment (a conductor
// has no φ to align), the cross-section spelt out, an inner plane on the metal's side (planned).
//
// Or uncharged (phi: 'neutral', the public 'uncharged'; 1.x's bare face): the C → 0 limit, no double
// layer. The face holds no charge (σ_M = 0) and no displacement passes it (D = 0 at the electrolyte's
// edge: beside a resolved electrolyte, ε > 0, a Neumann condition on its Gauss law; beside a strictly
// neutral one, ε = 0, its edge node's neutrality), and V_F − φ_edge is free: no row ties the metal's
// level to the electrolyte's φ but its reactions. The charge each reaction carries is booked on both
// sides at once (charge-balanced, Σν·z = 0): the metal's carrier at the metal's edge node, the ions
// at the electrolyte's, so the electronic current into the face is the ionic current out of it at
// every instant. No capacitive free energy, no zeroCharge (so no reference to shift: gauge-free),
// its only dissipation its reactions' r·A ≥ 0, and at rest each reaction's affinity 0: Nernst exact,
// the edge's concentrations unscreened. Planes metal and edge, three gaps, the middle one's step free
// ({ dipole: null, C: null }, as a Donnan face's one gap). It needs a reaction (at a rate of 0, say): with none it passes
// nothing and holds nothing, its metal disconnected from the solution, and is refused saying so (a
// blocking electrode is a double layer's). Refused beside it, each by name: zeroCharge, diffuse,
// phi.C, an inner plane (its adsorbate's charge needs the metal's countercharge) and a surface
// (planned). The default is neither: an omitted phi beside a conductor is refused, naming both laws,
// since they differ in what a user sees (a charging current, impedance's C_dl arc, and beside a
// strictly neutral electrolyte the diffuse layer's Frumkin effect), and a zero charge isn't defaulted
// either (1.x's default beside an ε = 0 electrolyte was the bare face).
function conductorFace(idef, path, f, matL, matR, regions, species, speciesIndex, T, RT) {
  need(!(matL.conductor && matR.conductor), `${path}: a face between two conductors (phi: 'neutral') is planned, not built`);
  for (const k of ['dipole', 'step']) need(idef[k] === undefined, `${path}.${k}: a conductor has no φ, so its face takes no alignment (zeroCharge sets its capacitor)`);
  need(idef.planes === undefined && idef.gaps === undefined, `${path}: a conductor's face is spelt phi: 'neutral' or { type: 'capacitive', C } with zeroCharge`);
  need(idef.sheetCharge === undefined, `${path}.sheetCharge: a metal's face holds its own charge, its capacitance's C·(V − zeroCharge − φ); a fixed charge in front of it is a plane of its own, an inner plane's adsorbate (inner) or a thin layer's fixedCharge`);
  fields(idef, path, ['phi', 'zeroCharge', 'species', 'reactions', 'diffuse', 'inner', 'surface'], ['gates']);
  // (and, beside a strictly neutral electrolyte, the diffuse layer a double layer asks for: one refusal, not
  // two in turn)
  const neutralSide = (matL.conductor ? matR : matL).epsr === 0;
  // (the conductor's carrier a species of the other side too, a metal's e⁻ beside a semiconductor: below)
  const metalMat = matL.conductor ? matL : matR, other = matL.conductor ? matR : matL, carrier = metalMat.conductor.species, cname = species[carrier].name, both = Boolean(other.present[carrier]);
  const contact = `a metal that passes its ${cname} into '${other.name}' (an ohmic or a Schottky contact) is a contact on that region's end instead: ohmic({ carriers, V }), or a pinned barrier, phi: { type: 'pinned', zeroCharge: φ_B }, with its carriers at their emission velocities`;
  need(idef.phi !== undefined, `${path}.phi: beside a conductor, choose its face's law: phi: 'neutral' (no double layer: no charge on the face, its reactions carrying the whole current) or a double layer, { type: 'capacitive', C } with zeroCharge${neutralSide ? ', and diffuse: { epsr } (78.3 for water): the electrolyte is strictly neutral (ε = 0), so the countercharge sits in a diffuse layer' : ''}${both ? `. Either blocks the ${cname} of '${metalMat.name}', which only a reaction takes across (say so: species: { '${cname}': 'blocked' }); ${contact}` : ''}`);
  const phi = typeof idef.phi === 'string' ? { type: idef.phi } : idef.phi;
  need(isObject(phi) && (phi.type === 'capacitive' || phi.type === 'neutral'), `${path}.phi: beside a conductor, phi: 'neutral' or { type: 'capacitive', C } with zeroCharge (a pinned φ is a contact's)`);
  const uncharged = phi.type === 'neutral';
  if (uncharged) {
    const none = "an uncharged face (phi: 'neutral') holds no charge", dl = "a double layer is { type: 'capacitive', C } with zeroCharge";
    need(phi.C === undefined, `${path}.phi.C: ${none}, the C → 0 limit, so it takes no capacitance (${dl})`);
    fields(phi, `${path}.phi`, ['type']);
    need(idef.zeroCharge === undefined, `${path}.zeroCharge: ${none}, so it has no zero charge to set: give none (${dl})`);
    need(idef.diffuse === undefined, `${path}.diffuse: ${none}, so there is no countercharge for a diffuse layer to hold: give none (${dl}${neutralSide ? ', and diffuse: { epsr }' : ''})`);
    need(idef.inner === undefined, `${path}.inner: ${none}, and an inner plane's adsorbate holds charge whose countercharge is the metal's, a double layer's (${dl})`);
    need(idef.surface === undefined, `${path}.surface: an electrode's surface on an uncharged face (phi: 'neutral') is planned, not built; on a double layer it is (${dl})`);
    need(idef.reactions !== undefined && !(Array.isArray(idef.reactions) && !idef.reactions.length), `${path}: ${none} and, with no reaction, passes nothing, so its metal is disconnected from the solution (V_F − φ free, no current at any V): give it a reaction, or make it a blocking electrode with a double layer (${dl})`);
  } else fields(phi, `${path}.phi`, ['type', 'C']);
  const metal = matL.conductor ? 'left' : 'right', side = metal === 'left' ? 'right' : 'left';
  // an inner plane on the electrolyte's side (an IHP between the metal and the outer plane), its
  // adsorbate on it (innerPlane): the face's C then the metal's gap to it, inner.C its gap onward
  // (side-keyed as a membrane's, [left, right], the metal's null: a plane inside a metal is planned)
  const innerBy = [null, null];
  if (idef.inner !== undefined) {
    need(isObject(idef.inner), `${path}.inner must be { ${side}: { C, adsorbates } }, on the electrolyte's side`);
    fields(idef.inner, `${path}.inner`, [side], [metal]);
    if (idef.inner[side] !== undefined) innerBy[side === 'left' ? 0 : 1] = innerPlane(idef.inner[side], `${path}.inner.${side}`, metal === 'left' ? matR : matL, side, species, speciesIndex);
  }
  const inner = innerBy[side === 'left' ? 0 : 1];
  const C = uncharged ? null : positive(phi.C, `${path}.phi.C (F/m²)`);
  // Nothing crosses a conductor's face but by a reaction. Where its carrier is a species of the other side
  // too (a metal's e⁻ beside a semiconductor), the face blocks it, and that is written, not left to silence:
  // species: { [carrier]: 'blocked' } (a gate, an insulator's capacitance). Left out, it is refused, naming
  // the contact that passes it: Au | n-Si with a double layer and no link would be ok at 0 A/m² at any V,
  // where its writer means an ohmic or a Schottky contact (1.x passed the e⁻ across). As an internal face's
  // species in a reaction on both sides has no default, 'blocked' if it crosses by the reaction alone.
  {
    const nothing = "nothing crosses a conductor's face but by a reaction";
    const said = idef.species;
    if (said !== undefined) {
      // (the solution's ions said blocked too is what the face does)
      need(isObject(said) && Object.entries(said).every(([name, link]) => [matL, matR].some((m) => m.present[speciesIndex.get(name)]) && (link === 'blocked' || (link?.type === 'blocked' && Object.keys(link).length === 1))), `${path}.species: ${nothing}${both ? ` (species: { '${cname}': 'blocked' } says this face blocks the ${cname} of '${metalMat.name}'); ${contact}` : ', so a species here is \'blocked\' or left out'}`);
    }
    if (said?.[cname] === undefined) {
      need(!both, `${path}.species: '${metalMat.name}' is a conductor whose carrier ${cname} is also a species of '${other.name}', and ${nothing}, so this face blocks it: say so, species: { '${cname}': 'blocked' } (a gate, an insulator's capacitance); ${contact}`);
    }
  }
  // beside a strictly neutral (ε = 0) electrolyte, its countercharge in a diffuse layer on the
  // electrolyte's plane (an isotherm, src/diffuse.js), the plane then a φ of its own beside the edge
  // node; beside a resolved one (ε > 0), the edge node is the plane and the layer its own cells
  const electrolyte = metal === 'left' ? matR : matL;
  let diffuse = null;
  if (uncharged) {
    // (none: refused above)
  } else if (electrolyte.epsr === 0) {
    need(idef.diffuse !== undefined, `${path}: its electrolyte is strictly neutral (ε = 0), so its countercharge needs a diffuse layer: give diffuse: { epsr } (78.3 for water)`);
    need(isObject(idef.diffuse), `${path}.diffuse must be { epsr }`);
    fields(idef.diffuse, `${path}.diffuse`, ['epsr']);
    diffuse = { epsr: positive(idef.diffuse.epsr, `${path}.diffuse.epsr`) };
    layerIsIdeal(electrolyte, `${path}.diffuse`, species);
  } else need(idef.diffuse === undefined, `${path}.diffuse: a diffuse layer is a strictly neutral (ε = 0) electrolyte's; '${electrolyte.name}' (ε > 0) resolves its own in its cells`);
  const zeroCharge = uncharged ? null : zeroChargeOf(idef.zeroCharge, `${path}.zeroCharge`, electrolyte, metal === 'left' ? matL : matR, species, speciesIndex, T, RT, { inner, epsr: diffuse ? diffuse.epsr : electrolyte.epsr });
  const edge = { name: 'edge', charge: 0, ...(diffuse && { diffuse }) };
  const ihp = inner && { name: 'edge-inner', charge: 0, adsorbate: species[inner.species].name };
  const planes = metal === 'left' ? [{ name: 'metal', charge: 0 }, ...(ihp ? [ihp] : []), edge] : [edge, ...(ihp ? [ihp] : []), { name: 'metal', charge: 0 }];
  // (uncharged: the middle gap's step free, as a Donnan face's one gap)
  const stern = uncharged ? { dipole: null, C: null } : { dipole: metal === 'left' ? -zeroCharge : zeroCharge, C }, onward = inner && { dipole: 0, C: inner.C };
  const gaps = [{ dipole: 0, C: null }, ...(metal === 'left' ? [stern, ...(onward ? [onward] : [])] : [...(onward ? [onward] : []), stern]), { dipole: 0, C: null }];
  const n = matL.present.length, links = Array.from({ length: n }, () => 'blocked');
  // the electrode's surface (a port's surface on a face): species on the metal's sites, one capacity Γ, a
  // Langmuir lattice (surfaceOf), each a level of the face's own, its amount Γ·θ per area of the face
  // (features.js conductorFace)
  const surface = surfaceOf(idef.surface, `${path}.surface`, speciesIndex);
  const onSurface = (name) => surface.findIndex((x) => x.name === name);
  // reactions across it, Butler–Volmer: each participant on its plane, the conductor's carrier on
  // the metal's (at activity 1, its level the Fermi level), every other species on the edge's, a
  // surface species on the metal's sites (plane 'surface'). One with no carrier is a chemical step on
  // the sites (a surface species taking part: Tafel's 2 Hads = H2, an adsorption A = Aads), as at a
  // port: no transfer coefficient, k0·Π (its reactants' c/c_ref or θ)^|ν|·θ₀^m·(1 − e^{−A}). With a
  // surface, a reaction holds m = max(Δ, 0) bare sites in its transition state (Δ the sites it fills
  // going forward; m ≥ 1 with bare: true), as at a port.
  need(idef.reactions === undefined || Array.isArray(idef.reactions), `${path}.reactions must be an array`);
  const reactions = (idef.reactions ?? []).map((rdef, k) => {
    const rp = `${path}.reactions[${k}]`;
    need(isObject(rdef), `${rp} must be an object`);
    oneSided(rdef, rp);
    need(rdef.srh === undefined, `${rp}.srh: interface SRH is a face's between two semiconductors' carriers; at a metal's face, Butler–Volmer (k0, alpha)`);
    for (const key of ['left', 'right']) need(rdef[key] === undefined, `${rp}.${key}: 1.x's { left, right } spelling is an equation (or nu) in 2.0, a participant labelled with its side where it needs one: 'Fe3+ + e-(left) = Fe2+'`);
    fields(rdef, rp, ['equation', 'nu', 'k0', 'alpha', 'lambda', 'fixed', 'bare', 'saturating']);
    const all = stoichiometry(rdef, rp), where = rdef.equation === undefined ? `${rp}.nu` : `${rp}.equation`;
    need(new Set(all.map((t) => t.name)).size === all.length, `${where}: a participant appears twice; give the net reaction`);
    // (a participant that isn't a species is fixed: a solid's, the solvent's, a gas's, at its μ; one
    // labelled with its side, 'e-(left)', is that side's, faceParticipant; a surface species the face's own)
    const { terms, fixedA, fixed } = fixedOf(rdef, all, rp, where, RT, (name) => isLabelled(name, speciesIndex) || onSurface(name) >= 0, [...speciesIndex.keys(), ...surface.map((x) => x.name)],
      (name) => (onSurface(name) >= 0 ? "the face's surface species" : 'a species of the device'), surface.length ? "is neither a species nor the face's surface species" : undefined);
    const sides = [{ mat: matL, region: regions[f].name }, { mat: matR, region: regions[f + 1].name }];
    const nu = terms.map((t) => {
      if (onSurface(t.name) >= 0) return { s: onSurface(t.name), nu: t.nu, plane: 'surface' };
      if (!speciesIndex.has(t.name)) {
        const { i, side } = faceParticipant(t.name, where, sides, species, speciesIndex);
        return { i, nu: t.nu, plane: (side ? 'right' : 'left') === metal ? 'metal' : 'edge' };
      }
      const i = speciesIndex.get(t.name);
      const plane = i === metalMat.conductor.species ? 'metal' : other.present[i] ? 'edge' : null;
      need(plane, `${where}: '${t.name}' is on neither plane: the metal's carrier is '${species[metalMat.conductor.species].name}', and '${other.name}' doesn't hold it`);
      return { i, nu: t.nu, plane };
    });
    need(new Set(nu.map((t) => `${t.plane}:${t.i ?? t.s}`)).size === nu.length, `${where}: a participant appears twice (labelled and not): give the net reaction`);
    need(nu.reduce((q, t) => q + (t.plane === 'surface' ? 0 : t.nu * species[t.i].z), 0) === 0, `${where}: charge doesn't balance${surface.length ? ' (surface species carry none)' : ''}`);
    const chemical = !nu.some((t) => t.plane === 'metal');
    need(!chemical || nu.some((t) => t.plane === 'surface'), surface.length
      ? `${where}: the metal's carrier takes no part and no surface species of the face does: no electron crosses and no site fills, so it is a bulk reaction's (bulkReactions), not the face's`
      : `${where}: no electron crosses (the metal's carrier takes no part): not an electrode reaction`);
    need(!chemical || rdef.alpha === undefined, `${rp}.alpha: a chemical step on the face's sites (no electron crosses) has no transfer coefficient: its rate is k0·Π (its reactants' c/c_ref or θ)^|ν|·θ₀^m·(1 − e^{−A})`);
    if (rdef.saturating !== undefined) {
      // (a two-state law, saturatingOf, at the edge node: its electrolyte reactants each take a K, the
      // metal's carrier none. Beside an analytic diffuse layer its participants would be drawn
      // across it, which draw.js does for mass-action prefactors alone; on sites, Langmuir kinetics
      // are Butler–Volmer's and MHC's)
      need(!diffuse, `${rp}.saturating: a two-state law beside an analytic diffuse layer (its participants drawn across it, draw.js) is planned (2.x); resolve the layer (an electrolyte of ε > 0) or give it Butler–Volmer`);
      need(!nu.some((t) => t.plane === 'surface') && !rdef.bare, `${rp}.saturating: a two-state law on the face's sites is planned (2.x): their Langmuir kinetics are Butler–Volmer's or Marcus–Hush–Chidsey's`);
      const reactants = nu.flatMap((t, q) => (t.nu < 0 && t.plane === 'edge' ? [{ written: terms[q].name, name: species[t.i].name, entry: t }] : []));
      const { vf, vr } = saturatingOf(rdef, rp, reactants, [...terms.filter((_, q) => !reactants.some((o) => o.entry === nu[q])).map((t) => t.name), ...fixed]);
      return { law: 'saturating', vf, vr, k0: NaN, alpha: null, mhc: null, nu, fixedA, fixed, equation: rdef.equation ?? null, bare: 0, delta: 0, chemical };
    }
    const k0 = nonNegative(rdef.k0, `${rp}.k0 (mol/(m²·s))`), alpha = chemical ? 0 : rdef.alpha === undefined ? 0.5 : finite(rdef.alpha, `${rp}.alpha`);
    need(alpha >= 0 && alpha <= 1, `${rp}.alpha must be in [0, 1], got ${alpha}`);
    need(rdef.bare === undefined || typeof rdef.bare === 'boolean', `${rp}.bare must be true or false`);
    need(!rdef.bare || surface.length, `${rp}.bare: a reaction needs bare sites only on an electrode with a surface (give the face its surface species)`);
    // Δ, the sites it fills going forward; m, the bare sites its transition state holds
    const delta = nu.reduce((t, x) => t + (x.plane === 'surface' ? x.nu : 0), 0);
    // (or Marcus–Hush–Chidsey: mhc in place of alpha; one electron from the metal, so never a chemical step)
    const mhc = mhcOf(rdef, rp, RT, species, nu.filter((t) => t.plane === 'metal'), nu.filter((t) => t.plane !== 'metal'));
    return { k0, alpha: mhc ? null : alpha, mhc, nu, fixedA, fixed, equation: rdef.equation ?? null, bare: surface.length ? Math.max(delta, rdef.bare ? 1 : 0) : 0, delta, chemical };
  });
  surface.forEach((sf, q) => need(reactions.some((rx) => !switchedOff(rx) && rx.nu.some((t) => t.plane === 'surface' && t.s === q)), `${path}.surface.${sf.name}: no reaction of the face makes or uses it`));
  // (its stack is the one source: features.js reads the metal's side from its planes, C and
  // zeroCharge from its gaps)
  return { name: `${regions[f].name}|${regions[f + 1].name}`, structure: 'conductor', planes, gaps, dipole: NaN, links, reactions, diffuse, inner: innerBy, surface };
}

// An electrode's surface (a port's, or a conductor's face's): a map of its species to { mu0 (J/mol), capacity
// (mol of sites per m² of electrode, one for all: they share the sites), theta0 (the starting coverage, 1e-6
// if not given) }, each neutral, a name of its own. [] where none is given.
function surfaceOf(sdef, sp, speciesIndex) {
  if (sdef === undefined) return [];
  need(isObject(sdef) && Object.keys(sdef).length > 0, `${sp} must map surface species to { mu0, capacity, theta0 }`);
  const surface = Object.entries(sdef).map(([sname, d]) => {
    const at = `${sp}.${sname}`;
    need(!speciesIndex.has(sname), `${at}: '${sname}' is a species of the device; a surface species is the electrode's own, with its own name`);
    need(isObject(d), `${at} must be { mu0, capacity, theta0 }`);
    fields(d, at, ['mu0', 'capacity', 'theta0']);
    const theta0 = d.theta0 === undefined ? 1e-6 : positive(d.theta0, `${at}.theta0 (its starting coverage)`);
    return { name: sname, mu0: finite(d.mu0, `${at}.mu0 (J/mol)`), capacity: positive(d.capacity, `${at}.capacity (mol of sites per m² of electrode)`), theta0 };
  });
  need(new Set(surface.map((s) => s.capacity)).size === 1, `${sp}: its species share the electrode's sites, so give them one capacity`);
  need(surface.reduce((t, s) => t + s.theta0, 0) < 1, `${sp}: the starting coverages (theta0) must sum to less than 1`);
  return surface;
}

// A conductor's face's zeroCharge: a number, 1.x's V_F − φ at the metal's facing plane at zero charge
// (V: the edge's, or with an inner plane the inner plane's, the Stern gap's dipole); or
// { E, vs: { equation, at } }, the potential of zero charge E (V) measured against a reference
// electrode (or vs a kit electrode { ion, offset, at }, AgAgCl spread: its wire at V_ion − offset, as a
// bath's reference reads it): the couple `equation` (as a face's reaction, the metal's carrier one participant) in
// equilibrium in the solution beside the face at the composition `at` (mol/m³ of each of the
// couple's dissolved species), E = V_F − V_F,ref between two like metals. The couple's electrons sit
// at ν_e·μ̄_e = −Σ_j ν_j μ̄_j, μ̄_j = μ°_j + RT·ln(c_j/c_ref,j) + z_jFφ with the solution's μ° and
// c_ref (and a participant that isn't a species, a solid's, at its μ in vs.fixed: Ag|AgCl's
// 'AgCl + e- = Ag + Cl-' with AgCl and Ag fixed, fixedOf); charge balance cancels φ from V_F,ref − φ. With no specific adsorption the layer is flat at
// zero charge, φ_edge = φ_bulk, so zeroCharge = E − Σ_j ν_j(μ°_j + RT·ln(c_j/c_ref,j))/(ν_e·z_e·F).
// A shift of references that respects the couple moves it by λ_e·V_T/z_e, as the probe moves a
// number (probe.js shiftReferences): the spelling is gauge-free. Under a statistics model on a
// couple's species its level is μ°_j + RT·(ln(c_j/c_ref,j) + ex_j), the excess at the named
// composition (statistics.js excessAt: Debye–Hückel's ln γ needs the whole ionic strength, a lattice
// its every occupant), so `at` then names each species of that model too.
// With an adsorbate on an inner plane (layer.inner), the plane isn't at φ_bulk at zero charge: the
// adsorbate's charge q_a = z_a·F·Γ_s·θ sits there with its countercharge in the diffuse layer, so
// zeroCharge is that less x1 = φ_inner − φ_bulk, from the face's triple layer at σ_M = 0 in the named
// solution (`at` then names each of its ions, neutral): q_d(x2) = −q_a (Grahame, layer.epsr),
// x1 = x2 + q_a/C_i, and θ from Frumkin's isotherm at the inner plane, ln(θ/(1 − θ)) + gθ =
// ln(c_a/c_ref) − z_a·x1/V_T + (μ°_solution − μ°_adsorbed)/RT; its residual rises in θ for an adsorbate
// of either sign (or none), bisected. Esin–Markov is its shift with composition (test/electrode-inner.test.js).
function zeroChargeOf(zc, path, solution, metal, species, speciesIndex, T, RT, layer = {}) {
  if (!isObject(zc)) return finite(zc, `${path} (V_F − φ_edge at zero charge, V)`);
  fields(zc, path, ['E', 'vs']);
  const E = finite(zc.E, `${path}.E (V, the potential of zero charge against vs)`), vp = `${path}.vs`;
  need(isObject(zc.vs), `${vp} must be { equation, at }: the reference couple and the solution it's in`);
  fields(zc.vs, vp, ['equation', 'nu', 'at', 'fixed', 'ion', 'offset']);
  // (a kit electrode, { ion, offset } as a bath's reference reads it: AgAgCl, SHE, spread with its at; its
  // equation and fixed, which it also carries, must give the same offset, electrodeDisagrees, or an edited μ°
  // or equation would be dropped with no word)
  const electrode = zc.vs.ion !== undefined || zc.vs.offset !== undefined;
  const where = electrode ? `${vp}.ion` : zc.vs.equation === undefined ? `${vp}.nu` : `${vp}.equation`;
  if (electrode) need(typeof zc.vs.ion === 'string' && typeof zc.vs.offset === 'number' && Number.isFinite(zc.vs.offset), `${vp}: a kit electrode is { ion, offset } (AgAgCl, SHE: its ion's level offset V above its wire's electrons), with at its ion's concentration: vs: { ...AgAgCl, at: { 'Cl-': 1000 } }`);
  if (electrode) {
    const i = speciesIndex.get(zc.vs.ion), why = electrodeDisagrees(zc.vs, i === undefined ? undefined : species[i].z);
    need(why === null, `${vp} ${why}; or write the couple alone, vs: { equation, fixed, at }, read as written`);
  }
  // (a solid's, a gas's: fixed at its μ, as in a reaction, its share Σν·μ in the couple's sum)
  const { terms, fixedA } = electrode ? { terms: [], fixedA: 0 } : fixedOf(zc.vs, stoichiometry(zc.vs, vp), vp, where, RT, (name) => speciesIndex.has(name), [...speciesIndex.keys()]);
  need(isObject(zc.vs.at), electrode ? `${vp}.at must give the electrode's ion its concentration (mol/m³): at: { '${zc.vs.ion}': c }` : `${vp}.at must map each of the couple's dissolved species to its concentration (mol/m³)`);
  // One rule for at, in every case: any species of the solution beside the face, each at a positive
  // concentration (so the bulk's own composition can be given whole, not sliced down to the couple); an
  // unknown or absent name is refused, so a typo is caught. What each case reads from it is required below:
  // the couple's species (or the electrode's ion), a statistics model's every species, and with an adsorbate
  // the solution's every ion.
  for (const [name, c] of Object.entries(zc.vs.at)) {
    // (a kit electrode's ion: its own refusal below names what's wrong with it)
    if (electrode && name === zc.vs.ion) continue;
    const i = speciesIndex.get(name);
    need(i !== undefined, `${vp}.at.${name}: not a species of the device (at names the solution beside the face, '${solution.name}': ${species.filter((_, j) => solution.present[j]).map((sp) => sp.name).join(', ')})`);
    need(solution.present[i], `${vp}.at.${name}: '${name}' is absent from '${solution.name}', the solution beside the face (it holds ${species.filter((_, j) => solution.present[j]).map((sp) => sp.name).join(', ')})`);
    positive(c, `${vp}.at.${name} (mol/m³)`);
  }
  const e = metal.conductor.species;
  let nuE = 0, sum = -fixedA * RT, charge = 0;
  // (a couple's species under a model: the model's every species named in at, its excess there)
  const modelled = new Set();
  const excess = (i) => {
    const k = solution.modelOf?.[i] ?? -1;
    if (k < 0) return 0;
    const md = solution.models[k];
    for (const j of md.species) need(zc.vs.at[species[j].name] !== undefined, `${vp}.at.${species[j].name}: '${species[i].name}' has ${md.type} statistics in '${solution.name}', whose activity depends on the model's every species there (${md.species.map((q) => species[q].name).join(', ')}): name each one's concentration`);
    md.species.forEach((j) => modelled.add(j));
    const c = md.species.map((j) => positive(zc.vs.at[species[j].name], `${vp}.at.${species[j].name} (mol/m³)`)), x = excessAt(md.M, solution.slotOf[i], c);
    need(Number.isFinite(x), `${vp}.at: no composition of '${solution.name}''s ${md.type} statistics (${c.join(', ')} mol/m³)`);
    return x;
  };
  for (const t of terms) {
    const i = speciesIndex.get(t.name);
    charge += t.nu * species[i].z;
    if (i === e) { nuE += t.nu; continue; }
    need(solution.present[i], `${where}: '${t.name}' is absent from '${solution.name}', the solution beside the face`);
    const c = positive(zc.vs.at[t.name], `${vp}.at.${t.name} (mol/m³)`);
    sum += t.nu * (solution.mu0[i] + RT * (Math.log(c / solution.cRef[i]) + excess(i)));
  }
  let flat;
  if (electrode) {
    // its wire at V_ion − offset, V_ion − φ = (μ°_ion + RT·(ln(c/c_ref) + ex))/(z_ion·F) at the named
    // composition: zeroCharge = E + V_wire − φ (charge balance is the electrode's own)
    const i = speciesIndex.get(zc.vs.ion);
    need(i !== undefined && species[i].z !== 0, `${where}: '${zc.vs.ion}' is not a charged species of the device, so the electrode can't be read in '${solution.name}'`);
    need(solution.present[i], `${where}: '${zc.vs.ion}' is absent from '${solution.name}', the solution beside the face`);
    const c = positive(zc.vs.at[zc.vs.ion], `${vp}.at.${zc.vs.ion} (mol/m³)`);
    terms.push({ name: zc.vs.ion });
    flat = E + (solution.mu0[i] + RT * (Math.log(c / solution.cRef[i]) + excess(i))) / (species[i].z * FARADAY) - referenceAt(zc.vs, T).offset;
  } else {
    need(nuE !== 0, `${where}: the metal's carrier '${species[e].name}' takes no part: not a reference couple`);
    need(charge === 0, `${where}: charge doesn't balance`);
    flat = E - sum / (nuE * species[e].z * FARADAY);
  }
  const a = layer.inner;
  if (!a) return flat;
  // (the triple layer below is Gouy–Chapman's of ideal ions, and the adsorbate's isotherm reads c/c_ref)
  const md = solution.models?.find((q) => q.species?.some((i) => species[i].z !== 0 || i === a.species));
  need(!md, `${path}: an adsorbate's zero charge is solved in the named solution with ideal ions (Gouy–Chapman's triple layer), and '${solution.name}' has ${md?.type} statistics: planned`);
  // the named solution, whole: the layer's ions (each charged species present), neutral
  const ions = species.map((sp, i) => i).filter((i) => solution.present[i] && species[i].z !== 0);
  for (const i of [...ions, ...(ions.includes(a.species) ? [] : [a.species])]) {
    need(zc.vs.at[species[i].name] !== undefined, `${vp}.at.${species[i].name}: with an adsorbate on the face its triple layer is solved at zero charge in the named solution, so at names each of its ions and the adsorbate's species`);
  }
  const c = ions.map((i) => positive(zc.vs.at[species[i].name], `${vp}.at.${species[i].name} (mol/m³)`)), z = ions.map((i) => species[i].z);
  const net = c.reduce((t, cj, j) => t + z[j] * cj, 0), gross = c.reduce((t, cj, j) => t + Math.abs(z[j]) * cj, 0);
  need(Math.abs(net) <= 1e-9 * gross, `${vp}.at: the named solution isn't neutral (Σ z·c = ${net} mol/m³)`);
  const VT = RT / FARADAY, n = ions.length, units = diffuseUnits(layer.epsr * EPS0, RT, FARADAY), out = diffuseScratch(n);
  const qd = (s) => diffuseLayer(c, z, n, s, units, out).q;
  const ca = positive(zc.vs.at[species[a.species].name], `${vp}.at.${species[a.species].name} (mol/m³)`), za = species[a.species].z;
  const drive = Math.log(ca / solution.cRef[a.species]) + (solution.mu0[a.species] - a.mu0) / RT;
  // at a coverage θ = σ(y): the diffuse drop holding −q_a (q_d falls in s), the inner plane past it
  const planeAt = (y) => {
    const theta = y >= 0 ? 1 / (1 + Math.exp(-y)) : Math.exp(y) / (1 + Math.exp(y)), qa = za * FARADAY * a.sites * theta;
    let lo = -60, hi = 60;
    need(qd(lo) >= -qa && qd(hi) <= -qa, `${path}: the adsorbate's charge at zero metal charge is past what the diffuse layer holds within 60 V_T`);
    for (let k = 0; k < 200 && hi - lo > 1e-15 * Math.max(1, Math.abs(lo)); k++) { const m = (lo + hi) / 2; if (qd(m) > -qa) lo = m; else hi = m; }
    const s1 = (lo + hi) / 2 + qa / (a.C * VT);
    return { theta, s1, res: y + a.g * theta - (drive - za * s1) };
  };
  let lo = -700, hi = 700;
  for (let k = 0; k < 200 && hi - lo > 1e-15 * Math.max(1, Math.abs(lo)); k++) { const m = (lo + hi) / 2; if (planeAt(m).res > 0) hi = m; else lo = m; }
  return flat - planeAt((lo + hi) / 2).s1 * VT;
}

// A face side's inner plane (an IHP), its specifically adsorbed species on it: { C (F/m², its gap to the
// side's outer plane), adsorbates: { species: { mu0 (J/mol), sites (mol/m²), g (Frumkin, > −4; 0 Langmuir), k
// (mol/(m²·s)), theta0 } } }, on a membrane's side or a conductor's face's electrolyte side.
function innerPlane(d, at, mat, side, species, speciesIndex) {
  need(isObject(d), `${at} must be { C, adsorbates }`);
  fields(d, at, ['C', 'adsorbates']);
  const Ci = positive(d.C, `${at}.C (F/m², the gap from the inner plane to the outer)`);
  // (with nothing on it a plane holds no charge, and its gap is only a capacitor in series with the face's:
  // an inner plane needs its adsorbates)
  need(isObject(d.adsorbates) && Object.keys(d.adsorbates).length > 0, `${at}.adsorbates must map a species to { mu0, sites, g, k }: an inner plane is where a species adsorbs. With none it holds no charge, and its gap is a capacitor in series with the face's: fold it into the face's capacitance.C (1/C = 1/C_face + 1/${d.C === undefined ? 'C_inner' : d.C})`);
  need(Object.keys(d.adsorbates).length === 1, `${at}.adsorbates: several adsorbates sharing a plane's sites are planned, not built yet: give a plane one adsorbate`);
  const [[name, a]] = Object.entries(d.adsorbates), ap = `${at}.adsorbates.${name}`;
  need(speciesIndex.has(name), `${ap}: unknown species '${name}'`);
  const i = speciesIndex.get(name);
  need(mat.present[i], `${ap}: '${name}' is absent from the ${side} side's material`);
  need(isObject(a), `${ap} must be { mu0, sites, g, k, theta0 }`);
  fields(a, ap, ['mu0', 'sites', 'g', 'k', 'theta0'], ['charge']);
  const g = a.g === undefined ? 0 : finite(a.g, `${ap}.g`);
  need(g > -4, `${ap}.g: a Frumkin attraction g ≤ −4 splits the isotherm into two phases (planned); give g > −4`);
  const theta0 = a.theta0 === undefined ? 1e-6 : positive(a.theta0, `${ap}.theta0`);
  need(theta0 < 1, `${ap}.theta0 must be a coverage in (0, 1)`);
  return { C: Ci, species: i, mu0: finite(a.mu0, `${ap}.mu0 (J/mol)`), sites: positive(a.sites, `${ap}.sites (mol/m²)`), g, k: positive(a.k, `${ap}.k (mol/(m²·s))`), theta0 };
}

// A capacitive face between two regions (1.x's { phi: { type: 'capacitive', C } }), each of ε > 0
// or strictly neutral (ε = 0) with a diffuse layer (diffuse: { epsr }) on that side's plane: a
// membrane, or a Helmholtz layer between two phases. k = 2: its planes are the two edge
// nodes (on a strictly neutral side, a plane of its own beside its edge node), the middle gap holds C
// with the face's dipole (D = −C·(Δφ − dipole) toward +x, Δφ = φ_R − φ_L between the planes), the
// outer gaps thin; each side's countercharge sits in its resolved diffuse layer, or in its diffuse
// isotherm (src/diffuse.js) between the plane and the edge's neutral bulk. Its
// species links: 'equilibrium' (a tie), 'blocked', { type: 'conductance', G } (S/m²: the current
// G·(V_i,L − V_i,R) toward +x, V_i = μ̄_i/(z_i F)) or { type: 'permeability', P } (m/s: GHK,
// Scharfetter–Gummel across the face with D/h → P, on two sides of one cRef), each optionally gated
// (gates, parsed by gatesOf). The alignment as a pinned face's (dipole or step; none between two
// regions of one material).
// An analytic diffuse layer (src/diffuse.js) is Gouy–Chapman's isotherm, of ideal ions: beside a
// material whose ions have a statistics model it would work from c_ref·e^ζ, not the model's
// concentrations (a 1 M salt under a lattice of 3000 sites holds 600 mol/m³ in the bulk, the layer
// 1000), and silently. Refused by name, pointing at the resolved layer (dropped, migration.md: its charge
// generalises, q² = 2εRT·ΔP over the model's pressure, but its excesses Γ_i don't in closed form).
function layerIsIdeal(mat, path, species) {
  const md = mat.models?.find((m) => m.species?.some((i) => species[i].z !== 0));
  need(!md, `${path}: '${mat.name}' has ${md?.type} statistics on its ions (${md?.species.filter((i) => species[i].z !== 0).map((i) => species[i].name).join(', ')}), and an analytic diffuse layer is Gouy–Chapman's, of ideal ions: under statistics its excesses have no closed form, so resolve the layer in cells (a material of ε > 0) to use them there`);
}

function membraneFace(idef, path, f, matL, matR, regions, species, speciesIndex, RT) {
  need(idef.surface === undefined, `${path}.surface: a surface is an electrode's: at a face with a conductor (a metal) on one side, or a port's`);
  fields(idef, path, ['phi', 'dipole', 'step', 'species', 'gates', 'diffuse', 'inner', 'reactions', 'sheetCharge'], ['surface', 'zeroCharge', 'planes', 'gaps']);
  fields(idef.phi, `${path}.phi`, ['type', 'C']);
  const C = positive(idef.phi.C, `${path}.phi.C (F/m²)`);
  // a diffuse layer on each strictly neutral (ε = 0) side: its countercharge, an isotherm on the face's plane
  // on that side, of its own permittivity
  const neutral = [matL.epsr === 0, matR.epsr === 0];
  let diffuse = null;
  if (idef.diffuse !== undefined) {
    need(isObject(idef.diffuse), `${path}.diffuse must be { epsr }`);
    fields(idef.diffuse, `${path}.diffuse`, ['epsr']);
    need(neutral[0] || neutral[1], `${path}.diffuse: a diffuse layer is a strictly neutral (ε = 0) side's; both sides here resolve their own (ε > 0)`);
    diffuse = { epsr: positive(idef.diffuse.epsr, `${path}.diffuse.epsr`) };
    [matL, matR].forEach((m, k) => { if (neutral[k]) layerIsIdeal(m, `${path}.diffuse`, species); });
  }
  need(diffuse || !(neutral[0] || neutral[1]), `${path}: its ${neutral[0] ? 'left' : 'right'} side is strictly neutral (ε = 0), so its countercharge needs a diffuse layer: give diffuse: { epsr } (78.3 for water). (1.x held it in the edge cell instead, a capacitance set by the mesh: not offered)`);
  need(idef.dipole === undefined || idef.step === undefined, `${path}: give exactly one alignment, got dipole and step`);
  need(idef.dipole !== undefined || idef.step !== undefined || regions[f].material === regions[f + 1].material,
    `${path}: an interface between different materials needs an alignment ({ dipole } or { step: { species, value } }); there is no default`);
  let dipole = 0;
  if (idef.dipole !== undefined) dipole = finite(idef.dipole, `${path}.dipole`);
  else if (idef.step !== undefined) {
    const st = idef.step;
    need(isObject(st), `${path}.step must be { species, value }`);
    fields(st, `${path}.step`, ['species', 'value']);
    need(speciesIndex.has(st.species), `${path}.step.species: unknown species ${shown(st.species)}`);
    const i = speciesIndex.get(st.species), z = species[i].z;
    need(z !== 0, `${path}.step.species: '${st.species}' is neutral; alignment needs a charged species`);
    need(matL.present[i] && matR.present[i], `${path}.step.species: '${st.species}' must be present on both sides`);
    dipole = (finite(st.value, `${path}.step.value`) - (matR.mu0[i] - matL.mu0[i])) / (z * FARADAY);
  }
  const gates = gatesOf(idef.gates, `${path}.gates`);
  const moves = (mat, i) => mat.D[i] > 0;
  const links = species.map((_, i) => (matL.present[i] && matR.present[i] && (moves(matL, i) || moves(matR, i)) ? 'equilibrium' : 'blocked'));
  if (idef.species !== undefined) {
    need(isObject(idef.species), `${path}.species must map species names to links`);
    for (const [sname, raw] of Object.entries(idef.species)) {
      const lpath = `${path}.species.${sname}`;
      need(speciesIndex.has(sname), `${lpath}: unknown species '${sname}'`);
      const i = speciesIndex.get(sname), type = typeof raw === 'string' ? raw : isObject(raw) ? raw.type : undefined;
      need(['equilibrium', 'blocked', 'conductance', 'permeability'].includes(type), `${lpath}: a link is 'equilibrium', 'blocked', { type: 'conductance', G } or { type: 'permeability', P }`);
      if (type === 'blocked') { links[i] = 'blocked'; continue; }
      need(matL.present[i] && matR.present[i], `${lpath}: '${sname}' must be present on both sides`);
      if (type === 'equilibrium') {
        need(typeof raw === 'string' || Object.keys(raw).length === 1, `${lpath}: an equilibrium link takes no parameters`);
        links[i] = 'equilibrium';
        continue;
      }
      need(species[i].z !== 0 || type === 'permeability', `${lpath}: a conductance carries charge; '${sname}' is neutral (give it a permeability)`);
      fields(raw, lpath, type === 'conductance' ? ['type', 'G', 'gates'] : ['type', 'P', 'gates']);
      if (type === 'permeability') need(matL.cRef[i] === matR.cRef[i], `${lpath}: a permeability between two cRef of '${sname}' is planned, not built yet: give its two sides one cRef`);
      const value = type === 'conductance' ? nonNegative(raw.G, `${lpath}.G (S/m²)`) : nonNegative(raw.P, `${lpath}.P (m/s)`);
      let by = [];
      if (raw.gates !== undefined) {
        need(isObject(raw.gates) && Object.keys(raw.gates).length > 0, `${lpath}.gates must map the face's gate names to exponents`);
        by = Object.entries(raw.gates).map(([g, p]) => {
          need(gates.some((x) => x.name === g), `${lpath}.gates.${g}: the face has no gate '${g}' (it has ${gates.map((x) => x.name).join(', ') || 'none'})`);
          need(Number.isInteger(p) && p >= 1, `${lpath}.gates.${g}: an exponent is a positive integer, got ${shown(p)}`);
          return { gate: gates.findIndex((x) => x.name === g), power: p };
        });
      }
      links[i] = { type, [type === 'conductance' ? 'G' : 'P']: value, gates: by };
    }
  }
  const used = new Set(links.flatMap((l) => (isObject(l) ? l.gates.map((g) => g.gate) : [])));
  gates.forEach((g, k) => need(used.has(k), `${path}.gates.${g.name}: no link names it`));
  // an inner plane on either side (k up to 4), its specifically adsorbed ions on it: inner: { left | right: {
  // C (F/m², its gap to the side's outer plane), adsorbates: { species: { mu0 (J/mol), sites (mol/m²), g
  // (Frumkin, > −4; 0 Langmuir), k (mol/(m²·s)), theta0 } } } }
  const inner = [null, null];
  if (idef.inner !== undefined) {
    need(isObject(idef.inner), `${path}.inner must be { left?, right? }`);
    fields(idef.inner, `${path}.inner`, ['left', 'right']);
    ['left', 'right'].forEach((side, k) => {
      if (idef.inner[side] !== undefined) inner[k] = innerPlane(idef.inner[side], `${path}.inner.${side}`, k === 0 ? matL : matR, side, species, speciesIndex);
    });
  }
  const planes = [
    { name: 'left', charge: 0, ...(neutral[0] && { diffuse }) },
    ...(inner[0] ? [{ name: 'left-inner', charge: 0, adsorbate: species[inner[0].species].name }] : []),
    ...(inner[1] ? [{ name: 'right-inner', charge: 0, adsorbate: species[inner[1].species].name }] : []),
    // (a sheetCharge on its right plate, 1.x's: beside a layer on the right, at that layer's plane)
    { name: 'right', charge: idef.sheetCharge === undefined ? 0 : finite(idef.sheetCharge, `${path}.sheetCharge (C/m²)`), ...(neutral[1] && { diffuse }) },
  ];
  const gaps = [{ dipole: 0, C: null }, ...(inner[0] ? [{ dipole: 0, C: inner[0].C }] : []), { dipole, C }, ...(inner[1] ? [{ dipole: 0, C: inner[1].C }] : []), { dipole: 0, C: null }];
  mixtureLinks(path, [matL, matR], links, species);
  // reactions across it (a pump, ion transfer: nonConductorReactions), at each side's outer plane
  const reactions = nonConductorReactions(idef, path, f, matL, matR, regions, species, speciesIndex, RT, 'capacitive', new Set(Object.keys(idef.species ?? {})));
  return { name: `${regions[f].name}|${regions[f + 1].name}`, structure: 'capacitive', C, planes, gaps, dipole, links, gates, inner, diffuse: neutral.map((x) => (x ? diffuse : null)), reactions };
}

// A face reaction's participant by name (1.x's equation.js faceSides): a species of the device,
// on the side that holds it; or one held on both sides, labelled with its side, 'Li+(left)' or
// 'Li+(right)', or by its side's region's name or material's, where that names one side only.
// → { i, side: 0 | 1 } (left, right), or null where the name is no species of the device, labelled
// or not (a fixed participant's: fixedOf). A label that names neither side, or a side without the
// species, or a species on both sides unlabelled, or on neither, is refused. isLabelled(name) (own,
// for fixedOf) is true where this returns a participant or refuses one: a species, or one labelled.
// A conductor's side holds its carrier alone.
const LABEL = /^(.+)\(([^()]+)\)$/;
function faceParticipant(name, where, sides, species, speciesIndex) {
  const [L, R] = sides, holds = (s, i) => Boolean(s.mat.present[i]) && (!s.mat.conductor || s.mat.conductor.species === i);
  const say = (s, k) => `'${s.mat.name}' (the face's ${k ? 'right' : 'left'} side)`;
  if (speciesIndex.has(name)) {
    const i = speciesIndex.get(name), inL = holds(L, i), inR = holds(R, i);
    need(inL || inR, `${where}: '${name}' is on neither side: absent from ${say(L, 0)} and ${say(R, 1)}`);
    need(!(inL && inR), `${where}: '${name}' is on both sides ('${L.region}' and '${R.region}'), so say which: '${name}(left)' or '${name}(right)'` +
      (L.region !== R.region ? `, or by region, '${name}(${L.region})', '${name}(${R.region})'` : ''));
    return { i, side: inL ? 0 : 1 };
  }
  const m = LABEL.exec(name);
  if (!m || !speciesIndex.has(m[1])) return null;
  const [, base, label] = m, i = speciesIndex.get(base);
  const named = [L, R].map((s, k) => label === (k ? 'right' : 'left') || label === s.region || label === s.mat.name);
  need(named[0] || named[1], `${where}: '${name}': '${label}' names neither side of the face (left or right, by region '${L.region}' or '${R.region}', by material '${L.mat.name}' or '${R.mat.name}')`);
  need(!(named[0] && named[1]), `${where}: '${name}': '${label}' names both sides of the face; say left or right`);
  const side = named[0] ? 0 : 1;
  need(holds(sides[side], i), `${where}: '${name}': '${base}' is absent from ${say(sides[side], side)}`);
  return { i, side };
}
const isLabelled = (name, speciesIndex) => speciesIndex.has(name) || (LABEL.test(name) && speciesIndex.has(LABEL.exec(name)[1]));

// Reactions at a face beside no conductor (1.x's, docs/faces.md "Reactions"): at a pinned
// face or a capacitive one (a membrane), each participant on its side (faceParticipant: labelled where
// it's on both), or fixed (fixedOf: a solid, the solvent, ATP, at its μ). Kinetics: Butler–Volmer, k0
// (mol/(m²·s)) and alpha, r = k0·Π_ν<0 (c/c_ref)^{|ν|(1−α)}·Π_ν>0 (c/c_ref)^{να}·(e^{αa} − e^{−(1−α)a}),
// each c on its own side (features.js reads it at the side's plane); or interface SRH, srh: { vn, vp,
// n1 } (m/s, m/s, mol/m³) on a reaction consuming one negative and one positive species and making
// none, r = n·p·(1 − e^{−a})/((n + n₁)/v_p + (p + p₁)/v_n), each at its side's edge, n₁ by default the
// face's midgap √(n·p·e^{−a}) and p₁ = n·p·e^{−a}/n₁, 1.x's (from the state): that product is fixed by
// the two sides' μ°, c_ref and the face's dipole at a pinned face (features.js faceReactions), a band
// offset or a φ step moving the trap's p₁ as the state's. (The rate vanishes at a = 0 whatever p₁: p₁
// shapes it off equilibrium.) At a capacitive face it would follow the drop: planned (2.x). A species of a
// reaction that's on both sides, and would cross freely by default (it moves on a side), needs its
// link given ('blocked' where it crosses only by the reaction): free crossing alongside would
// short-circuit the kinetics (1.x's rule). Or saturating: { vmax, K, vmaxReverse } (saturatingOf), a
// reversible two-state law (a pump's, an enzyme's), each reactant at its side's plane as Butler–Volmer
// reads it; 1.x's one-sided vmax and K are refused by name. MHC is an electrode's, and 1.x's { left,
// right } spelling is an equation or nu with labels.
// → [{ law: 'bv' | 'srh' | 'saturating', k0, alpha, vf, vr, srh: { vn, vp, n1 } | null, nu: [{ i, nu, side, K }], carriers, fixedA, fixed, equation }]
function nonConductorReactions(idef, path, f, matL, matR, regions, species, speciesIndex, RT, structure, given) {
  need(idef.reactions === undefined || Array.isArray(idef.reactions), `${path}.reactions must be an array`);
  const sides = [{ mat: matL, region: regions[f].name }, { mat: matR, region: regions[f + 1].name }];
  return (idef.reactions ?? []).map((rdef, k) => {
    const rp = `${path}.reactions[${k}]`;
    need(isObject(rdef), `${rp} must be an object`);
    oneSided(rdef, rp);
    need(rdef.lambda === undefined, `${rp}.lambda: Marcus–Hush–Chidsey is an electrode's (a metal on one side): beside no conductor, Butler–Volmer (k0, alpha), saturating or srh`);
    for (const key of ['left', 'right']) need(rdef[key] === undefined, `${rp}.${key}: 1.x's { left, right } spelling is an equation (or nu) in 2.0, each participant on both sides labelled with its side: 'Li+(left) = Li+(right)'`);
    fields(rdef, rp, ['equation', 'nu', 'k0', 'alpha', 'fixed', 'srh', 'saturating']);
    const all = stoichiometry(rdef, rp), where = rdef.equation === undefined ? `${rp}.nu` : `${rp}.equation`;
    need(new Set(all.map((t) => t.name)).size === all.length, `${where}: a participant appears twice; give the net reaction`);
    const { terms, fixedA, fixed } = fixedOf(rdef, all, rp, where, RT, (name) => isLabelled(name, speciesIndex), [...speciesIndex.keys()]);
    const nu = [];
    for (const t of terms) {
      const { i, side } = faceParticipant(t.name, where, sides, species, speciesIndex);
      need(!nu.some((q) => q.i === i && q.side === (side ? 'right' : 'left')), `${where}: '${species[i].name}' (${side ? 'right' : 'left'}) appears twice: give the net reaction`);
      nu.push({ i, nu: t.nu, side: side ? 'right' : 'left' });
    }
    need(nu.reduce((q, t) => q + t.nu * species[t.i].z, 0) === 0, `${where}: charge doesn't balance${fixed.length ? ' (fixed participants are neutral)' : ''}`);
    // (its species on both sides, which would cross freely by default: their links given)
    for (const t of nu) {
      const name = species[t.i].name;
      need(!(matL.present[t.i] && matR.present[t.i]) || given.has(name) || !(matL.D[t.i] > 0 || matR.D[t.i] > 0),
        `${path}.species.${name}: '${name}' takes part in reactions[${k}] and is on both sides, so give its link ('blocked' where it crosses only by the reaction): free crossing alongside would short-circuit the kinetics`);
    }
    const laws = ['k0', 'srh', 'saturating'].filter((key) => rdef[key] !== undefined);
    need(laws.length === 1, `${rp}: give k0 (Butler–Volmer), saturating (a two-state law) or srh (SRH), one of them`);
    if (laws[0] === 'saturating') {
      // (every reactant beside no conductor has a concentration: each takes its K)
      const reactants = nu.flatMap((t, q) => (t.nu < 0 ? [{ written: terms[q].name, name: species[t.i].name, entry: t }] : []));
      const { vf, vr } = saturatingOf(rdef, rp, reactants, [...nu.filter((t) => t.nu > 0).map((t, q) => terms[nu.indexOf(t)].name), ...fixed]);
      return { law: 'saturating', k0: NaN, alpha: NaN, vf, vr, srh: null, nu, carriers: null, fixedA, fixed, equation: rdef.equation ?? null };
    }
    if (laws[0] === 'srh') {
      need(structure === 'pinned', `${rp}.srh: srh at a capacitive face is planned, 2.x (its p₁ = n·p·e^{−a}/n₁ would follow the face's drop); at a pinned face it is built`);
      need(rdef.alpha === undefined, `${rp}.alpha: SRH takes no alpha`);
      need(nu.length === 2 && nu.every((t) => t.nu === -1) && species[nu[0].i].z * species[nu[1].i].z < 0 && fixed.length === 0,
        `${rp}: SRH kinetics needs a reaction consuming one negative and one positive species and making none, such as 'e-(left) + h+(right) = 0' (no fixed participants either)`);
      const sp = `${rp}.srh`, v = rdef.srh;
      need(isObject(v), `${sp} must be { vn, vp, n1 }: capture velocities (m/s) and the trap's n₁ (mol/m³, default the face's midgap)`);
      fields(v, sp, ['vn', 'vp', 'n1']);
      const srh = { vn: positive(v.vn, `${sp}.vn (m/s)`), vp: positive(v.vp, `${sp}.vp (m/s)`), n1: v.n1 === undefined ? null : positive(v.n1, `${sp}.n1 (mol/m³)`) };
      const neg = species[nu[0].i].z < 0 ? nu[0] : nu[1];
      return { law: 'srh', k0: NaN, alpha: NaN, srh, nu, carriers: { n: neg, p: neg === nu[0] ? nu[1] : nu[0] }, fixedA, fixed, equation: rdef.equation ?? null };
    }
    const k0 = nonNegative(rdef.k0, `${rp}.k0 (mol/(m²·s))`), alpha = rdef.alpha === undefined ? 0.5 : finite(rdef.alpha, `${rp}.alpha`);
    need(alpha >= 0 && alpha <= 1, `${rp}.alpha must be in [0, 1], got ${alpha}`);
    return { law: 'bv', k0, alpha, srh: null, nu, carriers: null, fixedA, fixed, equation: rdef.equation ?? null };
  });
}

// A face's gates (1.x's, docs/faces.md "Voltage-gated channels"): { name: { alpha, beta } }, each
// rate one of NeuroML's three forms { type: 'exp' | 'sigmoid' | 'expLinear', rate (1/s), midpoint
// (V), scale (V) }. Each gate is a fraction in [0, 1] reading the face's gap drop, −D/C.
const RATE_TYPES = ['exp', 'sigmoid', 'expLinear'];
function gatesOf(def, path) {
  if (def === undefined) return [];
  need(isObject(def) && Object.keys(def).length > 0, `${path} must map gate names to { alpha, beta }`);
  return Object.entries(def).map(([name, g]) => {
    const at = `${path}.${name}`;
    need(isObject(g), `${at} must be { alpha, beta }`);
    fields(g, at, ['alpha', 'beta']);
    const rate = (r, rp) => {
      need(isObject(r), `${rp} must be { type, rate, midpoint, scale }`);
      fields(r, rp, ['type', 'rate', 'midpoint', 'scale']);
      need(RATE_TYPES.includes(r.type), `${rp}.type must be one of ${RATE_TYPES.join(', ')}, got ${shown(r.type)}`);
      const scale = finite(r.scale, `${rp}.scale (V)`);
      need(scale !== 0, `${rp}.scale must be nonzero`);
      return { type: RATE_TYPES.indexOf(r.type), rate: positive(r.rate, `${rp}.rate (1/s)`), midpoint: finite(r.midpoint, `${rp}.midpoint (V)`), scale };
    };
    return { name, alpha: rate(g.alpha, `${at}.alpha`), beta: rate(g.beta, `${at}.beta`) };
  });
}

// 'A = B' or { A: -1, B: 1 }: signed stoichiometry, ν < 0 consumed by the forward reaction.
export function stoichiometry(rdef, path) {
  need((rdef.nu === undefined) !== (rdef.equation === undefined), `${path}: give the reaction as nu or as an equation, one of them`);
  if (rdef.nu !== undefined) {
    need(isObject(rdef.nu), `${path}.nu must map species names to signed coefficients`);
    return Object.entries(rdef.nu).map(([name, nu]) => {
      need(Number.isInteger(nu) && nu !== 0, `${path}.nu.${name} must be a nonzero integer, got ${shown(nu)}`);
      return { name, nu };
    });
  }
  const text = rdef.equation;
  need(typeof text === 'string', `${path}.equation must be a string like 'A = B'`);
  const sides = text.trim().split(/\s+(?:=|⇌|<=>|->|→)\s+/);
  need(sides.length === 2, `${path}.equation: ${JSON.stringify(text)} needs exactly one '=' with a space on either side`);
  const terms = [];
  sides.forEach((side, s) => {
    if (side === '0' || side === '∅') return;
    for (const raw of side.split(/\s+\+\s+/)) {
      const m = /^(?:(\d+)\s+)?(\S+)$/.exec(raw.trim());
      need(m, `${path}.equation: can't read ${JSON.stringify(raw.trim())} in ${JSON.stringify(text)}`);
      const nu = m[1] === undefined ? 1 : Number(m[1]);
      need(nu !== 0, `${path}.equation: a zero coefficient in ${JSON.stringify(text)}`);
      terms.push({ name: m[2], nu: s === 0 ? -nu : nu });
    }
  });
  return terms;
}

// A kit electrode { ion, offset } that also carries its couple { equation, fixed } (AgAgCl, SHE, or one
// spread from them): one electrode written two ways. Its readers (a zero charge's vs, a bath's reference,
// level()) take ion and offset, so an edit to equation or fixed that offset doesn't follow ({ ...AgAgCl,
// fixed: … }, calomel's equation spread over AgAgCl) would be dropped with no word, a reference off by ~0.1
// V. The offset follows from the couple alone: Σν·μ̄ = 0 with μ̄_e = −F·V_wire, μ̄_ion = z·F·V_ion, its fixed
// participants at their μ, and the charge balance ν_ion·z = ν_e give offset = V_ion − V_wire = −Σ_fixed
// ν_k·μ_k/(ν_e·F). Returns why the two disagree (a clause; the caller puts its path before it), or null where
// they agree to 1e-9 V or no couple is carried. z, the ion's charge, where the caller knows it (the charge
// balance is then checked).
export function electrodeDisagrees(e, z) {
  if (e.equation === undefined && e.fixed === undefined && e.nu === undefined) return null;
  const said = 'is a kit electrode read by its ion and offset, and its equation and fixed, which it also carries, must say the same electrode';
  const fix = 'drop equation and fixed to read the electrode by its ion and offset alone, or write the offset its couple gives';
  if (e.nu !== undefined) return `${said}: nu isn't read beside ion and offset (give the couple as equation); ${fix}`;
  if (typeof e.equation !== 'string') return `${said}: fixed without an equation describes nothing; ${fix}`;
  if (e.fixed !== undefined && !isObject(e.fixed)) return `${said}: fixed must map the couple's solids and gases to their μ (J/mol); ${fix}`;
  let terms;
  try {
    terms = stoichiometry({ equation: e.equation }, 'equation');
  } catch (error) {
    if (error?.name !== 'SliceError') throw error;
    return `${said}, and its ${error.message}`;
  }
  const fixed = e.fixed ?? {};
  let nuE = 0, nuIon = 0, sum = 0;
  for (const t of terms) {
    if (t.name === 'e-') nuE += t.nu;
    else if (t.name === e.ion) nuIon += t.nu;
    else if (Object.hasOwn(fixed, t.name) && Number.isFinite(fixed[t.name])) sum += t.nu * fixed[t.name];
    else return `${said}, and '${t.name}' in ${JSON.stringify(e.equation)} is neither its ion '${e.ion}' nor in its fixed (with a finite μ), so the couple doesn't give the offset; ${fix}`;
  }
  for (const name of Object.keys(fixed)) if (!terms.some((t) => t.name === name)) return `${said}, and fixed.${name} isn't a participant of ${JSON.stringify(e.equation)}; ${fix}`;
  if (nuE === 0 || nuIon === 0) return `${said}, and ${JSON.stringify(e.equation)} ${nuE === 0 ? "has no electrons 'e-'" : `doesn't exchange its ion '${e.ion}'`}; ${fix}`;
  if (z !== undefined && nuIon * z !== nuE) return `${said}, and ${JSON.stringify(e.equation)}'s charge doesn't balance with '${e.ion}' at ${z}; ${fix}`;
  const offset = -sum / (nuE * FARADAY);
  if (Math.abs(offset - e.offset) <= 1e-9) return null;
  return `${said}, and they don't: offset is ${e.offset} V (its ion's level above its wire's electrons), where ${JSON.stringify(e.equation)} with fixed ${JSON.stringify(fixed)} gives ${offset} V, ${(1e3 * Math.abs(offset - e.offset)).toPrecision(4)} mV apart (an edit to equation or fixed isn't carried into offset); ${fix}`;
}

// A reaction's fixed participants (1.x's `fixed`): each participant that isn't one of the device's
// own (`own(name)`: a species, or at a port its surface species too) is a fixed-activity neutral, a
// solid, the solvent, a gas at a set pressure, ATP, whose μ (J/mol, on the species' scale: Ag(s) at 0
// beside Ag⁺ at its μ°) `fixed` gives. It stands at activity 1 in the rate's prefactor, and its share
// of the affinity a = −Σν·μ̄/RT is the constant −Σν·μ/RT: a chemostat, whose work the second law's
// ledger books (probe.js ledger). Being neutral, it takes no part in the charge balance. `fixed`
// names nothing else: a name the reaction doesn't have (a misspelling) or one of the device's own
// (whose level is the device's, so the entry would be ignored) is refused (1.x's checkFixed), and so
// is a reaction every participant of which is fixed (it changes nothing in the device). Returns the
// device's own participants (terms), the constant (fixedA) and the fixed participants' names. A name that is neither gets
// the device's own (known) first: a μ given for a species misspelt would make it a reservoir, with no word.
function fixedOf(rdef, terms, rp, where, RT, own, known, whose = () => 'a species of the device', isNot = 'is not a species') {
  const fp = `${rp}.fixed`, fixed = rdef.fixed;
  need(fixed === undefined || isObject(fixed), `${fp} must map the participants that aren't species to their μ (J/mol): a solid, the solvent, a gas at a set pressure`);
  const rest = [], names = [];
  let fixedA = 0;
  for (const t of terms) {
    if (own(t.name)) { rest.push(t); continue; }
    need(fixed !== undefined && Object.hasOwn(fixed, t.name) && fixed[t.name] !== undefined,
      `${where}: '${t.name}' ${isNot} (the device has ${known.join(', ')}). If it's a slip for one of them, spell it so; if it's held at a fixed activity (a solid, the solvent, a gas at a set pressure), give its μ in ${fp} (J/mol)` +
      (/^\d+\D/.test(t.name) ? `; if ${t.name.match(/^\d+/)[0]} is a coefficient, put a space after it` : ''));
    fixedA -= (t.nu * finite(fixed[t.name], `${fp}.${t.name} (its μ, J/mol)`)) / RT;
    names.push(t.name);
  }
  for (const [name, mu] of Object.entries(fixed ?? {})) {
    if (mu === undefined || names.includes(name)) continue;
    need(false, own(name)
      ? `${fp}.${name}: '${name}' is ${whose(name)}, whose level is its own, so a μ for it here would be ignored; fixed is for participants that aren't species (a solid, the solvent, a gas at a set pressure)`
      : `${fp}.${name}: not a participant of the reaction; fixed gives the μ of each participant that isn't a species`);
  }
  need(rest.length > 0, `${where}: every participant is fixed, so the reaction changes nothing in the device`);
  return { terms: rest, fixedA, fixed: names };
}

// A profile { x, values } against the device's x (1.x's): x strictly increasing, read linearly
// inside and constantly beyond its ends (profileAt).
function profile(v, path, what, ok, okText) {
  const form = `${path} must be a profile { x, values }: two arrays of the same length, positions (m, the device's x) and ${what}`;
  need(isObject(v), `${form}, got ${shown(v)}`);
  fields(v, path, ['x', 'values']);
  need(Array.isArray(v.x) && Array.isArray(v.values) && v.x.length > 0 && v.x.length === v.values.length, form);
  v.x.forEach((xk, k) => need(Number.isFinite(xk) && (k === 0 || xk > v.x[k - 1]), `${path}.x must be finite and strictly increasing, but x[${k}] is ${shown(xk)}`));
  v.values.forEach((y, k) => need(Number.isFinite(y) && ok(y), `${path}.values[${k}] must be ${okText}, got ${shown(y)}`));
  return { x: Float64Array.from(v.x), values: Float64Array.from(v.values) };
}
// A region's starting concentration of species i at x (mol/m³; NaN where none is given).
export function c0At(reg, i, x) {
  return reg.c0Profile?.[i] ? reg.c0Profile[i].at(x) : reg.c0[i];
}
// Whether the definition wrote a region's c0, for some species a number or a profile (a host's is
// always written, a conductor takes none, and a Maxwell–Stefan closure's own profile counts: it is
// fixed by the others' or, for one species alone, by its volume). Where no region's is, each seed is
// the cold start's guess (advance's null start at a held current: the device at rest).
export function c0Given(reg) {
  return (reg.c0Profile ?? []).some(Boolean) || Array.from(reg.c0 ?? []).some(Number.isFinite);
}
// Whether the c0 written has a shape a steady solve wouldn't keep: a species' c0 a profile somewhere, or
// different numbers in two regions (a step). solve() keeps a sealed stretch's total, not its shape, so
// from such a c0 a steady solve is no start for advance: a closed junction's comes out mixed.
export function c0Shaped(spec) {
  const seen = new Map();
  for (const reg of spec.regions) {
    if (reg.c0Profile?.some(Boolean)) return true;
    Array.from(reg.c0 ?? []).forEach((v, i) => {
      if (!Number.isFinite(v)) return;
      const w = seen.get(i);
      if (w === undefined) seen.set(i, [v, v]);
      else seen.set(i, [Math.min(w[0], v), Math.max(w[1], v)]);
    });
  }
  for (const [lo, hi] of seen.values()) if (hi - lo > 1e-9 * hi) return true;
  return false;
}
export function profileAt({ x, values: c }, at) {
  if (at <= x[0]) return c[0];
  const last = x.length - 1;
  if (at >= x[last]) return c[last];
  let lo = 0, hi = last;
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (x[mid] <= at) lo = mid; else hi = mid; }
  return c[lo] + ((c[hi] - c[lo]) * (at - x[lo])) / (x[hi] - x[lo]);
}

/** A region's material as it is at x: a graded region's μ°, cRef, D and ε there, the rest the material's. */
export function gradedAt(mat, reg, x) {
  if (!reg.gradeEpsr && !reg.grade?.some(Boolean)) return mat;
  const mu0 = Float64Array.from(mat.mu0), cRef = Float64Array.from(mat.cRef), D = Float64Array.from(mat.D);
  reg.grade.forEach((gr, i) => {
    if (gr?.mu0) mu0[i] = profileAt(gr.mu0, x);
    if (gr?.cRef) cRef[i] = profileAt(gr.cRef, x);
    if (gr?.D) D[i] = profileAt(gr.D, x);
  });
  return { ...mat, mu0, cRef, D, epsr: reg.gradeEpsr ? profileAt(reg.gradeEpsr, x) : mat.epsr };
}

// A graded region (1.x's grade): a species' μ° (J/mol), cRef (mol/m³) and D (m²/s), and the
// region's epsr, as profiles against the device's x (or numbers, constant) in place of its material's: μ° and cRef read at
// each node, D and ε at each segment's midpoint (features.js gradedAt). cRef only of an ideal or
// Fermi–Dirac species; nothing in a conductor; nothing switching a motion or the electrostatics on
// or off (a D or an ε graded where the material's is 0).
function gradeOf(raw, path, mat, species, speciesIndex) {
  const grade = new Array(species.length).fill(null);
  let gradeEpsr = null;
  if (raw === undefined) return { grade, gradeEpsr };
  need(isObject(raw), `${path} must map species names to { mu0, cRef, D } (each a number or a profile { x, values }), and may give epsr, the same`);
  need(!mat.conductor, `${path}: '${mat.name}' is a conductor, whose species have no concentrations to grade`);
  const read = (v, k, at, what, ok, okText) => {
    if (v[k] === undefined) return null;
    // (a number: the same value across the region, in place of its material's)
    if (typeof v[k] === 'number') {
      need(Number.isFinite(v[k]) && ok(v[k]), `${at}.${k} must be ${okText}, got ${shown(v[k])}`);
      return { x: Float64Array.of(0, 1), values: Float64Array.of(v[k], v[k]) };
    }
    need(isObject(v[k]), `${at}.${k} must be a number or a profile { x, values } against the device's x (${what}), got ${shown(v[k])}`);
    return profile(v[k], `${at}.${k}`, what, ok, okText);
  };
  for (const [sname, v] of Object.entries(raw)) {
    const at = `${path}.${sname}`;
    if (sname === 'epsr' && !speciesIndex.has('epsr')) {
      need(mat.epsr > 0, `${at}: '${mat.name}' is strictly neutral (epsr 0), and a graded permittivity would make it otherwise; give the material an epsr > 0`);
      need(!mat.models.some((md) => md.type === 'debye-huckel'), `${at}: '${mat.name}' has Debye–Hückel statistics, whose ε is their own: grading the region's would part Poisson's from the activities'`);
      gradeEpsr = read(raw, 'epsr', path, 'relative permittivities', (e) => e > 0, 'a relative permittivity > 0');
      continue;
    }
    need(speciesIndex.has(sname), `${at}: unknown species '${sname}' (or epsr, the permittivity)`);
    const i = speciesIndex.get(sname);
    need(mat.present[i], `${at}: '${sname}' is absent from material '${mat.name}'`);
    need(isObject(v), `${at} must be { mu0, cRef, D }, each a number or a profile { x, values } against the device's x`);
    fields(v, at, ['mu0', 'cRef', 'D']);
    need(v.cRef === undefined || mat.modelOf[i] < 0 || mat.models[mat.modelOf[i]].type === 'fermi-dirac', `${at}.cRef: '${sname}' has ${mat.models[mat.modelOf[i]]?.type} statistics in '${mat.name}'; only an ideal or Fermi–Dirac species' cRef can be graded (its mu0 and D can)`);
    need(v.D === undefined || mat.D[i] > 0, `${at}.D: '${sname}' doesn't move in '${mat.name}' (D 0), and a graded D would make it move; give the material a D > 0`);
    grade[i] = {
      mu0: read(v, 'mu0', at, 'standard chemical potentials (J/mol)', () => true, 'finite'),
      cRef: read(v, 'cRef', at, 'reference concentrations (mol/m³)', (c) => c > 0, 'a concentration > 0 (mol/m³)'),
      D: read(v, 'D', at, 'diffusion coefficients (m²/s)', (d) => d > 0, 'a diffusion coefficient > 0 (m²/s)'),
    };
  }
  return { grade, gradeEpsr };
}

// A material's statistics (src/statistics.js; 1.x's spelling): a list of models, each naming the
// species it covers (a species in at most one; the rest ideal). Each becomes a parameter block M
// for the store and flux laws: fermi-dirac ({ order: 1/2 (default) | 0 }, each species its own
// model), lattice ({ cMax }), redlich-kister ({ cMax, A: [J/mol] }, one species, convex: refused
// where 1 + x(1 − x)g′/RT ≤ 0 anywhere on (0, 1), a miscibility gap, since with μ̄ the unknown such an
// isotherm has three compositions at one level), debye-huckel ({ epsr (the solvent's; the
// material's if it has one), a (m, default 0, the limiting law) }, charged species; its fold
// checked at every state, conditions.js). 1.x's insertion statistics are a host's inserted species
// here (a conductor's inserted); custom (a function) isn't data, so planned.
function statisticsOf(list, path, { present, cRef, epsr, species, speciesIndex, RT, name }) {
  if (list === undefined) return { models: [], modelOf: new Int32Array(species.length).fill(-1), slotOf: new Int32Array(species.length).fill(-1) };
  need(Array.isArray(list), `${path} must be a list of models ({ type, species, … })`);
  const models = [], modelOf = new Int32Array(species.length).fill(-1), slotOf = new Int32Array(species.length).fill(-1);
  list.forEach((sm, k) => {
    const sp = `${path}[${k}]`;
    need(isObject(sm), `${sp} must be { type, species, … }`);
    const type = sm.type;
    need(type !== 'insertion', `${sp}.type: 'insertion' is a host's here: a conductor material's inserted species (materials.<host>.inserted, neutral Li⁰ on a lattice)`);
    need(type !== 'custom', `${sp}.type: 'custom' statistics (a function) aren't data: planned`);
    need(['ideal', 'fermi-dirac', 'lattice', 'redlich-kister', 'debye-huckel'].includes(type), `${sp}.type must be ideal, fermi-dirac, lattice, redlich-kister or debye-huckel, got ${shown(type)}`);
    const allowed = { ideal: [], 'fermi-dirac': ['order'], lattice: ['cMax'], 'redlich-kister': ['cMax', 'A'], 'debye-huckel': ['epsr', 'a'] }[type];
    fields(sm, sp, ['type', 'species', ...allowed]);
    need(Array.isArray(sm.species) && sm.species.length > 0, `${sp}.species must list the species it covers`);
    const idx = sm.species.map((n) => {
      need(speciesIndex.has(n), `${sp}.species: unknown species ${shown(n)}`);
      const i = speciesIndex.get(n);
      need(present[i], `${sp}.species: '${n}' is absent from '${name}'`);
      need(modelOf[i] < 0 && !models.some((md) => md.ideal?.includes(i)), `${sp}.species: '${n}' is in two models`);
      return i;
    });
    need(new Set(idx).size === idx.length, `${sp}.species: a species listed twice`);
    if (type === 'ideal') { models.push({ ideal: idx }); return; }
    const add = (ids, M) => { const mk = models.length; models.push({ type, species: ids, M: Float64Array.from(M) }); ids.forEach((i, a) => { modelOf[i] = mk; slotOf[i] = a; }); };
    if (type === 'fermi-dirac') {
      const order = sm.order === undefined ? 0.5 : sm.order;
      need(order === 0.5 || order === 0, `${sp}.order: 1/2 (a 3D band) or 0 (2D), got ${shown(order)}`);
      for (const i of idx) add([i], [order === 0.5 ? KIND.fermiHalf : KIND.fermiZero, 1, cRef[i]]);
    } else if (type === 'lattice') {
      const cMax = positive(sm.cMax, `${sp}.cMax (sites, mol/m³)`);
      add(idx, [KIND.lattice, idx.length, cMax, ...idx.map((i) => cRef[i])]);
    } else if (type === 'redlich-kister') {
      need(idx.length === 1, `${sp}.species: Redlich–Kister covers one species on its own sites`);
      const cMax = positive(sm.cMax, `${sp}.cMax (sites, mol/m³)`);
      need(Array.isArray(sm.A) && sm.A.every((v) => Number.isFinite(v)), `${sp}.A must be a list of J/mol (the excess's coefficients; [Ω] a regular solution)`);
      const A = sm.A.map((v) => v / RT), { least, at } = rkConvex(A);
      need(least > 1e-9, `${sp}: not convex near x = ${at.toFixed(3)} (1 + x(1 − x)·g′(x)/RT = ${least.toPrecision(3)} ≤ 0: a miscibility gap, Ω ≥ 2RT for a regular solution). With μ̄ the unknown, a composition inside the gap has three at one level; phase separation (Cahn–Hilliard) is planned`);
      add(idx, [KIND.redlichKister, 1, cMax, cRef[idx[0]], A.length, ...A]);
    } else {
      for (const i of idx) need(species[i].z !== 0, `${sp}.species: '${species[i].name}' is neutral; Debye–Hückel's activity coefficients are an ion's`);
      // (one model a solution: its κ is over the model's ions, and a solution has one ionic strength; two
      // models would make two κ, and the answer move by percents on a digit of ε_r)
      const k0 = list.findIndex((q) => isObject(q) && q.type === 'debye-huckel');
      need(k0 === k, `${sp}: '${name}' has Debye–Hückel statistics already (${path}[${k0}]): a solution has one ionic strength, so one model covers its ions in Debye–Hückel's κ (two would part it): list them in one model`);
      const er = sm.epsr === undefined ? epsr : positive(sm.epsr, `${sp}.epsr (the solvent's)`);
      need(er > 0, `${sp}.epsr: '${name}' is strictly neutral (ε = 0); give the solvent's ε_r for Debye–Hückel's theory`);
      const a = sm.a === undefined ? 0 : nonNegative(sm.a, `${sp}.a (m, the distance of closest approach)`);
      const Q = (FARADAY * FARADAY) / (er * EPS0 * RT), lB = Q / (4 * Math.PI * AVOGADRO);
      add(idx, [KIND.debyeHuckel, idx.length, Q, lB, a, ...idx.map((i) => cRef[i]), ...idx.map((i) => species[i].z)]);
    }
  });
  return { models, modelOf, slotOf };
}

// A contact bath's dimensionless excesses in its own phase. It gives no level to an omitted
// species, and that species contributes zero to the reservoir's occupancy or ionic strength.
export function bathExcesses(mat, name, species, cRefOf, c, RT, path) {
  const mp = `materials.${name}`;
  const epsr = nonNegative(mat.epsr, `${mp}.epsr`);
  const present = species.map((s) => Object.hasOwn(mat.species, s.name));
  const speciesIndex = new Map(species.map((s, i) => [s.name, i]));
  const cRef = species.map((s, i) => present[i] ? cRefOf(s.name) : undefined);
  const { models } = statisticsOf(mat.statistics, `${mp}.statistics`, { present, cRef, epsr, species, speciesIndex, RT, name });
  const excess = new Map();
  for (const md of models) {
    if (!md.M) continue;
    const names = md.species.map((i) => species[i].name);
    const cc = names.map((n) => Object.hasOwn(c, n) ? c[n] : 0);
    if (!cc.some((v) => v > 0)) continue;
    if (md.type === 'debye-huckel') {
      need(dhCompositionAdmissible(md.M, cc), `${path}: '${name}'s Debye–Hückel composition is at or beyond the dilute branch's fold: lower the ionic strength or use a model for concentrated solutions`);
    }
    for (const [a, n] of names.entries()) {
      if (!Object.hasOwn(c, n)) continue;
      const x = excessAt(md.M, a, cc);
      need(Number.isFinite(x), `${path}: no composition of '${name}'s ${md.type} statistics at ${names.map((n, i) => `${n}: ${cc[i]}`).join(', ')} mol/m³`);
      excess.set(n, x);
    }
  }
  return excess;
}

// A terminal's drive (a contact's or a port's): held at V (the default), driven by a current I
// (A/m², positive into the device), or a source V behind a series resistance R (Ω·m²).
function driveOf(given, path) {
  const cdef = given.R === 0 ? { ...given, R: undefined } : given; // (no resistance: V itself, as a call's R: 0 is)
  need(cdef.V === undefined || typeof cdef.V === 'number', `${path}.V: a waveform is a control of advance(), not part of the device: give a number here, and the waveform to advance({ V: { name: wave } })`);
  need(cdef.I === undefined || typeof cdef.I === 'number', `${path}.I: a waveform is a control of advance(), not part of the device: give a number here, and the waveform to advance({ I: { name: wave } })`);
  need(cdef.V === undefined || cdef.I === undefined, `${path}: give V (held, or behind R) or I (a held current), not both`);
  need(cdef.R === undefined || cdef.I === undefined, `${path}.R: a series resistance is behind a voltage source (V and R); with a held current it changes nothing`);
  const drive = cdef.I !== undefined ? 'I' : cdef.R !== undefined ? 'R' : 'V';
  return {
    drive, V: cdef.V === undefined ? 0 : finite(cdef.V, `${path}.V`),
    I: drive === 'I' ? finite(cdef.I, `${path}.I`) : null, R: drive === 'R' ? positive(cdef.R, `${path}.R (Ω·m²)`) : null,
  };
}

// What region r's ports ask of its grid (grid.js regionCells; portsOf checks the ports after), in m from its left end. edges: where the windows that hold a level start and
// stop inside it. fine: where a current changes abruptly, those edges that face another level of the same species across a gap (another window's, or a device end's contact's), and
// the steps: where a plate stops whose charge per volt is over a hundredth of the charge c0 and the doping write (a transistor's gate; a membrane's isn't). tol: how near is the same place, in device x.
function portPlaces(def, regions, r, species, { epsr, D, cRef }, RT) {
  const rates = [];
  const { length, name, c0, fixedCharge } = regions[r], tol = roundOff(length, regions.slice(0, r + 1).reduce((x, reg) => x + reg.length, 0)), windows = new Map(), edges = [], fine = [], steps = [];
  const put = (list, places) => { for (const x of places) if (x > tol && x < length - tol) list.push(x); };
  const holds = (p) => (isObject(p?.species) ? Object.keys(p.species).filter((i) => (p.species[i]?.type ?? p.species[i]) === 'equilibrium') : []), add = (i, w) => windows.set(i, [...(windows.get(i) ?? []), w]);
  let dense = 0;
  const ions = species.reduce((t, { z }, i) => t + (c0?.[i] > 0 ? Math.abs(z) * c0[i] : 0), Math.abs(fixedCharge) / FARADAY);
  for (const p of Array.isArray(def.ports) ? def.ports : []) if (isObject(p) && (p.region === r || p.region === name)) {
    const w = [p.from ?? 0, p.to ?? length];
    if (!w.every(Number.isFinite)) continue;
    for (const i of holds(p)) { add(i, w); put(edges, w); }
    // A rate per unit η draws from a length √(Dc/rate). A gated membrane's G is a maximum, not its resting leak.
    if (!Object.keys(p.gates ?? {}).length) for (const [i, { name: key, z }] of species.entries()) {
      const link = p.species?.[key];
      if (!(D?.[i] > 0) || !(link?.type === 'conductance' || link?.type === 'exchange')) continue;
      const rate = z ? (link.G * RT) / (z * z * FARADAY * FARADAY) : link.k;
      const c = c0[i] > 0 ? c0[i] : z && -fixedCharge / z > 0 ? -fixedCharge / (z * FARADAY) : cRef[i];
      const ell = Math.sqrt(D[i] * c / rate);
      if (ell > 0 && ell < length) for (const [end, x] of w.entries()) if (x > tol && x < length - tol) {
        rates.push({ x, ell, width: w[1] - w[0], i, end, level: link.mu ?? link.offset ?? p.offset ?? 0 });
      }
    }
    const held = (p.area * p.capacitance?.C) / FARADAY;
    if (held > 1e-2 * ions) { put(steps, w); dense = Math.max(dense, held); }
  }
  if (edges.length) {
    if (r === 0) for (const i of holds(def.contacts?.left)) add(i, [0, 0]);
    if (r === regions.length - 1) for (const i of holds(def.contacts?.right)) add(i, [length, length]);
    for (const list of windows.values()) {
      list.sort((a, b) => a[0] - b[0] || a[1] - b[1]).forEach(([from], k) => { if (k && from > list[k - 1][1] + tol) put(fine, [list[k - 1][1], from]); });
    }
  }
  const apart = (list) => list.sort((a, b) => a - b).filter((x, k) => !k || x - list[k - 1] > tol);
  return edges.length || steps.length || rates.length ? { rates, edges: apart(edges), fine: apart(fine), steps: apart(steps), layer: Math.sqrt((epsr * EPS0 * RT) / (dense + ions)) / FARADAY, tol } : null;
}
// A place written in device x meets a region start summed from lengths some ulps of x apart: 1e-12 of the region's length or of its far end's x, whichever is larger.
const roundOff = (length, end) => 1e-12 * Math.max(length, Math.abs(end));

// Internal ports (1.x's): an outside phase at the port's terminal
// voltage, acting through a window [from, to] (m from its region's left end; the whole region by
// default) of one region. Per volume, each node's share of the window is the overlap of its box with
// it (so the window holds a·(to − from) of electrode, and (to − from) of exchange, on any grid; a
// window of no width is refused, a capacitance or an exchange at a point being a face's). In it, any
// of:
// - species links: 'equilibrium' holds the species' level at each node inside the
//   window (its x in [from, to]) at the outside's, its supply the held boxes' completed balances
//   (the grid has a node at each edge: portPlaces); a
//   conductance { G } (S/m³; charged) or an exchange { k } (mol/(m³·s); neutral) passes
//   G·RT/(z²F²)·(η_out − η) or k·(η_out − η) per volume, dissipative. The outside's level: z·(V +
//   offset) for a charged species (offset 0 by default for the terminal species alone, the port's
//   own offset), μ for a neutral one (J/mol), or from a bath's composition (below). A held level
//   at a region's last node is held there, the face's tie carrying it on (1.x held it at the next
//   region's first node instead, a workaround for its block solver: ties.js keeps such a tie a
//   multiplier); two holds on one level (two ports, or a port and a contact, on nodes one
//   equilibrium link ties) are refused, and so is a window that reaches a device end node whose
//   contact holds the species (the two levels one cell apart: a current set by the grid);
// - a capacitance { C (F/m²), zeroCharge (V − φ at zero charge, V) } per area of electrode (area,
//   m²/m³), its plate on the port's side and the window's charge balance the opposite;
// - gates (with a capacitance): at each node, each gate a fraction with Hodgkin–Huxley
//   kinetics in the voltage across the capacitance there, V_m = φ − (V − zeroCharge); a
//   conductance link names the gates that scale it (G·Π x^p);
// - a bath { c, reference?, offset? }: the outside's composition, each linked species' level there
//   μ° + RT·ln(c/c_ref) (ideal statistics; its region ungraded for it), against the outside's φ: the
//   port's V with no reference or 'phi', else the port's V is the reading of the reference's electrode
//   in the bath (a charged species of it, or a kit electrode { ion, offset }) less offset (the
//   public definition requires the reference, api-definition.js);
// - reactions (Butler–Volmer, as at a conductor's face), their participants the region's species
//   at the node, the port's outside phase (its terminal species at activity 1 and level
//   z·(V + offset)), and the electrode's surface species;
// - surface (with reactions): species on the electrode's sites, Γ (capacity, mol/m² of
//   electrode) shared, a Langmuir lattice: μ = μ° + RT·ln(θ/θ₀), θ₀ = 1 − Σθ; each a level per
//   node storing Γ·θ per area of electrode. In a reaction's prefactor a surface species counts at
//   its coverage, and the reaction holds m = max(Δ, 0) bare sites in its transition state (Δ the
//   sites it fills going forward; m ≥ 1 with bare: true): forward ∝ θ₀^m, backward ∝ θ₀^(m − Δ).
//   A chemical step (no outside participant, a surface species taking part: Tafel's 2 Hads = H2)
//   is Butler–Volmer with α = 0 (none given), k0·Π (reactants' c/c_ref or θ)^|ν|·θ₀^m·(1 − e^{−A}).
// On a conductor a port is a wire: no window, its carrier's link alone, G per area (S/m²)
// spread over the region's length. Each port is a terminal with its own drive, named by its name.
function portsOf(def, regions, materials, species, speciesIndex, grid, contacts, geometry, faces, RT) {
  const Acs = geometry.type !== 'planar' ? crossSection(geometry) : null, VT = RT / FARADAY;
  need(def.ports === undefined || Array.isArray(def.ports), 'ports must be an array');
  const names = new Set(['left', 'right']), claimed = new Set();
  const ports = (def.ports ?? []).map((pdef, k) => {
    const path = `ports[${k}]`;
    need(isObject(pdef), `${path} must be an object`);
    fields(pdef, path, ['name', 'region', 'from', 'to', 'V', 'I', 'R', 'terminal', 'offset', 'area', 'capacitance', 'reactions', 'species', 'surface', 'gates', 'bath'], []);
    need(typeof pdef.name === 'string' && pdef.name.length > 0, `${path}.name must be a string (the port's terminal is named by it)`);
    keyName(pdef.name, `${path}.name`, 'the port\'s name');
    need(!names.has(pdef.name), `${path}.name ${shown(pdef.name)} is already a terminal's (left and right are the contacts')`);
    names.add(pdef.name);
    const r = typeof pdef.region === 'number' ? pdef.region : regions.findIndex((reg) => reg.name === pdef.region);
    need(Number.isInteger(r) && r >= 0 && r < regions.length, `${path}.region: no region ${shown(pdef.region)} (a name or an index)`);
    const reg = regions[r], mat = materials[reg.material];
    // a conductor (not a host): a wire to the whole of it
    const wire = Boolean(mat.conductor) && !mat.inserted;
    need(!wire || (pdef.from === undefined && pdef.to === undefined), `${path}: '${reg.name}' is a conductor, and a port on a conductor is a wire to the whole of it: give no window (from, to)`);
    const from0 = pdef.from === undefined ? 0 : finite(pdef.from, `${path}.from (m from the region's left end)`);
    const to0 = pdef.to === undefined ? reg.length : finite(pdef.to, `${path}.to (m from the region's left end)`);
    // (either end past the region by round-off is at the end)
    const slack = roundOff(reg.length, grid.x[grid.regionEnd[r]]);
    // (a message's window in device x, as the definition's window: [x0, x1] writes it; from and to are metres
    // into the region, its internal spelling)
    const X = (v) => Number((grid.x[grid.regionStart[r]] + v).toPrecision(12));
    need(from0 >= -slack && to0 <= reg.length + slack, `${path}: the window [${X(from0)}, ${X(to0)}] must lie in '${reg.name}', [${X(0)}, ${X(reg.length)}] in device x`);
    const from = Math.max(from0, 0), to = Math.min(to0, reg.length);
    need(to > from, `${path}: the window [${X(from)}, ${X(to)}] has no width: a port holds a·(x1 − x0) of electrode and (x1 − x0) of exchange, and at a point that's a face's (a capacitive face or contact)`);
    // each node's share of the window: its box's overlap with it (m per m² of cross-section; with a geometry
    // its volume, ∫A dx over the overlap, since by length a sphere's window would hold too much); and the
    // nodes inside it, x in [from, to], which a held level holds
    const x0 = grid.x[grid.regionStart[r]], nodes = [], inside = [];
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
      const lo = g === grid.regionStart[r] ? grid.x[g] : (grid.x[g - 1] + grid.x[g]) / 2;
      const hi = g === grid.regionEnd[r] ? grid.x[g] : (grid.x[g] + grid.x[g + 1]) / 2;
      const a = Math.max(lo, x0 + from), b = Math.min(hi, x0 + to), w = b - a;
      // (an overlap of rounding alone, where the window ends at the box's, is none: a plate of 1e-22 m there leaves a jump singular)
      if (w > slack) nodes.push({ g, w: Acs ? Acs.integral(a, b) : w });
    }
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) if (grid.x[g] >= x0 + from - slack && grid.x[g] <= x0 + to + slack) inside.push(g);
    // (on another device's nodes, a carry's, which need not be at its edges, a thin window may have none inside: it takes the nearest no port before it has)
    if (!inside.length) {
      const off = (g) => (claimed.has(g) ? Infinity : Math.abs(grid.x[g] - x0 - (from + to) / 2));
      let near = grid.regionStart[r];
      for (let g = near + 1; g <= grid.regionEnd[r]; g++) if (off(g) < off(near)) near = g;
      inside.push(near);
    }
    if (Object.values(pdef.species ?? {}).some((l) => (l?.type ?? l) === 'equilibrium')) inside.forEach((g) => claimed.add(g));
    const { drive, V, I, R } = driveOf(pdef, path);
    let terminal = null;
    if (pdef.terminal !== undefined) {
      need(speciesIndex.has(pdef.terminal), `${path}.terminal: unknown species ${shown(pdef.terminal)}`);
      terminal = speciesIndex.get(pdef.terminal);
      need(species[terminal].z !== 0, `${path}.terminal: '${pdef.terminal}' is neutral; name a charged one`);
    }
    need(pdef.offset === undefined || terminal !== null, `${path}.offset: the terminal species' level is z·(V + offset); give the terminal`);
    const offset = pdef.offset === undefined ? 0 : finite(pdef.offset, `${path}.offset (V_terminal − V, V)`);
    let capacitance = null;
    if (pdef.capacitance !== undefined) {
      const cp = `${path}.capacitance`;
      need(isObject(pdef.capacitance), `${cp} must be { C, zeroCharge }`);
      fields(pdef.capacitance, cp, ['C', 'zeroCharge']);
      need(!mat.phiFree && !mat.conductor, `${cp}: '${reg.name}' has no φ for a capacitance to hold against`);
      capacitance = { C: positive(pdef.capacitance.C, `${cp}.C (F/m²)`), zeroCharge: finite(pdef.capacitance.zeroCharge, `${cp}.zeroCharge (V − φ at zero charge, V)`) };
    }
    // gates: they follow the voltage across the port's capacitance (a membrane's)
    const gates = gatesOf(pdef.gates, `${path}.gates`);
    need(gates.length === 0 || capacitance, `${path}.gates: a gate follows the voltage across the port's capacitance (a membrane's), V_m = φ − (V − zeroCharge): give the port one`);
    // a bath: the outside's composition, each linked species' level there μ° + RT·ln(c/c_ref), the
    // port's V the outside's φ
    let bath = null;
    if (pdef.bath !== undefined) {
      const bp = `${path}.bath`;
      need(isObject(pdef.bath) && isObject(pdef.bath.c), `${bp} must be { c: { species: concentration (mol/m³) }, reference? }`);
      fields(pdef.bath, bp, ['c', 'reference', 'offset']);
      need(!mat.conductor, `${bp}: '${reg.name}' is a conductor, which has no μ° or c_ref for a composition outside to set its carrier's level by; link its carrier (an offset from the port's V)`);
      bath = new Map();
      for (const [sname, c] of Object.entries(pdef.bath.c)) {
        need(speciesIndex.has(sname), `${bp}.c.${sname}: unknown species '${sname}'`);
        const i = speciesIndex.get(sname);
        need(mat.present[i], `${bp}.c.${sname}: '${sname}' is absent from '${reg.name}', so its level outside means nothing here`);
        bath.set(i, positive(c, `${bp}.c.${sname} (mol/m³; a trace, not 0, for a species the bath barely holds)`));
      }
    }
    const bathLevel = (i, lpath) => {
      const c = bath?.get(i);
      if (c === undefined) return undefined;
      need(!(mat.modelOf?.[i] >= 0), `${lpath}: '${species[i].name}' has non-ideal statistics in '${reg.name}', and a bath's level through them is planned; give the link its level (an offset, or mu)`);
      need(!reg.grade?.[i]?.mu0 && !reg.grade?.[i]?.cRef, `${lpath}: '${reg.name}' grades '${species[i].name}'s mu0 or cRef, so a composition outside gives no one level across the window; give the link its level (an offset, or mu)`);
      return mat.mu0[i] + RT * Math.log(c / mat.cRef[i]); // μ̄ − zFφ outside, J/mol
    };
    // the bath's reference: none or 'phi', the port's V is the outside's φ (a salt bridge's idealisation); a
    // charged species of the bath, its own electrode, or a kit electrode { ion, offset } (AgAgCl at the
    // device's T), the port's V that electrode's reading less the bath's offset. shift = φ_outside − V,
    // so each linked charged species sits at its level there.
    let shift = 0;
    if (bath && pdef.bath.reference !== undefined && pdef.bath.reference !== 'phi') {
      const rp = `${path}.bath.reference`, raw = pdef.bath.reference;
      need(typeof raw === 'string' || (isObject(raw) && typeof raw.ion === 'string' && typeof raw.offset === 'number'), `${rp}: a species of the bath ('Cl-'), a kit electrode { ion, offset } (AgAgCl, SHE) or 'phi', got ${shown(raw)}`);
      const ion = typeof raw === 'string' ? raw : raw.ion;
      let electrode = 0;
      if (typeof raw !== 'string') {
        finite(raw.offset, `${rp}.offset`);
        electrode = referenceAt(raw, def.T).offset;
      }
      const r = speciesIndex.get(ion);
      need(r !== undefined && bath.has(r) && species[r].z !== 0, `${rp}: '${ion}' must be a charged species of the bath (${[...bath.keys()].filter((i) => species[i].z !== 0).map((i) => species[i].name).join(', ')})`);
      const offset = pdef.bath.offset === undefined ? 0 : finite(pdef.bath.offset, `${path}.bath.offset (V)`);
      shift = electrode + offset - bathLevel(r, rp) / (species[r].z * FARADAY);
    } else if (bath) need(pdef.bath.offset === undefined, `${path}.bath.offset: an offset places a reference species, and a bath read as φ has none`);
    // species links
    need(pdef.species === undefined || isObject(pdef.species), `${path}.species must map species names to links ('equilibrium', { type: 'conductance', G }, { type: 'exchange', k })`);
    need(pdef.species === undefined || !mat.inserted, `${path}.species: a link into an insertion host is planned (its species meet a port through a reaction)`);
    const links = species.map(() => null);
    for (const [sname, raw] of Object.entries(pdef.species ?? {})) {
      const lpath = `${path}.species.${sname}`;
      need(speciesIndex.has(sname), `${lpath}: unknown species '${sname}'`);
      const i = speciesIndex.get(sname), z = species[i].z;
      const link = typeof raw === 'string' ? { type: raw } : raw;
      need(isObject(link) && ['blocked', 'equilibrium', 'conductance', 'exchange'].includes(link.type), `${lpath}: a link is 'equilibrium', 'blocked', { type: 'conductance', G } or { type: 'exchange', k }`);
      fields(link, lpath, { blocked: ['type'], equilibrium: ['type', 'offset', 'mu'], conductance: ['type', 'G', 'offset', 'gates'], exchange: ['type', 'k', 'mu'] }[link.type]);
      if (link.type === 'blocked') continue;
      need(mat.present[i], `${lpath}: '${sname}' is absent from '${reg.name}'`);
      if (wire) need(i === mat.conductor.species, `${lpath}: a wire passes only its conductor's carrier, '${species[mat.conductor.species].name}'`);
      const fromBath = link.mu === undefined && link.offset === undefined ? bathLevel(i, lpath) : undefined;
      const out = { type: link.type };
      if (z === 0) {
        need(link.type !== 'conductance', `${lpath}: a neutral species exchanges by { type: 'exchange', k, mu } (a conductance carries charge)`);
        need(link.offset === undefined, `${lpath}.offset: a neutral species' level outside is its μ, not an offset from a voltage`);
        out.mu = finite(link.mu ?? fromBath, `${lpath}.mu (the outside's μ, J/mol${bath ? `; or give '${sname}' in the bath` : ''})`);
      } else {
        need(link.type !== 'exchange', `${lpath}: a charged species passes by { type: 'conductance', G } (an exchange is a neutral species')`);
        need(link.mu === undefined, `${lpath}.mu: a charged species' level outside is an offset from the port's voltage, not a μ`);
        const o = link.offset ?? (fromBath !== undefined ? fromBath / (z * FARADAY) + shift : !bath && i === terminal ? offset : undefined);
        need(o !== undefined, bath ? `${lpath}: give '${sname}' in the bath (or an offset, V_i − V)` : `${lpath}.offset: give V_i − V (V); only the terminal species defaults (to the port's offset)`);
        out.offset = finite(o, `${lpath}.offset (V_i − V, V)`);
      }
      // (on a wire, G is per area, S/m², a resistance R·A to the port as G = 1/(R·A), spread over its length)
      if (link.type === 'conductance') out.G = wire ? nonNegative(link.G, `${lpath}.G (S/m² on a conductor)`) / reg.length : nonNegative(link.G, `${lpath}.G (S/m³)`);
      if (link.type === 'exchange') out.k = positive(link.k, `${lpath}.k (mol/(m³·s))`);
      out.gates = [];
      if (link.gates !== undefined) {
        need(isObject(link.gates) && Object.keys(link.gates).length > 0, `${lpath}.gates must map the port's gate names to exponents`);
        out.gates = Object.entries(link.gates).map(([gname, p]) => {
          need(gates.some((x) => x.name === gname), `${lpath}.gates.${gname}: the port has no gate '${gname}' (it has ${gates.map((x) => x.name).join(', ') || 'none'})`);
          need(Number.isInteger(p) && p >= 1, `${lpath}.gates.${gname}: an exponent is a positive integer, got ${shown(p)}`);
          return { gate: gates.findIndex((x) => x.name === gname), power: p };
        });
      }
      if (link.type === 'equilibrium') {
        // the nodes it holds: inside the window. One that reaches a device end node whose contact holds the
        // species is refused: the contact's level and the port's would meet one cell apart, the whole drop on
        // that cell, so the current between them would be the mesh's (∝ 1/h, with no limit as h → 0)
        const end = inside.find((g) => (g === 0 && contacts.left.links[i].type === 'equilibrium') || (g === grid.nNodes - 1 && contacts.right.links[i].type === 'equilibrium'));
        if (end !== undefined) {
          const side = end === 0 ? 'left' : 'right';
          need(false, `${lpath}: the window [${X(from)}, ${X(to)}] reaches the ${side} contact, which holds '${sname}' at its own level: the two levels would meet one cell apart, so the current between them would be the grid's, growing as 1/h; end the window short of the contact (window: [x0, x1] with ${side === 'left' ? `x0 > ${X(0)}` : `x1 < ${X(reg.length)}`}, the distance its drop then sits across), or block '${sname}' at the contact`);
        }
        out.held = inside;
      }
      links[i] = out;
    }
    const used = new Set(links.flatMap((l) => (l ? l.gates.map((g) => g.gate) : [])));
    gates.forEach((g, q) => need(used.has(q), `${path}.gates.${g.name}: no link names it`));
    // the electrode's surface: species on its sites, one capacity Γ, a Langmuir lattice
    const surface = surfaceOf(pdef.surface, `${path}.surface`, speciesIndex);
    need(pdef.reactions === undefined || Array.isArray(pdef.reactions), `${path}.reactions must be an array`);
    const reactions = (pdef.reactions ?? []).map((rdef, q) => {
      const rp = `${path}.reactions[${q}]`;
      need(isObject(rdef), `${rp} must be an object`);
      oneSided(rdef, rp);
      fields(rdef, rp, ['equation', 'nu', 'k0', 'alpha', 'lambda', 'bare', 'fixed', 'saturating']);
      const all = stoichiometry(rdef, rp), where = rdef.equation === undefined ? `${rp}.nu` : `${rp}.equation`;
      need(new Set(all.map((t) => t.name)).size === all.length, `${where}: a participant appears twice; give the net reaction`);
      // (a participant neither a species nor the port's surface species is fixed: a solid's, a gas's, at its μ)
      const onSurface = (name) => surface.some((x) => x.name === name);
      const { terms, fixedA, fixed } = fixedOf(rdef, all, rp, where, RT, (name) => speciesIndex.has(name) || onSurface(name), [...speciesIndex.keys(), ...surface.map((x) => x.name)],
        (name) => (onSurface(name) ? "the port's surface species" : 'a species of the device'), "is neither a species nor the port's surface species");
      const nu = terms.map((t) => {
        const s = surface.findIndex((x) => x.name === t.name);
        if (s >= 0) return { s, nu: t.nu, at: 'surface' };
        const i = speciesIndex.get(t.name), at = mat.present[i] ? 'node' : i === terminal ? 'outside' : null;
        need(at, `${where}: '${t.name}' is neither in '${reg.name}' nor the port's terminal (its outside phase holds its terminal species alone)`);
        return { i, nu: t.nu, at };
      });
      need(nu.reduce((c, t) => c + (t.at === 'surface' ? 0 : t.nu * species[t.i].z), 0) === 0, `${where}: charge doesn't balance (surface species carry none)`);
      // a chemical step (nothing crosses from the outside phase: Tafel's 2 Hads = H2) on the
      // electrode's sites: Butler–Volmer with α = 0, k0·Π (its reactants' c/c_ref or θ)^|ν|·θ₀^m·(1 − e^{−A})
      const chemical = !nu.some((t) => t.at === 'outside');
      need(!chemical || nu.some((t) => t.at === 'surface'), `${where}: nothing crosses from the port's outside phase (its terminal species takes no part) and no surface species of the port takes part: a bulk reaction's (bulkReactions), not a port's`);
      need(!chemical || rdef.alpha === undefined, `${rp}.alpha: a chemical step (nothing crosses from the port's outside phase) has no transfer coefficient: its rate is k0·Π (its reactants' c/c_ref or θ)^|ν|·θ₀^m·(1 − e^{−A})`);
      if (rdef.saturating !== undefined) {
        // (a two-state law, saturatingOf: each reactant at the node takes a K, but a conductor's
        // carrier there, at activity 1, and the outside phase's species; not on the port's sites,
        // whose Langmuir kinetics are Butler–Volmer's and MHC's)
        need(!nu.some((t) => t.at === 'surface') && !rdef.bare, `${rp}.saturating: a two-state law on the port's sites is planned (2.x): their Langmuir kinetics are Butler–Volmer's or Marcus–Hush–Chidsey's`);
        const reactants = nu.flatMap((t, q) => (t.nu < 0 && t.at === 'node' && mat.conductor?.species !== t.i ? [{ written: terms[q].name, name: species[t.i].name, entry: t }] : []));
        for (const q of reactants) need(!mat.inserted?.has(q.entry.i), `${rp}.saturating: '${q.written}' is '${mat.name}''s inserted species, whose rate reads its lattice's activity, not a concentration against a K: a two-state law taking it is planned (2.x); give it Butler–Volmer`);
        const { vf, vr } = saturatingOf(rdef, rp, reactants, [...terms.filter((_, q) => !reactants.some((o) => o.entry === nu[q])).map((t) => t.name), ...fixed]);
        return { law: 'saturating', vf, vr, k0: NaN, alpha: null, mhc: null, nu, bare: 0, delta: 0, chemical, fixedA, fixed, equation: rdef.equation ?? null };
      }
      const k0 = nonNegative(rdef.k0, `${rp}.k0 (mol/(m²·s) of electrode)`), alpha = chemical ? 0 : rdef.alpha === undefined ? 0.5 : finite(rdef.alpha, `${rp}.alpha`);
      need(alpha >= 0 && alpha <= 1, `${rp}.alpha must be in [0, 1], got ${alpha}`);
      need(rdef.bare === undefined || typeof rdef.bare === 'boolean', `${rp}.bare must be true or false`);
      need(!rdef.bare || surface.length, `${rp}.bare: a reaction needs bare sites only on an electrode with a surface (give the port its surface species)`);
      // Δ, the sites it fills going forward
      const delta = nu.reduce((t, x) => t + (x.at === 'surface' ? x.nu : 0), 0);
      // (m: the bare sites its transition state holds; features.js writes them as θ₀^(m − αΔ) on a
      // prefactor at the coverages)
      // (or Marcus–Hush–Chidsey, as at a face: one electron from the electrode, so never a chemical step)
      const mhc = mhcOf(rdef, rp, RT, species, nu.filter((t) => t.at === 'outside'), nu.filter((t) => t.at === 'node'));
      // (its equation kept, as a face's, so polarization names a port's reaction by it, not as 'reaction 0')
      return { k0, alpha: mhc ? null : alpha, mhc, nu, bare: surface.length ? Math.max(delta, rdef.bare ? 1 : 0) : 0, delta, chemical, fixedA, fixed, equation: rdef.equation ?? null };
    });
    surface.forEach((s, q) => need(reactions.some((rx) => !switchedOff(rx) && rx.nu.some((t) => t.at === 'surface' && t.s === q)), `${path}.surface.${s.name}: no reaction of the port makes or uses it`));
    need(surface.length === 0 || reactions.length, `${path}.surface: only an electrode (a port with reactions) has a surface`);
    if (reactions.length) {
      need(!wire, `${path}.reactions: '${reg.name}' is a conductor, and a port on it is a wire: reactions belong on a face, or on a port in the solution`);
      need(reactions.some((rx) => !rx.chemical) || capacitance, `${path}.reactions: each is a chemical step (nothing crosses from the outside phase), so the port passes no current: give it an electrochemical step (one its terminal species takes part in) or a capacitance`);
      need(terminal !== null || reactions.every((rx) => rx.chemical), `${path}: its reactions cross from its outside phase, so give its terminal (the species whose level its V is)`);
      need(!mat.present[terminal], `${path}.terminal: '${species[terminal].name}' is in '${reg.name}' too, so a reaction's '${species[terminal].name}' would be two species; the port's terminal is its outside phase's (an electrode's carrier)`);
      need(mat.epsr === 0 || mat.phiFree, `${path}.reactions: '${reg.name}' has ε > 0: an electrode spread through a window takes its double layers below the grid, in a strictly neutral (ε = 0) region (or a φ-free host)`);
    }
    const electrode = Boolean(capacitance || reactions.length), linked = links.some(Boolean);
    need(electrode || linked, `${path}: it does nothing (give a capacitance, reactions or species links)`);
    let area = null;
    // (an area varying along the window is 2.x's: docs/migration.md)
    if (electrode) need(!(isObject(pdef.area) && Array.isArray(pdef.area.values)), `${path}.area: an area varying along the window (a profile) is planned for 2.x, not built yet: give one number, m² of electrode per m³ of the window, got ${shown(pdef.area)}`);
    if (electrode) area = positive(pdef.area, `${path}.area (m² of electrode per m³ of the window)`);
    else need(pdef.area === undefined, `${path}.area: only an electrode (a port with a capacitance or reactions) has an area`);
    // one that exchanges only neutral species passes no current, so its voltage means nothing
    const passes = electrode || links.some((l, i) => l && species[i].z !== 0);
    for (const f of ['I', 'R', 'terminal']) need(passes || pdef[f] === undefined, `${path}.${f}: this port passes no current (it exchanges only neutral species), so it has no voltage: give it no ${f === 'terminal' ? 'terminal' : 'drive'}`);
    need(passes || V === 0, `${path}.V: this port passes no current (it exchanges only neutral species), so it has no voltage: give it none`);
    return { name: pdef.name, region: r, from, to, area, nodes, drive, V, I, R, terminal, offset, capacitance, reactions, links, gates, surface, bath: Boolean(bath), passes, wire };
  });
  // each surface species its own index past the device's species, a port's then a conductor face's (a
  // level of its own, conserved with its reactions by facts.js as a species is, read by no species' name)
  let next = species.length;
  for (const p of ports) for (const sf of p.surface) sf.index = next++;
  for (const fc of faces) for (const sf of fc.surface ?? []) sf.index = next++;
  // A level is held at one value: the nodes one equilibrium link ties (across pinned and capacitive faces)
  // hold one level, so two holds on them (two ports', or a port's and a contact's) are refused, whichever
  // holds it. A port holding a node of such a tie holds every node it ties (its level there is the same, by
  // the link), and the link between two nodes it holds is idle: whatever crosses it stays in the port's held
  // boxes, whose completed balances sum to the port's supply either way. (Held at one end alone, the face's
  // tie would stay a multiplier on a held level, whose jump a voltage step's projection refuses.)
  species.forEach((sp, i) => {
    const up = Int32Array.from({ length: grid.nNodes }, (_, g) => g);
    const root = (g) => { while (up[g] !== g) g = up[g]; return g; };
    faces.forEach((fc, f) => { if (fc.links?.[i] === 'equilibrium') up[root(grid.regionStart[f + 1])] = root(grid.regionEnd[f]); });
    const holder = new Map();
    for (const [side, g] of [['left', 0], ['right', grid.nNodes - 1]]) if (contacts[side].links[i].type === 'equilibrium') holder.set(root(g), { what: `the ${side} contact`, g });
    ports.forEach((p, k) => {
      const l = p.links[i];
      if (!l?.held) return;
      for (const g of l.held) {
        const h = holder.get(root(g));
        need(!h || h.what === `ports[${k}]`, `ports[${k}].species.${sp.name}: ${h?.what} holds '${sp.name}'s level ${h?.g === g ? 'at the same node' : `at x = ${grid.x[h?.g]?.toExponential(3)} m, which an equilibrium link ties to its node at x = ${grid.x[g].toExponential(3)} m`}: a level is held at one value, so hold it in one, move the window, or link it otherwise`);
        holder.set(root(g), { what: `ports[${k}]`, g });
      }
      // every node its held nodes tie, and the links between them idle
      const roots = new Set(l.held.map(root));
      l.held = Array.from({ length: grid.nNodes }, (_, g) => g).filter((g) => roots.has(root(g)));
      faces.forEach((fc, f) => {
        if (fc.links?.[i] !== 'equilibrium' || !roots.has(root(grid.regionEnd[f]))) return;
        fc.links[i] = 'blocked';
        (fc.idle ??= []).push({ species: i, port: p.name });
      });
    });
  });
  return ports;
}

// A material that says what temperature its data are for (T: semiconductor() stamps it) is
// refused in a device at another: its n_i, gap, mobilities (or μ°, ε and D) are that T's, and
// read at the device's they are silently wrong there (350 K silicon from 300 K data: n_i² 2.67×
// low), so it is refused, naming both temperatures and the fix. The data's own temperature
// laws are applied where the data are made, semiconductor(name, { T }), not here: compile sees
// numbers, not where they came from. (A tolerance of 0.01 K, 1.x's.)
function dataTemperature(mat, name, path, T, defaulted) {
  if (mat.T === undefined || Math.abs(mat.T - T) <= 0.01) return;
  // (the data's own name, where the piece that made them stamps it (data: semiconductor()'s 'Si'), not the
  // definition's key: materials.silicon from semiconductor('Si') would suggest semiconductor('silicon', …),
  // which throws)
  const call = mat.data?.semiconductor === undefined ? null
    : `semiconductor('${mat.data.semiconductor}', { T: ${T}${name === mat.data.semiconductor ? '' : `, material: '${name}'`} })`;
  // (the library's water, 0 to 50 °C, moves with T unless it holds a μ° that isn't its own: whose, and what to write)
  const table = (n) => ionNamed(n) && waterAt([n], mat.T).species[n].mu0, own = mat.data?.solvent === 'water' && mat.data.T === 'device' && T >= T_MIN && T <= T_MAX ? Object.entries(mat.species ?? {}).filter(([n, p]) => p?.mu0 && p.mu0 !== table(n)).map(([n]) => n) : [];
  need(false, `${path}: its data are for ${mat.T} K and the device is at ${T} K${defaulted ? ' (the default, as the definition gives no T)' : ''}: ` +
    (call ? `make the material at ${T} K (${call} applies its temperature laws to n_i, the gap and the mobilities; in an edit, dev.edit({ T: ${T}, 'materials/${name}': ${call}.materials${/^[A-Za-z_$][\w$]*$/.test(name) ? `.${name}` : `[${JSON.stringify(name)}]`} }))` : own.length ? `the μ° of ${own.join(', ')} doesn't move with T as the library's do, and is taken for ${mat.mu0T ?? mat.T} K's: give it for ${T} K, and say so with mu0T: ${T} beside its species (in an edit, dev.edit({ T: ${T}, 'materials/${name}/mu0T': ${T}, 'materials/${name}/species/${own[0]}/mu0': … }))`
      : `give the material its data for ${T} K and T: ${T}`) +
    `, or give the device T: ${mat.T}`);
}

// A contact's species links (1.x's, src/device.js normalizeContact): 'equilibrium' holds the
// species' level at the end node at the outside phase's; the rate links pass it from that level at
// a rate, the end node's level an unknown (features.js contact): { type: 'conductance', G, offset }
// (S/m², charged: the current G·(V_out − V_i)), { type: 'exchange', k, mu } (mol/(m²·s), neutral:
// k·(μ_out − μ)/RT) and { type: 'velocity', v, offset | mu } (m/s, either: v·(c_eq − c), c_eq the
// edge's concentration in equilibrium with the outside level, v·c·(e^{(μ̄_out − μ̄)/RT} − 1) under
// any statistics: a surface recombination velocity, thermionic emission). The outside level as an
// equilibrium link's: a charged species' an offset from the terminal's V (0 by default for the
// terminal species alone), a neutral one's its μ.
const CONTACT_LINKS = ['equilibrium', 'blocked', 'conductance', 'exchange', 'velocity'];
const CONTACT_LINK_FIELDS = { equilibrium: ['type', 'offset', 'mu'], blocked: ['type'], conductance: ['type', 'G', 'offset'], exchange: ['type', 'k', 'mu'], velocity: ['type', 'v', 'offset', 'mu'] };
function rateLink(link, lpath, sname, z, isTerminal, mat, i) {
  // (a conductor's carrier has no density to pass at a rate, its excess zero in the bulk: v·c·(…) passes
  // nothing at any v; and a conductance at its contact is a series resistance R = 1/G behind the terminal's
  // V, exactly, a metal carrying one carrier)
  need(mat.conductor?.species !== i, `${lpath}: '${mat.name}' is a conductor, whose carrier passes its contact in equilibrium: a contact resistance is a series resistance behind the terminal's V, R = 1/G (Ω·m²), the drive's R`);
  need(!mat.conductor, `${lpath}: a rate link for '${sname}' at an insertion host's end is planned; hold it in equilibrium or block it`);
  need(!mat.ms, `${lpath}: a rate link at a contact of '${mat.name}', under Maxwell–Stefan, is planned (its contact holds every species in equilibrium, or blocks it)`);
  if (link.type === 'conductance') need(z !== 0, `${lpath}: a conductance carries charge; '${sname}' is neutral (give it { type: 'exchange', k, mu } or a velocity)`);
  if (link.type === 'exchange') need(z === 0, `${lpath}: an exchange is a neutral species'; '${sname}' is charged (give it { type: 'conductance', G } or a velocity)`);
  const out = { type: link.type };
  if (link.type === 'conductance') out.G = nonNegative(link.G, `${lpath}.G (S/m²)`);
  if (link.type === 'exchange') out.k = positive(link.k, `${lpath}.k (mol/(m²·s))`);
  if (link.type === 'velocity') out.v = positive(link.v, `${lpath}.v (m/s)`);
  if (z === 0) {
    need(link.offset === undefined, `${lpath}.offset: a neutral species' outside level is its mu (J/mol), not an offset`);
    out.mu = finite(link.mu, `${lpath}.mu (the outside μ, J/mol)`);
  } else {
    need(link.mu === undefined, `${lpath}: a charged species' outside level is an offset from the terminal voltage, not a mu`);
    const offset = link.offset ?? (isTerminal ? 0 : undefined);
    need(offset !== undefined, `${lpath}.offset: give V_i − V_terminal (V) of the outside phase; only the terminal species defaults to 0`);
    out.offset = finite(offset, `${lpath}.offset`);
  }
  // A closed contact link holds no level at the end. Keep its G and offset for the zero supply.
  if (out.G === 0) out.type = 'blocked';
  return out;
}

/**
 * Validate a 1.x definition against the slice and normalise it.
 * @param {object} def a plain 1.x device definition
 */
// No charge anywhere in the definition (normalize's φ-free device, above its faces): every species neutral,
// no region's fixed charge, no face writing more than its links and reactions and a Donnan law (phi:
// 'uncharged', 'neutral' here, or planes: [], which hold no charge), no contact a φ law but 'neutral' (2.0's
// 'uncharged') or none, no port a capacitance.
function uncharged(def, species, materials) {
  if (!species.every((sp) => sp.z === 0) || materials.some((m) => m.conductor)) return false;
  if (def.regions.some((reg) => reg.fixedCharge !== undefined && reg.fixedCharge !== 0)) return false;
  const faces = def.interfaces === undefined ? [] : Object.values(def.interfaces);
  const lawOf = (c) => (typeof c?.phi === 'string' ? c.phi : c?.phi?.type);
  const donnan = (d, k) => (k === 'phi' && lawOf(d) === 'neutral' && (typeof d.phi === 'string' || Object.keys(d.phi).length === 1)) || (k === 'planes' && Array.isArray(d.planes) && d.planes.length === 0);
  if (faces.some((d) => isObject(d) && Object.keys(d).some((k) => k !== 'species' && k !== 'reactions' && !donnan(d, k)))) return false;
  if (['left', 'right'].some((side) => { const c = def.contacts?.[side]; return c !== undefined && ((c.phi !== undefined && lawOf(c) !== 'neutral') || c.zeroCharge !== undefined); })) return false;
  return !(def.ports ?? []).some((p) => p?.capacitance !== undefined);
}

// cells: each region's cell lengths, left to right, in place of its grid options (carry.js: a device on another's nodes)
export function normalize(def, cells = null) {
  need(isObject(def), 'device: the definition must be an object');
  fields(def, 'device', ['T', 'species', 'materials', 'regions', 'interfaces', 'bulkReactions', 'contacts', 'grid', 'ports', 'geometry', 'light'], []);
  const geometry = geometryOf(def.geometry);
  const T = def.T === undefined ? 298.15 : positive(def.T, 'T');
  const RT = GAS_CONSTANT * T, VT = RT / FARADAY;

  // --- species
  need(Array.isArray(def.species) && def.species.length > 0, 'species must be a non-empty array');
  const species = [], speciesIndex = new Map();
  def.species.forEach((sp, i) => {
    const path = `species[${i}]`;
    need(isObject(sp), `${path} must be an object`);
    fields(sp, path, ['name', 'z', 'cRef']);
    need(typeof sp.name === 'string' && sp.name.length > 0, `${path}.name must be a non-empty string`);
    need(!speciesIndex.has(sp.name), `${path}.name: '${sp.name}' is given twice`);
    need(Number.isInteger(sp.z) && Math.abs(sp.z) <= 1e6, `${path}.z (charge number) must be an integer, |z| ≤ 1e6, got ${shown(sp.z)}`);
    speciesIndex.set(sp.name, i);
    species.push({ name: sp.name, z: sp.z, cRef: sp.cRef === undefined ? undefined : positive(sp.cRef, `${path}.cRef`) });
  });
  const n = species.length;

  // --- materials
  need(isObject(def.materials) && Object.keys(def.materials).length > 0, 'materials must be a non-empty object');
  const materials = [], materialIndex = new Map();
  for (const [name, mat] of Object.entries(def.materials)) {
    const path = `materials.${name}`;
    need(isObject(mat), `${path} must be an object`);
    if (mat.conductor !== undefined) {
      // a conductor: one carrier at a conductivity, no ε, μ° or cRef, φ undefined inside (1.x's);
      // an insertion host (inserted: { species: { D, mu0, cMax, g } }) holds neutral species too,
      // each on a lattice of cMax sites per volume, Frumkin's g (> −4; 0 a lattice gas), or in place
      // of g its measured OCV, ocv: { x, E, muRef, z } (ocv.js), hopping at D (host.js), φ-free as
      // its carrier
      fields(mat, path, ['conductor', 'T', 'epsr', ...(mat.inserted !== undefined ? ['inserted'] : [])], ['statistics']); // (epsr: any, unread, there being no field in a metal)
      if (mat.T !== undefined) positive(mat.T, `${path}.T (the temperature its data are for, K)`);
      dataTemperature(mat, name, path, T, def.T === undefined);
      need(isObject(mat.conductor), `${path}.conductor must be { species, conductivity }`);
      fields(mat.conductor, `${path}.conductor`, ['species', 'conductivity']);
      need(speciesIndex.has(mat.conductor.species), `${path}.conductor.species: unknown species ${shown(mat.conductor.species)}`);
      const i = speciesIndex.get(mat.conductor.species);
      need(species[i].z !== 0, `${path}.conductor.species: '${mat.conductor.species}' is neutral; a conductor carries charge`);
      const present = new Uint8Array(n), D = new Float64Array(n), mu0 = new Float64Array(n), cRef = new Float64Array(n).fill(NaN);
      present[i] = 1;
      let inserted = null;
      if (mat.inserted !== undefined) {
        need(isObject(mat.inserted) && Object.keys(mat.inserted).length > 0, `${path}.inserted must map neutral species to { D, mu0, cMax, g }`);
        inserted = new Map();
        for (const [sname, q] of Object.entries(mat.inserted)) {
          const sp = `${path}.inserted.${sname}`;
          need(speciesIndex.has(sname), `${sp}: unknown species '${sname}'`);
          const j = speciesIndex.get(sname);
          need(species[j].z === 0, `${sp}: '${sname}' carries charge; a host inserts neutral species (Li⁰ = Li⁺ + e⁻ in the solid), its charge carried by its carrier`);
          need(isObject(q), `${sp} must be { D, mu0, cMax, g } or { D, mu0, cMax, ocv }`);
          fields(q, sp, ['D', 'mu0', 'cMax', 'g', 'ocv']);
          need(q.g === undefined || q.ocv === undefined, `${sp}: give g (Frumkin's isotherm) or ocv (a measured curve), not both`);
          const g = q.g === undefined ? 0 : finite(q.g, `${sp}.g`);
          need(g > -4, `${sp}.g: a Frumkin attraction g ≤ −4 splits the host into two phases (planned)`);
          present[j] = 1; D[j] = nonNegative(q.D, `${sp}.D`); mu0[j] = finite(q.mu0, `${sp}.mu0`);
          // (or its OCV table, ocv.js: θ(ζ) the table's, μ° the reference its rates read its activity against)
          const table = q.ocv === undefined ? null : ocvTable(q.ocv, mu0[j], RT, `${sp}.ocv`, (m) => need(false, m));
          inserted.set(j, { cMax: positive(q.cMax, `${sp}.cMax (mol/m³ of sites)`), g, table });
        }
      }
      materialIndex.set(name, materials.length);
      materials.push({ name, epsr: 0, present, D, mu0, cRef, conductor: { species: i, sigma: positive(mat.conductor.conductivity, `${path}.conductor.conductivity (S/m)`) }, ...(inserted && { inserted, phiFree: true }) });
      continue;
    }
    fields(mat, path, ['epsr', 'species', 'T', 'mu0T', 'data', 'statistics', 'maxwellStefan'], ['conductor']);
    // (where its data came from, as the piece that made them says: { semiconductor: 'Si' })
    need(mat.data === undefined || (isObject(mat.data) && Object.values(mat.data).every((v) => typeof v === 'string')), `${path}.data: where the material's data came from, { semiconductor: 'Si' } as semiconductor() writes it`);
    // (the temperatures its data and its μ° are for: a material's T is refused at another device T,
    // dataTemperature below; mu0T is validated and not compared, as μ° at another T is a model's choice,
    // warned only where a reaction reads it: mu0Warnings)
    if (mat.T !== undefined) positive(mat.T, `${path}.T (the temperature its data are for, K)`);
    dataTemperature(mat, name, path, T, def.T === undefined);
    if (mat.mu0T !== undefined) positive(mat.mu0T, `${path}.mu0T (the temperature its μ° are for, K)`);
    const epsr = nonNegative(mat.epsr, `${path}.epsr`);
    need(isObject(mat.species), `${path}.species must be an object mapping species names to parameters`);
    const present = new Uint8Array(n), D = new Float64Array(n), mu0 = new Float64Array(n), cRef = new Float64Array(n), band = new Array(n).fill(null);
    for (const [sname, p] of Object.entries(mat.species)) {
      const spath = `${path}.species.${sname}`;
      need(speciesIndex.has(sname), `${spath}: unknown species '${sname}'${listToo(sname)}`);
      need(isObject(p), `${spath} must be an object`);
      fields(p, spath, ['D', 'mu0', 'cRef', 'band']);
      const i = speciesIndex.get(sname);
      present[i] = 1;
      // (a band carrier, its cRef the band's effective density of states: semiconductor() says so;
      // what the degeneracy caution reads, conditions.js, not the species' name)
      if (p.band !== undefined) {
        need(p.band === 'conduction' || p.band === 'valence', `${spath}.band: 'conduction' or 'valence' (a band carrier, its cRef the band's effective density of states), got ${shown(p.band)}`);
        need(species[i].z === (p.band === 'conduction' ? -1 : 1), `${spath}.band: a ${p.band} band's carrier has z = ${p.band === 'conduction' ? -1 : 1}, and '${sname}' has ${species[i].z}`);
        band[i] = p.band;
      }
      // (under Maxwell–Stefan its Đ_ij replace D: maxwellStefanOf)
      need(mat.maxwellStefan === undefined || p.D === undefined, `${spath}.D: '${name}' takes Maxwell–Stefan's Đ (maxwellStefan.D, per pair) in place of each species' D`);
      D[i] = mat.maxwellStefan === undefined ? nonNegative(p.D, `${spath}.D`) : NaN;
      mu0[i] = finite(p.mu0, `${spath}.mu0`);
      const c = p.cRef ?? species[i].cRef;
      need(c !== undefined, `${spath}.cRef: no reference concentration (give it here or on the species)`);
      cRef[i] = positive(c, `${spath}.cRef`);
    }
    materialIndex.set(name, materials.length);
    // (strictly neutral and holding no charged species: no φ to solve for, φ-free, as a host is)
    const phiFree = epsr === 0 && species.every((sp, i) => !present[i] || sp.z === 0);
    const stats = statisticsOf(mat.statistics, `${path}.statistics`, { present, cRef, epsr, species, speciesIndex, RT, name });
    const ms = mat.maxwellStefan === undefined ? null : maxwellStefanOf(mat.maxwellStefan, `${path}.maxwellStefan`, { present, species, speciesIndex, D });
    need(!ms || !stats.models.length, `${path}: Maxwell–Stefan under a statistics model is planned (built under ideal statistics)`);
    // (a liquid's levels carry the closure's pressure, λ̂ = p̂ − c_T at a uniform mechanical pressure:
    // features.js lambdaTerm. In a charged layer the pressure carries the Maxwell stress too, p̂ −
    // (ε/2RT)E², which isn't built)
    need(!ms || ms.closure.total !== null || ms.w.filter((x) => x !== 0).length < 2 || !(epsr > 0), `${path}: a Maxwell–Stefan liquid (closure: { volumes }) of two species or more taking room with epsr > 0 is planned: its levels carry the closure's pressure, which in a resolved charged layer carries the Maxwell stress as well (not built). Give the material epsr: 0 (strictly neutral, the layers analytic at its faces), or let only its solvent take room`);
    // (so a liquid carries the closure's pressure where it is strictly neutral: features.js
    // carriesPressure. A solvent that alone takes room under epsr > 0 keeps its store's level: there the
    // pressure's share would be the Maxwell stress's too, and mixtureEnds refuses what would read it)
    if (ms) ms.pressure = ms.closure.total === null && !(epsr > 0);
    materials.push({ name, epsr, present, D, mu0, cRef, band, ...(phiFree && { phiFree }), ...stats, ...(ms && { ms }), ...(mat.mu0T !== undefined ? { mu0T: mat.mu0T } : copied(mat, species)) });
  }

  // (a port's terminal species may live only in its outside phase: an electrode's carrier)
  const outsideOnly = new Set(Array.isArray(def.ports) ? def.ports.map((p) => p?.terminal) : []);
  species.forEach((sp, i) => need(materials.some((m) => m.present[i]) || outsideOnly.has(sp.name), `species '${sp.name}' is not present in any material${def.ports?.length ? ', nor a port\'s terminal' : ''}`));

  // --- regions
  need(Array.isArray(def.regions) && def.regions.length > 0, 'regions must be a non-empty array');
  const regions = def.regions.map((reg, r) => {
    const path = `regions[${r}]`;
    need(isObject(reg), `${path} must be an object`);
    fields(reg, path, ['name', 'material', 'length', 'fixedCharge', 'c0', 'grid', 'grade', 'velocity', 'mixing']);
    need(reg.name === undefined || typeof reg.name === 'string', `${path}.name must be a string`);
    need(materialIndex.has(reg.material), `${path}.material: unknown material ${shown(reg.material)}`);
    const m = materialIndex.get(reg.material), mat = materials[m];
    const length = positive(reg.length, `${path}.length`);
    if (mat.conductor && mat.inserted) {
      // a host: its inserted species' c0 (each in (0, cMax)) and a grid, as any region
      for (const k of ['fixedCharge']) need(reg[k] === undefined, `${path}.${k}: a host takes none (its carrier balances what it holds)`);
      const c0 = new Float64Array(n).fill(NaN);
      need(isObject(reg.c0), `${path}.c0 must give each inserted species' concentration (mol/m³)`);
      for (const [j, q] of mat.inserted) {
        const v = reg.c0[species[j].name];
        need(typeof v === 'number' && v > 0 && v < q.cMax, `${path}.c0.${species[j].name} must be a concentration in (0, cMax = ${q.cMax})`);
        c0[j] = v;
      }
      for (const sname of Object.keys(reg.c0)) need(speciesIndex.has(sname) && mat.inserted.has(speciesIndex.get(sname)), `${path}.c0.${sname}: not one of '${mat.name}''s inserted species`);
      if (reg.grid !== undefined) {
        need(isObject(reg.grid), `${path}.grid must be an object`);
        fields(reg.grid, `${path}.grid`, ['hmin', 'hmax', 'ratio', 'minCells', 'hLeft', 'hRight']);
      }
      return { name: reg.name ?? `region ${r}`, material: m, length, fixedCharge: 0, c0, grid: ownGrid(reg.grid, def.grid, length) };
    }
    if (mat.conductor) {
      // (nothing is stored inside, so its carrier's level is linear across it: one cell, as 1.x)
      for (const k of ['fixedCharge', 'c0', 'grid', 'velocity', 'mixing']) need(reg[k] === undefined, `${path}.${k}: a conductor region takes none (its carrier's level is linear across it, one cell)`);
      return { name: reg.name ?? `region ${r}`, material: m, length, fixedCharge: 0, c0: new Float64Array(n).fill(NaN), cells: def.regions.length === 1 && !Object.keys(def.ports ?? {}).length ? [length / 2, length / 2] : [length], conductor: true }; // (a wire with nothing on it: a node in its middle, or two held voltages would leave nothing to solve)
    }
    need(!mat.phiFree || !reg.fixedCharge, `${path}.fixedCharge: '${mat.name}' holds no charged species to balance it (strictly neutral, φ-free)`);
    // (a number, C/m³, or a profile { x, values } against the device's x, read at each node)
    const fixedProfile = isObject(reg.fixedCharge) ? profile(reg.fixedCharge, `${path}.fixedCharge`, 'fixed charge densities (C/m³)', () => true, 'finite') : null;
    const fixedCharge = fixedProfile ? NaN : reg.fixedCharge === undefined ? 0 : finite(reg.fixedCharge, `${path}.fixedCharge`);
    const { grade, gradeEpsr } = gradeOf(reg.grade, `${path}.grade`, mat, species, speciesIndex);
    // c0: per species a concentration (mol/m³), a profile { x, values } against the device's x (read
    // linearly, constant beyond its ends) or a function of x; each node's seed is its value there (1.x
    // samples at the nodes: a c0 balancing a fixedCharge profile starts neutral node by node), checked
    // positive at every node once the grid is built (c0At)
    const c0 = new Float64Array(n).fill(NaN), c0Profile = new Array(n).fill(null);
    if (reg.c0 !== undefined) {
      need(isObject(reg.c0), `${path}.c0 must map species names to concentrations`);
      for (const [sname, v] of Object.entries(reg.c0)) {
        need(speciesIndex.has(sname), `${path}.c0.${sname}: unknown species '${sname}'`);
        const i = speciesIndex.get(sname);
        need(mat.present[i], `${path}.c0.${sname}: '${sname}' is absent from '${mat.name}'`);
        if (typeof v === 'function') c0Profile[i] = { at: v };
        else if (isObject(v)) { const p = profile(v, `${path}.c0.${sname}`, 'concentrations (mol/m³)', (y) => y > 0, 'a concentration > 0'); c0Profile[i] = { ...p, at: (x) => profileAt(p, x) }; }
        else c0[i] = positive(v, `${path}.c0.${sname} (mol/m³, a number or a profile { x, values })`);
      }
    }
    if (reg.grid !== undefined) {
      need(isObject(reg.grid), `${path}.grid must be an object`);
      fields(reg.grid, `${path}.grid`, ['hmin', 'hmax', 'ratio', 'minCells', 'hLeft', 'hRight']);
    }
    // a flow: an imposed velocity toward +x (m/s), uniform in the region (incompressible in 1D),
    // carrying every mobile species; eddy mixing D_mix (m²/s), mixing composition without carrying
    // current. Under ideal statistics (a statistics model's flow and mixing: planned)
    const velocity = reg.velocity === undefined ? 0 : finite(reg.velocity, `${path}.velocity (m/s, toward +x)`);
    const mixing = reg.mixing === undefined ? 0 : nonNegative(reg.mixing, `${path}.mixing (D_mix, m²/s)`);
    need((velocity === 0 && mixing === 0) || !(mat.models?.length), `${path}: a flow or eddy mixing in '${mat.name}', under a statistics model, is planned (under ideal statistics they are built)`);
    need((velocity === 0 && mixing === 0 && reg.grade === undefined) || !mat.ms, `${path}: a flow, eddy mixing or a grade in '${mat.name}', under Maxwell–Stefan, is planned`);
    need(velocity === 0 || geometry.type === 'planar', `${path}.velocity: flow is for a planar device (a uniform velocity through a varying cross-section wouldn't conserve the liquid)`);
    return {
      name: reg.name ?? `region ${r}`, material: m, length, fixedCharge, fixedProfile, c0, c0Profile, grade, gradeEpsr, velocity, mixing,
      grid: ownGrid(reg.grid, def.grid, length),
    };
  });
  if (def.grid !== undefined) {
    need(isObject(def.grid), 'grid must be an object');
    fields(def.grid, 'grid', ['hmin', 'hmax', 'ratio', 'minCells', 'hLeft', 'hRight']);
  }
  let grid;
  try {
    grid = applyGeometry(buildGrid(regions.map((reg, r) => (cells ? { ...reg, cells: cells[r] } : { ...reg, places: portPlaces(def, regions, r, species, materials[reg.material], RT) })), def.grid ?? {}), geometry);
  } catch (error) {
    throw new SliceError(`grid: ${error.message}`);
  }
  // a c0 profile's value at each of its region's nodes: a concentration
  regions.forEach((reg, r) => (reg.c0Profile ?? []).forEach((p, i) => {
    if (!p) return;
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
      let v;
      try { v = p.at(grid.x[g]); } catch (error) { need(false, `regions[${r}].c0.${species[i].name}: the function threw at x = ${grid.x[g]} m (${error.message})`); }
      need(typeof v === 'number' && Number.isFinite(v) && v > 0, `regions[${r}].c0.${species[i].name}: ${shown(v)} at x = ${grid.x[g]} m is no concentration (> 0, mol/m³)`);
    }
  }));
  // a Maxwell–Stefan mixture's c0 keeps its closure, Σ v̄_i c_i = 1, at every node: one species may be
  // left out (the closure gives it, where it takes room), and with every one given the closure must
  // hold to 1e-9 (a start off its volume is never silent)
  regions.forEach((reg, r) => {
    const ms = materials[reg.material].ms;
    if (!ms) return;
    const { list, closure: { volumes } } = ms;
    const missing = list.filter((k) => !reg.c0Profile[k] && !Number.isFinite(reg.c0[k]));
    if (missing.length > 1) return; // (left to the holds and seeds: a sealed one's start refuses by name)
    const k0 = missing[0], q0 = list.indexOf(k0);
    if (k0 !== undefined && !(volumes[q0] > 0)) return; // (it takes no room: the closure can't give it)
    const rest = (x) => { let v = 1, size = 1; list.forEach((k, q) => { if (k === k0) return; const c = c0At(reg, k, x); v -= volumes[q] * c; size += Math.abs(volumes[q] * c); }); return [v, size]; };
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
      const [v, size] = rest(grid.x[g]);
      if (k0 === undefined) need(Math.abs(v) <= 1e-9 * size, `regions[${r}].c0: Σ v̄_i c_i = ${(1 - v).toPrecision(10)} at x = ${grid.x[g]} m, where '${materials[reg.material].name}''s closure holds it at 1 (maxwellStefan.closure): leave one species' c0 out to have the closure give it`);
      else need(v > 0, `regions[${r}].c0: at x = ${grid.x[g]} m the other species fill the closure's volume (Σ v̄_i c_i = ${(1 - v).toPrecision(4)} ≥ 1 without '${species[k0].name}', whose c0 the closure gives)`);
    }
    if (k0 !== undefined) reg.c0Profile[k0] = { at: (x) => rest(x)[0] / volumes[q0], closure: true };
  });
  // (zero only at an end, as at a sphere's centre: nothing passes there)
  const inside = (x) => x > 0 && x < grid.length;
  need(grid.area.every((a, g) => a > 0 || g === 0 || g === grid.nNodes - 1) && (geometry.type !== 'profile' || geometry.values.every((a, k) => a > 0 || !inside(geometry.x[k]))),
    'geometry: the cross-section vanishes inside the device; only an end may have A = 0');

  // A device that holds no charge anywhere (its species all neutral, no fixed charge, nothing that writes a φ
  // law but 'uncharged'/none at a contact or face) has no φ to solve for, whatever its ε: Laplace's equation
  // with zero field at both ends sets φ only to a constant nothing reads. Every material is then φ-free, as a
  // strictly neutral one of neutral species is (ε taken as 0: the ε = 0 twin, to the bit), and the result's φ
  // is NaN, rather than Fick's law through a film at ε_r 10 being refused as "the electrostatic potential
  // floats", true and beside the point. A device that writes a φ law (a pinned contact, a face's dipole, a
  // port's capacitance) keeps its φ.
  if (uncharged(def, species, materials)) {
    materials.forEach((mat, m) => { if (!mat.conductor && !mat.phiFree) materials[m] = { ...mat, epsr: 0, phiFree: true, ...(mat.epsr > 0 && { decoupled: mat.epsr }) }; });
    regions.forEach((reg) => { reg.gradeEpsr = null; });
  }

  // --- faces: an array by position, or an object keyed by the two regions' names ('A|B', read
  // left to right)
  const nf = regions.length - 1;
  const named = interfacesByFace(def, regions, nf);
  const faces = [];
  for (let f = 0; f < nf; f++) {
    const { path, def: idef = {} } = named[f];
    need(isObject(idef), `${path} must be an object`);
    // (each side as it is at the face: a graded region's μ°, c_ref, D and ε at its edge)
    const matL = gradedAt(materials[regions[f].material], regions[f], grid.x[grid.regionEnd[f]]), matR = gradedAt(materials[regions[f + 1].material], regions[f + 1], grid.x[grid.regionStart[f + 1]]);
    const neutralSide = (m) => !m.conductor && m.epsr === 0;
    if (matL.conductor || matR.conductor) {
      faces.push(conductorFace(idef, path, f, matL, matR, regions, species, speciesIndex, T, RT));
      continue;
    }
    if (isObject(idef.phi) && idef.phi.type === 'capacitive') {
      faces.push(membraneFace(idef, path, f, matL, matR, regions, species, speciesIndex, RT));
      continue;
    }
    need(idef.surface === undefined, `${path}.surface: a surface is an electrode's: at a face with a conductor (a metal) on one side, or a port's`);
    fields(idef, path, ['phi', 'dipole', 'step', 'species', 'planes', 'gaps', 'reactions', 'sheetCharge'], ['gates', 'diffuse', 'surface', 'zeroCharge', 'inner']);
    // (between two φ-free sides, ε = 0 and neutral species alone, two gases, there is no charge to
    // hold and no φ to tie: the face is its links alone, features.js face)
    const phiFree = !!(matL.phiFree && matR.phiFree);
    // a Donnan face (k = 0, 'neutral'): no plane, no charge, φ̂ free across it, each side's set by
    // its own charge (donnanFace). The default between two strictly neutral (ε = 0) sides, and
    // beside a φ-free one, as 1.x's; elsewhere it is asked for, phi: 'neutral' or planes: [].
    // (dipole: 0 between two neutral sides says no more: beside it the layers in ε > 0 would hold the same jump, at any small ε)
    const bothNeutral = neutralSide(matL) && neutralSide(matR);
    const donnanDefault = !phiFree && idef.planes === undefined && idef.gaps === undefined && ['dipole', 'step', 'sheetCharge'].every((k) => idef[k] === undefined || (k === 'dipole' && idef[k] === 0 && bothNeutral))
      && (bothNeutral || matL.phiFree || matR.phiFree);
    const phiType = idef.phi === undefined ? undefined : typeof idef.phi === 'string' ? idef.phi : isObject(idef.phi) ? idef.phi.type : undefined;
    if (phiType === 'neutral' || (Array.isArray(idef.planes) && idef.planes.length === 0) || (idef.phi === undefined && donnanDefault)) {
      const { dipole, ...rest } = idef;
      faces.push(donnanFace(idef.phi === undefined && donnanDefault ? rest : idef, path, f, matL, matR, regions, species, speciesIndex));
      continue;
    }
    need(phiFree || (!neutralSide(matL) && !neutralSide(matR)), `${path}: a pinned face beside a strictly neutral (ε = 0) side has nothing to hold its charge, the side holding charged species (its countercharge would sit on the plane, which a pinned face doesn't hold, and ε = 0 has no field to put it in a layer): give it phi: 'neutral' (a Donnan face: no charge, a free jump), or a capacitive φ law with a diffuse layer ({ phi: { type: 'capacitive', C }, diffuse: { epsr } }, zeroCharge only where a side is a conductor). (Between two sides of neutral species alone at ε = 0 it is a face of links)`);
    const phi = idef.phi === undefined ? 'pinned' : idef.phi;
    need(phi === 'pinned' || (isObject(phi) && phi.type === 'pinned' && Object.keys(phi).length === 1),
      `${path}.phi: 'pinned' (a dipole or step), 'neutral' (a Donnan face) or { type: 'capacitive', C }`);
    const given = ['dipole', 'step', 'gaps'].filter((k) => idef[k] !== undefined);
    need(given.length <= 1, given.includes('gaps')
      ? `${path}: dipole and step are a one-plane face's spelling of its gaps' dipole; with gaps given, the dipole is on a gap`
      : `${path}: give exactly one alignment, got ${given.join(' and ')}`);
    need(!phiFree || given.length === 0, `${path}: neither side has a φ (ε = 0 and neutral species alone), so there is nothing to align: give no ${given.join(', ')}`);
    need(given.length === 1 || regions[f].material === regions[f + 1].material || phiFree,
      `${path}: an interface between different materials needs an alignment ({ dipole }, { step: { species, value } } or gaps with their dipoles); there is no default`);
    // the dipole that dipole or step gives a one-plane face (on its left gap)
    let dipole = 0;
    if (idef.dipole !== undefined) dipole = finite(idef.dipole, `${path}.dipole`);
    else if (idef.step !== undefined) {
      const st = idef.step;
      need(isObject(st), `${path}.step must be { species, value }`);
      fields(st, `${path}.step`, ['species', 'value']);
      need(speciesIndex.has(st.species), `${path}.step.species: unknown species ${shown(st.species)}`);
      const i = speciesIndex.get(st.species), z = species[i].z;
      need(z !== 0, `${path}.step.species: '${st.species}' is neutral; alignment needs a charged species`);
      need(matL.present[i] && matR.present[i], `${path}.step.species: '${st.species}' must be present on both sides`);
      dipole = (finite(st.value, `${path}.step.value`) - (matR.mu0[i] - matL.mu0[i])) / (z * FARADAY);
    }
    const { planes, gaps } = faceStack(idef, path, dipole);
    need(!phiFree || planes.every((q) => q.charge === 0), `${path}.sheetCharge: neither side has a φ (ε = 0 and neutral species alone), so nothing holds a charge here`);
    const links = tieLinks(idef, path, matL, matR, species, speciesIndex, 'pinned');
    // reactions across it (ion transfer, exciton splitting, interface SRH: nonConductorReactions), at
    // its edge nodes
    const reactions = nonConductorReactions(idef, path, f, matL, matR, regions, species, speciesIndex, RT, 'pinned', new Set(Object.keys(idef.species ?? {})));
    // structure: what the face is built as (features.js), the one case the slice computes
    faces.push({ name: `${regions[f].name}|${regions[f + 1].name}`, structure: 'pinned', planes, gaps, dipole: gaps.reduce((a, g) => a + g.dipole, 0), links, reactions });
  }

  // --- contacts
  need(def.contacts === undefined || isObject(def.contacts), 'contacts must be { left, right }');
  if (def.contacts) fields(def.contacts, 'contacts', ['left', 'right']);
  const contacts = {}, bulkEnds = [], neutralEnds = [];
  for (const side of ['left', 'right']) {
    const path = `contacts.${side}`, cdef = def.contacts?.[side] ?? {};
    need(isObject(cdef), `${path} must be an object`);
    fields(cdef, path, ['V', 'I', 'R', 'terminal', 'species', 'phi', 'zeroCharge'], ['bath']);
    const reg = regions[side === 'left' ? 0 : regions.length - 1], mat = materials[reg.material];
    // its drive: held at V (the default), driven by a current I (A/m², positive into the device),
    // or a source V behind a series resistance R (Ω·m²)
    const { drive, V, I, R } = driveOf(cdef, path);
    let terminal = null;
    if (cdef.terminal !== undefined) {
      need(speciesIndex.has(cdef.terminal), `${path}.terminal: unknown species ${shown(cdef.terminal)}`);
      terminal = speciesIndex.get(cdef.terminal);
      need(species[terminal].z !== 0, `${path}.terminal: '${cdef.terminal}' is neutral; name a charged one`);
    }
    const links = species.map(() => ({ type: 'blocked' }));
    if (cdef.species !== undefined) {
      need(isObject(cdef.species), `${path}.species must map species names to links`);
      for (const [sname, raw] of Object.entries(cdef.species)) {
        const lpath = `${path}.species.${sname}`;
        need(speciesIndex.has(sname), `${lpath}: unknown species '${sname}'`);
        const i = speciesIndex.get(sname);
        const link = typeof raw === 'string' ? { type: raw } : raw;
        need(isObject(link), `${lpath} must be a link type string or an object with a type`);
        need(CONTACT_LINKS.includes(link.type), `${lpath}.type: a contact's link is 'equilibrium', 'blocked', { type: 'conductance', G, offset }, { type: 'exchange', k, mu } or { type: 'velocity', v, offset | mu }`);
        fields(link, lpath, CONTACT_LINK_FIELDS[link.type]);
        if (link.type === 'blocked') continue;
        need(mat.present[i], `${lpath}: '${sname}' is absent from the end material '${mat.name}', so it can only be blocked`);
        if (link.type !== 'equilibrium') {
          links[i] = rateLink(link, lpath, sname, species[i].z, terminal === i, mat, i);
          continue;
        }
        if (species[i].z === 0) {
          need(link.offset === undefined, `${lpath}.offset: a neutral species is held at its μ, not by an offset`);
          links[i] = { type: 'equilibrium', mu: finite(link.mu, `${lpath}.mu (a neutral species is held at its μ̄, J/mol)`) };
        } else {
          need(link.mu === undefined, `${lpath}: a charged species is held by an offset from the terminal voltage, not by mu`);
          const offset = link.offset ?? (terminal === i ? 0 : undefined);
          need(offset !== undefined, `${lpath}.offset: give V_i − V_terminal (V) for this species; only the terminal species defaults to 0`);
          links[i] = { type: 'equilibrium', offset: finite(offset, `${lpath}.offset`) };
        }
      }
    }
    const connected = links.some((l) => l.type !== 'blocked');
    need(terminal === null || links[terminal].type !== 'blocked', `${path}.terminal: '${species[terminal]?.name}' is blocked at this contact; a terminal is a species it connects (an end that passes nothing needs no terminal and no V)`);
    need(cdef.zeroCharge === undefined || cdef.phi !== undefined, `${path}.zeroCharge: only a capacitive or pinned φ law takes an alignment`);
    if (mat.conductor) {
      // a conductor has no φ: its contact holds its carrier's level alone ('bulk', 1.x's spelling, or none)
      const p = typeof cdef.phi === 'string' ? cdef.phi : cdef.phi?.type;
      need(cdef.phi === undefined || p === 'bulk' || p === 'neutral', `${path}.phi: a conductor has no φ to hold; give 'bulk' (1.x's spelling) or none`); // ('neutral', the public 'uncharged', is what it is)
      need(cdef.zeroCharge === undefined, `${path}.zeroCharge: a conductor's contact has no φ law to align`);
      // (a host's end a contact connects nothing at, its insulated end, is no terminal of current;
      // a wire's must hold its carrier)
      // (nor a metal's a port wires: a floating electrode, tied through its wire, ports[k] on it)
      const r = side === 'left' ? 0 : regions.length - 1;
      const wired = Array.isArray(def.ports) && def.ports.some((p) => p?.region === r || p?.region === reg.name);
      need(((mat.inserted || wired) && !connected) || links.some((l, i) => l.type !== 'blocked' && i === mat.conductor.species), `${path}.species: a conductor's contact holds its carrier, '${species[mat.conductor.species].name}', in equilibrium${wired ? ' (or nothing: its port wires it)' : ''}`);
      need(connected || V === 0, deadV(path, wired ? 'its metal floats, wired by its port' : "an insertion host's insulated end"));
      contacts[side] = { side, drive, V, I, R, terminal, links, phi: { type: 'none' }, passes: connected };
      continue;
    }
    if (mat.phiFree) {
      // a φ-free material (strictly neutral, neutral species alone): no φ to hold
      const p = typeof cdef.phi === 'string' ? cdef.phi : cdef.phi?.type;
      need(cdef.phi === undefined || p === 'neutral', `${path}.phi: '${mat.name}' has no φ (strictly neutral, its species all neutral): give 'neutral' or none`);
      need(cdef.zeroCharge === undefined, `${path}.zeroCharge: '${mat.name}' has no φ law to align`);
      need(drive === 'V', `${path}: '${mat.name}' carries no current (its species all neutral), so its contact takes no current or resistance`);
      need(V === 0, deadV(path, `'${mat.name}' carries no current, its species all neutral`));
      contacts[side] = { side, drive, V, I, R, terminal, links, phi: { type: 'none' }, passes: false };
      continue;
    }
    need(cdef.phi !== undefined || !connected, `${path}.phi: a contact with connected species needs an explicit φ law ('bulk', 'neutral', capacitive or pinned)`);
    const raw = cdef.phi === undefined ? { type: 'neutral' } : typeof cdef.phi === 'string' ? { type: cdef.phi } : cdef.phi;
    need(isObject(raw) && ['bulk', 'neutral', 'pinned', 'capacitive'].includes(raw.type), `${path}.phi.type must be one of bulk, neutral, pinned, capacitive`);
    // (a contact that connects nothing beside an ε = 0 region holds no φ law: its end node is
    // neutral, as every node there)
    if (raw.type === 'pinned' && cdef.zeroCharge === 'neutral' && mat.ms?.pressure) {
      need(false, `${path}.phi: '${reg.name}' is a strictly neutral Maxwell–Stefan liquid (ε = 0), whose levels carry the closure's pressure. Give phi: 'bulk' to solve the end's neutrality and closure together. A pinned contact there needs a diffuse layer (planned for contacts)`);
    }
    need(mat.epsr > 0 || raw.type === 'bulk' || raw.type === 'neutral', `${path}.phi: beside a strictly neutral (ε = 0) region a contact is 'bulk' (its end node neutral); a ${raw.type} contact there needs a diffuse layer, planned for contacts, not built yet`);
    fields(raw, `${path}.phi`, raw.type === 'capacitive' ? ['type', 'C'] : ['type']);
    const phi = { type: raw.type };
    if (raw.type === 'capacitive' || raw.type === 'pinned') {
      if (raw.type === 'capacitive') phi.C = positive(raw.C, `${path}.phi.C`);
      // (a pinned plate's zeroCharge 'neutral': where the end is neutral at equilibrium, computed once
      // at compile, compile.js alignNeutral, from the plan neutralContacts makes below)
      if (cdef.zeroCharge === 'neutral') {
        need(raw.type === 'pinned', `${path}.zeroCharge: 'neutral' aligns a pinned plate (phi: { type: 'pinned' } with zeroCharge 'neutral'); a capacitor's zeroCharge is its metal's point of zero charge, a number`);
        phi.zeroCharge = NaN;
        neutralEnds.push({ side, path, reg, mat, links, phi });
      } else phi.zeroCharge = finite(cdef.zeroCharge, `${path}.zeroCharge (V − φ_edge at zero charge)`);
    } else need(cdef.zeroCharge === undefined, `${path}.zeroCharge: only a capacitive or pinned φ law takes an alignment`);
    if (phi.type === 'bulk') {
      need(links.some((l, i) => l.type !== 'blocked' && species[i].z !== 0), `${path}.phi: 'bulk' needs at least one connected charged species at this contact`);
      // neutral at the end must be possible: charge of both signs there, mobile or fixed
      const signs = endChargeSigns(species, mat, reg, grid.x[side === 'left' ? 0 : grid.nNodes - 1]);
      need(signs.size === 2, `${path}.phi: 'bulk' holds the contact neutral, but '${reg.name}' can't be: its charged species and fixed charge all have one sign. ${mat.epsr > 0 ? "Use a plate, phi: { type: 'pinned', zeroCharge }, for a layer of one carrier" : "At ε = 0 give phi: 'uncharged' (its end node's own Gauss row then holds it, counting what a port's plate holds there), the material continuing past the contact"}`);
      // (beside ε > 0, every charged species there held: checked once reactions are known, bulkContacts below)
      if (mat.epsr > 0) bulkEnds.push({ side, path, reg, mat, links });
    }
    // (a pinned contact passes its displacement current: behind a resistance it charges through it, as a gate
    // behind R does, and at a held current its plate's charge, the contact's Gauss readback, is a conserved
    // amount, which steady.js's laws sum)
    // (and a voltage written on a contact nothing passes drives nothing: its current is 0 at any V, so the
    // device would "solve" at a V it never feels; a gate is a plate, which passes its displacement)
    const passes = links.some((l, i) => l.type !== 'blocked' && species[i].z !== 0) || phi.type === 'capacitive' || phi.type === 'pinned';
    need(drive === 'V' || passes, `${path}: driven by ${drive === 'I' ? 'a current' : 'a series resistance'}, but nothing passes it (no connected species, no capacitive plate)`);
    // (one whose only link is at G 0, a slider's end, takes its voltage still)
    const shut = !passes && links.some((l, i) => switchedOff(l) && species[i].z !== 0);
    need(passes || shut || V === 0, deadV(path, connected ? 'it holds only neutral species' : 'no connected species, no capacitive or pinned plate'));
    contacts[side] = { side, drive, V, I, R, terminal, links, phi, passes, shut };
  }
  // An end of no cross-section (a sphere's centre, a cylinder's axis) is a point that nothing passes: a level
  // or φ held there would pass whatever the end box made of it, a mesh artefact
  for (const side of ['left', 'right']) {
    if (grid.area[side === 'left' ? 0 : grid.nNodes - 1] > 0) continue;
    const c = contacts[side], held = c.links.findIndex((l) => l.type !== 'blocked');
    const what = held >= 0 ? (c.links[held].type === 'equilibrium' ? `holds '${species[held].name}'s level` : `passes '${species[held].name}' by a ${c.links[held].type} link`) : !['neutral', 'none'].includes(c.phi.type) ? `holds φ there ('${c.phi.type}')` : c.drive !== 'V' ? 'is driven by a current or a resistance' : '';
    need(!what, `contacts.${side}: the cross-section is zero at this end (a sphere's centre or a cylinder's axis), a point that nothing passes, yet the contact ${what}, ` +
      "which passes only what the mesh makes of it. Leave it connecting nothing (the centre is then closed), or put the electrode at a radius: geometry's r0 > 0");
  }
  // A flow into a contact that blocks a species it carries: in 1D the liquid has nowhere to go, and the
  // solute piles up at the wall (many times the inlet's) or Newton stalls. Its outlet must pass every mobile
  // species the flow carries.
  for (const [side, r] of [['left', 0], ['right', regions.length - 1]]) {
    const reg = regions[r], v = reg.velocity ?? 0;
    if (!(side === 'right' ? v > 0 : v < 0)) continue;
    const mat = materials[reg.material], blocked = species.map((_, i) => i).filter((i) => mat.present[i] && mat.D[i] > 0 && contacts[side].links[i].type === 'blocked');
    need(!blocked.length, `regions[${r}].velocity: the flow carries ${blocked.map((i) => `'${species[i].name}'`).join(', ')} into the ${side} contact, which blocks ${blocked.length > 1 ? 'them' : 'it'}: in 1D the liquid has nowhere to go, and what it carries piles up at the wall. Hold ${blocked.length > 1 ? 'them' : 'it'} there (an outlet), or end the flow at a face`);
  }
  const ports = portsOf(def, regions, materials, species, speciesIndex, grid, contacts, geometry, faces, RT);
  // One terminal that passes anything, every other sealed (no connected charged species, no plate): by charge
  // conservation its current is 0 at any drive, at DC and in time, and its V moves every level together, a
  // gauge (a diode with its right end sealed would "solve" at 0.5 V, passing 0). So its V is 0 (the gauge's
  // own) and it takes no I or R. (A plate is a terminal that passes: two plates, or a plate and a contact,
  // couple.)
  const passing = [...['left', 'right'].map((side) => ({ t: contacts[side], path: `contacts.${side}`, name: side })), ...ports.map((p, k) => ({ t: p, path: `ports[${k}]`, name: p.name }))].filter((x) => x.t.passes);
  if (passing.length === 1) {
    const { t, path } = passing[0], drive = t.drive === 'I' ? 'a current (I)' : t.drive === 'R' ? 'a series resistance (R)' : 'a voltage (V)';
    need(t.drive === 'V' && t.V === 0, `${path}: ${drive} at the only terminal anything passes (every other is sealed: no connected charged species, no capacitive or pinned plate), so by charge conservation its current is 0 at any drive, ` +
      "and its V only moves every level together (a gauge): give another end a contact that conducts (the kit's ohmic({ V })) or a plate, or leave this terminal at V = 0");
  }
  // (a port that passes no current, exchanging only neutral species, sets no level)
  need([contacts.left, contacts.right, ...ports.filter((p) => p.passes)].some((t) => t.drive !== 'I'), ports.length
    ? 'contacts and ports: every terminal is driven by a current, so nothing sets the device\'s level: hold one at a voltage (V, or V behind R)'
    : 'contacts: both terminals are driven by a current, so nothing sets the device\'s level: hold one at a voltage (V, or V behind R)');

  // --- bulk reactions: reversible mass action, any stoichiometry among the species (kf per
  // material), or on 'e- + h+ = 0' SRH (srh: { tauN, tauP, n1 } per material) or Auger
  // (auger: { Cn, Cp }): 1.x's, their prefactors in concentrations under any statistics
  need(def.bulkReactions === undefined || Array.isArray(def.bulkReactions), 'bulkReactions must be an array');
  const reactions = (def.bulkReactions ?? []).map((rdef, k) => {
    const path = `bulkReactions[${k}]`;
    need(isObject(rdef), `${path} must be an object`);
    fields(rdef, path, ['nu', 'equation', 'kf', 'srh', 'auger', 'fixed']);
    const all = stoichiometry(rdef, path);
    const where = rdef.equation === undefined ? `${path}.nu` : `${path}.equation`;
    need(new Set(all.map((t) => t.name)).size === all.length, `${where}: a participant appears twice; give the net reaction`);
    // (a participant that isn't a species is fixed at its μ: the solvent, a solid, a gas, ATP)
    const { terms, fixedA, fixed } = fixedOf(rdef, all, path, where, RT, (name) => speciesIndex.has(name), [...speciesIndex.keys()]);
    const nu = terms.map((t) => ({ i: speciesIndex.get(t.name), nu: t.nu }));
    need(nu.some((t) => t.nu < 0) || fixed.length > 0, `${where}: nothing is consumed (generation from a reservoir needs a fixed participant: give the reservoir, the solvent or a solid, its μ in ${path}.fixed)`);
    need(nu.reduce((s, p) => s + p.nu * species[p.i].z, 0) === 0, `${path}: charge is not balanced${fixed.length ? ' (fixed participants are neutral)' : ''}`);
    const given = ['kf', 'srh', 'auger'].filter((f) => rdef[f] !== undefined);
    need(given.length === 1, `${path}: give kf (mass action), srh (trap-assisted) or auger, one of them`);
    const law = given[0] === 'kf' ? 'massAction' : given[0];
    const table = rdef[given[0]];
    need(isObject(table) && Object.keys(table).length > 0, `${path}.${given[0]} must map material names to ${law === 'massAction' ? 'forward rate constants' : law === 'srh' ? '{ tauN, tauP, n1 }' : '{ Cn, Cp }'}`);
    // (SRH and Auger: one negative and one positive carrier consumed, nothing made)
    let carriers = null;
    if (law !== 'massAction') {
      need(nu.length === 2 && nu.every((t) => t.nu === -1) && species[nu[0].i].z * species[nu[1].i].z < 0 && fixed.length === 0,
        `${path}: ${law === 'srh' ? 'SRH' : 'Auger'} kinetics needs a reaction consuming one negative and one positive species and making none, such as 'e- + h+ = 0' (no fixed participants either)`);
      const [a, b] = nu, neg = species[a.i].z < 0 ? a.i : b.i;
      carriers = { n: neg, p: neg === a.i ? b.i : a.i };
    }
    const kf = new Float64Array(materials.length), runs = new Uint8Array(materials.length), off = [], params = new Array(materials.length).fill(null);
    for (const [mname, v] of Object.entries(table)) {
      const mp = `${path}.${given[0]}.${mname}`;
      need(materialIndex.has(mname), `${mp}: unknown material (the definition has ${materials.map((m) => `'${m.name}'`).join(', ')})`);
      const m = materialIndex.get(mname), mat = materials[m];
      need(!mat.conductor, `${mp}: '${mname}' is a conductor`);
      for (const { i } of nu) need(mat.present[i], `${mp}: '${species[i].name}' is absent from material '${mname}'`);
      if (law === 'massAction') {
        need(typeof v === 'number', `${mp}: a rate constant ≥ 0 per material${isObject(v) ? ' (a profile across the region is planned for 2.x, not built yet)' : ''}, got ${shown(v)}`);
        kf[m] = nonNegative(v, mp);
        if (kf[m] === 0) off.push(m);
        else runs[m] = 1;
        continue;
      }
      need(isObject(v), `${mp} must be ${law === 'srh' ? '{ tauN, tauP, n1 }' : '{ Cn, Cp }'}`);
      if (law === 'srh') {
        fields(v, mp, ['tauN', 'tauP', 'n1']);
        const tauN = positive(v.tauN, `${mp}.tauN`), tauP = positive(v.tauP, `${mp}.tauP`);
        // (n₁ given, or null for n_i; n_i and p₁ = n_i²/n₁ are each node's, features.js srhLevels: a graded
        // region's μ° and c_ref move them, and the material's read there would be far off a near-intrinsic
        // slab's)
        params[m] = { tauN, tauP, n1: v.n1 === undefined ? null : positive(v.n1, `${mp}.n1`) };
      } else {
        fields(v, mp, ['Cn', 'Cp']);
        const Cn = nonNegative(v.Cn ?? 0, `${mp}.Cn`), Cp = nonNegative(v.Cp ?? 0, `${mp}.Cp`);
        need(Cn + Cp > 0, `${mp}: give Cn or Cp (m⁶/(mol²·s)) > 0`);
        params[m] = { Cn, Cp };
      }
      runs[m] = 1;
    }
    return { nu, law, kf, runs, off, params, carriers, path, fixedA, fixed, equation: typeof rdef.equation === 'string' ? rdef.equation : null };
  });

  const light = lightOf(def, species, speciesIndex, materials, materialIndex, grid, geometry);
  bulkContacts(bulkEnds, { species, reactions, light, ports, grid });
  neutralContacts(neutralEnds, { species, reactions, ports, grid });
  mixtureEnds({ species, materials, regions, faces, contacts, ports, reactions, grid, RT });
  const warnings = [...mu0Warnings({ T, materials, regions, faces, ports, reactions, facePaths: named.map((x) => x.path) }), ...unnamedWarnings({ species, materials, regions, faces, named }), ...hostWarnings({ RT, materials, regions, species }), ...adsorbateWarnings({ RT, materials, regions, faces, species }),
    ...barrierWarnings({ RT, species, materials, regions, contacts, grid }), ...beamWarnings({ def, light, materials, regions })];
  return { T, RT, VT, species, speciesIndex, materials, materialIndex, regions, faces, contacts, ports, reactions, grid, geometry, light, warnings };
}

// A strictly neutral region (ε = 0, not a conductor) whose every charged species has a c0: a cold advance
// starts at the c0 written, node by node (start.js, its seeds), and nothing there can carry its charge, so Σ
// z·c0 + ρ_fixed/F must vanish at every node, to 1e-9 of Σ|z·c0| + |ρ_fixed/F| (1.x's start check). → null,
// or the first node off it, in words: the facade's cold advance refuses it (otherwise it fails later on a
// current's error, its reason about something else). Not compile: a cold solve keeps only sealed totals, and
// a c0 written as its seed (a p slab's h⁺ at N_A beside a trace of e⁻, 1e-4 off) answers right. A region
// where a charged species has no c0 is left alone (it follows neutrality from its contact's level), as is a
// port's window that holds a plate or an electrode (charge balanced by what it holds, 1.x's).
export function c0OffNeutral(spec) {
  const { regions, materials, species, grid, ports = [] } = spec;
  for (const [r, reg] of regions.entries()) {
    const mat = materials[reg.material];
    if (mat.conductor || mat.phiFree || mat.epsr !== 0 || !reg.c0) continue;
    const charged = species.map((sp, i) => i).filter((i) => mat.present[i] && species[i].z !== 0);
    if (!charged.length || charged.some((i) => !reg.c0Profile?.[i] && !Number.isFinite(reg.c0[i]))) continue;
    const held = new Set(ports.filter((p) => p.region === r && (p.capacitance || p.reactions?.length)).flatMap((p) => p.nodes.map((n) => n.g)));
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
      if (held.has(g)) continue;
      const x = grid.x[g], fixed = (reg.fixedProfile ? profileAt(reg.fixedProfile, x) : reg.fixedCharge) / FARADAY;
      let q = fixed, scale = Math.abs(fixed);
      for (const i of charged) { const c = c0At(reg, i, x); q += species[i].z * c; scale += Math.abs(species[i].z * c); }
      if (Math.abs(q) <= 1e-9 * scale) continue;
      // (the last charged species' c0 that would balance it, where that is a concentration)
      const last = charged.at(-1), fix = c0At(reg, last, x) - q / species[last].z;
      const hint = fix > 0 ? `${species[last].name} at ${+fix.toPrecision(6)} mol/m³ there would balance it` : 'balance it';
      return `regions[${r}].c0: at x = ${x} m its charge, Σ z·c0${fixed ? ' with the fixed charge' : ''}, is ${q.toPrecision(4)} mol/m³, but '${mat.name}' is strictly neutral (ε = 0) and every charged species there has a c0: make it neutral (${hint}), leave one charged species' c0 out to follow neutrality from its contact's level, or start from a state (from: a solve's result)`;
    }
  }
  return null;
}

// Possible charge signs at an end, including a fixed-charge profile's value at that node.
function endChargeSigns(species, mat, reg, x) {
  const signs = new Set(species.flatMap((sp, i) => (mat.present[i] && sp.z !== 0 ? [Math.sign(sp.z)] : [])));
  const fixed = reg.fixedProfile ? profileAt(reg.fixedProfile, x) : reg.fixedCharge;
  if (fixed !== 0) signs.add(Math.sign(fixed));
  return signs;
}

// A 'bulk' contact beside ε > 0: the end box's neutrality stands in for its Gauss law, and the field at the
// end lands as charge on the contact, booked at the terminal's V while the dielectric sees φ at the end. That
// is an exact, passive plate (an auto-aligned pinned one) only while neutrality ties φ there to V: every
// charged species whose amount there can change held in equilibrium (each level V plus its offset, so
// neutrality is a function of V − φ alone). One blocked or passed at a rate lets φ at the end float with it,
// and the contact does work it doesn't book: an admittance with Re Y < 0, an unsymmetric multi-port Y, a
// non-convex store (Ag | AgNO₃ | Ag with NO₃⁻ blocked; a lightly doped base whose minority passes by a
// velocity; acceptor traps under ohmic contacts). A species that can't change there (immobile, D 0, and made
// or used by no reaction or light in that material, nor by a port over the end node) is fixed charge in all
// but name, and doesn't count. (At ε = 0 every box is neutral and there is no field to land: unchanged)
function bulkContacts(ends, { species, reactions, light, ports, grid }) {
  for (const { side, path, reg, mat, links } of ends) {
    const k = reg.material, g = side === 'left' ? 0 : grid.nNodes - 1;
    const changes = (i) => mat.ms !== undefined || mat.D[i] > 0
      || reactions.some((rx) => rx.runs[k] && rx.nu.some((t) => t.i === i && t.nu !== 0))
      || light.some((l) => l.makes?.some((t) => t.i === i))
      || ports.some((p) => p.nodes?.some((n) => n.g === g));
    const loose = species.map((_, i) => i).filter((i) => mat.present[i] && species[i].z !== 0 && links[i].type !== 'equilibrium' && changes(i));
    if (!loose.length) continue;
    const how = (i) => `'${species[i].name}' ${links[i].type === 'blocked' ? 'is blocked (not held at this contact)' : `is passed by a ${links[i].type} link`}`;
    // (a pinned plate at the neutral end's alignment first, where that alignment is determined: the
    // remedy that keeps 'bulk''s answers at every steady state its held species fix)
    const { why } = neutralPlan({ side, reg, mat, links }, { species, reactions, ports, grid });
    const pinned = "a metal plate, an electrode: phi: { type: 'pinned' } with zeroCharge 'neutral' (aligned once, at compile, where this end is neutral at equilibrium: what 'bulk' is with every species held; in the kit, ohmic({ V, phi: { type: 'pinned' } with zeroCharge 'neutral' }))";
    const others = "phi: 'neutral' where the material continues past the contact (no displacement passes it: zero field there)";
    const plates = "phi: { type: 'pinned' } with zeroCharge (a number), or a capacitive φ law, { type: 'capacitive', C } with zeroCharge";
    need(false, `${path}.phi: 'bulk' holds the end of '${reg.name}' (ε > 0) neutral in place of its Gauss law, which stays passive only while every charged species there is held in equilibrium (φ there then follows V), but ${loose.map(how).join(' and ')}: φ at the end would float with ${loose.length > 1 ? 'them' : 'it'} and the contact would do work it doesn't book. ` +
      (why ? `Give ${others}, or a metal plate, an electrode: ${plates}. A plate at zeroCharge 'neutral' can't place this end: ${why}` : `Give ${pinned}; or ${others}; or ${plates}`) +
      `. (Or hold ${loose.length > 1 ? 'each' : 'it'} in equilibrium, where the contact passes ${loose.length > 1 ? 'them' : 'it'} freely)`);
  }
}

// A pinned plate's neutral alignment, zeroCharge 'neutral': the V − φ at the end at which its box holds
// no charge at the common zero-voltage reference, computed once at compile (alignment.js). The plan
// says what fixes the species' levels there. Offsets and neutral chemical potentials are kept:
// - held: a species the contact or a port holds ('equilibrium') at its zero-drive level;
// - linked: one either passes at a rate (conductance, exchange, velocity) at its link's outside level,
//   where the link passes nothing (at equilibrium every link carries nothing);
// - fixed: one immobile (D 0) that no reaction running there makes or takes, at its c0 there: fixed
//   charge in all but name;
// - tied: one a reaction running in the end material ties at zero affinity to levels already known
//   (its only participant not known: the minority beside a held majority under SRH);
// - a site: immobile species that the reactions running there turn into each other one for one (a
//   trap's empty and filled states, every other participant known), their levels apart by those
//   reactions' zero affinities and their total their c0's there (which those reactions keep: they
//   neither move nor are made, so the end node's total is the definition's);
// light is a drive, off at equilibrium, and doesn't count. Not determined, refused by name with why:
// a charged species that moves and is blocked, not tied (its amount at the end is set by the whole
// device: its total, which the device conserves, spread by the field, not by the contact); one a
// reaction makes from others not fixed there; a port that adds its own plate charge to the end box.
// For an admitted Maxwell–Stefan end, the stores read no closure pressure (an ideal gas or a liquid
// with one species taking room under ε > 0). The end needs charged species and charge of both signs
// to locate a finite root. An open end's held composition must keep its closure.
// Alignment checks that reservoirs of the same species agree and that the reference levels admit
// an equilibrium through the reactions it reads (a trap's two captures beside e⁻ and h⁺ held apart
// don't).
function neutralPlan({ side, reg, mat, links }, { species, reactions, ports, grid }) {
  const k = reg.material, g = side === 'left' ? 0 : grid.nNodes - 1;
  const present = species.map((_, i) => i).filter((i) => mat.present[i]);
  if (mat.ms) {
    if (present.every((i) => species[i].z === 0)) {
      return { why: `'${reg.name}' is a Maxwell–Stefan mixture with only neutral species, so its end neutrality cannot determine the alignment` };
    }
    if (endChargeSigns(species, mat, reg, grid.x[g]).size < 2) {
      return { why: `'${reg.name}' is a Maxwell–Stefan mixture whose species and fixed charge all have one sign, so its end cannot be neutral at a finite alignment` };
    }
  }
  const how = new Map(), held = [], portLevels = [], fixed = [], tied = [], sites = [];
  for (const i of present) if (links[i].type !== 'blocked') { how.set(i, links[i].type === 'equilibrium' ? 'held' : 'linked'); held.push(i); }
  for (const p of ports) {
    const covers = p.nodes.some((n) => n.g === g);
    if (covers && p.capacitance) return { why: `the port '${p.name}' adds its own plate charge to the end box` };
    for (const i of present) {
      const link = p.links[i];
      if (!link || switchedOff(link)) continue;
      const linked = link.type !== 'equilibrium';
      if (!(linked ? covers : link.held.includes(g))) continue;
      how.set(i, linked ? 'linked' : 'held');
      portLevels.push({ i, name: p.name, linked });
    }
  }
  const running = reactions.map((rx, r) => ({ rx, r })).filter(({ rx }) => rx.runs[k]);
  const touches = (i) => running.some(({ rx }) => rx.nu.some((t) => t.i === i && t.nu !== 0));
  for (const i of present) if (!how.has(i) && !(mat.D[i] > 0) && !touches(i)) { how.set(i, 'fixed'); fixed.push(i); }
  for (let moved = true; moved;) {
    moved = false;
    for (const { rx, r } of running) {
      const open = rx.nu.filter((t) => !how.has(t.i));
      if (open.length !== 1) continue;
      how.set(open[0].i, 'tied');
      tied.push({ i: open[0].i, r });
      moved = true;
    }
  }
  // sites: the immobile species still unknown, joined by reactions with exactly two of them open, at
  // ν opposite and equal; one touched by any other reaction isn't a site
  const open = present.filter((i) => !how.has(i) && !(mat.D[i] > 0)), bad = new Set(), edges = [];
  for (const { rx, r } of running) {
    const o = rx.nu.filter((t) => !how.has(t.i));
    if (!o.length) continue;
    if (o.length === 2 && o.every((t) => open.includes(t.i)) && o[0].nu === -o[1].nu) edges.push({ a: o[0].i, b: o[1].i, r });
    else for (const t of o) bad.add(t.i);
  }
  const seen = new Set();
  for (const root of open) {
    if (seen.has(root)) continue;
    // (the component, a spanning tree from its root, and the edges that close a cycle: checked)
    const members = [root], tree = [], used = new Set();
    seen.add(root);
    for (let q = 0; q < members.length; q++) {
      for (const e of edges) {
        if (used.has(e) || (e.a !== members[q] && e.b !== members[q])) continue;
        const to = e.a === members[q] ? e.b : e.a;
        if (seen.has(to)) continue;
        seen.add(to);
        members.push(to);
        used.add(e);
        tree.push({ from: members[q], to, r: e.r });
      }
    }
    const cycles = edges.filter((e) => !used.has(e) && members.includes(e.a)).map((e) => e.r);
    if (members.length < 2 || members.some((i) => bad.has(i))) continue;
    for (const i of members) how.set(i, 'site');
    sites.push({ root, members, tree, cycles });
  }
  const left = present.filter((i) => species[i].z !== 0 && !how.has(i));
  if (left.length) {
    const name = (i) => `'${species[i].name}'`;
    const why = (i) => (mat.D[i] > 0
      ? `${name(i)} moves and is blocked here, so its amount at the end is the whole device's to set (its conserved total, spread by the field), not this contact's`
      : `${name(i)} is made or taken there by a reaction whose other participants this contact doesn't fix either`);
    return { why: left.map(why).join('; ') };
  }
  return { plan: { g, held, portLevels, fixed, tied, sites, reactions: running.map(({ r }) => r) } };
}

// Each pinned contact at zeroCharge 'neutral': its plan, or refused by name with why and what to give
function neutralContacts(ends, { species, reactions, ports, grid }) {
  for (const { side, path, reg, mat, links, phi } of ends) {
    const { plan, why } = neutralPlan({ side, reg, mat, links }, { species, reactions, ports, grid });
    need(!why, `${path}.zeroCharge: 'neutral' aligns the plate where the end of '${reg.name}' is neutral at equilibrium, but ${why}. ` +
      "Give zeroCharge a number (V − φ at the end where the plate holds no charge, V), or phi: 'neutral' where the material continues past the contact (no displacement passes it: zero field there)");
    phi.plan = plan;
  }
}

// A material whose D and ε are for the device's T but whose μ° aren't (mu0T):
// its μ° matter where a reaction's net μ° in it isn't zero or a face passes a species into another
// material whose μ° for it differs; there, a warning ('definition.mu0T') names
// each such place (1.x's, src/device.js; docs/data.md). Where they cancel, nothing: a pump or a channel
// moving the same ions between compartments of one water, a bath of the end's own material, SRH and
// Auger in a semiconductor (which gives no mu0T). A graded region's μ° are the grade's, not compared.
// A material that states no T and holds ions' μ° straight from the library's 25 °C table (a membrane's copied from the water's), or all of two or
// more one step from it (an oil's, over the water's), has those for 25 °C: copied, by species. They count only where such numbers alone are read:
// a μ° its writer set beside one (a couple's E°, a step from water written by hand) is as they meant it at T.
function copied(mat, species) {
  if (mat.T !== undefined) return {};
  const step = species.map(({ name }) => { const mu0 = mat.species[name]?.mu0, at = IONS[ionNamed(name)]?.mu0; return mu0 && at !== undefined ? mu0 - at : NaN; });
  const own = step.map((d, i) => d === 0 || step.some((e, j) => j !== i && Math.abs(e - d) < 1e-6));
  return own.includes(true) ? { mu0T: T25, copied: own, stepped: !step.includes(0) } : {};
}
const CROSSING = ' (a species passing between two materials)';
// (a couple's E° moves by some 2.5 mV a kelvin at most, ferrocyanide's: within MU0_NEAR of T, by under VISIBLE_VOLTS)
const MU0_NEAR = 1e3 * VISIBLE_VOLTS / 2.5;
function mu0Warnings({ T, materials, regions, faces, ports, reactions, facePaths }) {
  const out = [];
  materials.forEach((m, k) => {
    if (m.mu0T === undefined || Math.abs(m.mu0T - T) <= 0.01 || !regions.some((reg) => reg.material === k)) return;
    const reads = [];
    // (Σν·μ° over its participants in this material, against rounding of its terms)
    const net = (terms) => {
      if (m.copied && terms.some(([i]) => m.mu0[i] !== 0 && !m.copied[i])) return false;
      let sum = 0, scale = 0;
      for (const [i, nu] of terms) (sum += nu * m.mu0[i]), (scale += Math.abs(nu * m.mu0[i]));
      return Math.abs(sum) > 1e-9 * scale + 1e-6;
    };
    faces.forEach((face, f) => {
      const mats = [regions[f].material, regions[f + 1].material];
      if (!mats.includes(k)) return;
      // (a conductor's face: its reactions' participants on the electrolyte's edge; any other face's,
      // those on this material's side or sides)
      const mine = (t) => (t.plane ? t.plane === 'edge' : mats[t.side === 'left' ? 0 : 1] === k);
      (face.reactions ?? []).forEach((rx, j) => !switchedOff(rx) && net(rx.nu.filter(mine).map((t) => [t.i, t.nu])) && reads.push(`${facePaths[f]}.reactions[${j}]`));
      const [mA, mB] = mats.map((q) => materials[q]);
      if (mats[0] !== mats[1] && !mA.conductor && !mB.conductor && (face.links ?? []).some((l, i) => l !== 'blocked' && !switchedOff(l) && mA.present[i] && mB.present[i] && mA.mu0[i] !== mB.mu0[i] && (!m.copied || (m.copied[i] && [mA, mB].some((q) => q.mu0T !== undefined && q.mu0T !== m.mu0T))))) reads.push(`${facePaths[f]}${CROSSING}`);
    });
    ports.forEach((port, q) => {
      if (regions[port.region].material !== k) return;
      (port.reactions ?? []).forEach((rx, j) => !switchedOff(rx) && net(rx.nu.filter((t) => t.at === 'node').map((t) => [t.i, t.nu])) && reads.push(`ports[${q}].reactions[${j}]`));
    });
    reactions.forEach((rx, j) => rx.runs[k] && net(rx.nu.map((t) => [t.i, t.nu])) && reads.push(rx.path ?? `bulkReactions[${j}]`));
    if (!reads.length) return;
    out.push({
      code: 'definition.mu0T', where: `materials.${m.name}`, material: m.name, mu0T: m.mu0T, T, reads,
      ...(Math.abs(m.mu0T - T) <= MU0_NEAR && { note: true }),
      message: `${reads.every((x) => x.endsWith(CROSSING)) ? 'Voltages and amounts across a boundary between materials' : 'Reaction constants and electrode potentials'} are off, often by tenths of a millivolt per kelvin: the standard potentials used for ${m.name} are for ${m.mu0T} K, and the device is at ${T} K.`,
      fix: `Give ${m.name} mu0 for ${T} K, with mu0T: ${T}${!m.copied ? '' : m.stepped ? ` (your step, over the numbers of aqueous(names, { T: ${T} }))` : ` (the library's: aqueous(names, { material: '${m.name}' }) follows T)`}.`,
      detail: `materials.${m.name}: its μ° are for ${m.mu0T} K, but the device is at ${T} K, and ${reads.slice(0, 3).join(', ')}${reads.length > 3 ? ` and ${reads.length - 3} more` : ''} ${reads.length > 1 ? 'read' : 'reads'} them: ` +
        // (not "the constants are 298.15 K's": K = e^(−ΔG°/RT) is that ΔG° read at the device's T,
        // Kw at 37 °C 3.5e-14, neither 25 °C's 1.01e-14 nor 37 °C's own; 1.x's wording)
        `an equilibrium constant there is e^(−ΔG°/RT) with ${m.mu0T} K's ΔG° at ${T} K (as if ΔS° were 0), neither ${m.mu0T} K's constant nor ${T} K's (Kw's own moves ~5× between 6 and 25 °C), and an electrode potential is off by its temperature coefficient, often tenths of a mV per kelvin. ` +
        `Give the material μ° for ${T} K and mu0T: ${T}, or leave them where that doesn't matter`,
    });
  });
  return out;
}

// An ion that is on both sides of a membrane and not in its `species` (definition.unnamed). A face's default, local
// equilibrium, is right where two materials meet; beside a species that crosses at a rate (a law, or a reaction that takes
// it from one side to the other) it is a hole in the barrier, and the voltage and the amounts run down through it. An ion
// is said beside another ion's rate, or beside any rate at a capacitance; a molecule beside another molecule's alone, and
// then one that is no quicker (oxygen does pass a membrane that slows glucose, and a protein doesn't). Not said of a
// species at two mu0, one a side: the page has written how it shares itself out between the two (two liquids that don't
// mix). A band's carriers count for neither: a junction may slow one and leave the other free.
function unnamedWarnings({ species, materials, regions, faces, named }) {
  const out = [], list = (names) => (names.length > 1 ? `${names.slice(0, -1).join(', ')} and ${names.at(-1)}` : names[0]);
  faces.forEach((fc, f) => {
    const { path, def: idef } = named[f], sides = [f, f + 1].map((r) => materials[regions[r].material]);
    const solute = species.map((_, i) => i).filter((i) => !['e-', 'h+'].includes(species[i].name) && !sides.some((m) => m.band?.[i]));
    const across = (rx, i) => ['left', 'right'].every((side) => rx.nu.some((t) => t.i === i && t.side === side));
    const rated = solute.filter((i) => isObject(fc.links[i]) || (fc.reactions ?? []).some((rx) => across(rx, i))), molecule = (i) => species[i].z === 0, D = (i) => sides.reduce((most, m) => Math.max(most, m.D[i]), 0);
    const beside = (i) => rated.some((k) => (molecule(i) ? molecule(k) && D(i) <= D(k) : fc.structure === 'capacitive' || !molecule(k)));
    const free = solute.filter((i) => fc.links[i] === 'equilibrium' && !Object.hasOwn(idef?.species ?? {}, species[i].name) && sides[0].mu0[i] === sides[1].mu0[i] && beside(i));
    if (!free.length) return;
    const [names, by] = [free, rated].map((is) => is.map((i) => species[i].name)), one = names.length === 1, [L, R] = [regions[f].name, regions[f + 1].name];
    out.push({
      code: 'definition.unnamed', where: `${path}.species`, species: names,
      message: `${list(names)} ${one ? 'passes' : 'pass'} freely between '${L}' and '${R}' here, as if nothing stood between them: the page says how ${list(by)} ${by.length > 1 ? 'cross' : 'crosses'} it, and not how ${list(names)} ${one ? 'does' : 'do'}.`,
      fix: `In ${path}.species write each: ${names.map((n) => `'${n}': 'blocked'`).join(', ')} where nothing passes, { type: 'permeability', P } at a rate, or 'equilibrium' where it is meant to pass freely.`,
      detail: `${path}: a species on both sides that its species doesn't name is at local equilibrium across it, its μ̄ the same on both sides at any flux. That is the default at a junction, and this face is a barrier to ${list(by)}`,
    });
  });
  return out;
}

// An insertion host's OCV table whose μ at half full sits far below its mu0 (definition.host-mu0): μ° shapes
// nothing in a table (ocv.js), it is the reference a reaction reads the species' activity e^ζ against, so
// with ζ(½) = (μ(½) − μ°)/RT ≪ 0 every activity on the curve is tiny, and a reaction making the species has
// an exchange rate e^{α·ζ(½)} of the one it would have with mu0 on the curve (on a 4 V ideal table ln i₀
// falls 0.50 per RT at α = ½, 0.30 at α = 0.3; with mu0 below the curve it rises instead, a fast reaction,
// not warned). docs/templates-electrochemistry.md's battery particle with mu0 left at 0, 4 V above its curve (ζ(½) = −155.7,
// an exchange rate e^−78 of k0's), would otherwise meet its first advance's refusal in solver words. Said
// from ζ(½) ≤ −20 (0.51 V at 298 K: an exchange rate under e^−10 at α = ½), where a region holds it.
function hostWarnings({ RT, materials, regions, species }) {
  const out = [];
  materials.forEach((m, k) => {
    if (!m.inserted || !regions.some((reg) => reg.material === k)) return;
    for (const [j, { table }] of m.inserted) {
      if (!table) continue;
      const zeta = tableZeta(table, 0, 0.5)[0];
      if (!(zeta <= -20)) continue;
      const name = species[j].name, where = `materials.${m.name}.inserted.${name}`, VT = RT / FARADAY;
      out.push({
        code: 'definition.host-mu0', where, material: m.name, species: name, zeta, mu0: Math.round(m.mu0[j] + zeta * RT),
        message: `A reaction that makes ${name} runs about 10^${Math.round(zeta / 2 / Math.LN10)} times as fast as it should here, next to no current: its standard potential is ${fig(-zeta * VT, 3)} V off its own voltage curve.`,
        fix: `In ${where}, set mu0: ${Math.round(m.mu0[j] + zeta * RT)}, on its ocv curve (the rate is for alpha 0.5).`,
        detail: `${where}: its mu0 (${m.mu0[j]} J/mol) sits ${(-zeta * VT).toPrecision(3)} V (${(-zeta).toPrecision(4)} RT) above μ on its ocv curve at half full, μ(½) = ${(m.mu0[j] + zeta * RT).toPrecision(6)} J/mol. ` +
          `A reaction reads ${name}'s activity e^ζ against mu0, e^${zeta.toFixed(1)} at half full, so an electrode reaction making ${name} has an exchange rate about e^(α·${zeta.toFixed(1)}) of what it would have with mu0 on the curve (e^${(zeta / 2).toFixed(1)} at α = ½): it passes almost no current, and a held current asks a voltage far past the curve or finds none. ` +
          `If k0 was meant at the curve's own activities, give mu0 near μ(½) (for E against Li/Li⁺ with muRef 0, −F·E(½)): mu0: ${Math.round(m.mu0[j] + zeta * RT)}`,
      });
    }
  });
  return out;
}

// An inner plane's adsorbate whose mu0 is far above its dissolved ion's: the two share a scale, so θ/(1 − θ) is
// e^−20 or less of the ion's c/c_ref with no field, and the plane stays bare at any drive a page reaches. That's an adsorption energy written alone
// (−10 kJ/mol beside a chloride at −131) far likelier than an ion that shuns the surface.
function adsorbateWarnings({ RT, materials, regions, faces, species }) {
  const out = [];
  faces.forEach((fc, f) => fc.inner?.forEach((q, side) => {
    if (!q) return;
    const ion = materials[regions[f + side].material].mu0[q.species], up = (q.mu0 - ion) / RT;
    if (!(up >= 20)) return;
    const name = species[q.species].name, where = `face '${fc.name}'`, kJ = (v) => fig(v / 1e3, 4);
    out.push({
      code: 'definition.adsorbate-mu0', where, species: name, zeta: up, mu0: Number(fig(ion + q.mu0, 6)),
      message: `Next to no ${name} adsorbs at ${where}: its energy there is set ${fig((q.mu0 - ion) / 1e3, 3)} kJ/mol above the dissolved ion's, likely a slip in the page's numbers.`,
      fix: `An adsorbate's mu0 (${kJ(q.mu0)} kJ/mol here) is on the ion's own scale (${kJ(ion)}): for an adsorption energy of ${kJ(q.mu0)} kJ/mol give mu0: ${fig(ion + q.mu0, 6)}.`,
      detail: `${where}: its inner plane's ${name} is at equilibrium where RT·(ln(θ/(1−θ)) + gθ) = RT·ln(c/c_ref) + μ°(dissolved) − mu0 − zF·(φ_plane − φ_solution), and mu0 − μ° = ${((q.mu0 - ion) / 1e3).toPrecision(4)} kJ/mol is ${up.toPrecision(3)} RT, so θ is about e^−${up.toFixed(0)} of c/c_ref with no field. mu0 is the dissolved ion's mu0 plus the adsorption energy (from c_ref to half the sites, no field, g 0)`,
    });
  }));
  return out;
}

// A pinned contact whose law puts more of a carrier at its plate than a solid has atoms (definition.barrier): the
// outside level and zeroCharge alone set c_edge = c_ref·e^ζ there, ζ = (zF(offset + zeroCharge) − μ°)/RT, and
// −ζ·RT/F is the barrier (eV). Copper has 1.4e5 mol/m³ of atoms, so past SOLID the barrier is a slip: its sign, or
// the other band's edge (a hole's is counted from E_v, zeroCharge from E_c). In silicon that is 0.26 eV inside the
// band. Under Fermi–Dirac the density says less, and a real accumulation can reach tenths of an eV: INSIDE, there.
// What such a state shows at its plate, a layer thinner than an atom, is the contact's doing, not the statistics'
// or the grid's.
const SOLID = 1e6, INSIDE = 0.5;
function barrierWarnings({ RT, species, materials, regions, contacts, grid }) {
  const out = [];
  for (const [side, reg, x] of [['left', regions[0], grid.x[0]], ['right', regions.at(-1), grid.x.at(-1)]]) {
    const { phi, links } = contacts[side];
    if (phi.type !== 'pinned') continue;
    const mat = gradedAt(materials[reg.material], reg, x), zc = phi.zeroCharge;
    // (barrier = μ°/F − z·(offset + zeroCharge); over: how many times past its bar, as a log)
    const carriers = species.flatMap(({ name, z }, i) => {
      if (links[i].type === 'blocked' || !(mat.band?.[i] || name === 'e-' || name === 'h+')) return [];
      const edge = mat.mu0[i] / FARADAY, { offset } = links[i], barrier = edge - z * (offset + zc), model = mat.models[mat.modelOf[i]]?.type;
      const most = model === undefined ? Math.log(SOLID / mat.cRef[i]) : model === 'fermi-dirac' ? (INSIDE * FARADAY) / RT : Infinity;
      return [{ name, z, edge, offset, barrier, over: (-barrier * FARADAY) / RT - most, lnM: model === undefined ? Math.log(mat.cRef[i] / 1000) - (barrier * FARADAY) / RT : null }];
    });
    const worst = carriers.reduce((a, b) => (b.over > (a?.over ?? 0) ? b : a), null);
    if (!worst) continue;
    const law = carriers.map(({ z, edge, offset, name }) => {
      const at = fig(Math.abs(z * edge - offset), 3), sign = Math.abs(z * edge - offset) < 5e-4 ? 0 : Math.sign(z * edge - offset);
      return `${z < 0 ? (sign === 0 ? 'B' : sign > 0 ? `${at} + B` : `B - ${at}`) : sign === 0 ? '-B' : `${sign < 0 ? '-' : ''}${at} - B`} for ${name}`;
    }).join(', ');
    const litres = worst.lnM === null ? '' : `, so its plate holds ${worst.lnM < 690 ? fig(Math.exp(worst.lnM)) : 'over 1e299'} mol/L of it`;
    out.push({
      code: 'definition.barrier', where: `contacts.${side}.phi`, side, species: worst.name, barrier: worst.barrier, zeroCharge: zc,
      message: `The ${side} contact isn't physical: its barrier for ${worst.name} is ${fig(worst.barrier, 3)} eV, below zero${litres}. Likely a slip in the page's numbers.`,
      fix: `The ${side} contact's zeroCharge: ${fig(zc, 3)} likely has the wrong sign, or counts from the other band's edge. In ${mat.name}, a barrier of B eV is zeroCharge: ${law}.`,
      detail: `contacts.${side}.phi: the plate's alignment and the metal's level put ${worst.name} at e^${((-worst.barrier * FARADAY) / RT).toFixed(1)} times its cRef at the edge, whatever the drive: c_edge = c_ref·exp((zF(offset + zeroCharge) − μ°)/RT), a barrier of ${worst.barrier.toPrecision(3)} eV, where ${worst.lnM === null ? `a Fermi–Dirac carrier warns past ${-INSIDE} eV` : "past 10⁶ mol/m³ a plate holds more than a solid has atoms"}. ` +
        `zeroCharge counts from the electrons' band edge where their μ° is 0: an n-type barrier φ_B is then zeroCharge: φ_B, and a p-type one E_g − φ_B where h⁺'s μ° is the gap (the library's). An accumulation this deep, if one is meant, needs the carrier's Fermi–Dirac or lattice statistics`,
    });
  }
  return out;
}

// Beams of one flux going one way, each written with one material (definition.beam-twice): as one beam, what one
// material takes never reaches the other, so together they make Σa_k − (1 − Π(1 − a_k)) too many per photon, a_k what
// each absorbs, whichever lies in front. A beam whose alpha names its materials has said what the others do to it.
const TWICE = 1e-2;
function beamWarnings({ def, light, materials, regions }) {
  let end = 0;
  const spans = regions.map((reg) => ({ material: reg.material, a: end, b: (end += reg.length) }));
  const beams = light.flatMap((lt, k) => {
    if (lt.kind !== 'beer' || !(lt.flux > 0) || isObject(def.light[k].alpha)) return [];
    const [{ material, alpha }] = lt.absorbs;
    const length = spans.reduce((t, q) => (q.material === material ? t + Math.max(0, Math.min(q.b, lt.to) - Math.max(q.a, lt.from)) : t), 0);
    return [{ ...lt, material, alpha, takes: -Math.expm1(-alpha * length) }];
  });
  const groups = [];
  for (const b of beams) {
    const g = groups.find(([q]) => q.toward === b.toward && Math.abs(q.flux / b.flux - 1) < 1e-9);
    if (g) g.push(b); else groups.push([b]);
  }
  const taken = (g) => g.reduce((t, b) => t + b.takes, 0), once = (g) => 1 - g.reduce((t, b) => t * (1 - b.takes), 1);
  const twice = groups.filter((g) => new Set(g.map((b) => b.material)).size > 1 && taken(g) - once(g) > TWICE);
  if (!twice.length) return [];
  const [g] = twice, perPhoton = (f) => twice.reduce((t, q) => t + q[0].flux * f(q), 0) / twice.reduce((t, q) => t + q[0].flux, 0), made = perPhoton(taken), one = perPhoton(once);
  const keyed = (n) => (/^[\p{L}_$][\p{L}\p{N}_$]*$/u.test(n) ? n : `'${n}'`), alphas = [...new Map(g.map((b) => [materials[b.material].name, b.alpha]))].map(([n, a]) => `${keyed(n)}: ${fig(a, 4)}`);
  const beam = `${keyed(g[0].name)}: { flux: ${fig(g[0].flux, 4)}, alpha: { ${alphas.join(', ')} }${g[0].toward === '-x' ? ", toward: '-x'" : ''} }`;
  return [{
    code: 'definition.beam-twice', where: g[0].path, lights: twice.map((q) => q.map((b) => b.name)), made, one,
    message: `Lights ${g.map((b) => `'${b.name}' (${materials[b.material].name})`).join(' and ')} have the same flux, and each takes it whole, as if the other weren't there: ${fig(made)} pairs a photon${twice.length > 1 ? ` (with ${twice.length - 1} more like them)` : ''}, where one beam makes ${fig(one)}.`,
    fix: `As one beam: ${beam}.`,
    detail: `${twice.map((q) => q.map((b) => b.path).join(' and ')).join('; ')}: a source with one material and a number for alpha passes every other material untouched, so each of these absorbs from the whole flux: ${made.toPrecision(4)} photons taken for each one sent, where one beam through both gives ${one.toPrecision(4)}. ` +
      `If they are one beam, write one source with each material's α (what the first takes doesn't reach the next); two sources are right for it only with the second's flux what the first leaves, Φ·e^(−αd), which a change of the first's thickness makes stale. If they are two colours, each let through by the other's material, say so and this goes: alpha: { ${alphas[0]} }, with no material`,
  }];
}

// Light: a declared external source, generating its species where it's absorbed, at a rate the light
// sets alone (r ≠ 0 at A = 0: a 'driven' channel, its work the light's,
// named). Each entry { name, material, makes, from, to, toward } and either Beer–Lambert's { flux,
// alpha }, a photon flux Φ (mol/(m²·s)) entering at from heading toward +x (or at to heading −x,
// toward: '-x') and absorbed at G(x) = Φα·e^{−τ(x)} (mol/(m³·s)) until it leaves [from, to], τ(x) the sum of
// α × length over what it has crossed: alpha a number, its one material's, or { material: α } for a beam
// several take in turn (no material beside it); a material not named is transparent to it. Or a
// uniform { rate } (mol/(m³·s)) over [from, to] (a thin film lit evenly). from and to are the device's
// x (default its ends); makes what one absorbed photon makes, 'e- + h+' (the default where both are
// species) or { species: ν > 0 }, its charge balanced. Through a cross-section Φ is per area at the face
// it enters by and the beam spreads or converges with A, its photons conserved; a uniform rate is per
// volume. Each node takes what's deposited in its box's part of [from, to] (features.js light), exact
// on any grid (light absorbed within a fraction of a cell still generates what it should).
function lightOf(def, species, speciesIndex, materials, materialIndex, grid, geometry) {
  need(def.light === undefined || Array.isArray(def.light), 'light must be an array of sources');
  const names = new Set();
  return (def.light ?? []).map((ldef, k) => {
    const path = `light[${k}]`;
    need(isObject(ldef), `${path} must be an object`);
    fields(ldef, path, ['name', 'material', 'makes', 'from', 'to', 'toward', 'flux', 'alpha', 'rate']);
    // (an unnamed source is light-k: its name is carried in the keys, which a space breaks)
    const name = ldef.name === undefined ? `light-${k}` : ldef.name;
    need(typeof name === 'string' && name.length > 0 && !names.has(name), `${path}.name must be a string, each source's own`);
    keyName(name, `${path}.name`, 'the source\'s name');
    names.add(name);
    // (each material the light makes its species in, by index: the order its alpha lists them in changes no bit)
    const several = isObject(ldef.alpha);
    if (several) {
      need(ldef.material === undefined, `${path}: alpha names the beam's materials ({ ${Object.keys(ldef.alpha).join(', ')} }), so leave material out${typeof ldef.material === 'string' && ldef.alpha[ldef.material] === undefined ? ` and give '${ldef.material}' its α there` : ''}`);
      need(Object.keys(ldef.alpha).length > 0, `${path}.alpha: give each material the beam is absorbed in its α (1/m), { ${shown(materials.find((mat) => !mat.conductor)?.name ?? 'Si').slice(1, -1)}: 1e6 }`);
    } else need(materialIndex.has(ldef.material), `${path}.material: unknown material ${shown(ldef.material)} (the material that takes the light; a beam several absorb in turn gives each its α instead, alpha: { ${materials.filter((mat) => !mat.conductor).slice(0, 2).map((mat) => `'${mat.name}': 1e6`).join(', ')} })`);
    const absorbs = (several ? Object.keys(ldef.alpha) : [ldef.material]).map((mname) => {
      const at = several ? `${path}.alpha.${mname}` : `${path}.material`;
      need(materialIndex.has(mname), `${at}: unknown material ${shown(mname)}`);
      const m = materialIndex.get(mname);
      need(!materials[m].conductor, `${at}: '${mname}' is a conductor`);
      return { material: m, alpha: several ? nonNegative(ldef.alpha[mname], `${at} (1/m)`) : 0 };
    }).sort((a, b) => a.material - b.material);
    let makes;
    if (ldef.makes === undefined || typeof ldef.makes === 'string') {
      const text = ldef.makes ?? 'e- + h+';
      need(ldef.makes !== undefined || (speciesIndex.has('e-') && speciesIndex.has('h+')), `${path}.makes: give what the light makes (no e- and h+ to default to)`);
      // terms split on ' + ' (spaced, as 1.x's equations: 'h+' keeps its sign), each 'ν name' or 'name'
      makes = text.split(/\s\+\s/).map((t) => t.trim());
      const nu = new Map();
      for (const t of makes) {
        const mm = /^(\d+)?\s*(\S+)$/.exec(t);
        need(mm && speciesIndex.has(mm[2]), `${path}.makes: unknown species in '${text}' ('${t}')`);
        const i = speciesIndex.get(mm[2]);
        nu.set(i, (nu.get(i) ?? 0) + (mm[1] ? Number(mm[1]) : 1));
      }
      makes = [...nu].map(([i, v]) => ({ i, nu: v }));
    } else {
      need(isObject(ldef.makes), `${path}.makes must be a string ('e- + h+') or { species: ν }`);
      makes = Object.entries(ldef.makes).map(([sname, v]) => {
        need(speciesIndex.has(sname), `${path}.makes.${sname}: unknown species`);
        need(Number.isInteger(v) && v > 0, `${path}.makes.${sname}: ν must be a positive integer`);
        return { i: speciesIndex.get(sname), nu: v };
      });
    }
    need(makes.length > 0, `${path}.makes: it makes nothing`);
    need(makes.reduce((q, t) => q + t.nu * species[t.i].z, 0) === 0, `${path}.makes: its charge doesn't balance (light makes no net charge)`);
    for (const { material } of absorbs) for (const t of makes) need(materials[material].present[t.i], `${path}.makes: '${species[t.i].name}' is absent from '${materials[material].name}'${several ? ` (left out of alpha, '${materials[material].name}' is transparent to the beam; take what it would absorb off the flux)` : ''}`);
    const from = ldef.from === undefined ? 0 : finite(ldef.from, `${path}.from (m, the device's x)`);
    const to = ldef.to === undefined ? grid.length : finite(ldef.to, `${path}.to (m, the device's x)`);
    need(to > from, `${path}: [from, to] = [${from}, ${to}] holds nothing`);
    const toward = ldef.toward === undefined ? '+x' : ldef.toward;
    need(toward === '+x' || toward === '-x', `${path}.toward must be '+x' or '-x'`);
    // (0 is dark: a box that takes no light has no channel, features.js light, so a source at 0 is the
    // no-light device's, channel for channel; a light slider reaches 0 and an edit darkens a device)
    let kind, flux = 0, rate = 0;
    if (ldef.rate !== undefined) {
      need(ldef.flux === undefined && ldef.alpha === undefined, `${path}: give a uniform rate, or Beer–Lambert's flux and alpha, not both`);
      need(ldef.toward === undefined, `${path}.toward: a uniform rate has no direction`);
      kind = 'uniform'; rate = nonNegative(ldef.rate, `${path}.rate (mol/(m³·s), 0 is dark)`);
    } else {
      kind = 'beer'; flux = nonNegative(ldef.flux, `${path}.flux (photons, mol/(m²·s), 0 is dark)`);
      if (!several) absorbs[0].alpha = positive(ldef.alpha, `${path}.alpha (1/m)`);
    }
    // (through a cross-section a beam's flux is per area at the face it enters by: none enters a point)
    if (kind === 'beer' && geometry.type !== 'planar') need(crossSection(geometry).at(toward === '+x' ? from : to) > 0, `${path}: the light enters at x = ${toward === '+x' ? from : to} m, where the cross-section is 0 (a sphere's centre): no photons enter there`);
    return { name, absorbs, makes, from, to, toward, kind, flux, rate, path };
  });
}

// A material's Maxwell–Stefan transport (src/stefan.js): { closure, D: { 'A|B': Đ (m²/s) } for every
// pair of the material's species (either order), frame: 'volume' (the default and the only one) }.
// Every species present takes part, and every one moves: its flux is its velocity in the lab, its
// diffusion in the volume-averaged frame plus what the volume-averaged velocity carries, that
// velocity solved from the closure and the region's ends (features.js). closure: { total: c_T }
// (mol/m³), a fixed total concentration (an ideal gas at uniform T and p: every v̄ = 1/c_T), or
// { volumes: { species: v̄ } } (m³/mol, every species of the mixture, one at least > 0), a fixed
// volume Σ v̄_i c_i = 1 (a liquid; a species of v̄ 0 takes no room). Each species' D (in place of its
// own, refused beside this) is its Đ with the mixture's matrix (its one neutral species that takes
// the most room, where there is one: a liquid's solvent), else with the species it moves against
// least, for what reads a mobility (a drawn face's dilute limit, draw.js). The solvent's frame
// (frame: 'solvent', solvent: name), in which a named species stands still, is refused by name: in a
// transient it would relax a closed cell at the true rate over the solvent's volume fraction.
// A face between two materials passes some species of a Maxwell–Stefan mixture on either side, never
// all: with every one linked by an ideal link the two sides' closures would both set one composition
// (a two-phase equilibrium, with the pressure jump between the phases, not modelled).
function mixtureLinks(path, mats, links, species) {
  for (const mat of mats) {
    if (!mat.ms) continue;
    const linked = mat.ms.list.filter((i) => links[i] !== 'blocked' && !switchedOff(links[i]));
    need(linked.length < mat.ms.list.length, `${path}: it passes every species of '${mat.name}' (${mat.ms.list.map((i) => species[i].name).join(', ')}), a Maxwell–Stefan mixture under a closure: both sides would set one composition (a two-phase equilibrium, its pressure jump not modelled). Block one of them there (species: { ${species[mat.ms.list.at(-1)].name}: 'blocked' })`);
  }
}

// Each Maxwell–Stefan region's ends (features.js reads them): 'open' where its contact holds every
// species of the mixture (a reservoir, whose levels must keep the closure: checked here where they
// are all neutral, so set at compile), else 'closed'. A port holding every species at a node is
// refused (it would split the region in two), and so is a source that makes or takes volume
// (Σ ν·v̄ ≠ 0: a reaction, a port's link) in a region open at both ends, where how its volume divides
// between the ends is set by viscous drag, which isn't modelled.
function mixtureEnds({ species, materials, regions, faces, contacts, ports, reactions, grid, RT }) {
  regions.forEach((reg, r) => {
    const mat = materials[reg.material], ms = mat.ms;
    if (!ms) return;
    // (a strictly neutral liquid carries the closure's pressure in its levels, features.js
    // carriesPressure: its reservoirs' levels are full potentials)
    const ends = {}, pressures = {}, pressured = ms.pressure;
    // (an end is open, a reservoir of volume, where its contact holds every species that takes room: the
    // volume crosses it freely, its box's closure the levels' (features.js mixturePlan). A species of v̄ 0 it
    // blocks keeps its own balance there: a solvent that alone takes room, held beside the cation, the anion
    // blocked, is a closed end for the salt and an open one for the volume)
    const roomy = ms.list.filter((_, q) => ms.w[q] !== 0);
    for (const [side, edge] of [['left', 0], ['right', regions.length - 1]]) {
      const c = contacts[side];
      const open = r === edge && roomy.every((i) => c.links[i].type === 'equilibrium');
      ends[side] = open ? 'open' : 'closed';
      if (!open) continue;
      // (its pressure p̂ = λ̂ + c_T, compared below, needs every species' c: not known before the solve
      // where one isn't held there. A strictly neutral liquid's (ms.pressure: epsr 0) charged species'
      // c are known: φ̂ by the box's neutrality, Σ z_i c_i + ρ_fixed/F = 0, its charge decreasing in φ̂ (the
      // closure's λ̂ moving with it: dq/dφ̂ = −Σz²c + (Σ v̄zc)²/Σv̄²c ≤ 0 by Cauchy–Schwarz))
      if (!ms.list.every((i) => c.links[i].type === 'equilibrium')) pressures[side] = null;
      if (pressured) {
        // (a liquid's held levels are full potentials, μ = μ° + RT ln(c/c_ref) − RT v̄ c_T + v̄ p: the
        // reservoir's composition and λ̂ = p̂ − c_T from its closure, Σ v̄_i c_ref e^{(μ_i − μ°_i)/RT − z_iφ̂ − v̄_i λ̂}
        // = 1 over the species taking room, decreasing in λ̂ whatever the v̄'s signs; its pressure p̂ = λ̂
        // + Σc, compared below; a charged species' μ̄ is z·F·offset from the end's voltage, a gauge φ̂ takes up)
        if (pressures[side] === null) continue;
        const z = ms.list.map((i) => species[i].z);
        const a = ms.list.map((i) => Math.log(mat.cRef[i]) + ((z[ms.list.indexOf(i)] === 0 ? c.links[i].mu : z[ms.list.indexOf(i)] * FARADAY * c.links[i].offset) - mat.mu0[i]) / RT);
        const bisect = (f, lo0, hi0) => { // f decreasing; its root
          let lo = lo0, hi = hi0;
          for (let k = 0; k < 200 && f(lo) < 0; k++) lo *= 2;
          for (let k = 0; k < 200 && f(hi) > 0; k++) hi *= 2;
          for (let k = 0; k < 300; k++) { const mid = 0.5 * (lo + hi); if (f(mid) > 0) lo = mid; else hi = mid; }
          return 0.5 * (lo + hi);
        };
        const lamAt = (phi) => bisect((lam) => ms.list.reduce((t, i, q) => t + ms.w[q] * Math.exp(a[q] - z[q] * phi - ms.w[q] * lam), 0) - 1, -1, 1);
        const fixed = (reg.fixedProfile ? profileAt(reg.fixedProfile, grid.x[side === 'left' ? 0 : grid.nNodes - 1]) : reg.fixedCharge ?? 0) / FARADAY;
        const phi = z.some((x) => x !== 0) ? bisect((ph) => { const lam = lamAt(ph); return ms.list.reduce((t, i, q) => t + z[q] * Math.exp(a[q] - z[q] * ph - ms.w[q] * lam), 0) + fixed; }, -1, 1) : 0;
        const lam = lamAt(phi), cs = ms.list.map((i, q) => Math.exp(a[q] - z[q] * phi - ms.w[q] * lam));
        pressures[side] = { p: lam + cs.reduce((t, x) => t + x, 0), cT: cs.reduce((t, x) => t + x, 0), what: ms.list.map((i, q) => `${species[i].name} ${cs[q].toPrecision(6)}`).join(', ') };
        continue;
      }
      if (!ms.list.every((i) => species[i].z === 0)) continue;
      let v = 0, size = 0;
      const cs = roomy.map((i) => { const q = ms.list.indexOf(i), ci = mat.cRef[i] * Math.exp((c.links[i].mu - mat.mu0[i]) / RT); v += ms.w[q] * ci; size += Math.abs(ms.w[q] * ci); return `${species[i].name} ${ci.toPrecision(6)}`; });
      need(Math.abs(v - 1) <= 1e-9 * size, `contacts.${side}: it holds every species of '${mat.name}' that takes room (an open end, a reservoir of volume), so its levels must keep the closure, Σ v̄_i c_i = 1 (maxwellStefan.closure), but give ${v.toPrecision(10)} (${cs.join(', ')} mol/m³)`);
    }
    // (a liquid open at both ends: its two reservoirs at one mechanical pressure, which no viscous drag
    // modelled would let differ; with a species one end doesn't hold, its composition there isn't known here)
    if (pressured && ends.left === 'open' && ends.right === 'open') {
      need(pressures.left && pressures.right, `contacts: '${reg.name}' is open at both ends (each contact holds every species that takes room) with a species of v̄ 0 not held at one: planned, the two reservoirs' pressures can't be compared before the solve. Close one end (block a species that takes room there), or hold every species at both`);
      const dp = pressures.right.p - pressures.left.p, scale = Math.max(pressures.left.cT, pressures.right.cT);
      need(Math.abs(dp) <= 1e-9 * scale, `contacts: '${reg.name}' is open at both ends, its two reservoirs at different pressures: their levels (full potentials, μ = μ° + RT ln(c/c_ref) − RT v̄ c_T + v̄ p) give contacts.left's reservoir ${pressures.left.what} and contacts.right's ${pressures.right.what} mol/m³, contacts.right's pressure ${(dp * RT).toPrecision(6)} Pa above contacts.left's, which an inviscid liquid between them can't hold (no viscous drag modelled). Give both at one pressure: each species' μ = μ° + RT·(ln(c/c_ref) − v̄·c_T) + v̄·p with one p, or write each as the kit's bath(c, { … }), which puts its levels at the liquid's ambient pressure, its solvent's pure liquid's`);
    }
    reg.mixtureEnds = ends;
    // (a liquid where one species alone takes room, every other's v̄ 0, under epsr > 0: its level is its
    // store's, not its full potential, the closure's pressure share −RT·v̄·c_T not carried (features.js
    // carriesPressure: in a resolved charged layer the pressure carries the Maxwell stress, not built). Where
    // that level enters a rate or a hold other than an open end's, the answer would be wrong by van 't
    // Hoff's: water exchanged at a port beside a salt gradient would move nothing where its full potential
    // moves it. At epsr 0 the level is the full potential)
    const lone = !ms.pressure && ms.closure.total === null && ms.w.filter((x) => x !== 0).length === 1 ? ms.list[ms.w.findIndex((x) => x !== 0)] : -1;
    if (lone >= 0) {
      const sname = species[lone].name;
      const why = `'${sname}' alone takes room in '${mat.name}', whose epsr > 0, so its level is its store's, not its full potential: the closure's pressure share −RT·v̄·c_T isn't carried (in a resolved charged layer the pressure carries the Maxwell stress as well, not built), and a level held, passed or reacted here would read no osmotic pressure (van 't Hoff's). Planned: give '${mat.name}' epsr: 0 (strictly neutral, the layers analytic at its faces: its levels then carry the closure's pressure), or hold '${sname}' only at an open end (a contact holding every species)`;
      for (const [side, edge] of [['left', 0], ['right', regions.length - 1]]) {
        if (r === edge && ends[side] === 'closed') need(contacts[side].links[lone].type === 'blocked', `contacts.${side}: it holds ${why}`);
      }
      for (const [k, p] of ports.entries()) {
        if (p.region !== r) continue;
        need(!p.links[lone] || switchedOff(p.links[lone]), `ports[${k}]: it passes ${why}`);
        for (const [q, rx] of (p.reactions ?? []).entries()) need(switchedOff(rx) || !rx.nu.some((t) => t.i === lone), `ports[${k}].reactions[${q}]: it takes part ${why}`);
      }
      for (const f of [r - 1, r]) {
        const face = faces[f];
        if (!face) continue;
        const link = face.links?.[lone];
        need(link === undefined || link === 'blocked' || link?.type === 'blocked' || switchedOff(link), `interfaces[${f}]: it passes ${why}`);
        for (const [q, rx] of (face.reactions ?? []).entries()) need(switchedOff(rx) || !rx.nu.some((t) => t.i === lone), `interfaces[${f}].reactions[${q}]: it takes part ${why}`);
      }
      reactions.forEach((rx) => need(!rx.runs[reg.material] || !rx.nu.some((t) => t.i === lone), `${rx.path}: it takes part ${why}`));
    }
    // (faces: an end at a face is closed, mixtureLinks having kept one species blocked)
    for (const [k, p] of ports.entries()) {
      if (p.region !== r) continue;
      const held = ms.list.map((i) => new Set(p.links[i]?.held ?? []));
      for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) need(!held.every((h, q) => ms.w[q] === 0 || h.has(g)), `ports[${k}]: it holds every species of '${mat.name}' that takes room at x = ${grid.x[g]} m, a Maxwell–Stefan mixture under a closure: planned (the node would be a reservoir of volume inside the region, splitting its volume-averaged velocity in two); leave one species that takes room unheld`);
    }
    const volume = (pairs) => { let a = 0, size = 0; for (const [i, nu] of pairs) { const q = ms.list.indexOf(i); if (q < 0) continue; a += nu * ms.w[q]; size += Math.abs(nu * ms.w[q]); } return Math.abs(a) > 1e-12 * size ? a : 0; };
    // a liquid with no open end can't change its volume (a gas's pressure can: its compression)
    if (ends.left === 'closed' && ends.right === 'closed' && ms.closure.total === null) {
      const why = `a liquid's volume (its closure, Σ v̄_i c_i = 1) in a region with no open end, where it can't change (its boundary would move, or an osmotic pressure rise, neither modelled): give '${reg.name}' an open end (a contact holding every species of '${mat.name}')`;
      reactions.forEach((rx) => need(!rx.runs[reg.material] || volume(rx.nu.map((t) => [t.i, t.nu])) === 0, `${rx.path}: it makes or takes volume in '${reg.name}' (Σ ν·v̄ = ${volume(rx.nu.map((t) => [t.i, t.nu])).toPrecision(4)} m³/mol), ${why}`));
      for (const [k, p] of ports.entries()) {
        if (p.region !== r) continue;
        const passes = ms.list.filter((i, q) => p.links[i] && species[i].z === 0 && ms.w[q] !== 0);
        need(!passes.length, `ports[${k}]: it passes ${passes.map((i) => `'${species[i].name}'`).join(', ')}, neutral and taking room: ${why}`);
      }
    }
    if (ends.left !== 'open' || ends.right !== 'open') return;
    reactions.forEach((rx) => need(!rx.runs[reg.material] || volume(rx.nu.map((t) => [t.i, t.nu])) === 0, `${rx.path}: it makes or takes volume in '${reg.name}' (Σ ν·v̄ = ${volume(rx.nu.map((t) => [t.i, t.nu])).toPrecision(4)} m³/mol), which is open at both ends (each contact holds every species of '${mat.name}'): how that volume divides between the two ends is set by viscous drag, which isn't modelled. Close one end (block a species there)`));
    for (const [k, p] of ports.entries()) {
      if (p.region !== r) continue;
      const passes = ms.list.filter((i, q) => p.links[i] && !switchedOff(p.links[i]) && ms.w[q] !== 0);
      need(!passes.length, `ports[${k}]: it passes ${passes.map((i) => `'${species[i].name}'`).join(', ')}, which take room in '${reg.name}', open at both ends (each contact holds every species of '${mat.name}'): how the volume it makes divides between the two ends is set by viscous drag, which isn't modelled. Close one end (block a species there)`);
    }
  });
}

const SOLVENT_GONE = 'the solvent\'s frame is gone: every species of the mixture moves, its flux its velocity in the lab, the volume-averaged velocity solved from the closure and the region\'s ends, so no species is named to stand still. Drop solvent (and frame: \'solvent\'); hold or block what was the solvent at a contact like any other species';

function maxwellStefanOf(raw, path, { present, species, speciesIndex, D }) {
  need(isObject(raw), `${path} must be { closure, D }`);
  fields(raw, path, ['frame', 'solvent', 'closure', 'D', 'M']);
  const list = species.map((_, i) => i).filter((i) => present[i]);
  need(list.length >= 2, `${path}: a mixture of at least two species`);
  need(raw.solvent === undefined, `${path}.solvent: ${SOLVENT_GONE}`);
  need(raw.frame !== 'solvent', `${path}.frame: ${SOLVENT_GONE}`);
  // (each box's mass Σ M_i·n_i would be conserved, every rate keeping it: a combination per node with
  // non-integer weights, which facts.js's conserved combinations can't find; stefan.js's law has the frame)
  need(raw.frame !== 'mass', `${path}.frame: the mass frame is planned (its law is built: each box's mass is then conserved, a combination the steady solve can't yet find); the volume frame is the default`);
  need(raw.frame === undefined || raw.frame === 'volume', `${path}.frame must be 'volume' (the volume-averaged velocity, solved), the default`);
  need(raw.M === undefined, `${path}.M: only the mass frame takes molar masses, and it is planned`);
  need(isObject(raw.D), `${path}.D must map each pair 'A|B' to its Đ (m²/s)`);
  const m = list.length, at = new Map(list.map((i, k) => [i, k])), Dm = new Float64Array(m * m);
  for (const [key, v] of Object.entries(raw.D)) {
    const names = key.split('|');
    need(names.length === 2 && names.every((nm) => speciesIndex.has(nm) && at.has(speciesIndex.get(nm))) && names[0] !== names[1], `${path}.D.${key}: a pair of the mixture's species, 'A|B'`);
    const a = at.get(speciesIndex.get(names[0])), b = at.get(speciesIndex.get(names[1]));
    need(Dm[a * m + b] === 0, `${path}.D.${key}: the pair is given twice`);
    Dm[a * m + b] = Dm[b * m + a] = positive(v, `${path}.D.${key} (m²/s)`);
  }
  for (let a = 0; a < m; a++) for (let b = a + 1; b < m; b++) need(Dm[a * m + b] > 0, `${path}.D: no Đ for '${species[list[a]].name}|${species[list[b]].name}' (every pair of the mixture's species)`);
  // the closure: a volume per species (a fixed total is every v̄ = 1/c_T)
  const forms = `closure: { total: c_T } (mol/m³: an ideal gas at uniform T and p, Σ c_i = c_T) or { volumes: { ${list.map((i) => species[i].name).join(', ')} } } (m³/mol, partial molar volumes: a liquid, Σ v̄_i c_i = 1)`;
  need(isObject(raw.closure), `${path}.closure: the mixture's volume follows a closure, which must be given: ${forms}`);
  const { solvent: named, ...closureForm } = raw.closure;
  need(Object.keys(closureForm).length === 1 && (raw.closure.total !== undefined || raw.closure.volumes !== undefined), `${path}.closure: one of ${forms}`);
  need(named === undefined || raw.closure.volumes !== undefined, `${path}.closure.solvent: a gas's closure (total) has no solvent: its levels are its full potentials at its own pressure, every v̄ = 1/c_T`);
  const v = new Float64Array(m);
  if (raw.closure.total !== undefined) v.fill(1 / positive(raw.closure.total, `${path}.closure.total (c_T, mol/m³)`));
  else {
    const vols = raw.closure.volumes;
    need(isObject(vols), `${path}.closure.volumes must map each of the mixture's species to its partial molar volume (m³/mol)`);
    for (const nm of Object.keys(vols)) need(speciesIndex.has(nm) && at.has(speciesIndex.get(nm)), `${path}.closure.volumes.${nm}: not one of the mixture's species (${list.map((i) => species[i].name).join(', ')})`);
    for (const [k, i] of list.entries()) {
      const vp = `${path}.closure.volumes.${species[i].name}`;
      need(vols[species[i].name] !== undefined, `${vp}: every species of the mixture takes a partial molar volume (m³/mol; 0 for one that takes no room)`);
      v[k] = finite(vols[species[i].name], `${vp} (m³/mol)`);
    }
    need(v.some((x) => x > 0), `${path}.closure.volumes: no species takes room (every v̄ ≤ 0): the volume has nothing to fill it`);
  }
  // A liquid's solvent: the neutral species taking room, where there is one (a charged one's pure liquid
  // isn't neutral), else the one closure.solvent names. Its pure liquid sets the ambient pressure, p̂ =
  // 1/v̄_solvent, at which a molar level is its full potential in the dilute limit (λ̂ = p̂ − c_T → 0): a
  // sealed region is at it, and the kit's bath() writes its levels at it. ambient is that p̂ in λ̃'s
  // units, v̄_max·p̂ (features.js); 0, the levels' reference p̂ = 0, where there is none (a gas; a liquid
  // of several neutral species taking room, none named: bath() refuses it by name)
  const neutralRoomy = list.filter((i, k) => species[i].z === 0 && v[k] > 0);
  let solvent = -1;
  if (named !== undefined) {
    const k = typeof named === 'string' && speciesIndex.has(named) ? list.indexOf(speciesIndex.get(named)) : -1;
    need(k >= 0, `${path}.closure.solvent: ${JSON.stringify(named)} is not one of the mixture's species (${list.map((i) => species[i].name).join(', ')})`);
    need(species[list[k]].z === 0 && v[k] > 0, `${path}.closure.solvent: '${named}' ${species[list[k]].z !== 0 ? 'is charged' : 'takes no room (v̄ ≤ 0)'}: the solvent is a neutral species taking room, whose pure liquid sets the ambient pressure${neutralRoomy.length ? ` (${neutralRoomy.map((i) => `'${species[i].name}'`).join(', ')})` : ''}`);
    solvent = list[k];
  } else if (raw.closure.volumes !== undefined && neutralRoomy.length === 1) solvent = neutralRoomy[0];
  // the matrix: the one neutral species taking the most room (a liquid's solvent), where unique
  let matrix = -1, most = 0, tie = false;
  list.forEach((i, k) => { if (species[i].z !== 0) return; if (v[k] > most) { matrix = i; most = v[k]; tie = false; } else if (v[k] === most && most > 0) tie = true; });
  if (tie) matrix = -1;
  list.forEach((i, k) => { D[i] = matrix >= 0 && i !== matrix ? Dm[k * m + at.get(matrix)] : Math.max(...list.filter((j) => j !== i).map((j) => Dm[k * m + at.get(j)])); });
  // (the closure's row is written over the largest v̄, in that species' amount: features.js)
  const scale = Math.max(...v), ambient = solvent >= 0 ? scale / v[list.indexOf(solvent)] : 0;
  return { frame: 'volume', list, D: Dm, w: v, closure: { volumes: v, total: raw.closure.total ?? null, scale, solvent, ambient }, matrix };
}

// The device's cross-section A(x), 1.26's spelling: planar (the default, A = 1 m², so currents read
// as densities), spherical or cylindrical about a centre r0 to the left of x = 0 (r = r0 + x), or
// a profile { area: { x, values } } of A in m². Every flux, current and amount is then a total
// through A (grid.js applyGeometry).
function geometryOf(g) {
  if (g === undefined || g === 'planar') return { type: 'planar' };
  if (g === 'spherical' || g === 'cylindrical') g = { type: g };
  need(isObject(g), "geometry must be 'planar', 'spherical', 'cylindrical', { type, r0 } or { area: { x, values } }");
  if (g.area !== undefined) {
    fields(g, 'geometry', ['area']);
    const p = profile(g.area, 'geometry.area', 'cross-sections (m²)', (a) => a >= 0, 'a cross-section ≥ 0 (m²)');
    need([...p.values].some((a) => a > 0), 'geometry.area: the cross-section is zero everywhere');
    return { type: 'profile', x: p.x, values: p.values };
  }
  fields(g, 'geometry', ['type', 'r0']);
  need(['planar', 'spherical', 'cylindrical'].includes(g.type), "geometry.type must be 'planar', 'spherical' or 'cylindrical'");
  if (g.type === 'planar') {
    need(g.r0 === undefined, "geometry.r0: a planar device has no centre; r0 is for 'spherical' or 'cylindrical'");
    return { type: 'planar' };
  }
  const r0 = g.r0 === undefined ? 0 : nonNegative(g.r0, 'geometry.r0 (m, the radius at x = 0)');
  return { type: g.type, r0 };
}
