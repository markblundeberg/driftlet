// driftlet 2.0's kit: pieces that write plain definition data.
//
// CONTRACT
//
// Every function here returns plain data (JSON-able: no functions, no classes), for a definition or
// for a call's controls, or a number or array read from data or a result, and refuses a bad
// argument by throwing a KitError naming the fix. Nothing here solves or compiles, but check(r),
// which solves the result's device again, and describe(def), which compiles def (below). particles(r)
// returns a swarm (an object with methods, the one exception to plain data).
// - units: SI from the units people type (perCm3, um, nm, eV → J/mol, mV, uAperCm2, uFperCm2,
//   mSperCm2, molar, millimolar, cm2PerS, cm3PerS, cm6PerS) and back (toPerCm3, toUm, toNm, toEV,
//   toMolar, toCm2PerS); 1.x's members and more.
// - ohmic({ carriers = ['e-', 'h+'], V | I | R, phi = 'bulk' }) → a contact holding each carrier in
//   equilibrium with a metal at the terminal's V, the terminal its electrons (or the first carrier),
//   every offset 0 (e⁻ + h⁺ = 0 at the metal makes V_h = V_e exact), its φ law phi as given (compile
//   reads it: 'bulk', 'uncharged', or a plate, phi: { type: 'pinned', zeroCharge: 'neutral' } where
//   'bulk' can't hold an end: beside traps, or carriers leaving one out). The kit never picks the
//   plate itself: it is another boundary condition (it holds the field's charge under bias, where
//   'bulk' holds the end neutral), so compile refuses 'bulk' there and names this spelling. 1.x's
//   ohmic(V, species) is refused, naming the options object.
// - bath(c, { reference, V | I | R, offset, sealed, material }) → a contact holding the composition c (mol/m³
//   by species) at its level, read by reference: a species of c ('Cl-': that ion's own electrode), a
//   kit electrode (AgAgCl, SHE) or 'phi' (the bath's φ, where it is exact). Each species that moves in
//   the end region is in c (a trace, 1e-6 of the rest or so, for one the bath holds none of: a
//   reservoir holds it at ~0) or in sealed, held back by the bath (a wall to it). material: the
//   bath's own material, a solution outside the end region (an ion exchanger's), c then in it and
//   neutral alone, its levels set at the end through a Donnan step. compile translates it
//   (api-definition.js). 1.x's bath(c, reference, drive) is refused.
// - AgAgCl: AgCl + e⁻ = Ag + Cl⁻ at unit activities, Cl⁻'s level 1.13788 V above the wire's electrons
//   at 25 °C (−μ°(AgCl)/F). Reference readers use the device's T; agAgCl(T) gives the fixed μ.
//   SHE: 2H⁺ + 2e⁻ = H₂ at 1 bar, H⁺'s level at the wire's (μ°(H⁺) = μ°(H₂) = 0, the tables' convention), RHE the same
//   under the name it has at a solution's own pH (a bath's SHE off 1 M H⁺ warns, api-definition.js sheCaution). Each { equation,
//   fixed, ion, offset }: offset = V_ion − V_wire; equation and fixed (the solids' and the gas's μ) in
//   the device's grammar, so half(SHE.equation, SHE.fixed) is the same electrode as a half-reaction,
//   and either spreads into a zero charge's vs: { ...AgAgCl, at: { 'Cl-': 1000 } }. Read by ion and offset,
//   a spread whose equation or fixed no longer gives its offset is refused (definition.js electrodeDisagrees).
// - waveforms, plain { t, values, repeat? } (piecewise linear; a step two points at one time; repeat:
//   true repeats it with period t.at(−1) − t[0]), on the state's clock: pulse({ start, width,
//   amplitude, rise = 0, base = 0 }), square({ high, low, period, duty = 0.5 }), triangle({ from, to,
//   period }), ramp({ from, to, duration, start = 0 }), as 1.x's. The clock is absolute, so a
//   second advance handed the same pulse finds it in the past and a second ramp is a step to its end:
//   shift(wave, by) is the wave moved later by by (s), or started at a result's or state's time
//   (shift(pulse({ start: 1e-3, … }), r): 1 ms after r), the spelling for "from now"; refused where
//   the clock there would move a segment's length by more than 1e-3 of it (advance's bound on a by).
// - tabulate(f, { x0, x1, n = 201 }) → { x, values }: f at n evenly spaced x from x0 to x1, the
//   table a definition takes in place of a function (c0, a grade, a fixed-charge profile).
// - semiconductor(name, { T = 300, material }) (src/data.js: Green's silicon, Sze's Ge and GaAs,
//   stamped with the T its data are for); aqueous(names, { epsr, T = 298.15, material, D }) (1.x's
//   table: CRC D at infinite dilution, Wagman et al.'s μ°, c_ref 1 M; T moves D by water's viscosity,
//   ε by Malmberg and Maryott's fit and μ° by formation thermochemistry); metal(name, { material }) (a
//   conductor, its carrier e⁻, 1.x's resistivities at 293 K); IONS, METALS, H2O, WATER_EPSR. Each data
//   piece is { species: [{ name, z, cRef }], materials: { [material]: { epsr, T, species: { name: { D
//   (m²/s), mu0 (J/mol), cRef (mol/m³) } } } } } (a metal's material { conductor: { species, conductivity
//   } }), for a definition's library: aqueous(['K+', 'Cl-']).materials.water.species['K+'].D.
// - solarPhotonFlux(Eg) gives AM1.5G photons above a gap in eV (mol/(m²·s)); siliconSunlight(opts)
//   gives five AM1.5G beams for a silicon material's light; SILICON_SUNLIGHT_POWER gives their irradiance.
// - hodgkinHuxley({ T, g, leak, names, area }) → { gates, gating: { voltage: 'bath-to-bath' }, species }:
//   Hodgkin and Huxley's m, h, n (their α and β at 6.3 °C, rates × 3^((T − 279.45 K)/10)), linear
//   conductances Na⁺ 120 m³h, K⁺ 36 n⁴ and a leak 0.3 mS/cm² (g overrides, S/m²), their rates fitted
//   in the voltage between two baths (compile translates them for the face's layers once the face
//   names its inside: gating: { ...hh.gating, inside }). With area (m² of membrane per m³ of a port's
//   window, 1.x's), each G times area, per volume as a port's links are, and no gating (a port takes
//   none): { gates, species }. 1.x's inside/outside are refused, naming gating.inside.
// - half(equation, fixed?) → { equation } or { equation, fixed } (1.x's): electrons on exactly one
//   side, read by the device's own grammar (definition.js stoichiometry), fixed the μ (J/mol) of
//   participants that aren't species (a solid, the solvent; e⁻ refused: its level is the device's).
//   Spread into a face reaction with its kinetics, { ...half('Fe3+ + e- = Fe2+'), k0 }.
// - level(r, half | electrode, { standard = false }) → an array, per node of r, of the electron
//   voltage −μ̄_e/F at which the couple is in equilibrium with the local composition (its redox level):
//   Σ ν μ̄ = 0 solved for μ̄_e from r.mu and fixed; with standard, each species at its reference
//   concentration (μ° + zFφ, from r.Vstd; a neutral one's μ° from r.muStd). NaN where
//   a participant is absent; refused, naming it, where one is at no node (an insertion host's Li⁺:
//   the refusal writes out its own level in equilibrium with the rest, (μ_Li − μ̄_e⁻)/F, and its code),
//   or where none holds them all together. A kit electrode ({ ion, offset }: AgAgCl, SHE) reads r.V[ion] − offset.
//   r is a 2.0 result (its mu, V, Vstd); a participant's charge is its device's (the result knows its
//   device), or for a copy of a result read from it (V = μ̄/(zF)), refused if its μ̄ is 0 exactly at
//   every node (no charge shows: an equilibrium cell's ion at a wire at 0 V); the equation refused if
//   it isn't charge-balanced. 1.x took a solution. (level.js, shared with traces.)
// - ghkCurrent(z, inside, outside, V, T) → the GHK current at unit permeability (A/m² per m/s),
//   outward, V = φ_in − φ_out: zF(c_in B(−u) − c_out B(u)), u = zFV/RT, finite at any V (1.x's).
// - henderson, planck (junction.js): liquid-junction potentials from two compositions (1.x's).
// - vacuumLevel(def, { material, anchor, offset }) → V_vac − φ of a material (V): anchor a charged
//   species (its standard level μ°/(zF), less the offset: an electron affinity, an ionisation energy)
//   or 'phi' (−offset); vacuumDipole(def, left, right) → a face's dipole φ_R − φ_L that puts the two
//   vacuum levels together (Anderson's rule); vacuumZeroCharge(def, W, inside) → a zeroCharge (V −
//   φ_edge at zero charge) for a conductor of work function W against inside (Schottky–Mott). def is
//   a 2.0 definition, its library merged (api-definition.js mergeLibrary). 1.x's.
// - trap(piece, { density, tauN, tauP, n1 = n_i, charge = 'acceptor' | 'donor', name = 'X', material,
//   T = the material's }) → { library (the piece with the trap's two immobile states, D = 0, the
//   filled one's μ° an electron's μ at n₁ above the empty one's), bulkReactions (the two captures,
//   kf 1/(τN_t)), c0 (half full), trap: { name, material, empty, full, density, n1, ni } } (1.x's,
//   less c0For: a function, so t.c0For throws, naming trapC0); trapC0(t, { donors, acceptors }) →
//   c0 for a layer of that doping, the trap at its equilibrium filling there (n from neutrality with
//   np = n_i², its own charge left out): 1.x's c0For.
// - unitWarnings(def) (unit-warnings.js): 2.0 warnings for numbers that look like unit slips.
// - check(r, { refine, tol, order }) (check.js) → { ok, items, text }: is this answer right? Each
//   verdict on a second route: the species ledgers and the second law's book at a steady state, the
//   device regridded twice as fine with the state carried there, its species listed in reverse; a
//   transient's conserved amounts against the call's start. 1.x's check(dev, sol) is refused.
// - describe(def) (describe.js) → a readable summary of a definition (compiled first), with warnings.
// - traces(r, { species, standard, phi, energy, levels, labels, shifts, definition }) (traces.js) → a
//   level diagram's lines as plain data, each a copy of the result's own V, Vstd, φ or level(r, half)
//   (with energy: true, the energy-up band diagram of e⁻ and h⁺, E = −V); speciesRole(r | definition,
//   name) → { role, slot }, a charged species' colour; typeset(name, z) → 'SO₄²⁻'. A result's species
//   charges and region names come from its device (a copy of a result takes { definition }). The
//   drawing is src/plot.js (bandDiagram(r), levelChart(traces)).
// - polarization(r, { interface: 'A|B' } | { port, x }, V, { surface }) (polarization.js) → an
//   electrode's curves at levels V with the solution beside it held: each reaction's compiled law with
//   the metal's level moved, r's own rate to the bit at its level; the surface held or in equilibrium.
// - dissipation(r) (dissipation.js, its contract there) → where the power goes: the second law's book
//   (probe.js ledger, check()'s power item) split by mechanism (each species' transport, each reaction,
//   each face's transfer) and place, and along x (W/m³ per node, a face's part a sheet at its x), the
//   parts summing to the book's total; for an advance's state also what each store takes up (stored), and
//   the energies of the run so far (run).
// - particles(r, { species, dots, weight, cap, cells, random }) (particles.js) → a swarm of dots that
//   samples r's concentrations, fluxes and reactions' one-way rates; .step(dt), .update(r).
//   Both read the result's compiled device (they solve nothing), so a copy of a result is refused (a
//   result of driftlet/worker's device is a result, not a copy: its device compiled here, once).
// - live(def, { worker, onresult, budgetMs, promise }) (live.js) → a device for sliders: set(controls),
//   a warm solve from the last good state with no recompile (cold where that fails); edit(patch), the
//   last state carried; define(def); advance(opts), one frame from the last result. Each a promise of
//   { result, info }, the result the last good one; changes made while one runs are solved together.
//   With worker, the device runs in a Web Worker (src/worker.js, driftlet/worker).
// - statusLine(...results | infos | errors) (status-line.js) → the one line a page shows: why there is no answer, or what can't
//   be trusted in the one shown, '' for nothing; the author's fix goes to the console.
// - perovskiteCell({ V, light, bulkSRH }), PEROVSKITE_SCANS, hysteresis(trace, turn?, { terminal })
//   (perovskite.js, its contract there): IonMonger's default planar perovskite cell as a plain
//   definition, IonMonger's own J–V scans of it, and a loop's figures of merit read from a 2.0 trace
//   (each sweep named by its direction, the current out −current). 1.x's, the trace 2.0's.
// - build, layer, combine, alloy, recorder, injector, photogeneration, recombination: 1.x's, retired:
//   each throws its 2.0 form.
import { FARADAY, AVOGADRO, GAS_CONSTANT } from './constants.js';
import { aqueousIonMu0, H2O as WATER_MU25, silverChlorideAt, T25, T_MIN, T_MAX, waterMu0At } from './aqueous-data.js';
import { bernoulli } from './kernels/bernoulli.js';
import { equationTerms, levelOf } from './level.js';
import { ownerOf } from './api.js';
import { mergeLibrary } from './api-definition.js';
import { powr } from './pow.js';
import { semiconductor as semiconductorData } from './data.js';
import { HH_T, HH_GATES } from './hh.js';
import { KitError, need, isObj, num, options } from './kit-error.js';
export { SEMICONDUCTORS } from './data.js';
export { solarPhotonFlux, siliconSunlight, SILICON_SUNLIGHT_POWER } from './sunlight.js';
export { henderson, planck } from './junction.js';
export { unitWarnings } from './unit-warnings.js';
export { check } from './check.js';
export { describe } from './describe.js';
export { traces, speciesRole, typeset } from './traces.js';
export { particles } from './particles.js';
export { polarization } from './polarization.js';
export { dissipation } from './dissipation.js';
export { live } from './live.js';
export { statusLine } from './status-line.js';
export { perovskiteCell, PEROVSKITE_SCANS, hysteresis } from './perovskite.js';

export { KitError };

// The kit's types (src/types.js; `npm run types` emits them as declarations)
/** @typedef {import('./types.js').Definition} Definition */
/** @typedef {import('./types.js').LibraryPiece} LibraryPiece */
/** @typedef {import('./types.js').SpeciesDef} SpeciesDef */
/** @typedef {import('./types.js').MaterialDef} MaterialDef */
/** @typedef {import('./types.js').BathDef} BathDef */
/** @typedef {NonNullable<import('./types.js').ContactDef['phi']>} PhiLaw */
/** @typedef {import('./types.js').BulkReactionDef} BulkReactionDef */
/** @typedef {import('./types.js').GateRate} GateRate */
/** @typedef {import('./types.js').Waveform} Waveform */
/** @typedef {import('./types.js').Profile} Profile */
/** @typedef {import('./types.js').Warning} Warning */
/** @typedef {import('./types.js').State} State */
/** @typedef {import('./types.js').Result} Result */
/** @typedef {import('./types.js').Readouts} Readouts */
/** @typedef {import('./traces.js').Trace} LevelTrace */
/** @typedef {import('./check.js').CheckReport} CheckReport */
/** @typedef {import('./check.js').GridErrors} GridErrors */
/** @typedef {import('./particles.js').Swarm} Swarm */
/** @typedef {import('./polarization.js').Polarization} Polarization */
/** @typedef {import('./dissipation.js').Dissipation} Dissipation */
/** @typedef {import('./dissipation.js').DissipationPart} DissipationPart */
/** @typedef {import('./dissipation.js').DissipationRun} DissipationRun */
/** @typedef {import('./dissipation.js').EnergyStore} EnergyStore */
/** @typedef {import('./live.js').Live} Live */
/** @typedef {import('./live.js').LiveResult} LiveResult */
/** @typedef {import('./live.js').LiveInfo} LiveInfo */
/** @typedef {import('./live.js').LiveAnswer} LiveAnswer */
/**
 * A kit electrode: its equation (the solids' and the gas's μ in fixed, J/mol), the ion it exchanges,
 * and the ion's level above the wire's electrons (V): AgAgCl, SHE.
 * @typedef {{ readonly equation: string, readonly fixed: Readonly<Record<string, number>>, readonly ion: string, readonly offset: number }} Electrode
 */
/**
 * A half-reaction as half() writes it: electrons on one side, fixed participants at their μ (J/mol).
 * @typedef {{ equation: string, fixed?: Record<string, number> }} Half
 */
/**
 * What a material's vacuum level is anchored on: a charged species' standard level less offset (an
 * electron affinity, V), or 'phi' (−offset).
 * @typedef {{ material: string, anchor: string, offset: number }} VacuumSide
 */
/**
 * A drive written into a contact: V (held, or behind R) or I.
 * @typedef {{ V?: number, I?: number, R?: number }} Drive
 */

function drive(fn, { V, I, R }) {
  need(V === undefined || num(V), `${fn}: V must be a voltage (V); a waveform is a control of advance(), not part of the device`);
  need(I === undefined || num(I), `${fn}: I must be a current (A/m², into the device); a waveform is a control of advance(), not part of the device`);
  need(R === undefined || (num(R) && R > 0), `${fn}: R must be a series resistance > 0 (Ω·m²)`);
  need(V === undefined || I === undefined, `${fn}: give V (held, or behind R) or I (a held current), not both`);
  need(R === undefined || I === undefined, `${fn}: R is behind a voltage source (V and R); with a held current it changes nothing`);
  return { ...(V !== undefined && { V }), ...(I !== undefined && { I }), ...(R !== undefined && { R }) };
}

// (src/data.js's, its refusals a KitError as the rest of the kit's, not a RangeError)
/**
 * A semiconductor's library piece (Green's silicon, Sze's Ge and GaAs) at T (K, 150 to 500; 300 by
 * default), stamped with the T its data are for: e⁻ and h⁺ and the material (named name, or material).
 * @overload
 * @param {'Si' | 'Ge' | 'GaAs'} name
 * @param {{ T?: number, material?: string }} [opts]
 * @returns {{ species: SpeciesDef[], materials: Record<string, { epsr: number, T: number, data: { semiconductor: string },
 *   species: Record<string, { D: number, mu0: number, cRef: number, band: string }> }> }}
 */
/** @param {...any} args */
export function semiconductor(...args) {
  try {
    return semiconductorData(...args);
  } catch (error) {
    if (error instanceof RangeError) throw new KitError(error.message);
    throw error;
  }
}

/** SI from the units people type, and back: units.perCm3(1e17) is mol/m³, units.toPerCm3(c) cm⁻³. */
export const units = Object.freeze(/** @satisfies {Record<string, (x: number) => number>} */ ({
  molar: (x) => x * 1e3, millimolar: (x) => x, perCm3: (x) => (x * 1e6) / AVOGADRO, perM3: (x) => x / AVOGADRO,
  eV: (x) => x * FARADAY, toEV: (x) => x / FARADAY, nm: (x) => x * 1e-9, um: (x) => x * 1e-6, mm: (x) => x * 1e-3,
  mV: (x) => x * 1e-3, uAperCm2: (x) => x * 1e-2, mAperCm2: (x) => x * 10, uFperCm2: (x) => x * 1e-2, mSperCm2: (x) => x * 10,
  cm2PerS: (x) => x * 1e-4, cm3PerS: (x) => x * 1e-6 * AVOGADRO, cm6PerS: (x) => x * 1e-12 * AVOGADRO * AVOGADRO,
  toMolar: (x) => x * 1e-3, toPerCm3: (x) => (x * AVOGADRO) / 1e6, toNm: (x) => x * 1e9, toUm: (x) => x * 1e6, toCm2PerS: (x) => x * 1e4,
}));

/**
 * A contact holding each carrier in equilibrium with a metal at the terminal's V (every offset 0),
 * its terminal the electrons (or the first carrier), its φ law phi ('bulk' by default). Beside ε > 0 a
 * 'bulk' end holds every charged species there that can move or react: with traps beside it (or
 * carriers leaving one out that a recombination there ties to the other), give it a plate at the
 * neutral end's alignment, ohmic({ V, phi: { type: 'pinned', zeroCharge: 'neutral' } }), which gives
 * 'bulk''s answers where 'bulk' is admitted; or phi: 'uncharged' where the material continues past
 * the contact. compile reads phi as a contact's, and refuses one it doesn't take by name.
 * @overload
 * @param {{ carriers?: string[], phi?: PhiLaw } & Drive} [opts] carriers ['e-', 'h+'] by default
 * @returns {Drive & { terminal: string, phi: PhiLaw, species: Record<string, { type: 'equilibrium', offset: number }> }}
 */
/** @param {any} [opts] */
export function ohmic(opts = {}) {
  need(arguments.length <= 1 && isObj(opts), "ohmic takes an options object in 2.0: ohmic({ carriers: ['e-'], V }) (1.x's ohmic(V, species) was positional)");
  options('ohmic', opts, ['carriers', 'V', 'I', 'R', 'phi']);
  const { carriers = ['e-', 'h+'], phi = 'bulk' } = opts;
  need(Array.isArray(carriers) && carriers.length > 0 && carriers.every((s) => typeof s === 'string'), "ohmic: carriers is a list of species names, e.g. ['e-', 'h+'] or ['e-'] (a metal's electrons)");
  need(typeof phi === 'string' || isObj(phi), "ohmic: phi is the contact's φ law: 'bulk' (the default), 'uncharged', or a plate, { type: 'pinned', zeroCharge: 'neutral' } (at the neutral end's alignment) or { type: 'pinned', zeroCharge } (a number, V)");
  return { ...drive('ohmic', opts), terminal: carriers.includes('e-') ? 'e-' : carriers[0], phi: isObj(phi) ? { ...phi } : phi, species: Object.fromEntries(carriers.map((s) => [s, { type: 'equilibrium', offset: 0 }])) };
}

/**
 * A contact holding the composition c (mol/m³ by species) at its level, read by reference: a
 * species of c ('Cl-'), a kit electrode (AgAgCl, SHE), or 'phi' (the bath's φ, where it is exact).
 * Each species that moves in the end region is in c or in sealed.
 * @overload
 * @param {Record<string, number>} c
 * @param {{ reference: string | Electrode, offset?: number, sealed?: string[], material?: string } & Drive} opts
 * @returns {Drive & { bath: BathDef }}
 */
/** @param {any} c @param {any} [opts] */
export function bath(c, opts) {
  need(arguments.length <= 2 && isObj(c) && (opts === undefined || isObj(opts)), "bath takes an options object in 2.0: bath(c, { reference, V }) (1.x's bath(c, reference, drive) was positional)");
  options('bath', opts, ['reference', 'V', 'I', 'R', 'offset', 'sealed', 'material']);
  const { reference, offset, sealed, material } = opts ?? {};
  need(material === undefined || typeof material === 'string', "bath: material names the bath's own material, a solution outside the end region (its levels set there through a Donnan step), e.g. material: 'water'");
  need(reference !== undefined, "bath: give its reference, bath(c, { reference, V }): a species of the bath ('Cl-'), a kit electrode (AgAgCl, SHE), or 'phi' (the bath's φ: exact only between ideal solutions of one material)");
  for (const [k, v] of Object.entries(c)) need(num(v) && v > 0, `bath: c.${k} must be a concentration > 0 (mol/m³), got ${v}: a bath holds each species it lists at its level, so one it holds none of is a trace (1e-6 of the rest or so, with its counter-ions' share: it stands for none)${v === 0 ? `, or, where the bath holds it back, sealed: ['${k}']` : ''}`);
  need(sealed === undefined || (Array.isArray(sealed) && sealed.every((n) => typeof n === 'string' && c[n] === undefined)), "bath: sealed is a list of the species the bath holds back (a wall to them), none of them in c, e.g. sealed: ['K+']");
  return { bath: { c: { ...c }, reference: isObj(reference) ? { ...reference } : reference, ...(offset !== undefined && { offset }), ...(sealed !== undefined && { sealed: [...sealed] }), ...(material !== undefined && { material }) }, ...drive('bath', opts ?? {}) };
}

/** AgCl + e⁻ = Ag + Cl⁻, nominally at 25 °C. Reference readers use the device's T. @type {Electrode} */
export const AgAgCl = silverChlorideAt(T25);
/**
 * Ag/AgCl with fixed participants and offset evaluated at T (K, from 273.15 to 323.15).
 * @param {number} T
 * @returns {Electrode}
 */
export function agAgCl(T) {
  requireAqueousT('agAgCl', T);
  return silverChlorideAt(T);
}
/**
 * 2H⁺ + 2e⁻ = H₂ at 1 bar, H⁺'s level at the wire's. level(r, SHE, { standard: true }) is the standard electrode's; dipped in
 * a solution (a bath's reference, level(r, SHE)) it sits at that solution's own pH, as RHE does. @type {Electrode}
 */
export const SHE = Object.freeze({ equation: '2 H+ + 2 e- = H2', fixed: Object.freeze({ H2: 0 }), ion: 'H+', offset: 0 });
/** The reversible hydrogen electrode: hydrogen at 1 bar in the solution's own pH. @type {Electrode & { readonly name: 'RHE' }} */
export const RHE = Object.freeze({ ...SHE, name: 'RHE' });

/**
 * A pulse on the state's clock: base, rising over rise to base + amplitude at start, held for width.
 * @param {{ start?: number, width: number, amplitude: number, rise?: number, base?: number }} opts
 * @returns {{ t: number[], values: number[] }}
 */
export function pulse(opts) {
  options('pulse', opts, ['start', 'width', 'amplitude', 'rise', 'base']);
  const { start = 0, width, amplitude, rise = 0, base = 0 } = opts ?? {};
  need(num(width) && width > 0, `pulse: width must be > 0 (s), got ${width}`);
  need(num(amplitude), `pulse: amplitude must be a finite number (V or A/m²), got ${amplitude}`);
  need(num(start) && start >= 0, `pulse: start must be ≥ 0 (s), got ${start}`);
  need(num(rise) && rise >= 0 && rise <= width, `pulse: rise must be between 0 and the width (s), got ${rise}`);
  need(num(base), `pulse: base must be a finite number, got ${base}`);
  const top = base + amplitude;
  return { t: [start, start + rise, start + width, start + width + rise], values: [base, top, top, base] };
}
/**
 * A square wave from t = 0: high for duty·period, then low, repeating.
 * @param {{ high: number, low: number, period: number, duty?: number }} opts
 * @returns {{ t: number[], values: number[], repeat: true }}
 */
export function square(opts) {
  options('square', opts, ['high', 'low', 'period', 'duty']);
  const { high, low, period, duty = 0.5 } = opts ?? {};
  need(num(high) && num(low), `square: high and low must be finite numbers, got ${high} and ${low}`);
  need(num(period) && period > 0, `square: period must be > 0 (s), got ${period}`);
  need(num(duty) && duty > 0 && duty < 1, `square: duty must be between 0 and 1, got ${duty}`);
  const on = duty * period;
  return { t: [0, on, on, period], values: [high, high, low, low], repeat: true };
}
/**
 * A triangle wave from t = 0: from → to over half a period and back, repeating (a CV's sweep).
 * @param {{ from: number, to: number, period: number }} opts
 * @returns {{ t: number[], values: number[], repeat: true }}
 */
export function triangle(opts) {
  options('triangle', opts, ['from', 'to', 'period']);
  const { from, to, period } = opts ?? {};
  need(num(from) && num(to), `triangle: from and to must be finite numbers, got ${from} and ${to}`);
  need(num(period) && period > 0, `triangle: period must be > 0 (s), got ${period}`);
  return { t: [0, period / 2, period], values: [from, to, from], repeat: true };
}
/**
 * A ramp from → to over duration, starting at start, then held.
 * @param {{ from: number, to: number, duration: number, start?: number }} opts
 * @returns {{ t: number[], values: number[] }}
 */
export function ramp(opts) {
  options('ramp', opts, ['from', 'to', 'duration', 'start']);
  const { from, to, duration, start = 0 } = opts ?? {};
  need(num(from) && num(to), `ramp: from and to must be finite numbers, got ${from} and ${to}`);
  need(num(duration) && duration > 0, `ramp: duration must be > 0 (s), got ${duration}`);
  need(num(start) && start >= 0, `ramp: start must be ≥ 0 (s), got ${start}`);
  return { t: [start, start + duration], values: [from, to] };
}

/**
 * The waveform moved later by by (s), or started at a result's or a state's time ("from now").
 * @template {Waveform} W
 * @overload
 * @param {W} wave
 * @param {number | State | Result} by
 * @returns {W}
 */
/** @param {any} wave @param {any} by */
export function shift(wave, by) {
  need(arguments.length === 2 && isObj(wave) && Array.isArray(wave.t) && Array.isArray(wave.values), 'shift(wave, by): wave is a waveform, { t, values, repeat? } (the kit\'s pulse, ramp, square, triangle)');
  // (a result's clock, or a state's: a solve's state carries none, its advance starting at 0)
  const t0 = num(by) ? by : isObj(by) && (num(by.time) || (by.time === undefined && (by.u !== undefined || by.kind !== undefined))) ? by.time ?? 0 : NaN;
  need(num(t0), `shift(wave, by): by is a time (s) or a result to start from (shift(wave, r) starts the wave at r.time), got ${typeof by === 'object' ? 'an object with no time' : by}`);
  const t = wave.t.map((tk) => tk + t0);
  // (late on the clock a short segment rounds away: a 10 ns ramp at t = 1e9 s, where the clock's resolution
  // is 1.2e-7 s, would become a step, silently. Refused past advance's own bound on a by, 1e-3 of the
  // segment's length)
  for (let k = 0; k + 1 < t.length; k++) {
    const was = wave.t[k + 1] - wave.t[k], is = t[k + 1] - t[k];
    need(!(was > 0) || Math.abs(is - was) <= 1e-3 * was, `shift: at ${t0} s the wave's segment from ${wave.t[k]} to ${wave.t[k + 1]} s (${was} s long) rounds to ${is} s on the clock (its resolution there ${resolution(t[k])} s)${is === 0 ? ', a step where the wave ramps' : ''}: run the transient on a local clock near zero (a state from a solve starts at 0) and keep the absolute time yourself, or lengthen the segment`);
  }
  return { ...wave, t, values: [...wave.values] };
}
// the distance to the next binary64 time above |t| (as advance.js's clockResolution, for a message)
function resolution(time) {
  if (time === 0) return Number.MIN_VALUE;
  const bits = new DataView(new ArrayBuffer(8));
  bits.setFloat64(0, Math.abs(time));
  bits.setBigUint64(0, bits.getBigUint64(0) + 1n);
  return bits.getFloat64(0) - Math.abs(time);
}

/**
 * f at n evenly spaced x from x0 to x1 (m, device x): the table a definition takes in place of a
 * function.
 * @param {(x: number) => number} f
 * @param {{ x0: number, x1: number, n?: number }} opts n 201 by default
 * @returns {Profile}
 */
export function tabulate(f, opts) {
  need(typeof f === 'function', 'tabulate(f, { x0, x1, n }): f is a function of x (m, device x)');
  options('tabulate', opts, ['x0', 'x1', 'n']);
  const { x0, x1, n = 201 } = opts ?? {};
  need(num(x0) && num(x1) && x1 > x0, `tabulate: x0 < x1 (m, device x), got ${x0} and ${x1}`);
  need(Number.isInteger(n) && n >= 2, `tabulate: n is the number of points, an integer ≥ 2, got ${n}`);
  const x = [], values = [];
  for (let k = 0; k < n; k++) {
    const xk = k === n - 1 ? x1 : x0 + ((x1 - x0) * k) / (n - 1), v = f(xk);
    need(num(v), `tabulate: f(${xk}) is ${v}, not a finite number`);
    x.push(xk);
    values.push(v);
  }
  return { x, values };
}

// --- data: aqueous ions and metals, 1.x's table (src/data.js, every entry's source there and in docs/data.md)
const freeze = (table) => Object.freeze(Object.fromEntries(Object.entries(table).map(([k, v]) => [k, Object.freeze(v)])));
/** Aqueous ions at 25 °C: z, D (m²/s, infinite dilution, CRC), μ° (J/mol, Wagman et al.). @type {Readonly<Record<string, Readonly<{ z: number, D: number, mu0: number }>>>} */
export const IONS = freeze({
  'H+': { z: 1, D: 9.311e-9, mu0: 0 }, 'Li+': { z: 1, D: 1.029e-9, mu0: -293.31e3 }, 'Na+': { z: 1, D: 1.334e-9, mu0: -261.905e3 },
  'K+': { z: 1, D: 1.957e-9, mu0: -283.27e3 }, 'Ag+': { z: 1, D: 1.648e-9, mu0: 77.107e3 }, 'Cu2+': { z: 2, D: 0.714e-9, mu0: 65.49e3 },
  'Zn2+': { z: 2, D: 0.703e-9, mu0: -147.06e3 }, 'Fe2+': { z: 2, D: 0.719e-9, mu0: -78.9e3 }, 'Fe3+': { z: 3, D: 0.604e-9, mu0: -4.7e3 },
  'OH-': { z: -1, D: 5.273e-9, mu0: -157.244e3 }, 'Cl-': { z: -1, D: 2.032e-9, mu0: -131.228e3 }, 'NO3-': { z: -1, D: 1.902e-9, mu0: -111.25e3 },
  'SO42-': { z: -2, D: 1.065e-9, mu0: -744.53e3 }, 'ClO4-': { z: -1, D: 1.792e-9, mu0: -8.52e3 },
});
/** Liquid water's μ° at 25 °C (J/mol). */
export const H2O = WATER_MU25;
/**
 * Liquid water's μ° (J/mol) for a fixed participant at T (K, from 273.15 to 323.15).
 * @param {number} T
 * @returns {number}
 */
export function waterMu0(T) {
  requireAqueousT('waterMu0', T);
  return waterMu0At(T);
}
export const WATER_EPSR = 78.3;
/** Metals' resistivities (µΩ·cm, 293 K) and conductivities (S/m). @type {Readonly<Record<string, Readonly<{ rho: number, conductivity: number }>>>} */
export const METALS = freeze(Object.fromEntries(Object.entries({ Ag: 1.587, Cu: 1.678, Au: 2.214, Al: 2.65, Zn: 5.9, Li: 9.28, Pt: 10.5 }).map(([name, rho]) => [name, { rho, conductivity: 1e8 / rho }])));
const HOPPING = ['H+', 'OH-'];
function requireAqueousT(fn, T) {
  need(num(T) && T >= T_MIN && T <= T_MAX, `${fn}: T is ${T}; its data move with temperature from ${T_MIN} to ${T_MAX} K (0 to 50 °C), and T is in K (37 °C is 310.15)`);
}
// (water's viscosity, Korson, Drost-Hansen and Millero 1969 eq. 5; its ε, Malmberg and Maryott 1956: 1.x's)
const waterViscosity = (T) => { const t = T - 273.15; return 1.002e-3 * Math.exp(Math.LN10 * ((1.1709 * (20 - t) - 0.001827 * (t - 20) * (t - 20)) / (t + 89.93))); };
const waterEpsr = (T) => { const t = T - 273.15; return 87.74 - 0.40008 * t + 9.398e-4 * t * t - 1.41e-6 * t * t * t; };

/**
 * Aqueous ions' library piece at T (K, 273.15 to 323.15; 298.15 by default): species (cRef 1 M) and
 * the water material (epsr 78.3 at 25 °C; 0 for a strictly neutral electrolyte).
 * @param {string[]} names
 * @param {{ epsr?: number, material?: string, T?: number, D?: Record<string, number> }} [opts]
 * @returns {{ species: SpeciesDef[], materials: Record<string, { epsr: number, species: Record<string, { D: number, mu0: number }>, T: number, mu0T: number }> }}
 */
export function aqueous(names, opts) {
  options('aqueous', opts, ['epsr', 'material', 'T', 'D']);
  const { epsr, material = 'water', T = T25, D = {} } = opts ?? {};
  need(Array.isArray(names) && names.length > 0, "aqueous: give a list of ions, e.g. aqueous(['Na+', 'Cl-'])");
  requireAqueousT('aqueous', T);
  need(isObj(D), "aqueous: D maps ion names to diffusivities at T, m²/s, e.g. { 'H+': 1.1e-8 }");
  for (const [name, d] of Object.entries(D)) {
    need(names.includes(name), `aqueous: D.${name}: not one of the ions asked for (${names.join(', ')})`);
    need(num(d) && d >= 0, `aqueous: D.${name} is ${d}; give a diffusivity in m²/s`);
  }
  need(epsr === undefined || (num(epsr) && epsr >= 0), `aqueous: epsr is ${epsr}; give a relative permittivity ≥ 0 (0: strictly neutral, its double layers a face's diffuse: { epsr })`);
  const moved = Math.abs(T - T25) > 0.01, scale = (T / T25) * (waterViscosity(T25) / waterViscosity(T));
  const species = [], entries = {};
  for (const name of names) {
    const ion = IONS[name];
    need(ion, `aqueous: no data for '${name}' (the library has ${Object.keys(IONS).join(', ')})`);
    need(!(moved && HOPPING.includes(name) && D[name] === undefined), `aqueous: ${name} at ${T} K: it moves by proton hopping, which water's viscosity doesn't scale, so give its D at T (D: { '${name}': … }, m²/s; ${ion.D} is 25 °C's)`);
    species.push({ name, z: ion.z, cRef: 1000 });
    entries[name] = { D: D[name] ?? (moved ? ion.D * scale : ion.D), mu0: aqueousIonMu0(name, T, ion.mu0) };
  }
  const eps = epsr ?? (moved ? (WATER_EPSR * waterEpsr(T)) / waterEpsr(T25) : WATER_EPSR);
  return { species, materials: { [material]: { epsr: eps, species: entries, T, mu0T: T } } };
}

/**
 * A metal's library piece: a conductor carrying e⁻ at its conductivity.
 * @param {string} name one of METALS
 * @param {{ material?: string }} [opts]
 * @returns {{ species: SpeciesDef[], materials: Record<string, { conductor: { species: string, conductivity: number } }> }}
 */
export function metal(name, opts) {
  options('metal', opts, ['material']);
  const { material = name } = opts ?? {};
  const m = METALS[name];
  need(m, `metal: no data for '${name}' (the library has ${Object.keys(METALS).join(', ')})`);
  return { species: [{ name: 'e-', z: -1 }], materials: { [material]: { conductor: { species: 'e-', conductivity: m.conductivity } } } };
}

// --- Hodgkin and Huxley's squid axon (J. Physiol. 117, 500, 1952), at their 6.3 °C, voltages in V
/**
 * Hodgkin and Huxley's squid axon membrane at T (K): its m, h, n gates, its conductances, and the
 * voltage their rates were fitted in; spread into a face with its inside named
 * (gating: { ...hh.gating, inside }).
 * @overload
 * @param {{ T: number, g?: { Na?: number, K?: number, leak?: number }, leak?: string, names?: { Na?: string, K?: string }, area?: undefined }} opts
 * @returns {{ gates: Record<string, { alpha: GateRate, beta: GateRate }>, gating: { voltage: 'bath-to-bath' },
 *   species: Record<string, { type: 'conductance', G: number, gates?: Record<string, number> }> }}
 */
/**
 * The same membrane for a port (area: m² of membrane per m³ of its window, each conductance times it),
 * spread into the port: { region, V, area, capacitance, bath, ...hodgkinHuxley({ T, area }) }. A port's
 * gates read its own V, so no gating.
 * @overload
 * @param {{ T: number, g?: { Na?: number, K?: number, leak?: number }, leak?: string, names?: { Na?: string, K?: string }, area: number }} opts
 * @returns {{ gates: Record<string, { alpha: GateRate, beta: GateRate }>,
 *   species: Record<string, { type: 'conductance', G: number, gates?: Record<string, number> }> }}
 */
/** @param {any} opts */
export function hodgkinHuxley(opts) {
  need(isObj(opts), 'hodgkinHuxley({ T }): T is the device\'s temperature in K (their rates are for 279.45 K, 6.3 °C, and move by Q₁₀ = 3)');
  need(opts.inside === undefined && opts.outside === undefined, "hodgkinHuxley no longer takes the baths: name the face's inside (gating: { ...hh.gating, inside: 'in' }) and compile translates the rates for its layers");
  options('hodgkinHuxley', opts, ['T', 'g', 'leak', 'names', 'area']);
  const { T, g = {}, leak = 'Cl-', names = {}, area } = opts;
  // (1.x's area: a port's links are per volume, so G·area, m² of membrane per m³ of the window, multiplied
  // here rather than by hand)
  need(area === undefined || (num(area) && area > 0), `hodgkinHuxley: area is the membrane per volume of a port's window (m²/m³; 2/a for an axon of radius a), got ${area}`);
  need(num(T) && T > 0, `hodgkinHuxley: T must be the device's temperature in K (their own experiments were at 279.45 K, 6.3 °C), got ${T}`);
  options('hodgkinHuxley: g', g, ['Na', 'K', 'leak']);
  options('hodgkinHuxley: names', names, ['Na', 'K']);
  const G = { Na: 1200, K: 360, leak: 3, ...g };
  for (const [k, v] of Object.entries(G)) need(num(v) && v > 0, `hodgkinHuxley: g.${k} must be a conductance > 0 (S/m²), got ${v}`);
  const Na = names.Na ?? 'Na+', K = names.K ?? 'K+';
  need(Na !== K && leak !== Na && leak !== K, 'hodgkinHuxley: the Na, K and leak channels each need their own ion (one link per species on a face)');
  const q10 = powr(3, (T - HH_T) / 10);
  const scaled = (r) => ({ ...r, rate: r.rate * q10 });
  const per = area ?? 1;
  return {
    gates: Object.fromEntries(Object.entries(HH_GATES).map(([k, x]) => [k, { alpha: scaled(x.alpha), beta: scaled(x.beta) }])),
    // (a face's gating; a port's gates read its own V, and a port takes no gating, so with area none,
    // and the three spread into a port: { region, V, area, capacitance, bath, ...hodgkinHuxley({ T, area }) })
    ...(area === undefined && { gating: { voltage: 'bath-to-bath' } }),
    species: {
      [Na]: { type: 'conductance', G: G.Na * per, gates: { m: 3, h: 1 } },
      [K]: { type: 'conductance', G: G.K * per, gates: { n: 4 } },
      [leak]: { type: 'conductance', G: G.leak * per },
    },
  };
}

// --- 1.x's, retired: a missing export can't carry a message, so each is a stub that throws
const PLAIN = "a plain definition in 2.0: library: [semiconductor('Si'), …], regions: [{ name, material, length }], interfaces: { 'A|B': … }, contacts: { left: ohmic({ V: 0 }), right: … }";
/** @param {string} name @param {string} message @returns {(...args: unknown[]) => never} */
const retired = (name, message) => { const f = () => { throw new KitError(message); }; Object.defineProperty(f, 'name', { value: name }); return f; };
/** @deprecated build() became a plain definition in 2.0; it throws its 2.0 form */
export const build = retired('build', `build() became ${PLAIN}`);
/** @deprecated layer() became a region of a plain definition; it throws its 2.0 form */
export const layer = retired('layer', `layer() became a region of ${PLAIN}`);
/** @deprecated combine() became the definition's library: [pieces], merged by name; it throws its 2.0 form */
export const combine = retired('combine', `combine() became the definition's library: [pieces], merged by name (${PLAIN})`);
/** @deprecated alloy() became a graded region (grade: { species, epsr }, each a profile: tabulate()); it throws its 2.0 form */
export const alloy = retired('alloy', "alloy() became a graded region: regions: [{ name, material, length, grade: { species: { 'e-': { mu0, cRef, D } }, epsr } }] (each a profile { x, values }: kit tabulate())");
/** @deprecated recorder became advance's record option: dev.advance({ from, by, record: { every: dt } }) → result.trace; it throws its 2.0 form */
export const recorder = retired('recorder', "recorder became advance's record option: dev.advance({ from, by, record: { every: dt } }) → result.trace");
/** @deprecated injector() became a port: ports: { name: { region, window, terminal, species, I } }; it throws its 2.0 form */
export const injector = retired('injector', "injector() became a port: ports: { name: { region, window: [x0, x1], terminal, species: { name: { type: 'conductance', G } }, I } }");
/** @deprecated photogeneration() became light: light: { sun: { material, flux, alpha } }; it throws its 2.0 form */
export const photogeneration = retired('photogeneration', "photogeneration() became light: light: { sun: { material, flux, alpha } } (a source keyed by name)");
/** @deprecated recombination() became bulkReactions: [{ equation: 'e- + h+ = 0', kf | srh | auger }]; it throws its 2.0 form */
export const recombination = retired('recombination', "recombination() became bulkReactions: [{ equation: 'e- + h+ = 0', kf | srh | auger }]");

// --- half-reactions and their levels (1.x's src/equation.js half() and level(), taking a result:
// level.js)
/**
 * A half-reaction, electrons on exactly one side: spread into a face reaction with its kinetics,
 * or read as a level by level(r, half).
 * @overload
 * @param {string} equation
 * @param {Record<string, number>} [fixed] the μ (J/mol) of participants that aren't species
 * @returns {Half}
 */
/** @param {any} equation @param {any} [fixed] */
export function half(equation, fixed) {
  need(arguments.length <= 2, 'half(equation, fixed): fixed maps each participant that is not a species to its μ (J/mol)');
  const terms = equationTerms('half', equation);
  need(terms.filter((t) => t.name === 'e-').length === 1, `half: ${JSON.stringify(equation)} needs electrons, 'e-', on exactly one side`);
  const twice = terms.find((t, k) => terms.findIndex((u) => u.name === t.name) !== k);
  need(!twice, `half: '${twice?.name}' is on both sides of ${JSON.stringify(equation)}: give the net reaction`);
  need(fixed === undefined || isObj(fixed), 'half: fixed must map participants to their μ (J/mol), e.g. { \'Ag(s)\': 0 }');
  for (const [name, mu] of Object.entries(fixed ?? {})) {
    need(name !== 'e-', "half: fixed.e-: 'e-' is a species of the device, whose level is its own, so a μ for it here would be ignored; fixed is for participants that aren't species (a solid, the solvent, a gas at a set pressure)");
    need(terms.some((t) => t.name === name), `half: fixed.${name} isn't in ${JSON.stringify(equation)}`);
    need(num(mu), `half: fixed.${name} must be a finite μ (J/mol), got ${mu}`);
  }
  return fixed === undefined ? { equation } : { equation, fixed: { ...fixed } };
}

// A result's charges from its device, where it knows it (api.js ownerOf): a species at μ̄ = 0 exactly
// (an equilibrium cell's ion at a wire at 0 V) shows no charge on the result itself
const zCache = new WeakMap();
function deviceCharges(device) {
  if (!device) return undefined;
  let z = zCache.get(device);
  if (!z) zCache.set(device, (z = new Map(device.definition.species.map((sp) => [sp.name, sp.z]))));
  return (name) => z.get(name);
}
/**
 * The electron voltage −μ̄_e/F per node at which a couple is in equilibrium with the local
 * composition (its redox level); with standard, each species at its reference concentration. NaN
 * where a participant is absent.
 * @param {Pick<Readouts, 'x' | 'mu' | 'V' | 'Vstd'> & Partial<Pick<Readouts, 'muStd'>>} r a result (or a copy of one; a neutral's standard level reads its muStd)
 * @param {Half | Electrode} reaction
 * @param {{ standard?: boolean }} [opts]
 * @returns {number[]}
 */
export function level(r, reaction, opts) {
  options('level', opts, ['standard']);
  const { standard = false } = opts ?? {};
  need(typeof standard === 'boolean', `level: standard is true (every species at its reference concentration: the standard level) or false, got ${standard}`);
  const device = isObj(r) ? ownerOf(r)?.device : undefined;
  return levelOf(r, reaction, standard, deviceCharges(device), device?.definition.T);
}

// --- the Goldman–Hodgkin–Katz current of an ion at unit permeability (1.x's src/channels.js)
/**
 * The Goldman–Hodgkin–Katz current at unit permeability (A/m² per m/s), outward, V = φ_in − φ_out.
 * @overload
 * @param {number} z
 * @param {number} inside mol/m³
 * @param {number} outside mol/m³
 * @param {number} V
 * @param {number} T K
 * @returns {number}
 */
/** @param {any} z @param {any} inside @param {any} outside @param {any} V @param {any} T */
export function ghkCurrent(z, inside, outside, V, T) {
  need(arguments.length === 5, 'ghkCurrent(z, inside, outside, V, T): the ion\'s charge, its concentrations inside and outside (mol/m³), V = φ_in − φ_out (V) and T (K)');
  need(Number.isInteger(z), `ghkCurrent: z is the ion's charge, an integer, got ${z}`);
  need(num(inside) && inside >= 0 && num(outside) && outside >= 0, `ghkCurrent: inside and outside are concentrations ≥ 0 (mol/m³), got ${inside} and ${outside}`);
  need(num(V), `ghkCurrent: V is φ_in − φ_out (V), got ${V}`);
  need(num(T) && T > 0, `ghkCurrent: T is the temperature (K), got ${T}`);
  // zF u (c_in − c_out e^−u)/(1 − e^−u) = zF (c_in B(−u) − c_out B(u)), B(x) = x/(eˣ − 1): finite
  // at any u (the plain form was ∞/∞ past u = −710)
  const u = (z * V * FARADAY) / (GAS_CONSTANT * T);
  return z * FARADAY * (inside * bernoulli(-u) - outside * bernoulli(u));
}

// --- vacuum-level estimates of an alignment (1.x's src/kit.js), on a 2.0 definition's merged library
function libraryOf(def, fn) {
  need(isObj(def), `${fn}: give the definition first (its library, species and materials are read)`);
  try {
    return mergeLibrary(def);
  } catch (error) {
    if (error?.name === 'DefinitionError') throw new KitError(`${fn}: ${error.message}`);
    throw error;
  }
}
function vacuumOf(def, side, path) {
  need(isObj(side), `${path} must be { material, anchor, offset }`);
  options(path, side, ['material', 'anchor', 'offset']);
  const mat = def.materials?.[side.material];
  need(isObj(mat), `${path}.material: unknown material ${JSON.stringify(side.material)}${def.materials ? ` (the definition has ${Object.keys(def.materials).map((m) => `'${m}'`).join(', ')})` : ''}`);
  need(mat.conductor === undefined, `${path}.material: '${side.material}' is a conductor, with no φ; use vacuumZeroCharge with its work function`);
  need(num(side.offset), `${path}.offset must be a finite number (V), got ${side.offset}`);
  if (side.anchor === 'phi') return -side.offset;
  const sp = (def.species ?? []).find((s) => s.name === side.anchor);
  need(sp, `${path}.anchor must be 'phi' or a charged species of the device, got ${JSON.stringify(side.anchor)}${typeof side.anchor === 'string' ? ` (to anchor on it, list it in the library: aqueous([..., '${side.anchor}']), say)` : ''}`);
  need(sp.z !== 0, `${path}.anchor: '${side.anchor}' is neutral, so it has no level in volts`);
  const entry = mat.species?.[side.anchor];
  need(isObj(entry), `${path}.anchor: '${side.anchor}' is absent from '${side.material}' (to anchor on it, give the material that species)`);
  need(num(entry.mu0), `${path}.anchor: '${side.anchor}' in '${side.material}' has no mu0`);
  return entry.mu0 / (sp.z * FARADAY) - side.offset;
}
/**
 * A material's vacuum level less φ (V), from an anchor.
 * @param {Pick<Definition, 'library' | 'species' | 'materials'>} def
 * @param {VacuumSide} side
 * @returns {number}
 */
export function vacuumLevel(def, side) {
  return vacuumOf(libraryOf(def, 'vacuumLevel'), side, 'vacuumLevel: side');
}
/**
 * A face's dipole φ_R − φ_L (V) that puts the two vacuum levels together (Anderson's rule).
 * @param {Pick<Definition, 'library' | 'species' | 'materials'>} def
 * @param {VacuumSide} left
 * @param {VacuumSide} right
 * @returns {number}
 */
export function vacuumDipole(def, left, right) {
  const lib = libraryOf(def, 'vacuumDipole');
  const d = vacuumOf(lib, left, 'vacuumDipole: left') - vacuumOf(lib, right, 'vacuumDipole: right');
  // (the sides swapped give the dipole's negative, silently: where the definition's regions have the two
  // materials as a face in the other order only, refused, naming that face)
  if (Array.isArray(def?.regions) && left.material !== right.material) {
    const pairs = def.regions.slice(1).map((r, k) => [def.regions[k], r]).filter(([a, b]) => isObj(a) && isObj(b));
    const as = (a, b) => pairs.some(([p, q]) => p.material === a && q.material === b);
    const face = pairs.find(([p, q]) => p.material === right.material && q.material === left.material);
    need(as(left.material, right.material) || !face, `vacuumDipole: left is '${left.material}' and right '${right.material}', but the definition's face of the two is '${face?.[0].name}|${face?.[1].name}', '${right.material}' on its left: its dipole (φ_R − φ_L) is vacuumDipole(def, <the '${right.material}' side>, <the '${left.material}' side>), this one's negative`);
  }
  return d;
}
/**
 * A zeroCharge (V − φ_edge at zero charge, V) for a conductor of work function W (V) against inside
 * (Schottky–Mott).
 * @param {Pick<Definition, 'library' | 'species' | 'materials'>} def
 * @param {number} workFunction
 * @param {VacuumSide} inside
 * @returns {number}
 */
export function vacuumZeroCharge(def, workFunction, inside) {
  need(num(workFunction), `vacuumZeroCharge: workFunction must be a finite number (V), got ${workFunction}`);
  return workFunction + vacuumOf(libraryOf(def, 'vacuumZeroCharge'), inside, 'vacuumZeroCharge: inside');
}

// --- a trap level holding charge (1.x's src/data.js trap()), its c0For a function of the kit's
const shownV = (v) => (typeof v === 'string' ? JSON.stringify(v) : String(v));
/**
 * A trap level in a semiconductor's piece: the piece with the trap's two immobile states, the two
 * capture reactions, a half-full c0, and the trap's numbers (trapC0 reads them).
 * @param {{ species: SpeciesDef[], materials: Record<string, MaterialDef> }} lib
 * @param {{ density: number, tauN: number, tauP: number, n1?: number, charge?: 'acceptor' | 'donor', name?: string, material?: string, T?: number }} opts
 * @returns {{ library: { species: SpeciesDef[], materials: Record<string, MaterialDef> }, bulkReactions: BulkReactionDef[], c0: Record<string, number>,
 *   trap: { name: string, material: string, empty: string, full: string, density: number, n1: number, ni: number } }}
 */
export function trap(lib, opts) {
  need(isObj(lib) && isObj(lib.materials) && Array.isArray(lib.species), "trap: give the library piece first, semiconductor('Si') say, then { density, tauN, tauP }");
  options('trap', opts, ['density', 'tauN', 'tauP', 'n1', 'charge', 'name', 'material', 'T']);
  const { density, tauN, tauP, n1, charge = 'acceptor', name = 'X', material } = opts ?? {};
  let { T } = opts ?? {};
  const names = Object.keys(lib.materials);
  need(material !== undefined || names.length === 1, `trap: the piece has materials ${names.join(', ')}: say which, with material`);
  const m = material ?? names[0], mat = lib.materials[m];
  need(isObj(mat), `trap: no material '${m}' in the piece (it has ${names.join(', ')})`);
  const el = mat.species?.['e-'], ho = mat.species?.['h+'];
  need(isObj(el) && isObj(ho), `trap: material '${m}' needs e- and h+ (a semiconductor)`);
  const pos = (v, what) => { need(num(v) && v > 0, `trap: ${what}, got ${shownV(v)}`); return v; };
  pos(density, 'density must be the trap density N_t > 0 (mol/m³; units.perCm3(1e15), say)');
  pos(tauN, 'tauN must be the electron lifetime τ_n = 1/(c_n N_t) > 0 (s)');
  pos(tauP, 'tauP must be the hole lifetime τ_p = 1/(c_p N_t) > 0 (s)');
  // (the material's own temperature, where it gives one: semiconductor()'s does)
  if (T === undefined) T = mat.T ?? 300;
  pos(T, 'T must be the temperature in K');
  need(mat.T === undefined || Math.abs(T - mat.T) <= 0.01, `trap: T is ${T} K, but material '${m}' is for ${mat.T} K; leave T out (the trap takes the material's), or remake the material for ${T} K`);
  need(charge === 'acceptor' || charge === 'donor', `trap: charge must be 'acceptor' (0/−) or 'donor' (+/0), got ${shownV(charge)}`);
  need(typeof name === 'string' && /^[A-Za-z][\w()]*$/.test(name), `trap: name must be a plain name for the trap (its states are name0 and name- or name+), got ${shownV(name)}`);
  const RT = GAS_CONSTANT * T;
  const cRefE = el.cRef ?? lib.species.find((sp) => sp.name === 'e-')?.cRef, cRefH = ho.cRef ?? lib.species.find((sp) => sp.name === 'h+')?.cRef;
  need(cRefE > 0 && cRefH > 0, "trap: the piece's e- and h+ need a cRef (on the material's species or the species list), for the intrinsic level the trap's n1 is read against");
  // n_i² = N_c N_v e^{−(μ°_e + μ°_h)/RT}: a sum a shift of the φ reference leaves alone
  const ni = Math.sqrt(cRefE * cRefH * Math.exp(-(ho.mu0 + el.mu0) / RT));
  const level1 = n1 === undefined ? ni : pos(n1, "n1 must be > 0 (mol/m³): the trap's level, as the electron density that half-fills it under Boltzmann statistics");
  const [empty, full] = charge === 'acceptor' ? [`${name}0`, `${name}-`] : [`${name}+`, `${name}0`];
  const zEmpty = charge === 'acceptor' ? 0 : 1;
  // (a second trap of one name in a material: its states the first's, one pool holding the second's
  // density alone; 1.x's Astra fifth pass)
  for (const s of [empty, full]) need(mat.species[s] === undefined, `trap: material '${m}' already has '${s}', a trap named '${name}': give the second trap a name (name: 'Y', say), so that its states are its own`);
  const zOf = { [empty]: zEmpty, [full]: zEmpty - 1 };
  for (const sp of lib.species) need(zOf[sp.name] === undefined || sp.z === zOf[sp.name], `trap: the piece already has a species '${sp.name}' of charge ${sp.z}: give the trap another name`);
  const added = [empty, full].filter((s) => !lib.species.some((sp) => sp.name === s)).map((s) => ({ name: s, z: zOf[s] }));
  // the filled state's μ° an electron's μ at n₁ above the empty one's: half full at n = n₁
  const states = { [empty]: { D: 0, mu0: 0, cRef: density }, [full]: { D: 0, mu0: el.mu0 + RT * Math.log(level1 / cRefE), cRef: density } };
  const out = {
    library: { species: [...lib.species, ...added], materials: { ...lib.materials, [m]: { ...mat, species: { ...mat.species, ...states } } } },
    bulkReactions: [
      { equation: `e- + ${empty} = ${full}`, kf: { [m]: 1 / (tauN * density) } },
      { equation: `${full} + h+ = ${empty}`, kf: { [m]: 1 / (tauP * density) } },
    ],
    // (each node keeps its total; the split is the solve's to find)
    c0: { [empty]: density / 2, [full]: density / 2 },
    trap: { name, material: m, empty, full, density, n1: level1, ni },
  };
  // (1.x's c0For(doping), a function: 2.0's kit returns plain data, so it is trapC0(t, doping))
  Object.defineProperty(out, 'c0For', { get() { throw new KitError('trap(…).c0For(doping) became the kit\'s trapC0(t, { donors, acceptors }): trap() returns plain data in 2.0'); }, enumerable: false });
  return out;
}
// The split of a trap's total that a layer of this doping holds at equilibrium (n from neutrality with np =
// n_i², the trap's own charge left out): a start the solve can reach, where half full fails cold (1.x's
// c0For).
/**
 * c0 for a layer of this doping (mol/m³), the trap at its equilibrium filling there.
 * @param {{ trap: { empty: string, full: string, density: number, n1: number, ni: number } }} t what trap() returned
 * @param {{ donors?: number, acceptors?: number }} [doping]
 * @returns {Record<string, number>}
 */
export function trapC0(t, doping) {
  need(isObj(t) && isObj(t.trap) && typeof t.trap.empty === 'string', 'trapC0(t, { donors, acceptors }): t is what trap() returned');
  options('trapC0', doping, ['donors', 'acceptors']);
  const { donors = 0, acceptors = 0 } = doping ?? {};
  need(num(donors) && donors >= 0 && num(acceptors) && acceptors >= 0, `trapC0: the layer's doping, donors and acceptors (mol/m³, ≥ 0), got ${shownV(donors)} and ${shownV(acceptors)}`);
  const { empty, full, density, n1, ni } = t.trap;
  // (each by its own root and fraction, never a difference of near-equals: 1.x's Astra fifth pass)
  const net = donors - acceptors, root = Math.sqrt((net * net) / 4 + ni * ni);
  const n = net >= 0 ? net / 2 + root : (ni * ni) / (root - net / 2);
  return { [empty]: (density * n1) / (n + n1), [full]: (density * n) / (n + n1) };
}
