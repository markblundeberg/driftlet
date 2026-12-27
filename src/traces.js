// Plot-ready traces of a result, for the kit (1.x's src/traces.js, taking a 2.0 result): the level
// diagram's lines with labels, line kinds and a colour slot that follows the species, the regions as
// bands, and a suggested range. Plain data (arrays, copies), for any plotting toolkit; src/plot.js
// draws it as SVG.
//
// CONTRACT
//
// - traces(r, opts) reads the result's own numbers and nothing else for its lines: a species' level
//   is r.V[name] (μ̄/(zF)) and its standard level r.Vstd[name] ((μ° + zFφ)/(zF)), φ is r.phi, a
//   half-reaction's level is the kit's level(r, half) (level.js, the charges the device's); with energy: true each is the electron energy
//   E = −V (eV per volt), so E_c = −Vstd[e⁻], E_v = −Vstd[h⁺], E_Fn = −V[e⁻], E_Fp = −V[h⁺], −qφ =
//   −φ, and only e⁻ and h⁺ (the species with bands) are drawn. A display shift adds to every line of
//   its species and is named in the label. Every y is a fresh array: editing one leaves r alone.
//   A label for a trace not drawn, or a shift for a species not drawn, is refused, naming those drawn.
// - The species’ charges, regions’ names and materials, and temperature come from
//   its device, which the result knows (api.js ownerOf): the definition the device was compiled from.
//   A copy of a result (spread, cloned, posted from a Worker) has lost its device and is refused,
//   unless the definition is passed with it, { definition: dev.definition }; a definition whose
//   species or regions don't match the result's is refused (it would label the lines wrongly).
// - A region's band is its nodes' extent in r (r.region, r.x); doubled interface nodes share an x,
//   so a step draws as a vertical line.

import { referenceAt, waterFollows } from './aqueous-data.js';
import { ownerOf, fromAnotherCopy, anotherCopy } from './api.js';
import { coupleAt, levelOf } from './level.js';
import { KitError, need, isObj, options } from './kit-error.js';

const finite = (a) => {
  for (let k = 0; k < a.length; k++) if (Number.isFinite(a[k])) return true;
  return false;
};

/**
 * A plot range from the extremes of what's drawn, padded 6%; null where nothing finite is.
 * A spread under a part in 10¹² of the values is rounding, not a profile, so it's drawn flat,
 * ±0.5 about it: two equal baths' levels came out one ulp apart, and an axis an ulp wide stalled
 * the tick loop (1.x's round 6 plot chase).
 * @param {number} lo
 * @param {number} hi
 * @returns {[number, number] | null}
 */
export function padded(lo, hi) {
  if (!(Number.isFinite(lo) && Number.isFinite(hi) && hi >= lo)) return null;
  if (hi - lo <= 1e-12 * Math.max(Math.abs(lo), Math.abs(hi))) {
    const mid = (lo + hi) / 2;
    return [mid - 0.5, mid + 0.5];
  }
  const pad = 0.06 * (hi - lo);
  return [lo - pad, hi + pad];
}

// A device's species ({ name, z }) and regions ({ name, material, graded }), from its definition,
// once per device (dev.definition is a copy, and a live page draws every frame).
const cache = new WeakMap();
function layoutOf(def) {
  return {
    T: def.T, water: waterFollows(def),
    species: def.species.map((s) => ({ name: s.name, z: s.z })),
    regions: def.regions.map((g) => ({ name: g.name, material: g.material, ...(g.grade !== undefined ? { graded: true } : {}) })),
  };
}
const isResult = (r) => isObj(r) && Array.isArray(r.x) && isObj(r.V);

// The device behind a result: { T, water (whether it follows T), species, regions }, the regions with their extents in r.
function deviceOf(fn, r, definition) {
  need(isObj(r), `${fn}: r is a result of a 2.0 device (a solve, an advance or a carry)`);
  need(r.ok !== false, `${fn}: the ${r.kind} failed, so it has no state to draw: ${r.reason}`);
  need(r.kind !== 'branch' || isResult(r), `${fn}: a branch result's points are states, with no profiles to draw: solve from the one you want, dev.solve({ from: br.points[k].state }) (warm at a steady state: it returns at once), and draw that`);
  need(isResult(r), `${fn}: ${r.kind ? `a${/^[aeiou]/.test(r.kind) ? 'n' : ''} ${r.kind} result holds no state to draw (it reads the state it was given): draw that state's result` : 'r is a result of a 2.0 device (a solve, an advance or a carry), whose x, V, Vstd and phi it reads'}`);
  let lay;
  if (definition !== undefined) {
    need(isObj(definition) && Array.isArray(definition.species) && Array.isArray(definition.regions), `${fn}: definition is the device's definition with its library merged, dev.definition`);
    lay = layoutOf(definition);
  } else {
    const owner = ownerOf(r);
    if (!owner && fromAnotherCopy(r)) throw new KitError(anotherCopy(fn, r));
    need(owner, `${fn}: this ${r.kind ? `${r.kind} ` : ''}result is a copy (spread, cloned or posted from a Worker), which no longer knows its device: pass the device's definition with it, ${fn}(r, { definition: dev.definition })`);
    lay = cache.get(owner.device);
    if (!lay) cache.set(owner.device, (lay = layoutOf(owner.device.definition)));
  }
  const names = lay.species.map((s) => s.name);
  for (const name of Object.keys(r.V)) need(names.includes(name), `${fn}: the definition has no species '${name}', which the result has: pass the definition of the device that made r (dev.definition)`);
  const n = r.x.length, ext = lay.regions.map(() => [Infinity, -Infinity]);
  for (let g = 0; g < n; g++) {
    const k = r.region[g];
    need(k >= 0 && k < ext.length, `${fn}: the result's node ${g} is in region ${k}, and the definition has ${ext.length}: pass the definition of the device that made r (dev.definition)`);
    if (r.x[g] < ext[k][0]) ext[k][0] = r.x[g];
    if (r.x[g] > ext[k][1]) ext[k][1] = r.x[g];
  }
  return { T: lay.T, water: lay.water, species: lay.species, regions: lay.regions.map((g, k) => ({ ...g, x0: ext[k][0], x1: ext[k][1] })) };
}

/**
 * One line of a level diagram.
 * @typedef {object} Trace
 * @property {string} id e.g. 'V:e-', 'Vstd:e-', 'phi', 'level:0'
 * @property {string} label e.g. 'V_{e⁻}', 'V°_{SO₄²⁻}' (subscripts marked TeX-style, as `labelParts()` in plot.js reads them)
 * @property {'level' | 'standard' | 'phi' | 'redox' | 'redox-standard'} kind a species voltage, its
 *   standard level, φ, or a half-reaction's level or standard level
 * @property {string} [species]
 * @property {'electron' | 'cation' | 'anion' | 'redox' | 'phi'} role what it is, for its colour:
 *   electrons, cations (holes too), anions, redox levels, φ
 * @property {number} slot its colour within the role: a species' place among the device's charged
 *   species of that role, so a colour follows its species whichever lines are shown; a redox level's
 *   place among the distinct half-reactions asked for (a couple's level and standard level share one)
 * @property {number} [shift] a display offset added to all of a species' lines, V
 * @property {number[]} y V (or eV, with `energy`), NaN where undefined (a break in the line); a
 *   copy, so a page may edit it in place
 */

// a role and slot from the device's species
function roleIn(fn, species, name) {
  const sp = species.find((s) => s.name === name);
  need(sp, `${fn}: no species '${name}' in the device (${species.map((s) => `'${s.name}'`).join(', ')})`);
  // (a neutral has no species voltage, so no line in a level diagram, but its concentration or μ
  // drawn beside them takes the muted ink, its slot its place among the device's neutrals: asked by
  // the insertion port, 5 Dec 2026, to draw an inserted Li⁰ by name)
  const role = (s) => (s.z === 0 ? 'neutral' : s.name === 'e-' ? 'electron' : s.z > 0 ? 'cation' : 'anion');
  const mine = role(sp);
  return { role: mine, slot: species.filter((s) => role(s) === mine).findIndex((s) => s.name === name) };
}

/**
 * A species' colour role and slot in level diagrams: electrons (`e-`), cations (holes too), anions,
 * or neutrals (the muted ink: no line of their own in a level diagram, but a profile beside one),
 * and its place among the device's species of that role.
 * @overload
 * @param {object} source a result (which knows its device) or a definition (dev.definition)
 * @param {string} name
 * @returns {{ role: 'electron' | 'cation' | 'anion' | 'neutral', slot: number }}
 */
/** @param {any} source @param {any} name */
export function speciesRole(source, name) {
  need(arguments.length === 2, 'speciesRole(r, name): a result (or dev.definition) and a species name');
  need(isObj(source), 'speciesRole(r, name): r is a result of a 2.0 device, or its definition (dev.definition)');
  const result = isResult(source) || source.kind !== undefined;
  if (result && source.ok !== false && fromAnotherCopy(source)) throw new KitError(anotherCopy('speciesRole', source));
  need(!result || source.ok === false || ownerOf(source), 'speciesRole: this result is a copy (spread, cloned or posted from a Worker), which no longer knows its device: give the device\'s definition instead, speciesRole(dev.definition, name)');
  const species = result ? deviceOf('speciesRole', source).species : Array.isArray(source.species) ? source.species : null;
  need(species, 'speciesRole(r, name): r is a result of a 2.0 device, or its definition with its library merged (dev.definition)');
  need(typeof name === 'string', `speciesRole: give the species by name, got ${typeof name}`);
  return roleIn('speciesRole', species, name);
}

const SUB = '₀₁₂₃₄₅₆₇₈₉', SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹';
/**
 * A species name typeset for labels, given its charge: the charge as a superscript and the counts
 * in its formula as subscripts ('SO42-' with z = −2 is 'SO₄²⁻', 'Fe3+' with z = 3 is 'Fe³⁺').
 * A name that doesn't end in its charge is returned as it is.
 * @param {string} name
 * @param {number} z
 * @returns {string}
 */
export function typeset(name, z) {
  need(typeof name === 'string', `typeset(name, z): name is a string, got ${typeof name}`);
  need(Number.isInteger(z), `typeset(name, z): z is the species' charge number, a whole number, got ${z}`);
  const charge = z === 0 ? '' : `${Math.abs(z) > 1 ? Math.abs(z) : ''}${z > 0 ? '+' : '-'}`;
  if (!name.endsWith(charge)) return name;
  const formula = name.slice(0, name.length - charge.length).replace(/([A-Za-z)\]])(\d+)/g, (_, a, d) => a + [...d].map((c) => SUB[+c]).join(''));
  return formula + [...charge].map((c) => (c === '+' ? '⁺' : c === '-' ? '⁻' : SUP[+c])).join('');
}

/**
 * What traces() and bandDiagram() read of a result: a result of a 2.0 device (which knows its
 * device), or a copy of one with { definition } beside it.
 * @typedef {Pick<import('./types.js').Readouts, 'x' | 'phi' | 'mu' | 'V' | 'Vstd' | 'region'> & { kind?: string, ok?: boolean, reason?: string }} ResultLike
 */

// (bandDiagram takes these too: one list)
export const TRACES_OPTIONS = ['species', 'standard', 'phi', 'energy', 'levels', 'labels', 'shifts', 'definition'];

/**
 * The level diagram of a result as traces: per charged species, its voltage V_i (`level`) and its
 * standard level V°_i (`standard`, the band edge for e⁻ and h⁺), optionally φ and half-reactions'
 * levels. Doubled interface nodes share an x, so steps draw as vertical lines.
 * With `energy: true` it's the familiar band diagram instead, energy up: electrons and holes as
 * electron energies in eV (E = −V: E_c and E_v from the standard levels, E_Fn and E_Fp, or E_F
 * where only electrons are present, from the levels), with any redox levels and φ (as −qφ) turned
 * over too. Only electrons and holes have bands; ions are refused (draw them as species voltages).
 * @param {ResultLike} r a result of a 2.0 device (a solve, an advance or a carry; a branch's point is
 *   drawn from dev.solve({ from: br.points[k].state }))
 * @param {{ species?: string[], standard?: boolean, phi?: boolean | string[], energy?: boolean,
 *   levels?: { half: { equation: string, fixed?: Record<string, number> }, label?: string, standard?: boolean }[],
 *   labels?: Record<string, string>, shifts?: Record<string, number>, definition?: import('./types.js').Definition }} [opts]
 *   species to show (default: every charged one), whether to show standard levels (default true)
 *   and φ (default false; or a list of regions, by name or material, to draw it in only, say an
 *   insulator's), half-reaction levels, labels to use by trace id ({ 'V:e-': 'Fermi level' }),
 *   display offsets per species (V), which move all of a species' lines together so that widely
 *   separated species can share one readable plot, and the device's definition (dev.definition),
 *   needed only for a copy of a result (one posted from a Worker), which no longer knows its device
 * @returns {{ x: number[], series: Trace[], regions: { name: string, material: string, x0: number, x1: number, graded?: boolean }[],
 *   faces: number[], range: [number, number], energy: boolean }}
 *   with `energy` saying what the lines are, electron energies (eV) or voltages (V), for the
 *   axis's title (levelChart's default ylabel follows it)
 */
export function traces(r, opts) {
  options('traces', opts, TRACES_OPTIONS);
  const { species, standard = true, phi = false, energy = false, levels = [], labels = {}, shifts = {}, definition } = opts ?? {};
  const dev = deviceOf('traces', r, definition);
  need(species === undefined || (Array.isArray(species) && species.every((s) => typeof s === 'string')), 'traces: species is a list of species names to draw');
  need(typeof standard === 'boolean' && typeof energy === 'boolean', 'traces: standard and energy are true or false');
  need(typeof phi === 'boolean' || (Array.isArray(phi) && phi.every((s) => typeof s === 'string')), 'traces: phi is true, false, or a list of regions (by name or material) to draw φ in');
  need(Array.isArray(levels), 'traces: levels must be a list, [{ half }, …], of the half-reactions whose levels to draw');
  need(isObj(labels) && isObj(shifts), 'traces: labels and shifts map trace ids and species names to a label and an offset (V)');
  for (const [name, v] of Object.entries(shifts)) need(v === undefined || (typeof v === 'number' && Number.isFinite(v)), `traces: shifts.${name} is a finite offset in V, got ${v}`);
  const zOf = Object.fromEntries(dev.species.map((s) => [s.name, s.z]));
  const charged = (name) => Object.hasOwn(zOf, name) && zOf[name] !== 0;
  const carriers = ['e-', 'h+'];
  const has = (name) => Object.hasOwn(r.V, name) && finite(r.V[name]);
  const shown = species ?? dev.species.map((s) => s.name).filter((name) => charged(name) && has(name) && (!energy || carriers.includes(name)));
  if (energy) for (const name of shown) need(carriers.includes(name), `traces: '${name}' has no band to draw as an energy; draw it as a species voltage (energy: false)`);
  const sign = energy ? -1 : 1, unit = energy ? 'eV' : 'V';
  // E_Fn beside holes that are there: a metal-only device whose library also carried a
  // semiconductor has an h+ of no values, and its one Fermi level read E_Fn (1.x's round 6).
  const bipolar = has('h+');
  const energyLabels = { 'V:e-': bipolar ? 'E_{Fn}' : 'E_F', 'Vstd:e-': 'E_c', 'V:h+': 'E_{Fp}', 'Vstd:h+': 'E_v' };
  const pretty = (name) => (Object.hasOwn(zOf, name) ? typeset(name, zOf[name]) : name);
  const series = [];
  for (const name of shown) {
    need(charged(name) && Object.hasOwn(r.V, name), `traces: no charged species '${name}' in the device (${dev.species.filter((s) => s.z !== 0).map((s) => `'${s.name}'`).join(', ')})`);
    const shift = (Object.hasOwn(shifts, name) ? shifts[name] : undefined) ?? 0;
    const at = (y) => Array.from(y, (v) => sign * v + shift);
    const common = { species: name, ...roleIn('traces', dev.species, name), ...(shift ? { shift } : {}) };
    if (finite(r.V[name])) series.push({ id: `V:${name}`, label: energy ? energyLabels[`V:${name}`] : `V_{${pretty(name)}}`, kind: 'level', ...common, y: at(r.V[name]) });
    if (standard && finite(r.Vstd[name])) series.push({ id: `Vstd:${name}`, label: energy ? energyLabels[`Vstd:${name}`] : `V°_{${pretty(name)}}`, kind: 'standard', ...common, y: at(r.Vstd[name]) });
  }
  if (Array.isArray(phi)) {
    const known = dev.regions.flatMap((g) => [g.name, g.material]);
    for (const name of phi) need(known.includes(name), `traces: no region or material '${name}' to draw φ in (${[...new Set(known)].map((k) => `'${k}'`).join(', ')})`);
    const inside = dev.regions.map((g) => phi.includes(g.name) || phi.includes(g.material));
    series.push({ id: 'phi', label: energy ? '−qφ' : 'φ', kind: 'phi', role: 'phi', slot: 0, y: Array.from(r.phi, (v, g) => (inside[r.region[g]] ? sign * v : NaN)) });
  } else if (phi) series.push({ id: 'phi', label: energy ? '−qφ' : 'φ', kind: 'phi', role: 'phi', slot: 0, y: Array.from(r.phi, (v) => sign * v) });
  for (const lv of levels) need(typeof lv?.half?.equation === 'string', "traces: each of levels is { half, label, standard }, its half a half() (as { half: half('Fe3+ + e- = Fe2+') })");
  // A couple is its equation and its fixed μ: the hydrogen couple at two H₂ pressures is two
  // levels, which shared a colour and a label (1.x's round 6). Where two share an equation, their
  // labels give the fixed μ.
  const fixedOf = (lv) => Object.entries(lv.half.fixed ?? {}).sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0));
  const keyOf = (lv) => `${lv.half.equation}\u0000${JSON.stringify(fixedOf(lv))}`;
  const resolved = levels.map((lv) => ({ ...lv, half: referenceAt(dev.water ? coupleAt(lv.half, dev.T) : lv.half, dev.T) }));
  const couples = [...new Set(resolved.map(keyOf))];
  const shared = (lv) => couples.some((c) => c !== keyOf(lv) && c.startsWith(`${lv.half.equation}\u0000`));
  const kJ = (mu) => `${+(mu / 1e3).toPrecision(6)} kJ/mol`;
  resolved.forEach((lv, k) => {
    const y = Array.from(levelOf(r, lv.half, !!lv.standard, (name) => (Object.hasOwn(zOf, name) ? zOf[name] : undefined)), (v) => sign * v);
    const which = shared(lv) && fixedOf(lv).length ? ` (${fixedOf(lv).map(([n, mu]) => `μ_{${pretty(n)}} = ${kJ(mu)}`).join(', ')})` : '';
    // On the energy-up chart a standard level is drawn at −qV°, so it's an energy there, E°, as
    // E_c and E_F beside it are: a 'V°' named a voltage at the opposite sign (1.x's round 6).
    const std = lv.standard ? (energy ? 'E° ' : 'V° ') : '';
    series.push({
      id: `level:${k}`,
      label: lv.label ?? `${std}${lv.half.equation.split(' ').map(pretty).join(' ')}${which}`,
      kind: lv.standard ? 'redox-standard' : 'redox',
      role: 'redox',
      slot: couples.indexOf(keyOf(lv)),
      y,
    });
  });
  // (a label or a shift naming nothing drawn is refused: a misspelt id, 'V:e' for 'V:e-', drew the
  // default label silently, as a misspelt option did: refusal-round2)
  const ids = series.map((s) => s.id);
  for (const id of Object.keys(labels)) need(labels[id] === undefined || ids.includes(id), `traces: labels.${id}: no trace '${id}' is drawn (the ids drawn: ${ids.map((x) => `'${x}'`).join(', ')})`);
  for (const name of Object.keys(shifts)) need(shifts[name] === undefined || shown.includes(name), `traces: shifts.${name}: no species '${name}' is drawn (a shift is per species drawn: ${shown.map((x) => `'${x}'`).join(', ')})`);
  for (const s of series) {
    if (Object.hasOwn(labels, s.id) && labels[s.id] !== undefined) s.label = labels[s.id];
    if (s.shift) s.label += ` ⌇${s.shift > 0 ? '+' : '−'}${Math.abs(s.shift)} ${unit}`;
  }
  // (finite values only: one ±∞ made the range infinite, and the ticks over it never ended)
  let lo = Infinity, hi = -Infinity;
  for (const s of series) {
    for (const v of s.y) {
      if (!Number.isFinite(v)) continue;
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    }
  }
  return { x: Array.from(r.x), series, regions: dev.regions, faces: dev.regions.slice(1).map((g) => g.x0), range: padded(lo, hi) ?? [-1, 1], energy };
}
