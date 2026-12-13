// dissipation(r): where the power goes, for the kit, in a steady state or while one moves. The second law's
// book that probe.js ledger keeps for check()'s power item, split by mechanism, by place and along x, and
// for a state advance stepped to, with what its stores take up and the run's energies (energy.js).
//
// CONTRACT
//
// - r: a result a device's call returned, with a steady state (a solve's, a branch's, a carry's) or a
//   stepped one (an advance's). Refused: a start (carried, initial); the state just after a jump, no step
//   behind it; a failed result, a copy (spread, cloned or posted: it no longer knows its device), an
//   impedance's or a stability's (they hold no state).
// - A stepped state's book: total, parts and profile are the channels' at that state, as a steady one's;
//   stored, what each store takes up (energy.js (1): Ξ_j·D_h X_j, the step's own derivative); out by the
//   same step's supplies and displacements, its electrical −I·V at the step's ledger current. input = total
//   + ties + Σ out + stored.total + residual, the residual rounding and Newton's. A steady state's stored
//   is { total: 0, parts: [] }.
// - run: the same book in J since the run began (run.from, the state's clock), each power summed as the
//   steps sum a charge, with stored the change of free energy, what a jump of the drive lost at once
//   (mechanism 'jump', at: 'circuit': in no channel of the device), and stepError, what the time steps'
//   formula leaves between the two (energy.js (2), (3)). It goes on along a chain of advances and a switch
//   of drive; a solve, an edit and a regrid begin one, and a steady state's reads empty, from = to.
// - A stored part is one kind of store at a place: 'chemical' (a species in a region, or on a surface),
//   'field' (the field in a region), 'capacitor' (a face's, a plate's, an electrode's, a diffuse layer with
//   its ions, which is one isotherm's). A species' includes its μ° times its change of amount, so beside a
//   bath stored.total moves with the μ° table and only stored.total + Σ chemical doesn't; in a sealed
//   device it doesn't either, a reaction's Σν·μ° being the definition's own.
// - The book is ledger's, term by term: ledger(model, state, visit) hands each species channel's
//   terms to visit, and the parts here are those terms grouped, so Σ parts = ledger's dissipation to
//   rounding (one sum, regrouped). At a steady state input, out, ties and residual are ledger's as it names them:
//   input = total + ties + Σ out + residual, the residual round-off at a steady state. Each out entry
//   { terminal, power } also carries electrical (−I·V at the terminal's reading) and chemical (power −
//   electrical: a bath's ions' free energy beyond it): terminalWork, below.
// - Each channel is one part's, by what it is (its record and its kind):
//   transport (a region's segment channels: drift–diffusion, a conductor's ohmic carrier, a host's
//     hopping species), by species and region; a coupled group (a Maxwell–Stefan mixture, eddy
//     mixing: coupled 'maxwell-stefan' or 'mixing') is one part per region, its members' shares in
//     `members` (each may be negative: a dragged flux can run uphill in its own affinity; only the
//     group's sum is the second law's). Every field a page selects by is plain ASCII (species and
//     equations as the definition writes them); only `label` is typeset, for display;
//   reaction (a bulk reaction, by its equation and region; a face's, by equation and interface; a
//     port's, by equation and port);
//   transfer (a face's link of one species, a contact's rate link, a port's link), by species and place;
//   adsorption (a face's adsorbate filling), by species and interface;
//   a channel of a kind not listed here is its own part, mechanism 'other', named by its record,
//   so nothing is dropped (test/dissipation.test.js holds the list to features.js).
//   A driven channel's work is input, never a part: a light's, a pump's; a flow's channel (advection
//   with diffusion) is both, its r·A + carried power dissipated (transport) and the pump's power in.
// - Every part is ≥ 0, its channels' r·A·RT each ≥ 0 (a dissipative channel's law; a flow's channel,
//   flowSplit's) or a coupled group's sum ≥ 0, to rounding: nothing is clamped.
// - profile: per node of r.x, W/m³: each channel's power spread over its support (probe.js's
//   records: a segment's over the segment as a uniform conductor's would be at a constant current,
//   each half in proportion to its ∫dx/A, so half to each node's box in planar geometry; a bulk
//   reaction's, a light's or a port's in its node's box), divided by the box's
//   volume (`volume`: per m² of device in planar geometry, so its width in m; m² per metre of length
//   in a cylinder, m³ in a sphere). A face's or a contact's channels have no width: each is a sheet at
//   its x (W/m², or W, as the total), with its part's fields (mechanism, species or equation, place).
//   Each byMechanism entry carries its own `density`, the same per node (0 where it is all sheets): a
//   mechanism's profile is found by its fields, as a part is, never by a typeset label. So
//   Σ density·volume + Σ sheets = total, to rounding.
// - Units: the total and every power in W/m² of device (planar), W per metre of length (cylindrical),
//   W (spherical, or a cross-section profile); `unit` says which.
// - What the book is: the free energy dissipated, T times the entropy produced (each channel's flux
//   times the drop in μ̄ it runs down), not the heat a thermometer would see where it is released:
//   that differs locally by the reversible (Peltier, Thomson) heats where carriers change their
//   entropy, at a junction or a contact, which integrate to nothing over a device between like
//   contacts. A light's input is the free energy it makes its pairs with (each pair at its species'
//   levels: μ̄_e + μ̄_h), not the photons' energy: ħω less that split heats the lattice at once as the
//   pairs thermalise, and isn't in this book.
import { ownerOf, fromAnotherCopy, anotherCopy } from './api.js';
import { stateModel } from './carry.js';
import { ledger, channelBook } from './probe.js';
import { energyPlan } from './energy.js';
import { solution } from './readout.js';
import { crossSection } from './grid.js';
import { typeset } from './traces.js';
import { KitError, need, isObj } from './kit-error.js';

const STATE_KINDS = ['solve', 'advance', 'branch', 'carry'];
// The species channels each record kind compiles (features.js), by their id's prefix: each is one
// part's below, or input (a driven channel's work), or a tie's (no dissipation). A prefix not here is
// its own part, 'other'; test/dissipation.test.js holds this list to features.js's ids.
export const CHANNEL_KINDS = Object.freeze({
  segments: ['sg', 'ohm', 'hop', 'ms', 'mix', 'adv'], reaction: ['rx'], face: ['bv', 'link', 'adsorb', 'faceN'],
  contact: ['clink'], port: ['plink', 'pbv'], light: ['light'],
});

/**
 * One part of the dissipation: a mechanism at a place.
 * @typedef {{ label: string, mechanism: 'transport' | 'reaction' | 'transfer' | 'adsorption' | 'other', power: number,
 *   species?: string | string[], equation?: string, coupled?: 'maxwell-stefan' | 'mixing', members?: { species: string, power: number }[],
 *   region?: string, interface?: string, contact?: 'left' | 'right', port?: string, record?: string }} DissipationPart
 */
/**
 * A store of free energy: what it is, and where.
 * @typedef {{ label: string, store: 'chemical' | 'field' | 'capacitor', species?: string,
 *   region?: string, interface?: string, contact?: 'left' | 'right', port?: string }} EnergyStore
 */
/**
 * The run's energies, since run.from (s, the state's clock): where the joules went, and what is left.
 * @typedef {{ from: number, to: number, unit: 'J/m²' | 'J/m' | 'J', total: number,
 *   input: { work: string, energy: number }[], out: { terminal: string, energy: number, electrical: number, chemical: number }[],
 *   stored: { total: number, parts: (EnergyStore & { energy: number })[] }, stepError: number, ties: number, residual: number, scale: number,
 *   parts: (Omit<DissipationPart, 'power' | 'mechanism' | 'members'> & { mechanism: DissipationPart['mechanism'] | 'jump', energy: number, members?: { species: string, energy: number }[] })[],
 *   byMechanism: { label: string, mechanism: string, species?: string | string[], equation?: string, coupled?: 'maxwell-stefan' | 'mixing',
 *     at: 'region' | 'interface' | 'contact' | 'port' | 'circuit', energy: number }[],
 *   byPlace: { label: string, at: 'region' | 'interface' | 'contact' | 'port' | 'circuit', energy: number }[] }} DissipationRun
 */
/**
 * Where the power goes (dissipation(r)): at a steady state, or at one advance stepped to.
 * @typedef {{ total: number, unit: 'W/m²' | 'W/m' | 'W',
 *   input: { work: string, power: number }[], out: { terminal: string, power: number, electrical: number, chemical: number }[],
 *   stored: { total: number, parts: (EnergyStore & { power: number })[] }, ties: number, residual: number, scale: number,
 *   run: DissipationRun,
 *   parts: DissipationPart[],
 *   byMechanism: { label: string, mechanism: string, species?: string | string[], equation?: string, coupled?: 'maxwell-stefan' | 'mixing',
 *     at: 'region' | 'interface' | 'contact' | 'port', power: number, density: number[] }[],
 *   byPlace: { label: string, at: 'region' | 'interface' | 'contact' | 'port', power: number }[],
 *   profile: { x: number[], volume: number[], density: number[],
 *     sheets: ({ x: number, place: string } & DissipationPart)[] } }} Dissipation
 */
/**
 * Where the power goes: the second law's book (check()'s power item) split by mechanism, by place and
 * along x, with what the stores take up while the state moves, and the run's energies.
 * @overload
 * @param {import('./types.js').SolveResult | import('./types.js').AdvanceResult | import('./types.js').BranchResult | import('./types.js').CarryResult} r
 *   a result a device's call returned (it must know its device)
 * @returns {Dissipation}
 */
/** @param {any} r */
export function dissipation(r) {
  need(arguments.length === 1, 'dissipation(r) takes the result alone');
  need(isObj(r) && typeof r.kind === 'string', 'dissipation takes a result: dissipation(r), r = dev.solve(…) or dev.advance(…) (or a branch\'s or a carry\'s)');
  need(!['impedance', 'stability'].includes(r.kind), `dissipation: a${r.kind === 'impedance' ? 'n' : ''} ${r.kind} result reads the state it was given and holds none: pass that state's result (the solve it came from)`);
  need(STATE_KINDS.includes(r.kind), `dissipation: a '${r.kind}' result: it reads a solve's, an advance's, a branch's or a carry's`);
  need(r.ok, `dissipation: the ${r.kind} failed, so it has no state to read: ${r.reason}`);
  const owner = ownerOf(r);
  if (!owner && fromAnotherCopy(r)) throw new KitError(anotherCopy('dissipation', r));
  need(owner, `dissipation: this ${r.kind} result is a copy (spread, cloned or posted), which no longer knows its device: pass the result the call returned`);
  const state = r.state, model = stateModel(owner.model, state) ?? owner.model, status = state?.status;
  need(status === 'steady' || status === 'stepped', `dissipation: a${status === 'initial' ? 'n' : ''} ${status} state is a start, not a solution: solve from it (dev.solve({ from: r })) or step on from it (dev.advance({ from: r, by: dt })), then read that`);
  need(status === 'steady' || state.energy?.power, 'dissipation: this is the state just after a jump of the drive, with no time step behind it, so how fast its stores take up energy isn\'t known yet: advance on from it (dev.advance({ from: r, by: dt })) and read that; its run counts the jump');
  return split(model, state);
}

// Each terminal's out, split: electrical, −I·V (its current into the device, its voltage as the
// terminal reads it: a metal's electrons, a bath's reference electrode or φ), and chemical, the rest,
// the free energy its species carry at their levels beyond that (a bath's ions; 0 to rounding at a
// contact holding electrons and holes, whose levels are ∓FV). At a bath, out is Σ −supply·μ̄ over its
// ions, which isn't −I·V and moves with the μ° table term by term; its electrical part is what a source
// between the wires supplies. Σ electrical is the electrical drive's power out (gauge
// free, Σ I = 0 at a steady state); Σ chemical the baths' (μ°-free where each species passes between
// baths alone). NaN where the terminal's V or current can't be read.
export function terminalWork(model, state, out) {
  const t = out.length ? solution(model, state).terminals : {};
  return out.map(({ terminal, power }) => {
    const I = t[terminal]?.current, V = t[terminal]?.V, electrical = Number.isFinite(I) && Number.isFinite(V) ? -I * V : NaN;
    return { terminal, power, electrical, chemical: power - electrical };
  });
}

// The book of a compiled model at its steady state, split (internal: dissipation(r) checks r first;
// the tests call it on the compiled fixtures).
export function split(model, state) {
  const { spec, layout: L } = model, { grid, species } = spec;
  const A = spec.geometry && spec.geometry.type !== 'planar' ? crossSection(spec.geometry) : null;
  const unit = !spec.geometry || spec.geometry.type === 'planar' ? 'W/m²' : spec.geometry.type === 'cylindrical' ? 'W/m' : 'W';
  const nameOf = (i) => species[i].name, pretty = (i) => typeset(species[i].name, species[i].z);
  const speciesOfRow = (row) => (row < L.n ? L.species[row] : L.readbacks[row - L.n].species);
  const regionName = (k) => spec.regions[k].name ?? `region ${k}`;

  const parts = new Map(), N = grid.nNodes, at = new Float64Array(N);
  const series = new Map(), sheets = new Map();
  // a part (keyed by mechanism, what and where), and the byMechanism group it sums into
  const partOf = (c) => {
    const [kind, ...rest] = c.record.split(':'), tail = rest.join(':'), prefix = /^[A-Za-z]+/.exec(c.id)?.[0] ?? c.id;
    const s = c.ends.length ? speciesOfRow(c.ends[0].row) : -1;
    const sp = s >= 0 && s < species.length ? s : -1;
    if (!CHANNEL_KINDS[kind]?.includes(prefix)) {
      // (nothing dropped: a kind of channel this doesn't know is its own part, named by its record)
    } else if (kind === 'segments') {
      const reg = +tail, region = regionName(reg);
      if (c.group) {
        const coupled = prefix === 'mix' ? 'mixing' : 'maxwell-stefan', key = `group|${prefix}|${reg}`;
        return { key, mechanism: 'transport', coupled, region, at: 'region', what: coupled === 'mixing' ? 'eddy mixing' : 'transport (Maxwell–Stefan)', group: true };
      }
      if (sp >= 0) return { key: `transport|${sp}|${reg}`, mechanism: 'transport', species: nameOf(sp), region, at: 'region', what: `${pretty(sp)} transport` };
    } else if (kind === 'reaction') {
      const [k, reg] = tail.split('@').map(Number), rx = spec.reactions[k];
      const equation = rx.equation ?? rx.path;
      return { key: `reaction|${k}|${reg}`, mechanism: 'reaction', equation, region: regionName(reg), at: 'region', what: equation };
    } else if (kind === 'face') {
      const fc = spec.faces[+tail], name = fc.name;
      if (prefix === 'bv') {
        const k = +/^bv(\d+)@/.exec(c.id)[1], rx = fc.reactions[k], equation = rx.equation ?? `interfaces['${name}'].reactions[${k}]`;
        return { key: `face-reaction|${k}|${name}`, mechanism: 'reaction', equation, interface: name, at: 'interface', what: equation };
      }
      if (sp >= 0 && (prefix === 'link' || prefix === 'adsorb')) {
        const mechanism = prefix === 'link' ? 'transfer' : 'adsorption';
        return { key: `${mechanism}|${sp}|${name}`, mechanism, species: nameOf(sp), interface: name, at: 'interface', what: `${pretty(sp)} ${mechanism}` };
      }
    } else if (kind === 'contact') {
      if (prefix === 'clink' && sp >= 0) return { key: `transfer|${sp}|contact ${tail}`, mechanism: 'transfer', species: nameOf(sp), contact: tail, at: 'contact', what: `${pretty(sp)} transfer` };
    } else if (kind === 'port') {
      const p = spec.ports.find((q) => q.name === tail);
      if (prefix === 'pbv' && p) {
        const q = +/^pbv(\d+)@/.exec(c.id)[1], rx = p.reactions[q], equation = rx?.equation ?? `ports['${tail}'].reactions[${q}]`;
        return { key: `port-reaction|${q}|${tail}`, mechanism: 'reaction', equation, port: tail, at: 'port', what: equation };
      }
      if (prefix === 'plink' && sp >= 0) return { key: `transfer|${sp}|port ${tail}`, mechanism: 'transfer', species: nameOf(sp), port: tail, at: 'port', what: `${pretty(sp)} transfer` };
    }
    return { key: `other|${c.record}|${prefix}`, mechanism: 'other', record: c.record, at: kind === 'face' ? 'interface' : kind === 'contact' ? 'contact' : kind === 'port' ? 'port' : 'region',
      ...(kind === 'face' && { interface: spec.faces[+tail].name }), ...(kind === 'contact' && { contact: tail }), ...(kind === 'port' && { port: tail }),
      ...((kind === 'segments' || kind === 'region') && { region: regionName(+tail) }), ...(kind === 'reaction' && { region: regionName(+tail.split('@')[1]) }), what: `${c.record} › ${prefix}` };
  };
  const placeOf = (p) => (p.region !== undefined ? `'${p.region}'` : p.interface !== undefined ? `'${p.interface}'` : p.contact !== undefined ? `the ${p.contact} contact` : `port '${p.port}'`);
  // (a place by its byPlace label, plain: a region's or a face's name, 'left contact', 'port WE')
  const placeName = (p) => p.region ?? p.interface ?? (p.contact !== undefined ? `${p.contact} contact` : `port ${p.port}`);
  const placeLabel = (p) => (p.region !== undefined ? `in ${placeOf(p)}` : p.interface !== undefined ? `at ${placeOf(p)}` : p.contact !== undefined ? `at ${placeOf(p)}` : `in ${placeOf(p)}`);
  const mechLabel = (p) => (p.at === 'region' ? p.what : `${p.what} (${p.at === 'interface' ? 'interfaces' : `${p.at}s`})`);
  // the x of a channel with no width: its face's, or its contact's end
  const xOfSheet = (c) => {
    const [kind, ...rest] = c.record.split(':');
    if (kind === 'face') return grid.x[grid.regionEnd[+rest[0]]];
    if (kind === 'contact') return rest[0] === 'left' ? grid.x[0] : grid.x[N - 1];
    // (anything else without support: at its first end's node)
    const row = c.ends[0]?.row;
    const node = row === undefined ? -1 : row < L.n ? L.node?.[row] ?? -1 : L.readbacks[row - L.n].node ?? -1;
    return node >= 0 ? grid.x[node] : NaN;
  };
  // the share of segment s's power in the half at its `side` end: as a uniform conductor's, whose
  // power per unit length goes as 1/A at a constant current, each half's ∫dx/A (h/2 each, planar);
  // where a half has none finite (A → 0 at a sphere's centre), its volume
  const half = (s, side) => {
    const h = grid.segLength[s];
    if (!A) return h / 2;
    const [a, b] = side === 0 ? [grid.x[s], grid.x[s] + h / 2] : [grid.x[s + 1] - h / 2, grid.x[s + 1]];
    const w = A.at(a) > 0 && A.at(b) > 0 ? A.resistance(a, b) : NaN;
    return w;
  };
  const shares = (s) => {
    let a = half(s, 0), b = half(s, 1);
    if (!(Number.isFinite(a) && Number.isFinite(b) && a + b > 0)) {
      const h = grid.segLength[s];
      a = A.integral(grid.x[s], grid.x[s] + h / 2);
      b = A.integral(grid.x[s + 1] - h / 2, grid.x[s + 1]);
    }
    return a / (a + b);
  };
  const addSeries = (label, g, p) => {
    let a = series.get(label);
    if (!a) series.set(label, (a = new Float64Array(N)));
    a[g] += p;
  };

  const moving = state.status === 'stepped', visit = (c, terms) => {
    if (!terms.dissipated) return;
    const p = terms.dissipated, info = partOf(c);
    let part = parts.get(info.key);
    if (!part) parts.set(info.key, (part = { info, power: 0, members: info.group ? new Map() : null }));
    part.power += p;
    if (part.members) {
      const s = speciesOfRow(c.ends[0].row), name = s >= 0 && s < species.length ? nameOf(s) : c.id;
      part.members.set(name, (part.members.get(name) ?? 0) + p);
    }
    // along x: over its support
    const label = mechLabel(info), sup = c.support;
    if (!sup.length) {
      const x = xOfSheet(c), k = `${x}|${info.key}`;
      const sh = sheets.get(k) ?? { x, info, power: 0 };
      sh.power += p;
      sheets.set(k, sh);
      return;
    }
    if (sup.length === 2 && sup[1][0] === sup[0][0] + 1 && grid.segLength[sup[0][0]] > 0) {
      const s = sup[0][0], pa = p * shares(s), pb = p - pa;
      at[s] += pa; at[s + 1] += pb;
      addSeries(label, s, pa); addSeries(label, s + 1, pb);
      return;
    }
    let wsum = 0;
    for (const [, w] of sup) wsum += w;
    let left = p;
    sup.forEach(([g, w], k) => {
      const q = k === sup.length - 1 ? left : (p * w) / wsum;
      left -= q;
      at[g] += q;
      addSeries(label, g, q);
    });
  };
  const book = moving ? channelBook(model, state, visit) : ledger(model, state, visit);
  need(moving || book.ok, `dissipation: ${book.reason?.replace(/^ledger: /, '')}`);
  const energies = energyBook(model, state, partOf, { placeOf, placeName, placeLabel, mechLabel, pretty, nameOf, regionName }, unit);

  // a box with no volume (a doubled node's, at a face) holds nothing a support puts there; any power
  // it did get would be a sheet at its x
  const volume = Array.from(grid.vol), density = new Array(N).fill(0);
  for (let g = 0; g < N; g++) {
    if (volume[g] > 0) density[g] = at[g] / volume[g];
    else if (at[g] !== 0) {
      const k = `${grid.x[g]}|node ${g}`;
      sheets.set(k, { x: grid.x[g], info: { what: `at x = ${grid.x[g]} m`, mechanism: 'other', record: `node ${g}`, region: regionName(grid.nodeRegion[g]), at: 'region' }, power: at[g] });
    }
  }
  const byMechanism = new Map(), byPlace = new Map();
  const partList = [...parts.values()].map(({ info, power, members }) => {
    const { key, what, at: where, group, ...fields } = info;
    const label = `${what} ${placeLabel(info)}`;
    const mk = mechLabel(info);
    const m = byMechanism.get(mk) ?? { label: mk, mechanism: info.mechanism, ...(info.species !== undefined && { species: info.species }), ...(info.equation !== undefined && { equation: info.equation }),
      ...(info.coupled !== undefined && { coupled: info.coupled }), at: where, power: 0,
      density: Array.from(series.get(mk) ?? new Float64Array(N), (v, g) => (volume[g] > 0 ? v / volume[g] : 0)) };
    m.power += power;
    byMechanism.set(mk, m);
    const pk = placeOf(info), kind = info.region !== undefined ? 'region' : info.interface !== undefined ? 'interface' : info.contact !== undefined ? 'contact' : 'port';
    const pl = byPlace.get(pk) ?? { label: placeName(info), at: kind, power: 0 };
    pl.power += power;
    byPlace.set(pk, pl);
    return {
      label, ...fields, power,
      ...(members && { species: [...members.keys()], members: [...members].map(([s, q]) => ({ species: s, power: q })) }),
    };
  });
  const { stored, out, run } = energies, total = book.dissipation;
  return {
    total, unit,
    input: book.input, out: out ?? terminalWork(model, state, book.out), stored, ties: book.ties,
    ...(moving ? { residual: sum(book.input) - total - book.ties - sum(out) - stored.total, scale: book.scale + out.reduce((a, x) => a + Math.abs(x.electrical) + Math.abs(x.chemical), 0) + stored.parts.reduce((a, x) => a + Math.abs(x.power), 0) }
      : { residual: book.residual, scale: book.scale }),
    parts: partList,
    byMechanism: [...byMechanism.values()],
    byPlace: [...byPlace.values()],
    profile: {
      x: Array.from(grid.x), volume, density,
      // (a sheet: a part's power at a point, with the part's own fields, so it's found as a part is)
      sheets: [...sheets.values()].map(({ x, info, power }) => {
        const { key, what, at: where, group, ...fields } = info;
        return { x, label: `${what} ${placeLabel(info)}`, ...fields, place: placeName(info), power };
      }),
    },
    run,
  };
}
const sum = (list, k = 'power') => list.reduce((a, x) => a + x[k], 0);

// The stores' side of a moving state's book, and its run's (energy.js, whose entries these name): stored
// and out at the state, or nothing taken up at a steady one, whose out is ledger's; run, the energies since
// the run began, empty at a steady state (it starts the next run).
function energyBook(model, state, partOf, names, unit) {
  const { spec } = model, { entries } = energyPlan(model), e = state.energy ?? null;
  const { placeOf, placeName, placeLabel, mechLabel, pretty, nameOf, regionName } = names;
  // (a surface's species are the electrode's own, past the device's: names.js)
  const onSurface = [...(spec.faces ?? []), ...(spec.ports ?? [])].flatMap((q) => q.surface ?? []);
  const called = (s) => (s < spec.species.length ? nameOf(s) : onSurface.find((q) => q.index === s).name), shown = (s) => (s < spec.species.length ? pretty(s) : called(s));
  const of = (kind) => entries.flatMap((x, k) => (x.kind === kind ? [[x, k]] : []));
  // a store as a page names it: what it is, where, and of which species
  const storeOf = ({ record }) => {
    const [kind, ...rest] = record.record.split(':'), tail = rest.join(':'), id = /^[A-Za-z]+/.exec(record.id)[0], s = record.of === 'species' ? speciesAt(model, record.row) : -1;
    const place = kind === 'region' || kind === 'segments' ? { region: regionName(+tail) } : kind === 'face' ? { interface: spec.faces[+tail].name } : kind === 'contact' ? { contact: tail } : { port: tail };
    const named = (store, what, species) => ({ key: `${store}|${what}|${placeOf(place)}`, label: `${what} ${placeLabel(place)}`, store, ...(species && { species: called(s) }), ...place });
    if (kind === 'segments') return named('field', 'electric field');
    if (id === 'diffuse') return named('capacitor', 'diffuse layer');
    if (record.of !== 'species') return named('capacitor', id === 'innerC' ? 'inner plane\'s capacitance' : id === 'face' ? 'dipole step' : id === 'plate' || id === 'pcap' ? 'plate' : 'capacitance');
    if (id === 'surface') return named('capacitor', 'electrode\'s charge');
    return named('chemical', kind === 'region' ? pretty(s) : `${shown(s)} on the surface`, true);
  };
  const storedOf = (v, k) => {
    const parts = new Map();
    for (const [x, j] of of('stored')) {
      const { key, ...fields } = storeOf(x), q = parts.get(key);
      if (q) q[k] += v[j]; else parts.set(key, { ...fields, [k]: v[j] });
    }
    // (a dipole step that nothing crossed isn't a store)
    const list = [...parts.values()].filter((q) => q.store !== 'capacitor' || !q.label.startsWith('dipole step') || q[k] !== 0);
    return { total: sum(list, k), parts: list };
  };
  const outOf = (v, k) => model.terminals.map(({ name }, t) => {
    const { electrical, chemical } = energyPlan(model), el = v[electrical[t]], ch = v[chemical[t]];
    return { terminal: name, [k]: el + ch, electrical: el, chemical: ch };
  });
  const time = state.time ?? 0, joules = { 'W/m²': 'J/m²', 'W/m': 'J/m', W: 'J' }[unit];
  const v = e?.run ?? new Float64Array(entries.length), kept = e?.stored ?? v, jump = e?.jump ?? 0;
  const parts = new Map(), byMechanism = new Map(), byPlace = new Map();
  const into = (map, key, fields, energy) => { const q = map.get(key); if (q) q.energy += energy; else map.set(key, { ...fields, energy }); };
  for (const [x, j] of of('loss')) {
    const info = partOf(x.record), { key, what, at, group, ...fields } = info, s = speciesAt(model, x.record.ends[0].row);
    into(parts, key, { label: `${what} ${placeLabel(info)}`, ...fields, ...(group && { species: [], members: [] }) }, v[j]);
    if (group) { const q = parts.get(key); q.species.push(nameOf(s)); q.members.push({ species: nameOf(s), energy: v[j] }); }
    into(byMechanism, mechLabel(info), { label: mechLabel(info), mechanism: info.mechanism, ...(info.species !== undefined && { species: info.species }), ...(info.equation !== undefined && { equation: info.equation }), ...(info.coupled !== undefined && { coupled: info.coupled }), at }, v[j]);
    into(byPlace, placeOf(info), { label: placeName(info), at }, v[j]);
  }
  // (what a jump of the drive lost: in no channel of the device, whatever the charge crossed at once; a jump
  // that moved no charge, a current's, loses round-off)
  if (jump > 1e-12 * (e?.scale ?? 0)) {
    into(parts, 'jump', { label: 'lost at once, in a jump of the drive', mechanism: 'jump' }, jump);
    into(byMechanism, 'jump', { label: 'lost at once, in a jump of the drive', mechanism: 'jump', at: 'circuit' }, jump);
    into(byPlace, 'circuit', { label: 'the circuit', at: 'circuit' }, jump);
  }
  const run = { from: e ? e.from : time, to: time, unit: joules, total: sum([...parts.values()], 'energy'),
    input: of('input').map(([x, j]) => ({ work: x.key.slice('input|'.length), energy: v[j] })), out: outOf(v, 'energy'), stored: storedOf(kept, 'energy'),
    stepError: of('stored').reduce((a, [, j]) => a + v[j] - kept[j], 0), ties: of('tie').reduce((a, [, j]) => a + v[j], 0) };
  return {
    run: { ...run, residual: sum(run.input, 'energy') - run.total - run.ties - sum(run.out, 'energy') - run.stored.total - run.stepError, scale: e?.scale ?? 0,
      parts: [...parts.values()], byMechanism: [...byMechanism.values()], byPlace: [...byPlace.values()] },
    ...(state.status === 'stepped' ? { out: outOf(e.power, 'power'), stored: storedOf(e.power, 'power') } : { stored: { total: 0, parts: [] } }),
  };
}
const speciesAt = ({ layout: L }, row) => (row < L.n ? L.species[row] : L.readbacks[row - L.n].species);



