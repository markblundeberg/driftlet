// Features → fact records. Each built-in feature instance of a normalised definition (a region's
// material, its segments, a face, a contact, a port, a bulk reaction in a region) compiles to one record
// in this schema:
//
//   record = { id, unknowns, channels, stores, holds, ties, face?, closures? }
//   unknown = { key, block, kind, species?, node?, gauge, chem? }
//     key: a stable physical key ('phi@g', 'eta@g:i', 'face@f:D', 'face@f:N:i', …);
//     block: the geometric block it lives in ('n<g>' a node, 'f<f>' a face; null for a level
//       only a hold gives, a reservoir outside the device);
//     kind: 'level' (η_i, its row the species balance), 'phi' (φ̂, its row Gauss), 'V' (a
//       terminal's voltage, V̂, where it's driven by a current or through a resistance: its row the
//       terminal's current, its record naming the terminal), 'state' (a gate's fraction: its row
//       its own, a rate row with storage, conserving nothing and holding no charge), or an
//       algebraic slot ('D', 'flux', 'rate', 'velocity', 'compression': its row written by its one
//       owner); global: true puts it in no block (the operator's border: a region's compression);
//     gauge: its shift per unit of the electrical gauge (φ̂ + s, η_i + z_i·s): 1, z_i or 0. This
//       is the one place z is declared: a store's charge and a terminal's are derived from it;
//     chem: the species whose reference shift moves it by one unit (η_i), if any.
//   input = { terms: [[key, w]], constant, drive: [[terminal, w]], applied: [[terminal, w]],
//             refs: [[species, w]], activities: [[storeId, w]] }: an affine physical input,
//     Σ w·u + constant + Σ w·V̂_t (a terminal's V̂ the drive's where held, else its 'V' unknown's;
//     applied: what's driven at a current- or resistance-driven terminal, I/F or the source's V̂)
//     (V̂_t = V_t/V_T). refs names the reference terms in the constant: under a shift λ_i of
//     species i's reference (μ°_i/RT and every level of i move by λ_i) the constant moves by
//     Σ w·λ_species. activities borrows a store's activity input (its ζ) by the store's id, so a
//     flux or a reaction never rebuilds ζ = η − zφ̂ − μ°/RT: the store builds it, once.
//   channel = { id, carries: 'species' | 'charge' | 'state', secondLaw, nu: [[key, ν]], support, slot?, law?,
//               params?, inputs?, work?, group?, bounds?, cut? }
//     cut: { L, R }, a segment's link cut by a held window's edge (cutLink), each end's edge x or
//       null at its node: probe.js's patch test, whose premise is the nodes' c, skips it;
//     secondLaw: its kind, declared, each with its own check (probe.js
//       byKind): 'dissipative' (a passive species channel with a law: r·A ≥ 0, zero only at
//       A = 0; a coupled group's together), 'store' (a charge channel with a law, a displacement:
//       its Jacobian on its endpoints symmetric, by duals), 'tie' (an ideal link, a slot with no
//       law: layout's conjugacy), 'driven' (by a declared reservoir: names its work; a
//       terminal's current source among them),
//       'modulating' (a gate: a state's channel, one endpoint, no affinity, bounds [lo, hi] on its state held and
//       a nonnegative conductance). Compile refuses an undeclared one, and one whose kind
//       contradicts what it is;
//     nu: signed endpoints, + produced: on balance rows (an η key) or Gauss rows (a φ̂ key). An
//       endpoint on a held key is a terminal endpoint: its share goes to that terminal's
//       readback, the held box's completed balance;
//     reservoir: [[terminal, ν]], endpoints on a terminal's applied level (a source's voltage, for
//       a series resistance's affinity), with no row;
//     slot: the unknown that carries its rate (a multiplier, whose row is its tie; or a rate with
//       its own row, its law);
//     law, params, inputs: its constitutive rate (constitutive.js). A law that names its
//       affinity input (law.affinity) has it checked at compile against −Σν·level over the
//       channel's own endpoints, held levels included: the reservoir's level is declared once,
//       by its hold, and a flux that reads another can't compile;
//     work: what does a non-passive species channel's work ({ by: 'drive' | 'light' | 'pump' |
//       'flow' | 'pressure', name }); without it a species channel is passive, its rate vanishing with
//       its affinity. A light's channel (a constant rate, the light's), a flow's (advection, sgFlow) and
//       what a Maxwell–Stefan mixture's volume flow carries (its work the closure's pressure's) are driven.
//       A bare passive: false is refused;
//     affinityConstant: a constant in its affinity, −Σν·level + it (a reaction's fixed participants'
//       share, −Σν·μ/RT: a solid, the solvent, a gas at its μ; ties.js adds a shared tie's offset);
//       its law's affinity input carries the same constant (layout.js checks it);
//     fixed: { a, name }, a reaction's fixed participants (a = that constant), which the second
//       law's ledger books as the reservoir's work, r·a·RT (probe.js ledger);
//     generation: true on a bulk mass-action reaction fed by its fixed participants alone, every
//       other participant on one side (photon = e⁻ + h⁺ from a photon reservoir: 1.x's generation),
//       its rate linear in params[0]; steady.js's light homotopy ramps it with the lights;
//     scale: the cross-section its per-area rate acts through (1 planar): a segment's effective area,
//       its length over ∫dx/A, a face's or a contact's A there; its ν is scattered times it, its
//       affinity is its ν's (layout.js). A store at a face takes A in its parameters instead;
//     group: channels of one record sharing a group are one coupled process (a segment's
//       Maxwell–Stefan mixture, stefan.js; its eddy mixing): their rates and affinities pass the second law together (a
//       positive-semidefinite dissipation), never each alone.
//   store = { id, of: 'species' | 'charge' | 'state', row?, gauss?, box, measure, law, params, inputs,
//             seed?, terminal? }
//     row: the balance row whose storage it is (an amount, mol/m²); gauss: the Gauss row its
//     charge sits in. Its charge per amount is derived, never declared: its row's gauge weight
//     for a species, 1 for an amount of charge (mol/m² of charge: a fixed charge, a plate's).
//     terminal: a plate's charge, which is that terminal's (its current's displacement part is
//     d/dt of the terminal's stores). seed: its amount at the start where the definition
//     prescribes one (c0 × the box), NaN where it doesn't.
//   hold = { key, terminal, level } | { key, terminal, neutral: true }: a held level is not an
//     unknown. level: the value of a declared level (η_i, or φ̂) set by the drive alone (an input
//     with no terms: a contact's ladder slid by its terminal's V); the key is removed from the
//     layout and every input reading it reads the drive. neutral: φ̂ stays an unknown, its row
//     the box's charge (a neutrality row built by the assembler from the box's charge stores) in
//     place of Gauss. Either way the box's physical row (the species balance, or Gauss) becomes
//     the terminal's readback: what the terminal supplies (a species' flux, a plate's charge) is
//     the held box's completed balance, every channel and store at it, computed from the same
//     records, never a multiplier slot.
//   tie  = { slot, inputs: [input] }: the slot's own row ties two internal quantities (equal
//     levels across a face, a φ̂ jump by a dipole); the slot is a multiplier channel's, and the
//     tie must be that channel's affinity (checked at compile).
//
//   closure = { slot, stores: [[storeId, w]], constant, terms?: [[key, w]], free }: the slot's row is
//     Σ w·amount + Σ w·u + constant over one box's species stores (a Maxwell–Stefan mixture's volume:
//     Σ v̄_k n_k = vol·(1 + ε), over v̄_max; terms the region's compression ε where it has one); the
//     slot is a velocity unknown of the record ('velocity': a segment's volume-averaged velocity,
//     which the flow's channels read) or its compression ('compression', global: in no block);
//     free, the store whose amount a start's closure sets (start.js, step-start.js).
//
//   face = { index, name, structure, planes, gaps, block, unknowns: [entry] }: a face's record
//     says what the face is (its normalised cross-section, definition.js) and lists the face's
//     unknowns, each entry { key, kind, species?, planes, secondLaw, tie }: kind 'D' or 'flux' (a
//     tie's multiplier: the displacement, a linked species' flux), or, once ties.js shares a tie,
//     'phi' or 'level' (the shared unknown, L's key, with alias: R's, offset and readback: each
//     side's terms); planes, the planes it sits on; secondLaw, its kind (today every one a 'tie');
//     tie, 'multiplier' or 'shared'. layout.js resolves the list (each entry's slot, the stores its
//     row books, refusing one outside the face's block); nothing downstream reads a face otherwise.
//
// Units: balance rows mol/(m²·s), Gauss rows mol/m² (charge/F), amounts mol/m², levels in RT; through
// a cross-section (definition.js geometry) totals: mol/s, mol, a channel's rate per area times its scale.
// Nothing outside this file reads a feature's kind: every pass reads these roles.
import { FARADAY, EPS0 } from './constants.js';
import { sg, sgFlow, mixing, linear, massAction, srh, srhStat, auger, ideal, constant, source, butlerVolmer, marcus, saturating, hhGate, gated } from './constitutive.js';
import { crossSection } from './grid.js';
import { maxwellStefan, volumeFlux } from './stefan.js';
import { diffuseExcess, diffuseCharge, diffuseUnits } from './diffuse.js';
import { coverageStore, adsorptionRate, sited } from './adsorption.js';
import { hopRate, hopTable, tableStore, vacant } from './host.js';
import { butlerVolmerDrawn, marcusDrawn, drawnOnSites } from './draw.js';
import { statStore, sgStat, sgExcess, inConcentrations, KIND } from './statistics.js';
import { gradedAt, profileAt, c0At } from './definition.js';

export const key = {
  phi: (g) => `phi@${g}`,
  eta: (g, i) => `eta@${g}:${i}`,
  amount: (g, i) => `amount@${g}:${i}`,
  faceD: (f) => `face@${f}:D`,
  faceN: (f, i) => `face@${f}:N:${i}`,
  terminalV: (side) => `V@${side}`,
  gate: (f, k) => `gate@${f}:${k}`,
  plane: (f, side) => `plane@${f}:${side}`,
  inner: (f, side) => `inner@${f}:${side}`,
  adsorbate: (f, side) => `ads@${f}:${side}`,
  faceSurface: (f, s) => `fsurf@${f}:${s}`,
  velocity: (s) => `vel@${s}`,
  compression: (r) => `compress@${r}`,
  lambda: (g) => `lam@${g}`,
  pressure: (r) => `pres@${r}`,
  outside: (side, i) => `out@${side}:${i}`,
  portOutside: (name, i) => `port@${name}:${i}`,
};

const affine = (terms, constant = 0, drive = [], refs = []) => ({ terms, constant, drive, refs });
const activity = (storeId) => ({ activities: [[storeId, 1]] });

// A region's material: φ̂ and each present species' η at every node, the species' stored amounts
// (with their charge in Gauss) and the fixed charge. A conductor's: its carrier's η at each node,
// nothing stored, no φ̂ (its segments ohmic, its charge only at a charged face). The store's input is the species' activity
// input, ζ = η − zφ̂ − μ°/RT, built here and only here.
function material(spec, r) {
  const { grid, regions, materials, species, RT } = spec;
  const reg = regions[r], mat = materials[reg.material];
  const unknowns = [], stores = [];
  if (mat.conductor) {
    // a conductor: its carrier's level at each node, nothing stored, no φ̂ (φ undefined inside)
    const i = mat.conductor.species;
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) unknowns.push({ key: key.eta(g, i), block: `n${g}`, kind: 'level', species: i, node: g, gauge: species[i].z, chem: i });
    // a host's inserted species: its level and its lattice's amount c_max·vol·θ(ζ), ζ = η − μ°/RT
    // (host.js; neutral, φ-free: no Gauss row)
    for (const [j, q] of mat.inserted ?? []) {
      for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
        const vol = grid.vol[g];
        unknowns.push({ key: key.eta(g, j), block: `n${g}`, kind: 'level', species: j, node: g, gauge: 0, chem: j });
        stores.push({ id: key.amount(g, j), of: 'species', row: key.eta(g, j), box: g, measure: vol, ...(q.table ? { law: tableStore, params: [q.cMax * vol, ...q.table] } : { law: coverageStore, params: [q.cMax * vol, q.g] }),
          seed: vol * reg.c0[j], inputs: [affine([[key.eta(g, j), 1]], -mat.mu0[j] / RT, [], [[j, -1]])] });
      }
    }
    return { id: `region:${r}`, unknowns, channels: [], stores, holds: [], ties: [] };
  }
  const base = mat, channels = [], closures = [], plan0 = base.ms && mixturePlan(spec, r);
  for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
    const block = `n${g}`, vol = grid.vol[g], mat = gradedAt(base, reg, grid.x[g]); // (a graded region's μ° and c_ref at the node)
    // (a φ-free material, strictly neutral with only neutral species, has no φ̂: its stores book no charge)
    if (!mat.phiFree) unknowns.push({ key: key.phi(g), block, kind: 'phi', node: g, gauge: 1 });
    species.forEach((sp, i) => {
      if (!mat.present[i]) return;
      // (the free species at the box whose closure is the region's compression's row, a border row: its level
      // beside it in the border. In the matrix's frame, at an equilibrium, that level enters nothing but its
      // closure, its balance rows' slopes on it rounding, and an interior pivot on it fails, the
      // electrolyte's impedance at ω = 0 a singular Schur complement. A solvent that alone takes room is
      // still so in the volume frame, its own flux 0; and a liquid's λ̃ there goes beside them, below)
      const beside = !!mat.ms && plan0?.compression && g === grid.regionEnd[r] && i === plan0.free(g);
      unknowns.push({ key: key.eta(g, i), block, kind: 'level', species: i, node: g, gauge: sp.z, chem: i, ...(beside && { global: true }) });
      // a species under a statistics model (statistics.js): its amount vol·c_a(ζ of the model's
      // species), its inputs the model's ζ rotated to start at its own (layout's Maxwell check reads
      // the first), the model's stores one group for the probe
      const k = mat.modelOf?.[i] ?? -1;
      if (k >= 0) {
        const md = mat.models[k], a = mat.slotOf[i], m = md.species.length;
        stores.push({
          id: key.amount(g, i), of: 'species', row: key.eta(g, i), ...(!mat.phiFree && { gauss: key.phi(g) }), box: g, measure: vol, statistic: `stat@${g}:${k}`,
          law: statStore, params: [vol, a, ...modelAt(md, mat)], seed: vol * c0At(reg, i, grid.x[g]),
          inputs: Array.from({ length: m }, (_, q) => zetaAt(spec, g, md.species[(a + q) % m], mat)),
        });
        return;
      }
      stores.push({
        id: key.amount(g, i), of: 'species', row: key.eta(g, i), ...(!mat.phiFree && { gauss: key.phi(g) }),
        box: g, measure: vol, law: ideal, params: [vol * mat.cRef[i]], seed: vol * c0At(reg, i, grid.x[g]),
        inputs: [zetaAt(spec, g, i, mat)],
      });
    });
    // a Maxwell–Stefan mixture's closure (definition.js maxwellStefanOf), Σ v̄_k n_k = vol·(1 + ε), a row
    // per box but a reservoir's (mixturePlan, below), in the amount of the species taking the most
    // room (over v̄_max); the row of the volume-averaged velocity on one of the box's segments, or of
    // the region's compression ε
    const plan = mat.ms && mixturePlan(spec, r);
    if (plan?.closes(g)) {
      const { list, closure: { volumes, scale: vn } } = mat.ms, slot = plan.slot(g);
      if (slot.startsWith('vel@')) unknowns.push({ key: slot, block, kind: 'velocity', node: g, gauge: 0 });
      // (flow: its free species alone takes room, so its balance is fed by the velocity alone: carriesPressure)
      closures.push({
        slot, stores: list.flatMap((k, q) => (volumes[q] !== 0 ? [[key.amount(g, k), volumes[q] / vn]] : [])), constant: -vol / vn,
        ...(plan.compression && { terms: [[plan.compression, -vol / vn]] }), free: key.amount(g, plan.free(g)),
        ...(volumes.filter((x) => x !== 0).length === 1 && { flow: true }),
      });
    }
    // a liquid's closure's pressure λ̃ at the node (lambdaTerm), its row a relation (a closure with no
    // free species: the start sets λ̃, not an amount): uniform mechanical pressure, λ̂ = p̂ − c_T, written
    // with the box's closure (Σ v̄_k n_k = vol·(1 + ε)) taken out, Σ_k (v̄_max − v̄_k)·n_k + vol·(1 + ε) +
    // vol·λ̃ = vol·p̃ (p̃ = v̄_max·p̂: the region's, a border unknown, where an end is open; where none is,
    // the ambient pressure, its solvent's pure liquid's p̂ = 1/v̄_solvent (closure.ambient, definition.js:
    // a molar level is then its full potential in the dilute limit, as a bath()'s is), ε keeping the
    // volume; 0, the levels' reference, in a liquid with no solvent known). (Written as v̄_max·Σn + vol·λ̃ = vol·p̃,
    // its λ̃ coefficient at fixed levels would be vol − Σ v̄_k n_k = −ε·vol, nothing: moving λ̃ moves the
    // stores by what its own term gains, and the dilute limit's linear solves fail; this one's is
    // vol·Σ φ_k v̄_k/v̄_max, the solvent of v̄_max dropping out.)
    // At a reservoir's box, whose levels are all held, its closure Σ v̄_k n_k = vol instead, and at the
    // first reservoir that relation is p̃'s row (mixturePlan)
    if (plan?.liquid) {
      const { list, closure: { volumes, scale: vn, ambient } } = mat.ms, lam = key.lambda(g);
      const rest = list.flatMap((k, q) => (volumes[q] !== vn ? [[key.amount(g, k), vn - volumes[q]]] : []));
      unknowns.push({ key: lam, block, kind: 'pressure', node: g, gauge: 0 });
      const relation = (slot) => ({ slot, stores: rest.length ? rest : [[key.amount(g, list[0]), 0]], constant: plan.pressure ? vol : vol * (1 - ambient),
        terms: [[lam, vol], ...(plan.pressure ? [[plan.pressure, -vol]] : []), ...(plan.compression ? [[plan.compression, vol]] : [])], free: null });
      if (plan.reservoir(g)) {
        closures.push({ slot: lam, stores: list.flatMap((k, q) => (volumes[q] !== 0 ? [[key.amount(g, k), volumes[q] / vn]] : [])), constant: -vol / vn, free: null });
        if (plan.anchor === g) closures.push(relation(plan.pressure));
      } else closures.push(relation(lam));
    }
    const fixed = reg.fixedProfile ? profileAt(reg.fixedProfile, grid.x[g]) : reg.fixedCharge;
    if (fixed !== 0) {
      stores.push({ id: `fixed@${g}`, of: 'charge', gauss: key.phi(g), box: g, measure: vol, law: constant, params: [vol * fixed / FARADAY], inputs: [] });
    }
  }
  const plan = base.ms && mixturePlan(spec, r);
  if (plan?.compression) unknowns.push({ key: plan.compression, block: null, kind: 'compression', gauge: 0, global: true });
  if (plan?.pressure) unknowns.push({ key: plan.pressure, block: null, kind: 'pressure', gauge: 0, global: true });
  return { id: `region:${r}`, unknowns, channels, stores, holds: [], ties: [], ...(closures.length && { closures }) };
}

// A Maxwell–Stefan region's closures and velocities (stefan.js). Each segment s (nodes s, s + 1) carries
// the volume-averaged velocity vel@s, and each box but a reservoir's (an end whose contact holds every
// species, definition.js mixtureEnds: 'open') keeps its closure: summed with v̄ over its balances,
// the closure makes v step across the box by the volume its sources make, one first-order equation
// per box, the closure the velocity's row. Counting, a region has one row too many, square, or one
// too few as no, one or two of its ends are open:
//   - one open end (Stefan's tube, its top a reservoir): each closure takes the segment on the open
//     side's other way (toward the closed end), so v is set at the closed end;
//   - two open ends: the first segment carries none (v = 0 there: equal pressures at the two
//     reservoirs, no viscous drag modelled), so v = 0 throughout (a volume source there is refused);
//   - none (a sealed cell, a plating cell, a membrane-bounded tube): the last box's closure is the
//     region's compression's, ε in Σ v̄c = 1 + ε at every box of the region (one global unknown):
//     every species stays conserved, and ε stays 0 wherever the ends' volume fluxes agree; for a gas
//     1 + ε is the pressure ratio p/p₀.
// A liquid's closure's pressure (liquid: closure volumes; lambda: λ̃ at each node, features' material):
// each node's λ̃ by its relation v̄_max·Σn + vol·λ̃ = vol·p̃ (uniform mechanical pressure), but a
// reservoir's (reservoir(g): an open end's node) by its box's closure. pressure: the region's p̃, a
// border unknown where an end is open, its row the first reservoir's relation (anchor); with no open
// end p̃ is the ambient pressure, v̄_max/v̄_solvent (the cell filled at it: closure.ambient, 0 where the
// liquid has no solvent known), and ε keeps the volume as for a gas (warned past 1e-6: a liquid doesn't
// compress). With two open ends the second reservoir's
// relation is left out: definition.js mixtureEnds refuses two reservoirs whose levels give two
// pressures.
// free(g): the species a start's closure sets at box g (start.js tier 6, step-start's projection):
// the matrix, unheld there, or the unheld neutral species taking the most room by its c0, v̄·c0
// (a charged one only where no neutral one is free).
const plans = new WeakMap();
export function mixturePlan(spec, r) {
  const reg = spec.regions[r];
  if (!plans.has(reg)) plans.set(reg, buildPlan(spec, r));
  return plans.get(reg);
}
function buildPlan(spec, r) {
  const { grid, regions, materials, contacts, ports } = spec, reg = regions[r], ms = materials[reg.material].ms;
  const g0 = grid.regionStart[r], g1 = grid.regionEnd[r], openL = reg.mixtureEnds?.left === 'open', openR = reg.mixtureEnds?.right === 'open';
  const closes = (g) => g >= (openL ? g0 + 1 : g0) && g <= (openR ? g1 - 1 : g1);
  const liquid = carriesPressure(ms);
  const compression = !openL && !openR ? key.compression(r) : null, pressure = liquid && (openL || openR) ? key.pressure(r) : null;
  const slot = (g) => (openL && !openR ? key.velocity(g - 1) : g < g1 ? key.velocity(g) : compression);
  const reservoir = (g) => (openL && g === g0) || (openR && g === g1), anchor = openL ? g0 : openR ? g1 : -1;
  // (the segment s's velocity, or null where it carries none)
  const velocity = (s) => (openL && openR && s === g0 ? null : key.velocity(s));
  const held = (g, i) => (g === 0 && contacts.left.links[i].type !== 'blocked') || (g === grid.nNodes - 1 && contacts.right.links[i].type !== 'blocked') || ports.some((p) => p.region === r && p.links[i]?.held?.includes(g));
  // (neutral first, the matrix before any: a charged one's amount is its box's neutrality's too)
  const free = (g) => {
    if (ms.matrix >= 0 && !held(g, ms.matrix)) return ms.matrix;
    let best = -1, size = -Infinity;
    ms.list.forEach((k, q) => {
      if (!(ms.w[q] > 0) || held(g, k)) return;
      const c = c0At(reg, k, grid.x[g]), v = (spec.species[k].z === 0 ? 1e300 : 0) + ms.w[q] * (Number.isFinite(c) ? c : 0);
      if (v > size) { best = k; size = v; }
    });
    return best;
  };
  return { closes, slot, velocity, compression, liquid, pressure, reservoir, anchor, free };
}

// a statistics model's block at a node of a graded region: a Fermi–Dirac species' c_ref there
function modelAt(md, mat) {
  if (md.M[0] !== KIND.fermiHalf && md.M[0] !== KIND.fermiZero) return md.M;
  const M = Float64Array.from(md.M);
  M[2] = mat.cRef[md.species[0]];
  return M;
}

// species i's ζ = η − zφ̂ − μ°/RT at node g, in material mat; in a Maxwell–Stefan liquid less its
// share of the closure's pressure, (v̄_i/v̄_max)·λ̃ (lambdaTerm)
function zetaAt(spec, g, i, mat) {
  return affine([[key.eta(g, i), 1], ...(mat.phiFree ? [] : [[key.phi(g), -spec.species[i].z]]), ...lambdaTerm(g, i, mat)], -mat.mu0[i] / spec.RT, [], [[i, -1]]);
}

// A Maxwell–Stefan liquid's level is the species' full potential: its store reads ζ = η − zφ̂ − μ°/RT −
// v̄_i·λ̂, λ̂ = p̂ − c_T the closure's pressure (RT units, mol/m³; p̂ the mechanical pressure over RT, c_T
// the node's total), so that μ_i = μ° + RT ln(c_i/c_ref) + z_iFφ − RT v̄_i c_T + v̄_i p, Flory–Huggins's
// at fixed T and p (stefan.js). Its unknown is λ̃ = v̄_max·λ̂ at each node (dimensionless), its row
// mixturePlan's. [[lam@g, −v̄_i/v̄_max]] for species i of such a node, else none (a gas's levels are
// its full potentials already: λ̂ = 0 at p = RT c_T)
function lambdaTerm(g, i, mat) {
  const ms = mat.ms;
  if (!carriesPressure(ms)) return [];
  const q = ms.list.indexOf(i);
  return q >= 0 && ms.w[q] !== 0 ? [[key.lambda(g), -ms.w[q] / ms.closure.scale]] : [];
}
// A liquid (a closure of volumes) that is strictly neutral (definition.js ms.pressure: epsr 0, where the
// pressure is uniform; in a resolved charged layer it would carry the Maxwell stress, not built). Where
// one species alone takes room (a solvent, every solute of v̄ 0), λ̂ moves that one's level alone, every
// other's already its full potential (their v̄ 0), its osmotic share −RT v̄_S c_T (van 't Hoff's at a
// port, a face or a reaction). Its amount is the closure's, so its balance reads the volume-averaged
// velocity alone, a row whose terms vanish at the solution: the λ̃ rows' rounding leaves δv ~1e-21
// where v is exactly 0, and the row's floor, rtol of those same terms, never passes. Its closure says
// so (flow: true), and row-floor.js lends that row the velocity's resolution by the other rows
function carriesPressure(ms) {
  return !!ms && ms.pressure === true;
}

// A segment's link for species i cut by a held window's edge (segments, above): Scharfetter–Gummel
// (ideal, under a model, or with a flow) between the points pL, pR, each the node or the edge (cut.L
// or cut.R, held there at the held node's level). At a point p, t = (p − x_L)/h: φ̂_p = (1 − t)φ̂_L +
// t·φ̂_R, μ° and c_ref read there (graded), and a held species' ζ = η_held − zφ̂_p − μ°(p)/RT; a
// model's other species' ζ, held there too or interpolated between the nodes.
function cutLink(spec, reg, base, g, i, cut, heldAt, A) {
  const { grid, species, RT } = spec, z = species[i].z, L = g, R = g + 1, xL = grid.x[L], h = grid.segLength[g];
  const pt = (side) => {
    const p = cut[side] ?? (side === 'L' ? grid.x[L] : grid.x[R]), t = (p - xL) / h;
    return { p, t, mat: gradedAt(base, reg, p), node: side === 'L' ? L : R, cut: cut[side] !== undefined };
  };
  const a = pt('L'), b = pt('R'), d = b.p - a.p, mid = gradedAt(base, reg, 0.5 * (a.p + b.p));
  const phiAt = (q, w) => (base.phiFree ? [] : [[key.phi(L), w * (1 - q.t)], [key.phi(R), w * q.t]]);
  // ζ_j at a point: its node's (a store's own form), held there, or the nodes' interpolate
  const zeta = (q, j) => {
    if (!q.cut) return zetaAt(spec, q.node, j, gradedAt(base, reg, grid.x[q.node]));
    if (heldAt(g, q === a ? 'L' : 'R', j, q.p)) return affine([[key.eta(q.node, j), 1], ...phiAt(q, -species[j].z)], -q.mat.mu0[j] / RT, [], [[j, -1]]);
    const zl = zetaAt(spec, L, j, gradedAt(base, reg, grid.x[L])), zr = zetaAt(spec, R, j, gradedAt(base, reg, grid.x[R]));
    return affine([...zl.terms.map(([k, w]) => [k, w * (1 - q.t)]), ...zr.terms.map(([k, w]) => [k, w * q.t])], (1 - q.t) * zl.constant + q.t * zr.constant, [], [[j, -1]]);
  };
  const lnRho = Math.log(b.mat.cRef[i] / a.mat.cRef[i]);
  // the drift d = z(φ̂_pR − φ̂_pL) + Δ(μ°/RT) − ln ρ
  const drift = affine(base.phiFree ? [] : [[key.phi(L), z * (a.t - b.t)], [key.phi(R), z * (b.t - a.t)]], (b.mat.mu0[i] - a.mat.mu0[i]) / RT - lnRho);
  const e = [[key.eta(R, i), 1], [key.eta(L, i), -1]];
  // (through a cross-section: the cut's length over ∫dx/A, as grid.js's segArea)
  const scale = !A ? 1 : A.at(a.p) > 0 && A.at(b.p) > 0 ? d / A.resistance(a.p, b.p) : A.at(0.5 * (a.p + b.p));
  const base0 = { id: `sg@${g}:${i}`, carries: 'species', nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]], support: [[L, h / 2], [R, h / 2]], scale, cut: { L: cut.L ?? null, R: cut.R ?? null } };
  const k = mid.modelOf?.[i] ?? -1;
  if (k >= 0) {
    const md = mid.models[k];
    return {
      ...base0, secondLaw: 'dissipative', law: sgStat, params: [mid.D[i] / d, mid.slotOf[i], Math.exp(lnRho), ...modelAt(md, a.mat)],
      inputs: [...md.species.map((j) => zeta(a, j)), ...md.species.map((j) => zeta(b, j)), affine(e), drift],
    };
  }
  const zR = zeta(b, i);
  const ends = [zeta(a, i), { ...zR, constant: zR.constant + lnRho }];
  const flow = reg.velocity !== 0 ? { secondLaw: 'driven', work: { by: 'flow', name: `the flow in ${reg.name}` }, law: sgFlow, params: [(mid.D[i] / d) * a.mat.cRef[i], (reg.velocity * d) / mid.D[i]] }
    : { secondLaw: 'dissipative', law: sg, params: [(mid.D[i] / d) * a.mat.cRef[i]] };
  return { ...base0, ...flow, inputs: [...ends, affine(e), drift] };
}

// A region's segments: a Scharfetter–Gummel flux per mobile species and the displacement. SG's
// inputs borrow both ends' activities from their stores; its drift d = e + ζ_L − ζ_R is the
// same borrowing (z·Δφ̂ + Δμ°/RT, the levels cancelling at compile).
function segments(spec, r) {
  const { grid, regions, materials, species, RT } = spec;
  const mat = materials[regions[r].material];
  if (mat.conductor) {
    // ohmic: its carrier's flux N = σ·(μ̄_L − μ̄_R)/(z²F²h), in RT units g·(η_L − η_R), g = σRT/(z²F²h)
    const i = mat.conductor.species, z = species[i].z, channels = [];
    for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
      const h = grid.segLength[g], scale = grid.segArea[g];
      channels.push({
        id: `ohm@${g}`, carries: 'species', secondLaw: 'dissipative', nu: [[key.eta(g, i), -1], [key.eta(g + 1, i), 1]], support: [[g, h / 2], [g + 1, h / 2]], scale,
        law: linear, params: [(mat.conductor.sigma * RT) / (z * z * FARADAY * FARADAY * h)], inputs: [affine([[key.eta(g, i), 1], [key.eta(g + 1, i), -1]])],
      });
      // a host's inserted species hopping between the nodes' lattices (host.js)
      for (const [j, q] of mat.inserted ?? []) {
        if (!(mat.D[j] > 0)) continue;
        channels.push({
          id: `hop@${g}:${j}`, carries: 'species', secondLaw: 'dissipative', nu: [[key.eta(g, j), -1], [key.eta(g + 1, j), 1]], support: [[g, h / 2], [g + 1, h / 2]], scale,
          ...(q.table ? { law: hopTable, params: [(mat.D[j] * q.cMax) / h, ...q.table] } : { law: hopRate, params: [(mat.D[j] * q.cMax) / h, q.g] }), inputs: [activity(key.amount(g, j)), activity(key.amount(g + 1, j)), affine([[key.eta(g, j), 1], [key.eta(g + 1, j), -1]])],
        });
      }
    }
    return { id: `segments:${r}`, unknowns: [], channels, stores: [], holds: [], ties: [] };
  }
  const channels = [], reg = regions[r], base = mat;
  // A held window's edges between two nodes (definition.js portsOf: cuts): on that segment the held species'
  // link runs from the free node to the edge, at the held level there, φ̂ the segment's linear interpolate,
  // over the edge's distance d, not h. Snapped to the node past it, the window's current would be first order
  // in h; cut, a steady current into the window is second order on any grid. (A Maxwell–Stefan mixture's and
  // eddy mixing's coupled groups keep the node: their other species aren't held.)
  const cuts = new Map(); // `${g}:${i}` → { L?: x, R?: x, held: Set of the species held at that cut }
  for (const p of spec.ports ?? []) {
    if (p.region !== r) continue;
    p.links.forEach((l, i) => {
      for (const c of l?.cuts ?? []) {
        const k = `${c.seg}:${i}`, e = cuts.get(k) ?? {};
        e[c.side] = c.at;
        cuts.set(k, e);
      }
    });
  }
  // whether species j is held at that cut point too (a model's other species there are, or interpolate)
  const heldAt = (g, side, j, x) => cuts.get(`${g}:${j}`)?.[side] === x;
  const A = spec.geometry && spec.geometry.type !== 'planar' ? crossSection(spec.geometry) : null;
  for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
    const h = grid.segLength[g], L = g, R = g + 1, scale = grid.segArea[g]; // (its rates per area, through its effective cross-section)
    // (a graded region: D and ε at the segment's midpoint, μ° and c_ref at its ends)
    const mat = gradedAt(base, reg, 0.5 * (grid.x[L] + grid.x[R])), mL = gradedAt(base, reg, grid.x[L]), mR = gradedAt(base, reg, grid.x[R]);
    const epsHat = (mat.epsr * EPS0 * RT) / (FARADAY * FARADAY); // ε·RT/F²: D/F per unit Δφ̂·m
    // a Maxwell–Stefan mixture (stefan.js): one coupled group over every species, in place of each
    // one's own flux
    if (mat.ms) {
      // (its diffusion in the volume frame, Σ v̄_i J_i = 0, a liquid's as a gas's: the frame whose projection
      // drives each species by c_i∇(η_i + v̄_i·λ), λ the closure's pressure, which is what the ideal stores
      // mean under a closure (Flory–Huggins athermal mixing; stefan.js). The matrix's frame, the solvent's
      // potential from Gibbs–Duhem (Newman's), is a different thermodynamics from the solvent's own store:
      // its books would need the gap as 'flow' work at v = 0, and it would take the species of larger v̄ for
      // the solvent. A species that alone takes room has J ≡ 0 here (Σ v̄ J = v̄_i J_i = 0): no channel,
      // rather than one of rounding)
      const { list, D: Dm, w } = mat.ms, m = list.length, vel = mixturePlan(spec, r).velocity(g);
      const roomy = list.filter((_, q) => w[q] !== 0), still = roomy.length === 1 ? roomy[0] : -1;
      const params = (own) => [1 / h, m, own, 1, -1, ...w, ...list.map((k) => mL.cRef[k]), ...Dm];
      const inputs = list.flatMap((k) => {
        const e = [[key.eta(R, k), 1], [key.eta(L, k), -1]];
        return [activity(key.amount(L, k)), activity(key.amount(R, k)), affine(e), { terms: e, activities: [[key.amount(L, k), 1], [key.amount(R, k), -1]], constant: 0 }];
      });
      list.forEach((i, own) => {
        // its diffusion
        if (i !== still) channels.push({
          id: `ms@${g}:${i}`, carries: 'species', secondLaw: 'dissipative', group: `ms@${g}`, nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]],
          support: [[L, h / 2], [R, h / 2]], scale, law: maxwellStefan, affinity: { input: 4 * own + 2, sign: -1 }, params: params(own), inputs,
        });
        // what the lab's motion carries of it at the volume-averaged velocity (0 on a segment that carries
        // none): driven, its work summed over the species −u_ref·Σc̃Δη, with the levels the full potentials
        // (lambdaTerm) the discrete Gibbs–Duhem residual alone (with other levels it would carry v·Δλ too,
        // the share v̄_i·λ of each potential the levels don't show: 0 where v = 0, and for an ideal gas at
        // uniform c_T)
        channels.push({
          id: `adv@${g}:${i}`, carries: 'species', secondLaw: 'driven', work: { by: 'pressure', name: `the closure's, on the volume moving through '${reg.name}'` }, nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]],
          support: [[L, h / 2], [R, h / 2]], scale, law: volumeFlux, affinity: { input: 4 * own + 2, sign: -1 }, params: params(own),
          inputs: [...inputs, affine(vel ? [[vel, 1]] : [])],
        });
      });
    }
    species.forEach((sp, i) => {
      if (!mat.present[i] || !(mat.D[i] > 0) || mat.ms) return;
      const e = [[key.eta(R, i), 1], [key.eta(L, i), -1]];
      const cut = cuts.get(`${g}:${i}`);
      if (cut) { channels.push(cutLink(spec, reg, base, g, i, cut, heldAt, A)); return; }
      // under a statistics model: Scharfetter–Gummel in μ̄, the excess in its drift (statistics.js)
      // a graded c_ref: its ratio across the segment, ρ = c_ref,R/c_ref,L, in the drift (−ln ρ) and on
      // the right end's activity (+ln ρ), so that both ends' forms agree (c_R = c_L·e^{e − d})
      const lnRho = Math.log(mR.cRef[i] / mL.cRef[i]);
      const k = mat.modelOf?.[i] ?? -1;
      if (k >= 0) {
        const md = mat.models[k], m = md.species.length;
        channels.push({
          id: `sg@${g}:${i}`, carries: 'species', secondLaw: 'dissipative', nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]],
          support: [[L, h / 2], [R, h / 2]], scale, law: sgStat, params: [mat.D[i] / h, mat.slotOf[i], Math.exp(lnRho), ...modelAt(md, mL)],
          inputs: [...md.species.map((j) => zetaAt(spec, L, j, mL)), ...md.species.map((j) => zetaAt(spec, R, j, mR)), affine(e),
            affine(base.phiFree ? [] : [[key.phi(R), sp.z], [key.phi(L), -sp.z]], (mR.mu0[i] - mL.mu0[i]) / RT - lnRho)],
        });
        return;
      }
      // a flow (definition.js: the region's velocity): exponential fitting with its Péclet number in the
      // drift (constitutive.js sgFlow), not passive: driven by what moves the liquid, named
      const flow = reg.velocity !== 0 ? { secondLaw: 'driven', work: { by: 'flow', name: `the flow in ${reg.name}` }, law: sgFlow, params: [(mat.D[i] / h) * mL.cRef[i], (reg.velocity * h) / mat.D[i]] }
        : { secondLaw: 'dissipative', law: sg, params: [(mat.D[i] / h) * mL.cRef[i]] };
      channels.push({
        id: `sg@${g}:${i}`, carries: 'species', nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]],
        support: [[L, h / 2], [R, h / 2]], scale, ...flow,
        inputs: [
          activity(key.amount(L, i)),
          lnRho === 0 ? activity(key.amount(R, i)) : { activities: [[key.amount(R, i), 1]], constant: lnRho },
          affine(e),
          { terms: e, activities: [[key.amount(L, i), 1], [key.amount(R, i), -1]], constant: -lnRho },
        ],
      });
    });
    // eddy mixing (definition.js: the region's mixing, D_mix): one coupled group over the segment's
    // mobile species, each channel's inputs rotated to start at its own (constitutive.js mixing)
    if (reg.mixing > 0) {
      const on = species.map((_, i) => i).filter((i) => mat.present[i] && mat.D[i] > 0);
      on.forEach((i, j) => {
        const rot = on.map((_, q) => on[(j + q) % on.length]);
        channels.push({
          id: `mix@${g}:${i}`, carries: 'species', secondLaw: 'dissipative', group: `mix@${g}`, nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]],
          support: [[L, h / 2], [R, h / 2]], scale, law: mixing,
          params: [reg.mixing / h, rot.length, ...rot.map((k) => mL.cRef[k]), ...rot.map((k) => mR.cRef[k]), ...rot.map((k) => species[k].z)],
          inputs: rot.flatMap((k) => [activity(key.amount(L, k)), activity(key.amount(R, k)), affine([[key.eta(R, k), 1], [key.eta(L, k), -1]])]),
        });
      });
    }
    // (a strictly neutral, ε = 0, material carries no field: its nodes' Gauss rows are their charge)
    if (mat.epsr > 0) channels.push({
      id: `disp@${g}`, carries: 'charge', secondLaw: 'store', nu: [[key.phi(L), -1], [key.phi(R), 1]], support: [[L, h / 2], [R, h / 2]], scale,
      law: linear, params: [epsHat / h], inputs: [affine([[key.phi(L), 1], [key.phi(R), -1]])],
    });
  }
  return { id: `segments:${r}`, unknowns: [], channels, stores: [], holds: [], ties: [] };
}

// A face between regions f and f+1, built by its structure (definition.js faceStack). A 'pinned'
// one (one plane, thin gaps, no charge on the plane): its displacement and each linked species' flux are
// unknowns of the face block, their rows the face's ties (a φ̂ jump, equal levels). A 'donnan' one
// (k = 0, definition.js donnanFace): its links alone, no displacement and no φ̂ tie, so each side's
// φ̂ is its own Gauss row's (at ε = 0 its edge's neutrality); a rate link's drift reads the two, so
// GHK's flux crosses the free jump. (Where no tie joins the two edges, each strictly neutral edge is
// a closed cluster of its own, its Gauss row its charge continuity, which the rate links' currents
// make depend on the jump: the jump is then the zero-current one, index 1 as at any strictly
// neutral node. Where a tie does, the jump at each instant is the tied species' partition of the
// amounts there, and the rate links move the amounts: src/clusters.js.) (Each tie is
// a multiplier whose constraint doesn't contain it: index 1 for φ̂, which stores nothing, but
// index 2 for a level, whose balances store.)
function face(spec, f) {
  const { grid, faces, species, VT } = spec;
  // one case per structure the definition admits (definition.js faceStack); the slice's one is
  // 'pinned': one plane, thin gaps, φ̂ tied across with their summed dipole, each linked level tied
  if (faces[f].structure === 'conductor') return conductorFace(spec, f);
  if (faces[f].structure === 'capacitive') return membraneFace(spec, f);
  if (faces[f].structure !== 'pinned' && faces[f].structure !== 'donnan') throw new RangeError(`face ${faces[f].name}: no builder for a ${faces[f].structure} face`);
  const L = grid.regionEnd[f], R = grid.regionStart[f + 1], block = `f${f}`;
  // (a Donnan face, k = 0: no plane and no displacement, φ̂ free across it, each side's set by its own
  // charge; its links alone, as between two φ-free materials, with no φ to tie. Its entries sit on
  // the face as a whole, planes [], the face's one gap)
  const donnan = faces[f].structure === 'donnan', plane = donnan ? [] : [faces[f].planes[0].name];
  const phiFree = donnan || (spec.materials[spec.regions[f].material].phiFree && spec.materials[spec.regions[f + 1].material].phiFree);
  const unknowns = phiFree ? [] : [{ key: key.faceD(f), block, kind: 'D', gauge: 0 }];
  // the face's unknowns, typed (layout.js resolves them; ties.js swaps a shared tie's in)
  const list = phiFree ? [] : [{ key: key.faceD(f), kind: 'D', planes: plane, secondLaw: 'tie', tie: 'multiplier' }];
  const channels = phiFree ? [] : [{ id: `faceD@${f}`, carries: 'charge', secondLaw: 'tie', nu: [[key.phi(L), -1], [key.phi(R), 1]], support: [], slot: key.faceD(f) }];
  const ties = phiFree ? [] : [{ slot: key.faceD(f), inputs: [affine([[key.phi(R), 1], [key.phi(L), -1]], -faces[f].dipole / VT)] }];
  const Af = grid.area[L];
  species.forEach((sp, i) => {
    const link = faces[f].links[i];
    if (link?.type === 'conductance' || link?.type === 'permeability') { channels.push(pinnedLink(spec, f, i, link, L, R, Af)); return; }
    if (link !== 'equilibrium') return;
    const slot = key.faceN(f, i);
    unknowns.push({ key: slot, block, kind: 'flux', species: i, gauge: 0 });
    list.push({ key: slot, kind: 'flux', species: i, planes: plane, secondLaw: 'tie', tie: 'multiplier' });
    channels.push({ id: `faceN@${f}:${i}`, carries: 'species', secondLaw: 'tie', nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]], support: [], slot });
    ties.push({ slot, inputs: [affine([[key.eta(R, i), 1], [key.eta(L, i), -1]])] });
  });
  // its reactions, each participant at its side's edge node (faceReactions)
  channels.push(...faceReactions(spec, f, [null, null]));
  const { name, structure, planes, gaps } = faces[f];
  return { id: `face:${f}`, unknowns, channels, stores: donnan ? [] : sheet(spec, f, planes[0].charge, key.phi(R), R), holds: [], ties, face: { index: f, name, structure, planes, gaps, block, unknowns: list } };
}

// A plane's fixed charge (definition.js faceStack, 1.x's sheetCharge, C/m²): a constant store of
// charge, σ·A/F through the face's cross-section, in the Gauss row of the plane that holds it (a
// pinned face's right edge node, the plane shared with the left's; a membrane's right outer plane),
// booked in the box of the edge node beside it. None where it is zero.
function sheet(spec, f, sigma, gauss, box) {
  if (!sigma) return [];
  return [{ id: `sheet@${f}`, of: 'charge', gauss, box, measure: spec.grid.area[box], law: constant, params: [(sigma * spec.grid.area[box]) / FARADAY], inputs: [] }];
}

// A face's reactions beside no conductor (definition.js nonConductorReactions), at a pinned face or a
// capacitive one: each a dissipative channel on its participants' levels at their sides' edge nodes,
// its affinity −Σν·η + the fixed participants' share, its rate per area through the face's
// cross-section, reading each participant at its side's outer plane: the edge node (its store's
// activity, or under a model its model's ζ there), or beside an analytic diffuse layer the layer's
// plane P (planes[k], its key; null for the edge), c_edge·e^{−z·s}, ζ = η − zφ̂_P − μ°/RT, undrawn, as the
// face's permeability links read it (the conductor's face draws its participants across the layer,
// draw.js; a pump's or a transfer's rates here are a membrane's, its layer's transport resistance
// left out, as the links'). Butler–Volmer, or interface SRH (srh, srhStat as in the bulk, τ_p → 1/v_p,
// τ_n → 1/v_n) with p₁ = K/n₁, K = n·p·e^{−a} at any state of a pinned face: c_ref,n·c_ref,p·
// e^{−(μ°_n + μ°_p)/RT + z_p(φ̂_n − φ̂_p)}, φ̂_n − φ̂_p the face's dipole/V_T between their sides (0 on one
// side), n₁ by default √K, the face's midgap; under a model each carrier's emission scales by its own
// γ, so n₁p₁ = n·p·e^{−a} still holds at a = 0 (srhStat). Channel ids bv<k>@<f> (a face's reaction k,
// whatever its law: readout.js and names.js read them so).
function faceReactions(spec, f, planes) {
  const { grid, faces, regions, materials, species, RT, VT } = spec, face = faces[f], out = [];
  const L = grid.regionEnd[f], R = grid.regionStart[f + 1], Af = grid.area[L];
  const sideOf = (t) => (t.side === 'left' ? 0 : 1), nodeOf = (t) => (sideOf(t) ? R : L);
  const matOf = (t) => { const r = f + sideOf(t); return gradedAt(materials[regions[r].material], regions[r], grid.x[nodeOf(t)]); };
  const part = (t) => {
    const g = nodeOf(t), mat = matOf(t), P = planes[sideOf(t)];
    if (!P) return { i: t.i, mat, ideal: activity(key.amount(g, t.i)), zetaOf: (j) => zetaAt(spec, g, j, mat) };
    const zetaOf = (j) => affine([[key.eta(g, j), 1], ...(species[j].z ? [[P, -species[j].z]] : [])], -mat.mu0[j] / RT, [], [[j, -1]]);
    return { i: t.i, mat, ideal: zetaOf(t.i), zetaOf };
  };
  (face.reactions ?? []).forEach((rx, k) => {
    const where = `interfaces['${face.name}'].reactions[${k}]`;
    const nu = rx.nu.map((t) => [key.eta(nodeOf(t), t.i), t.nu]);
    const affinity = affine(rx.nu.map((t) => [key.eta(nodeOf(t), t.i), -t.nu]), rx.fixedA);
    const base = { id: `bv${k}@${f}`, carries: 'species', secondLaw: 'dissipative', nu, support: [], scale: Af, ...fixedShare(rx, where) };
    if (rx.law === 'bv') {
      const exps = rx.nu.map((t) => (t.nu < 0 ? -t.nu * (1 - rx.alpha) : t.nu * rx.alpha));
      out.push({ ...base, ...kineticsOf(rx.nu.map(part), butlerVolmer, [rx.k0, rx.alpha, ...exps], [affinity]) });
      return;
    }
    if (rx.law === 'saturating') {
      out.push({ ...base, ...kineticsOf(rx.nu.map(part), saturating, saturatingParams(rx, rx.nu.map((t) => matOf(t).cRef[t.i])), [affinity]) });
      return;
    }
    const { n, p } = rx.carriers, mn = matOf(n), mp = matOf(p), { vn, vp } = rx.srh;
    const dphi = n.side === p.side ? 0 : n.side === 'left' ? -face.dipole / VT : face.dipole / VT;
    const K = mn.cRef[n.i] * mp.cRef[p.i] * Math.exp(-(mn.mu0[n.i] + mp.mu0[p.i]) / RT + species[p.i].z * dphi);
    const n1 = rx.srh.n1 ?? Math.sqrt(K), p1 = K / n1, parts = [part(n), part(p)];
    if (!modelled(mn, n.i) && !modelled(mp, p.i)) out.push({ ...base, ...kineticsOf(parts, srh, [1, mn.cRef[n.i], mp.cRef[p.i], 1 / vp, 1 / vn, n1 / vp + p1 / vn], [affinity]) });
    else out.push({ ...base, ...kineticsOf(parts, srhStat, [1, mn.cRef[n.i], mp.cRef[p.i], 1 / vp, 1 / vn, n1 / vp, p1 / vn], [affinity], true) });
  });
  return out;
}
// A pinned or Donnan face's link passed at a rate (1.x's, at any face), as a membrane's ungated: a
// conductance's flux G·RT/(z²F²)·(η_L − η_R) toward +x, or a permeability's Scharfetter–Gummel flux
// between the edge nodes (GHK, D/h → P), its drift d = z(φ̂_R − φ̂_L) + Δ(μ°/RT), the face's step (a
// pinned face's dipole, a Donnan face's free jump) (ideal on both sides of one c_ref: definition.js). Between two φ-free sides (neutral species, no
// φ̂) the drift is μ°'s alone.
function pinnedLink(spec, f, i, link, L, R, Af) {
  const { species, materials, regions, RT } = spec, z = species[i].z;
  const nu = [[key.eta(L, i), -1], [key.eta(R, i), 1]], base = { id: `link@${f}:${i}`, carries: 'species', secondLaw: 'dissipative', nu, support: [], scale: Af };
  if (link.type === 'conductance') return { ...base, law: linear, params: [(link.G * RT) / (z * z * FARADAY * FARADAY)], inputs: [affine([[key.eta(L, i), 1], [key.eta(R, i), -1]])] };
  const mL = gradedAt(materials[regions[f].material], regions[f], spec.grid.x[L]), mR = gradedAt(materials[regions[f + 1].material], regions[f + 1], spec.grid.x[R]);
  const zL = zetaAt(spec, L, i, mL), zR = zetaAt(spec, R, i, mR);
  const e = [[key.eta(R, i), 1], [key.eta(L, i), -1]];
  const d = { terms: [...e, ...zL.terms, ...zR.terms.map(([k, w]) => [k, -w])], constant: zL.constant - zR.constant, drive: [], refs: [[i, -1], [i, 1]] };
  return { ...base, law: sg, params: [link.P * mL.cRef[i]], inputs: [zL, zR, affine(e), merged(d)] };
}

// A face's diffuse layer on its plane beside a strictly neutral (ε = 0) side's edge node E (material
// m): the plane a φ̂ of its own in the face's block, the layer between it and the edge, its excesses
// Γ_i stores on the edge's balance rows (their charge in its Gauss row), its displacement −q/F from
// the plane to the edge a store channel, one isotherm (src/diffuse.js). Into
// the face's lists; returns the plane's key. The isotherm is planar's, times the face's A: on a
// curved face it is first order in λ_D·|A'|/2A off (conditions.js, refused past 1e-2).
function diffuseSide(spec, f, side, E, m, d, block, { unknowns, list, stores, channels, layers }, planeName = side) {
  const { species, RT } = spec;
  const P = key.plane(f, side), iso = `diffuse@${f}:${side}`;
  unknowns.push({ key: P, block, kind: 'phi', node: E, gauge: 1 });
  list.push({ key: P, kind: 'phi', planes: [planeName], secondLaw: 'store' });
  const ions = species.map((sp, i) => i).filter((i) => m.present[i] && species[i].z !== 0);
  // (per area, times the cross-section at the face: Γ_i is linear in A, q in B, so the isotherm's
  // stores and charge scale together, and its Gibbs relation with them)
  const Af = spec.grid.area[E], units = diffuseUnits(d.epsr * EPS0, RT, FARADAY), A = units.A * Af, B = units.B * Af, n = ions.length;
  const cRef = ions.map((i) => m.cRef[i]), z = ions.map((i) => species[i].z);
  const zeta = (i) => affine([[key.eta(E, i), 1], [key.phi(E), -species[i].z]], -m.mu0[i] / RT, [], [[i, -1]]);
  const s = affine([[P, 1], [key.phi(E), -1]]);
  ions.forEach((i, j) => stores.push({
    id: `diffuse@${f}:${side}:${i}`, of: 'species', row: key.eta(E, i), gauss: key.phi(E), box: E, measure: Af, isotherm: iso, seed: NaN,
    law: diffuseExcess, params: [n, j, A, B, ...cRef, ...z], inputs: [zeta(i), s, ...ions.filter((q) => q !== i).map(zeta)],
  }));
  channels.push({ id: iso, carries: 'charge', secondLaw: 'store', isotherm: iso, nu: [[P, -1], [key.phi(E), 1]], support: [],
    law: diffuseCharge, params: [n, A, B, FARADAY, ...cRef, ...z], inputs: [s, ...ions.map(zeta)] });
  layers.push({ face: f, side, iso, plane: P, edge: E, ions, epsr: d.epsr });
  return P;
}

// A face side's inner plane (an IHP) between its outer plane O and what's inside it (a membrane, a
// metal): a φ̂ of its own beside the edge node E, its gap C_i to the outer plane a store channel, and
// its adsorbate a (definition.js innerPlane): a level of its own species (kind 'level' on the face,
// its balance row), its amount Γ_s·θ(ζ) a store booked in the inner plane's Gauss row, exchanging
// with the species at the outer plane by a dissipative channel (adsorption.js). Into the face's
// lists; returns the plane's key.
function innerSide(spec, f, side, E, m, a, Ci, O, block, { unknowns, list, stores, channels, adsorbates }, planeName) {
  const { species, RT } = spec, Af = spec.grid.area[E];
  const Q = key.inner(f, side), i = a.species, z = species[i].z;
  unknowns.push({ key: Q, block, kind: 'phi', node: E, gauge: 1 });
  list.push({ key: Q, kind: 'phi', planes: [planeName], secondLaw: 'store' });
  channels.push({ id: `innerC@${f}:${side}`, carries: 'charge', secondLaw: 'store', nu: [[Q, -1], [O, 1]], support: [], scale: Af,
    law: linear, params: [(Ci * RT) / (FARADAY * FARADAY)], inputs: [affine([[Q, 1], [O, -1]])] });
  const A = key.adsorbate(f, side);
  unknowns.push({ key: A, block, kind: 'level', species: i, node: E, gauge: z, chem: i });
  list.push({ key: A, kind: 'level', species: i, planes: [planeName], secondLaw: 'store' });
  const zetaAds = affine([[A, 1], ...(z !== 0 ? [[Q, -z]] : [])], -a.mu0 / RT, [], [[i, -1]]);
  stores.push({ id: `ads@${f}:${side}`, of: 'species', row: A, ...(z !== 0 && { gauss: Q }), box: E, measure: Af, law: coverageStore, params: [a.sites * Af, a.g],
    seed: a.sites * Af * a.theta0, inputs: [zetaAds] });
  // the species at the outer plane: its ζ there (η at the edge, flat across the diffuse layer, less zφ̂ of
  // the plane), its rate's prefactor its concentration there (planeKinetics: under a model, its model's ζ at
  // the plane, ln(c/c_ref) = ζ − ex; read as e^ζ it would be the activity, many times the concentration under
  // a lattice)
  const zetaOut = (j) => affine([[key.eta(E, j), 1], ...(species[j].z !== 0 ? [[O, -species[j].z]] : [])], -m.mu0[j] / RT, [], [[j, -1]]);
  channels.push({ id: `adsorb@${f}:${side}`, carries: 'species', secondLaw: 'dissipative', nu: [[key.eta(E, i), -1], [A, 1]], support: [], scale: Af,
    ...planeKinetics(m, [i], zetaOut, adsorptionRate, [a.k, a.g], [zetaAds, affine([[key.eta(E, i), 1], [A, -1]])]) });
  adsorbates.push({ face: f, side, species: i, key: A, plane: Q });
  return Q;
}

// A capacitive face (definition.js membraneFace): each side's outer plane (its edge's φ̂, or beside a
// strictly neutral side a diffuse layer's plane), then on a side that has one an inner plane (an
// IHP: its gap C_i to the outer plane, its adsorbate's charge in its Gauss row); the membrane's
// displacement D = C·(φ_L − φ_R + dipole) toward +x between the innermost planes, a store channel
// from the left's Gauss row to the right's (each side's countercharge in its diffuse layer, the
// adsorbate's and the layer's together), and each species'
// link: an equilibrium link's tie as at a pinned face; a conductance's flux
// G·RT/(z²F²)·(η_L − η_R) toward +x (the current G·(V_i,L − V_i,R)), dissipative; a permeability's
// Scharfetter–Gummel flux with g = P, borrowing both edges' activities; a gated link's rate times
// Π x^p. Each gate is a state of the face (its unknown in the face's block, kind 'state'): its
// fraction x stored on its own row (measure 1), relaxed by a modulating channel at α(1 − x) − βx,
// reading the gap's drop −D/C = φ_R − φ_L − dipole, bounds [0, 1]. A link crosses
// from outer plane to outer plane (its drop the inner gaps' too). Its unknowns: the ties'
// multipliers, the gates, the planes and each adsorbate's level (its μ̄, kind 'level').
function membraneFace(spec, f) {
  const { grid, faces, species, materials, regions, RT, VT } = spec, face = faces[f];
  const L = grid.regionEnd[f], R = grid.regionStart[f + 1], block = `f${f}`, mat = materials[regions[f].material];
  const unknowns = [], list = [], ties = [], stores = [], channels = [], Af = grid.area[L]; // (its laws per area, through the cross-section there)
  // each side's plane: its edge node's φ̂, or (a strictly neutral side) a φ̂ of its own beside it,
  // the diffuse layer between them: its excesses Γ_i stores on the edge's balance rows (their charge
  // in its Gauss row), its displacement −q/F from the plane to the edge a store channel, one
  // isotherm (src/diffuse.js)
  const layers = [], adsorbates = [], into = { unknowns, list, stores, channels, layers };
  const planeOf = ['left', 'right'].map((side, k) => {
    const E = k === 0 ? L : R, d = face.diffuse[k];
    return d ? diffuseSide(spec, f, side, E, materials[regions[f + k].material], d, block, into) : key.phi(E);
  });
  // each side's inner plane (an IHP), between its outer plane and the membrane: a φ̂ of its own, its
  // gap C to the outer plane a store channel, and its adsorbate: a level of its own species (kind
  // 'level' on the face, its balance row), its amount Γ_s·θ(ζ) a store booked in the inner plane's
  // Gauss row, exchanging with the species at the outer plane by a dissipative channel (adsorption.js)
  const innerOf = ['left', 'right'].map((side, k) => {
    const a = face.inner?.[k];
    if (!a) return planeOf[k];
    return innerSide(spec, f, side, k === 0 ? L : R, materials[regions[f + k].material], a, a.C, planeOf[k], block, { unknowns, list, stores, channels, adsorbates }, `${side}-inner`);
  });
  // the membrane (the gap between the two innermost planes): D = C·(φ_L − φ_R + dipole) toward +x
  channels.push({
    id: `faceC@${f}`, carries: 'charge', secondLaw: 'store', nu: [[innerOf[0], -1], [innerOf[1], 1]], support: [], scale: Af,
    law: linear, params: [(face.C * RT) / (FARADAY * FARADAY)], inputs: [affine([[innerOf[0], 1], [innerOf[1], -1]], face.dipole / VT)],
  });
  const drop = affine([[innerOf[1], 1], [innerOf[0], -1]], -face.dipole / VT);
  face.gates.forEach((g, k) => {
    const x = key.gate(f, k);
    unknowns.push({ key: x, block, kind: 'state', gauge: 0 });
    list.push({ key: x, kind: 'state', planes: ['left', 'right'], secondLaw: 'modulating' });
    stores.push({ id: `gate@${f}:${k}`, of: 'state', row: x, box: L, measure: 1, law: linear, params: [1], inputs: [affine([[x, 1]])], seed: NaN });
    const r = (q) => [q.type, q.rate, q.midpoint, q.scale];
    channels.push({ id: `gate@${f}:${k}`, carries: 'state', secondLaw: 'modulating', bounds: [0, 1], nu: [[x, 1]], support: [],
      law: hhGate, params: [VT, ...r(g.alpha), ...r(g.beta)], inputs: [affine([[x, 1]]), drop] });
  });
  // a link's gates: its law gated by them (their fractions its last inputs, their powers its last params)
  const gatedBy = (link, base, params, inputs) => (link.gates.length === 0 ? { law: base, params, inputs } : {
    law: gated(base, params.length, link.gates.length), params: [...params, ...link.gates.map((g) => g.power)],
    inputs: [...inputs, ...link.gates.map((g) => affine([[key.gate(f, g.gate), 1]]))],
  });
  species.forEach((sp, i) => {
    const link = face.links[i];
    if (link === 'blocked') return;
    const nu = [[key.eta(L, i), -1], [key.eta(R, i), 1]];
    if (link === 'equilibrium') {
      const slot = key.faceN(f, i);
      unknowns.push({ key: slot, block, kind: 'flux', species: i, gauge: 0 });
      list.push({ key: slot, kind: 'flux', species: i, planes: ['left', 'right'], secondLaw: 'tie', tie: 'multiplier' });
      channels.push({ id: `faceN@${f}:${i}`, carries: 'species', secondLaw: 'tie', nu, support: [], slot });
      ties.push({ slot, inputs: [affine([[key.eta(R, i), 1], [key.eta(L, i), -1]])] });
      return;
    }
    if (link.type === 'conductance') {
      channels.push({ id: `link@${f}:${i}`, carries: 'species', secondLaw: 'dissipative', nu, support: [], scale: Af,
        ...gatedBy(link, linear, [(link.G * RT) / (sp.z * sp.z * FARADAY * FARADAY)], [affine([[key.eta(L, i), 1], [key.eta(R, i), -1]])]) });
      return;
    }
    // a permeability: SG across the membrane between its planes, at the planes' concentrations (on a
    // diffuse side c·e^{−zs}: ζ at the plane, η − zφ̂_plane − μ°/RT), its drift their ζ difference
    // plus e (the levels cancel)
    const e = [[key.eta(R, i), 1], [key.eta(L, i), -1]];
    const zetaAt = (E, P, m, j = i) => ({ terms: [[key.eta(E, j), 1], [P, -species[j].z], ...lambdaTerm(E, j, materials[regions[m].material])], constant: -materials[regions[m].material].mu0[j] / RT, drive: [], refs: [[j, -1]] });
    const zL = zetaAt(L, planeOf[0], f), zR = zetaAt(R, planeOf[1], f + 1);
    const d = { terms: [...e, ...zL.terms, ...zR.terms.map(([k, w]) => [k, -w])], constant: zL.constant - zR.constant, drive: [], refs: [[i, -1], [i, 1]] };
    // under a model on either side, at the planes' concentrations (faces.md), each side's model's ζ at its
    // plane and its excess in the drift (statistics.js sgExcess); read as e^ζ the flux would be the
    // activities', not the concentrations'
    const [mL, mR] = [materials[regions[f].material], materials[regions[f + 1].material]];
    if (modelled(mL, i) || modelled(mR, i)) {
      const end = (m, E, P, r) => {
        const k = m.modelOf?.[i] ?? -1;
        if (k < 0) return { inputs: [zetaAt(E, P, r)], shape: 0, block: [] };
        const md = m.models[k], M = modelAt(md, m);
        return { inputs: md.species.map((j) => zetaAt(E, P, r, j)), shape: M.length, block: [m.slotOf[i], ...M] };
      };
      const a = end(mL, L, planeOf[0], f), b = end(mR, R, planeOf[1], f + 1);
      channels.push({ id: `link@${f}:${i}`, carries: 'species', secondLaw: 'dissipative', nu, support: [], scale: Af,
        ...gatedBy(link, inConcentrations(sgExcess, 1, 4, [a.shape, b.shape], true), [link.P * mat.cRef[i], ...a.block, ...b.block], [...a.inputs, ...b.inputs, merged(d), affine(e)]) });
      return;
    }
    channels.push({ id: `link@${f}:${i}`, carries: 'species', secondLaw: 'dissipative', nu, support: [], scale: Af,
      ...gatedBy(link, sg, [link.P * mat.cRef[i]], [zL, zR, affine(e), merged(d)]) });
  });
  // its reactions (a pump, ion transfer), each participant at its side's outer plane (faceReactions)
  channels.push(...faceReactions(spec, f, planeOf.map((P, k) => (P === key.phi(k ? R : L) ? null : P))));
  // a sheetCharge on its right plate, the right side's outer plane (definition.js membraneFace)
  for (const st of sheet(spec, f, face.planes.find((q) => q.name === 'right').charge, planeOf[1], R)) stores.push(st);
  const { name, structure, planes, gaps } = face;
  return { id: `face:${f}`, unknowns, channels, stores, holds: [], ties, layers, adsorbates, face: { index: f, name, structure, planes, gaps, block, unknowns: list } };
}

// an input's terms merged by key (a key named twice summed; zero weights dropped), refs summed by species
function merged(x) {
  const t = new Map(), r = new Map();
  for (const [k, w] of x.terms) t.set(k, (t.get(k) ?? 0) + w);
  for (const [i, w] of x.refs ?? []) r.set(i, (r.get(i) ?? 0) + w);
  return { ...x, terms: [...t].filter(([, w]) => w !== 0), refs: [...r].filter(([, w]) => w !== 0) };
}

// A face beside a conductor (definition.js conductorFace): the metal's surface charge is its carrier's excess
// at the metal's edge node, a store on that node's balance, booked as charge in the electrolyte edge's Gauss
// row: n = C·V_T/(z²F)·(η − zφ̂_edge − z·zeroCharge/V_T), its charge z·n = σ_M/F, σ_M = C·(V_F − zeroCharge −
// φ_edge) with V_F = V_T·η/z. Its input reads the edge's φ̂ with −z times the level's weight (the Maxwell
// relation), and zeroCharge is the carrier's reference's (refs). The face then has no unknown of its own. Its
// stack is read, not a copy beside it: the metal's side from its two planes (uncharged), C from its middle
// gap, and zeroCharge from the gaps' dipoles read left to right (σ_M = C·(V_F − φ_edge ± Σ dipole), + with
// the metal on the left; the outer gaps thin). (A copy beside the stack could carry a dipole of the wrong
// sign past every test that reads only one of them.) Its reactions read the edge node's activities, so a
// charged face's current carries a Frumkin factor of the diffuse drop, e^{−z·f·φ2} at its participants' z:
// its grid error is z·f times φ2's, far above its charge's (a grid that holds the charge to a fraction of a
// percent can leave the current, and a redox cell's fold, tens of percent off). errorBound doesn't see it (it
// is Newton's distance); solution().electrodes gives each face's edge cell against its Debye length as an
// indicator.
function conductorFace(spec, f) {
  const { grid, faces, materials, regions, VT } = spec, face = faces[f];
  const L = grid.regionEnd[f], R = grid.regionStart[f + 1];
  const metal = face.planes[0]?.name === 'metal' ? 'left' : face.planes.at(-1)?.name === 'metal' ? 'right' : null;
  // its stack, read from the metal outward: the metal's plane, an inner plane (an IHP, its adsorbate
  // on it) or none, the electrolyte's plane; thin outer gaps, the Stern gap C next to the metal (its
  // dipole the zeroCharge), the inner plane's gap C_i onward
  const out = metal === 'left' ? face.planes : [...face.planes].reverse(), gout = metal === 'left' ? face.gaps : [...face.gaps].reverse();
  const k = out.length;
  // (uncharged, definition.js conductorFace: two planes, the gap between them free, { dipole: null, C:
  // null }, and no layer on the edge's: no store, the face's only rows its reactions')
  const uncharged = k === 2 && gout.length === 3 && gout[1].C === null && gout[1].dipole === null;
  if (!metal || (k !== 2 && !(k === 3 && out[1].name === 'edge-inner')) || out.some((p) => p.charge !== 0) || gout.length !== k + 1
    || gout[0].C !== null || gout[k].C !== null || (uncharged ? out[1].diffuse || gout[0].dipole !== 0 || gout[2].dipole !== 0 : gout.slice(1, k).some((g) => !(g.C > 0)) || gout.slice(2, k).some((g) => g.dipole !== 0))) {
    throw new RangeError(`face ${face.name}: no builder for this conductor face's stack (uncharged planes, the metal's outermost, an inner plane between or none, capacitive gaps between them; or uncharged, its middle gap free and no layer)`);
  }
  const g1 = gout[1], drop = gout.reduce((t, g) => t + g.dipole, 0), zeroCharge = metal === 'left' ? -drop : drop;
  const eside = metal === 'left' ? 'right' : 'left', ihp = face.inner?.[eside === 'left' ? 0 : 1];
  const [M, E] = metal === 'left' ? [L, R] : [R, L];
  const mat = materials[regions[metal === 'left' ? f : f + 1].material], i = mat.conductor.species, z = spec.species[i].z;
  const elec = materials[regions[metal === 'left' ? f + 1 : f].material], block = `f${f}`, Af = grid.area[L]; // (its laws per area, through the cross-section there)
  const unknowns = [], list = [], stores = [], channels = [], layers = [], adsorbates = [];
  // the electrolyte's plane: its edge node's φ̂, or beside a strictly neutral one its own, with the
  // diffuse layer between it and the edge (diffuseSide)
  const d = face.planes.find((p) => p.name === 'edge').diffuse;
  const P = d ? diffuseSide(spec, f, eside, E, elec, d, block, { unknowns, list, stores, channels, layers }, 'edge') : key.phi(E);
  // an inner plane between: its φ̂ Q, its gap C_i to P, its adsorbate (innerSide, as a membrane's),
  // the metal's surface charge then facing Q across the Stern gap (the triple layer)
  const S = ihp ? innerSide(spec, f, eside, E, elec, ihp, ihp.C, P, block, { unknowns, list, stores, channels, adsorbates }, 'edge-inner') : P;
  // the metal's surface charge (none on an uncharged face: σ_M = 0, so nothing in the edge's Gauss row
  // from the face, D = 0 there, and V_F − φ_edge free)
  if (!uncharged) stores.push({
    // (seed 0: a conductor no contact holds, a floating electrode, starts uncharged)
    id: `surface@${f}`, of: 'species', row: key.eta(M, i), gauss: S, box: M, measure: Af, law: linear, params: [(g1.C * Af * VT) / (z * z * FARADAY)], seed: 0,
    inputs: [affine([[key.eta(M, i), 1], [S, -z]], (-z * zeroCharge) / VT, [], [[i, -1]])],
  });
  // the electrode's surface (definition.js conductorFace; a port's surface on the face): a Langmuir lattice
  // of the metal's sites, Γ per area of the face, each species a level of the face's own (in its block,
  // listed on the metal's plane), its amount Af·Γ·θ a store on its own row, booked in the electrolyte's edge
  // box, its ζ_s = ln(θ_s/θ₀) (statistics.js's lattice, c_ref = c_max = Γ)
  const surf = face.surface ?? [], ms = surf.length, RT = spec.RT;
  const surfKey = (s) => key.faceSurface(f, s), zs = (s) => affine([[surfKey(s), 1]], -surf[s].mu0 / RT);
  if (ms) {
    const Msites = [KIND.lattice, ms, surf[0].capacity, ...surf.map((sf) => sf.capacity)];
    surf.forEach((sf, s) => {
      unknowns.push({ key: surfKey(s), block, kind: 'level', species: sf.index, node: E, gauge: 0 });
      list.push({ key: surfKey(s), kind: 'level', species: sf.index, planes: ['metal'], secondLaw: 'store', surface: sf.name });
      stores.push({ id: `fcov@${f}:${s}`, of: 'species', row: surfKey(s), box: E, measure: Af, statistic: `fsurf@${f}`,
        law: statStore, params: [Af, s, ...Msites], seed: Af * sf.capacity * sf.theta0, inputs: Array.from({ length: ms }, (_, q) => zs((s + q) % ms)) });
    });
  }
  // each reaction, Butler–Volmer: its participants at their planes (the carrier at the metal's edge
  // node, the rest at the electrolyte's plane), its affinity −Σν·η over all of them (the carrier's
  // level the Fermi level; the layer is in equilibrium, so a level at the plane is the edge's). Its
  // rate reads each electrolyte participant's activity at the plane: at the edge node it borrows the
  // store's; on a diffuse layer's plane it is c_edge·e^{−z·s}, ζ = η − zφ̂_plane − μ°/RT. That is
  // Frumkin's correction (the outer plane's concentrations, and the affinity less their logarithms
  // the drop across the Stern gap alone)
  const zetaAtPlane = (t) => ({ terms: [[key.eta(E, t.i), 1], [P, -spec.species[t.i].z], ...lambdaTerm(E, t.i, elec)], constant: -elec.mu0[t.i] / spec.RT, drive: [], refs: [[t.i, -1]] });
  // On a diffuse layer's plane each participant is drawn across the layer too (draw.js: the rate with
  // the layer's resistance in series, Frumkin/Levich): its law reads the layer's drop and the edge's
  // ions besides, for each participant's K (and its D: under Maxwell–Stefan its Đ with the solvent,
  // the dilute limit, draw.js)
  const layer = layers[0], layerIons = layer?.ions ?? [], { A } = d ? diffuseUnits(d.epsr * EPS0, spec.RT, FARADAY) : { A: 0 };
  const zetaAtEdge = (j) => affine([[key.eta(E, j), 1], [key.phi(E), -spec.species[j].z], ...lambdaTerm(E, j, elec)], -elec.mu0[j] / spec.RT, [], [[j, -1]]);
  const elecMat = gradedAt(elec, regions[metal === 'left' ? f + 1 : f], grid.x[E]);
  face.reactions.forEach((rx, k) => {
    const nodeOf = (t) => (t.plane === 'metal' ? M : E), keyOf = (t) => (t.plane === 'surface' ? surfKey(t.s) : key.eta(nodeOf(t), t.i));
    // its participants in the prefactor: the electrolyte's, then the surface's, each surface species
    // read at its Langmuir activity ζ_s = ln(θ/θ₀), undrawn (a participant of the law with no layer
    // ion); with θ₀^K, K = m + R (R its surface reactants' Σ|ν|, m the bare sites its transition state
    // holds), that is the port's Langmuir kinetics, forward ∝ θ₀^m, backward ∝ θ₀^(m − Δ), Butler–Volmer
    // (Π (θ/θ₀)^e = Π θ^e·θ₀^−(R + αΔ)) and Marcus–Hush–Chidsey alike
    const free = rx.nu.filter((t) => t.plane === 'edge'), onSurf = rx.nu.filter((t) => t.plane === 'surface'), all = [...free, ...onSurf];
    const R = onSurf.reduce((q, t) => q + (t.nu < 0 ? -t.nu : 0), 0), K = rx.bare + R, sites = ms > 0 && K !== 0;
    // (Butler–Volmer's params, or Marcus–Hush–Chidsey's: constitutive.js marcus, its inputs the same)
    // (or a two-state law, at the edge node: definition.js refuses it beside a layer and on sites)
    const exps = rx.mhc || rx.law === 'saturating' ? null : all.map((t) => (t.nu < 0 ? -t.nu * (1 - rx.alpha) : t.nu * rx.alpha));
    const [law, params] = rx.law === 'saturating' ? [saturating, saturatingParams(rx, all.map((t) => elecMat.cRef[t.i]), all)]
      : rx.mhc ? [marcus, [rx.k0, rx.mhc.lam, rx.mhc.I0, ...all.map((t) => t.nu)]] : [butlerVolmer, [rx.k0, rx.alpha, ...exps]];
    const affinity = affine(rx.nu.map((t) => [keyOf(t), -t.nu]), rx.fixedA);
    const base = { id: `bv${k}@${f}`, carries: 'species', secondLaw: 'dissipative', nu: rx.nu.map((t) => [keyOf(t), t.nu]), support: [], scale: Af, ...fixedShare(rx, `interfaces['${face.name}'].reactions[${k}]`) };
    const surfParts = onSurf.map((t) => ({ i: surf[t.s].index, mat: elecMat, ideal: zs(t.s) }));
    const tail = sites ? surf.map((_, s) => zs(s)) : [];
    // (at the edge node: each participant's concentration, as a bulk reaction's)
    if (!d) {
      const parts = [...free.map((t) => ({ i: t.i, mat: elecMat, ideal: activity(key.amount(E, t.i)), zetaOf: (j) => zetaAt(spec, E, j, elecMat) })), ...surfParts];
      const kin = sites ? sited(law, parts.length + 1, ms) : law;
      // (its affinity named here: an inConcentrations wrap, a modelled participant's, reads its last input as it)
      const built = kineticsOf(parts, kin, sites ? [...params, K] : params, [affinity, ...tail]);
      channels.push({ ...base, ...built, affinity: { input: built.inputs.length - 1 - tail.length, sign: 1 } });
      return;
    }
    // (its prefactor at the participants' concentrations at the plane: a modelled one, neutral there, through
    // its model's ζ, planeKinetics; read as e^ζ it would be the activity, not the concentration, under a
    // lattice or Redlich–Kister sites)
    const rest = [affinity, affine([[P, 1], [key.phi(E), -1]]), ...layerIons.map(zetaAtEdge)];
    // (a surface species: no layer ion (−1), so never drawn; its D 0, which a draw would divide by)
    const drawn = rx.mhc ? marcusDrawn : butlerVolmerDrawn;
    const drawnParams = [rx.k0, rx.mhc ? rx.mhc.lam : rx.alpha, all.length, ...(rx.mhc ? [rx.mhc.I0] : exps), ...all.map((t) => t.nu),
      ...free.map((t) => elec.D[t.i]), ...onSurf.map(() => 0), ...free.map((t) => layerIons.indexOf(t.i)), ...onSurf.map(() => -1),
      layerIons.length, A, ...layerIons.map((j) => elec.cRef[j]), ...layerIons.map((j) => spec.species[j].z)];
    const parts = [...free.map((t) => ({ i: t.i, mat: elec, ideal: zetaAtPlane(t), zetaOf: (j) => zetaAtPlane({ i: j }) })), ...surfParts];
    const kin = kineticsOf(parts, sites ? drawnOnSites(drawn, parts.length + rest.length, ms) : drawn, sites ? [...drawnParams, K] : drawnParams, [...rest, ...tail]);
    channels.push({ ...base, ...kin, affinity: { input: kin.inputs.length - rest.length - tail.length, sign: 1 } });
  });
  const { name, structure, planes, gaps } = face;
  return { id: `face:${f}`, unknowns, channels, stores, holds: [], ties: [], ...(layers.length && { layers }), ...(adsorbates.length && { adsorbates }), face: { index: f, name, structure, planes, gaps, block, unknowns: list } };
}

// A contact: its outside phase's levels, a rigid ladder slid by the terminal voltage. Each
// species in equilibrium is held at the end node (η = z(V̂ + offset/V_T), or μ/RT for a neutral
// species): not an unknown, its supply the end box's completed balance. Each one passed at a rate
// (definition.js rateLink) runs a dissipative channel from its outside level (an unknown in no
// block, held there: an endpoint on a held key, whose share is the terminal's supply, as a port's)
// to the end node, through the cross-section there: a conductance's or an exchange's k·(η_out − η),
// k = G·RT/(z²F²) or k; a velocity's v·c·(e^{η_out − η} − 1), which is Butler–Volmer at α = 1 with
// the end node's species its one participant (made, exponent 1) and k0 = v·c_ref, its prefactor in
// concentrations as any rate law's (kinetics: under a statistics model, the model's c). φ: pinned (φ̂ held at
// V̂ − zeroCharge/V_T, the plate's charge the end box's Gauss balance), bulk (the end box held
// neutral in place of Gauss, the plate's charge again its Gauss balance) or capacitive (a plate
// store, C·(V − zeroCharge − φ_edge), in the end box's Gauss row).
function contact(spec, side) {
  const { grid, species, contacts, RT, VT } = spec;
  const c = contacts[side], g = side === 'left' ? 0 : grid.nNodes - 1;
  const holds = [], stores = [], unknowns = [], channels = [];
  const levelOf = (sp, i, link) => (sp.z === 0 ? affine([], link.mu / RT, [], [[i, 1]]) : affine([], (sp.z * link.offset) / VT, [[side, sp.z]], [[i, 1]]));
  const r = side === 'left' ? 0 : spec.regions.length - 1, A = grid.area[g];
  species.forEach((sp, i) => {
    const link = c.links[i];
    if (link.type === 'blocked') return;
    if (link.type === 'equilibrium') { holds.push({ key: key.eta(g, i), terminal: side, level: levelOf(sp, i, link) }); return; }
    const out = key.outside(side, i), eta = key.eta(g, i), affinity = affine([[out, 1], [eta, -1]]);
    unknowns.push({ key: out, block: null, kind: 'level', species: i, gauge: sp.z, chem: i });
    holds.push({ key: out, terminal: side, level: levelOf(sp, i, link) });
    const base = { id: `clink@${side}:${i}`, carries: 'species', secondLaw: 'dissipative', nu: [[out, -1], [eta, 1]], support: [], scale: A };
    if (link.type !== 'velocity') {
      const k = link.type === 'conductance' ? (link.G * RT) / (sp.z * sp.z * FARADAY * FARADAY) : link.k;
      channels.push({ ...base, law: linear, params: [k], inputs: [affinity] });
      return;
    }
    const mat = gradedAt(spec.materials[spec.regions[r].material], spec.regions[r], grid.x[g]);
    channels.push({ ...base, ...kinetics(spec, g, mat, [i], butlerVolmer, [link.v * mat.cRef[i], 1, 1], [affinity]) });
  });
  const phi = c.phi; // ('none' at a conductor: it has no φ to hold)
  if (phi.type === 'pinned') holds.push({ key: key.phi(g), terminal: side, level: affine([], -phi.zeroCharge / VT, [[side, 1]]) });
  else if (phi.type === 'bulk') holds.push({ key: key.phi(g), terminal: side, neutral: true });
  else if (phi.type === 'capacitive') {
    // the plate's charge, as mol/m² of charge: Ĉ·((V − zeroCharge)/V_T − φ̂_edge), Ĉ = C·V_T/F
    // (per area, times the cross-section at the end)
    stores.push({
      id: `plate@${side}`, of: 'charge', gauss: key.phi(g), box: g, measure: grid.area[g], terminal: side,
      law: linear, params: [(phi.C * grid.area[g] * VT) / FARADAY], inputs: [affine([[key.phi(g), -1]], -phi.zeroCharge / VT, [[side, 1]])],
    });
  }
  // driven by a current, or through a series resistance: the terminal's voltage is an unknown in
  // the end node's block (every hold and plate above reads it, layout.js), its row the terminal's
  // (its supplies less its source's share), fed by a current source (driven: the circuit's work)
  // or by a resistance from the source's voltage (dissipative: r = (V_app − V)/R, per F)
  let terminalRows;
  if (c.drive !== 'V') {
    const v = key.terminalV(side);
    unknowns.push({ key: v, block: `n${g}`, kind: 'V', terminal: side, gauge: 1 });
    if (c.drive === 'I') {
      channels.push({ id: `source@${side}`, carries: 'charge', secondLaw: 'driven', work: { by: 'drive', name: `the current source at ${side}` },
        nu: [[v, 1]], support: [], law: source, params: [1], inputs: [{ terms: [], constant: 0, applied: [[side, 1]] }] });
    } else {
      channels.push({ id: `series@${side}`, carries: 'charge', secondLaw: 'dissipative', nu: [[v, 1]], reservoir: [[side, -1]], support: [],
        law: linear, params: [VT / (c.R * FARADAY)], inputs: [{ terms: [[v, -1]], constant: 0, applied: [[side, 1]] }] });
    }
    // behind a conductor, its carrier's rows fold into the terminal's (layout.js terminalRows): the
    // row reads the current at the conductor's face, not through its conductance
    const mat = spec.materials[spec.regions[r].material];
    if (mat.conductor) {
      const i = mat.conductor.species, rows = [], end = side === 'left' ? grid.nNodes - 1 : 0, far = side === 'left' ? 'right' : 'left';
      // (its solved nodes: not the device's end nodes, which a contact holds. An end it reaches with no contact on it, a particle's fed
      // through a port, is solved too, and is left out by name: the row then keeps its last link, through which a steady state
      // reads its rest however fast the reaction, where the reaction's own terms would cancel to rounding; a jump adds it, step-start.js)
      for (let k = grid.regionStart[r]; k <= grid.regionEnd[r]; k++) if (k !== 0 && k !== grid.nNodes - 1) rows.push([key.eta(k, i), species[i].z]);
      const open = end >= grid.regionStart[r] && end <= grid.regionEnd[r] && contacts[far].links[i].type !== 'equilibrium';
      terminalRows = { terminal: side, rows, ...(open && { end: [key.eta(end, i), species[i].z] }) };
    }
  }
  return { id: `contact:${side}`, unknowns, channels, stores, holds, ties: [], ...(terminalRows && { terminalRows }) };
}

// A rate law's kinetic prefactor at node g, in concentrations: each participant's input an ideal
// store's borrowed ζ, or under a statistics model the model's ζ there (its store's inputs, in the
// model's order), and then the law wrapped to read ln(c/c_ref) = ζ − ex (statistics.js
// inConcentrations). With every participant ideal, the base law as it is. rest: the inputs after the
// participants' (the affinity last); excess: the base reads each participant's ex too (srhStat).
// A reaction's fixed participants (definition.js fixedOf: a solid, the solvent, a gas at a set
// pressure, at its μ): their share of its affinity, the constant fixedA = −Σν·μ/RT, which its
// affinity input carries and the channel declares (affinityConstant: layout.js checks the input
// against −Σν·level + it), and what the second law's ledger books as the reservoir's work
// (fixed: { a, name }, probe.js ledger). Nothing where none is fixed.
function fixedShare(rx, where) {
  if (!rx.fixed?.length) return {};
  return { affinityConstant: rx.fixedA, fixed: { a: rx.fixedA, name: `${rx.fixed.join(', ')} in ${where}` } };
}

// A two-state law's params (constitutive.js saturating) over its participants in the law's input
// order, each at its c_ref there (cRef[k]): [v_f, v_r, ln X's constant Σ|ν|·ln(c_ref/K), and each
// one's exponent, |ν| for a reactant with a K (definition.js saturatingOf) and 0 for the rest], v_f
// and v_r times scale (a port's area per volume).
function saturatingParams(rx, cRef, parts = rx.nu, scale = 1) {
  const e = parts.map((t) => (t.K !== undefined ? -t.nu : 0));
  const L0 = parts.reduce((q, t, k) => q + (e[k] ? e[k] * Math.log(cRef[k] / t.K) : 0), 0);
  return [rx.vf * scale, rx.vr * scale, L0, ...e];
}

function kinetics(spec, g, mat, participants, base, params, rest, excess = false) {
  return kineticsOf(participants.map((i) => ({ i, mat, ideal: activity(key.amount(g, i)), zetaOf: (j) => zetaAt(spec, g, j, mat) })), base, params, rest, excess);
}
// The one builder under both: each participant { i, mat (its side's, graded there), ideal (its
// activity input where its statistics are ideal), zetaOf (each of its model's species' ζ input) },
// on whatever node or plane it sits (a face's two sides each their own).
function kineticsOf(parts, base, params, rest, excess = false) {
  const inputs = [], shape = [], blocks = [];
  for (const { i, mat, ideal, zetaOf } of parts) {
    const k = mat.modelOf?.[i] ?? -1;
    if (k < 0) { inputs.push(ideal); shape.push(0); continue; }
    const md = mat.models[k], M = modelAt(md, mat);
    inputs.push(...md.species.map(zetaOf));
    shape.push(M.length); blocks.push(mat.slotOf[i], ...M);
  }
  if (!blocks.length) return { law: base, params, inputs: [...inputs, ...rest] };
  return { law: inConcentrations(base, params.length, parts.length + rest.length, shape, excess), params: [...params, ...blocks], inputs: [...inputs, ...rest] };
}
const modelled = (mat, ...ids) => ids.some((i) => (mat.modelOf?.[i] ?? -1) >= 0);

// The same at a face's plane: each participant's ζ there (zetaOf(j), η − zφ̂_plane − μ°/RT), under a
// model its model's ζ there in the model's order, so the law reads ln(c/c_ref) = ζ − ex at the plane.
// (Where the plane is a diffuse layer's, its ions are ideal, definition.js layerIsIdeal: a modelled
// participant there is neutral, its ζ at the plane the edge's.) rest and excess as kinetics's.
function planeKinetics(mat, participants, zetaOf, base, params, rest, excess = false) {
  return kineticsOf(participants.map((i) => ({ i, mat, ideal: zetaOf(i), zetaOf })), base, params, rest, excess);
}

// SRH's trap levels at a node: n₁ (the law's, or n_i there by default) and p₁ = n_i²/n₁, with
// n_i² = c_ref,n c_ref,p e^{−(μ°_n + μ°_p)/RT} from the node's μ° and c_ref (a graded region's;
// ideal statistics, srhStat scaling the emission by γ)
function srhLevels(mat, n, p, given, RT) {
  const ni2 = mat.cRef[n] * mat.cRef[p] * Math.exp(-(mat.mu0[n] + mat.mu0[p]) / RT);
  const n1 = given ?? Math.sqrt(ni2);
  return { n1, p1: ni2 / n1 };
}

// A bulk reaction, at every node of every region whose material it runs in: mass action, its
// forward rate reading the reactants' concentrations; or SRH or Auger on a negative and a positive
// carrier, reading both carriers' (kinetics, above: an ideal store's activity is its c/c_ref). The
// affinity is −Σν·η whatever the statistics. A graded region's c_ref and μ° are the node's.
function reaction(spec, k, r) {
  const { grid, regions, materials, reactions } = spec;
  const rx = reactions[k], m = regions[r].material, base = materials[m];
  const channels = [];
  const reactants = rx.nu.filter((p) => p.nu < 0);
  for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
    const vol = grid.vol[g], mat = gradedAt(base, regions[r], grid.x[g]);
    if (!(vol > 0)) continue;
    const a = affine(rx.nu.map(({ i, nu }) => [key.eta(g, i), -nu]), rx.fixedA);
    const nu = rx.nu.map(({ i, nu }) => [key.eta(g, i), nu]);
    let built, generation = false;
    if (rx.law === 'massAction') {
      // fed by its fixed participants alone: every other participant made, or every one taken
      generation = rx.fixed?.length > 0 && (rx.nu.every((t) => t.nu > 0) || rx.nu.every((t) => t.nu < 0));
      let pre = rx.kf[m] * vol;
      for (const { i, nu: v } of reactants) for (let q = 0; q < -v; q++) pre *= mat.cRef[i];
      built = kinetics(spec, g, mat, reactants.map(({ i }) => i), massAction, [pre, ...reactants.map(({ nu: v }) => -v)], [a]);
    } else {
      const { n, p } = rx.carriers, P = rx.params[m];
      if (rx.law === 'auger') built = kinetics(spec, g, mat, [n, p], auger, [vol, mat.cRef[n], mat.cRef[p], P.Cn, P.Cp], [a]);
      else {
        const { n1, p1 } = srhLevels(mat, n, p, P.n1, spec.RT);
        if (!modelled(mat, n, p)) built = kinetics(spec, g, mat, [n, p], srh, [vol, mat.cRef[n], mat.cRef[p], P.tauP, P.tauN, P.tauP * n1 + P.tauN * p1], [a]);
        else built = kinetics(spec, g, mat, [n, p], srhStat, [vol, mat.cRef[n], mat.cRef[p], P.tauP, P.tauN, P.tauP * n1, P.tauN * p1], [a], true);
      }
    }
    channels.push({ id: `rx${k}@${g}`, carries: 'species', secondLaw: 'dissipative', nu, support: [[g, vol]], ...fixedShare(rx, rx.path), ...(generation && { generation }), ...built });
  }
  return { id: `reaction:${k}@${r}`, unknowns: [], channels, stores: [], holds: [], ties: [] };
}

// An internal port (definition.js portsOf; the second host of a face's
// processes): at each node g of its window, weighted by its share of the window (w_g, m of window
// per m² of cross-section) and its electrode there (a·w_g):
// - a plate store of charge, C·(V − zeroCharge − φ_g) per area on the port's side, in the node's
//   Gauss row (at ε = 0 its neutrality ρ + aσ = 0), the port's terminal's charge;
// - each gate (a state of the node's block, its fraction on its own row), relaxed by a modulating
//   channel at α(1 − x) − βx in the membrane's voltage there, V_m = φ_g − (V − zeroCharge);
// - each species link: a held ('equilibrium') level holds η at each node inside the window at the
//   outside's (not an unknown: its supply the held box's completed balance, the port's); a
//   conductance or exchange, a dissipative channel from the port's outside level for that species
//   (one unknown outside every block, held at its level: z·(V̂ + offset/V_T), or μ/RT) to the
//   node, w·k·(η_out − η), k = G·RT/(z²F²) or k, gated by Π x^p of the node's gates;
// - each surface species: its level (an unknown of the node's block, kind 'level'; a species index
//   past the device's, its own) and its amount a·w·Γ·θ on a Langmuir lattice of the node's sites
//   (statistics.js's lattice, c_ref = c_max = Γ, so ζ = ln(θ/θ₀));
// - each reaction, Butler–Volmer as at a conductor's face, its prefactor in concentrations
//   (kinetics()'s: an ideal participant's borrowed ζ, a modelled one's ln(c/c_ref) through its
//   model's excess, a surface species' coverage θ through its lattice's), times θ₀^(m − αΔ)
//   (adsorption.js sited) where it meets the surface, its outside one (the terminal species) at
//   activity 1 and at the port's outside level of it. A host's inserted species is read at its
//   lattice's activity e^ζ, its transition state taking a site: times (1 − θ)^|ν| (host.js vacant).
// Driven by a current or through a resistance, its voltage is an unknown (layout makes it global:
// it is read across the window), its row the port's current.
function port(spec, k) {
  const { species, VT, RT } = spec, p = spec.ports[k], name = p.name;
  const unknowns = [], channels = [], stores = [], holds = [];
  const outside = (i) => key.portOutside(name, i), outsides = new Set();
  // the outside phase's level of species i: z·(V̂ + offset/V_T), or a neutral one's μ/RT
  const levelOf = (i, l) => (species[i].z === 0 ? affine([], l.mu / RT, [], [[i, 1]]) : affine([], (species[i].z * l.offset) / VT, [[name, species[i].z]], [[i, 1]]));
  const outsideLevel = (i, level) => {
    if (outsides.has(i)) return;
    outsides.add(i);
    unknowns.push({ key: outside(i), block: null, kind: 'level', species: i, gauge: species[i].z, chem: i });
    holds.push({ key: outside(i), terminal: name, level });
  };
  if (p.terminal !== null && p.reactions.length) outsideLevel(p.terminal, levelOf(p.terminal, { offset: p.offset }));
  const gateKey = (q, g) => `pgate@${name}:${q}:${g}`, surfKey = (s, g) => `psurf@${name}:${s}:${g}`, covId = (s, g) => `pcov@${name}:${s}:${g}`;
  const host = spec.materials[spec.regions[p.region].material];
  // held levels: each node inside the window, at the outside's
  species.forEach((sp, i) => {
    const l = p.links[i];
    if (l?.type !== 'equilibrium') return;
    const level = levelOf(i, l);
    for (const g of l.held) holds.push({ key: key.eta(g, i), terminal: name, level });
  });
  for (const { g, w } of p.nodes) {
    const A = (p.area ?? 0) * w; // m² of electrode per m² of cross-section at this node
    if (p.capacitance) {
      stores.push({
        id: `pcap@${name}:${g}`, of: 'charge', gauss: key.phi(g), box: g, measure: A, terminal: name,
        law: linear, params: [(p.capacitance.C * A * VT) / FARADAY], inputs: [affine([[key.phi(g), -1]], -p.capacitance.zeroCharge / VT, [[name, 1]])],
      });
    }
    // gates: each a fraction at the node, in the membrane's voltage there
    p.gates.forEach((gt, q) => {
      const x = gateKey(q, g), r = (y) => [y.type, y.rate, y.midpoint, y.scale];
      unknowns.push({ key: x, block: `n${g}`, kind: 'state', node: g, gauge: 0 });
      stores.push({ id: x, of: 'state', row: x, box: g, measure: 1, law: linear, params: [1], inputs: [affine([[x, 1]])], seed: NaN });
      channels.push({ id: x, carries: 'state', secondLaw: 'modulating', bounds: [0, 1], nu: [[x, 1]], support: [[g, w]],
        law: hhGate, params: [VT, ...r(gt.alpha), ...r(gt.beta)], inputs: [affine([[x, 1]]), affine([[key.phi(g), 1]], p.capacitance.zeroCharge / VT, [[name, -1]])] });
    });
    // exchange links: from the outside level to the node, gated where the link names gates
    species.forEach((sp, i) => {
      const l = p.links[i];
      if (!l || l.type === 'equilibrium') return;
      outsideLevel(i, levelOf(i, l));
      const kk = l.type === 'conductance' ? (l.G * RT) / (sp.z * sp.z * FARADAY * FARADAY) : l.k;
      const inputs = [affine([[outside(i), 1], [key.eta(g, i), -1]])];
      channels.push({
        id: `plink@${name}:${i}:${g}`, carries: 'species', secondLaw: 'dissipative', nu: [[outside(i), -1], [key.eta(g, i), 1]], support: [[g, w]],
        ...(l.gates.length === 0 ? { law: linear, params: [kk * w], inputs } : {
          law: gated(linear, 1, l.gates.length), params: [kk * w, ...l.gates.map((x) => x.power)], inputs: [...inputs, ...l.gates.map((x) => affine([[gateKey(x.gate, g), 1]]))],
        }),
      });
    });
    // the electrode's surface: a Langmuir lattice of its sites, Γ per area of electrode
    const m = p.surface.length, M = m ? [KIND.lattice, m, p.surface[0].capacity, ...p.surface.map((sf) => sf.capacity)] : null;
    if (m) {
      const G = p.surface[0].capacity;
      const zeta = (s) => affine([[surfKey(s, g), 1]], -p.surface[s].mu0 / RT);
      p.surface.forEach((sf, s) => {
        unknowns.push({ key: surfKey(s, g), block: `n${g}`, kind: 'level', species: sf.index, node: g, gauge: 0 });
        stores.push({ id: covId(s, g), of: 'species', row: surfKey(s, g), box: g, measure: A, statistic: `psurf@${name}:${g}`,
          law: statStore, params: [A, s, ...M], seed: A * G * sf.theta0, inputs: Array.from({ length: m }, (_, q) => zeta((s + q) % m)) });
      });
    }
    p.reactions.forEach((rx, q) => {
      const keyOf = (t) => (t.at === 'outside' ? outside(t.i) : t.at === 'surface' ? surfKey(t.s, g) : key.eta(g, t.i));
      // (the node's participants that store: a conductor's carrier, a host's, has activity 1)
      const free = rx.nu.filter((t) => t.at === 'surface' || (t.at === 'node' && host.conductor?.species !== t.i));
      const exps = rx.mhc || rx.law === 'saturating' ? null : free.map((t) => (t.nu < 0 ? -t.nu * (1 - rx.alpha) : t.nu * rx.alpha));
      // its prefactor in concentrations, as kinetics() writes a face's or a bulk reaction's: each node
      // participant an ideal store's borrowed ζ, or under a statistics model the model's ζ there; each
      // surface species its lattice's ζ (ln(θ/θ₀)), read as ln(c/c_ref) = ln θ through the lattice's
      // excess, ln(1 + Σw) = −ln θ₀ (statistics.js inConcentrations, excessOf)
      const reg = spec.regions[p.region], mat = gradedAt(host, reg, spec.grid.x[g]), zs = (s) => affine([[surfKey(s, g), 1]], -p.surface[s].mu0 / RT);
      const inputs = [], shape = [], blocks = [];
      for (const t of free) {
        // (Marcus–Hush–Chidsey's reads a surface species at its Langmuir activity, ζ = ln(θ/θ₀), below)
        if (t.at === 'surface' && rx.mhc) { inputs.push(zs(t.s)); shape.push(0); continue; }
        if (t.at === 'surface') { inputs.push(...p.surface.map((_, s) => zs(s))); shape.push(M.length); blocks.push(t.s, ...M); continue; }
        const k = mat.modelOf?.[t.i] ?? -1;
        if (k < 0) { inputs.push(activity(key.amount(g, t.i))); shape.push(0); continue; }
        const md = mat.models[k], Mm = modelAt(md, mat);
        inputs.push(...md.species.map((j) => zetaAt(spec, g, j, mat))); shape.push(Mm.length); blocks.push(mat.slotOf[t.i], ...Mm);
      }
      inputs.push(affine(rx.nu.map((t) => [keyOf(t), -t.nu]), rx.fixedA));
      const kind = rx.law === 'saturating' ? saturating : rx.mhc ? marcus : butlerVolmer;
      let law = kind, params = rx.law === 'saturating' ? saturatingParams(rx, free.map((t) => mat.cRef[t.i]), free, A)
        : rx.mhc ? [rx.k0 * A, rx.mhc.lam, rx.mhc.I0, ...free.map((t) => t.nu)] : [rx.k0 * A, rx.alpha, ...exps];
      if (blocks.length) { law = inConcentrations(kind, params.length, free.length + 1, shape); params = [...params, ...blocks]; }
      // and on a surface, its transition state's bare sites: with the prefactor at the coverages,
      // θ₀^(m − αΔ) makes 1.x's Langmuir kinetics, forward ∝ θ₀^m, backward ∝ θ₀^(m − Δ) (adsorption.js sited).
      // Marcus–Hush–Chidsey's, 1.x's ln P + m·ln θ₀ and ln Q + (m − Δ)·ln θ₀ with each surface species at
      // its θ: read at ln(θ/θ₀), its a° the standard one, and θ₀^(m + R) on the whole (R its surface
      // reactants' Σ|ν|), the same rate
      // in a host, each inserted participant's transition state takes one of its lattice's sites:
      // times (1 − θ)^|ν| (host.js vacant), its exchange current vanishing as the lattice fills
      const lattice = free.filter((t) => t.at === 'node' && host.inserted?.has(t.i));
      if (lattice.length) {
        law = vacant(law, inputs.length, lattice.length, params.length);
        params = [...params, ...lattice.flatMap((t) => {
          const q = host.inserted.get(t.i);
          return q.table ? [Math.abs(t.nu), q.table.length, ...q.table] : [Math.abs(t.nu), 1, q.g];
        })];
        for (const t of lattice) inputs.push(activity(key.amount(g, t.i)));
      }
      const R = rx.nu.reduce((t, x) => t + (x.at === 'surface' && x.nu < 0 ? -x.nu : 0), 0), K = rx.mhc ? rx.bare + R : rx.bare - rx.alpha * rx.delta;
      if (m && (rx.mhc ? K !== 0 : rx.bare !== 0 || rx.delta !== 0 || free.some((t) => t.at === 'surface'))) {
        law = sited(law, inputs.length, m); params = [...params, K]; inputs.push(...p.surface.map((_, s) => zs(s)));
      }
      channels.push({ id: `pbv${q}@${name}:${g}`, carries: 'species', secondLaw: 'dissipative', nu: rx.nu.map((t) => [keyOf(t), t.nu]), support: [[g, w]], ...fixedShare(rx, `ports['${name}'].reactions[${q}]`), law, params, inputs });
    });
  }
  if (p.drive !== 'V') {
    const v = key.terminalV(name);
    unknowns.push({ key: v, block: `n${p.nodes[0].g}`, kind: 'V', terminal: name, gauge: 1 });
    if (p.drive === 'I') {
      channels.push({ id: `source@${name}`, carries: 'charge', secondLaw: 'driven', work: { by: 'drive', name: `the current source at port ${name}` },
        nu: [[v, 1]], support: [], law: source, params: [1], inputs: [{ terms: [], constant: 0, applied: [[name, 1]] }] });
    } else {
      channels.push({ id: `series@${name}`, carries: 'charge', secondLaw: 'dissipative', nu: [[v, 1]], reservoir: [[name, -1]], support: [],
        law: linear, params: [VT / (p.R * FARADAY)], inputs: [{ terms: [[v, -1]], constant: 0, applied: [[name, 1]] }] });
    }
  }
  return { id: `port:${name}`, unknowns, channels, stores, holds, ties: [] };
}

// A light (definition.js lightOf): at each node of a material that takes it whose box reaches into [from, to], a
// driven channel making its species at the rate the light deposits in the box's part of it (mol/s; mol/(m²·s)
// planar), its work the light's, named: constant (r ≠ 0 at A = 0), so the second-law ledger counts what it
// brings in at the made species' levels (probe.js ledger). Beer–Lambert's flux Φ is per area at the face it
// enters by, and through a cross-section the beam spreads or converges with it, its photons conserved:
// A(x)·Φ(x) = A_entry·Φ·e^{−τ(x)}, τ the optical depth between the entry and x, Σ α_m × the length of material m
// on the way, so each box takes A_entry times the planar closed form, Φ·(e^{−τ(a)} − e^{−τ(b)}), and the light
// makes A_entry·Φ·(1 − e^{−τ}) on any grid. A material its alpha doesn't name is transparent to it, so a window in
// front passes the beam intact, and runs of one material, or of several, share one beam. What isn't
// absorbed leaves the device. (G per volume times A(x) would not conserve photons: many pairs per absorbed
// photon lit outward from a small r₀, under one lit inward.) A uniform rate is per volume, rate·∫A dx over
// the box.
function light(spec, k) {
  const { grid, regions } = spec, lt = spec.light[k], channels = [];
  regions.forEach((reg, r) => {
    const beam = lightBeam(spec, lt, reg.material);
    if (!beam) return;
    for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
      const lo = g === grid.regionStart[r] ? grid.x[g] : grid.x[g] - grid.segLength[g - 1] / 2;
      const hi = g === grid.regionEnd[r] ? grid.x[g] : grid.x[g] + grid.segLength[g] / 2;
      const a = Math.max(lo, lt.from), b = Math.min(hi, lt.to);
      if (!(b > a)) continue;
      const rate = beam.total(a, b);
      if (!(rate > 0)) continue;
      channels.push({
        id: `light@${lt.name}:${g}`, carries: 'species', secondLaw: 'driven', work: { by: 'light', name: `light '${lt.name}'` },
        nu: lt.makes.map((t) => [key.eta(g, t.i), t.nu]), support: [[g, b - a]], law: constant, params: [rate], inputs: [],
      });
    }
  });
  return { id: `light:${lt.name}`, unknowns: [], channels, stores: [], holds: [], ties: [] };
}

// A light as one of its materials takes it (null for a material it doesn't light): alpha and runs, that material's
// own, the runs clipped to [from, to]; total(a, b), what it makes in a box [a, b] of one run; at(x), what it makes
// per volume at x inside a run and that rate's slope (planar: grid-error.js).
export function lightBeam(spec, lt, material) {
  const own = lt.absorbs.find((q) => q.material === material);
  if (!own) return null;
  const { geometry } = spec, { alpha } = own, A = geometry && geometry.type !== 'planar' ? crossSection(geometry) : null;
  const depth = opticalDepth(spec, lt), entry = A ? A.at(lt.toward === '+x' ? lt.from : lt.to) : 1;
  const total = (a, b) => {
    if (lt.kind === 'uniform') return lt.rate * (A ? A.integral(a, b) : b - a);
    // Φ·(e^{−τ(a)} − e^{−τ(b)}), the box in one run, times the entry's cross-section
    return entry * lt.flux * Math.exp(-depth(lt.toward === '+x' ? a : b)) * -Math.expm1(-alpha * (b - a));
  };
  const at = (x) => {
    if (lt.kind === 'uniform') return { value: lt.rate, slope: 0 };
    const value = alpha * lt.flux * Math.exp(-depth(x));
    return { value, slope: (lt.toward === '+x' ? -1 : 1) * alpha * value };
  };
  return { from: lt.from, to: lt.to, alpha, runs: runsOf(spec, lt, material), total, at };
}

// a material's runs within a light's [from, to]
const runsOf = ({ grid, regions }, lt, material) => regions.flatMap((reg, r) => (reg.material === material ? [[Math.max(grid.x[grid.regionStart[r]], lt.from), Math.min(grid.x[grid.regionEnd[r]], lt.to)]] : [])).filter(([a, b]) => b > a);
// τ(x): each material's α times the length of it between a beam's entry and x
function opticalDepth(spec, lt) {
  const each = lt.absorbs.map(({ material, alpha }) => ({ alpha, runs: runsOf(spec, lt, material) }));
  return (x) => each.reduce((t, { alpha, runs }) => t + alpha * runs.reduce((q, [a, b]) => q + (lt.toward === '+x' ? Math.max(0, Math.min(b, x) - a) : Math.max(0, b - Math.max(a, x))), 0), 0);
}
/** What of a beam leaves the device unabsorbed (mol/(m²·s), or mol/s through a cross-section), at its definition's flux. */
export function transmitted(spec, lt) {
  const { geometry } = spec, A = geometry && geometry.type !== 'planar' ? crossSection(geometry) : null;
  return (A ? A.at(lt.toward === '+x' ? lt.from : lt.to) : 1) * lt.flux * Math.exp(-opticalDepth(spec, lt)(lt.toward === '+x' ? lt.to : lt.from));
}

/** The records of a normalised definition, in a fixed order. */
export function records(spec) {
  const out = [];
  spec.regions.forEach((_, r) => out.push(material(spec, r)));
  spec.regions.forEach((_, r) => out.push(segments(spec, r)));
  spec.faces.forEach((_, f) => out.push(face(spec, f)));
  out.push(contact(spec, 'left'), contact(spec, 'right'));
  spec.ports.forEach((_, k) => out.push(port(spec, k)));
  spec.reactions.forEach((rx, k) => spec.regions.forEach((reg, r) => {
    if (rx.runs[reg.material]) out.push(reaction(spec, k, r));
  }));
  (spec.light ?? []).forEach((_, k) => out.push(light(spec, k)));
  return out;
}
