// Features → fact records. Each built-in feature instance of a normalised definition (a region's
// material, its segments, a face, a contact, a bulk reaction in a region) compiles to one record
// in the schema of the 2.0 facts report (~/.cache/driftlet-claude/2.0/facts/report.md), adapted:
//
//   record = { id, unknowns, channels, stores, holds, ties }
//   unknown = { key, block, kind, species?, node?, gauge, chem? }
//     key: a stable physical key ('phi@g', 'eta@g:i', 'face@f:D', 'contact@left:N:i', …);
//     block: the geometric block it lives in ('n<g>' a node, 'f<f>' a face);
//     gauge: its shift per unit of the electrical gauge (φ̂ + s, η_i + z_i·s): 1, z_i or 0;
//     chem: the species whose reference shift moves it by one unit (η_i), if any.
//   channel = { id, carries: 'species' | 'charge', nu: [[rowKey, ν]], terminal?, support, join,
//               passive, slot?, law?, params?, inputs? }
//     nu: signed endpoints on balance rows (an η key) or Gauss rows (a φ̂ key), + produced;
//     terminal: { name, charge } for an exchange with a terminal's outside phase (charge per unit
//       rate into the device), or { name, displacement: 1 } for a terminal plate's charge;
//     join: 'equilibrium' for an ideal link (its rate a multiplier), 'rate' for a kinetic one;
//     slot: the unknown that carries its rate (a multiplier, or a rate with its own row);
//     law, params, inputs: its constitutive rate (constitutive.js) of affine inputs
//       { terms: [[key, w]], constant, drive: [[terminal, w]] } (drive: × V̂_t = V_t/V_T).
//   store = { id, of, row?, gauss?, charge, box, measure, law, params, inputs, seed? }
//     row: the balance row whose storage it is (an amount, mol/m²); gauss: the Gauss row its
//     charge sits in (charge weight in mol of charge per unit amount); seed: its amount at the
//     start where the definition prescribes one (c0 × the box), NaN where it doesn't.
//   hold = { slot, what, inputs?: [affine] }: the slot's own row pins a quantity to the drive:
//     what: { kind: 'level', species, node } | { kind: 'phi', node } | { kind: 'neutrality', node };
//     a neutrality row is built by the assembler from the box's charge stores (a derived fact).
//   tie  = { slot, what, inputs: [affine] }: the slot's own row ties two internal quantities
//     (equal levels across a face, a φ̂ jump by a dipole).
//
// Units: balance rows mol/(m²·s), Gauss rows mol/m² (charge/F), amounts mol/m², levels in RT.
// Nothing outside this file reads a feature's kind: every pass reads these roles.
import { FARADAY, EPS0 } from './constants.js';
import { sg, linear, massAction, ideal, constant } from './constitutive.js';

export const key = {
  phi: (g) => `phi@${g}`,
  eta: (g, i) => `eta@${g}:${i}`,
  faceD: (f) => `face@${f}:D`,
  faceN: (f, i) => `face@${f}:N:${i}`,
  contactN: (side, i) => `contact@${side}:N:${i}`,
  contactD: (side) => `contact@${side}:D`,
};

const affine = (terms, constant = 0, drive = []) => ({ terms, constant, drive });

// A region's material: φ̂ and each present species' η at every node, the species' stored amounts
// (with their charge in Gauss) and the fixed charge.
function material(spec, r) {
  const { grid, regions, materials, species, RT } = spec;
  const reg = regions[r], mat = materials[reg.material];
  const unknowns = [], stores = [];
  for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
    const block = `n${g}`, vol = grid.vol[g];
    unknowns.push({ key: key.phi(g), block, kind: 'phi', node: g, gauge: 1 });
    species.forEach((sp, i) => {
      if (!mat.present[i]) return;
      unknowns.push({ key: key.eta(g, i), block, kind: 'level', species: i, node: g, gauge: sp.z, chem: i });
      stores.push({
        id: `amount@${g}:${i}`, of: 'species', species: i, row: key.eta(g, i), gauss: key.phi(g), charge: sp.z,
        box: g, measure: vol, law: ideal, params: [vol * mat.cRef[i]], seed: vol * reg.c0[i],
        inputs: [affine([[key.eta(g, i), 1], [key.phi(g), -sp.z]], -mat.mu0[i] / RT)],
      });
    });
    if (reg.fixedCharge !== 0) {
      stores.push({ id: `fixed@${g}`, of: 'charge', gauss: key.phi(g), charge: 1, box: g, measure: vol, law: constant, params: [vol * reg.fixedCharge / FARADAY], inputs: [] });
    }
  }
  return { id: `region:${r}`, unknowns, channels: [], stores, holds: [], ties: [] };
}

// A region's segments: a Scharfetter–Gummel flux per mobile species and the displacement.
function segments(spec, r) {
  const { grid, regions, materials, species, RT } = spec;
  const mat = materials[regions[r].material];
  const epsHat = (mat.epsr * EPS0 * RT) / (FARADAY * FARADAY); // ε·RT/F²: D/F per unit Δφ̂·m
  const channels = [];
  for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
    const h = grid.segLength[g], L = g, R = g + 1;
    species.forEach((sp, i) => {
      if (!mat.present[i] || !(mat.D[i] > 0)) return;
      const z = sp.z;
      channels.push({
        id: `sg@${g}:${i}`, carries: 'species', nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]],
        support: [[L, h / 2], [R, h / 2]], join: 'rate', passive: true,
        law: sg, params: [(mat.D[i] / h) * mat.cRef[i]],
        inputs: [
          affine([[key.eta(L, i), 1], [key.phi(L), -z]], -mat.mu0[i] / RT),
          affine([[key.eta(R, i), 1], [key.phi(R), -z]], -mat.mu0[i] / RT),
          affine([[key.eta(R, i), 1], [key.eta(L, i), -1]]),
          affine([[key.phi(R), z], [key.phi(L), -z]]),
        ],
      });
    });
    channels.push({
      id: `disp@${g}`, carries: 'charge', nu: [[key.phi(L), -1], [key.phi(R), 1]], support: [[L, h / 2], [R, h / 2]],
      join: 'rate', passive: false, law: linear, params: [epsHat / h], inputs: [affine([[key.phi(L), 1], [key.phi(R), -1]])],
    });
  }
  return { id: `segments:${r}`, unknowns: [], channels, stores: [], holds: [], ties: [] };
}

// A face between regions f and f+1, pinned: its displacement and each linked species' flux are
// unknowns of the face block, their rows the face's laws (a φ̂ jump, equal levels).
function face(spec, f) {
  const { grid, faces, species, VT } = spec;
  const L = grid.regionEnd[f], R = grid.regionStart[f + 1], block = `f${f}`;
  const unknowns = [{ key: key.faceD(f), block, kind: 'D', gauge: 0 }];
  const channels = [{
    id: `faceD@${f}`, carries: 'charge', nu: [[key.phi(L), -1], [key.phi(R), 1]], support: [], join: 'equilibrium',
    passive: false, slot: key.faceD(f),
  }];
  const ties = [{ slot: key.faceD(f), what: { kind: 'phi-jump', nodes: [L, R] }, inputs: [affine([[key.phi(R), 1], [key.phi(L), -1]], -faces[f].dipole / VT)] }];
  species.forEach((sp, i) => {
    if (faces[f].links[i] !== 'equilibrium') return;
    const slot = key.faceN(f, i);
    unknowns.push({ key: slot, block, kind: 'flux', species: i, gauge: 0 });
    channels.push({
      id: `faceN@${f}:${i}`, carries: 'species', nu: [[key.eta(L, i), -1], [key.eta(R, i), 1]], support: [],
      join: 'equilibrium', passive: true, slot,
    });
    ties.push({ slot, what: { kind: 'level-equal', species: i, nodes: [L, R] }, inputs: [affine([[key.eta(R, i), 1], [key.eta(L, i), -1]])] });
  });
  return { id: `face:${f}`, unknowns, channels, stores: [], holds: [], ties };
}

// A contact: its outside phase's levels, a rigid ladder slid by the terminal voltage. Each
// species in equilibrium is supplied through a flux slot whose row holds its level; the φ law is
// a plate charge into the end box's Gauss row (a slot holding neutrality or φ̂, or a capacitor).
function contact(spec, side) {
  const { grid, species, contacts, RT, VT } = spec;
  const c = contacts[side], g = side === 'left' ? 0 : grid.nNodes - 1, block = `n${g}`;
  const unknowns = [], channels = [], holds = [];
  species.forEach((sp, i) => {
    const link = c.links[i];
    if (link.type !== 'equilibrium') return;
    const slot = key.contactN(side, i);
    unknowns.push({ key: slot, block, kind: 'flux', species: i, gauge: 0 });
    channels.push({
      id: `contactN@${side}:${i}`, carries: 'species', nu: [[key.eta(g, i), 1]], terminal: { name: side, charge: sp.z },
      support: [[g, 1]], join: 'equilibrium', passive: true, slot,
    });
    // η = z(V̂ + offset/V_T), or μ/RT for a neutral species
    const input = sp.z === 0 ? affine([[key.eta(g, i), 1]], -link.mu / RT)
      : affine([[key.eta(g, i), 1]], (-sp.z * link.offset) / VT, [[side, -sp.z]]);
    holds.push({ slot, what: { kind: 'level', species: i, node: g }, inputs: [input] });
  });
  const phi = c.phi;
  if (phi.type === 'bulk' || phi.type === 'pinned') {
    const slot = key.contactD(side);
    unknowns.push({ key: slot, block, kind: 'D', gauge: 0 });
    channels.push({
      id: `contactD@${side}`, carries: 'charge', nu: [[key.phi(g), 1]], terminal: { name: side, displacement: 1 },
      support: [[g, 1]], join: 'equilibrium', passive: false, slot,
    });
    holds.push(phi.type === 'bulk'
      ? { slot, what: { kind: 'neutrality', node: g, box: key.phi(g) } }
      : { slot, what: { kind: 'phi', node: g }, inputs: [affine([[key.phi(g), 1]], phi.zeroCharge / VT, [[side, -1]])] });
  } else if (phi.type === 'capacitive') {
    // D into the device = C·((V − zeroCharge) − φ_edge), as mol/m² of charge: Ĉ = C·V_T/F
    channels.push({
      id: `contactC@${side}`, carries: 'charge', nu: [[key.phi(g), 1]], terminal: { name: side, displacement: 1 },
      support: [[g, 1]], join: 'rate', passive: false, law: linear, params: [(phi.C * VT) / FARADAY],
      inputs: [affine([[key.phi(g), -1]], -phi.zeroCharge / VT, [[side, 1]])],
    });
  }
  return { id: `contact:${side}`, unknowns, channels, stores: [], holds, ties: [] };
}

// A bulk reaction, at every node of every region whose material it runs in: mass action.
function reaction(spec, k, r) {
  const { grid, regions, materials, species, reactions, RT } = spec;
  const rx = reactions[k], m = regions[r].material, mat = materials[m], kf = rx.kf[m];
  const channels = [];
  const reactants = rx.nu.filter((p) => p.nu < 0);
  for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
    const vol = grid.vol[g];
    if (!(kf > 0 && vol > 0)) continue;
    let pre = kf * vol;
    for (const { i, nu } of reactants) for (let q = 0; q < -nu; q++) pre *= mat.cRef[i];
    const zeta = reactants.map(({ i }) => affine([[key.eta(g, i), 1], [key.phi(g), -species[i].z]], -mat.mu0[i] / RT));
    const a = affine(rx.nu.map(({ i, nu }) => [key.eta(g, i), -nu]));
    channels.push({
      id: `rx${k}@${g}`, carries: 'species', nu: rx.nu.map(({ i, nu }) => [key.eta(g, i), nu]), support: [[g, vol]],
      join: 'rate', passive: true, law: massAction, params: [pre, ...reactants.map(({ nu }) => -nu)], inputs: [...zeta, a],
    });
  }
  return { id: `reaction:${k}@${r}`, unknowns: [], channels, stores: [], holds: [], ties: [] };
}

/** The records of a normalised definition, in a fixed order. */
export function records(spec) {
  const out = [];
  spec.regions.forEach((_, r) => out.push(material(spec, r)));
  spec.regions.forEach((_, r) => out.push(segments(spec, r)));
  spec.faces.forEach((_, f) => out.push(face(spec, f)));
  out.push(contact(spec, 'left'), contact(spec, 'right'));
  spec.reactions.forEach((rx, k) => spec.regions.forEach((reg, r) => {
    if (rx.kf[reg.material] > 0) out.push(reaction(spec, k, r));
  }));
  return out;
}
