// Readouts of a state, in 1.x's units and node layout (through a cross-section, definition.js geometry,
// currents, supplies, charges and amounts are totals: A, mol/s, C, mol; concentrations and a face's
// rates per volume and per area as ever): solution(model, state) →
// (… and electrolytes: each region of one cation and one anion, per node { x, c (the salt's), t0plus,
// conductivity (S/m), thermodynamicFactor }, read from the model's transport and statistics:
// transportAt, at this file's end; and mixtures: each Maxwell–Stefan region's { region, name,
// closure ('total' | 'volumes'), ends ({ left, right }: 'open' | 'closed'), x (segment midpoints),
// velocity (the volume-averaged velocity per segment, m/s), compression (ε in Σ v̄c = 1 + ε, for a
// gas p/p₀ − 1; null where an end is open) })
// { x, region, phi (V), mu: { species: J/mol per node, NaN where absent }, c, V, Vstd (per species
// and node: speciesProfiles, below), terminals: { name: { V, current, charge, supply: { species:
// mol/(m²·s) into the device, its held boxes' supplies of it } } }, supply, amounts, faces,
// electrodes, resolution, neutralBulk, ports, bulkReactions, faceReactions and light (each reaction's
// and each light's rates: reactionRates, below), gridLayers (each layer on the grid, its kind, nodes, resolution and
// estimated error: conditions.js layerResolution), muStd (μ° + zFφ per species and node: standardLevels,
// below), flux (each species' flux toward +x across each segment: fluxAlongX), faceReadouts (each
// face's flux, displacement, made, oneWay, V, dipole and diffuse layers: faceReadouts), warnings,
// workspace }. Each is evaluated from the same channels
// and stores as the residual (one assembly at the state). A held level is its hold's drive value
// (at a terminal driven by a current or through a resistance, its level reads the terminal's V,
// an unknown: a terminal's V is the drive's where held at a voltage, else that unknown's);
// a terminal's current is F·Σ z·(its held boxes' supplies) (where its voltage is an unknown, its
// source's rate: I, or (V_app − V)/R; at a steady state of two terminals the other's is minus that, and
// one no steady current can pass reads 0, facts.js forcedCurrent),
// each supply the held box's completed
// balance (its readback, ws.R: every channel at the box; at a steady state its storage doesn't
// change), positive into the device (conduction; a steady state's displacement current is zero);
// a stepped state includes the accepted time formula’s supply and displacement currents;
// its charge is F·Q_t (C/m², its plate stores and its boxes' Gauss readbacks). supply lists each
// hold's readback: { key, terminal, kind: 'supply' (mol/(m²·s)) | 'charge' (mol/m²), value };
// amounts, each stretch's total (mol/m²); faces, each interior face's ties and gates: { face, name, kind: 'flux'
// (a linked species' flux from the face's left side to its right, mol/(m²·s)) | 'D' (the
// displacement across a pinned φ, C/m²), each a total through the face's cross-section (per m²
// planar: faceReadouts has them per area of the face), species (its name, or null), value, by }, by 'multiplier'
// (a tie kept as an unknown: its value), 'readback' (a shared tie at a steady or initial state:
// a side's completed balance, ties.js) or 'step' (a shared tie at a stepped state: the accepted
// step's reading, its balance with the step's storage change, as the terminal currents are); or
// a gate, { face, name, kind: 'gate', gate (its name), value (its fraction), by: 'state' }; or a
// plane beside a diffuse layer or an inner one, { face, name, kind: 'plane', plane (its name), value (its φ, V),
// by: 'unknown' }; or an adsorbate, { face, name, kind: 'adsorbate', plane, species, theta, mu (J/mol), by: 'unknown' };
// or a conductor face's surface species, { face, name, kind: 'surface', species, theta, mu (J/mol), by: 'unknown' }.
// electrodes, each conductor's face: { face, name, charge (the metal's, C/m²), edgeCell (m), debye
// (the local Debye length at the electrolyte's edge node, from its stored concentrations, m),
// resolution: edgeCell/debye; on an analytic layer, an ε = 0 electrolyte's, debye at the layer's ε,
// resolution 0 and diffuse: true: no cell resolves it, and draw: each reaction's electrolyte
// participants, { reaction (its index on the face), equation, species, theta (N·K/(D·c), the draw's deficit at the plane; where drawn is false, the layer gathers it, and theta is the bulk's offset beside the face, N·|K|/D, against the face's concentration: the face shows the plane's level, test/gathered-draw.test.js), drawn (K > 0),
// shift (the layer drop's change, V_T, its draw would make: draw.js drawReport) } }. layers, each
// analytic diffuse layer: { face, name, side, debye (m), span (its bulk d, m), reach (2e^{−2d/λ_D}:
// conditions.js) }. A charged face's reaction current goes as a Frumkin factor of its
// diffuse drop, so its grid error is far larger than its charge's (a grid that holds the charge to a
// fraction of a percent can leave the current tens of percent off), and errorBound is Newton's distance,
// not the grid's. Its relative error has been at most 0.8·resolution² (second order) in the 26 states
// checked (a Frumkin family's and a Fe³⁺/Fe²⁺ cell's grids): an indicator, not a bound.
// resolution, each side of every conductor or capacitive face whose medium screens on the grid (ε >
// 0, charged species at its edge node; an ε = 0 side's diffuse layer is analytic, grid-free): { face,
// name, side ('left' | 'right'), edgeCell (m), debye (m), resolution: edgeCell/debye }, the
// electrodes' numbers among them. An indicator, not a refusal: nothing checks it, and Newton's
// error bound can't see it. A resolved membrane on a grid that doesn't resolve λ_D is a different
// axon: the HH axon's Hopf (test/axon.test.js) is 9.9% above its converged 8.8504 µA/cm² at a
// worst side's resolution of 44 (19 nm edge cells, λ_D 0.44 nm), 5.9% at 4.2, 0.30% at 0.45 and
// 0.034% at 0.11.
// neutralBulk, each strictly neutral region beside an analytic diffuse layer: { region, name, epsr
// (the layer's), kappa (its least conductivity over its nodes, S/m), onset: kappa/ε (rad/s), where
// the bulk displacement the ε = 0 model leaves out would set in }. An indicator: impedance answers
// above it too.
// ports, each port: { name, x (its window's nodes, and the nodes its held levels hold), nodeCurrent
// (A/m² per node: what its links, reactions and held boxes pass into the device there; a plate's
// charging not included; its total, with the charging, is the terminal's current), shunt
// ((Σ|I_g| − |Σ I_g|)/2: what passes from node to node through the port's outside phase, all of its
// conduction at I = 0, where a large G or a held level shorts the window), beta (with a capacitance:
// aC/(F²Σz²c/RT), its double layer against its window's ions' capacitance, the largest over its
// nodes, at its most dilute; D·aC/κ at equal D and zero charge, falling as a charge draws ions in.
// The Donnan pore is de Levie's line while β ≪ 1 and leaves it as β nears 1, high a, low salt), Vm
// and gates (with gates: per node of its window, V_m = φ − (V − zeroCharge), V, and each gate's
// fraction by its name), theta and bare (with a surface: each species' coverage per node by its name, and
// the bare fraction θ₀ per node, e^{−ex} from the levels, ex the lattice's excess (statistics.js excessOf)) }.
// warnings, what the model solves but can't describe at the state (conditions.js cautions), each model's
// or region's worst node: { kind: 'debye-huckel', record, node, x, lnGamma, kappaA, ionic (mol/m³),
// severity, text } past |ln γ| ≤ 1 or κa ≤ 1; { kind: 'degenerate', record, node, x, species, ratio
// (c/c_ref), severity, text } for ideal e⁻ or h⁺ past a quarter of c_ref. Indicators: nothing refuses.
// A state of one of model's drive variants is read on that variant; one of another device throws,
// naming carry (carry.js): read through another layout, its unknowns would be misread silently.
import { FARADAY, EPS0 } from './constants.js';
import { unscaled } from './unscale.js';
import { evaluateState, workspace, affine } from './assemble.js';
import { stateFacts, forcedCurrent } from './facts.js';
import { wording } from './names.js';
import { tieReadback, sharedEntries } from './ties.js';
import { isDrawn, drawReport } from './draw.js';
import { layerReach, cautions, layerResolution } from './conditions.js';
import { transportMatrix } from './stefan.js';
import { gradedAt } from './definition.js';
import { mixturePlan, transmitted } from './features.js';
import { excessOf, KIND } from './statistics.js';
import { stateModel, FOREIGN } from './carry.js';

// What a face's unknown is read as in solution().faces: 'surface' (a conductor face's surface species,
// a level of its own on the metal's sites), 'adsorbate' (an inner plane's, a level of its own), 'plane'
// (a φ of its own), 'gate', 'D' (a tie of φ: the displacement) or 'flux' (a tie of a species' level:
// its flux). (record.probes plans a face's flux by it: probes.js)
export function faceEntryKind(e) {
  if (e.kind === 'level' && e.surface !== undefined) return 'surface';
  if (e.kind === 'level' && e.tie === undefined) return 'adsorbate';
  if (e.kind === 'phi' && e.tie === undefined) return 'plane';
  if (e.kind === 'state') return 'gate';
  return e.kind === 'D' || e.kind === 'phi' ? 'D' : 'flux';
}

export function solution(model, state) {
  const p = solutionParts(model, state);
  return {
    x: p.x, region: p.region, phi: p.phi, mu: p.mu, c: p.c, V: p.V, Vstd: p.Vstd, muStd: p.muStd, flux: p.flux, terminals: p.terminals, supply: p.supply, faces: p.faces, faceReadouts: p.faceReadouts, electrodes: p.electrodes, resolution: p.resolution, neutralBulk: p.neutralBulk, ports: p.ports, electrolytes: p.electrolytes, mixtures: p.mixtures, bulkReactions: p.bulkReactions, faceReactions: p.faceReactions, light: p.light,
    layers: p.layers, gridLayers: p.gridLayers, warnings: p.warnings, amounts: p.amounts, conserved: p.conserved, workspace: p.workspace,
  };
}

// What the readouts look up among a layout's channels, found once a layout: its terminals' own sources ({ c, t, nu }: a channel
// into terminal t's row), and its reactions and lights ({ c, kind, of, at }: rx<of>@<at node>, bv<of>@<at face>, light@<of>:<at node>).
const once = (make) => { const made = new WeakMap(); return (L) => { let v = made.get(L); if (!v) made.set(L, (v = make(L))); return v; }; };
export const sourcesOf = once((L) => L.channels.flatMap((c) => (c.readback.length ? [] : c.ends.map(({ row, nu }) => ({ c, t: L.terminalSlot.indexOf(row), nu })).filter(({ t }) => t >= 0))));
export const processesOf = (L) => processes(L.channels);
const processes = once((channels) => channels.flatMap((c) => {
  const m = /^(light)@(.*):(\d+)$/.exec(c.id) ?? /^(rx|bv)(\d+)@(\d+)$/.exec(c.id);
  return m ? [{ c, kind: m[1], of: m[1] === 'light' ? m[2] : +m[2], at: +m[3] }] : [];
}));

// solution()'s parts, each made when first read and kept: the same values, computed alike, so a reader of φ,
// V, c and the terminals (a page's frame, a probe at each landing) makes no flux profiles, electrolyte
// transport, face readouts or cautions (made whole, they cost a quarter of a diode page's slider step).
export function solutionParts(model, state) {
  // (a state of one of model's drive variants is read on its own; one of another device is refused: read on
  // model, its unknowns would be another layout's, carry.js)
  // (a failed result has no state: read as one, its undefined is refused by name, not left to a TypeError)
  if (!state || typeof state !== 'object' || !state.u) throw new RangeError(`solution: ${state === undefined || state === null ? `no state (got ${state}): a failed result has none, its reason says why; read the last result that was ok` : 'a state is an object with u and uLo (a solve\'s, an advance\'s or a branch\'s)'}`);
  const own = stateModel(model, state);
  if (!own && state.modelKey !== undefined) throw new RangeError(FOREIGN('solution', state.modelKey));
  model = own ?? model;
  const L = model.layout, { spec } = model, { grid, species } = spec;
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const once = (f) => { let done = false, v; return () => (done ? v : ((done = true), (v = f()))); };
  const wsOf = once(() => evaluateState(model, state.u, state.uLo, Vhat, workspace(model)));
  const levels = once(() => {
    const phi = new Array(grid.nNodes).fill(NaN);
    const mu = Object.fromEntries(species.map((sp) => [sp.name, new Array(grid.nNodes).fill(NaN)]));
    // (a face's own plane, beside a diffuse layer, is no node's φ: it's reported with the face)
    const planes = new Set(L.faces.flatMap((fc) => fc.unknowns.filter((e) => (e.kind === 'phi' || e.kind === 'level') && e.tie === undefined).map((e) => e.slot)));
    for (let s = 0; s < L.n; s++) {
      const g = L.node[s];
      if (planes.has(s)) continue;
      if (L.kind[s] === 'phi') phi[g] = (state.u[s] + state.uLo[s]) * model.VT;
      // (a port's surface species, an index past the device's, is reported with its port)
      else if (L.kind[s] === 'level' && L.species[s] < species.length) mu[species[L.species[s]].name][g] = (state.u[s] + state.uLo[s]) * model.RT;
    }
    // (a shared tie's removed side reads its kept one's: a level as it is, φ̂ with its offset)
    for (const fc of L.faces) for (const e of fc.unknowns) {
      if (e.tie !== 'shared' || e.aliasNode === null) continue;
      const v = state.u[e.slot] + state.uLo[e.slot];
      if (e.kind === 'phi') phi[e.aliasNode] = (v + e.offset) * model.VT;
      else mu[species[e.species].name][e.aliasNode] = v * model.RT;
    }
    const acc = new Float64Array(2);
    for (const h of L.holds) {
      if (h.neutral) continue;
      const rb = L.readbacks[h.readback], value = affine(h.level, state.u, state.uLo, Vhat, acc); // (a current-driven terminal's level reads its V)
      if (h.kind === 'phi') phi[rb.node] = value * model.VT;
      else mu[species[rb.species].name][rb.node] = value * model.RT;
    }
    return { phi, mu };
  });
  const currents = once(() => {
    const ws = wsOf();
    const current = new Float64Array(model.terminals.length);
    const supply = L.readbacks.map((rb) => {
      const value = ws.R[rb.index - L.n];
      if (rb.kind === 'supply') current[rb.terminal] += FARADAY * rb.gauge * value;
      return { key: rb.key, terminal: model.terminals[rb.terminal].name, kind: rb.kind, value };
    });
    // a terminal whose voltage is an unknown: its current is its source's rate, exactly what the drive
    // passes (I, or (V_app − V)/R), not the supplies' sum, which carries their roundings (a diode
    // behind 1e30 Ω·m² read +4.8e-16 A/m² at one terminal and +2.7e-15 at the other for 5e-31). At a
    // steady state with two terminals, the other's is minus it: Kirchhoff, exact there (no charge
    // accumulates), where its supplies' sum read −3.6e-26 for −5e-31.
    const sourced = new Uint8Array(model.terminals.length);
    for (const { c, t, nu } of sourcesOf(L)) { current[t] = FARADAY * nu * (c.slot >= 0 ? state.u[c.slot] + state.uLo[c.slot] : ws.rate[c.index]); sourced[t] = 1; }
    // (and at a steady state, a terminal no steady current can pass, facts.js forcedCurrent, whose current
    // isn't its source's: 0, exact there, the conserved amount its charge enters standing still, where its
    // supplies' sum is its held boxes' balance at whatever the state's fluxes round to: a K⁺ contact held
    // volts from its open circuit on a region whose K⁺ is blocked, the salt astronomically concentrated in
    // the ideal model, would read a vast current that is round-off)
    if (state.status === 'steady') {
      const kinds = model.drive().terminalKinds ?? [];
      for (let t = 0; t < current.length; t++) if (!sourced[t] && current[t] !== 0 && forcedCurrent(L, model.facts, kinds, t)) current[t] = 0;
    }
    if (state.status === 'steady' && model.terminals.length === 2 && sourced[0] + sourced[1] === 1) current[sourced[0] ? 1 : 0] = -current[sourced[0] ? 0 : 1];
    return { current, supply };
  });
  // (a held voltage reads as the value it was given, the shortest that scales to its sample: unscale.js)
  const Vof = (k) => (L.terminalSlot[k] >= 0 ? (state.u[L.terminalSlot[k]] + state.uLo[L.terminalSlot[k]]) * model.VT : unscaled(Vhat[k], model.VT));
  const terminalsOf = once(() => {
    const ws = wsOf(), { current, supply } = currents();
    const terminals = Object.fromEntries(model.terminals.map((t, k) => [t.name, { V: Vof(k), current: current[k], ...state.terminals?.[t.name], charge: FARADAY * ws.Q[k] }]));
    // (a terminal's supply of each species it holds: the sum of its held boxes' supplies of it, into
    // the device, mol/(m²·s), mol/s through a cross-section; F·Σ z·supply is its conduction current)
    for (const t of Object.values(terminals)) t.supply = {};
    // (a contact's links, by species: 'equilibrium' or the rate link's type, as 1.x's contacts[side].links)
    for (const side of ['left', 'right']) if (terminals[side] && spec.contacts?.[side]) terminals[side].links = linksOf(spec.contacts[side].links, species);
    L.readbacks.forEach((rb, k) => {
      if (rb.kind !== 'supply' || rb.species < 0) return;
      const into = terminals[model.terminals[rb.terminal].name].supply, name = species[rb.species].name;
      into[name] = (into[name] ?? 0) + supply[k].value;
    });
    return terminals;
  });
  const facesOf = once(() => {
    const ws = wsOf();
    // each face's ties, from its typed list (layout.js): a multiplier's value, or a shared tie's
    // reading (the steady readback, or a stepped state's step reading, state.ties in list order)
    const shared = sharedEntries(L), stepped = state.status === 'stepped' && state.ties?.length === shared.length;
    const read = shared.length && !stepped ? tieReadback(model, ws) : null;
    let j = 0;
    const faces = [];
    for (const fc of L.faces) for (const e of fc.unknowns) {
      const kind = faceEntryKind(e);
      if (kind === 'surface') {
        // a surface species on a conductor face's sites: its coverage θ (its store's amount over the
        // face's sites, A·Γ) and μ (J/mol)
        const st = L.stores.find((q) => q.row === e.slot);
        faces.push({ face: fc.index, name: fc.name, kind: 'surface', species: e.surface, theta: ws.amount[st.index] / (st.params[0] * st.params[4]),
          mu: (state.u[e.slot] + state.uLo[e.slot]) * model.RT, by: 'unknown' });
        continue;
      }
      if (kind === 'adsorbate') {
        // an adsorbate on an inner plane: its coverage θ (its store's amount over its sites) and μ̄ (J/mol)
        const st = L.stores.find((q) => q.row === e.slot);
        faces.push({ face: fc.index, name: fc.name, kind: 'adsorbate', plane: e.planes[0], species: species[e.species].name,
          theta: ws.amount[st.index] / st.params[0], mu: (state.u[e.slot] + state.uLo[e.slot]) * model.RT, by: 'unknown' });
        continue;
      }
      if (kind === 'plane') {
        // a plane beside a diffuse layer: its φ (V)
        faces.push({ face: fc.index, name: fc.name, kind: 'plane', plane: e.planes[0], value: (state.u[e.slot] + state.uLo[e.slot]) * model.VT, by: 'unknown' });
        continue;
      }
      if (kind === 'gate') {
        // a gate: its fraction, its name the definition's
        const k = fc.unknowns.filter((q) => q.kind === 'state').indexOf(e);
        faces.push({ face: fc.index, name: fc.name, kind: 'gate', gate: spec.faces[fc.index].gates[k].name, value: state.u[e.slot] + state.uLo[e.slot], by: 'state' });
        continue;
      }
      const D = kind === 'D';
      let value, by;
      if (e.tie === 'multiplier') { value = state.u[e.slot] + state.uLo[e.slot]; by = 'multiplier'; }
      else { value = stepped ? state.ties[j] : read[j].value; by = stepped ? 'step' : 'readback'; j++; }
      faces.push({ face: fc.index, name: fc.name, kind: D ? 'D' : 'flux', species: D ? null : species[e.species].name, value: D ? FARADAY * value : value, by });
    }
    return faces;
  });
  const electrodesOf = once(() => {
    const ws = wsOf(), acc = new Float64Array(2);
    // a face's side: its edge cell against the local Debye length, from its edge node's stored
    // concentrations (screens is whether it does on the grid: ε > 0 and charged species there). An
    // analytic layer (on an ε = 0 electrolyte's plane) takes its ε from the layer, and no cell resolves it.
    const side = (f, which, epsrOf) => {
      const E = which === 'right' ? grid.regionStart[f + 1] : grid.regionEnd[f];
      const edgeCell = grid.segLength[which === 'right' ? E : E - 1], mat = spec.materials[spec.regions[grid.nodeRegion[E]].material];
      const epsr = epsrOf ?? mat.epsr;
      let s2 = 0;
      for (const st of L.stores) if (st.of === 'species' && !st.isotherm && st.box === E && st.measure > 0) s2 += st.charge * st.charge * (ws.amount[st.index] / st.measure);
      const debye = s2 > 0 ? Math.sqrt((epsr * EPS0 * model.RT) / (FARADAY * FARADAY * s2)) : NaN;
      return { edgeCell, debye, resolution: edgeCell / debye, screens: mat.epsr > 0 && s2 > 0 };
    };
    // each conductor's face: its plate charge and its electrolyte's side; each side of a capacitive one
    const electrodes = [], resolution = [];
    spec.faces.forEach((fc, f) => {
      if (fc.structure !== 'conductor' && fc.structure !== 'capacitive') return;
      const metal = fc.structure === 'conductor' ? (fc.planes[0].name === 'metal' ? 'left' : 'right') : null;
      const layer = metal ? fc.planes.find((p) => p.name === 'edge')?.diffuse : undefined;
      for (const which of ['left', 'right']) {
        if (which === metal) continue;
        const { screens, ...r } = side(f, which, layer?.epsr);
        if (screens) resolution.push({ face: f, name: fc.name, side: which, ...r });
        if (!metal) continue;
        let charge = 0;
        for (const st of L.stores) if (st.id === `surface@${f}`) charge = FARADAY * st.charge * ws.amount[st.index];
        // (on an analytic layer each reaction's draw: draw.js drawReport, per electrolyte participant)
        const draw = [];
        if (layer) {
          for (const c of L.readChannels) {
            if (!isDrawn(c.law) || !c.id.endsWith(`@${f}`)) continue;
            const k = +c.id.slice(2, c.id.indexOf('@')), x = c.inputs.map((a) => affine(a, state.u, state.uLo, Vhat, acc)), rx = fc.reactions[k];
            const free = rx.nu.filter((t) => t.plane === 'edge');
            // (a surface species, a participant after the electrolyte's, is undrawn: not listed. The reaction
            // by its index on the face and its equation, as faceReactions name it, not by the solver's key)
            for (const e of drawReport(c.params, x, c.off ? 0 : ws.rate[c.index], c.law)) if (e.k < free.length) draw.push({ reaction: k, equation: rx.equation ?? null, species: species[free[e.k].i].name, theta: e.theta, drawn: e.drawn, shift: e.shift });
          }
        }
        electrodes.push({ face: f, name: fc.name, charge, ...r, ...(layer && { resolution: 0, diffuse: true, draw }) });
      }
    });
    return { electrodes, resolution };
  });
  const neutralOf = once(() => {
    const ws = wsOf();
    // each strictly neutral (ε = 0) region beside an analytic diffuse layer: where its bulk's own
    // displacement would set in, κ/ε at its least conductive node, ε the layer's solvent's. The ε = 0 model
    // leaves that displacement out, so near and above this rate an admittance isn't the resolved one's (10
    // mol/m³ NaCl, its onset 1.1e8 rad/s: 9% off at 1e7 and 68% at 1e8)
    const neutralBulk = [];
    for (const layer of model.layers ?? []) {
      const r = grid.nodeRegion[layer.edge];
      if (neutralBulk.some((b) => b.region === r)) continue;
      const mat = spec.materials[spec.regions[r].material];
      let kappa = Infinity;
      for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) kappa = Math.min(kappa, transportAt(model, ws, mat, g).kappa);
      neutralBulk.push({ region: r, name: spec.regions[r].name, epsr: layer.epsr, kappa, onset: kappa / (layer.epsr * EPS0) });
    }
    return neutralBulk;
  });
  const portsOf = once(() => {
    const ws = wsOf(), { phi } = levels();
    // each port (an electrode of reactions alone too, as 1.x read its rates there): per node of its window,
    // its current into the device there (A/m²: what its links, reactions and held boxes pass at the node;
    // nodeCurrent, its total the terminal's current) and their shunt, (Σ|I_g| − |Σ I_g|)/2, what passes from
    // node to node through its outside phase (at I = 0 all of it: a large G, or a held level, shorts the
    // window); with a capacitance, β = aC/(F²Σz²c/RT), its double layer against its window's ions' own
    // capacitance, the largest over its nodes (= D·aC/κ at equal D and zero charge): where it nears 1 the
    // Donnan pore parts from de Levie's line; with gates, each gate's fraction per node and the membrane's
    // voltage they follow, V_m = φ − (V − zeroCharge); with a surface, each species' coverage θ per node.
    const ports = (spec.ports ?? []).map((p) => {
      const t = model.terminals.findIndex((q) => q.name === p.name), at = new Map(p.nodes.map(({ g }) => [g, 0]));
      for (const g of p.links.flatMap((l) => l?.held ?? [])) if (!at.has(g)) at.set(g, 0);
      const out = { name: p.name, x: [], nodeCurrent: [] };
      for (const c of L.channels) {
        if (c.record !== `port:${p.name}` || !c.law || c.carries !== 'species') continue;
        // (what leaves the port's outside levels: its node's box may be another terminal's, a contact's)
        const g = c.support[0]?.[0], r = ws.rate[c.index];
        let q = 0;
        for (const e of c.ends) {
          if (e.row < L.n) continue;
          const rb = L.readbacks[e.row - L.n];
          if (rb.terminal === t && rb.node < 0) q -= rb.gauge * e.nu;
        }
        if (at.has(g)) at.set(g, at.get(g) + FARADAY * q * r);
      }
      L.readbacks.forEach((rb) => { if (rb.terminal === t && rb.kind === 'supply' && at.has(rb.node)) at.set(rb.node, at.get(rb.node) + FARADAY * rb.gauge * ws.R[rb.index - L.n]); });
      const nodes = [...at.keys()].sort((a, b) => a - b);
      let sum = 0, abs = 0;
      for (const g of nodes) { out.x.push(grid.x[g]); out.nodeCurrent.push(at.get(g)); sum += at.get(g); abs += Math.abs(at.get(g)); }
      out.shunt = (abs - Math.abs(sum)) / 2;
      if (p.capacitance) {
        let beta = 0;
        for (const { g } of p.nodes) {
          let s2 = 0;
          for (const st of L.stores) if (st.of === 'species' && !st.isotherm && st.box === g && st.measure > 0 && st.charge !== 0) s2 += st.charge * st.charge * (ws.amount[st.index] / st.measure);
          beta = Math.max(beta, (p.area * p.capacitance.C * model.RT) / (FARADAY * FARADAY * s2));
        }
        out.beta = beta;
      }
      const slot = (key) => L.slotOf.get(key), val = (s) => state.u[s] + state.uLo[s];
      if (p.gates.length) {
        out.Vm = p.nodes.map(({ g }) => phi[g] - (Vof(t) - p.capacitance.zeroCharge));
        out.gates = Object.fromEntries(p.gates.map((gt, q) => [gt.name, p.nodes.map(({ g }) => val(slot(`pgate@${p.name}:${q}:${g}`)))]));
      }
      if (p.surface.length) {
        out.theta = Object.fromEntries(p.surface.map((sf, q) => [sf.name, p.nodes.map(({ g }) => {
          const st = L.stores.find((x) => x.id === `pcov@${p.name}:${q}:${g}`);
          return st.measure > 0 ? ws.amount[st.index] / (st.measure * sf.capacity) : NaN;
        })]));
        // (the bare fraction from the levels, θ₀ = 1/(1 + Σ e^ζ): as 1 − Σθ it is lost to rounding below ~1e-13)
        // (e^{−ex}: the lattice's excess is ln(1 + Σw) = −ln θ₀ for every species on it)
        const M = Float64Array.from([KIND.lattice, p.surface.length, p.surface[0].capacity, ...p.surface.map((sf) => sf.capacity)]), dex = new Float64Array(p.surface.length);
        out.bare = p.nodes.map(({ g }) => Math.exp(-excessOf(M, 0, p.surface.map((sf, q) => val(slot(`psurf@${p.name}:${q}:${g}`)) - sf.mu0 / model.RT), dex)));
      }
      return out;
    });
    return ports;
  });
  const electrolytesOf = once(() => {
    const ws = wsOf();
    // each region of one cation and one anion (and neutral species beside them): a binary electrolyte's
    // t⁰₊, κ and thermodynamic factor at each node (transportAt)
    const electrolytes = [];
    spec.regions.forEach((reg, r) => {
      const mat = spec.materials[reg.material];
      if (mat.conductor) return;
      const ions = species.map((sp, i) => i).filter((i) => mat.present[i] && species[i].z !== 0);
      if (ions.length !== 2 || Math.sign(species[ions[0]].z) === Math.sign(species[ions[1]].z)) return;
      const [cation, anion] = species[ions[0]].z > 0 ? ions : [ions[1], ions[0]];
      const out = { region: r, name: reg.name, cation: species[cation].name, anion: species[anion].name, x: [], c: [], t0plus: [], conductivity: [], thermodynamicFactor: [] };
      for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) {
        const at = transportAt(model, ws, mat, g, cation, anion);
        out.x.push(grid.x[g]); out.c.push(at.salt); out.t0plus.push(at.t0plus); out.conductivity.push(at.kappa); out.thermodynamicFactor.push(at.thermo);
      }
      electrolytes.push(out);
    });
    return electrolytes;
  });
  const mixturesOf = once(() => {
    // each Maxwell–Stefan region's volume-averaged velocity per segment (m/s, toward +x: 0 on a segment
    // that carries none) and its compression ε (Σ v̄c = 1 + ε; for a gas 1 + ε = p/p₀; null where an
    // end is open), from their unknowns (features.js mixturePlan)
    const mixtures = [];
    spec.regions.forEach((reg, r) => {
      const mat = spec.materials[reg.material];
      if (!mat.ms) return;
      const plan = mixturePlan(spec, r), value = (k) => { const s = L.slotOf.get(k); return s === undefined ? 0 : state.u[s] + state.uLo[s]; };
      const out = { region: r, name: reg.name, closure: mat.ms.closure.total !== null ? 'total' : 'volumes', ends: { ...reg.mixtureEnds }, x: [], velocity: [], compression: plan.compression ? value(plan.compression) : null };
      for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
        const k = plan.velocity(g);
        out.x.push(0.5 * (grid.x[g] + grid.x[g + 1]));
        out.velocity.push(k ? value(k) : 0);
      }
      mixtures.push(out);
    });
    return mixtures;
  });
  const profiles = once(() => speciesProfiles(model, wsOf(), levels().phi, levels().mu));
  const rates = once(() => reactionRates(model, wsOf(), Vhat));
  const faceOutOf = once(() => faceReadouts(model, wsOf(), state, Vhat, levels().phi, profiles().c, facesOf()));
  const lazy = (fs) => Object.defineProperties({}, Object.fromEntries(Object.entries(fs).map(([k, f]) => [k, { get: once(f), enumerable: true }])));
  return lazy({
    x: () => Array.from(grid.x), region: () => Array.from(grid.nodeRegion), phi: () => levels().phi, mu: () => levels().mu,
    c: () => profiles().c, V: () => profiles().V, Vstd: () => profiles().Vstd, muStd: () => standardLevels(model, levels().phi),
    flux: () => fluxAlongX(model, wsOf(), faceOutOf()), terminals: terminalsOf, supply: () => currents().supply, faces: facesOf, faceReadouts: faceOutOf,
    electrodes: () => electrodesOf().electrodes, resolution: () => electrodesOf().resolution, neutralBulk: neutralOf, ports: portsOf, electrolytes: electrolytesOf, mixtures: mixturesOf,
    bulkReactions: () => rates().bulkReactions, faceReactions: () => rates().faceReactions, light: () => rates().light,
    layers: () => layerReach(model, state.u, state.uLo, Vhat), gridLayers: () => layerResolution(model, state.u, state.uLo, Vhat), warnings: () => cautions(model, state.u, state.uLo, Vhat, state.status === 'stepped' ? state.time : Infinity),
    amounts: () => stateFacts(L, model.facts, wsOf()).amounts.slice(0, model.facts.ns), workspace: wsOf,
    conserved: () => conservedAmounts(model, state, stateFacts(L, model.facts, wsOf()).amounts),
  });
}

// Per species and node: c, its concentration (mol/m³: its store's amount over its box's volume, under
// any statistics model; a host's inserted species too); V = μ̄/(zF), the species voltage (charged
// species, a conductor's carrier included); Vstd = (μ° + zFφ)/(zF), its standard level as a voltage
// (μ° the node's, a graded region's at the node: Vstd_h⁺ − Vstd_e⁻ is the gap, Eg/q, and −Vstd_e⁻
// the conduction band edge in eV). NaN where the species is absent, V and Vstd for a neutral
// species, and c and Vstd in a conductor (a metal has a Fermi level, no concentration or standard
// level: 1.x's solution()).
function speciesProfiles(model, ws, phi, mu) {
  const { spec, layout: L } = model, { grid, species, regions, materials } = spec, nn = grid.nNodes;
  const c = {}, V = {}, Vstd = {};
  for (const sp of species) { c[sp.name] = new Array(nn).fill(NaN); V[sp.name] = new Array(nn).fill(NaN); Vstd[sp.name] = new Array(nn).fill(NaN); }
  for (const st of L.stores) {
    if (st.of !== 'species' || st.isotherm || !(st.measure > 0) || !/^amount@\d+:\d+$/.test(st.id)) continue;
    c[species[st.species].name][st.box] = ws.amount[st.index] / st.measure;
  }
  for (let g = 0; g < nn; g++) {
    const reg = regions[grid.nodeRegion[g]], base = materials[reg.material], mat = base.conductor ? base : gradedAt(base, reg, grid.x[g]);
    species.forEach((sp, i) => {
      if (sp.z === 0) return;
      const m = mu[sp.name][g];
      if (Number.isFinite(m)) V[sp.name][g] = m / (sp.z * FARADAY);
      if (!base.conductor && mat.present[i] && Number.isFinite(phi[g])) Vstd[sp.name][g] = mat.mu0[i] / (sp.z * FARADAY) + phi[g];
    });
  }
  return { c, V, Vstd };
}

// muStd per species and node: μ° + zFφ (J/mol), the species' standard level (μ° the node's, a graded
// region's at the node; 1.x's sol.muStd): Vstd·zF for a charged species, and for a neutral one μ°
// alone, where φ is undefined too. NaN where the species is absent and in a conductor (a metal's
// carrier has a Fermi level, no standard level).
function standardLevels(model, phi) {
  const { grid, species, regions, materials } = model.spec, muStd = {};
  for (const sp of species) muStd[sp.name] = new Array(grid.nNodes).fill(NaN);
  for (let g = 0; g < grid.nNodes; g++) {
    const reg = regions[grid.nodeRegion[g]], base = materials[reg.material];
    if (base.conductor) continue;
    const mat = gradedAt(base, reg, grid.x[g]);
    species.forEach((sp, i) => { if (mat.present[i]) muStd[sp.name][g] = sp.z === 0 ? mat.mu0[i] : mat.mu0[i] + sp.z * FARADAY * phi[g]; });
  }
  return muStd;
}

// Each face's own readouts, beside its ties (1.x's sol.interfaces[f]), at the state: faceReadouts[f] =
// { face, name,
//   flux: { species: mol/(m²·s) from its left side to its right, per area of the face }: a tie's
//     (the faces list's) and a link's (a conductance's or a permeability's rate, gated) alike;
//   displacement (C/m², toward +x): a pinned face's tie, or a capacitive face's membrane,
//     C·(φ_L − φ_R + dipole) between its innermost planes; null where it has neither (a conductor's);
//   made: { left, right: { species: mol/(m²·s) } }, what its reactions make on each side (negative
//     for what they take), Σ ν·rate over each side's participants, the side the node a participant's
//     level sits at (a metal's carrier on the metal's side); empty where it has no reaction; a
//     conductor face with a surface also made.surface: { species: mol/(m²·s) }, its surface species'
//     Σ ν·rate, their coverage's change Γ·dθ/dt where nothing else moves them;
//   theta, bare: a conductor face's surface, each species' coverage θ by its name and the bare
//     fraction θ₀ = e^{−ex} from the levels (ex the lattice's excess, statistics.js excessOf: it keeps
//     its digits as θ₀ → 0, where 1 − Σθ loses them), as a port's (per node there);
//   oneWay: { species: [toward +x, toward −x] }, for each species crossing by permeability, its
//     one-way fluxes (Ussing's unidirectional fluxes, GHK's two terms), their difference its flux;
//   V (V): where it means something, φ_R − φ_L between its outer planes (beside a diffuse layer its
//     plane, else its edge node): at a face with gates, or between two regions of one material (a
//     membrane between solutions); null elsewhere, where it is a Galvani difference (bookkeeping);
//   dipole (V): the face's own, where it is aligned by one (a pinned or capacitive face; a
//     conductor's is aligned by its gaps, its zeroCharge: null, where its spec's reads NaN or null). Its gates follow its innermost gap's
//     drop less the dipole, V − dipole where it has no inner plane;
//   diffuse: { left?, right?: { psi (V, its plane's φ less its edge node's), charge (the layer's own,
//     C/m², F·Σ z·Γ), excess ({ ion: Γ, mol/m² }), plane ({ ion: mol/m³ at the plane, c·e^{−zψ/V_T}, as
//     its isotherm holds it; a reaction that draws one across the layer sees less: electrodes' draw,
//     θ its deficit) } } for each side with an analytic diffuse layer }.
//   links: { species: its link's type } for each species it passes ('equilibrium', 'conductance',
//     'permeability'), as 1.x's; a contact's are its terminal's, terminals[side].links.
//   sheetCharge (C/m²): the fixed charge on its planes (1.x's, on its right plate), at a pinned or
//     capacitive face; null at a metal's, whose charge is its capacitance's.
const linksOf = (links, species) => Object.fromEntries(links.flatMap((l, i) => {
  const type = typeof l === 'string' ? l : l?.type;
  return !type || type === 'blocked' ? [] : [[species[i].name, type]];
}));
function faceReadouts(model, ws, state, Vhat, phi, c, faces) {
  const { spec, layout: L, VT } = model, { grid, species, regions } = spec, acc = new Float64Array(2);
  const val = (key) => { const s = L.slotOf.get(key); return s === undefined ? NaN : state.u[s] + state.uLo[s]; };
  const out = spec.faces.map((fc, f) => ({
    face: f, name: fc.name, flux: {}, displacement: null, made: { left: {}, right: {}, ...(fc.surface?.length && { surface: {} }) }, oneWay: {}, V: null, links: linksOf(fc.links, species), dipole: fc.structure !== 'conductor' && Number.isFinite(fc.dipole) ? fc.dipole : null, diffuse: {},
    sheetCharge: fc.structure === 'conductor' ? null : (fc.planes ?? []).reduce((q, p) => q + (p.charge ?? 0), 0),
    l: grid.regionEnd[f], r: grid.regionStart[f + 1], same: regions[f].material === regions[f + 1].material,
  }));
  // the ties: a flux or a pinned face's displacement, each a total through the face (the faces
  // list's, as the multiplier holds it), here per area of the face
  for (const e of faces) {
    const A = grid.area[out[e.face].l];
    if (e.kind === 'flux') out[e.face].flux[e.species] = e.value / A;
    else if (e.kind === 'D') out[e.face].displacement = e.value / A;
  }
  for (const ch of L.readChannels) {
    let m = /^link@(\d+):(\d+)$/.exec(ch.id);
    if (m) {
      // a link's rate (per area: its scale the face's cross-section), toward +x
      const f = +m[1], i = +m[2], o = out[f], name = species[i].name;
      if (ch.off) {
        o.flux[name] = 0;
        if (spec.faces[f].links[i].type === 'permeability') o.oneWay[name] = [0, 0];
        continue;
      }
      o.flux[name] = (o.flux[name] ?? 0) + ws.rate[ch.index];
      if (spec.faces[f].links[i]?.type === 'permeability' && ch.affinity) {
        // its law is F·(−expm1(e)) with F, the one-way flux toward +x, not reading e = η_R − η_L (sg
        // and sg-excess, gated or not: constitutive.js, statistics.js), so F is its rate as e → −∞,
        // and the one-way flux toward −x, F·e^e, minus its rate as e → +∞
        const x = ch.inputs.map((a) => affine(a, state.u, state.uLo, Vhat, acc)), slope = new Float64Array(x.length), k = ch.affinity.input;
        x[k] = -Infinity;
        const right = ch.law.value(ch.params, x, slope);
        x[k] = Infinity;
        o.oneWay[name] = [right, -ch.law.value(ch.params, x, slope)];
      }
      continue;
    }
    m = /^faceC@(\d+)$/.exec(ch.id);
    if (m) { out[+m[1]].displacement = FARADAY * ws.rate[ch.index]; continue; }
    m = /^bv(\d+)@(\d+)$/.exec(ch.id);
    if (m) {
      // what it makes on each side: Σ ν·rate, each participant on the side its level's node is on
      const o = out[+m[2]], rate = ch.off ? 0 : ws.rate[ch.index];
      for (const e of ch.ends) {
        // (a face's own surface species, past the device's, in made.surface by its name; a participant on
        // neither edge node is on no side, and a readout never fails a solution)
        const p = levelAt(L, e.row), surf = p && p.species >= species.length ? spec.faces[+m[2]].surface?.find((sf) => sf.index === p.species) : null;
        if (surf) { o.made.surface[surf.name] = (o.made.surface[surf.name] ?? 0) + e.stoich * rate; continue; }
        const side = p && p.species < species.length ? (p.node === o.l ? 'left' : p.node === o.r ? 'right' : null) : null;
        if (!side) continue;
        const name = species[p.species].name;
        o.made[side][name] = (o.made[side][name] ?? 0) + e.stoich * rate;
      }
    }
  }
  // each analytic diffuse layer: its drop, charge, excesses and plane concentrations (ideal ions: a
  // layer under statistics is refused at compile)
  for (const layer of model.layers ?? []) {
    const o = out[layer.face], E = layer.edge, psi = val(layer.plane) * VT - phi[E];
    const excess = {}, plane = {};
    let charge = 0;
    for (const st of L.stores) {
      const q = /^diffuse@(\d+):(left|right):(\d+)$/.exec(st.id);
      if (!q || +q[1] !== layer.face || q[2] !== layer.side) continue;
      const sp = species[+q[3]], gamma = ws.amount[st.index] / st.measure;
      excess[sp.name] = gamma;
      charge += FARADAY * sp.z * gamma;
      plane[sp.name] = c[sp.name][E] * Math.exp((-sp.z * psi) / VT);
    }
    o.diffuse[layer.side] = { psi, charge, excess, plane };
  }
  // a conductor face's surface: each species' coverage, and the bare fraction from the levels
  for (const o of out) {
    const surf = spec.faces[o.face].surface;
    if (!surf?.length) continue;
    const M = Float64Array.from([KIND.lattice, surf.length, surf[0].capacity, ...surf.map((sf) => sf.capacity)]), dex = new Float64Array(surf.length);
    o.theta = {};
    surf.forEach((sf, q) => {
      const st = L.stores.find((x) => x.id === `fcov@${o.face}:${q}`);
      o.theta[sf.name] = ws.amount[st.index] / (st.params[0] * st.params[4]);
    });
    o.bare = Math.exp(-excessOf(M, 0, surf.map((sf, q) => val(`fsurf@${o.face}:${q}`) - sf.mu0 / model.RT), dex));
  }
  // the voltage across the face: between its outer planes, where it is a membrane's (gates, or one
  // material on both sides)
  for (const o of out) {
    const fc = spec.faces[o.face];
    if (fc.structure === 'conductor' || !(fc.gates?.length || o.same)) continue;
    const outer = (side, E) => { const layer = (model.layers ?? []).find((y) => y.face === o.face && y.side === side); return layer ? val(layer.plane) * VT : phi[E]; };
    o.V = outer('right', o.r) - outer('left', o.l);
  }
  return out.map(({ l, r, same, ...o }) => o);
}

// a row's level: { node, species } of a solved level's row or a held one's readback; null for another row
function levelAt(L, row) {
  if (row < L.n) return L.kind[row] === 'level' && L.species[row] >= 0 ? { node: L.node[row], species: L.species[row] } : null;
  const rb = L.readbacks[row - L.n];
  return rb.kind === 'supply' && rb.species >= 0 ? { node: rb.node, species: rb.species } : null;
}

// Each species' flux toward +x across each segment, between nodes g and g + 1 (1.x's sol.flux): a
// total through the cross-section (mol/(m²·s), planar; mol/s through a geometry's), the sum of the
// channels that carry it between the two nodes (Scharfetter–Gummel, a mixture's coupled group and its
// advection, eddy mixing, a conductor's carrier, a host's hops), each its rate times its scale, so the
// fluxes the balances add up. A face's segment, between its pair of nodes, carries the face's flux
// (its ties' and links', per area, times the face's cross-section); what its reactions move across
// it is its made. 0 where a species is absent or blocked.
function fluxAlongX(model, ws, faceOut) {
  const { spec, layout: L } = model, { grid, species } = spec, nSeg = grid.nNodes - 1;
  const flux = Object.fromEntries(species.map((sp) => [sp.name, new Array(nSeg).fill(0)]));
  const faceSeg = new Set(faceOut.map((o) => grid.regionEnd[o.face]));
  for (const ch of L.channels) {
    // (a segment's channel: its support the segment's two nodes, its ends one species' levels there. The
    // segment from its support, not its ends' nodes: a shared tie at a face makes the right side's edge level
    // the left's row, so the first segment past a face has an end at the face's left node, and read by its
    // ends it would be 2 nodes long and lost: test/readouts-along.test.js's Fick test)
    if (ch.carries !== 'species' || !ch.law || ch.ends.length !== 2 || ch.support.length !== 2 || ch.support[1][0] !== ch.support[0][0] + 1) continue;
    const s = ch.support[0][0], a = levelAt(L, ch.ends[0].row), b = levelAt(L, ch.ends[1].row);
    if (!a || !b || a.species !== b.species || a.species >= species.length || a.node === b.node || faceSeg.has(s)) continue;
    // (toward +x: its rate times its stoichiometry at the right node's end)
    flux[species[a.species].name][s] += ws.rate[ch.index] * ch.scale * ch.ends[a.node > b.node ? 0 : 1].stoich;
  }
  for (const o of faceOut) {
    const s = grid.regionEnd[o.face];
    for (const [name, v] of Object.entries(o.flux)) flux[name][s] = v * grid.area[s];
  }
  return flux;
}

// Each reaction's rate at the state, toward its products (as written), from the channels that carry it:
// bulkReactions[k] = { path, equation (as the definition wrote it, or null), rate (per node, mol/(m³·s): its
// box's rate over its volume; 0 where switched off, NaN outside its materials), total (Σ over its boxes: mol/(m²·s), or mol/s
// through a cross-section), regions (their names) }; faceReactions, each face's: { face, name, reaction (its
// index on the face), equation, rate (mol/(m²·s), per area of face), total (rate × the face's cross-section)
// }; light, each source's by name (read as bulkReactions are): { rate (per node, mol/(m³·s): the events its
// photons make in a box over its volume, each making its species by their ν; 0 where it deposits nothing, NaN
// outside its materials), total (Σ over its boxes: mol/(m²·s), or mol/s through a cross-section), multiple
// (the call's light: its rate over the definition's) } and, of a beam, where its photons went, in total's
// unit: absorbed, by the name of each region it is taken in, and transmitted, what leaves the device }.
function reactionRates(model, ws, Vhat) {
  const { spec, layout: L } = model, { grid } = spec;
  const bulkReactions = spec.reactions.map((rx) => ({ path: rx.path, equation: rx.equation ?? null, rate: new Array(grid.nNodes).fill(NaN), total: 0, regions: [] }));
  const faceReactions = [];
  const light = Object.fromEntries((spec.light ?? []).map((lt) => {
    const rate = new Array(grid.nNodes).fill(NaN);
    const absorbed = {}, multiple = Vhat[model.terminals.length + L.lights.indexOf(lt.name)];
    spec.regions.forEach((reg, r) => {
      if (!lt.absorbs.some((q) => q.material === reg.material)) return;
      absorbed[reg.name] = 0;
      for (let g = grid.regionStart[r]; g <= grid.regionEnd[r]; g++) rate[g] = 0;
    });
    return [lt.name, { rate, total: 0, multiple, ...(lt.kind === 'beer' && { absorbed, transmitted: multiple * transmitted(spec, lt) }) }];
  }));
  for (const { c, kind, of, at } of processes(L.readChannels)) {
    const rate = c.off ? 0 : ws.rate[c.index];
    if (kind === 'light' && light[of]) {
      const out = light[of], g = at, r = rate * c.scale;
      out.rate[g] += r / grid.vol[g];
      out.total += r;
      if (out.absorbed) out.absorbed[spec.regions[grid.nodeRegion[g]].name] += r;
      continue;
    }
    if (kind === 'rx' && c.record.startsWith('reaction:')) {
      const out = bulkReactions[of], g = at, r = rate * c.scale;
      out.rate[g] = r / grid.vol[g];
      out.total += r;
      const name = spec.regions[grid.nodeRegion[g]].name;
      if (!out.regions.includes(name)) out.regions.push(name);
      continue;
    }
    if (kind === 'bv' && c.record.startsWith('face:')) {
      const f = at, k = of, fc = spec.faces[f];
      faceReactions.push({ face: f, name: fc.name, reaction: k, equation: fc.reactions[k]?.equation ?? null, rate, total: rate * c.scale });
    }
  }
  return { bulkReactions, faceReactions, light };
}

// What the device conserves at the state's drive (the public r.amounts): each conserved combination of the
// drive's facts (facts.js driveFacts: over the stretches' totals and the terminals' charges, each kept by
// every free process), { label, amount (mol/m², or mol through a cross-section: Σ w·amount), closed }, closed
// false where a held current moves it (at Σ w·I/F: a plate charging). The label is in the definition's words
// (names.js): each term's species and the regions its stretch spans, a terminal's charge by its contact or
// port, as Q/F (mol/m², the amounts' unit). A combination of one node's immobile stores (a trap's states, one
// per node) is summed with the others of its label, by region: one entry for the trap's states in a region,
// not one per node. The stretches' own totals, transport-connected and grid-dependent (an open bar's e⁻
// stretch excludes its held end boxes), stay solution().amounts, internal, for the tests and the conservation
// check (check.js).
function conservedAmounts(model, state, amounts) {
  let drive;
  try { drive = model.drive(state.controls ?? {}); } catch { return []; }
  const out = new Map(), words = amountLabels(model);
  drive.conserved.forEach((wt, k) => {
    let amount = 0;
    for (const [s, x] of wt) if (x) amount += x * amounts[s];
    const { label, single } = words(wt), closed = !drive.prescribed[k]?.length;
    const key = `${single ? 'node:' : 'whole:'}${label}:${closed}`;
    const e = out.get(key);
    if (e) { e.amount += amount; e.nodes++; } else out.set(key, { label, amount, closed, nodes: 1, single });
  });
  // (the label grid-invariant: one naming the node count would change with a regrid)
  return [...out.values()].map(({ label, amount, closed, nodes, single }) => ({ label: single ? summedLabel(label, nodes) : label, amount, closed }));
}
export const summedLabel = (label, nodes) => (nodes > 1 ? `${label} (each node's own, summed)` : label);
// amountLabels(model) → (a conserved combination) → { label, single }: those labels, a carry's warning's too (carry.js);
// single, one node's immobile stores, the same label on each node
export function amountLabels(model) {
  const { spec, layout: L, facts: D } = model, { grid } = spec, w = wording(spec);
  const regionsOf = (s) => [...new Set((D.stretches.lists?.[s] ?? []).map((row) => grid.nodeRegion[L.node[row]]))].sort((a, b) => a - b);
  const nodesOf = (s) => new Set((D.stretches.lists?.[s] ?? []).map((row) => L.node[row]));
  const coef = (x, first) => `${x < 0 ? (first ? '−' : ' − ') : first ? '' : ' + '}${Math.abs(x) === 1 ? '' : `${Math.abs(x)}·`}`;
  return (wt) => {
    const groups = new Map(), charges = [], nodes = new Set();
    for (const [s, x] of wt) {
      if (!x) continue;
      if (s >= D.ns) { charges.push([x, model.terminals[s - D.ns].name]); continue; }
      const rs = regionsOf(s), key = rs.join(',');
      if (!groups.has(key)) groups.set(key, { rs, terms: [] });
      groups.get(key).terms.push([x, w.sp(L.species[D.stretches.lists[s][0]])]);
      for (const g of nodesOf(s)) nodes.add(g);
    }
    let first = true;
    const parts = [...groups.values()].map(({ rs, terms }) => {
      const t = terms.map(([x, name]) => { const c = coef(x, first); first = false; return `${c}${name}`; }).join('');
      return `${t} in ${rs.map((r) => w.region(r)).join(' and ')}`;
    });
    // (a terminal's charge counted as Q/F, mol/m² beside the amounts: r.terminals[name].charge is Q in C/m²,
    // and a label reading "the charge on" would send a hand check F times off)
    const label = parts.join('') + charges.map(([x, name]) => { const c = coef(x, first); first = false; return `${c}Q/F on ${w.terminal(name)}`; }).join('');
    // (one node's immobile stores, the same label on each node: summed by region)
    return { label, single: nodes.size === 1 && !charges.length && [...groups.values()].every(({ rs }) => rs.length === 1) };
  };
}

// A node's transport, read from the model: the mixture's L (N = −L·∇η, its species' own Nernst–Planck
// mobilities D·c, or Maxwell–Stefan's matrix, stefan.js transportMatrix) at the node's composition,
// and from it κ = (F²/RT)·zᵀLz (S/m) and, given a cation and an anion, t⁰₊ (the cation's share of the
// current a uniform field drives, each flux relative to the solvent's velocity where the frame moves
// it) and the salt's thermodynamic factor 1 + d ln f±/d ln c = (c/ν)·νᵀK⁻¹ν, K = ∂c/∂ζ over the two
// ions (their stores' own slopes, every other species' ζ held), c = c₊/ν₊ the salt's concentration,
// and under a Maxwell–Stefan volume closure the closure's pressure term besides (below).
function transportAt(model, ws, mat, g, cation = -1, anion = -1) {
  const { species } = model.spec, L = model.layout, RT = model.RT;
  const cOf = new Map(), storeOf = new Map();
  // (the material's own stores at the node, amount@g:i: not a face's beside it, an adsorbate's or an isotherm's)
  for (const st of L.stores) if (st.of === 'species' && st.box === g && st.measure > 0 && st.id === `amount@${g}:${st.species}`) { cOf.set(st.species, ws.amount[st.index] / st.measure); storeOf.set(st.species, st); }
  const list = mat.ms ? mat.ms.list : species.map((_, i) => i).filter((i) => mat.present[i] && mat.D[i] > 0 && cOf.has(i));
  // (a readout never fails a solution: where the node's composition isn't all there, NaN)
  if (mat.ms && !list.every((i) => cOf.has(i))) return { kappa: NaN, t0plus: NaN, thermo: NaN, salt: NaN };
  let Lm, solvent = -1;
  if (mat.ms) {
    // (relative to the solvent, Newman's t⁰₊: the mixture's neutral species filling the most of this node's
    // volume, v̄·c, where one takes room; definition.js's matrix, the neutral species of the largest v̄,
    // would take sucrose for the solvent of salt + sucrose + water. Else in the volume frame, read against
    // its most concentrated species below)
    const { list: ms, D, w } = mat.ms;
    let room = 0;
    ms.forEach((k, q) => { if (species[k].z === 0 && w[q] > 0 && w[q] * cOf.get(k) > room) { room = w[q] * cOf.get(k); solvent = k; } });
    Lm = transportMatrix([1, ms.length, 0, solvent >= 0 ? 0 : 1, solvent >= 0 ? ms.indexOf(solvent) : -1, ...w, ...ms.map((k) => mat.cRef[k]), ...D], ms.map((k) => cOf.get(k)));
  } else Lm = list.map((i, a) => list.map((j, b) => (a === b ? mat.D[i] * cOf.get(i) : 0)));
  const z = list.map((i) => species[i].z);
  // a unit field (Δη_k = z_k): the fluxes, then relative to the solvent where the frame moves it
  const N = Lm.map((row) => -row.reduce((q, v, b) => q + v * z[b], 0));
  if (mat.ms && solvent < 0) {
    // (the solvent here: the most concentrated species, whose velocity the others' are read against)
    let s = 0;
    list.forEach((i, a) => { if (cOf.get(i) > cOf.get(list[s])) s = a; });
    const v = N[s] / cOf.get(list[s]);
    list.forEach((i, a) => { N[a] -= cOf.get(i) * v; });
  }
  let kappa = 0;
  for (let a = 0; a < list.length; a++) for (let b = 0; b < list.length; b++) kappa += z[a] * Lm[a][b] * z[b];
  kappa *= (FARADAY * FARADAY) / RT;
  const out = { kappa, t0plus: NaN, thermo: NaN, salt: NaN };
  if (cation < 0) return out;
  const current = list.reduce((q, i, a) => q + z[a] * N[a], 0), ic = list.indexOf(cation);
  out.t0plus = ic >= 0 ? (z[ic] * N[ic]) / current : 0;
  // the salt: ν₊ cations and ν₋ anions per formula unit
  const zp = species[cation].z, zm = -species[anion].z, gcd = (a, b) => (b ? gcd(b, a % b) : a), k = gcd(zp, zm), nup = zm / k, num = zp / k;
  out.salt = cOf.get(cation) / nup;
  // K = ∂c/∂ζ over the two ions: an ideal store's c itself, a statistics store's from its slopes (its
  // inputs the model's ζ in rotation from its own, features.js)
  const ions = [cation, anion], Kmat = [[0, 0], [0, 0]];
  if (!ions.every((i) => storeOf.has(i))) return out;
  for (const [a, i] of ions.entries()) {
    const st = storeOf.get(i);
    if (st.law.name === 'ideal') { Kmat[a][a] = cOf.get(i); continue; }
    if (!(mat.modelOf?.[i] >= 0)) return out;
    const md = mat.models[mat.modelOf[i]], m = md.species.length, own = mat.slotOf[i];
    for (let q = 0; q < m; q++) { const j = md.species[(own + q) % m], b = ions.indexOf(j); if (b >= 0) Kmat[a][b] = ws.slopes[st.offset + q] / st.measure; }
  }
  const det = Kmat[0][0] * Kmat[1][1] - Kmat[0][1] * Kmat[1][0], inv = [[Kmat[1][1] / det, -Kmat[0][1] / det], [-Kmat[1][0] / det, Kmat[0][0] / det]];
  const nu = [nup, num], total = nup + num;
  let q = 0;
  for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) q += nu[a] * inv[a][b] * nu[b];
  out.thermo = (out.salt / total) * q;
  // (under a Maxwell–Stefan volume closure the salt's potential carries the closure's pressure too,
  // v̄_e·λ with λ = −RT·c_T at a uniform mechanical pressure (stefan.js: the ideal stores under a closure
  // are Flory–Huggins's), the solvent, the matrix, taking up the salt's volume: the factor gains
  // −(c·v̄_e/ν)·dc_T/dc, dc_T/dc = ν − v̄_e/v̄_S, the solvent the one t⁰₊ is read against (above). It is
  // the factor the volume frame's fluxes follow, on the molar scale: 1 + d ln f±/d ln c, where Newman's
  // tabulated one is molal, 1 + d ln γ±/d ln m = φ_S times it)
  if (mat.ms && solvent >= 0) {
    const vOf = (i) => mat.ms.w[mat.ms.list.indexOf(i)], ve = nup * vOf(cation) + num * vOf(anion), vs = vOf(solvent);
    out.thermo -= ((out.salt * ve) / total) * (total - ve / vs);
  }
  return out;
}
