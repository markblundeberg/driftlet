// Readouts of a state, in 1.x's units and node layout: solution(model, state) →
// { x, region, phi (V), mu: { species: J/mol per node, NaN where absent }, terminals: { name:
// { V, current, charge } }, supply, amounts, faces, electrodes, workspace }. Each is evaluated from the same channels
// and stores as the residual (one assembly at the state). A held level is its hold's drive value
// (at a terminal driven by a current or through a resistance, its level reads the terminal's V,
// an unknown: a terminal's V is the drive's where held at a voltage, else that unknown's);
// a terminal's current is F·Σ z·(its held boxes' supplies) (where its voltage is an unknown, its
// source's rate: I, or (V_app − V)/R; at a steady state of two terminals the other's is minus that),
// each supply the held box's completed
// balance (its readback, ws.R: every channel at the box; at a steady state its storage doesn't
// change), positive into the device (conduction; a steady state's displacement current is zero);
// a stepped state includes the accepted time formula’s supply and displacement currents;
// its charge is F·Q_t (C/m², its plate stores and its boxes' Gauss readbacks). supply lists each
// hold's readback: { key, terminal, kind: 'supply' (mol/(m²·s)) | 'charge' (mol/m²), value };
// amounts, each stretch's total (mol/m²); faces, each interior face's ties and gates: { face, name, kind: 'flux'
// (a linked species' flux from the face's left side to its right, mol/(m²·s)) | 'D' (the
// displacement across a pinned φ, C/m²), species (its name, or null), value, by }, by 'multiplier'
// (a tie kept as an unknown: its value), 'readback' (a shared tie at a steady or initial state:
// a side's completed balance, ties.js) or 'step' (a shared tie at a stepped state: the accepted
// step's reading, its balance with the step's storage change, as the terminal currents are); or
// a gate, { face, name, kind: 'gate', gate (its name), value (its fraction), by: 'state' }; or a
// plane beside a diffuse layer or an inner one, { face, name, kind: 'plane', plane (its name), value (its φ, V),
// by: 'unknown' }; or an adsorbate, { face, name, kind: 'adsorbate', plane, species, theta, mu (J/mol), by: 'unknown' }.
// electrodes, each conductor's face: { face, name, charge (the metal's, C/m²), edgeCell (m), debye
// (the local Debye length at the electrolyte's edge node, from its stored concentrations, m),
// resolution: edgeCell/debye; on an analytic layer, an ε = 0 electrolyte's, debye at the layer's ε,
// resolution 0 and diffuse: true: no cell resolves it }. A charged face's reaction current goes as a Frumkin factor of its
// diffuse drop, so its grid error is far larger than its charge's (the electrode review: charge to
// 0.3%, current 12–15% off on one grid), and errorBound is Newton's distance, not the grid's. Its
// relative error has been at most 0.8·resolution² (second order) in the 26 states checked (the
// Frumkin family's and the Fe³⁺/Fe²⁺ cell's grids, 2.0/electrode-r2): an indicator, not a bound.
import { FARADAY, EPS0 } from './constants.js';
import { evaluate, workspace, affine } from './assemble.js';
import { stateFacts } from './facts.js';
import { tieReadback, sharedEntries } from './ties.js';

export function solution(model, state) {
  const L = model.layout, { spec } = model, { grid, species } = spec;
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model));
  const phi = new Array(grid.nNodes).fill(NaN);
  const mu = Object.fromEntries(species.map((sp) => [sp.name, new Array(grid.nNodes).fill(NaN)]));
  // (a face's own plane, beside a diffuse layer, is no node's φ: it's reported with the face)
  const planes = new Set(L.faces.flatMap((fc) => fc.unknowns.filter((e) => (e.kind === 'phi' || e.kind === 'level') && e.tie === undefined).map((e) => e.slot)));
  for (let s = 0; s < L.n; s++) {
    const g = L.node[s];
    if (planes.has(s)) continue;
    if (L.kind[s] === 'phi') phi[g] = (state.u[s] + state.uLo[s]) * model.VT;
    else if (L.kind[s] === 'level') mu[species[L.species[s]].name][g] = (state.u[s] + state.uLo[s]) * model.RT;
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
  for (const c of L.channels) {
    for (const e of c.ends) {
      const t = L.terminalSlot.indexOf(e.row);
      if (t >= 0 && c.readback.length === 0) { current[t] = FARADAY * e.nu * (c.slot >= 0 ? state.u[c.slot] + state.uLo[c.slot] : ws.rate[c.index]); sourced[t] = 1; }
    }
  }
  if (state.status === 'steady' && model.terminals.length === 2 && sourced[0] + sourced[1] === 1) current[sourced[0] ? 1 : 0] = -current[sourced[0] ? 0 : 1];
  // a terminal's V: the drive's where held, else its unknown (a current's, or behind its resistance)
  const Vof = (k) => (L.terminalSlot[k] >= 0 ? (state.u[L.terminalSlot[k]] + state.uLo[L.terminalSlot[k]]) : Vhat[k]) * model.VT;
  const terminals = Object.fromEntries(model.terminals.map((t, k) => [t.name, { V: Vof(k), current: current[k], ...state.terminals?.[t.name], charge: FARADAY * ws.Q[k] }]));
  // each face's ties, from its typed list (layout.js): a multiplier's value, or a shared tie's
  // reading (the steady readback, or a stepped state's step reading, state.ties in list order)
  const shared = sharedEntries(L), stepped = state.status === 'stepped' && state.ties?.length === shared.length;
  const read = shared.length && !stepped ? tieReadback(model, ws) : null;
  let j = 0;
  const faces = [];
  for (const fc of L.faces) for (const e of fc.unknowns) {
    if (e.kind === 'level' && e.tie === undefined) {
      // an adsorbate on an inner plane: its coverage θ (its store's amount over its sites) and μ̄ (J/mol)
      const st = L.stores.find((q) => q.row === e.slot);
      faces.push({ face: fc.index, name: fc.name, kind: 'adsorbate', plane: e.planes[0], species: species[e.species].name,
        theta: ws.amount[st.index] / st.params[0], mu: (state.u[e.slot] + state.uLo[e.slot]) * model.RT, by: 'unknown' });
      continue;
    }
    if (e.kind === 'phi' && e.tie === undefined) {
      // a plane beside a diffuse layer: its φ (V)
      faces.push({ face: fc.index, name: fc.name, kind: 'plane', plane: e.planes[0], value: (state.u[e.slot] + state.uLo[e.slot]) * model.VT, by: 'unknown' });
      continue;
    }
    if (e.kind === 'state') {
      // a gate: its fraction, its name the definition's
      const k = fc.unknowns.filter((q) => q.kind === 'state').indexOf(e);
      faces.push({ face: fc.index, name: fc.name, kind: 'gate', gate: spec.faces[fc.index].gates[k].name, value: state.u[e.slot] + state.uLo[e.slot], by: 'state' });
      continue;
    }
    const D = e.kind === 'D' || e.kind === 'phi';
    let value, by;
    if (e.tie === 'multiplier') { value = state.u[e.slot] + state.uLo[e.slot]; by = 'multiplier'; }
    else { value = stepped ? state.ties[j] : read[j].value; by = stepped ? 'step' : 'readback'; j++; }
    faces.push({ face: fc.index, name: fc.name, kind: D ? 'D' : 'flux', species: D ? null : species[e.species].name, value: D ? FARADAY * value : value, by });
  }
  // each conductor's face: its plate charge, and its edge cell against the local Debye length
  const electrodes = [];
  spec.faces.forEach((fc, f) => {
    if (fc.structure !== 'conductor') return;
    const left = fc.planes[0].name === 'metal', E = left ? grid.regionStart[f + 1] : grid.regionEnd[f];
    const edgeCell = grid.segLength[left ? E : E - 1], mat = spec.materials[spec.regions[grid.nodeRegion[E]].material];
    // (an analytic layer, on an ε = 0 electrolyte's plane: its ε the layer's, and no cell resolves it)
    const layer = fc.planes.find((p) => p.name === 'edge').diffuse, epsr = layer ? layer.epsr : mat.epsr;
    let charge = 0, s2 = 0;
    for (const st of L.stores) {
      if (st.id === `surface@${f}`) charge = FARADAY * st.charge * ws.amount[st.index];
      else if (st.of === 'species' && !st.isotherm && st.box === E && st.measure > 0) s2 += st.charge * st.charge * (ws.amount[st.index] / st.measure);
    }
    const debye = s2 > 0 ? Math.sqrt((epsr * EPS0 * model.RT) / (FARADAY * FARADAY * s2)) : NaN;
    electrodes.push({ face: f, name: fc.name, charge, edgeCell, debye, resolution: layer ? 0 : edgeCell / debye, ...(layer && { diffuse: true }) });
  });
  return {
    x: Array.from(grid.x), region: Array.from(grid.nodeRegion), phi, mu, terminals, supply, faces, electrodes,
    amounts: stateFacts(L, model.facts, ws).amounts.slice(0, model.facts.ns), workspace: ws,
  };
}
