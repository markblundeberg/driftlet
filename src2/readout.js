// Readouts of a state, in 1.x's units and node layout: solution(model, state) →
// { x, region, phi (V), mu: { species: J/mol per node, NaN where absent }, terminals: { name:
// { V, current, charge } }, supply, amounts, faces, workspace }. Each is evaluated from the same channels
// and stores as the residual (one assembly at the state). A held level is its hold's drive value
// (at a terminal driven by a current or through a resistance, its level reads the terminal's V,
// an unknown: a terminal's V is the drive's where held at a voltage, else that unknown's);
// a terminal's current is F·Σ z·(its held boxes' supplies), each supply the held box's completed
// balance (its readback, ws.R: every channel at the box; at a steady state its storage doesn't
// change), positive into the device (conduction; a steady state's displacement current is zero);
// a stepped state includes the accepted time formula’s supply and displacement currents;
// its charge is F·Q_t (C/m², its plate stores and its boxes' Gauss readbacks). supply lists each
// hold's readback: { key, terminal, kind: 'supply' (mol/(m²·s)) | 'charge' (mol/m²), value };
// amounts, each stretch's total (mol/m²); faces, each interior face's ties: { face, name, kind: 'flux'
// (a linked species' flux from the face's left side to its right, mol/(m²·s)) | 'D' (the
// displacement across a pinned φ, C/m²), species (its name, or null), value, by }, by 'multiplier'
// (a tie kept as an unknown: its value), 'readback' (a shared tie at a steady or initial state:
// a side's completed balance, ties.js) or 'step' (a shared tie at a stepped state: the accepted
// step's reading, its balance with the step's storage change, as the terminal currents are).
import { FARADAY } from './constants.js';
import { evaluate, workspace, affine } from './assemble.js';
import { stateFacts } from './facts.js';
import { tieReadback, sharedEntries } from './ties.js';

export function solution(model, state) {
  const L = model.layout, { spec } = model, { grid, species } = spec;
  const Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model));
  const phi = new Array(grid.nNodes).fill(NaN);
  const mu = Object.fromEntries(species.map((sp) => [sp.name, new Array(grid.nNodes).fill(NaN)]));
  for (let s = 0; s < L.n; s++) {
    const g = L.node[s];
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
    const D = e.kind === 'D' || e.kind === 'phi';
    let value, by;
    if (e.tie === 'multiplier') { value = state.u[e.slot] + state.uLo[e.slot]; by = 'multiplier'; }
    else { value = stepped ? state.ties[j] : read[j].value; by = stepped ? 'step' : 'readback'; j++; }
    faces.push({ face: fc.index, name: fc.name, kind: D ? 'D' : 'flux', species: D ? null : species[e.species].name, value: D ? FARADAY * value : value, by });
  }
  return {
    x: Array.from(grid.x), region: Array.from(grid.nodeRegion), phi, mu, terminals, supply, faces,
    amounts: stateFacts(L, model.facts, ws).amounts.slice(0, model.facts.ns), workspace: ws,
  };
}
