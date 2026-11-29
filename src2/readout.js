// Readouts of a state, in 1.x's units and node layout: solution(model, state) →
// { x, region, phi (V), mu: { species: J/mol per node, NaN where absent }, terminals: { name:
// { V, current, charge } }, supply, amounts, workspace }. Each is evaluated from the same channels
// and stores as the residual (one assembly at the state). A held level is its hold's drive value;
// a terminal's current is F·Σ z·(its held boxes' supplies), each supply the held box's completed
// balance (its readback, ws.R: every channel at the box; at a steady state its storage doesn't
// change), positive into the device (conduction; a steady state's displacement current is zero);
// a stepped state includes the accepted time formula’s supply and displacement currents;
// its charge is F·Q_t (C/m², its plate stores and its boxes' Gauss readbacks). supply lists each
// hold's readback: { key, terminal, kind: 'supply' (mol/(m²·s)) | 'charge' (mol/m²), value };
// amounts, each stretch's total (mol/m²).
import { FARADAY } from './constants.js';
import { evaluate, workspace, affine } from './assemble.js';
import { stateFacts } from './facts.js';

export function solution(model, state) {
  const L = model.layout, { spec } = model, { grid, species } = spec;
  const Vhat = state.driveSample ?? Float64Array.from(model.terminals, (t) => (state.controls?.V?.[t.name] ?? t.V) / model.VT);
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model));
  const phi = new Array(grid.nNodes).fill(NaN);
  const mu = Object.fromEntries(species.map((sp) => [sp.name, new Array(grid.nNodes).fill(NaN)]));
  for (let s = 0; s < L.n; s++) {
    const g = L.node[s];
    if (L.kind[s] === 'phi') phi[g] = (state.u[s] + state.uLo[s]) * model.VT;
    else if (L.kind[s] === 'level') mu[species[L.species[s]].name][g] = (state.u[s] + state.uLo[s]) * model.RT;
  }
  // (a shared tie's removed side reads its kept one's: a level as it is, φ̂ with its offset)
  for (const t of model.sharedTies ?? []) {
    const keep = L.slotOf.get(t.keep), node = (k) => +/@(\d+)/.exec(k)[1];
    if (keep === undefined) continue;
    const v = state.u[keep] + state.uLo[keep];
    if (t.kind === 'phi') phi[node(t.alias)] = (v + t.offset) * model.VT;
    else mu[species[t.species].name][node(t.alias)] = v * model.RT;
  }
  const acc = new Float64Array(2);
  for (const h of L.holds) {
    if (h.neutral) continue;
    const rb = L.readbacks[h.readback], value = affine(h.level, null, null, Vhat, acc);
    if (h.kind === 'phi') phi[rb.node] = value * model.VT;
    else mu[species[rb.species].name][rb.node] = value * model.RT;
  }
  const current = new Float64Array(model.terminals.length);
  const supply = L.readbacks.map((rb) => {
    const value = ws.R[rb.index - L.n];
    if (rb.kind === 'supply') current[rb.terminal] += FARADAY * rb.gauge * value;
    return { key: rb.key, terminal: model.terminals[rb.terminal].name, kind: rb.kind, value };
  });
  const terminals = Object.fromEntries(model.terminals.map((t, k) => [t.name, { V: Vhat[k] * model.VT, current: current[k], ...state.terminals?.[t.name], charge: FARADAY * ws.Q[k] }]));
  return {
    x: Array.from(grid.x), region: Array.from(grid.nodeRegion), phi, mu, terminals, supply,
    amounts: stateFacts(L, model.facts, ws).amounts.slice(0, model.facts.ns), workspace: ws,
  };
}
