// Readouts of a state, in 1.x's units and node layout: solution(model, state) →
// { x, region, phi (V), mu: { species: J/mol per node, NaN where absent }, terminals: { name:
// { V, current } }, rates, amounts }. Each is evaluated from the same channels and stores as the
// residual (one assembly at the state): a terminal's current is F·Σ charge·rate over the channels
// that exchange with it (conduction; a steady state's displacement current is zero), positive
// into the device.
import { FARADAY } from './constants.js';
import { evaluate, workspace } from './assemble.js';
import { stateFacts } from './facts.js';

export function solution(model, state) {
  const L = model.layout, { spec } = model, { grid, species } = spec;
  const Vhat = Float64Array.from(model.terminals, (t) => (state.controls?.V?.[t.name] ?? t.V) / model.VT);
  const ws = evaluate(model, state.u, state.uLo, Vhat, workspace(model));
  const phi = new Array(grid.nNodes).fill(NaN);
  const mu = Object.fromEntries(species.map((sp) => [sp.name, new Array(grid.nNodes).fill(NaN)]));
  for (let s = 0; s < L.n; s++) {
    const g = L.node[s];
    if (L.kind[s] === 'phi') phi[g] = state.u[s] * model.VT;
    else if (L.kind[s] === 'level') mu[species[L.species[s]].name][g] = (state.u[s] + state.uLo[s]) * model.RT;
  }
  const current = new Float64Array(model.terminals.length);
  for (const c of L.channels) {
    if (!c.terminal || !c.terminal.charge) continue;
    const r = c.slot >= 0 ? state.u[c.slot] : ws.rate[c.index];
    current[c.terminal.index] += FARADAY * c.terminal.charge * r;
  }
  const terminals = Object.fromEntries(model.terminals.map((t, k) => [t.name, { V: Vhat[k] * model.VT, current: current[k] }]));
  return {
    x: Array.from(grid.x), region: Array.from(grid.nodeRegion), phi, mu, terminals,
    amounts: stateFacts(L, model.facts, ws).amounts, workspace: ws,
  };
}
