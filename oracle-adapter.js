// The differential oracle's adapter for this tree (tools/oracle/README.md, "Adapter"): it builds
// src2 models for the 1.x scenarios in the 2.0 slice's subset (src2/definition.js) and refuses the
// rest, constructor or call, with the reason. It never imports src/.
//
// create(definition) compiles the definition (a refusal throws, naming the field). call(device,
// kind, args) runs:
//   solve()     a steady solve at the device's drive (src2/steady.js solve: warm from its last
//               state where it has one, cold otherwise); data.state as the default adapter's, in
//               1.x's units and node layout;
//   solution()  the readout of the device's state (its cold start, before any solve);
//   set(patch)  1.x's patch semantics (plain objects merged, arrays and kit-marked contacts
//               replaced, a link or φ law given with its type replaced): a change of the
//               contacts' V alone is a new drive on the same model, any other a recompile that
//               keeps the state where the layout and grid are the same (its held amounts with
//               it: a warm start, slot by slot), else drops it, and refuses where a solved
//               device's held amounts would have to be carried onto a new layout;
//   anything else (step, advance, impedance, stability, branch) is refused: not in the slice.
// After a refused call that would have changed 1.x's device, the rest of the scenario is refused
// ("not run"), so no later call compares two different devices.
// Every result carries context { temperature, currentArea: 1 } (planar only) and the checks the
// self-check reads (grossCurrent, equilibrium, transient: false).
import { compile } from './src2/compile.js';
import { solve } from './src2/steady.js';
import { coldStart } from './src2/start.js';
import { solution } from './src2/readout.js';
import { FARADAY } from './src2/constants.js';

const WHOLE = Symbol.for('driftlet.whole');
const isPlainObject = (v) => v !== null && typeof v === 'object' && !Array.isArray(v) && !ArrayBuffer.isView(v);
function merge(base, patch) {
  if (!isPlainObject(base) || !isPlainObject(patch)) return patch;
  const out = { ...base };
  for (const [k, v] of Object.entries(patch)) {
    out[k] = isPlainObject(v) && Object.hasOwn(base, k) && isPlainObject(base[k]) && !v[WHOLE] ? merge(base[k], v) : v;
  }
  return out;
}
const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
const withoutV = (def) => ({ ...def, contacts: Object.fromEntries(['left', 'right'].map((s) => [s, def.contacts?.[s] && { ...def.contacts[s], V: undefined }])) });

const refused = (message) => ({ status: 'refused', message, warnings: [] });

export function create(definition) {
  return { def: definition, model: compile(definition), state: null, solved: false };
}

function controlsOf(device) {
  return { V: Object.fromEntries(['left', 'right'].map((s) => [s, device.def.contacts?.[s]?.V ?? 0])) };
}

// 1.x's stretches: per species, runs of regions where it is present joined by faces that don't
// block it, with its amount and the flags solution.js reports.
function conservation(device, sol) {
  const { model } = device, { spec } = model, L = model.layout, drive = model.drive(controlsOf(device));
  const out = [];
  spec.species.forEach((sp, i) => {
    let r = 0;
    while (r < spec.regions.length) {
      if (!spec.materials[spec.regions[r].material].present[i]) { r++; continue; }
      const r0 = r;
      while (r + 1 < spec.regions.length && spec.materials[spec.regions[r + 1].material].present[i] && spec.faces[r].links[i] !== 'blocked') r++;
      const nodes = new Set();
      for (let g = spec.grid.regionStart[r0]; g <= spec.grid.regionEnd[r]; g++) nodes.add(g);
      const stores = L.stores.filter((st) => st.species === i && nodes.has(st.box));
      const amount = stores.reduce((a, st) => a + sol.workspace.amount[st.index], 0);
      // (a held box's store is its terminal's reservoir, in no stretch)
      const stretchIds = new Set(stores.filter((st) => st.row < L.n).map((st) => model.facts.stretches.id[st.row]));
      const inLaw = drive.conserved.some((w) => [...stretchIds].some((s) => w[s] !== 0));
      const fed = [...stretchIds].some((s) => drive.reached[s]);
      const reactive = spec.reactions.some((rx) => rx.nu.some((p) => p.i === i) && spec.regions.slice(r0, r + 1).some((reg) => rx.kf[reg.material] > 0));
      const connected = fed || !inLaw;
      let reference = amount;
      if (!connected) {
        reference = 0;
        for (const s of stretchIds) reference += device.seeded?.[s] ?? NaN;
      }
      const scale = Math.max(Math.abs(reference), Math.abs(amount), 1e-300);
      out.push({
        species: sp.name, regions: [r0, r], spectator: !connected && !reactive, connected, reactive,
        amount, reference, intake: 0, drift: reactive ? NaN : (amount - reference) / scale,
      });
      r++;
    }
  });
  return out;
}

// The default adapter's sufficient condition for equilibrium: no reactions, both contacts at one
// held V; then each connected stretch flat where its contacts agree.
function equilibrium(device, sol, state) {
  const { model } = device, { spec } = model;
  if (spec.reactions.length || spec.contacts.left.V !== spec.contacts.right.V || device.def.contacts?.left?.V !== device.def.contacts?.right?.V) return false;
  return state.conservation.flatMap(({ species, regions, spectator }) => {
    if (spectator) return [];
    const [lo, hi] = regions, i = spec.speciesIndex.get(species);
    const from = spec.grid.regionStart[lo], to = spec.grid.regionEnd[hi];
    const a = spec.contacts.left.links[i], b = spec.contacts.right.links[i];
    if (lo === 0 && hi === spec.regions.length - 1 && a.type !== 'blocked' && b.type !== 'blocked' && (a.mu !== b.mu || a.offset !== b.offset)) return [];
    for (let r = lo; r <= hi; r++) if (!(spec.materials[spec.regions[r].material].D[i] > 0)) return [];
    return [{ species, from, to }];
  });
}

function readout(device, state, steady) {
  const { model } = device, sol = solution(model, state);
  const L = model.layout, ws = sol.workspace;
  let charge = 0, gross = 0;
  // the device's net charge: its stores', not a terminal plate's
  for (const st of L.stores) if (st.gauss >= 0 && st.terminal < 0) charge += FARADAY * st.charge * ws.amount[st.index];
  // each held box's supply, read back from its own balance
  for (const rb of L.readbacks) if (rb.kind === 'supply') gross += Math.abs(FARADAY * rb.gauge * ws.R[rb.index - L.n]);
  const V = Object.fromEntries(Object.entries(sol.terminals).map(([k, t]) => [k, t.V]));
  const data = {
    x: sol.x, region: sol.region, phi: sol.phi, mu: sol.mu, time: 0, steady,
    terminalVoltage: V.right - V.left, charge,
    // (1.x's shape: each terminal's V and current; src2's terminal charge is not a 1.x readout)
    terminals: Object.fromEntries(Object.entries(sol.terminals).map(([k, t]) => [k, { V: t.V, current: t.current }])),
  };
  data.conservation = conservation(device, sol);
  return {
    status: 'ok', data: { state: data }, warnings: [],
    context: { temperature: model.T, currentArea: 1 },
    checks: { grossCurrent: gross, equilibrium: steady && equilibrium(device, sol, data), transient: false },
  };
}

const Vhat = (device) => Float64Array.from(device.model.terminals, (t) => controlsOf(device).V[t.name] / device.model.VT);

function doSolve(device) {
  const controls = controlsOf(device);
  device.seeded ??= coldStart(device.model, Vhat(device)).seeded; // (a closed stretch's c0 amount, its reference)
  const result = solve(device.model, device.state, controls);
  if (!result.ok) return refused(`solve did not converge: ${result.reason}`);
  device.state = result.state;
  device.solved = true;
  device.steadyAt = JSON.stringify(controls);
  return readout(device, result.state, true);
}

function doSet(device, patch) {
  if (!isPlainObject(patch)) return refused('set: the patch must be an object');
  let def = merge(device.def, patch);
  for (const side of ['left', 'right']) {
    const c = patch.contacts?.[side];
    if (!isPlainObject(c)) continue;
    for (const k of ['I', 'R']) if (c[k] !== undefined) return refused(`set: contacts.${side}.${k}: not in the 2.0 slice`);
    for (const [name, link] of Object.entries(c.species ?? {})) if (isPlainObject(link) && 'type' in link) def.contacts[side].species[name] = link;
    if (isPlainObject(c.phi) && 'type' in c.phi) def.contacts[side].phi = c.phi;
  }
  if (same(def, device.def)) return { status: 'ok', warnings: [] };
  if (same(withoutV(def), withoutV(device.def))) {
    for (const side of ['left', 'right']) {
      const V = def.contacts?.[side]?.V;
      if (V !== undefined && typeof V !== 'number') return refused(`set: contacts.${side}.V: a waveform is not in the 2.0 slice`);
    }
    device.def = def;
    return { status: 'ok', warnings: [] };
  }
  let model;
  try {
    model = compile(def);
  } catch (error) {
    return refused(String(error.message));
  }
  const keep = device.solved && device.state && model.layout.keys.join() === device.model.layout.keys.join() &&
    model.x.every((x, g) => x === device.model.x[g]);
  // A new layout after a solve: a cold start is the same steady state wherever reservoirs fix
  // everything, but held amounts would restart from c0, where 1.x carries them over (src/carry.js).
  if (device.solved && !keep && model.drive(controlsOf({ def })).conserved.length > 0) {
    return refused('set: carrying a solved state\'s held amounts onto a new layout is not in the 2.0 slice');
  }
  device.def = def;
  device.model = model;
  // the same slots: the state carries over slot by slot (its key the new model's), its laws'
  // targets with it, as 1.x's rebuild carries a solved state's held amounts
  if (keep) device.state = { ...device.state, modelKey: model.key, carried: true };
  else { device.state = null; device.solved = false; }
  device.seeded = keep ? device.seeded : null;
  return { status: 'ok', warnings: [] };
}

const EXPECTED = new Set(['SliceError', 'CompileError', 'StartError']);

// A call 1.x would have made that changes the device (a step, an advance, a set the slice can't
// take) leaves this device behind it: every later call would compare a different device, so the
// scenario stops there, as the replay stops at a refused constructor. Read-only analyses
// (impedance, stability, branch) and refused solves change nothing in either tree.
const CHANGES = new Set(['step', 'advance', 'set']);

export function call(device, kind, args) {
  if (device.behind) return refused(`not run: ${device.behind}`);
  const result = run(device, kind, args);
  if (result.status === 'refused' && CHANGES.has(kind) && /2\.0 slice|src2 error/.test(result.message)) {
    device.behind = `an earlier ${kind}() was refused (${result.message})`;
  }
  return result;
}

function run(device, kind, args) {
  try {
    if (kind === 'solve') return doSolve(device);
    if (kind === 'solution') {
      // a solved state is steady at the drive it was solved at; after a new drive it is only a state
      // (slot by slot, a carried state is a warm start; 1.x carries by meaning, which isn't in the slice)
      if (device.state?.carried) return refused('solution(): a state carried across set() before a solve is not in the 2.0 slice (carry)');
      if (device.state) return readout(device, device.state, device.steadyAt === JSON.stringify(controlsOf(device)));
      const start = coldStart(device.model, Vhat(device));
      device.seeded = start.seeded;
      return readout(device, { ...start, controls: controlsOf(device) }, false);
    }
    if (kind === 'set') return doSet(device, args[0]);
    return refused(`${kind}(): not in the 2.0 slice`);
  } catch (error) {
    // a definition or start the slice can't take is a refusal; anything else is src2's own fault,
    // marked so the comparison shows it rather than a replay worker dying on it
    return refused(`${EXPECTED.has(error.name) ? '' : `src2 error (${error.name}): `}${kind}: ${error.message}`);
  }
}
