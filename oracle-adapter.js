// The differential oracle's adapter for this tree (tools/oracle/README.md, "Adapter"): it builds
// src models for the 1.x scenarios in the 2.0 slice's subset (src/definition.js) and refuses the
// rest, constructor or call, with the reason. It never imports src/.
//
// create(definition) compiles the definition (a refusal throws, naming the field). call(device,
// kind, args) runs:
//   solve()     a steady solve at the device's drive (src/steady.js solve: warm from its last
//               state where it has one, cold otherwise); data.state as the default adapter's, in
//               1.x's units and node layout;
//   solution()  the readout of the device's state (its cold start, before any solve);
//   set(patch)  1.x's patch semantics (plain objects merged, arrays and kit-marked contacts
//               replaced, a link or φ law given with its type replaced): a change of the
//               contacts' V alone is a new drive on the same model, any other a recompile that
//               keeps the state where the layout and grid are the same (its held amounts with
//               it: a warm start, slot by slot), else drops it, and refuses where a solved
//               device's held amounts would have to be carried onto a new layout;
//   step(dt) / advance(t1) run the transient driver for held voltages. A drive-only set retains
//               the previously accepted sample. Time budgets, traces and regrid carry are
//               outside this adapter's transient subset.
//   impedance(f, { terminal = 'right' }) as 1.x's: the steady state solved again (from the device's
//               state, as solve()), then src/impedance.js at ω = 2πf, Z in Ω·m² with current
//               into the device, impedanceError each frequency's round-off (relative; its solve and
//               readings alone, not the grid's error, so not 1.x's relError); a refused
//               frequency refuses the call, which leaves the device as it was, and a measured
//               one leaves it at that steady state. profiles aren't in the slice;
//   stability({ modes, shifts, frequencies }) runs the fixed-voltage analysis on the
//               state at the current controls, preserving it. The oracle compares the
//               eigenvalues, numerical error estimates and verdict.
//   branch is refused.
// After a refused call that would have changed 1.x's device, the rest of the scenario is refused
// ("not run"), so no later call compares two different devices.
// Every result carries context { temperature, currentArea: 1 } (planar only) and the checks the
// self-check reads, including the accepted step's length on a transient.
import { compile } from './src/compile.js';
import { solve } from './src/steady.js';
import { advance } from './src/advance.js';
import { impedance } from './src/impedance.js';
import { stability } from './src/stability.js';
import { coldStart } from './src/start.js';
import { solution } from './src/readout.js';
import { magnitude } from './src/assemble.js';
import { FARADAY } from './src/constants.js';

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
  return { def: definition, model: compile(definition), state: null, solved: false, time: 0 };
}

// (oracle-final scratch fix: each terminal's drive as the definition gives it, ports included, a
// held current as I and a source behind a resistance as V with R; the original named left and right
// only, always as V, so a port's V was missing (Vhat NaN) and a held current became V = 0)
function controlsOf(device) {
  const V = {}, I = {}, R = {};
  for (const t of device.model.terminals) {
    const src = t.port ? (Array.isArray(device.def.ports) ? device.def.ports.find((p) => p.name === t.name) : device.def.ports?.[t.name]) : device.def.contacts?.[t.name];
    if (typeof src?.I === 'number' && src?.V === undefined) I[t.name] = src.I;
    else if (!t.port || typeof src?.V === 'number') {
      V[t.name] = src?.V ?? 0;
      if (typeof src?.R === 'number') R[t.name] = src.R;
    }
  }
  return { V, ...(Object.keys(I).length && { I }), ...(Object.keys(R).length && { R }) };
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
      let reference = device.references?.[out.length] ?? amount;
      if (!device.references && !connected && device.seeded) {
        reference = 0;
        for (const s of stretchIds) reference += device.seeded?.[s] ?? NaN;
      }
      // On a nonreactive stretch the audited change in its particle amount is the
      // integrated exchange, including storage at its held boxes.
      const intake = connected && !reactive ? amount - reference : 0;
      const scale = Math.max(Math.abs(reference), Math.abs(amount), 1e-300);
      out.push({
        species: sp.name, regions: [r0, r], spectator: !connected && !reactive, connected, reactive,
        amount, reference, ...(!(connected && reactive && device.state?.status === 'stepped') && { intake }),
        drift: reactive ? NaN : (amount - reference - intake) / scale,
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

function readout(device, state, steady, transient = false, done) {
  const { model } = device, sol = solution(model, state);
  const L = model.layout, ws = sol.workspace;
  let charge = 0, gross = 0, chargeScale = 0;
  // the device's net charge: its stores', not a terminal plate's
  for (const st of L.stores) {
    if (st.gauss < 0) continue;
    const q = FARADAY * st.charge * ws.amount[st.index];
    chargeScale += Math.abs(q);
    if (st.terminal < 0) charge += q;
  }
  const voltage = state.driveSample ?? Float64Array.from(model.terminals, (t) => (state.controls?.V?.[t.name] ?? t.V) / model.VT);
  for (const c of L.channels) {
    if (c.carries !== 'charge') continue;
    chargeScale += FARADAY * Math.abs(c.slot < 0 ? ws.rate[c.index] : state.u[c.slot]);
    if (c.slot < 0) {
      for (let k = 0; k < c.inputs.length; k++) {
        chargeScale += FARADAY * Math.abs(ws.slopes[c.offset + k]) * magnitude(c.inputs[k], state.u, voltage);
      }
    }
  }
  // each held box's supply, read back from its own balance
  for (const rb of L.readbacks) if (rb.kind === 'supply') gross += Math.abs(FARADAY * rb.gauge * ws.R[rb.index - L.n]);
  const V = Object.fromEntries(Object.entries(sol.terminals).map(([k, t]) => [k, t.V]));
  const data = {
    x: sol.x, region: sol.region, phi: sol.phi, mu: sol.mu, time: state.time ?? device.time, steady,
    ...(done !== undefined && { done }),
    terminalVoltage: V.right - V.left, charge,
    // (1.x's shape: each terminal's V and current; src's terminal charge is not a 1.x readout)
    terminals: Object.fromEntries(Object.entries(sol.terminals).map(([k, t]) => [k, { V: t.V, current: t.current }])),
  };
  data.conservation = conservation(device, sol);
  return {
    status: 'ok', data: { state: data }, warnings: [],
    context: { temperature: model.T, currentArea: 1 },
    checks: { grossCurrent: gross, chargeScale, equilibrium: steady && equilibrium(device, sol, data), transient,
      ...(transient && { dt: state.lastStep }) },
  };
}

const Vhat = (device) => device.model.driveSample(controlsOf(device));

function doSolve(device) {
  const controls = controlsOf(device);
  device.seeded ??= coldStart(device.model, Vhat(device)).seeded; // (a closed stretch's c0 amount, its reference)
  const result = solve(device.model, device.state, controls);
  if (!result.ok) return refused(`solve did not converge: ${result.reason}`);
  device.state = { ...result.state, time: device.time };
  device.solved = true;
  device.pendingCarry = false;
  device.references = null;
  device.steadyAt = JSON.stringify(controls);
  return readout(device, device.state, true);
}

function doTime(device, kind, [end, opts = {}]) {
  if (device.pendingCarry) return refused(`${kind}: transient carry across a changed definition is not in the 2.0 slice`);
  const step = kind === 'step';
  const allowed = step ? ['method'] : ['method', 'tol', 'dt0', 'dtMax', 'maxSteps', 'budgetMs', 'probes'];
  if (opts === null || typeof opts !== 'object' || Object.keys(opts).some((key) => !allowed.includes(key))) {
    return refused(`${kind}: invalid time options`);
  }
  if ((opts.budgetMs !== undefined && opts.budgetMs !== Infinity) || opts.probes !== undefined) {
    return refused(`${kind}: wall-time budgets and traces are not in the 2.0 slice`);
  }
  if (typeof end !== 'number' || (step && (end < 0 || end === Infinity)) || end === Infinity) return refused(`${kind}: invalid time`);
  const t0 = device.time;
  const t1 = step ? t0 + end : end;
  const controls = controlsOf(device);
  let base = device.state;
  if (!base) {
    const start = advance(device.model, null, {}, { t1: t0 });
    if (!start.ok) return refused(`${kind}: ${start.reason}`);
    base = start.state;
  }
  const noStep = !(t1 > t0) || opts.maxSteps === 0;
  const options = {
    t0, t1: noStep ? t0 : t1, method: opts.method ?? (step ? 'be' : 'bdf2'),
    ...(step && !noStep && { step: end }),
    ...(opts.tol !== undefined && { rtol: opts.tol }),
    ...(opts.dt0 !== undefined && { initialStep: opts.dt0 }),
    ...(opts.dtMax !== undefined && { maxStep: opts.dtMax }),
    ...(opts.maxSteps > 0 && { maxAttempts: opts.maxSteps }),
  };
  const result = advance(device.model, base, controls, options);
  if (!result.ok) return refused(`${kind} failed in the 2.0 slice: ${result.reason}`);
  if (!noStep) {
    device.references ??= conservation(device, solution(device.model, base)).map((s) => s.amount);
    device.state = result.state;
    device.time = result.state.time;
    device.solved = true;
    device.steadyAt = null;
  }
  const output = readout(device, result.state, noStep && result.state.status === 'steady', !noStep, step ? undefined : true);
  // The 1.x step readout spreads an instantaneous charge over the first step.
  // Translate only that output convention. 2.0 keeps the regular current and the
  // impulse separate, and no pre-jump charge enters its next derivative.
  if (step && result.state.impulses?.length) {
    for (const event of result.state.impulses) {
      for (const [name, part] of Object.entries(event.terminals)) {
        output.data.state.terminals[name].current += part.charge / result.state.lastStep;
      }
    }
  }
  return output;
}

function doImpedance(device, [frequencies, opts = {}]) {
  if (device.pendingCarry) return refused('impedance: transient carry across a changed definition is not in the 2.0 slice');
  if (opts === null || typeof opts !== 'object' || Object.keys(opts).some((k) => k !== 'terminal' && k !== 'profiles')) {
    return refused(`impedance: unknown option ${JSON.stringify(Object.keys(opts ?? {}).find((k) => k !== 'terminal' && k !== 'profiles'))}`);
  }
  if (opts.profiles) return refused('impedance: profiles are not in the 2.0 slice');
  const terminal = opts.terminal ?? 'right';
  if (!Array.isArray(frequencies) || !frequencies.length || !frequencies.every((f) => typeof f === 'number' && Number.isFinite(f) && f >= 0)) {
    return refused('impedance: frequencies must be a non-empty list of finite numbers ≥ 0 (Hz)');
  }
  if (!device.model.terminals.some((t) => t.name === terminal)) return refused(`impedance: no terminal ${JSON.stringify(terminal)}`);
  // the steady state, solved again from the device's state (as 1.x does), kept only if Z is measured
  const controls = controlsOf(device);
  const steadyState = solve(device.model, device.state, controls);
  if (!steadyState.ok) return refused(`impedance: the steady state did not converge: ${steadyState.reason}`);
  const result = impedance(device.model, steadyState.state, { terminals: [terminal], omegas: frequencies.map((f) => 2 * Math.PI * f) });
  if (!result.ok) {
    const bad = result.points ? result.points.filter((p) => !p.ok).map((p) => `f = ${p.omega / (2 * Math.PI)} Hz: ${p.reason}`) : [result.reason];
    return refused(`impedance: ${bad.join('; ')}`);
  }
  device.seeded ??= coldStart(device.model, Vhat(device)).seeded;
  device.state = { ...steadyState.state, time: device.time };
  device.solved = true;
  device.references = null;
  device.steadyAt = JSON.stringify(controls);
  return {
    status: 'ok', warnings: [], context: { temperature: device.model.T, currentArea: 1 },
    data: { f: frequencies.slice(), Z: { re: Array.from(result.Z.re), im: Array.from(result.Z.im) }, impedanceError: result.points.map((p) => p.roundoff) },
  };
}

function doStability(device, [opts = {}]) {
  if (!isPlainObject(opts) || Object.keys(opts).some((k) => !['modes', 'shifts', 'frequencies', 'profiles', 'debug', 'kBar'].includes(k))) {
    return refused('stability: invalid options');
  }
  const { modes = 8, shifts, frequencies = [], kBar = 10 } = opts;
  const positive = (list) => Array.isArray(list) && list.every((v) => Number.isFinite(v) && v > 0);
  if (shifts !== undefined && !positive(shifts)) return refused('stability: oracle shifts must be positive rates');
  if (!positive(frequencies)) return refused('stability: oracle frequencies must be positive (Hz)');
  if (kBar !== 10) return refused('stability: the oracle adapter uses the default significance multiple (10)');
  if (device.pendingCarry || device.state?.status !== 'steady' || device.steadyAt !== JSON.stringify(controlsOf(device))) {
    return refused('stability: solve at the current controls before analysis');
  }
  const options = { modes };
  if (shifts !== undefined || frequencies.length) {
    options.shifts = [...(shifts ?? [0]), ...frequencies.map((f) => {
      const im = 2 * Math.PI * f;
      return { re: 1e-3 * im, im };
    })];
  }
  const result = stability(device.model, device.state, options);
  return {
    status: result.ok ? 'ok' : 'refused', warnings: [],
    ...(!result.ok && { message: result.reason }),
    context: { temperature: device.model.T, currentArea: 1 },
    data: { verdict: result.verdict, reason: result.reason,
      modes: result.modes.map(({ lambda, error }) => ({ ...lambda, error })) },
  };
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
  if (device.solved && !keep && model.drive(controlsOf({ def, model })).conserved.length > 0) {
    return refused('set: carrying a solved state\'s held amounts onto a new layout is not in the 2.0 slice');
  }
  device.def = def;
  device.model = model;
  device.pendingCarry = !!device.state || device.pendingCarry;
  device.references = null;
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
// (stability, branch), refused solves and refused impedances change nothing in either tree.
const CHANGES = new Set(['step', 'advance', 'set']);

export function call(device, kind, args) {
  if (device.behind) return refused(`not run: ${device.behind}`);
  const result = run(device, kind, args);
  if (result.status === 'refused' && CHANGES.has(kind) && /2\.0 slice|src error/.test(result.message)) {
    device.behind = `an earlier ${kind}() was refused (${result.message})`;
  }
  return result;
}

function run(device, kind, args) {
  try {
    if (kind === 'solve') return doSolve(device);
    if (kind === 'step' || kind === 'advance') return doTime(device, kind, args);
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
    if (kind === 'impedance') return doImpedance(device, args);
    if (kind === 'stability') return doStability(device, args);
    return refused(`${kind}(): not in the 2.0 slice`);
  } catch (error) {
    // a definition or start the slice can't take is a refusal; anything else is src's own fault,
    // marked so the comparison shows it rather than a replay worker dying on it
    return refused(`${EXPECTED.has(error.name) ? '' : `src error (${error.name}): `}${kind}: ${error.message}`);
  }
}
