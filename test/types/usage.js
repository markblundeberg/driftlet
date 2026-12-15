// @ts-check
// driftlet 2.0's public face, used as an agent would use it, with its types: test/types.test.js
// compiles this file under tsc --strict against the declarations `npm run types` emits ('driftlet',
// 'driftlet/kit' and 'driftlet/plot' mapped onto them), then runs usage() on the modules themselves.
// So a field the declarations rename fails the compile, and one the code renames fails the run:
//  - keys(obj, plan): the plan lists every key of obj's declared type, 1 where it is required and 0
//    where optional (tsc holds the plan to the type: a key missing, extra or marked wrongly fails),
//    and at run time every key obj carries must be in the plan and every required one in obj;
//  - num, arr, f64, str, …: each takes its declared type and checks the value is one (a readout
//    declared number[] that is a Float64Array fails one side or the other).
// It imports nothing at run time: the modules come in as arguments, so its 'driftlet' is types only.

/** @typedef {typeof import('driftlet')} Driftlet */
/** @typedef {typeof import('driftlet/kit')} Kit */
/** @typedef {typeof import('driftlet/plot')} Plot */
/** @typedef {typeof import('driftlet/worker')} Worker */
/** @typedef {import('driftlet').Definition} Definition */
/** @typedef {import('driftlet').State} State */
/** @typedef {import('driftlet').Readouts} Readouts */
/** @typedef {import('driftlet').SolveResult} SolveResult */
/** @typedef {import('driftlet').AdvanceResult} AdvanceResult */
/** @typedef {import('driftlet').CarryResult} CarryResult */

/**
 * @template T
 * @typedef {{ [K in keyof T]-?: {} extends Pick<T, K> ? 0 : 1 }} KeyPlan
 */

/** @param {unknown} ok @param {string} message @returns {asserts ok} */
function need(ok, message) {
  if (!ok) throw new Error(message);
}
/**
 * @template T
 * @param {T} obj
 * @param {NoInfer<KeyPlan<T>>} plan
 * @param {string} at
 */
function keys(obj, plan, at) {
  need(obj !== null && typeof obj === 'object', `${at}: not an object`);
  for (const k of Object.keys(obj)) need(Object.hasOwn(plan, k), `${at}.${k}: the code returns it, and its type doesn't declare it`);
  for (const [k, required] of Object.entries(plan)) need(!required || k in obj, `${at}.${k}: declared required, and the code doesn't return it`);
}
/** @param {number} x @param {string} at */
const num = (x, at) => need(typeof x === 'number', `${at}: declared a number, got ${typeof x}`);
/** @param {string} x @param {string} at */
const str = (x, at) => need(typeof x === 'string', `${at}: declared a string, got ${typeof x}`);
/** @param {boolean} x @param {string} at */
const bool = (x, at) => need(typeof x === 'boolean', `${at}: declared a boolean, got ${typeof x}`);
/** @param {number[]} x @param {string} at */
const arr = (x, at) => need(Array.isArray(x) && x.every((v) => typeof v === 'number'), `${at}: declared number[], got ${x?.constructor?.name}`);
/** @param {string[]} x @param {string} at */
const strs = (x, at) => need(Array.isArray(x) && x.every((v) => typeof v === 'string'), `${at}: declared string[]`);
/** @param {Float64Array} x @param {string} at */
const f64 = (x, at) => need(x instanceof Float64Array, `${at}: declared a Float64Array, got ${x?.constructor?.name}`);
/** @param {Record<string, number>} x @param {string} at */
const nums = (x, at) => { need(x !== null && typeof x === 'object' && !Array.isArray(x), `${at}: declared a record`); for (const [k, v] of Object.entries(x)) num(v, `${at}.${k}`); };
/** @param {Record<string, number[]>} x @param {string} at */
const arrs = (x, at) => { need(x !== null && typeof x === 'object' && !Array.isArray(x), `${at}: declared a record`); for (const [k, v] of Object.entries(x)) arr(v, `${at}.${k}`); };
/** @param {Record<string, string>} x @param {string} at */
const words = (x, at) => { need(x !== null && typeof x === 'object', `${at}: declared a record`); for (const [k, v] of Object.entries(x)) str(v, `${at}.${k}`); };
/**
 * A literal type's value: tsc holds each allowed value to the declared type, the run the value to them.
 * @template {string} S
 * @param {S} x
 * @param {readonly NoInfer<S>[]} allowed
 * @param {string} at
 */
const oneOf = (x, allowed, at) => need(allowed.includes(x), `${at}: ${JSON.stringify(x)}, not one of ${allowed.join(', ')}`);
/** @param {() => unknown} f @param {string} name @param {string} at */
const throws = (f, name, at) => {
  try { f(); } catch (error) { need(error instanceof Error && error.name === name, `${at}: threw ${error instanceof Error ? error.name : error}, not ${name}`); return; }
  need(false, `${at}: didn't throw`);
};

// --- the plans: each type's keys, 1 required, 0 optional
/** @type {KeyPlan<Pick<SolveResult, 'kind' | 'ok' | 'reason' | 'code' | 'fix' | 'detail' | 'warnings' | 'diagnostics' | 'species'>>} */
const ENVELOPE = { kind: 1, ok: 1, reason: 0, code: 0, fix: 0, detail: 0, warnings: 1, diagnostics: 1, species: 1 };
/** @type {KeyPlan<Readouts>} */
const READOUTS = {
  x: 1, phi: 1, mu: 1, c: 1, V: 1, Vstd: 1, muStd: 1, flux: 1, region: 1, terminals: 1, interfaces: 1, ports: 1, bulkReactions: 1, light: 1, amounts: 1,
  electrodes: 1, resolution: 1, layers: 1, neutralBulk: 1, gridLayers: 1, electrolytes: 1, mixtures: 1, time: 1,
};

/** @param {State} s @param {string} at */
function state(s, at) {
  str(s.modelKey, `${at}.modelKey`);
  oneOf(s.status, ['steady', 'stepped', 'carried', 'initial'], `${at}.status`);
  f64(s.u, `${at}.u`);
  f64(s.uLo, `${at}.uLo`);
  for (const k of /** @type {const} */ (['V', 'I', 'R'])) if (s.controls[k] !== undefined) nums(s.controls[k] ?? {}, `${at}.controls.${k}`);
  if (s.controls.light !== undefined) nums(s.controls.light, `${at}.controls.light`);
  if (s.time !== undefined) num(s.time, `${at}.time`);
  if (s.errorBound !== undefined) num(s.errorBound, `${at}.errorBound`);
}

/** @param {SolveResult | AdvanceResult | CarryResult} r @param {string} at */
function envelope(r, at) {
  str(r.kind, `${at}.kind`);
  bool(r.ok, `${at}.ok`);
  if (r.reason !== undefined) str(r.reason, `${at}.reason`);
  for (const w of r.warnings) {
    str(w.code, `${at}.warnings[].code`);
    str(w.message, `${at}.warnings[].message`);
    if (w.where !== undefined) str(w.where, `${at}.warnings[].where`);
  }
  need(typeof r.diagnostics === 'object', `${at}.diagnostics`);
  for (const sp of r.species) { str(sp.name, `${at}.species[].name`); num(sp.z, `${at}.species[].z`); }
}

/** @param {Readouts} r @param {string} at */
function readouts(r, at) {
  arr(r.x, `${at}.x`);
  arr(r.phi, `${at}.phi`);
  arr(r.region, `${at}.region`);
  for (const k of /** @type {const} */ (['mu', 'c', 'V', 'Vstd', 'muStd', 'flux'])) arrs(r[k], `${at}.${k}`);
  for (const a of r.amounts) { keys(a, { label: 1, amount: 1, closed: 1 }, `${at}.amounts[]`); str(a.label, `${at}.amounts[].label`); num(a.amount, `${at}.amounts[].amount`); bool(a.closed, `${at}.amounts[].closed`); }
  for (const [name, l] of Object.entries(r.light)) { keys(l, { rate: 1, total: 1, multiple: 1, absorbed: 0, transmitted: 0 }, `${at}.light.${name}`); if (l.absorbed) nums(l.absorbed, `${at}.light.${name}.absorbed`); if (l.transmitted !== undefined) num(l.transmitted, `${at}.light.${name}.transmitted`); arr(l.rate, `${at}.light.${name}.rate`); num(l.total, `${at}.light.${name}.total`); num(l.multiple, `${at}.light.${name}.multiple`); }
  num(r.time, `${at}.time`);
  for (const [name, t] of Object.entries(r.terminals)) {
    const tp = `${at}.terminals.${name}`;
    keys(t, { V: 1, current: 1, charge: 1, supply: 1, links: 0, conduction: 0, displacement: 0, currentError: 0, currentResolution: 0, ledger: 0 }, tp);
    num(t.V, `${tp}.V`);
    num(t.current, `${tp}.current`);
    num(t.charge, `${tp}.charge`);
    nums(t.supply, `${tp}.supply`);
    if (t.links) words(t.links, `${tp}.links`);
    for (const k of /** @type {const} */ (['conduction', 'displacement', 'currentError', 'currentResolution'])) if (t[k] !== undefined) num(t[k] ?? NaN, `${tp}.${k}`);
    if (t.ledger) keys(t.ledger, { current: 1, conduction: 1, displacement: 1, resolution: 1 }, `${tp}.ledger`);
  }
  for (const [name, f] of Object.entries(r.interfaces)) {
    const fp = `${at}.interfaces['${name}']`;
    keys(f, { flux: 1, displacement: 1, gates: 1, planes: 1, adsorbates: 1, rates: 1, made: 1, oneWay: 1, diffuse: 1, links: 1, sheetCharge: 0, theta: 0, bare: 0, V: 1, dipole: 1 }, fp);
    nums(f.flux, `${fp}.flux`);
    need(f.displacement === null || typeof f.displacement === 'number', `${fp}.displacement`);
    nums(f.gates, `${fp}.gates`);
    nums(f.planes, `${fp}.planes`);
    for (const [plane, by] of Object.entries(f.adsorbates)) for (const [sp, a] of Object.entries(by)) keys(a, { theta: 1, mu: 1 }, `${fp}.adsorbates.${plane}.${sp}`);
    for (const rate of f.rates) {
      keys(rate, { face: 1, name: 1, reaction: 1, equation: 1, rate: 1, total: 1 }, `${fp}.rates[]`);
      num(rate.rate, `${fp}.rates[].rate`);
      need(rate.equation === null || typeof rate.equation === 'string', `${fp}.rates[].equation`);
    }
    keys(f.made, { left: 1, right: 1, surface: 0 }, `${fp}.made`);
    nums(f.made.left, `${fp}.made.left`);
    nums(f.made.right, `${fp}.made.right`);
    for (const [sp, [toward, back]] of Object.entries(f.oneWay)) { num(toward, `${fp}.oneWay.${sp}[0]`); num(back, `${fp}.oneWay.${sp}[1]`); }
    keys(f.diffuse, { left: 0, right: 0 }, `${fp}.diffuse`);
    for (const layer of [f.diffuse.left, f.diffuse.right]) {
      if (!layer) continue;
      keys(layer, { psi: 1, charge: 1, excess: 1, plane: 1 }, `${fp}.diffuse[side]`);
      num(layer.psi, `${fp}.diffuse.psi`);
      nums(layer.excess, `${fp}.diffuse.excess`);
    }
    words(f.links, `${fp}.links`);
    // (V and dipole: a number where the face has one, enumerable; elsewhere a getter that throws why)
    if (Object.keys(f).includes('V')) num(f.V, `${fp}.V`);
    else throws(() => f.V, 'ResultError', `${fp}.V`);
    if (Object.keys(f).includes('dipole')) num(f.dipole, `${fp}.dipole`);
    else throws(() => f.dipole, 'ResultError', `${fp}.dipole`);
  }
  for (const [name, p] of Object.entries(r.ports)) {
    const pp = `${at}.ports.${name}`;
    keys(p, { name: 1, x: 1, nodeCurrent: 1, shunt: 1, beta: 0, Vm: 0, gates: 0, theta: 0, bare: 0 }, pp);
    arr(p.x, `${pp}.x`);
    arr(p.nodeCurrent, `${pp}.nodeCurrent`);
    throws(() => /** @type {any} */ (p).current, 'ResultError', `${pp}.current`);
    num(p.shunt, `${pp}.shunt`);
    if (p.beta !== undefined) num(p.beta, `${pp}.beta`);
  }
  for (const b of r.bulkReactions) {
    keys(b, { path: 1, equation: 1, rate: 1, total: 1, regions: 1 }, `${at}.bulkReactions[]`);
    arr(b.rate, `${at}.bulkReactions[].rate`);
    num(b.total, `${at}.bulkReactions[].total`);
    strs(b.regions, `${at}.bulkReactions[].regions`);
  }
  for (const e of Object.values(r.electrodes)) {
    keys(e, { face: 1, name: 1, charge: 1, edgeCell: 1, debye: 1, resolution: 1, diffuse: 0, draw: 0 }, `${at}.electrodes[]`);
    num(e.charge, `${at}.electrodes[].charge`);
    for (const d of e.draw ?? []) { keys(d, { reaction: 1, equation: 1, species: 1, theta: 1, drawn: 1, shift: 1 }, `${at}.electrodes[].draw[]`); num(d.reaction, 'draw[].reaction'); if (d.equation !== null) str(d.equation, 'draw[].equation'); }
  }
  for (const e of r.resolution) { keys(e, { face: 1, name: 1, side: 1, edgeCell: 1, debye: 1, resolution: 1 }, `${at}.resolution[]`); oneOf(e.side, ['left', 'right'], `${at}.resolution[].side`); }
  for (const e of r.layers) { keys(e, { face: 1, name: 1, side: 1, debye: 1, span: 1, reach: 1, curvature: 0 }, `${at}.layers[]`); num(e.debye, `${at}.layers[].debye`); oneOf(e.side, ['left', 'right'], `${at}.layers[].side`); }
  for (const e of r.neutralBulk) { keys(e, { region: 1, name: 1, epsr: 1, kappa: 1, onset: 1 }, `${at}.neutralBulk[]`); num(e.kappa, `${at}.neutralBulk[].kappa`); }
  for (const e of r.gridLayers) { keys(e, { kind: 1, from: 1, to: 1, node: 1, cell: 1, debye: 1, resolution: 1, readAt: 1, error: 1 }, `${at}.gridLayers[]`); num(e.error, `${at}.gridLayers[].error`); }
  for (const e of r.electrolytes) {
    keys(e, { region: 1, name: 1, cation: 1, anion: 1, x: 1, c: 1, t0plus: 1, conductivity: 1, thermodynamicFactor: 1 }, `${at}.electrolytes[]`);
    arr(e.conductivity, `${at}.electrolytes[].conductivity`);
  }
  for (const e of r.mixtures) {
    keys(e, { region: 1, name: 1, closure: 1, ends: 1, x: 1, velocity: 1, compression: 1 }, `${at}.mixtures[]`);
    arr(e.velocity, `${at}.mixtures[].velocity`);
    oneOf(e.closure, ['total', 'volumes'], `${at}.mixtures[].closure`);
    oneOf(e.ends.left, ['open', 'closed'], `${at}.mixtures[].ends.left`);
    oneOf(e.ends.right, ['open', 'closed'], `${at}.mixtures[].ends.right`);
    if (e.compression !== null) num(e.compression, `${at}.mixtures[].compression`);
  }
}

/** @param {SolveResult} r @param {string} at */
function solved(r, at) {
  need(r.ok, `${at}: ${r.reason}`);
  keys(r, { ...ENVELOPE, ...READOUTS, state: 1, start: 1, done: 0 }, at);
  envelope(r, at);
  state(r.state, `${at}.state`);
  oneOf(r.start, ['cold', 'from'], `${at}.start`);
  if (r.done !== undefined) bool(r.done, `${at}.done`);
  readouts(r, at);
}

/**
 * Every verb's result and every kit helper, on real devices.
 * @param {{ driftlet: Driftlet, kit: Kit, plot: Plot }} lib
 */
export function usage({ driftlet, kit, plot }) {
  const { compile, FARADAY, GAS_CONSTANT, AVOGADRO, BOLTZMANN, ELEMENTARY_CHARGE, EPS0 } = driftlet;
  for (const c of [FARADAY, GAS_CONSTANT, AVOGADRO, BOLTZMANN, ELEMENTARY_CHARGE, EPS0]) num(c, 'a constant');
  const { semiconductor, ohmic, bath, aqueous, metal, AgAgCl, SHE, RHE, units, hodgkinHuxley, IONS, METALS, H2O, WATER_EPSR, SEMICONDUCTORS } = kit;
  need(driftlet.units === kit.units, 'driftlet.units is the kit\'s');
  for (const [k, v] of Object.entries(IONS)) { num(v.z, `IONS.${k}.z`); num(v.D, `IONS.${k}.D`); num(v.mu0, `IONS.${k}.mu0`); }
  for (const [k, v] of Object.entries(METALS)) { num(v.rho, `METALS.${k}.rho`); num(v.conductivity, `METALS.${k}.conductivity`); }
  num(H2O, 'H2O');
  num(WATER_EPSR, 'WATER_EPSR');
  num(SEMICONDUCTORS.Si.epsr, 'SEMICONDUCTORS.Si.epsr');
  for (const [k, f] of Object.entries(units)) num(f(1), `units.${k}(1)`);
  num(kit.solarPhotonFlux(1.12), 'solarPhotonFlux(1.12)');
  const light = kit.siliconSunlight();
  for (const beam of Object.values(light)) keys(beam, { material: 1, flux: 1, alpha: 1 }, 'siliconSunlight() beam');
  const power = kit.SILICON_SUNLIGHT_POWER;
  keys(power, { incident: 1, bands: 1 }, 'SILICON_SUNLIGHT_POWER');
  num(power.incident, 'SILICON_SUNLIGHT_POWER.incident');
  for (const name of Object.keys(light)) num(power.bands[name], `SILICON_SUNLIGHT_POWER.bands.${name}`);

  // --- a silicon p-n diode: solve, impedance, stability, branch, advance, regrid, carry, edit
  const si = semiconductor('Si', { T: 300 });
  keys(si, { species: 1, materials: 1 }, 'semiconductor');
  num(si.materials.Si.species['e-'].mu0, "semiconductor('Si').materials.Si.species['e-'].mu0");
  /** @type {Definition} */
  const diodeDef = {
    version: 2, T: 300, library: [si],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(1), hmax: units.nm(20) },
  };
  const diode = compile(diodeDef);
  compile({ ...diodeDef, light });
  strs(diode.terminals, 'dev.terminals');
  f64(diode.x, 'dev.x');
  num(diode.definition.T, 'dev.definition.T');
  const eq = diode.solve();
  solved(eq, 'solve');
  need(eq.start === 'cold', 'a cold solve');
  const on = diode.solve({ from: eq, V: { right: 0.4 } });
  solved(on, 'solve from');
  num(on.terminals.right.current, 'r.terminals.right.current');

  const z = diode.impedance({ from: on, f: [1, 1e3] });
  need(z.ok, z.reason ?? '');
  keys(z, { ...ENVELOPE, terminal: 1, f: 1, omega: 1, rates: 0, Z: 1, Y: 1, currents: 1, points: 1 }, 'impedance');
  for (const t of diode.terminals) { f64(z.currents[t].re, 'impedance.currents[].re'); f64(z.currents[t].im, 'impedance.currents[].im'); }
  arr(z.f, 'impedance.f');
  f64(z.omega, 'impedance.omega');
  f64(z.Z.re, 'impedance.Z.re');
  f64(z.Y.im, 'impedance.Y.im');
  for (const p of z.points) { bool(p.ok, 'impedance.points[].ok'); if (p.omega !== undefined) num(p.omega, 'impedance.points[].omega'); }
  const zs = diode.impedance({ from: on, rates: [-10, 100] });
  need(zs.ok, zs.reason ?? '');
  keys(zs, { ...ENVELOPE, terminal: 1, f: 1, omega: 1, rates: 0, Z: 1, Y: 1, currents: 1, points: 1 }, 'impedance (rates)');
  need(zs.rates !== undefined, 'impedance with rates returns them');
  f64(zs.rates.re, 'impedance.rates.re');
  f64(zs.rates.im, 'impedance.rates.im');

  const st = diode.stability({ from: on });
  keys(st, { ...ENVELOPE, verdict: 1, modes: 1, window: 1 }, 'stability');
  // (impedance.md: read modes[0] as the leading mode only where the window says modesResolved; its
  // declaration is held in test/types.test.js, since a result's index signature reads any key as any)
  if (st.window) need(typeof st.window.modesResolved === 'boolean', 'stability.window.modesResolved is a boolean');
  oneOf(st.verdict, ['stable', 'unstable', 'undecided'], 'stability.verdict');
  for (const m of st.modes) {
    keys(m, { re: 1, im: 1, error: 1, profile: 1, left: 1 }, 'stability.modes[]');
    keys(m.profile, { phi: 1, mu: 1, c: 1, terminals: 1, interfaces: 1, electrodes: 1, ports: 1 }, 'stability.modes[].profile');
    f64(m.profile.phi.re, 'stability.modes[].profile.phi.re');
    f64(m.profile.c['e-'].im, "stability.modes[].profile.c['e-'].im");
    num(m.profile.terminals.right.V.re, 'stability.modes[].profile.terminals.right.V.re');
    if (m.left) {
      keys(m.left, { c: 1, terminals: 1, interfaces: 1, electrodes: 1, ports: 1, constrained: 1 }, 'stability.modes[].left');
      f64(m.left.c['h+'].re, "stability.modes[].left.c['h+'].re");
      bool(m.left.constrained, 'stability.modes[].left.constrained');
    }
  }
  if (st.window) bool(st.window.complete, 'stability.window.complete');

  const plain = diode.branch({ from: on, terminal: 'right', to: 0.5, stability: false });
  need(plain.ok && plain.points.every((p) => p.stability === null), 'branch with stability: false marks nothing');
  const br = diode.branch({ from: on, terminal: 'right', to: 0.5 });
  need(br.ok, br.reason ?? '');
  keys(br, { ...ENVELOPE, terminal: 1, points: 1, events: 1, end: 1, state: 1, done: 0 }, 'branch');
  state(br.state, 'branch.state');
  for (const p of br.points) {
    num(p.V, 'branch.points[].V'); num(p.I, 'branch.points[].I');
    for (const t of Object.values(p.terminals)) keys(t, { V: 1, current: 1 }, 'branch.points[].terminals[]');
    num(p.dVds, 'branch.points[].dVds');
    nums(p.dIdV, 'branch.points[].dIdV');
    str(p.certified, 'branch.points[].certified');
    state(p.state, 'branch.points[].state');
    if (p.stability) { str(p.stability.verdict, 'branch.points[].stability.verdict'); for (const m of p.stability.modes) num(m.re, 'branch.points[].stability.modes[].re'); }
  }
  for (const e of br.events) { oneOf(e.kind, ['fold', 'hopf', 'mismatch', 'end'], 'branch.events[].kind'); num(e.V, 'branch.events[].V'); num(e.I, 'branch.events[].I'); }
  if (br.end !== null) str(br.end, 'branch.end');
  const after = diode.solve({ from: br });
  solved(after, 'solve from a branch');

  const run = diode.advance({
    from: on, by: 1e-9, V: { right: kit.ramp({ from: 0.4, to: 0.45, duration: 1e-9 }) },
    record: { every: 2e-10, probes: [{ x: 1.5e-6, species: 'e-', quantity: 'c' }, { x: 5e-7, quantity: 'phi' }, { interface: 'n|p', flux: 'e-' }] },
  });
  need(run.ok, run.reason ?? '');
  keys(run, { ...ENVELOPE, ...READOUTS, state: 1, start: 1, done: 0, stopped: 0, trace: 1, impulses: 0 }, 'advance');
  envelope(run, 'advance');
  state(run.state, 'advance.state');
  readouts(run, 'advance');
  if (run.done !== undefined) bool(run.done, 'advance.done');
  keys(run.trace, { t: 1, terminals: 1, light: 0, total: 1, impulses: 1, probes: 0 }, 'advance.trace');
  arr(run.trace.t, 'advance.trace.t');
  for (const [name, t] of Object.entries(run.trace.terminals)) {
    keys(t, { V: 1, current: 1, passed: 1, currentError: 0, currentResolution: 0, currentScale: 0 }, `advance.trace.terminals.${name}`);
    arr(t.current, `advance.trace.terminals.${name}.current`);
    arr(t.passed, `advance.trace.terminals.${name}.passed`);
  }
  nums(run.trace.total, 'advance.trace.total');
  for (const p of run.trace.probes ?? []) arr(p, 'advance.trace.probes[]');
  need(run.trace.probes?.length === 3, 'three probes');
  const quick = diode.advance({ from: on, by: 1e-9, promise: false, budgetMs: 0 });
  keys(quick, { ...ENVELOPE, ...READOUTS, state: 1, start: 1, done: 0, stopped: 0, trace: 1, impulses: 0 }, 'advance (budget)');
  throws(() => quick.trace, 'ResultError', 'advance.trace without record');
  const rise = diode.advance({ from: on, by: 1e-9, V: { right: kit.ramp({ from: 0.4, to: 0.45, duration: 1e-9 }) }, until: { V: { right: 0.42 }, current: { right: { above: 1e30 }, left: { below: -1e30 } } } });
  need(rise.ok && !!rise.stopped, rise.reason ?? 'a ramp reaches a level on it');
  if (rise.stopped) {
    keys(rise.stopped, { V: 0, current: 0, at: 1, time: 1, timeError: 0 }, 'advance.stopped');
    need(rise.stopped.V === 'right', 'advance.stopped.V names the terminal');
    num(rise.stopped.at, 'advance.stopped.at'); num(rise.stopped.time, 'advance.stopped.time');
  }
  // a jump's impulses: per terminal { charge, displacement, storage } (declared Record<string, number>
  // until the docs-device port read one: its item 10)
  const jump = diode.advance({ from: on, by: 1e-9, V: { right: { t: [0, 5e-10, 5e-10], values: [0.4, 0.4, 0.35] } }, record: { every: 5e-10 } });
  need(jump.ok && !!jump.impulses?.length, jump.reason ?? 'a jump makes an impulse');
  for (const list of [jump.impulses ?? [], jump.trace.impulses]) {
    for (const p of list) {
      keys(p, { time: 1, terminals: 1 }, 'advance.impulses[]');
      num(p.time, 'advance.impulses[].time');
      for (const [name, q] of Object.entries(p.terminals)) {
        keys(q, { charge: 1, displacement: 1, storage: 1 }, `advance.impulses[].terminals.${name}`);
        num(q.charge, 'charge'); num(q.displacement, 'displacement'); num(q.storage, 'storage');
      }
    }
  }

  for (const w of on.warnings) if (w.regrid) need(diode.regrid(w.regrid).x.length > 0, 'a warning\'s regrid is a grid'); // (typed as regrid takes it)
  const fine = diode.regrid({ hmin: units.nm(0.5), regions: { p: { hmax: units.nm(10) } } });
  const moved = fine.carry(on.state);
  need(moved.ok, moved.reason ?? '');
  keys(moved, { ...ENVELOPE, ...READOUTS, state: 1, restarted: 0, carried: 0 }, 'carry');
  envelope(moved, 'carry');
  readouts(moved, 'carry');
  if (moved.restarted !== undefined) bool(moved.restarted, 'carry.restarted');
  solved(fine.solve({ from: moved }), 'solve from a carry');
  // (retime: the same state on a clock that reads t now, a State)
  const later = driftlet.retime(run, 5);
  state(later, 'retime');
  need(later.time === 5, 'retime: its time');
  const litDiode = compile({ ...diodeDef, light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e5, toward: '+x' } } }), lit = litDiode.solve();
  solved(lit, 'a lit diode');
  solved(litDiode.solve({ from: lit, light: 0.5 }), 'at half the light');
  solved(litDiode.solve({ light: { sun: 0.1 } }), 'at a tenth of one source');
  const flash = litDiode.advance({ from: lit, by: 1e-9, light: { sun: kit.pulse({ width: 5e-10, amplitude: 1 }) }, record: { every: 5e-10 } });
  for (const l of Object.values(flash.trace.light ?? {})) arr(l.multiple, 'advance.trace.light.sun.multiple');
  need(litDiode.advance({ from: flash, by: 1e-9, light: kit.ramp({ from: 0, to: 1, duration: 1e-9 }) }).ok, 'a waveform for every source');
  const thick = diode.edit({ 'regions/n/length': units.um(2) });
  solved(thick.solve(), 'an edited device');

  // a failed call: its readouts and state throw why, its keys those of an ok one
  const failed = diode.solve({ from: eq, V: { right: 3 }, newtonOnly: true, numerics: { maxIterations: 2 } });
  need(!failed.ok, 'a Newton run of 2 iterations to 3 V fails');
  keys(failed, { ...ENVELOPE, ...READOUTS, state: 1, start: 1, done: 0 }, 'failed solve');
  need(failed.reason !== undefined && failed.code !== undefined && failed.fix !== undefined && failed.detail !== undefined, 'a failed result says why');
  str(failed.reason, 'failed.reason');
  str(failed.code, 'failed.code');
  str(failed.detail, 'failed.detail'); str(failed.fix, 'failed.fix'); str(kit.statusLine(failed, null), 'statusLine');
  throws(() => failed.state, 'ResultError', 'failed.state');
  throws(() => failed.terminals, 'ResultError', 'failed.terminals');

  // wrong calls throw a CallError; retired spellings their rename
  throws(() => diode.solve({ from: undefined }), 'CallError', 'solve({ from: undefined })');
  throws(() => diode.set(), 'CallError', 'dev.set()');
  throws(() => diode.step(1e-9), 'CallError', 'dev.step()');
  throws(() => diode.solution(), 'CallError', 'dev.solution()');
  throws(() => diode.grid, 'CallError', 'dev.grid');
  throws(() => diode.solver, 'CallError', 'dev.solver');
  throws(() => new driftlet.Device(), 'CallError', 'new Device()');
  throws(() => new driftlet.DeviceError(), 'CallError', 'new DeviceError()');
  throws(() => new driftlet.SolverError(), 'CallError', 'new SolverError()');
  throws(() => compile({ T: 300, regions: [{ name: 'x', material: 'nope', length: 1e-6 }] }), 'DefinitionError', 'compile of a definition with no such material');
  for (const E of [driftlet.CallError, driftlet.ResultError, driftlet.DefinitionError, kit.KitError]) need(new E('m').message === 'm', `new ${E.name}(message)`);
  for (const f of [kit.build, kit.layer, kit.combine, kit.alloy, kit.recorder, kit.injector, kit.photogeneration, kit.recombination]) throws(() => f(), 'KitError', `${f.name}()`);
  // (1.x's curated perovskite cell: a definition, IonMonger's own scans of it, and a loop's figures read
  // from a 2.0 trace, the current into the device)
  /** @type {Definition} */
  const pvCell = kit.perovskiteCell({ V: 1.2, light: 1, bulkSRH: true });
  strs(Object.keys(pvCell.contacts ?? {}), 'perovskiteCell().contacts');
  str(kit.PEROVSKITE_SCANS.source, 'PEROVSKITE_SCANS.source');
  for (const scan of [kit.PEROVSKITE_SCANS.full[0], kit.PEROVSKITE_SCANS.noBulkSRH[6]]) {
    keys(scan, { rate: 1, J0: 1, rev: 1, fwd: 1, hi: 1 }, 'PEROVSKITE_SCANS.full[k]');
    keys(scan.rev, { Pmax: 1, Voc: 1 }, 'PEROVSKITE_SCANS.full[k].rev');
  }
  const loop = kit.hysteresis({ t: [0, 1, 2, 3, 4], terminals: { right: { V: [1.2, 0.6, 0, 0.6, 1.2], current: [10, -200, -220, -190, 10] } } }, { turn: 2, terminal: 'right' });
  num(kit.hysteresis({ t: [0, 1, 2, 3, 4], terminals: { right: { V: [1.2, 0.6, 0, 0.6, 1.2], current: [10, -200, -220, -190, 10] } } }, 2).turn, 'hysteresis(trace, turn): the turn, 1.x\'s spelling');
  keys(loop, { rev: 1, fwd: 1, hi: 1, turn: 1 }, 'hysteresis()');
  keys(loop.fwd, { Pmax: 1, Voc: 1 }, 'hysteresis().fwd');
  num(kit.hysteresis({ t: [0, 1, 2, 3, 4], terminals: { right: { V: [1.2, 0.6, 0, 0.6, 1.2], current: [10, -200, -220, -190, 10] } } }).hi, 'hysteresis(trace).hi');
  for (const f of [driftlet.build, driftlet.layer, driftlet.combine, driftlet.alloy, driftlet.recorder, driftlet.injector, driftlet.photogeneration, driftlet.recombination]) throws(() => f({}), 'KitError', `${f.name}({})`);

  // --- the Fe³⁺/Fe²⁺ cell: a metal's face, a bath, a CV
  const water = aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 });
  num(water.materials.water.species['K+'].D, "aqueous(…).materials.water.species['K+'].D");
  const pt = metal('Pt');
  num(pt.materials.Pt.conductor.conductivity, 'metal(…).conductor.conductivity');
  const couple = kit.half('Fe3+ + e- = Fe2+');
  keys(couple, { equation: 1, fixed: 0 }, 'half');
  const cellBath = bath({ 'K+': 1000, 'Cl-': 1020.003, 'Fe3+': 1e-3, 'Fe2+': 10 }, { reference: AgAgCl, V: 0 });
  keys(cellBath, { bath: 1, V: 0, I: 0, R: 0 }, 'bath');
  keys(cellBath.bath, { c: 1, reference: 1, offset: 0, material: 0, sealed: 0 }, 'bath.bath');
  const lead = ohmic({ carriers: ['e-'] });
  keys(lead, { terminal: 1, phi: 1, species: 1, V: 0, I: 0, R: 0 }, 'ohmic');
  oneOf(typeof lead.phi === 'string' ? lead.phi : 'a plate', ['bulk'], 'ohmic.phi');
  need(typeof ohmic({ V: 0, phi: { type: 'pinned', zeroCharge: 'neutral' } }).phi === 'object', 'ohmic({ phi }) keeps the plate');
  for (const link of Object.values(lead.species)) { oneOf(link.type, ['equilibrium'], 'ohmic.species[].type'); num(link.offset, 'ohmic.species[].offset'); }
  /** @type {Definition} */
  const feDef = {
    version: 2, T: 298.15, library: [water, pt],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 250e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: { E: 0, vs: { equation: couple.equation, at: { 'Fe3+': 1000, 'Fe2+': 1000 } } } }, diffuse: { epsr: 78.3 }, reactions: [{ ...couple, k0: 10 }] } },
    contacts: { left: lead, right: cellBath },
    grid: { hmin: 10e-9, hmax: 2e-6 },
  };
  const cell = compile(feDef);
  const rest = cell.solve({ V: { left: 0.3 } });
  solved(rest, 'the Fe cell');
  need(rest.interfaces['Pt|water'].rates.length === 1 && Object.keys(rest.electrodes).length === 1 && rest.electrodes['Pt|water'].charge !== undefined && rest.layers.length === 1, 'the Fe cell reads its face');
  const cv = cell.advance({ from: rest, by: 0.1, V: { left: kit.triangle({ from: 0.3, to: 0.4, period: 0.2 }) }, record: { every: 0.05 }, promise: false, rtol: 1e-3, maxStep: 0.05 });
  need(cv.ok, cv.reason ?? '');
  arr(cv.trace.terminals.left.current, 'cv.trace.terminals.left.current');
  arr(kit.level(rest, couple), 'level(r, half)');
  arr(kit.level(rest, AgAgCl, { standard: false }), 'level(r, AgAgCl)');
  num(SHE.offset, 'SHE.offset');
  str(RHE.name, 'RHE.name');
  const warm = kit.agAgCl(310.15);
  num(warm.offset, 'agAgCl(T).offset'); num(warm.fixed.AgCl, 'agAgCl(T).fixed.AgCl');
  num(kit.waterMu0(310.15), 'waterMu0(T)');
  const pol = kit.polarization(rest, { interface: 'Pt|water' }, [0.3, 0.35], { surface: 'held' });
  keys(pol, { V: 1, current: 1, reactions: 1, bare: 0, theta: 0 }, 'polarization');
  arr(pol.current, 'polarization.current');
  for (const rx of pol.reactions) {
    keys(rx, { equation: 1, level: 1, rate: 1, current: 1, equilibrated: 0 }, 'polarization.reactions[]');
    arr(rx.rate, 'polarization.reactions[].rate');
    num(rx.level, 'polarization.reactions[].level');
  }
  // where the power goes in that steady state: every part and sheet found by its plain fields
  const book = kit.dissipation(rest);
  keys(book, { total: 1, unit: 1, input: 1, out: 1, stored: 1, run: 1, ties: 1, residual: 1, scale: 1, parts: 1, byMechanism: 1, byPlace: 1, profile: 1 }, 'dissipation');
  oneOf(book.unit, ['W/m²', 'W/m', 'W'], 'dissipation.unit');
  num(book.total, 'dissipation.total');
  for (const x of book.input) { keys(x, { work: 1, power: 1 }, 'dissipation.input[]'); num(x.power, 'dissipation.input[].power'); }
  for (const x of book.out) { keys(x, { terminal: 1, power: 1, electrical: 1, chemical: 1 }, 'dissipation.out[]'); num(x.power, 'dissipation.out[].power'); num(x.electrical, 'dissipation.out[].electrical'); num(x.chemical, 'dissipation.out[].chemical'); }
  const partPlan = /** @type {const} */ ({ label: 1, mechanism: 1, power: 1, species: 0, equation: 0, coupled: 0, members: 0, region: 0, interface: 0, contact: 0, port: 0, record: 0 });
  for (const p of book.parts) { keys(p, partPlan, 'dissipation.parts[]'); num(p.power, 'dissipation.parts[].power'); str(p.label, 'dissipation.parts[].label'); }
  for (const m of book.byMechanism) {
    keys(m, { label: 1, mechanism: 1, species: 0, equation: 0, coupled: 0, at: 1, power: 1, density: 1 }, 'dissipation.byMechanism[]');
    arr(m.density, 'dissipation.byMechanism[].density');
  }
  for (const p of book.byPlace) { keys(p, { label: 1, at: 1, power: 1 }, 'dissipation.byPlace[]'); oneOf(p.at, ['region', 'interface', 'contact', 'port'], 'dissipation.byPlace[].at'); }
  // while it moves: what the stores take up, and the run's joules
  const moving = kit.dissipation(cv), joules = moving.run, storePlan = /** @type {const} */ ({ label: 1, store: 1, species: 0, region: 0, interface: 0, contact: 0, port: 0 });
  keys(moving.stored, { total: 1, parts: 1 }, 'dissipation.stored');
  for (const p of moving.stored.parts) { keys(p, { ...storePlan, power: 1 }, 'dissipation.stored.parts[]'); num(p.power, 'dissipation.stored.parts[].power'); oneOf(p.store, ['chemical', 'field', 'capacitor'], 'dissipation.stored.parts[].store'); }
  keys(joules, { from: 1, to: 1, unit: 1, total: 1, input: 1, out: 1, stored: 1, stepError: 1, ties: 1, residual: 1, scale: 1, parts: 1, byMechanism: 1, byPlace: 1 }, 'dissipation.run');
  oneOf(joules.unit, ['J/m²', 'J/m', 'J'], 'dissipation.run.unit');
  for (const v of [joules.from, joules.to, joules.total, joules.stepError, joules.stored.total]) num(v, 'dissipation.run');
  for (const x of joules.out) { keys(x, { terminal: 1, energy: 1, electrical: 1, chemical: 1 }, 'dissipation.run.out[]'); num(x.energy, 'dissipation.run.out[].energy'); }
  for (const p of joules.stored.parts) { keys(p, { ...storePlan, energy: 1 }, 'dissipation.run.stored.parts[]'); num(p.energy, 'dissipation.run.stored.parts[].energy'); }
  for (const p of joules.parts) { keys(p, { label: 1, mechanism: 1, energy: 1, species: 0, equation: 0, coupled: 0, members: 0, region: 0, interface: 0, contact: 0, port: 0, record: 0 }, 'dissipation.run.parts[]'); num(p.energy, 'dissipation.run.parts[].energy'); }
  for (const m of joules.byMechanism) keys(m, { label: 1, mechanism: 1, species: 0, equation: 0, coupled: 0, at: 1, energy: 1 }, 'dissipation.run.byMechanism[]');
  for (const p of joules.byPlace) keys(p, { label: 1, at: 1, energy: 1 }, 'dissipation.run.byPlace[]');
  // (a sheet's place is its byPlace entry's label, so the two are found by one string)
  for (const sh of book.profile.sheets) need(book.byPlace.some((p) => p.label === sh.place), `dissipation.profile.sheets[].place ${JSON.stringify(sh.place)} is a byPlace label`);
  keys(book.profile, { x: 1, volume: 1, density: 1, sheets: 1 }, 'dissipation.profile');
  arr(book.profile.density, 'dissipation.profile.density');
  arr(book.profile.volume, 'dissipation.profile.volume');
  for (const sh of book.profile.sheets) { keys(sh, { x: 1, place: 1, ...partPlan }, 'dissipation.profile.sheets[]'); num(sh.x, 'dissipation.profile.sheets[].x'); }
  need(book.parts.some((p) => p.mechanism === 'reaction' && p.interface === 'Pt|water' && p.equation === couple.equation), "the face's reaction is a part, by its fields");

  // --- a gated membrane (Hodgkin and Huxley's axon) and a permeable one: gates, V, dipole, oneWay
  const hh = hodgkinHuxley({ T: 279.45 });
  keys(hh, { gates: 1, gating: 1, species: 1 }, 'hodgkinHuxley');
  // (spread into a port, whose gates read its own V: with area, no gating)
  keys(hodgkinHuxley({ T: 279.45, area: 2e6 }), { gates: 1, species: 1 }, 'hodgkinHuxley({ area })');
  const ions = { 'Na+': 1.334e-9, 'K+': 1.957e-9, 'Cl-': 2.032e-9, 'A-': 0.5e-9 };
  // (the baths at Hodgkin and Huxley's Nernst levels, 50, −77 and −54.4 mV, at 6.3 °C)
  const VTax = (GAS_CONSTANT * 279.45) / FARADAY, inside = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 };
  const outside = { 'Na+': 50 * Math.exp(0.05 / VTax), 'K+': 400 * Math.exp(-0.077 / VTax), 'Cl-': 40 * Math.exp(0.054387 / VTax), 'A-': 0 };
  outside['A-'] = outside['Na+'] + outside['K+'] - outside['Cl-'];
  /** @param {Definition['interfaces']} interfaces @returns {Definition} */
  const membrane = (interfaces) => ({
    version: 2, T: 279.45,
    species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'A-', z: -1, cRef: 1000 }],
    materials: { water: { epsr: 0, species: Object.fromEntries(Object.entries(ions).map(([s, D]) => [s, { D, mu0: 0 }])) } },
    regions: [{ name: 'out', material: 'water', length: 1e-6 }, { name: 'in', material: 'water', length: 1e-6 }],
    interfaces,
    contacts: { left: bath(outside, { reference: 'phi', V: 0 }), right: bath(inside, { reference: 'phi', I: 0 }) },
    grid: { hmin: 20e-9, hmax: 0.2e-6 },
  });
  const axon = compile(membrane({ 'out|in': { capacitance: { C: units.uFperCm2(1) }, diffuse: { epsr: 78.3 }, gates: hh.gates, gating: { ...hh.gating, inside: 'in' }, species: { ...hh.species, 'A-': 'blocked' } } }));
  for (const [face, g] of Object.entries(axon.gating)) { num(g.k, `dev.gating['${face}'].k`); str(g.inside, `dev.gating['${face}'].inside`); oneOf(g.voltage, ['membrane', 'bath-to-bath'], `dev.gating['${face}'].voltage`); }
  oneOf(hh.gating.voltage, ['bath-to-bath'], 'hodgkinHuxley.gating.voltage');
  for (const g of Object.values(hh.gates)) for (const rate of [g.alpha, g.beta]) oneOf(rate.type, ['exp', 'sigmoid', 'expLinear'], 'hodgkinHuxley.gates[].type');
  for (const ch of Object.values(hh.species)) oneOf(ch.type, ['conductance'], 'hodgkinHuxley.species[].type');
  const axonRest = axon.solve();
  solved(axonRest, 'the axon');
  nums(axonRest.interfaces['out|in'].gates, 'the axon gates');
  num(axonRest.interfaces['out|in'].V, "the axon's membrane V");
  const ghk = compile(membrane({ 'out|in': { capacitance: { C: units.uFperCm2(1) }, diffuse: { epsr: 78.3 }, species: { 'Na+': { type: 'permeability', P: 1e-9 }, 'K+': { type: 'permeability', P: 2e-8 }, 'Cl-': { type: 'permeability', P: 5e-9 }, 'A-': 'blocked' } } })).solve();
  solved(ghk, 'a GHK membrane');
  need(Object.keys(ghk.interfaces['out|in'].oneWay).length === 3, 'oneWay for each permeating species');
  num(kit.ghkCurrent(1, 50, 437, -0.065, 279.45), 'ghkCurrent');
  num(kit.henderson({ 'K+': 100, 'Cl-': 100 }, { 'K+': 10, 'Cl-': 10 }, IONS), 'henderson');
  num(kit.planck({ 'K+': 100, 'Cl-': 100 }, { 'K+': 10, 'Cl-': 10 }, IONS, { T: 298.15 }), 'planck');

  // --- a gate on a film (a port), and a concentrated electrolyte (mixtures, electrolytes)
  const VT = (GAS_CONSTANT * 298.15) / FARADAY;
  /** @type {import('driftlet').ContactDef} */
  const end = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'uncharged' };
  const tft = compile({
    T: 298.15, species: [{ name: 'e-', z: -1, cRef: 46 }], materials: { film: { epsr: 0, species: { 'e-': { D: 1e-2 * VT, mu0: 0 } } } },
    regions: [{ name: 'channel', material: 'film', length: 10e-6 }],
    contacts: { left: end, right: { ...end, V: 0.1 } },
    ports: { gate: { region: 'channel', V: 1, area: 1e8, capacitance: { C: 1e-3, zeroCharge: 0.3 } } },
    grid: { hmin: 10e-6 / 400, hmax: 10e-6 / 50 },
  }).solve();
  solved(tft, 'a TFT');
  num(tft.terminals.gate.charge, 'the gate terminal\'s charge');
  arr(tft.ports.gate.nodeCurrent, 'the gate port\'s current per node');
  const mixed = compile({
    T: 298.15, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
    materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1 / 30000 } }, D: { 'Li+|S': 1e-9, 'X-|S': 2e-9, 'Li+|X-': 3e-10 } } } },
    regions: [{ name: 'el', material: 'el', length: 1e-4, c0: { 'Li+': 1000, 'X-': 1000 } }],
    contacts: { left: bath({ 'Li+': 1000, 'X-': 1000, S: 30000 }, { reference: 'X-', V: 0 }), right: bath({ 'Li+': 1000, 'X-': 1000, S: 30000 }, { reference: 'X-', V: 0 }) },
  }).solve();
  solved(mixed, 'a Maxwell–Stefan electrolyte');
  need(mixed.mixtures.length === 1 && mixed.electrolytes.length === 1, 'a mixture and an electrolyte');
  // (a closed gas: both ends walls, so its compression ε, one number, Σ v̄c = 1 + ε, is read)
  const box = compile({
    T: 298.15, species: [{ name: 'A', z: 0, cRef: 40 }, { name: 'B', z: 0, cRef: 40 }],
    materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { A: 1 / 40, B: 1 / 40 } }, D: { 'A|B': 2e-5 } } } },
    regions: [{ name: 'gas', material: 'gas', length: 1e-3, c0: { A: { x: [0, 1e-3], values: [10, 30] }, B: { x: [0, 1e-3], values: [30, 10] } } }],
  }).solve();
  solved(box, 'a closed Maxwell–Stefan gas');
  need(box.mixtures.length === 1 && box.mixtures[0].ends.left === 'closed' && typeof box.mixtures[0].compression === 'number', `a closed gas reads its compression: ${JSON.stringify(box.mixtures[0]?.compression)}`);

  // --- the kit's other helpers
  const p = kit.pulse({ start: 1e-3, width: 1e-3, amplitude: 0.1 });
  keys(p, { t: 1, values: 1 }, 'pulse');
  const sq = kit.square({ high: 1, low: 0, period: 1e-3 });
  keys(sq, { t: 1, values: 1, repeat: 1 }, 'square');
  keys(kit.shift(sq, 1e-3), { t: 1, values: 1, repeat: 1 }, 'shift(wave, by)');
  keys(kit.shift(p, on), { t: 1, values: 1 }, 'shift(wave, r)');
  keys(kit.tabulate((x) => x * x, { x0: 0, x1: 1e-6, n: 5 }), { x: 1, values: 1 }, 'tabulate');
  const side = /** @type {const} */ ({ material: 'Si', anchor: 'e-', offset: 4.05 });
  num(kit.vacuumLevel(diodeDef, side), 'vacuumLevel');
  num(kit.vacuumDipole(diodeDef, side, side), 'vacuumDipole');
  num(kit.vacuumZeroCharge(diodeDef, 4.5, side), 'vacuumZeroCharge');
  const t = kit.trap(si, { density: units.perCm3(1e15), tauN: 1e-6, tauP: 1e-6 });
  keys(t, { library: 1, bulkReactions: 1, c0: 1, trap: 1 }, 'trap');
  keys(t.trap, { name: 1, material: 1, empty: 1, full: 1, density: 1, n1: 1, ni: 1 }, 'trap().trap');
  nums(kit.trapC0(t, { donors: units.perCm3(1e16) }), 'trapC0');
  for (const w of kit.unitWarnings({ ...diodeDef, T: 3 })) keys(w, { code: 1, message: 1, fix: 1, where: 1 }, 'unitWarnings[]');
  str(kit.describe(diodeDef), 'describe');
  const report = kit.check(on);
  keys(report, { ok: 1, items: 1, text: 1, gridErrors: 1 }, 'check');
  const errors = report.gridErrors;
  need(errors, 'check.gridErrors: null for a diode');
  keys(errors, { trust: 1, terminals: 1, bulkReactions: 1, light: 1, interfaces: 1 }, 'check.gridErrors');
  str(errors.trust, 'check.gridErrors.trust');
  for (const e of Object.values(errors.terminals)) { keys(e, { V: 1, current: 1, charge: 1, supply: 1 }, 'check.gridErrors.terminals.*'); num(e.current, 'check.gridErrors.terminals.*.current'); }
  for (const e of [...errors.bulkReactions, ...Object.values(errors.light), ...Object.values(errors.interfaces).flatMap((f) => f.rates)]) num(e.total, 'check.gridErrors.*.total');
  for (const it of report.items) {
    keys(it, { name: 1, ok: 1, summary: 1, details: 0 }, 'check.items[]');
    need(it.ok === null || typeof it.ok === 'boolean', 'check.items[].ok');
  }
  const tr = kit.traces(on, { energy: true });
  keys(tr, { x: 1, series: 1, regions: 1, faces: 1, range: 1, energy: 1 }, 'traces');
  for (const s of tr.series) {
    keys(s, { id: 1, label: 1, kind: 1, species: 0, role: 1, slot: 1, shift: 0, y: 1 }, 'traces.series[]');
    oneOf(s.kind, ['level', 'standard', 'phi', 'redox', 'redox-standard'], 'traces.series[].kind');
    oneOf(s.role, ['electron', 'cation', 'anion', 'redox', 'phi'], 'traces.series[].role');
    arr(s.y, 'traces.series[].y');
  }
  for (const r of tr.regions) keys(r, { name: 1, material: 1, x0: 1, x1: 1, graded: 0 }, 'traces.regions[]');
  const role = kit.speciesRole(on, 'e-');
  keys(role, { role: 1, slot: 1 }, 'speciesRole');
  oneOf(role.role, ['electron', 'cation', 'anion'], 'speciesRole.role');
  str(kit.typeset('SO42-', -2), 'typeset');

  const swarm = kit.particles(on, { dots: 20, cells: 40, random: () => 0.5 });
  /** @param {import('driftlet/kit').Swarm} sw @param {string} at */
  const swarmed = (sw, at) => {
    keys(sw, { cells: 1, species: 1, weight: 1, sea: 1, dots: 1, events: 1, crossed: 1, time: 1, step: 1, update: 1, expected: 1 }, at);
    for (const c of sw.cells) keys(c, { x0: 1, x1: 1, region: 1 }, `${at}.cells[]`);
    nums(sw.weight, `${at}.weight`);
    for (const d of sw.dots) keys(d, { species: 1, cell: 1, x: 1 }, `${at}.dots[]`);
    for (const e of sw.events) { keys(e, { species: 1, kind: 1, x: 1, dir: 0 }, `${at}.events[]`); oneOf(e.kind, ['in', 'out', 'made', 'unmade', 'cross'], `${at}.events[].kind`); }
    for (const [nm, c] of Object.entries(sw.crossed)) { keys(c, { up: 1, down: 1 }, `${at}.crossed.${nm}`); f64(c.up, `${at}.crossed.${nm}.up`); }
    for (const [nm, sea] of Object.entries(sw.sea)) need(sea instanceof Uint8Array, `${at}.sea.${nm}: declared a Uint8Array`);
    num(sw.time, `${at}.time`);
    f64(sw.expected(sw.species[0]), `${at}.expected()`);
  };
  swarmed(swarm, 'particles');
  swarmed(swarm.step(1e-12), 'particles.step()');
  need(swarm.events.length > 0, 'a step of a biased diode moves dots in and out');
  swarmed(swarm.update(on, { resample: true }), 'particles.update()');

  // --- live (its answers are promises, which test/live.test.js holds; here its shape, and the info's type)
  /** @param {import('driftlet/kit').LiveInfo} info */
  const told = (info) => { num(info.ms, 'LiveInfo.ms'); bool(info.failed, 'LiveInfo.failed'); };
  /** @type {import('driftlet/kit').LiveResult} */
  const editedFrame = moved; // (an edit between transient frames answers with the carried state: test/live.test.js)
  need(editedFrame.kind === 'carry', 'a carry result');
  const lv = kit.live(diodeDef, { budgetMs: 12, promise: false, onresult: (r, info) => { told(info); need(info.failed || (r !== null && r.ok), 'onresult gets a result, or on a failure the last good one (null before any)'); } });
  keys(lv, { set: 1, edit: 1, define: 1, advance: 1, solve: 1, impedance: 1, ready: 1, result: 1, device: 1, close: 1 }, 'live');
  need(lv.ready instanceof Promise && lv.result === null, 'live: ready a promise, no result yet');
  // (result and device read-only: a page that wrote lv.result would have been warmed from its own value)
  throws(() => { /** @type {any} */ (lv).result = on; }, 'TypeError', 'live: result is read-only');
  throws(() => { /** @type {any} */ (lv).device = null; }, 'TypeError', 'live: device is read-only');
  /** @type {Promise<import('driftlet/kit').LiveAnswer>[]} */
  const owed = [lv.set({ V: { right: 0.1 } }), lv.edit({ 'regions/n/donors': 1 }), lv.define(diodeDef), lv.advance({ by: 1e-9, budgetMs: 4 })];
  need(owed.every((p) => p instanceof Promise), 'live: each change a promise');
  lv.close();

  // --- plot
  str(plot.bandDiagram(on, { energy: true, width: 400 }), 'bandDiagram');
  str(plot.levelChart(kit.traces(rest), { height: 300 }), 'levelChart');
  const iv = plot.terminalCurve([eq, on], 'right', { out: true, current: 'mA/cm²', label: 'diode' });
  keys(iv, { x: 1, y: 1, xlabel: 1, ylabel: 1, label: 0 }, 'terminalCurve');
  need(iv.ylabel === 'current out of right (mA/cm²)' && iv.y[1] === -on.terminals.right.current / 10, 'terminalCurve: out of right, in mA/cm²');
  str(plot.lineChart([iv, { x: iv.x, y: iv.y, dash: true, label: 'again' }], { ylim: [-1, 1], points: [{ x: 0.4, y: 0, label: 'p' }], bands: [{ x0: 0, x1: 0.2, label: 'n' }], lines: [{ x: 0.1, label: 'V_bi' }, { y: 0.5, color: 'red' }] }), 'lineChart');
  str(plot.themeColor('cation', 1, { dark: true }), 'themeColor');
  need(plot.themeColor('phi') === plot.themeColor('neutral') && plot.themeColor('neutral', 2) === plot.themeColor('phi'), "themeColor: φ's ink, a neutral's too, needs no slot");
  throws(() => plot.themeColor('cation', /** @type {any} */ (undefined)), 'KitError', "themeColor('cation'): a species' colour is per slot");
  for (const part of plot.labelParts('V_{e⁻}')) keys(part, { text: 1, sub: 1 }, 'labelParts[]');
  need(typeof plot.THEME === 'object', 'THEME');
}

/**
 * The definition's types against the facade's own key lists (api-definition.js DEFINITION_KEYS):
 * each level's plan lists its type's keys (tsc holds it to the type) and must be the code's list, both
 * ways, but for a key the code names only to refuse it (REFUSED, with why). And each key a type marks
 * required, left out of a definition compile takes, is refused (a type that asks for one compile
 * doesn't need would refuse a definition that works).
 * @param {Record<string, readonly string[]>} code
 * @param {{ driftlet: Driftlet, kit: Kit }} lib
 */
export function definitionKeys(code, { driftlet, kit }) {
  const REFUSED = { interface: { sheetCharge: 'a charged plane is 2.x: compile refuses it, naming that' } };
  // (annotated, not cast: a cast skips the check of keys the type lacks)
  /** @type {KeyPlan<Definition>} */
  const definitionPlan = { version: 0, T: 1, library: 0, species: 0, materials: 0, regions: 1, interfaces: 0, contacts: 0, ports: 0, bulkReactions: 0, light: 0, grid: 0, geometry: 0 };
  /** @type {KeyPlan<import('driftlet').RegionDef>} */
  const regionPlan = { name: 1, material: 1, length: 1, c0: 0, fixedCharge: 0, donors: 0, acceptors: 0, grade: 0, velocity: 0, mixing: 0, grid: 0 };
  /** @type {KeyPlan<import('driftlet').InterfaceDef>} */
  const interfacePlan = { capacitance: 0, diffuse: 0, inner: 0, reactions: 0, gates: 0, gating: 0, species: 0, phi: 0, dipole: 0, step: 0, planes: 0, gaps: 0, surface: 0, sheetCharge: 0 };
  /** @type {KeyPlan<import('driftlet').ContactDef>} */
  const contactPlan = { V: 0, I: 0, R: 0, terminal: 0, species: 0, phi: 0, capacitance: 0, bath: 0 };
  /** @type {KeyPlan<import('driftlet').PortDef>} */
  const portPlan = { region: 1, window: 0, V: 0, I: 0, R: 0, terminal: 0, offset: 0, area: 0, capacitance: 0, reactions: 0, species: 0, surface: 0, gates: 0, bath: 0 };
  /** @type {KeyPlan<import('driftlet').BathDef>} */
  const bathPlan = { c: 1, reference: 1, offset: 0, material: 0, sealed: 0 };
  // (a port's bath: no material or sealed, which place a contact's end region; its own plan, held here
  // by compile: each key a contact's bath takes beyond it refused on a port's)
  /** @type {KeyPlan<NonNullable<import('driftlet').PortDef['bath']>>} */
  const portBathPlan = { c: 1, reference: 1, offset: 0 };
  /** @type {KeyPlan<import('driftlet').GridOptions>} */
  const gridPlan = { hmin: 0, hmax: 0, ratio: 0, minCells: 0, hLeft: 0, hRight: 0 };
  /** @type {{ [level: string]: Record<string, 0 | 1> }} */
  const plans = { definition: definitionPlan, region: regionPlan, interface: interfacePlan, contact: contactPlan, port: portPlan, bath: bathPlan, grid: gridPlan };
  need(Object.keys(code).sort().join() === Object.keys(plans).sort().join(), `the code's levels ${Object.keys(code)} against the plans' ${Object.keys(plans)}`);
  for (const [level, plan] of Object.entries(plans)) {
    /** @type {Record<string, string>} */
    const refused = /** @type {Record<string, Record<string, string>>} */ (REFUSED)[level] ?? {};
    for (const k of code[level]) need(k in plan || k in refused, `${level}.${k}: compile takes it, and its type doesn't declare it`);
    for (const k of Object.keys(plan)) need(code[level].includes(k), `${level}.${k}: its type declares it, and compile refuses it`);
  }
  // required keys: each left out of a definition that compiles is refused (each the plans mark 1)
  const required = Object.entries(plans).flatMap(([level, plan]) => Object.entries(plan).filter(([, r]) => r).map(([k]) => `${level}.${k}`));
  const dropped = ['definition.T', 'definition.regions', 'region.name', 'region.material', 'region.length', 'port.region', 'bath.c', 'bath.reference'];
  need(required.sort().join() === dropped.sort().join(), `the required keys ${required} are the ones dropped below, ${dropped}`);
  const { compile } = driftlet, { ohmic, bath, semiconductor } = kit;
  /** @returns {Definition} */
  const base = () => ({
    T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1 }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    ports: { probe: { region: 'n', window: [2e-7, 4e-7], area: 1e6, capacitance: { C: 1e-3, zeroCharge: 0 }, V: 0 } },
    light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e5 } },
  });
  compile(base());
  /** @param {(d: any) => void} drop @param {string} at */
  const refusedWithout = (drop, at) => { const d = base(); drop(d); throws(() => compile(d), 'DefinitionError', `${at} left out`); };
  refusedWithout((d) => { delete d.T; }, 'T');
  refusedWithout((d) => { delete d.regions; }, 'regions');
  for (const k of ['name', 'material', 'length']) refusedWithout((d) => { delete d.regions[0][k]; }, `regions[0].${k}`);
  refusedWithout((d) => { delete d.ports.probe.region; }, 'ports.probe.region');
  refusedWithout((d) => { delete d.light.sun.material; }, 'light.sun.material');
  const salt = () => ({ T: 298.15, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }], materials: { w: { epsr: 0, species: { 'K+': { D: 2e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } }, regions: [{ name: 'w', material: 'w', length: 1e-5 }] });
  compile({ ...salt(), contacts: { left: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) } });
  const portBath = (/** @type {Record<string, unknown>} */ b) => compile({ ...salt(), contacts: { left: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 }) }, ports: { p: { region: 'w', window: [2e-6, 8e-6], V: 0, terminal: 'K+', species: { 'K+': { type: 'conductance', G: 1 } }, bath: /** @type {any} */ (b) } } });
  portBath({ c: { 'K+': 10, 'Cl-': 10 }, reference: 'Cl-', offset: 0 });
  for (const k of Object.keys(bathPlan)) {
    if (k in portBathPlan) continue;
    throws(() => portBath({ c: { 'K+': 10, 'Cl-': 10 }, reference: 'Cl-', [k]: k === 'sealed' ? ['Na+'] : 'w' }), 'DefinitionError', `a port's bath with ${k}, which its type leaves out`);
  }
  for (const k of Object.keys(portBathPlan)) need(k in bathPlan, `PortBathDef.${k}: a contact's bath takes it too`);
  for (const k of ['c', 'reference']) {
    const contact = bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', V: 0 });
    delete /** @type {any} */ (contact.bath)[k];
    throws(() => compile({ ...salt(), contacts: { left: contact } }), 'DefinitionError', `a bath's ${k} left out`);
  }
}

// --- every options object, both ways: its type's keys (a plan, held to the type by tsc) against the
// list the helper's own refusal of an unknown option names, and each key the type marks required
// refused when left out of a call that works, each optional one taken without (a key the type
// leaves out is one an agent's TypeScript is told it can't pass; one it marks required, one it must)

/**
 * The options of parameter N of F, its object form (a number or a string beside it left out).
 * @template {(...args: any) => any} F
 * @template {number} N
 * @typedef {KeyPlan<Exclude<Parameters<F>[N], undefined | number | string | boolean | ((...args: any) => any)>>} OptionsPlan
 */

const PROBE_KEY = '__probe__';
/** The keys a refusal of an unknown option lists. @param {() => unknown} call @param {string} at @returns {string[]} */
function listed(call, at) {
  try { call(); } catch (error) {
    const m = error instanceof Error ? /is (?:not an|no grid) option(?:: did you mean [^(]*)? \((?:\w+ takes )?(.*)\)\s*$/.exec(error.message) : null;
    need(m !== null, `${at}: an unknown option threw ${error instanceof Error ? `${error.name}: ${error.message}` : error}, which lists no options`);
    return (m?.[1] ?? '').replace(/, and regions by name$/, ', regions').split(', ');
  }
  need(false, `${at}: an unknown option was taken without a word`);
  return [];
}

/**
 * One options object held to its type: plan (tsc: its type's keys) against what the code lists, and
 * each required key refused when left out of base (a call that works), each optional one taken without.
 * @param {string} at
 * @param {Record<string, 0 | 1>} plan
 * @param {Record<string, unknown> | null} base an options object the call takes (null: only the list is held)
 * @param {(opts: any) => unknown} call
 */
function optionsHeld(at, plan, base, call) {
  const code = listed(() => call({ ...base, [PROBE_KEY]: 1 }), at);
  for (const k of code) need(Object.hasOwn(plan, k), `${at}: '${k}' is an option the code takes, and its type doesn't declare it`);
  for (const k of Object.keys(plan)) need(code.includes(k), `${at}: '${k}' is declared, and the code refuses it (it takes ${code.join(', ')})`);
  if (base === null) return;
  call(base);
  for (const [k, required] of Object.entries(plan)) {
    if (!(k in base)) { need(!required, `${at}: '${k}' is declared required, and the base call works without it`); continue; }
    const { [k]: _, ...without } = base;
    if (required) {
      let refused = false;
      try { call(without); } catch { refused = true; }
      need(refused, `${at}: '${k}' is declared required, and the call takes it left out`);
    } else {
      try { call(without); } catch (error) { need(false, `${at}: '${k}' is declared optional, and left out the call throws: ${error instanceof Error ? error.message : error}`); }
    }
  }
}

/**
 * Every helper's and verb's options against its type.
 * @param {{ driftlet: Driftlet, kit: Kit, plot: Plot }} lib
 */
export function optionKeys({ driftlet, kit, plot }) {
  const { compile } = driftlet;
  const { semiconductor, ohmic, bath, units } = kit;
  const si = semiconductor('Si', { T: 300 });
  /** @type {Definition} */
  const diodeDef = {
    T: 300, library: [si],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(2), hmax: units.nm(50) },
  };
  const dev = compile(diodeDef), eq = dev.solve();
  need(eq.ok, eq.reason ?? '');
  const salt = { 'K+': 100, 'Cl-': 100 }, dilute = { 'K+': 10, 'Cl-': 10 };

  /** @type {OptionsPlan<Kit['semiconductor'], 1>} */
  const semi = { T: 0, material: 0 };
  optionsHeld('semiconductor', semi, { T: 300, material: 'Si2' }, (o) => semiconductor('Si', o));
  /** @type {OptionsPlan<Kit['ohmic'], 0>} */
  const ohm = { carriers: 0, phi: 0, V: 0, I: 0, R: 0 };
  optionsHeld('ohmic', ohm, { carriers: ['e-'], phi: 'bulk', V: 0 }, (o) => ohmic(o));
  /** @type {OptionsPlan<Kit['bath'], 1>} */
  const bathPlan = { reference: 1, offset: 0, sealed: 0, material: 0, V: 0, I: 0, R: 0 };
  optionsHeld('bath', bathPlan, { reference: 'Cl-', offset: 0, sealed: ['Na+'], material: 'water', V: 0 }, (o) => bath(salt, o));
  /** @type {OptionsPlan<Kit['pulse'], 0>} */
  const pulse = { start: 0, width: 1, amplitude: 1, rise: 0, base: 0 };
  optionsHeld('pulse', pulse, { start: 0, width: 1, amplitude: 1, rise: 0.1, base: 0 }, (o) => kit.pulse(o));
  /** @type {OptionsPlan<Kit['square'], 0>} */
  const square = { high: 1, low: 1, period: 1, duty: 0 };
  optionsHeld('square', square, { high: 1, low: 0, period: 1, duty: 0.5 }, (o) => kit.square(o));
  /** @type {OptionsPlan<Kit['triangle'], 0>} */
  const triangle = { from: 1, to: 1, period: 1 };
  optionsHeld('triangle', triangle, { from: 0, to: 1, period: 1 }, (o) => kit.triangle(o));
  /** @type {OptionsPlan<Kit['ramp'], 0>} */
  const ramp = { from: 1, to: 1, duration: 1, start: 0 };
  optionsHeld('ramp', ramp, { from: 0, to: 1, duration: 1, start: 0 }, (o) => kit.ramp(o));
  /** @type {OptionsPlan<Kit['tabulate'], 1>} */
  const tabulate = { x0: 1, x1: 1, n: 0 };
  optionsHeld('tabulate', tabulate, { x0: 0, x1: 1, n: 5 }, (o) => kit.tabulate((x) => x, o));
  /** @type {OptionsPlan<Kit['aqueous'], 1>} */
  const aqueous = { epsr: 0, material: 0, T: 0, D: 0 };
  optionsHeld('aqueous', aqueous, { epsr: 0, material: 'w', T: 298.15, D: { 'K+': 1e-9 } }, (o) => kit.aqueous(['K+', 'Cl-'], o));
  /** @type {OptionsPlan<Kit['metal'], 1>} */
  const metal = { material: 0 };
  optionsHeld('metal', metal, { material: 'Pt2' }, (o) => kit.metal('Pt', o));
  // (two overloads, area left out (a face's) or given (a port's): the last one's keys, area optional across both)
  /** @type {Omit<OptionsPlan<Kit['hodgkinHuxley'], 0>, 'area'> & { area: 0 }} */
  const hh = { T: 1, g: 0, leak: 0, names: 0, area: 0 };
  optionsHeld('hodgkinHuxley', hh, { T: 279.45, g: { Na: 1200 }, leak: 'Cl-', names: { Na: 'Na+' }, area: 1e6 }, (o) => kit.hodgkinHuxley(o));
  /** @type {KeyPlan<NonNullable<Parameters<Kit['hodgkinHuxley']>[0]['g']>>} */
  const hhG = { Na: 0, K: 0, leak: 0 };
  optionsHeld('hodgkinHuxley g', hhG, { Na: 1200, K: 360, leak: 3 }, (g) => kit.hodgkinHuxley({ T: 279.45, g }));
  /** @type {KeyPlan<NonNullable<Parameters<Kit['hodgkinHuxley']>[0]['names']>>} */
  const hhNames = { Na: 0, K: 0 };
  optionsHeld('hodgkinHuxley names', hhNames, { Na: 'Na+', K: 'K+' }, (names) => kit.hodgkinHuxley({ T: 279.45, names }));
  /** @type {OptionsPlan<Kit['level'], 2>} */
  const level = { standard: 0 };
  optionsHeld('level', level, { standard: true }, (o) => kit.level(eq, kit.half('h+ + e- = 0'), o));
  /** @type {OptionsPlan<Kit['trap'], 1>} */
  const trap = { density: 1, tauN: 1, tauP: 1, n1: 0, charge: 0, name: 0, material: 0, T: 0 };
  optionsHeld('trap', trap, { density: 1e-3, tauN: 1e-6, tauP: 1e-6, charge: 'acceptor', name: 'X', material: 'Si', T: 300 }, (o) => kit.trap(si, o));
  const t = kit.trap(si, { density: 1e-3, tauN: 1e-6, tauP: 1e-6 });
  /** @type {OptionsPlan<Kit['trapC0'], 1>} */
  const trapC0 = { donors: 0, acceptors: 0 };
  optionsHeld('trapC0', trapC0, { donors: 1 }, (o) => kit.trapC0(t, o));
  /** @type {OptionsPlan<Kit['particles'], 1>} */
  const particles = { species: 0, dots: 0, weight: 0, cap: 0, cells: 0, random: 0 };
  optionsHeld('particles', particles, { species: ['e-'], dots: 10, cap: 100, cells: 10, random: () => 0.5 }, (o) => kit.particles(eq, o));
  const swarm = kit.particles(eq, { dots: 10, cells: 10, random: () => 0.5 });
  /** @type {OptionsPlan<import('driftlet/kit').Swarm['update'], 1>} */
  const update = { resample: 0 };
  optionsHeld('particles update', update, { resample: true }, (o) => swarm.update(eq, o));
  /** @type {OptionsPlan<Kit['check'], 1>} */
  const check = { refine: 0, tol: 0, order: 0, stability: 0 };
  optionsHeld('check', check, null, (o) => kit.check(eq, o));
  /** @type {OptionsPlan<Kit['traces'], 1>} */
  const traces = { species: 0, standard: 0, phi: 0, energy: 0, levels: 0, labels: 0, shifts: 0, definition: 0 };
  optionsHeld('traces', traces, { species: ['e-'], standard: true, phi: true, energy: true }, (o) => kit.traces(eq, o));
  /** @type {OptionsPlan<Kit['live'], 1>} */
  const live = { worker: 0, onresult: 0, budgetMs: 0, promise: 0 };
  optionsHeld('live', live, null, (o) => kit.live(diodeDef, o).close());
  /** @type {OptionsPlan<Kit['perovskiteCell'], 0>} */
  const pv = { V: 0, light: 0, bulkSRH: 0 };
  optionsHeld('perovskiteCell', pv, { V: 1, light: 1, bulkSRH: true }, (o) => kit.perovskiteCell(o));
  /** @type {OptionsPlan<Kit['siliconSunlight'], 0>} */
  const sunlight = { material: 0, suns: 0 };
  optionsHeld('siliconSunlight', sunlight, { material: 'cell', suns: 0.5 }, (o) => kit.siliconSunlight(o));
  const loop = { t: [0, 1, 2, 3, 4], terminals: { right: { V: [1.2, 0.6, 0, 0.6, 1.2], current: [10, -200, -220, -190, 10] } } };
  /** @type {OptionsPlan<Kit['hysteresis'], 1>} */
  const hyst = { turn: 0, terminal: 0 };
  optionsHeld('hysteresis', hyst, { turn: 2, terminal: 'right' }, (o) => kit.hysteresis(loop, o));
  /** @type {OptionsPlan<Kit['henderson'], 3>} */
  const henderson = { T: 0 };
  optionsHeld('henderson', henderson, { T: 298.15 }, (o) => kit.henderson(salt, dilute, kit.IONS, o));
  /** @type {OptionsPlan<Kit['planck'], 3>} */
  const planck = { T: 0, steps: 0 };
  optionsHeld('planck', planck, { T: 298.15, steps: 100 }, (o) => kit.planck(salt, dilute, kit.IONS, o));
  /** @type {OptionsPlan<Plot['themeColor'], 2>} */
  const theme = { dark: 0 };
  optionsHeld('themeColor', theme, { dark: true }, (o) => plot.themeColor('cation', 0, o));
  /** @type {OptionsPlan<Plot['levelChart'], 1>} */
  const chart = { width: 0, height: 0, ylabel: 0, range: 0, xlim: 0, title: 0, ytick: 0 };
  optionsHeld('levelChart', chart, { width: 300, height: 200, title: 'x' }, (o) => plot.levelChart(kit.traces(eq), o));
  /** @type {OptionsPlan<Plot['lineChart'], 1>} */
  const line = { xlabel: 0, ylabel: 0, xlim: 0, ylim: 0, xlog: 0, ylog: 0, points: 0, bands: 0, lines: 0, title: 0, width: 0, height: 0, xtick: 0, ytick: 0 };
  const sweep = [eq, dev.solve({ from: eq, V: { right: 0.2 } })];
  optionsHeld('lineChart', line, { xlabel: 'V', ylabel: 'I', width: 300, ylog: true, title: 'x' }, (o) => plot.lineChart(plot.terminalCurve(sweep, 'right'), o));
  /** @type {OptionsPlan<Plot['terminalCurve'], 2>} */
  const curve = { x: 0, y: 0, out: 0, current: 0, time: 0, voltage: 0, label: 0, definition: 0 };
  optionsHeld('terminalCurve', curve, { out: true, current: 'mA/cm²', voltage: 'mV', label: 'iv' }, (o) => plot.terminalCurve(sweep, 'right', o));
  /** @type {OptionsPlan<Plot['bandDiagram'], 1>} */
  const band = { ...chart, ...traces };
  optionsHeld('bandDiagram', band, { width: 300, energy: true }, (o) => plot.bandDiagram(eq, o));

  // the verbs (a refused option names the verb's list; a planned one is refused by name)
  /** @type {KeyPlan<import('driftlet').SolveOptions>} */
  const solve = { from: 0, V: 0, I: 0, R: 0, light: 0, newtonOnly: 0, budgetMs: 0, numerics: 0 };
  optionsHeld('solve', solve, { from: eq, V: { right: 0.1 } }, (o) => dev.solve(o));
  /** @type {KeyPlan<import('driftlet').AdvanceOptions>} */
  const advance = { from: 0, by: 0, to: 0, V: 0, I: 0, R: 0, light: 0, until: 0, record: 0, rtol: 0, maxStep: 0, method: 0, step: 0, budgetMs: 0, promise: 0, numerics: 0 };
  optionsHeld('advance', advance, null, (o) => dev.advance(o));
  /** @type {KeyPlan<import('driftlet').ImpedanceOptions>} */
  const impedance = { from: 1, terminal: 0, f: 0, omega: 0, rates: 0, profiles: 0, numerics: 0 };
  optionsHeld('impedance', impedance, null, (o) => dev.impedance(o));
  /** @type {KeyPlan<import('driftlet').StabilityOptions>} */
  const stability = { from: 1, modes: 0, shifts: 0, contour: 0, numerics: 0 };
  optionsHeld('stability', stability, null, (o) => dev.stability(o));
  /** @type {KeyPlan<import('driftlet').BranchOptions>} */
  const branch = { from: 1, terminal: 0, to: 1, stability: 0, budgetMs: 0, numerics: 0 };
  optionsHeld('branch', branch, null, (o) => dev.branch(o));
  /** @type {KeyPlan<Parameters<import('driftlet').CompiledDevice['regrid']>[0]>} */
  const regrid = { hmin: 0, hmax: 0, ratio: 0, minCells: 0, hLeft: 0, hRight: 0, regions: 0 };
  optionsHeld('regrid', regrid, { hmin: units.nm(2), regions: { n: { hmax: units.nm(40) } } }, (o) => dev.regrid(o));
}

// --- every variant a definition's type advertises, compiled: a union's members by tag (a string's
// literal, an object's type, else 'number', 'string', 'object' or 'array'), each probe written with
// only the keys its variant requires (tsc: an optional key in a probe fails the compile, a tag left
// out or extra fails it too), so a variant the type offers and compile refuses fails the run, and so
// does one that needs a key its type calls optional. Then each key a probe's variant requires, left
// out, must be refused: a key the type requires and the code doesn't need fails too.

/**
 * @template T
 * @typedef {T extends string ? (string extends T ? 'string' : T) : T extends number ? 'number' : T extends boolean ? 'boolean'
 *   : T extends { type: infer K extends string } ? `type:${K}` : T extends readonly unknown[] ? 'array' : T extends object ? 'object' : never} Tag
 */
/** @template T @typedef {T extends readonly unknown[] ? T : T extends object ? { [K in keyof T as {} extends Pick<T, K> ? never : K]: T[K] } : T} Minimal */
/** @template T @template K @typedef {T extends unknown ? (K extends Tag<T> ? Minimal<T> : never) : never} ByTag */
/** @template T @typedef {{ [K in Tag<NonNullable<T>>]: ByTag<NonNullable<T>, K> }} Probes */

/**
 * Each probe placed and run (it must work), then each of its required keys (but type) left out (it must not).
 * @param {string} at
 * @param {Record<string, unknown>} probes
 * @param {(value: any, tag: string) => () => unknown} place
 * @param {string[]} [records] tags whose object is a record by name (its keys the user's own, none required)
 * @param {Record<string, string[]>} [optional] by tag, keys a probe writes that its type marks optional (left in place)
 */
function variantsHeld(at, probes, place, records = [], optional = {}) {
  for (const [tag, value] of Object.entries(probes)) {
    try { place(value, tag)(); } catch (error) {
      need(false, `${at} ${tag}: its type offers ${JSON.stringify(value)}, and the code refuses it: ${error instanceof Error ? error.message : error}`);
    }
    if (value === null || typeof value !== 'object' || Array.isArray(value) || records.includes(tag)) continue;
    for (const k of Object.keys(value)) {
      if (k === 'type' || optional[tag]?.includes(k)) continue;
      const { [k]: _, ...without } = /** @type {Record<string, unknown>} */ (value);
      let refused = false;
      try { place(without, tag)(); } catch { refused = true; }
      need(refused, `${at} ${tag}: its type requires '${k}', and the code takes ${JSON.stringify(without)} without it`);
    }
  }
}

/**
 * @param {{ driftlet: Driftlet, kit: Kit }} lib
 */
export function variants({ driftlet, kit }) {
  const { compile, GAS_CONSTANT, FARADAY } = driftlet;
  const { semiconductor, ohmic, bath, units } = kit;
  const si = semiconductor('Si', { T: 300 }), ge = semiconductor('Ge', { T: 300 });
  /** @param {Partial<Definition>} [over] @returns {Definition} */
  const diode = (over) => ({
    T: 300, library: [si],
    regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: 1e-6, acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
    grid: { hmin: units.nm(2), hmax: units.nm(50) },
    ...over,
  });
  /** @param {import('driftlet').InterfaceDef} face @returns {Definition} */
  const hetero = (face) => ({ ...diode(), library: [si, ge], regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1e-2 }, { name: 'p', material: 'Ge', length: 1e-6, acceptors: 1e-2 }], interfaces: { 'n|p': face } });
  const T = 298.15, VT = (GAS_CONSTANT * T) / FARADAY;
  const water = kit.aqueous(['K+', 'Cl-'], { epsr: 0 });
  /** @param {Partial<Definition>} [over] @returns {Definition} */
  const salt = (over) => ({
    T, library: [water], regions: [{ name: 'out', material: 'water', length: 1e-6 }, { name: 'in', material: 'water', length: 1e-6 }],
    contacts: { left: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }), right: bath({ 'K+': 10, 'Cl-': 10 }, { reference: 'Cl-', I: 0 }) },
    grid: { hmin: 20e-9, hmax: 0.2e-6 }, ...over,
  });
  /** @param {import('driftlet').InterfaceDef} face */
  const membrane = (face) => salt({ interfaces: { 'out|in': { capacitance: { C: units.uFperCm2(1) }, diffuse: { epsr: 78.3 }, ...face } } });
  const run = (/** @type {Definition} */ d) => () => compile(d);
  const left = (/** @type {import('driftlet').ContactDef} */ c) => diode({ contacts: { left: c, right: ohmic({ V: 0 }) } });

  /** @type {Probes<import('driftlet').ContactDef['phi']>} */
  const contactPhi = { bulk: 'bulk', uncharged: 'uncharged', 'type:pinned': { type: 'pinned', zeroCharge: 0 } };
  variantsHeld('ContactDef.phi', contactPhi, (phi) => run(left({ ...ohmic({ V: 0 }), phi })));

  /** @type {Probes<import('driftlet').InterfaceDef['phi']>} */
  const facePhi = { pinned: 'pinned', uncharged: 'uncharged' };
  variantsHeld('InterfaceDef.phi', facePhi, (phi) => run(hetero(phi === 'pinned' ? { phi, dipole: 0.1 } : { phi })));

  /** @type {Probes<import('driftlet').ContactLink>} */
  const contactLink = {
    equilibrium: 'equilibrium', blocked: 'blocked', 'type:blocked': { type: 'blocked' }, 'type:equilibrium': { type: 'equilibrium' },
    'type:conductance': { type: 'conductance', G: 1e3 }, 'type:exchange': { type: 'exchange', k: 1e-3, mu: 0 }, 'type:velocity': { type: 'velocity', v: 1e3 },
  };
  // (on the terminal e-, which alone needs no offset, each but 'blocked' (on h+, as a terminal is a
  // species its contact connects), beside a pinned φ where a rate passes a charge; an exchange is a
  // neutral species', on a device of one)
  /** @param {any} link @returns {Definition} */
  const neutral = (link) => ({
    T, species: [{ name: 'N', z: 0, cRef: 1000 }], materials: { w: { epsr: 0, species: { N: { D: 2e-9, mu0: 0 } } } },
    regions: [{ name: 'w', material: 'w', length: 2e-6 }], grid: { hmin: 20e-9, hmax: 0.2e-6 },
    contacts: { left: { species: { N: link } }, right: { species: { N: { type: 'equilibrium', mu: 0 } } } },
  });
  variantsHeld('ContactLink', contactLink, (link, tag) => {
    if (tag === 'type:exchange') return run(neutral(link));
    if (tag.endsWith('equilibrium')) return run(left({ ...ohmic({ V: 0 }), species: { 'e-': link, 'h+': { type: 'equilibrium', offset: 0 } } }));
    if (tag.endsWith('blocked')) return run(left({ ...ohmic({ V: 0 }), phi: { type: 'pinned', zeroCharge: 0 }, species: { 'e-': 'equilibrium', 'h+': link } }));
    return run(left({ V: 0, terminal: 'e-', phi: { type: 'pinned', zeroCharge: 0 }, species: { 'e-': link, 'h+': 'blocked' } }));
  });

  /** @type {Probes<import('driftlet').FaceLink>} */
  const faceLink = {
    equilibrium: 'equilibrium', blocked: 'blocked', 'type:equilibrium': { type: 'equilibrium' }, 'type:blocked': { type: 'blocked' },
    'type:conductance': { type: 'conductance', G: 10 }, 'type:permeability': { type: 'permeability', P: 1e-8 },
  };
  variantsHeld('FaceLink', faceLink, (link) => run(membrane({ species: { 'K+': link, 'Cl-': 'blocked' } })));

  /** @type {Probes<NonNullable<import('driftlet').PortDef['species']>[string]>} */
  const portLink = {
    equilibrium: 'equilibrium', blocked: 'blocked', 'type:blocked': { type: 'blocked' }, 'type:equilibrium': { type: 'equilibrium' },
    'type:conductance': { type: 'conductance', G: 1e3 }, 'type:exchange': { type: 'exchange', k: 1e-3 },
  };
  // (a window short of the contacts; a blocked link beside one that passes; an exchange a neutral's)
  variantsHeld('PortDef.species', portLink, (link, tag) => run(tag === 'type:exchange'
    // (a port's exchange takes its outside μ from its bath where it has one)
    ? { ...neutral({ type: 'equilibrium', mu: 0 }), ports: { probe: { region: 'w', window: [0.5e-6, 1.5e-6], species: { N: link }, bath: { c: { N: 1 }, reference: 'phi' } } } }
    : salt({ ports: { probe: { region: 'in', window: [1.2e-6, 1.8e-6], V: 0, terminal: 'K+', species: { 'K+': link, 'Cl-': { type: 'conductance', G: 1e3, offset: 0 } } } } })));

  const hh = kit.hodgkinHuxley({ T });
  /** @type {Probes<import('driftlet').GateRate>} */
  const gateRate = {
    'type:exp': { type: 'exp', rate: 100, midpoint: -0.065, scale: -0.02 }, 'type:sigmoid': { type: 'sigmoid', rate: 100, midpoint: -0.035, scale: 0.01 },
    'type:expLinear': { type: 'expLinear', rate: 100, midpoint: -0.055, scale: 0.01 },
  };
  variantsHeld('GateRate', gateRate, (rate) => run(membrane({ gates: { n: { alpha: rate, beta: hh.gates.n.beta } }, gating: { inside: 'in', voltage: 'membrane' }, species: { 'K+': { type: 'conductance', G: 10, gates: { n: 4 } }, 'Cl-': 'blocked' } })));

  /** @type {Probes<NonNullable<import('driftlet').InterfaceDef['gating']>['voltage']>} */
  const voltage = { membrane: 'membrane', 'bath-to-bath': 'bath-to-bath' };
  variantsHeld('InterfaceDef.gating.voltage', voltage, (v) => run(membrane({ gates: { n: hh.gates.n }, gating: { inside: 'in', voltage: v }, species: { 'K+': { type: 'conductance', G: 10, gates: { n: 4 } }, 'Cl-': 'blocked' } })));

  /** @type {Probes<Definition['geometry']>} */
  const geometry = {
    planar: 'planar', spherical: 'spherical', cylindrical: 'cylindrical',
    'type:planar': { type: 'planar' }, 'type:spherical': { type: 'spherical' }, 'type:cylindrical': { type: 'cylindrical' },
    object: { area: { x: [0, 2e-6], values: [1, 2] } },
  };
  // (a centre or an axis at x = 0 where no r0 is given: nothing passes there, so no left contact)
  variantsHeld('Definition.geometry', geometry, (g) => run(diode({ geometry: g, contacts: { right: ohmic({ V: 0 }) } })));

  /** @type {Probes<Definition['interfaces']>} */
  const interfaces = { object: { 'n|p': {} }, array: [{}] };
  variantsHeld('Definition.interfaces', interfaces, (faces) => run(diode({ interfaces: faces })), ['object']);

  /** @type {Probes<import('driftlet').RegionDef['donors']>} */
  const donors = { number: 1e-2, object: { x: [0, 1e-6], values: [1e-2, 2e-2] } };
  variantsHeld('RegionDef.donors', donors, (d) => run(diode({ regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: d }] })));

  /** @type {Probes<import('driftlet').StatisticsDef>} */
  const statistics = {
    'type:ideal': { type: 'ideal', species: ['K+'] }, 'type:fermi-dirac': { type: 'fermi-dirac', species: ['e-'] },
    'type:lattice': { type: 'lattice', species: ['K+', 'Cl-'], cMax: 5e4 }, 'type:redlich-kister': { type: 'redlich-kister', species: ['K+'], cMax: 5e4, A: [1e3] },
    'type:debye-huckel': { type: 'debye-huckel', species: ['K+', 'Cl-'] },
  };
  variantsHeld('StatisticsDef', statistics, (st) => {
    if (st.species?.includes('e-')) {
      const piece = semiconductor('Si', { T: 300 }), mat = /** @type {any} */ (piece.materials.Si);
      return run(diode({ library: [{ ...piece, materials: { Si: { ...mat, statistics: [st] } } }] }));
    }
    // (Debye–Hückel reads the solvent's ε: a water of ε 78.3, so its own epsr may be left out)
    const w = kit.aqueous(['K+', 'Cl-'], { epsr: st.type === 'debye-huckel' ? 78.3 : 0 }), mat = /** @type {any} */ (w.materials.water);
    return run(salt({ library: [{ ...w, materials: { water: { ...mat, statistics: [st] } } }] }));
  });

  const pt = kit.metal('Pt'), couple = 'Fe3+ + e- = Fe2+', fe = kit.aqueous(['K+', 'Cl-', 'Fe3+', 'Fe2+'], { epsr: 0 });
  /** @param {import('driftlet').InterfaceDef} face @returns {Definition} */
  const electrode = (face) => ({
    T, library: [fe, pt], regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
    interfaces: { 'Pt|water': { reactions: [{ equation: couple, k0: 10 }], ...face } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 105, 'Fe3+': 1, 'Fe2+': 1 }, { reference: 'Cl-', V: 0 }) }, grid: { hmin: 20e-9, hmax: 5e-6 },
  });
  /** @type {Probes<import('driftlet').ZeroCharge>} */
  const zeroCharge = { number: 0, object: { E: 0, vs: { equation: couple, at: { 'Fe3+': 1, 'Fe2+': 1 } } } };
  variantsHeld('ZeroCharge', zeroCharge, (zc) => run(electrode({ capacitance: { C: 0.2, zeroCharge: zc }, diffuse: { epsr: 78.3 } })));

  /** @type {Probes<import('driftlet').BathDef['reference']>} */
  const reference = { string: 'Cl-', object: { ion: kit.AgAgCl.ion, offset: kit.AgAgCl.offset } };
  variantsHeld('BathDef.reference', reference, (ref) => run(salt({ contacts: { left: bath({ 'K+': 100, 'Cl-': 100 }, { reference: ref, V: 0 }), right: bath({ 'K+': 10, 'Cl-': 10 }, { reference: ref, I: 0 }) } })));

  /** @type {Probes<NonNullable<import('driftlet').LightDef['alpha']>>} */
  const alpha = { number: 1e5, object: { Si: 1e5 } };
  variantsHeld('LightDef.alpha', alpha, (a) => run(diode({ light: { sun: typeof a === 'number' ? { material: 'Si', flux: 1e-3, alpha: a } : { flux: 1e-3, alpha: a } } })), ['object']);
  /** @type {Probes<import('driftlet').LightDef['toward']>} */
  const toward = { '+x': '+x', '-x': '-x' };
  variantsHeld('LightDef.toward', toward, (to) => run(diode({ light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e5, toward: to } } })));
  /** @type {Probes<import('driftlet').LightDef['makes']>} */
  const makes = { string: 'e- + h+', object: { 'e-': 1, 'h+': 1 } };
  variantsHeld('LightDef.makes', makes, (m) => run(diode({ light: { sun: { material: 'Si', flux: 1e-3, alpha: 1e5, makes: m } } })), ['object']);

  // the kit's own unions
  /** @type {Probes<Parameters<Kit['semiconductor']>[0]>} */
  const semis = { Si: 'Si', Ge: 'Ge', GaAs: 'GaAs' };
  variantsHeld('semiconductor(name)', semis, (n) => () => semiconductor(n));
  /** @type {Probes<Parameters<Kit['trap']>[1]['charge']>} */
  const charge = { acceptor: 'acceptor', donor: 'donor' };
  variantsHeld('trap({ charge })', charge, (c) => {
    const t = kit.trap(si, { density: 1e-3, tauN: 1e-6, tauP: 1e-6, charge: c });
    // (a trap's states are charged and stay put: the contacts' plates at the neutral alignment)
    const plate = ohmic({ V: 0, phi: { type: 'pinned', zeroCharge: 'neutral' } });
    return run(diode({ library: [t.library], bulkReactions: t.bulkReactions, regions: [{ name: 'n', material: 'Si', length: 1e-6, donors: 1e-2, c0: kit.trapC0(t, { donors: 1e-2 }) }], contacts: { left: plate, right: plate } }));
  });
  const solvedDiode = compile(diode({ bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }] })).solve();
  /** @type {Probes<NonNullable<Parameters<Kit['particles']>[1]>['weight']>} */
  const weight = { number: 1e-9, object: { 'e-': 1e-9 } };
  variantsHeld('particles({ weight })', weight, (w) => () => kit.particles(solvedDiode, { weight: w, cells: 10, random: () => 0.5 }), ['object']);
  /** @type {Probes<NonNullable<Parameters<Kit['traces']>[1]>['phi']>} */
  const tracePhi = { boolean: true, array: ['n'] };
  variantsHeld('traces({ phi })', tracePhi, (ph) => () => kit.traces(solvedDiode, { phi: ph }));
  const feRest = compile(electrode({ capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 } })).solve({ V: { left: 0.3 } });
  need(feRest.ok, feRest.reason ?? '');
  /** @type {Probes<NonNullable<Parameters<Kit['polarization']>[3]>['surface']>} */
  const surface = { held: 'held', equilibrium: 'equilibrium' };
  variantsHeld('polarization({ surface })', surface, (sf) => () => kit.polarization(feRest, { interface: 'Pt|water' }, [0.3], { surface: sf }));

  // the calls' own unions, on a solved diode
  const dev = compile(diode({ bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }] })), eq = dev.solve();
  need(eq.ok, eq.reason ?? '');
  /** @param {(r: any) => boolean} ok */
  const call = (ok) => (/** @type {() => unknown} */ f) => () => { const r = f(); need(ok(r), JSON.stringify(/** @type {any} */ (r)?.reason)); };
  const okr = call((r) => r.ok);
  /** @type {Probes<import('driftlet').AdvanceOptions['method']>} */
  const method = { bdf2: 'bdf2', be: 'be' };
  variantsHeld('AdvanceOptions.method', method, (m) => okr(() => dev.advance({ from: eq, by: 1e-10, method: m })));
  /** @type {Probes<import('driftlet').ImpedanceOptions['f']>} */
  const f = { number: 1e3, object: [1e3, 1e4] };
  variantsHeld('ImpedanceOptions.f', f, (fs) => okr(() => dev.impedance({ from: eq, f: fs })));
  /** @type {Probes<import('driftlet').StabilityOptions['contour']>} */
  const contour = { boolean: true };
  variantsHeld('StabilityOptions.contour', contour, (c) => okr(() => dev.stability({ from: eq, contour: c })));

  // a probe has no type tag: by what it reads, a species' quantity written where it isn't the default
  // (and left in place: optional), each key its type requires left out and refused all the same
  /** @template P @typedef {P extends { flux: string } ? 'flux' : P extends { gate: string } ? 'gate' : P extends { quantity?: infer Q } ? Exclude<Q, undefined> & string : never} ProbeTag */
  /** @typedef {import('driftlet').Probe} Probe */
  /** @type {{ [K in ProbeTag<Probe>]: K extends 'flux' ? Minimal<Extract<Probe, { flux: string }>> : K extends 'gate' ? Minimal<Extract<Probe, { gate: string }>> : K extends 'phi' ? Minimal<Extract<Probe, { quantity: 'phi' }>> : K extends 'c' ? Minimal<Extract<Probe, { species: string }>> : Minimal<Extract<Probe, { species: string }>> & { quantity: K } }} */
  const probes = { c: { x: 5e-7, species: 'e-' }, mu: { x: 5e-7, species: 'e-', quantity: 'mu' }, V: { x: 5e-7, species: 'e-', quantity: 'V' }, phi: { x: 5e-7, quantity: 'phi' }, flux: { interface: 'n|p', flux: 'e-' }, gate: { interface: 'out|in', gate: 'n' } };
  const axon = compile(membrane({ gates: { n: hh.gates.n }, gating: { ...hh.gating, inside: 'in' }, species: { 'K+': { type: 'conductance', G: 10, gates: { n: 4 } }, 'Cl-': 'blocked' } })), rest = axon.solve();
  need(rest.ok, rest.reason ?? '');
  variantsHeld('Probe', probes, (p, tag) => okr(() => (tag === 'gate' ? axon.advance({ from: rest, by: 1e-6, record: { every: 5e-7, probes: [p] } }) : dev.advance({ from: eq, by: 1e-10, record: { every: 5e-11, probes: [p] } }))), [], { mu: ['quantity'], V: ['quantity'] });

  // Records nested in a definition, not unions, so the probes above never reached them (Neon's API
  // lock (d), 7 Dec: inserted, an inner plane's adsorbates and maxwellStefan declared optional what
  // compile requires, or offered what it refuses). Each written as Minimal<its type>, only the keys
  // it requires, so a key the type marks optional is an excess-key error here; then each compiles
  // and each key is needed. What the type no longer offers is refused at run time too.
  /** @typedef {Extract<import('driftlet').MaterialDef, { conductor: unknown }>} ConductorDef */
  /** @typedef {Extract<import('driftlet').MaterialDef, { epsr: number }>} MediumDef */
  /** @typedef {NonNullable<ConductorDef['inserted']>[string]} InsertedDef */
  /** @typedef {NonNullable<MediumDef['maxwellStefan']>} StefanDef */
  /** @typedef {NonNullable<import('driftlet').InterfaceDef['inner']>[string]} InnerDef */
  /** @typedef {InnerDef['adsorbates'][string]} AdsorbateDef */
  const refusedHere = (/** @type {() => unknown} */ f) => { try { f(); return false; } catch { return true; } };
  const R = 5e-6, skin = 1e-8, cMax = 5e4;
  /** @param {InsertedDef} li @returns {Definition} */
  const host = (li) => ({
    T, species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
    materials: { host: { conductor: { species: 'e-', conductivity: 100 }, inserted: { Li: li } } },
    regions: [{ name: 'particle', material: 'host', length: R, c0: { Li: 0.1 * cMax } }],
    contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, I: 0 } },
    ports: { electrolyte: { region: 'particle', window: [R - skin, R], terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0: 1 }] } },
    grid: { hmin: R / 400, hmax: R / 40 },
  });
  /** @type {{ host: Minimal<InsertedDef> }} */
  const inserted = { host: { D: 1e-14, mu0: -4 * FARADAY, cMax } };
  variantsHeld('MaterialDef.inserted', inserted, (li) => run(host(/** @type {InsertedDef} */ (li))));
  // (Minimal of a type whose keys are all optional is {}, which takes any keys: so each required key is
  // also held by a declaration without it, which must fail to type)
  // @ts-expect-error: D is required
  /** @type {InsertedDef} */ const noD = { mu0: 0, cMax }; void noD;
  // @ts-expect-error: mu0 is required
  /** @type {InsertedDef} */ const noMu0 = { D: 1e-14, cMax }; void noMu0;
  // @ts-expect-error: cMax is required
  /** @type {InsertedDef} */ const noCMax = { D: 1e-14, mu0: 0 }; void noCMax;
  /** @param {InnerDef} inner @returns {Definition} */
  const ptCell = (inner) => ({
    T, library: [kit.aqueous(['K+', 'Cl-'], { epsr: 0 }), kit.metal('Pt')],
    regions: [{ name: 'Pt', material: 'Pt', length: 1e-6 }, { name: 'water', material: 'water', length: 50e-6 }],
    interfaces: { 'Pt|water': { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, inner: { water: inner } } },
    contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath({ 'K+': 100, 'Cl-': 100 }, { reference: 'Cl-', V: 0 }) },
    grid: { hmin: 2e-8, hmax: 5e-6 },
  });
  /** @type {{ adsorbate: Minimal<AdsorbateDef> }} */
  const adsorbate = { adsorbate: { mu0: -6000, sites: 1e-6, k: 1e-3 } };
  variantsHeld('InterfaceDef.inner.adsorbates', adsorbate, (a) => run(ptCell({ C: 0.8, adsorbates: { 'Cl-': /** @type {AdsorbateDef} */ (a) } })), ['adsorbate']);
  for (const k of /** @type {const} */ (['mu0', 'sites', 'k'])) {
    const { [k]: _, ...without } = adsorbate.adsorbate;
    need((() => { try { run(ptCell({ C: 0.8, adsorbates: { 'Cl-': /** @type {AdsorbateDef} */ (without) } }))(); return false; } catch { return true; } })(), `an adsorbate's type requires '${k}', and the code takes it without`);
  }
  /** @type {{ plane: Minimal<InnerDef> }} */
  const inner = { plane: { C: 0.8, adsorbates: { 'Cl-': adsorbate.adsorbate } } };
  variantsHeld('InterfaceDef.inner', inner, (i) => run(ptCell(/** @type {InnerDef} */ (i))), ['plane']);
  need(refusedHere(run(ptCell(/** @type {InnerDef} */ (/** @type {unknown} */ ({ C: 0.8 }))))), 'an inner plane with no adsorbates is refused');
  /** @param {StefanDef} ms @returns {Definition} */
  const gas = (ms) => ({ T: 300, library: [{ species: [{ name: 'A', z: 0, cRef: 1 }, { name: 'B', z: 0, cRef: 1 }], materials: { gas: { epsr: 0, species: { A: { mu0: 0 }, B: { mu0: 0 } }, maxwellStefan: ms } } }],
    regions: [{ name: 'g', material: 'gas', length: 1e-3, c0: { A: 20, B: 20 } }] });
  /** @type {{ gas: Minimal<StefanDef> }} */
  const stefan = { gas: { closure: { total: 40 }, D: { 'A|B': 2e-5 } } };
  variantsHeld('MaterialDef.maxwellStefan', stefan, (ms) => run(gas(/** @type {StefanDef} */ (ms))), ['gas']);
  run(gas({ ...stefan.gas, frame: 'volume' }))();
  // @ts-expect-error: the mass frame is planned, and refused by name
  need(refusedHere(run(gas({ ...stefan.gas, frame: 'mass' }))), "maxwellStefan's mass frame is refused");
  // @ts-expect-error: molar masses are the mass frame's, planned
  need(refusedHere(run(gas({ ...stefan.gas, M: { A: 0.028, B: 0.032 } }))), "maxwellStefan's M is refused");
  // @ts-expect-error: the solvent's frame is gone (a liquid's closure names its solvent)
  need(refusedHere(run(gas({ ...stefan.gas, solvent: 'A' }))), "maxwellStefan's solvent is refused");
  void VT;
}

// --- driftlet/worker: a WorkerDevice read and called as compile(def)'s device is, in a Worker the
// caller gives (test/types.test.js: a Node worker_threads Worker serving src/worker-thread.js)

/**
 * @param {{ worker: Worker, kit: Kit }} lib
 * @param {() => any} makeWorker
 */
export async function workerUsage({ worker, kit }, makeWorker) {
  const { semiconductor, ohmic, units } = kit;
  /** @type {Definition} */
  const def = {
    T: 300, library: [semiconductor('Si')],
    regions: [{ name: 'n', material: 'Si', length: units.um(1), donors: units.perCm3(1e17) }, { name: 'p', material: 'Si', length: units.um(1), acceptors: units.perCm3(1e16) }],
    contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) }, bulkReactions: [{ equation: 'e- + h+ = 0', kf: { Si: 1e8 } }],
    grid: { hmin: units.nm(2), hmax: units.nm(50) },
  };
  const dev = await worker.compileInWorker(def, { worker: makeWorker });
  try {
    need(dev instanceof worker.WorkerDevice, 'compileInWorker resolves with a WorkerDevice');
    strs(dev.terminals, 'worker dev.terminals');
    f64(dev.x, 'worker dev.x');
    num(dev.definition.T, 'worker dev.definition.T');
    const eq = await dev.solve();
    solved(eq, 'worker solve');
    const on = await dev.solve({ from: eq, V: { right: 0.3 } });
    solved(on, 'worker solve from');
    const z = await dev.impedance({ from: on, f: [1e3] });
    need(z.ok, z.reason ?? '');
    f64(z.Z.re, 'worker impedance.Z.re');
    const run = await dev.advance({ from: on, by: 1e-10, record: { every: 5e-11 } });
    need(run.ok, run.reason ?? '');
    arr(run.trace.t, 'worker advance.trace.t');
    /** @type {Parameters<import('driftlet/worker').WorkerDevice['regrid']>[0]} */
    const grid = { hmin: units.nm(1), regions: { p: { hmax: units.nm(20) } } };
    const fine = await dev.regrid(grid);
    const moved = await fine.carry(on.state);
    need(moved.ok, moved.reason ?? '');
    readouts(moved, 'worker carry');
    // (release: this device freed in the Worker now, its calls after refused; the rest run on)
    const thick = await dev.edit({ 'regions/n/length': units.um(2) });
    solved(await thick.solve(), 'worker edited device');
    thick.release();
    let refused = null;
    try { await thick.solve(); } catch (error) { refused = error; }
    need(refused instanceof Error && refused.name === 'CallError' && /release/.test(refused.message), `a released device's call rejects with a CallError naming release: ${refused}`);
    solved(await dev.solve({ from: on }), 'its lineage after a release');
  } finally {
    dev.close();
  }
}
