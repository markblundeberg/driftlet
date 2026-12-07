// The kit's curated perovskite cell (1.x's src/devices.js, on 2.0): a whole definition from a published
// parameter set, IonMonger's own J–V scans of it to check a run against, and the figures of merit read
// from a run's trace.
//
// CONTRACT
//
// - perovskiteCell({ V = 1.2, light = 1, bulkSRH = true }) → a plain 2.0 definition of IonMonger's
//   default planar cell (parameters_template.m, IonMonger 2.0; Courtier, Cave, Walker, Richardson &
//   Foster, J. Comput. Electron. 18, 1435 (2019)), every parameter below in P as IonMonger states it:
//   regions 'TiO₂' (100 nm, donors d_E) | 'MAPbI₃' (400 nm, mobile iodide vacancies 'V+' over an equal
//   immobile background N₀) | 'spiro-OMeTAD' (200 nm, acceptors d_H), at 298 K, Boltzmann statistics,
//   levels on the vacuum scale (μ°_e = F·E_c, μ°_h = −F·E_v, each face's dipole 0). Faces pass their
//   majority carrier in equilibrium and recombine through interface SRH (IonMonger's R_l, which is
//   driftlet's face SRH with n₁ = (d_E/n₀)·n_i, p₁ = n_i at the TiO₂ face, n₁ = n_i at the spiro face,
//   p₁ from the state); the vacancies are confined to the perovskite. bulkSRH: midgap SRH in the
//   perovskite (τ_n 3 ns, τ_p 300 ns; IonMonger's deep-trap form is driftlet's srh at n₁ = p₁ = n_i);
//   false is IonMonger's tn = tp = 0. light: Beer–Lambert, 1.4e21 photons/(m²·s) × light entering
//   through the TiO₂ (transparent) at α = 1.3e7 /m, absorbed in the perovskite, each photon one e⁻–h⁺
//   pair; light 0 is the same device dark. Contacts: the TiO₂'s holds its electrons at 0 V, the
//   spiro's its holes at V (the definition's default drive, a number: a waveform or a held current is
//   a call's control, dev.advance({ from, to, V: { right: wave } }), dev.solve({ I: { right: 0 } })),
//   each phi 'bulk'. Unknown options and a bad value are refused (KitError).
// - PEROVSKITE_SCANS: IonMonger's scans of that cell (commit 1ae4f9e, GNU Octave), steady at 1.2 V
//   under light, then 1.2 → 0 → 1.2 V at rate (V/s): `full` (bulk SRH on), `noBulkSRH`. Per scan J0
//   (A/m², the current out at 0 V), each sweep's Pmax (W/m², the largest V·J among IonMonger's 201
//   output points a loop) and Voc (V, interpolated), and hi = (Pmax,rev − Pmax,fwd)/Pmax,rev. Frozen.
//   The scans themselves are test/fixtures/ionmonger (t, V, J in mA/cm²), which test/perovskite.test.js
//   reads these figures from with hysteresis().
// - hysteresis(trace, { turn?, terminal? }) (or hysteresis(trace, turn), 1.x's) → { rev: { Pmax, Voc }, fwd: { Pmax, Voc }, hi, turn }
//   from a 2.0 trace (advance's record, or the same shape gathered across calls: { t, terminals:
//   { name: { V, current } } }, one or two terminals). terminal: the one driven, by default the only
//   terminal whose V moves. The cell's voltage is its V less the other terminal's (where the trace has
//   one), its current out −current (2.0's current is into the device), so power out V·I is positive
//   where the cell generates, whichever end it is driven from; and where it is driven from its negative
//   terminal (V < 0 at the loop's largest V·I), V and the current out are both flipped, so the cell's
//   voltage is read from its positive terminal and V_oc comes out positive from either end. The trace
//   splits at the time turn (by default the time of the voltage's extreme farthest from its start) into
//   two sweeps, each holding the points on its side (the turn's in both), and each sweep is named by
//   its direction: rev where the voltage falls, fwd where it rises, whichever runs first. Per sweep,
//   the largest V·I among its points and Voc, where the current out first falls through zero as V
//   rises (linear between points; NaN if it never does). Refused, naming why: 1.x's { t, voltage, current }, a result (give r.trace),
//   a turn outside the trace, a sweep whose voltage turns back, two sweeps the same way, and a sweep
//   that delivers no power where a lit cell does (V·I ≤ 0 at every point, or the current out ≤ 0 at the
//   sweep's lowest voltage as read from the positive terminal, its short-circuit side: the cell dark,
//   or a gathered trace's current taken as the current out), where the index would be noise.
import { AVOGADRO, FARADAY, GAS_CONSTANT } from './constants.js';
import { need, isObj, num, options } from './kit-error.js';

const m3 = (x) => x / AVOGADRO, eV = (x) => x * FARADAY;

// IonMonger's default parameters (parameters_template.m, IonMonger 2.0), as it states them: levels in
// eV on the vacuum scale, densities per m³, D in m²/s, lifetimes in s, recombination velocities in m/s,
// widths in m, permittivities relative.
const P = Object.freeze({
  T: 298, b: 400e-9, eps: 24.1, alpha: 1.3e7, Ec: -3.7, Ev: -5.4, Dn: 1.7e-4, Dp: 1.7e-4, gc: 8.1e24, gv: 5.8e24,
  N0: 1.6e25, DIinf: 6.5e-8, EAI: 0.58, // the vacancies' D = DIinf·exp(−EAI/kT), 1.0e-17 m²/s at 298 K
  dE: 1e24, gcE: 5e25, EcE: -4.0, bE: 100e-9, epsE: 10, DE: 1e-5,
  dH: 1e24, gvH: 5e25, EvH: -5.1, bH: 200e-9, epsH: 3, DH: 1e-6,
  tn: 3e-9, tp: 3e-7, vnE: 1e5, vpE: 10, vnH: 0.1, vpH: 1e5, Fph: 1.4e21,
});

/**
 * IonMonger's default planar perovskite solar cell (Courtier et al. 2019), as a 2.0 definition:
 * TiO₂ (100 nm) | MAPbI₃ (400 nm, mobile iodide vacancies 'V+') | spiro-OMeTAD (200 nm), 298 K, lit
 * through the TiO₂. Species e⁻, h⁺, 'V+'. The TiO₂'s contact at 0 V, the spiro's at V (a number:
 * a waveform is a call's control). PEROVSKITE_SCANS holds IonMonger's own scans of it.
 * @param {{ V?: number, light?: number, bulkSRH?: boolean }} [opts] V 1.2 (V), light 1 (suns), bulkSRH true
 * @returns {import('./types.js').Definition}
 */
export function perovskiteCell(opts) {
  options('perovskiteCell', opts, ['V', 'light', 'bulkSRH']);
  const { V = 1.2, light = 1, bulkSRH = true } = opts ?? {};
  need(num(V), `perovskiteCell: V is the spiro contact's voltage (V), a number: ${isObj(V) && V.I !== undefined ? 'a held current is a call\'s control in 2.0, dev.solve({ I: { right: 0 } }) (open circuit)' : 'a waveform is a call\'s control in 2.0, dev.advance({ from, to, V: { right: wave } })'} (got ${shown(V)})`);
  need(num(light) && light >= 0, `perovskiteCell: light is the illumination in suns, ≥ 0 (0 is dark), got ${shown(light)}`);
  need(typeof bulkSRH === 'boolean', `perovskiteCell: bulkSRH is true (IonMonger's defaults) or false (its tn = tp = 0), got ${shown(bulkSRH)}`);
  const { T } = P, VT = (GAS_CONSTANT * T) / FARADAY;
  const ni = Math.sqrt(P.gc * P.gv) * Math.exp(-(P.Ec - P.Ev) / (2 * VT));
  // the perovskite's electron density at the TiO₂'s Fermi level (IonMonger's n₀; EfE = EcE + kT ln(dE/gcE))
  const n0 = P.gc * Math.exp((P.EcE + VT * Math.log(P.dE / P.gcE) - P.Ec) / VT);
  const DI = P.DIinf * Math.exp(-P.EAI / VT);
  return {
    T,
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }, { name: 'V+', z: 1 }], // V+: iodide vacancies
    materials: {
      // levels on the vacuum scale: μ° is the band edge's depth (minus it, for holes)
      'TiO₂': { epsr: P.epsE, species: { 'e-': { D: P.DE, mu0: eV(P.EcE), cRef: m3(P.gcE) } } },
      'MAPbI₃': {
        epsr: P.eps,
        species: {
          'e-': { D: P.Dn, mu0: eV(P.Ec), cRef: m3(P.gc) },
          'h+': { D: P.Dp, mu0: eV(-P.Ev), cRef: m3(P.gv) },
          'V+': { D: DI, mu0: 0, cRef: m3(P.N0) },
        },
      },
      'spiro-OMeTAD': { epsr: P.epsH, species: { 'h+': { D: P.DH, mu0: eV(-P.EvH), cRef: m3(P.gvH) } } },
    },
    regions: [
      { name: 'TiO₂', material: 'TiO₂', length: P.bE, fixedCharge: FARADAY * m3(P.dE) },
      { name: 'MAPbI₃', material: 'MAPbI₃', length: P.b, fixedCharge: -FARADAY * m3(P.N0), c0: { 'V+': m3(P.N0) } },
      { name: 'spiro-OMeTAD', material: 'spiro-OMeTAD', length: P.bH, fixedCharge: -FARADAY * m3(P.dH) },
    ],
    interfaces: {
      // recombination through interface states (SRH), saturating at one carrier's capture: holes reaching
      // the TiO₂ recombine at v_p however many electrons wait there
      'TiO₂|MAPbI₃': { dipole: 0, species: { 'e-': 'equilibrium' }, reactions: [{ equation: 'e-(left) + h+ = 0', srh: { vn: P.vnE, vp: P.vpE, n1: m3((P.dE / n0) * ni) } }] },
      'MAPbI₃|spiro-OMeTAD': { dipole: 0, species: { 'h+': 'equilibrium' }, reactions: [{ equation: 'e- + h+(right) = 0', srh: { vn: P.vnH, vp: P.vpH, n1: m3(ni) } }] },
    },
    contacts: {
      left: { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk' },
      right: { V, terminal: 'h+', species: { 'h+': 'equilibrium' }, phi: 'bulk' },
    },
    bulkReactions: bulkSRH ? [{ equation: 'e- + h+ = 0', srh: { 'MAPbI₃': { tauN: P.tn, tauP: P.tp } } }] : [],
    // (entering at x = 0, through the TiO₂: its depth is the path through the perovskite alone)
    light: { sun: { material: 'MAPbI₃', flux: m3(P.Fph * light), alpha: P.alpha } },
    grid: { hmin: 0.05e-9, hmax: 5e-9, ratio: 1.15 },
  };
}

/**
 * IonMonger's J–V scans of perovskiteCell() (IonMonger 2.0, commit 1ae4f9e): steady at 1.2 V under
 * light, then 1.2 → 0 → 1.2 V at rate (V/s). full: bulk SRH on; noBulkSRH: perovskiteCell({ bulkSRH:
 * false }). Per scan J0 (A/m², the current out at 0 V), each sweep's Pmax (W/m²) and Voc (V), and the
 * hysteresis index hi.
 * @typedef {{ readonly rate: number, readonly J0: number, readonly rev: Readonly<{ Pmax: number, Voc: number }>, readonly fwd: Readonly<{ Pmax: number, Voc: number }>, readonly hi: number }} PerovskiteScan
 * @type {Readonly<{ source: string, full: readonly PerovskiteScan[], noBulkSRH: readonly PerovskiteScan[] }>}
 */
export const PEROVSKITE_SCANS = deepFreeze({
  source: 'IonMonger 2.0 (github.com/PerovskiteSCModelling/IonMonger, commit 1ae4f9e), default parameters',
  full: [
    { rate: 0.001, J0: 220.66, rev: { Pmax: 201.95, Voc: 1.09296 }, fwd: { Pmax: 200.42, Voc: 1.08517 }, hi: 0.00756 },
    { rate: 0.01, J0: 220.89, rev: { Pmax: 210.97, Voc: 1.11157 }, fwd: { Pmax: 195.18, Voc: 1.06566 }, hi: 0.07483 },
    { rate: 0.1, J0: 222.28, rev: { Pmax: 216.46, Voc: 1.11698 }, fwd: { Pmax: 144.85, Voc: 1.01277 }, hi: 0.33083 },
    { rate: 1, J0: 223.01, rev: { Pmax: 217.02, Voc: 1.11712 }, fwd: { Pmax: 210.91, Voc: 1.08238 }, hi: 0.02815 },
    { rate: 10, J0: 223.01, rev: { Pmax: 217.04, Voc: 1.11708 }, fwd: { Pmax: 216.55, Voc: 1.11509 }, hi: 0.00225 },
    { rate: 100, J0: 223.06, rev: { Pmax: 217.09, Voc: 1.11708 }, fwd: { Pmax: 216.93, Voc: 1.11693 }, hi: 0.0007 },
    { rate: 1000, J0: 223.54, rev: { Pmax: 217.58, Voc: 1.11714 }, fwd: { Pmax: 216.48, Voc: 1.11699 }, hi: 0.00505 },
  ],
  noBulkSRH: [
    { rate: 0.001, J0: 220.96, rev: { Pmax: 203.06, Voc: 1.0957 }, fwd: { Pmax: 201.54, Voc: 1.08762 }, hi: 0.00751 },
    { rate: 0.01, J0: 221.17, rev: { Pmax: 214.35, Voc: 1.1168 }, fwd: { Pmax: 196.01, Voc: 1.06737 }, hi: 0.08556 },
    { rate: 0.1, J0: 222.43, rev: { Pmax: 221.67, Voc: 1.12199 }, fwd: { Pmax: 145.73, Voc: 1.01331 }, hi: 0.3426 },
    { rate: 1, J0: 223.02, rev: { Pmax: 222.39, Voc: 1.12257 }, fwd: { Pmax: 213.41, Voc: 1.08376 }, hi: 0.04038 },
    { rate: 10, J0: 223.02, rev: { Pmax: 222.54, Voc: 1.12263 }, fwd: { Pmax: 221.77, Voc: 1.11951 }, hi: 0.00348 },
    { rate: 100, J0: 223.07, rev: { Pmax: 222.61, Voc: 1.12264 }, fwd: { Pmax: 222.38, Voc: 1.1223 }, hi: 0.00103 },
    { rate: 1000, J0: 223.55, rev: { Pmax: 223.12, Voc: 1.12271 }, fwd: { Pmax: 221.98, Voc: 1.12252 }, hi: 0.00513 },
  ],
});

/**
 * A J–V loop's figures of merit from a 2.0 trace (r.trace, or one gathered across calls): split at
 * turn (s; by default the voltage's extreme), each sweep named by its direction (rev: the voltage
 * falling), its largest power out V·I (W/m²) and Voc (V); the hysteresis index
 * (Pmax,rev − Pmax,fwd)/Pmax,rev. The current out is −current at terminal (by default the one whose V
 * moves). A number in place of the options is the turn (1.x's hysteresis(trace, turn)).
 * @overload
 * @param {{ t: ArrayLike<number>, terminals: Record<string, { V: ArrayLike<number>, current: ArrayLike<number> }> }} trace
 * @param {number | { turn?: number, terminal?: string }} [opts]
 * @returns {{ rev: { Pmax: number, Voc: number }, fwd: { Pmax: number, Voc: number }, hi: number, turn: number }}
 */
/** @param {any} trace @param {any} [opts] */
export function hysteresis(trace, opts) {
  const SHAPE = 'a 2.0 trace, { t, terminals: { name: { V, current } } } (advance\'s with record: r.trace)';
  need(arguments.length <= 2, 'hysteresis(trace, turn, { terminal }) became hysteresis(trace, { turn, terminal }): one options object, each left out to its default (a number alone is still the turn)');
  // (a 2.0 trace carries 1.x's voltage as a getter that throws: never read it here)
  need(!(isObj(trace) && trace.terminals === undefined && 'voltage' in trace), `hysteresis: 1.x's trace { t, voltage, current } became ${SHAPE}, its current into the device (the current out is read as −current)`);
  need(!(isObj(trace) && typeof trace.kind === 'string' && trace.t === undefined), `hysteresis: give the result's trace, hysteresis(r.trace), not the result`);
  need(isObj(trace) && isList(trace.t) && trace.t.length > 0 && isObj(trace.terminals), `hysteresis: give ${SHAPE}`);
  need(opts === undefined || typeof opts === 'number' || isObj(opts), `hysteresis(trace, { turn, terminal }): its options are an object (or the turn, a number), got ${shown(opts)}`);
  if (typeof opts !== 'number') options('hysteresis', opts, ['turn', 'terminal']);
  let turn = typeof opts === 'number' ? opts : opts?.turn;
  const n = trace.t.length, names = Object.keys(trace.terminals);
  for (const k of names) {
    const tr = trace.terminals[k];
    need(isObj(tr) && isList(tr.V) && tr.V.length === n && isList(tr.current) && tr.current.length === n, `hysteresis: trace.terminals['${k}'] needs V and current, one per time (${n})`);
  }
  need(names.length === 1 || names.length === 2, `hysteresis reads a two-terminal cell: the trace has terminals ${names.map((k) => `'${k}'`).join(', ')}`);
  const moves = (k) => { const v = trace.terminals[k].V; for (let j = 1; j < n; j++) if (v[j] !== v[0]) return true; return false; };
  let terminal = typeof opts === 'number' ? undefined : opts?.terminal;
  if (terminal === undefined) {
    const moving = names.filter(moves);
    need(moving.length === 1, `hysteresis: ${moving.length === 0 ? 'no terminal\'s V moves in the trace, so it holds no J–V loop' : 'both terminals\' V move'}: name the driven one, hysteresis(trace, { terminal: 'right' })`);
    terminal = moving[0];
  }
  need(names.includes(terminal), `hysteresis: terminal ${shown(terminal)} isn't in the trace (it has ${names.map((k) => `'${k}'`).join(', ')})`);
  const other = names.find((k) => k !== terminal), tr = trace.terminals[terminal], ref = other === undefined ? undefined : trace.terminals[other].V;
  const V = Array.from({ length: n }, (_, j) => tr.V[j] - (ref ? ref[j] : 0));
  if (turn === undefined && n > 1) {
    let far = 0;
    for (let j = 1; j < n; j++) if (Math.abs(V[j] - V[0]) > Math.abs(V[far] - V[0])) far = j;
    turn = trace.t[far];
  }
  need(num(turn) && turn > trace.t[0] && turn < trace.t[n - 1], `hysteresis: turn is the time the scan turns, inside the trace (${trace.t[0]} to ${trace.t[n - 1]} s), got ${shown(turn)}`);
  // The cell's polarity, from the loop as a whole: a lit cell generates (V·I > 0) with V and I the same
  // sign, both positive read at its positive terminal and both negative at its negative one, so the sign
  // of V at the loop's largest V·I says which end was driven; read from the negative end, V and I flip
  // together (power out unchanged), and the cell's voltage is its positive terminal's against its negative.
  let best = -Infinity, sign = 1;
  for (let j = 0; j < n; j++) {
    const p = -V[j] * tr.current[j];
    if (num(p) && p > best) { best = p; sign = V[j] < 0 ? -1 : 1; }
  }
  const sweeps = [[], []];
  for (let j = 0; j < n; j++) {
    const I = -sign * tr.current[j], v = sign * V[j]; // the current out, at the cell's voltage
    if (!num(I) || !num(v)) continue;
    if (trace.t[j] <= turn) sweeps[0].push([v, I, trace.t[j]]);
    if (trace.t[j] >= turn) sweeps[1].push([v, I, trace.t[j]]);
  }
  const out = {};
  for (const [s, pts] of sweeps.entries()) {
    const which = s === 0 ? 'before' : 'after';
    need(pts.length >= 2, `hysteresis: the sweep ${which} the turn (${turn} s) has ${pts.length} point${pts.length === 1 ? '' : 's'}`);
    const rising = pts[pts.length - 1][0] > pts[0][0];
    need(pts[pts.length - 1][0] !== pts[0][0], `hysteresis: the sweep ${which} the turn (${turn} s) starts and ends at ${pts[0][0]} V: no J–V sweep`);
    const back = pts.findIndex(([v], j) => j > 0 && (rising ? v < pts[j - 1][0] : v > pts[j - 1][0]));
    need(back < 0, `hysteresis: the voltage turns back inside the sweep ${which} the turn (${turn} s), at ${pts[back]?.[2]} s: a loop is one sweep each way, split at its turn`);
    const name = rising ? 'fwd' : 'rev';
    need(out[name] === undefined, `hysteresis: both sweeps ${rising ? 'rise' : 'fall'} in voltage: is turn (${turn} s) the time the scan turns?`);
    // (a lit cell's current out is positive at a sweep's low end, its short-circuit side, and V·I peaks
    // between there and V_oc; the current's sign taken wrongly leaves a V·I > 0 only past V_oc)
    // (a loop, not a spread: a trace's rows can pass the arguments' stack limit, test/guards.test.js)
    let Pmax = -Infinity, low = pts[0];
    for (const p of pts) { Pmax = Math.max(Pmax, p[0] * p[1]); if (p[0] < low[0]) low = p; }
    need(Pmax > 0 && low[1] > 0, `hysteresis: the ${name} sweep delivers no power where a lit cell does (the current out, ${sign < 0 ? 'read at the positive terminal' : `−current at '${terminal}'`}, is ${low[1]} A/m² at the cell's lowest voltage, ${low[0]} V, its short-circuit side; the most V·I ${Pmax} W/m²): is the cell lit, and is the trace's current the current into the device (2.0's sign)?`);
    const up = pts.map(([v, I]) => [v, I]).sort((a, b) => a[0] - b[0]);
    const k = up.findIndex(([, I], j) => j > 0 && up[j - 1][1] > 0 && I <= 0);
    const Voc = k > 0 ? up[k - 1][0] + (up[k - 1][1] * (up[k][0] - up[k - 1][0])) / (up[k - 1][1] - up[k][1]) : NaN;
    out[name] = { Pmax, Voc };
  }
  return { rev: out.rev, fwd: out.fwd, hi: (out.rev.Pmax - out.fwd.Pmax) / out.rev.Pmax, turn };
}

function isList(v) { return Array.isArray(v) || ArrayBuffer.isView(v); }
function shown(v) { return typeof v === 'string' ? JSON.stringify(v) : isObj(v) ? JSON.stringify(v) : String(v); }
function deepFreeze(v) {
  if (v && typeof v === 'object') { Object.values(v).forEach(deepFreeze); Object.freeze(v); }
  return v;
}
