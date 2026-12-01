// driftlet 2.0's kit: pieces that write plain definition data (the Stage 3 API draft §1, §4).
//
// CONTRACT
//
// Every function here returns plain data (JSON-able: no functions, no classes), for a definition or
// for a call's controls, and refuses a bad argument by throwing a KitError naming the fix. Nothing
// here solves or compiles.
// - units: SI from the units people type (perCm3, um, nm, eV → J/mol, mV, uAperCm2, uFperCm2,
//   mSperCm2, molar, millimolar, cm2PerS, cm3PerS, cm6PerS) and back (toPerCm3, toUm, toNm, toEV,
//   toMolar, toCm2PerS); 1.x's members, with the draft's.
// - ohmic({ carriers = ['e-', 'h+'], V | I | R }) → a contact holding each carrier in equilibrium
//   with a metal at the terminal's V, the terminal its electrons (or the first carrier), φ 'bulk',
//   every offset 0 (e⁻ + h⁺ = 0 at the metal makes V_h = V_e exact). 1.x's ohmic(V, species) is
//   refused, naming the options object.
// - bath(c, { reference, V | I | R, offset, sealed, material }) → a contact holding the composition c (mol/m³
//   by species) at its level, read by reference: a species of c ('Cl-': that ion's own electrode), a
//   kit electrode (AgAgCl, SHE) or 'phi' (the bath's φ, where it is exact). Each species that moves in
//   the end region is in c (a trace, 1e-6 of the rest or so, for one the bath holds none of: a
//   reservoir holds it at ~0) or in sealed, held back by the bath (a wall to it). material: the
//   bath's own material, a solution outside the end region (an ion exchanger's), c then in it and
//   neutral alone, its levels set at the end through a Donnan step. compile translates it
//   (api-definition.js). 1.x's bath(c, reference, drive) is refused.
// - AgAgCl: AgCl + e⁻ = Ag + Cl⁻ at unit activities, Cl⁻'s level 1.13788 V above the wire's electrons
//   (−μ°(AgCl)/F, μ°(AgCl) = −109.789 kJ/mol, Wagman et al. 1982, as 1.x's kit); SHE: H⁺ + e⁻ = ½H₂ at
//   1 bar, H⁺'s level at the wire's (μ°(H⁺) = μ°(H₂) = 0, the tables' convention). Each { equation,
//   ion, offset }: offset = V_ion − V_wire.
// - waveforms, plain { t, values, repeat? } (piecewise linear; a step two points at one time; repeat:
//   true repeats it with period t.at(−1) − t[0]), on the state's clock: pulse({ start, width,
//   amplitude, rise = 0, base = 0 }), square({ high, low, period, duty = 0.5 }), triangle({ from, to,
//   period }), ramp({ from, to, duration, start = 0 }), as 1.x's. The clock is absolute (D12), so a
//   second advance handed the same pulse finds it in the past and a second ramp is a step to its end:
//   shift(wave, by) is the wave moved later by by (s), or started at a result's or state's time
//   (shift(pulse({ start: 1e-3, … }), r): 1 ms after r), the spelling for "from now".
// - tabulate(f, { x0, x1, n = 201 }) → { x, values }: f at n evenly spaced x from x0 to x1, the
//   table a definition takes in place of a function (c0, a grade, a fixed-charge profile: D7).
// - semiconductor(name, { T = 300, material }) (src2/data.js: Green's silicon, Sze's Ge and GaAs,
//   stamped with the T its data are for); aqueous(names, { epsr, T = 298.15, material, D }) (1.x's
//   table: CRC D at infinite dilution, Wagman et al.'s μ°, c_ref 1 M; T moves D by water's viscosity
//   and ε by Malmberg and Maryott's fit, μ° stays 25 °C's: mu0T); metal(name, { material }) (a
//   conductor, its carrier e⁻, 1.x's resistivities at 293 K); IONS, METALS, H2O, WATER_EPSR. Each data
//   piece is { species: [{ name, z, cRef }], materials: { [material]: { epsr, T, species: { name: { D
//   (m²/s), mu0 (J/mol), cRef (mol/m³) } } } } } (a metal's material { conductor: { species, conductivity
//   } }), for a definition's library: aqueous(['K+', 'Cl-']).materials.water.species['K+'].D.
// - hodgkinHuxley({ T, g, leak, names }) → { gates, gating: { voltage: 'bath-to-bath' }, species }:
//   Hodgkin and Huxley's m, h, n (their α and β at 6.3 °C, rates × 3^((T − 279.45 K)/10)), linear
//   conductances Na⁺ 120 m³h, K⁺ 36 n⁴ and a leak 0.3 mS/cm² (g overrides, S/m²), their rates fitted
//   in the voltage between two baths (compile translates them for the face's layers once the face
//   names its inside: gating: { ...hh.gating, inside }). 1.x's inside/outside are refused, naming
//   gating.inside.
// - build, layer, combine, alloy, recorder, injector, photogeneration, recombination: 1.x's, retired
//   (D10): each throws its 2.0 form.
import { FARADAY, AVOGADRO } from './constants.js';
import { powr } from './pow.js';
import { semiconductor as semiconductorData } from './data.js';
export { SEMICONDUCTORS } from './data.js';

export class KitError extends Error {
  constructor(message) {
    super(message);
    this.name = 'KitError';
  }
}
const need = (ok, message) => { if (!ok) throw new KitError(message); };
const isObj = (v) => v !== null && typeof v === 'object' && !Array.isArray(v);
const num = (v) => typeof v === 'number' && Number.isFinite(v);
function options(fn, opts, known) {
  if (opts === undefined) return;
  need(isObj(opts), `${fn}: takes an options object (${known.join(', ')})`);
  for (const k of Object.keys(opts)) need(known.includes(k), `${fn}: ${JSON.stringify(k)} is not an option (${known.join(', ')})`);
}
function drive(fn, { V, I, R }) {
  need(V === undefined || num(V), `${fn}: V must be a voltage (V); a waveform is a control of advance(), not part of the device`);
  need(I === undefined || num(I), `${fn}: I must be a current (A/m², into the device); a waveform is a control of advance(), not part of the device`);
  need(R === undefined || (num(R) && R > 0), `${fn}: R must be a series resistance > 0 (Ω·m²)`);
  need(V === undefined || I === undefined, `${fn}: give V (held, or behind R) or I (a held current), not both`);
  need(R === undefined || I === undefined, `${fn}: R is behind a voltage source (V and R); with a held current it changes nothing`);
  return { ...(V !== undefined && { V }), ...(I !== undefined && { I }), ...(R !== undefined && { R }) };
}

// (src2/data.js's, its refusals a KitError as the rest of the kit's: a RangeError escaped, the facade
// review's F9)
export function semiconductor(...args) {
  try {
    return semiconductorData(...args);
  } catch (error) {
    if (error instanceof RangeError) throw new KitError(error.message);
    throw error;
  }
}

export const units = Object.freeze({
  molar: (x) => x * 1e3, millimolar: (x) => x, perCm3: (x) => (x * 1e6) / AVOGADRO, perM3: (x) => x / AVOGADRO,
  eV: (x) => x * FARADAY, toEV: (x) => x / FARADAY, nm: (x) => x * 1e-9, um: (x) => x * 1e-6, mm: (x) => x * 1e-3,
  mV: (x) => x * 1e-3, uAperCm2: (x) => x * 1e-2, mAperCm2: (x) => x * 10, uFperCm2: (x) => x * 1e-2, mSperCm2: (x) => x * 10,
  cm2PerS: (x) => x * 1e-4, cm3PerS: (x) => x * 1e-6 * AVOGADRO, cm6PerS: (x) => x * 1e-12 * AVOGADRO * AVOGADRO,
  toMolar: (x) => x * 1e-3, toPerCm3: (x) => (x * AVOGADRO) / 1e6, toNm: (x) => x * 1e9, toUm: (x) => x * 1e6, toCm2PerS: (x) => x * 1e4,
});

export function ohmic(opts = {}) {
  need(arguments.length <= 1 && isObj(opts), "ohmic takes an options object in 2.0: ohmic({ carriers: ['e-'], V }) (1.x's ohmic(V, species) was positional)");
  options('ohmic', opts, ['carriers', 'V', 'I', 'R']);
  const { carriers = ['e-', 'h+'] } = opts;
  need(Array.isArray(carriers) && carriers.length > 0 && carriers.every((s) => typeof s === 'string'), "ohmic: carriers is a list of species names, e.g. ['e-', 'h+'] or ['e-'] (a metal's electrons)");
  return { ...drive('ohmic', opts), terminal: carriers.includes('e-') ? 'e-' : carriers[0], phi: 'bulk', species: Object.fromEntries(carriers.map((s) => [s, { type: 'equilibrium', offset: 0 }])) };
}

export function bath(c, opts) {
  need(arguments.length <= 2 && isObj(c) && (opts === undefined || isObj(opts)), "bath takes an options object in 2.0: bath(c, { reference, V }) (1.x's bath(c, reference, drive) was positional)");
  options('bath', opts, ['reference', 'V', 'I', 'R', 'offset', 'sealed', 'material']);
  const { reference, offset, sealed, material } = opts ?? {};
  need(material === undefined || typeof material === 'string', "bath: material names the bath's own material, a solution outside the end region (its levels set there through a Donnan step), e.g. material: 'water'");
  need(reference !== undefined, "bath: give its reference, bath(c, { reference, V }): a species of the bath ('Cl-'), a kit electrode (AgAgCl, SHE), or 'phi' (the bath's φ: exact only between ideal solutions of one material)");
  for (const [k, v] of Object.entries(c)) need(num(v) && v > 0, `bath: c.${k} must be a concentration > 0 (mol/m³), got ${v}: a bath holds each species it lists at its level, so one it holds none of is a trace (1e-6 of the rest or so, with its counter-ions' share: it stands for none)${v === 0 ? `, or, where the bath holds it back, sealed: ['${k}']` : ''}`);
  need(sealed === undefined || (Array.isArray(sealed) && sealed.every((n) => typeof n === 'string' && c[n] === undefined)), "bath: sealed is a list of the species the bath holds back (a wall to them), none of them in c, e.g. sealed: ['K+']");
  return { bath: { c: { ...c }, reference: isObj(reference) ? { ...reference } : reference, ...(offset !== undefined && { offset }), ...(sealed !== undefined && { sealed: [...sealed] }), ...(material !== undefined && { material }) }, ...drive('bath', opts ?? {}) };
}

export const AgAgCl = Object.freeze({ equation: 'AgCl + e- = Ag + Cl-', ion: 'Cl-', offset: 109.789e3 / FARADAY });
export const SHE = Object.freeze({ equation: 'H+ + e- = 0.5 H2', ion: 'H+', offset: 0 });

export function pulse(opts) {
  options('pulse', opts, ['start', 'width', 'amplitude', 'rise', 'base']);
  const { start = 0, width, amplitude, rise = 0, base = 0 } = opts ?? {};
  need(num(width) && width > 0, `pulse: width must be > 0 (s), got ${width}`);
  need(num(amplitude), `pulse: amplitude must be a finite number (V or A/m²), got ${amplitude}`);
  need(num(start) && start >= 0, `pulse: start must be ≥ 0 (s), got ${start}`);
  need(num(rise) && rise >= 0 && rise <= width, `pulse: rise must be between 0 and the width (s), got ${rise}`);
  need(num(base), `pulse: base must be a finite number, got ${base}`);
  const top = base + amplitude;
  return { t: [start, start + rise, start + width, start + width + rise], values: [base, top, top, base] };
}
export function square(opts) {
  options('square', opts, ['high', 'low', 'period', 'duty']);
  const { high, low, period, duty = 0.5 } = opts ?? {};
  need(num(high) && num(low), `square: high and low must be finite numbers, got ${high} and ${low}`);
  need(num(period) && period > 0, `square: period must be > 0 (s), got ${period}`);
  need(num(duty) && duty > 0 && duty < 1, `square: duty must be between 0 and 1, got ${duty}`);
  const on = duty * period;
  return { t: [0, on, on, period], values: [high, high, low, low], repeat: true };
}
export function triangle(opts) {
  options('triangle', opts, ['from', 'to', 'period']);
  const { from, to, period } = opts ?? {};
  need(num(from) && num(to), `triangle: from and to must be finite numbers, got ${from} and ${to}`);
  need(num(period) && period > 0, `triangle: period must be > 0 (s), got ${period}`);
  return { t: [0, period / 2, period], values: [from, to, from], repeat: true };
}
export function ramp(opts) {
  options('ramp', opts, ['from', 'to', 'duration', 'start']);
  const { from, to, duration, start = 0 } = opts ?? {};
  need(num(from) && num(to), `ramp: from and to must be finite numbers, got ${from} and ${to}`);
  need(num(duration) && duration > 0, `ramp: duration must be > 0 (s), got ${duration}`);
  need(num(start) && start >= 0, `ramp: start must be ≥ 0 (s), got ${start}`);
  return { t: [start, start + duration], values: [from, to] };
}

export function shift(wave, by) {
  need(arguments.length === 2 && isObj(wave) && Array.isArray(wave.t) && Array.isArray(wave.values), 'shift(wave, by): wave is a waveform, { t, values, repeat? } (the kit\'s pulse, ramp, square, triangle)');
  // (a result's clock, or a state's: a solve's state carries none, its advance starting at 0)
  const t0 = num(by) ? by : isObj(by) && (num(by.time) || (by.time === undefined && (by.u !== undefined || by.kind !== undefined))) ? by.time ?? 0 : NaN;
  need(num(t0), `shift(wave, by): by is a time (s) or a result to start from (shift(wave, r) starts the wave at r.time), got ${typeof by === 'object' ? 'an object with no time' : by}`);
  return { ...wave, t: wave.t.map((t) => t + t0), values: [...wave.values] };
}

export function tabulate(f, opts) {
  need(typeof f === 'function', 'tabulate(f, { x0, x1, n }): f is a function of x (m, device x)');
  options('tabulate', opts, ['x0', 'x1', 'n']);
  const { x0, x1, n = 201 } = opts ?? {};
  need(num(x0) && num(x1) && x1 > x0, `tabulate: x0 < x1 (m, device x), got ${x0} and ${x1}`);
  need(Number.isInteger(n) && n >= 2, `tabulate: n is the number of points, an integer ≥ 2, got ${n}`);
  const x = [], values = [];
  for (let k = 0; k < n; k++) {
    const xk = k === n - 1 ? x1 : x0 + ((x1 - x0) * k) / (n - 1), v = f(xk);
    need(num(v), `tabulate: f(${xk}) is ${v}, not a finite number`);
    x.push(xk);
    values.push(v);
  }
  return { x, values };
}

// --- data: aqueous ions and metals, 1.x's table (src/data.js, every entry's source there and in docs/data.md)
const freeze = (table) => Object.freeze(Object.fromEntries(Object.entries(table).map(([k, v]) => [k, Object.freeze(v)])));
export const IONS = freeze({
  'H+': { z: 1, D: 9.311e-9, mu0: 0 }, 'Li+': { z: 1, D: 1.029e-9, mu0: -293.31e3 }, 'Na+': { z: 1, D: 1.334e-9, mu0: -261.905e3 },
  'K+': { z: 1, D: 1.957e-9, mu0: -283.27e3 }, 'Ag+': { z: 1, D: 1.648e-9, mu0: 77.107e3 }, 'Cu2+': { z: 2, D: 0.714e-9, mu0: 65.49e3 },
  'Zn2+': { z: 2, D: 0.703e-9, mu0: -147.06e3 }, 'Fe2+': { z: 2, D: 0.719e-9, mu0: -78.9e3 }, 'Fe3+': { z: 3, D: 0.604e-9, mu0: -4.7e3 },
  'OH-': { z: -1, D: 5.273e-9, mu0: -157.244e3 }, 'Cl-': { z: -1, D: 2.032e-9, mu0: -131.228e3 }, 'NO3-': { z: -1, D: 1.902e-9, mu0: -111.25e3 },
  'SO42-': { z: -2, D: 1.065e-9, mu0: -744.53e3 }, 'ClO4-': { z: -1, D: 1.792e-9, mu0: -8.52e3 },
});
export const H2O = -237.129e3;
export const WATER_EPSR = 78.3;
export const METALS = freeze(Object.fromEntries(Object.entries({ Ag: 1.587, Cu: 1.678, Au: 2.214, Al: 2.65, Zn: 5.9, Li: 9.28, Pt: 10.5 }).map(([name, rho]) => [name, { rho, conductivity: 1e8 / rho }])));
const T25 = 298.15, AQ_T = [273.15, 323.15], HOPPING = ['H+', 'OH-'];
// (water's viscosity, Korson, Drost-Hansen and Millero 1969 eq. 5; its ε, Malmberg and Maryott 1956: 1.x's)
const waterViscosity = (T) => { const t = T - 273.15; return 1.002e-3 * Math.exp(Math.LN10 * ((1.1709 * (20 - t) - 0.001827 * (t - 20) * (t - 20)) / (t + 89.93))); };
const waterEpsr = (T) => { const t = T - 273.15; return 87.74 - 0.40008 * t + 9.398e-4 * t * t - 1.41e-6 * t * t * t; };

export function aqueous(names, opts) {
  options('aqueous', opts, ['epsr', 'material', 'T', 'D']);
  const { epsr, material = 'water', T = T25, D = {} } = opts ?? {};
  need(Array.isArray(names) && names.length > 0, "aqueous: give a list of ions, e.g. aqueous(['Na+', 'Cl-'])");
  need(num(T) && T >= AQ_T[0] && T <= AQ_T[1], `aqueous: T is ${T}; its data move with temperature from ${AQ_T[0]} to ${AQ_T[1]} K (0 to 50 °C), and T is in K (37 °C is 310.15)`);
  need(isObj(D), "aqueous: D maps ion names to diffusivities at T, m²/s, e.g. { 'H+': 1.1e-8 }");
  for (const [name, d] of Object.entries(D)) {
    need(names.includes(name), `aqueous: D.${name}: not one of the ions asked for (${names.join(', ')})`);
    need(num(d) && d >= 0, `aqueous: D.${name} is ${d}; give a diffusivity in m²/s`);
  }
  need(epsr === undefined || (num(epsr) && epsr >= 0), `aqueous: epsr is ${epsr}; give a relative permittivity ≥ 0 (0: strictly neutral, its double layers a face's diffuse: { epsr })`);
  const moved = Math.abs(T - T25) > 0.01, scale = (T / T25) * (waterViscosity(T25) / waterViscosity(T));
  const species = [], entries = {};
  for (const name of names) {
    const ion = IONS[name];
    need(ion, `aqueous: no data for '${name}' (the library has ${Object.keys(IONS).join(', ')})`);
    need(!(moved && HOPPING.includes(name) && D[name] === undefined), `aqueous: ${name} at ${T} K: it moves by proton hopping, which water's viscosity doesn't scale, so give its D at T (D: { '${name}': … }, m²/s; ${ion.D} is 25 °C's)`);
    species.push({ name, z: ion.z, cRef: 1000 });
    entries[name] = { D: D[name] ?? (moved ? ion.D * scale : ion.D), mu0: ion.mu0 };
  }
  const eps = epsr ?? (moved ? (WATER_EPSR * waterEpsr(T)) / waterEpsr(T25) : WATER_EPSR);
  return { species, materials: { [material]: { epsr: eps, species: entries, T, mu0T: T25 } } };
}

export function metal(name, opts) {
  options('metal', opts, ['material']);
  const { material = name } = opts ?? {};
  const m = METALS[name];
  need(m, `metal: no data for '${name}' (the library has ${Object.keys(METALS).join(', ')})`);
  return { species: [{ name: 'e-', z: -1 }], materials: { [material]: { conductor: { species: 'e-', conductivity: m.conductivity } } } };
}

// --- Hodgkin and Huxley's squid axon (J. Physiol. 117, 500, 1952), at their 6.3 °C, voltages in V
const mV = 1e-3, HH_T = 279.45;
const HH_GATES = {
  m: { alpha: { type: 'expLinear', rate: 1000, midpoint: -40 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 4000, midpoint: -65 * mV, scale: -18 * mV } },
  h: { alpha: { type: 'exp', rate: 70, midpoint: -65 * mV, scale: -20 * mV }, beta: { type: 'sigmoid', rate: 1000, midpoint: -35 * mV, scale: 10 * mV } },
  n: { alpha: { type: 'expLinear', rate: 100, midpoint: -55 * mV, scale: 10 * mV }, beta: { type: 'exp', rate: 125, midpoint: -65 * mV, scale: -80 * mV } },
};
export function hodgkinHuxley(opts) {
  need(isObj(opts), 'hodgkinHuxley({ T }): T is the device\'s temperature in K (their rates are for 279.45 K, 6.3 °C, and move by Q₁₀ = 3)');
  need(opts.inside === undefined && opts.outside === undefined, "hodgkinHuxley no longer takes the baths: name the face's inside (gating: { ...hh.gating, inside: 'in' }) and compile translates the rates for its layers");
  options('hodgkinHuxley', opts, ['T', 'g', 'leak', 'names']);
  const { T, g = {}, leak = 'Cl-', names = {} } = opts;
  need(num(T) && T > 0, `hodgkinHuxley: T must be the device's temperature in K (their own experiments were at 279.45 K, 6.3 °C), got ${T}`);
  options('hodgkinHuxley: g', g, ['Na', 'K', 'leak']);
  options('hodgkinHuxley: names', names, ['Na', 'K']);
  const G = { Na: 1200, K: 360, leak: 3, ...g };
  for (const [k, v] of Object.entries(G)) need(num(v) && v > 0, `hodgkinHuxley: g.${k} must be a conductance > 0 (S/m²), got ${v}`);
  const Na = names.Na ?? 'Na+', K = names.K ?? 'K+';
  need(Na !== K && leak !== Na && leak !== K, 'hodgkinHuxley: the Na, K and leak channels each need their own ion (one link per species on a face)');
  const q10 = powr(3, (T - HH_T) / 10);
  const scaled = (r) => ({ ...r, rate: r.rate * q10 });
  return {
    gates: Object.fromEntries(Object.entries(HH_GATES).map(([k, x]) => [k, { alpha: scaled(x.alpha), beta: scaled(x.beta) }])),
    gating: { voltage: 'bath-to-bath' },
    species: {
      [Na]: { type: 'conductance', G: G.Na, gates: { m: 3, h: 1 } },
      [K]: { type: 'conductance', G: G.K, gates: { n: 4 } },
      [leak]: { type: 'conductance', G: G.leak },
    },
  };
}

// --- 1.x's, retired (D10, §4): a missing export can't carry a message, so each is a stub that throws
const PLAIN = "a plain definition in 2.0: library: [semiconductor('Si'), …], regions: [{ name, material, length }], interfaces: { 'A|B': … }, contacts: { left: ohmic({ V: 0 }), right: … }";
const retired = (name, message) => { const f = () => { throw new KitError(message); }; Object.defineProperty(f, 'name', { value: name }); return f; };
export const build = retired('build', `build() became ${PLAIN}`);
export const layer = retired('layer', `layer() became a region of ${PLAIN}`);
export const combine = retired('combine', `combine() became the definition's library: [pieces], merged by name (${PLAIN})`);
export const alloy = retired('alloy', "alloy() became a graded region: regions: [{ name, material, length, grade: { species: { 'e-': { mu0, cRef, D } }, epsr } }] (each a profile { x, values }: kit tabulate())");
export const recorder = retired('recorder', "recorder became advance's record option: dev.advance({ from, by, record: { every: dt } }) → result.trace");
export const injector = retired('injector', "injector() became a port: ports: { name: { region, window: [x0, x1], terminal, species: { name: { type: 'conductance', G } }, I } }");
export const photogeneration = retired('photogeneration', "photogeneration() became light: light: { sun: { material, flux, alpha } } (a source keyed by name)");
export const recombination = retired('recombination', "recombination() became bulkReactions: [{ equation: 'e- + h+ = 0', kf | srh | auger }]");
