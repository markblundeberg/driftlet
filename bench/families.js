// stress's devices: 1.x's bench/stress.js's six families (semiconductor stacks, MOS capacitors, electrolyte
// cells, electrodes with face reactions, complexing solutions, liquid junctions), written as 2.0
// definitions. Each family draws from the seeded generator in 1.x's order, draw for draw, so case k of
// a family here is case k of 1.x's: the same device, spelled for 2.0 (tools that compare the two
// versions rely on it). Where 2.0 writes a thing otherwise (light as a source, a capacitive face's capacitance,
// a contact's options object) the draw that set it in 1.x sets it here. An electrode's analytic
// diffuse layer can require a wider edge cell than the draw gave it.
//
// families[name](r) → { def, params, plan }: plan says what stress does with the device (bench/stress.js).
import { AVOGADRO, EPS0, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { DEFAULTS as GRID_DEFAULTS } from '../src/grid.js';
import { ohmic, bath, aqueous, semiconductor, metal, half, vacuumZeroCharge, trap, trapC0, hodgkinHuxley, IONS } from '../src/kit.js';
import { ocvTable } from '../src/ocv.js';
import { rkConvex, dhCompositionAdmissible } from '../src/statistics.js';
import { TABLES, voltageOf } from './curves.js';

// --- a seeded generator per case (1.x's, bench/stress.js)
export function rng(seed) {
  let a = seed >>> 0;
  const next = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  return {
    u: (a0, b0) => a0 + (b0 - a0) * next(),
    log: (a0, b0) => 10 ** (a0 + (b0 - a0) * next()), // between 10^a and 10^b (1.x's, to the bit)
    pick: (xs) => xs[Math.floor(next() * xs.length)],
    chance: (p) => next() < p,
  };
}
export const hash = (s) => [...s].reduce((h, c) => Math.imul(h ^ c.charCodeAt(0), 16777619) >>> 0, 2166136261);

export const T = 300;
const RT = GAS_CONSTANT * T;
// Water's data at the device's 300 K (1.x read its 298.15 K numbers at 300 K, warned): aqueous moves
// each D with water's viscosity, but H⁺ and OH⁻ move by hopping, which it won't scale, so they keep
// their 25 °C values here (1.x's), given.
const water = (names, epsr) => aqueous(names, { epsr, T, D: Object.fromEntries(names.filter((n) => n === 'H+' || n === 'OH-').map((n) => [n, IONS[n].D])) });

export const families = {
  // Semiconductor stacks of one material: 1–3 doped layers between ohmic contacts, with or without
  // recombination and light; now and then a Schottky contact on the left.
  semi(r) {
    const mat = r.pick(['Si', 'Ge', 'GaAs']), lib = semiconductor(mat);
    const sp = lib.materials[mat].species, Eg = (sp['h+'].mu0 - sp['e-'].mu0) / FARADAY;
    const n = r.pick([1, 2, 2, 3]), regions = [];
    let total = 0, majority = 0;
    for (let k = 0; k < n; k++) {
      const type = r.pick(['n', 'p', 'n', 'p', 'i']), N = units.perCm3(r.log(14, 19)), length = r.log(-7.3, -5);
      total += length;
      majority = Math.max(majority, type === 'i' ? 0 : N);
      regions.push({ name: `L${k}`, material: mat, length, ...(type === 'n' ? { donors: N } : type === 'p' ? { acceptors: N } : {}) });
    }
    const bulkReactions = [];
    const rec = r.pick(['none', 'band', 'srh']), tau = r.log(-9, -5);
    if (rec === 'band') bulkReactions.push({ equation: 'e- + h+ = 0', kf: { [mat]: 1 / (tau * Math.max(majority, units.perCm3(1e15))) } });
    if (rec === 'srh') bulkReactions.push({ equation: 'e- + h+ = 0', srh: { [mat]: { tauN: tau, tauP: tau } } });
    const lit = rec !== 'none' && r.chance(0.3);
    // (1.x's photogeneration was a photon reservoir at μ = E_g + 0.3 eV, whose back reaction is
    // e^(−0.3 eV/kT) of the forward or less; 2.0's light generates at the rate the light sets alone)
    const light = lit ? { sun: { material: mat, flux: r.log(-5, -2), alpha: r.log(4, 7), to: total } } : undefined;
    const def = {
      T,
      library: [lib],
      regions,
      contacts: { left: ohmic({ V: 0 }), right: ohmic({ V: 0 }) },
      bulkReactions,
      ...(light && { light }),
      grid: { hmin: r.log(-10, -9), hmax: total / r.u(20, 100), ratio: r.u(1.08, 1.2) },
    };
    // A Schottky contact on the left now and then: both carriers at the metal's Fermi level (the
    // usual boundary condition, thermionic emission at a high velocity), the barrier from its work
    // function (Schottky–Mott, an explicit estimate the definition opts into).
    const schottky = r.chance(0.25);
    if (schottky) {
      const W = r.u(4.3, 5.3), chi = { Si: 4.05, Ge: 4.0, GaAs: 4.07 }[mat];
      def.contacts.left = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, capacitance: { C: 10, zeroCharge: vacuumZeroCharge(def, W, { material: mat, anchor: 'e-', offset: chi }) } };
    }
    return {
      def,
      params: { mat, Eg, layers: regions.map((l) => ({ length: l.length, donors: l.donors, acceptors: l.acceptors })), rec, tau, light: lit, schottky },
      plan: { side: 'right', V: r.u(-1.5, 0.8), equilibrium: !lit, step: r.u(0.05, 0.5), t: r.log(-9, -6), openCircuit: lit },
    };
  },

  // MOS capacitors: a doped semiconductor, an oxide, a metal gate, with or without generation.
  mos(r) {
    const mat = r.pick(['Si', 'Ge', 'GaAs']), lib = semiconductor(mat), gateMetal = r.pick(['Au', 'Al', 'Pt']);
    const doping = units.perCm3(r.log(15, 18)), p = r.chance(0.5), L = r.log(-6.5, -5.5), tox = r.log(-9, -7.7);
    const tau = r.chance(0.5) ? r.log(-9, -4) : 0;
    const def = {
      T,
      library: [lib, metal(gateMetal), { species: [], materials: { SiO2: { epsr: 3.9, species: {} } } }],
      regions: [
        { name: 'bulk', material: mat, length: L, ...(p ? { acceptors: doping } : { donors: doping }) },
        { name: 'oxide', material: 'SiO2', length: tox, grid: { hmin: tox / 10, hmax: tox / 4 } },
        { name: 'gate', material: gateMetal, length: 50e-9 },
      ],
      interfaces: {
        'bulk|oxide': { dipole: 0 },
        'oxide|gate': { capacitance: { C: 100, zeroCharge: r.u(-1, 1) } },
      },
      contacts: { left: ohmic({ V: 0 }), right: ohmic({ carriers: ['e-'], V: 0 }) },
      bulkReactions: tau ? [{ equation: 'e- + h+ = 0', srh: { [mat]: { tauN: tau, tauP: tau } } }] : [],
      grid: { hmin: r.log(-10, -9.3), hmax: L / r.u(20, 60), ratio: r.u(1.08, 1.15) },
    };
    // (the gate's charge is read as the displacement at bulk|oxide, a pinned face's tie: the oxide holds
    // none, and 2.0 reads no displacement at a capacitive face beside a conductor, where 1.x read D)
    return { def, params: { mat, gateMetal, doping, p, L, tox, tau }, plan: { side: 'right', V: r.u(-3, 3), equilibrium: true, step: r.u(0.01, 0.2), t: r.log(-6, 1), cap: (3.9 * EPS0) / tox, gate: 'bulk|oxide', back: r.u(-0.5, 0.5) } };
  },

  // An electrolyte cell: one to three salts (any of the data library's ions, balanced), strictly
  // neutral or with its double layers resolved, between baths, reversible metal electrodes or
  // blocking ones.
  cell(r) {
    const cations = ['H+', 'Li+', 'Na+', 'K+', 'Ag+', 'Cu2+', 'Zn2+', 'Fe2+'], anions = ['OH-', 'Cl-', 'NO3-', 'SO42-'];
    const cs = [...new Set([r.pick(cations), ...(r.chance(0.4) ? [r.pick(cations)] : [])])];
    const as = [...new Set([r.pick(anions), ...(r.chance(0.3) ? [r.pick(anions)] : [])])];
    const names = [...cs, ...as], z = (s) => IONS[s].z;
    const c = {};
    for (const s of cs) c[s] = r.log(-1, 3);
    const plus = cs.reduce((t, s) => t + z(s) * c[s], 0);
    const w = as.map(() => r.u(0.2, 1)), wz = as.reduce((t, s, k) => t + w[k] * -z(s), 0);
    as.forEach((s, k) => (c[s] = (plus * w[k]) / wz));
    const epsr = r.pick([0, 78.3]), L = r.log(-6, -3);
    const I = 0.5 * names.reduce((t, s) => t + z(s) * z(s) * c[s], 0), debye = Math.sqrt((epsr * EPS0 * RT) / (2 * FARADAY * FARADAY * I));
    const reversible = (s) => ({ 'Ag+': 'Ag', 'Cu2+': 'Cu', 'Zn2+': 'Zn', 'Li+': 'Li' })[s];
    const electrode = (V) => {
      const kinds = ['bath', 'bath'];
      const metalIon = cs.find(reversible);
      if (metalIon) kinds.push('reversible', 'reversible');
      if (epsr > 0) kinds.push('blocking');
      const kind = r.pick(kinds);
      if (kind === 'bath') return { kind, contact: bath({ ...c }, { reference: as[0], V }) };
      // (its other ions blocked at the metal: beside resolved layers (ε > 0) 'uncharged', zero field
      // there, since a 'bulk' end beside an ion it doesn't hold is refused (the equilibrium claim's
      // Break 1); 1.x's was 'bulk' at either ε. No draw changes)
      if (kind === 'reversible') return { kind, contact: { V, terminal: metalIon, species: Object.fromEntries(names.map((s) => [s, s === metalIon ? 'equilibrium' : 'blocked'])), phi: epsr > 0 ? 'uncharged' : 'bulk' } };
      return { kind, contact: { V, capacitance: { C: r.log(-1.5, 0), zeroCharge: 0 } } };
    };
    const left = electrode(0), right = electrode(0);
    const passes = (e) => e.kind !== 'blocking';
    if (!passes(left) && !passes(right)) left.contact = bath({ ...c }, { reference: as[0], V: 0 }), (left.kind = 'bath');
    const def = {
      T,
      library: [water(names, epsr)],
      regions: [{ name: 'cell', material: 'water', length: L, c0: { ...c } }],
      contacts: { left: left.contact, right: right.contact },
      grid: epsr > 0 ? { hmin: debye / r.u(3, 10), hmax: Math.max(L / r.u(20, 80), debye), ratio: r.u(1.08, 1.2) } : { hmin: L / r.u(200, 2000), hmax: L / r.u(20, 80), ratio: r.u(1.08, 1.2) },
    };
    const same = left.kind === right.kind && left.kind !== 'blocking';
    const blockingRight = right.kind === 'blocking';
    // (unlike electrodes that both pass: biased from the open circuit, an equilibrium)
    const relative = !same && passes(left) && passes(right);
    return {
      def,
      params: { names, c, epsr, L, debye, left: left.kind, right: right.kind },
      plan: { side: 'right', V: r.u(-0.3, 0.3), equilibrium: same || relative, step: r.u(0.005, 0.1), t: r.log(-3, 1), noSteadyCurrent: blockingRight, relative },
    };
  },

  // Electrodes with Butler–Volmer face reactions: a metal in its own ions (silver, copper, zinc) or
  // platinum in a redox couple, with or without supporting electrolyte, strictly neutral or with
  // the double layers resolved; the far side the same electrode or a bath.
  echem(r) {
    const kind = r.pick(['Ag', 'Cu', 'Zn', 'redox']);
    const anion = r.pick(['NO3-', 'Cl-', 'SO42-']), support = r.chance(0.5) ? r.pick(['K+', 'Na+']) : null;
    const active = kind === 'redox' ? ['Fe3+', 'Fe2+'] : [{ Ag: 'Ag+', Cu: 'Cu2+', Zn: 'Zn2+' }[kind]];
    const names = [...active, ...(support ? [support] : []), anion], z = (n) => IONS[n].z;
    const c = {};
    for (const n of active) c[n] = r.log(-1, 2);
    if (support) c[support] = r.log(1, 3);
    c[anion] = names.filter((n) => n !== anion).reduce((t, n) => t + z(n) * c[n], 0) / -z(anion);
    const epsr = r.pick([0, 78.3]), L = r.log(-6, -3.5);
    const I = 0.5 * names.reduce((t, n) => t + z(n) * z(n) * c[n], 0), debye = Math.sqrt((Math.max(epsr, 1) * EPS0 * RT) / (2 * FARADAY * FARADAY * I));
    const electrodeMetal = kind === 'redox' ? 'Pt' : kind;
    const rx = kind === 'redox' ? half('Fe3+ + e- = Fe2+') : half(`${active[0]} + ${-z(anion) > 0 && z(active[0]) === 2 ? '2 ' : ''}e- = ${kind}(s)`, { [`${kind}(s)`]: 0 });
    const reaction = { ...rx, k0: r.log(-5, -1), alpha: r.u(0.3, 0.7) };
    // (strictly neutral water at a metal: 1.x's face had no charge at all; 2.0 has no neutral face
    // beside a conductor (refused, "planned"), and asks for its double layer as an analytic diffuse
    // layer, so here it has one at 20 µF/cm², zero charge 0, no draw: it moves no steady state's
    // current but by the Frumkin correction its plane's concentrations make)
    const face = epsr > 0 ? { capacitance: { C: r.u(0.1, 0.5), zeroCharge: r.u(-0.3, 0.3) }, reactions: [reaction] } : { capacitance: { C: 0.2, zeroCharge: 0 }, diffuse: { epsr: 78.3 }, reactions: [reaction] };
    const farBath = r.chance(0.3);
    const def = {
      T,
      library: [water(names, epsr), metal(electrodeMetal)],
      regions: [
        { name: 'metal', material: electrodeMetal, length: 1e-6 },
        { name: 'cell', material: 'water', length: L, c0: { ...c } },
        ...(farBath ? [] : [{ name: 'counter', material: electrodeMetal, length: 1e-6 }]),
      ],
      interfaces: { 'metal|cell': face, ...(farBath ? {} : { 'cell|counter': structuredClone(face) }) },
      contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: farBath ? bath({ ...c }, { reference: anion, V: 0 }) : ohmic({ carriers: ['e-'], V: 0 }) },
      grid: epsr > 0 ? { hmin: debye / r.u(3, 10), hmax: Math.max(L / r.u(20, 80), debye), ratio: r.u(1.08, 1.2) } : { hmin: L / r.u(200, 2000), hmax: L / r.u(20, 80), ratio: r.u(1.08, 1.2) },
    };
    if (face.diffuse) {
      // conditions.js tests the half-cell at the state's own composition and drop. A z:z salt
      // needs up to one Debye length there; mixed valences can need more. Give the half-cell up
      // to seven nominal Debye lengths so the grid can also be halved by check(). A depleted
      // edge can still need more. The grid caps an end cell at L / minCells.
      const edge = Math.min(14 * Math.sqrt(face.diffuse.epsr) * debye, L / GRID_DEFAULTS.minCells);
      if (edge > def.grid.hmin) {
        const grid = { hLeft: edge };
        if (!farBath) grid.hRight = edge;
        if (edge > def.grid.hmax) grid.hmax = edge;
        def.regions[1].grid = grid;
      }
    }
    return {
      def,
      params: { kind, names, c, epsr, L, debye, farBath, k0: reaction.k0 },
      plan: { side: 'right', V: r.u(-0.2, 0.2), equilibrium: true, step: r.u(0.005, 0.1), t: r.log(-3, 1), Ifrac: r.u(-0.9, 0.9), relative: farBath },
    };
  },

  // Solutions with complexations (K⁺ + A⁻ = KA, Na⁺ + A⁻ = NaA, B = C, B + A⁻ = BA⁻, …), in 2–3
  // regions whose faces block some species, so that conserved combinations overlap; against a bath,
  // the far side another bath, closed, or a K⁺ electrode; sometimes an electrode in the solution at no
  // current reducing a closed M⁺ (M⁺ + e⁻ = M(s)), with or without a capacitance.
  react(r) {
    const mu0 = { 'K+': -283e3, 'Na+': -262e3, 'A-': -50e3, 'L-': -80e3, 'Cl-': -131e3, KA: 0, NaA: 0, KL: 0, B: -5e3, C: 0, 'BA-': 0, 'M+': 70e3 };
    const zs = { 'K+': 1, 'Na+': 1, 'A-': -1, 'L-': -1, 'Cl-': -1, KA: 0, NaA: 0, KL: 0, B: 0, C: 0, 'BA-': -1, 'M+': 1 };
    const D = { 'K+': 1.96e-9, 'Na+': 1.33e-9, 'A-': 0.7e-9, 'L-': 1e-9, 'Cl-': 2.03e-9, KA: 0.9e-9, NaA: 0.8e-9, KL: 0.9e-9, B: 1e-9, C: 0.8e-9, 'BA-': 0.6e-9, 'M+': 1e-9 };
    const all = [['K+ + A- = KA', 'K+', 'A-', 'KA'], ['Na+ + A- = NaA', 'Na+', 'A-', 'NaA'], ['K+ + L- = KL', 'K+', 'L-', 'KL'], ['B = C', 'B', 'C'], ['B + A- = BA-', 'B', 'A-', 'BA-']];
    const rxs = all.filter(() => r.chance(0.5));
    if (rxs.length === 0) rxs.push(all[0]);
    const port = r.chance(0.4);
    const names = [...new Set(['K+', 'Na+', 'Cl-', 'A-', ...rxs.flatMap(([, ...sp]) => sp), ...(port ? ['M+'] : [])])];
    for (const [, a, b, p] of rxs) mu0[p ?? b] = p ? mu0[a] + mu0[b] - RT * Math.log(r.log(-0.3, 2.5)) : mu0[a] - RT * Math.log(r.log(-1, 1));
    const n = r.pick([2, 3]), regions = [], interfaces = {};
    for (let q = 0; q < n; q++) {
      const c0 = {};
      for (const s of names) if (s !== 'Cl-') c0[s] = r.log(0.5, 1.9);
      const q0 = names.reduce((t, s) => t + (s === 'Cl-' ? 0 : zs[s] * c0[s]), 0);
      if (q0 < 4) c0['K+'] += 4 - q0;
      c0['Cl-'] = Math.max(q0, 4);
      regions.push({ name: `r${q}`, material: 'water', length: r.log(-5, -4.2), c0 });
      if (q > 0) interfaces[`r${q - 1}|r${q}`] = { phi: 'uncharged', species: Object.fromEntries(names.filter((s) => r.chance(0.35) && s !== 'Cl-').map((s) => [s, 'blocked'])) };
    }
    const salt = () => ({ 'K+': r.log(0.7, 1.9), 'Na+': r.log(0.7, 1.9) }), withCl = (c) => ({ ...c, 'Cl-': c['K+'] + c['Na+'] });
    // (2.0's bath lists every species that moves in its end material, or seals it: 1.x's bath held
    // the ones it left out back, silently, which is what sealed says)
    const sealed = (c) => names.filter((s) => c[s] === undefined);
    const far = r.pick(['bath', 'closed', 'K+']);
    const leftC = withCl(salt());
    const contacts = { left: bath(leftC, { reference: 'Cl-', V: 0, sealed: sealed(leftC) }) };
    if (far === 'bath') { const c = withCl(salt()); contacts.right = bath(c, { reference: 'Cl-', V: 0, sealed: sealed(c) }); }
    else contacts.right = far === 'closed' ? { phi: 'uncharged' } : { terminal: 'K+', species: { 'K+': 'equilibrium' }, phi: 'bulk', V: 0 };
    let ports;
    if (port) {
      const at = Math.floor(r.u(0, n)), area = r.log(4, 6), capacitance = r.chance(0.5) ? { C: r.u(0.1, 0.4), zeroCharge: 0 } : undefined;
      const x0 = regions.slice(0, at).reduce((s, g) => s + g.length, 0);
      ports = { el: { region: `r${at}`, window: [x0, x0 + regions[at].length], terminal: 'e-', I: 0, area, ...(capacitance && { capacitance }), reactions: [{ equation: 'M+ + e- = M(s)', fixed: { 'M(s)': 0 }, k0: r.log(-8, -5), alpha: 0.5 }] } };
    }
    const def = {
      T,
      species: [...names.map((name) => ({ name, z: zs[name], cRef: 1000 })), ...(port ? [{ name: 'e-', z: -1 }] : [])],
      materials: { water: { epsr: 0, species: Object.fromEntries(names.map((s) => [s, { D: D[s], mu0: mu0[s] }])) } },
      regions,
      interfaces,
      bulkReactions: rxs.map(([equation]) => ({ equation, kf: { water: r.log(-6, -3) } })),
      contacts,
      ...(ports && { ports }),
      grid: { hmin: 0.4e-6, hmax: 3e-6 },
    };
    const side = far === 'closed' ? 'left' : 'right';
    return {
      def,
      params: { names, reactions: rxs.map(([e]) => e), far, port: port && (ports.el.capacitance ? 'capacitance' : 'bare'), blocked: Object.values(interfaces).map((f) => Object.keys(f.species)) },
      // (sealed at the far end, the left is the only terminal anything passes: no series resistance there,
      // which 2.0 refuses as meaningless, its current 0 at any drive)
      plan: { side, V: far === 'closed' ? 0 : r.u(-0.05, 0.05), equilibrium: false, step: r.u(0.005, 0.03), t: r.log(-2, 1), relax: far === 'closed' && !port, relative: far === 'K+', noSeriesR: far === 'closed' },
    };
  },

  // Liquid junctions: two baths of the same salts in different proportions, the far one floating
  // (the junction's potential), strictly neutral or not; steady, and grown from a sharp boundary.
  junction(r) {
    const cations = ['H+', 'Li+', 'Na+', 'K+', 'Cu2+', 'Zn2+'], anions = ['Cl-', 'NO3-', 'SO42-'];
    const cs = [...new Set([r.pick(cations), r.pick(cations)])], as = [...new Set([r.pick(anions), ...(r.chance(0.3) ? [r.pick(anions)] : [])])];
    const names = [...cs, ...as], z = (n) => IONS[n].z;
    const side = () => {
      const c = {};
      for (const n of cs) c[n] = r.log(-3, 3);
      const plus = cs.reduce((t, n) => t + z(n) * c[n], 0), w = as.map(() => r.u(0.2, 1)), wz = as.reduce((t, n, k) => t + w[k] * -z(n), 0);
      as.forEach((n, k) => (c[n] = (plus * w[k]) / wz));
      return c;
    };
    const left = side(), right = side(), epsr = r.pick([0, 0, 78.3]), L = r.log(-5, -3);
    const minI = Math.min(...[left, right].map((c) => 0.5 * names.reduce((t, n) => t + z(n) * z(n) * c[n], 0)));
    const debye = Math.sqrt((Math.max(epsr, 1) * EPS0 * RT) / (2 * FARADAY * FARADAY * minI));
    const sharp = r.chance(0.5);
    const lib = water(names, epsr);
    const regions = sharp
      ? [{ name: 'a', material: 'water', length: L / 2, c0: { ...left } }, { name: 'b', material: 'water', length: L / 2, c0: { ...right } }]
      : [{ name: 'a', material: 'water', length: L, c0: Object.fromEntries(names.map((n) => [n, { x: [0, 0.45 * L, 0.55 * L, L], values: [left[n], left[n], right[n], right[n]] }])) }];
    const def = {
      T,
      library: [lib],
      regions,
      // (two regions of one strictly neutral material: 1.x joined them seamlessly; 2.0 asks what the
      // face between them is, here a Donnan face that passes everything, a free jump of φ)
      ...(sharp && epsr === 0 && { interfaces: { 'a|b': { phi: 'uncharged' } } }),
      contacts: { left: bath({ ...left }, { reference: as[0], V: 0 }), right: bath({ ...right }, { reference: as[0], I: 0 }) },
      grid: epsr > 0 ? { hmin: Math.min(debye / 3, L / 200), hmax: L / r.u(20, 80), ratio: 1.1 } : { hmin: L / r.u(400, 4000), hmax: L / r.u(20, 80), ratio: r.u(1.08, 1.2) },
    };
    return { def, params: { names, left, right, epsr, L, sharp }, plan: { side: 'left', floating: 'right', V: 0, equilibrium: false, step: 0, t: r.log(-2, 2), transientOnly: true } };
  },
};

// --- The laws the six above never name (bench/laws.js asks each law alone): hosts, membranes, an electrode's other kinetics and what sits on it, solutions that aren't
// ideal, mixtures, traps and Auger and graded gaps, electrodes through a window, flows; a slab, a wire or a sphere. Kept apart: the six's cases are known by number in four
// summaries, and these may grow. plan as above, and
//   area    the driven end's cross-section, m² (its currents are then totals: a check's floor, per m², times it)
//   cycle   a host's charge, hold and discharge: { I, of (its sites' charge, C), E(θ), low, high }
const F = FARADAY, VT = RT / F;
// a slab, or shells about a centre a third of the device's length away to ten times it; whole: from the axis or the centre itself
const round = (r, L, { whole = false } = {}) => {
  const type = r.pick(['planar', 'planar', 'planar', 'cylindrical', 'spherical', whole ? 'spherical' : 'profile']), r0 = whole ? 0 : L * r.log(-0.5, 1);
  if (type === 'profile') { const a0 = r.log(-8, -4), a1 = a0 * r.log(-1, 1), area = (x) => a0 + ((a1 - a0) * x) / L; return { geometry: { area: { x: [0, L], values: [a0, a1] } }, area, volume: (L * (a0 + a1)) / 2 }; }
  if (type === 'planar') return { area: (x) => 1 + 0 * x, volume: L };
  const ball = type === 'spherical', area = (x) => (ball ? 4 * Math.PI * (r0 + x) ** 2 : 2 * Math.PI * (r0 + x));
  return { geometry: { type, r0 }, area, volume: ball ? ((4 * Math.PI) / 3) * ((r0 + L) ** 3 - r0 ** 3) : Math.PI * ((r0 + L) ** 2 - r0 ** 2) };
};
const near = (r, c, by) => Object.fromEntries(Object.entries(c).map(([n, v]) => [n, v * r.log(-by, by)]));
// a salt's composition with one ion making up the charge
const balanced = (c, z, by) => { const rest = Object.entries(c).reduce((t, [n, v]) => (n === by ? t : t + z[n] * v), 0); return { ...c, [by]: -rest / z[by] }; };

export const wider = {
  // A particle or a film of a battery's electrode: its curve measured (5 to 200 points), or Frumkin's; charged through its skin.
  host(r) {
    const L = r.log(-6.3, -4.3), shape = round(r, L, { whole: true }), cMax = r.u(15e3, 50e3), x0 = r.u(0.05, 0.95), spread = r.log(1.5, 4), D = (L * L) / spread;
    const frumkin = r.chance(0.25), g = frumkin ? r.pick([0, r.u(-3.8, 0), r.u(0, 30)]) : 0, table = frumkin ? null : hostTable(r);
    const skin = L * r.log(-2.7, -1.3), face = shape.geometry ? [L - skin, L] : [0, skin], k0 = r.log(-7, -3);
    // its voltage against lithium: the curve through the points, bench/curves.js's own (or the isotherm)
    const E0 = 3.5, theta = (E) => E0 - VT * (Math.log(E / (1 - E)) + g * (E - 0.5)), E = table ? voltageOf(table, RT) : theta;
    const def = {
      T,
      species: [{ name: 'Li', z: 0 }, { name: 'e-', z: -1 }, { name: 'Li+', z: 1 }],
      materials: { host: { conductor: { species: 'e-', conductivity: r.log(-1, 3) }, inserted: { Li: { D, mu0: -E(0.5) * F - (frumkin ? RT * g * 0.5 : 0), cMax, ...(table ? { ocv: { x: table.x, E: table.E } } : { g }) } } } },
      ...(shape.geometry && { geometry: shape.geometry }),
      regions: [{ name: 'particle', material: 'host', length: L, c0: { Li: x0 * cMax } }],
      contacts: { right: { terminal: 'e-', species: { 'e-': 'equilibrium' }, V: E(x0) } },
      ports: { electrolyte: { region: 'particle', window: face, terminal: 'Li+', area: 1 / skin, V: 0, reactions: [{ equation: 'Li+ + e- = Li', k0, alpha: r.pick([0.5, r.u(0.3, 0.7)]) }] } },
      grid: { hmin: Math.min(skin / 2, L / r.u(80, 400)), hmax: L / r.u(20, 60), ratio: r.u(1.1, 1.25) },
    };
    const x1 = r.u(0.05, 0.95), of = F * cMax * shape.volume, hours = spread * r.log(-0.5, 1.5);
    return {
      def, params: { L, x0, frumkin, g, table: table && `${table.name}, ${table.x.length}`, k0, spread, geometry: shape.geometry?.type },
      plan: { side: 'right', V: E(x1) - E(x0), equilibrium: true, relative: true, noSteadyCurrent: true, noLoad: true, step: r.u(0.005, 0.05), t: spread * r.log(-3, 0), area: shape.area(L), cycle: { I: of / hours, of, E, low: E(0.98), high: E(0.02), cMax } },
    };
  },

  // A cell's membrane between two solutions: permeabilities, a pump, Hodgkin and Huxley's gates, ions that adsorb on it; its inside held, or sealed.
  membrane(r) {
    const z = { 'Na+': 1, 'K+': 1, 'Cl-': -1, 'A-': -1 }, names = Object.keys(z), Lo = r.log(-6, -4.5), Li = r.log(-6, -4.5), gated = r.chance(0.4), TT = gated ? 279.45 : r.u(280, 312), resolved = !gated && r.chance(0.3);
    const squid = r.chance(0.3), out = balanced(near(r, squid ? { 'Na+': 440, 'K+': 20, 'Cl-': 450 } : { 'Na+': 145, 'K+': 4, 'Cl-': 110 }, 0.2), z, 'A-'), inn = balanced(near(r, squid ? { 'Na+': 50, 'K+': 400, 'Cl-': 52 } : { 'Na+': 12, 'K+': 140, 'Cl-': 10 }, 0.2), z, 'A-');
    // (the impermeant anion makes up the charge; where it can't, some K⁺ more)
    for (const c of [out, inn]) if (!(c['A-'] > 1)) { c['K+'] += 1 - c['A-']; c['A-'] = 1; }
    const sealed = r.chance(0.4), epsr = resolved ? 75 : 0, sol = aqueous(['Na+', 'K+', 'Cl-'], { epsr, T: TT });
    sol.species.push({ name: 'A-', z: -1, cRef: 1000 }); sol.materials.water.species['A-'] = { D: r.log(-10.5, -9.3), mu0: 0 };
    const hh = gated ? hodgkinHuxley({ T: TT }) : null, links = gated ? hh.species : Object.fromEntries(['Na+', 'K+', 'Cl-'].map((n) => [n, { type: 'permeability', P: r.log(...{ 'Na+': [-10.5, -8], 'K+': [-9, -7], 'Cl-': [-10, -7.5] }[n]) }]));
    const pump = !gated && (sealed || r.chance(0.5)), ads = !gated && r.chance(0.3);
    const def = {
      T: TT, library: [sol],
      regions: [{ name: 'out', material: 'water', length: Lo, c0: out }, { name: 'in', material: 'water', length: Li, c0: inn }],
      interfaces: { 'out|in': {
        capacitance: { C: r.u(0.007, 0.02) }, ...(!resolved && { diffuse: { epsr: 75 } }),
        ...(gated && { gates: hh.gates, gating: { ...hh.gating, inside: 'in' } }),
        ...(ads && { inner: { left: { C: r.u(0.5, 2), adsorbates: { [r.pick(['Na+', 'K+', 'Cl-'])]: { mu0: r.u(-12e3, 5e3) + 0, sites: r.log(-7.5, -6), g: r.pick([0, r.u(-3, 8)]), k: r.log(-6, -2) } } } } }),
        ...(!gated && !ads && r.chance(0.25) && { sheetCharge: r.u(-0.03, 0.01) }),
        species: { ...links, 'A-': 'blocked' },
        ...(pump && { reactions: [{ equation: '3 Na+(in) + 2 K+(out) + ATP = 3 Na+(out) + 2 K+(in) + ADP', fixed: { ATP: r.u(40e3, 60e3), ADP: 0 }, saturating: { vmax: r.log(-8, -6), K: { 'Na+': r.u(5, 40), 'K+': r.u(0.5, 4) }, ...(r.chance(0.3) && { vmaxReverse: r.log(-9, -6) }) } }] }),
      } },
      contacts: { left: bath(out, { reference: 'phi', V: 0 }), ...(!sealed && { right: bath(inn, { reference: 'phi', V: r.u(-0.1, 0.02) }) }) },
      grid: resolved ? { hmin: 1e-10 * r.u(1, 3), hmax: Math.min(Lo, Li) / 15, ratio: r.u(1.15, 1.3) } : { hmin: 10e-9 * r.u(1, 5), hmax: Math.min(Lo, Li) / r.u(8, 20) },
    };
    if (ads) { const [[n, q]] = Object.entries(def.interfaces['out|in'].inner.left.adsorbates); q.mu0 += sol.materials.water.species[n].mu0; }
    return { def, params: { squid, sealed, gated, pump, ads, resolved, Lo, Li, TT }, plan: { side: sealed ? 'left' : 'right', V: sealed ? 0 : r.u(-0.1, 0.1), equilibrium: false, step: r.u(0.005, 0.06), t: r.log(-5, -1), transientOnly: sealed } };
  },

  // An electrode in a solution with both of a couple: Butler–Volmer's, Marcus's or a saturating rate; ions that adsorb, or a couple tethered to the metal; a wire or a ball.
  electrode(r) {
    const couple = r.pick(['iron', 'ferricyanide', 'ferrocene', 'quinone']), [ox, red, zo, n] = { iron: ['Fe3+', 'Fe2+', 3, 1], ferricyanide: ['Ox3-', 'Red4-', -3, 1], ferrocene: ['Fc+', 'Fc', 1, 1], quinone: ['Q', 'Q2-', 0, 2] }[couple];
    const z = { [ox]: zo, [red]: zo - n, 'K+': 1, 'Cl-': -1 }, L = r.log(-5.5, -3.5), shape = round(r, L), salt = r.log(1, 3), c = balanced({ [ox]: r.log(-1, 1), [red]: r.log(-1, 1), 'K+': salt, 'Cl-': salt }, z, zo < 0 || couple === 'quinone' ? 'K+' : 'Cl-');
    const resolved = r.chance(0.3), Dx = () => r.log(-9.4, -8.8), kinetics = r.pick(['bv', 'marcus', 'marcus', ...(resolved ? ['saturating', 'saturating'] : [])]), mu0 = Object.fromEntries(Object.keys(z).map((q) => [q, 0])), Estd = r.u(-0.1, 0.1);
    mu0[ox] = n * F * Estd;
    const k0 = r.log(-7, -2), rate = kinetics === 'marcus' ? { k0, lambda: r.u(4e4, 1.4e5) } : kinetics === 'saturating' ? { saturating: { vmax: r.log(-5, -1), K: { [ox]: r.log(-1, 2) } } } : { k0, alpha: r.u(0.3, 0.7) };
    const on = kinetics !== 'saturating' && !resolved ? r.pick(['nothing', 'ions', 'couple']) : 'nothing', fixed = r.chance(0.5) ? 0.2 : r.u(0.1, 0.5);
    // (a couple of its own on the sites, an anion's charge balancing its electron's)
    const tethered = on === 'couple' ? { surface: { Sr: { mu0: 0, capacity: r.log(-6.5, -5), theta0: r.u(0.2, 0.7) }, So: { mu0: r.u(-5e3, 5e3), capacity: 0, theta0: r.u(0.05, 0.25) } } } : {};
    if (on === 'couple') tethered.surface.So.capacity = tethered.surface.Sr.capacity;
    const def = {
      T, library: [metal('Pt')],
      species: Object.entries(z).map(([name, q]) => ({ name, z: q, cRef: 1000 })),
      materials: { water: { epsr: resolved ? 78.3 : 0, species: Object.fromEntries(Object.keys(z).map((q) => [q, { D: Dx(), mu0: mu0[q] }])) } },
      ...(shape.geometry && { geometry: shape.geometry }),
      regions: [{ name: 'Pt', material: 'Pt', length: Math.min(1e-6, L / 10) }, { name: 'sol', material: 'water', length: L, c0: { ...c } }],
      interfaces: { 'Pt|sol': {
        capacitance: { C: fixed, zeroCharge: n === 1 && on !== 'ions' && r.chance(0.3) ? { E: r.u(-0.3, 0.3), vs: { equation: `${ox} + e- = ${red}`, at: { [ox]: c[ox], [red]: c[red] } } } : r.u(-0.3, 0.3) }, ...(!resolved && { diffuse: { epsr: 78.3 } }), ...tethered,
        ...(on === 'ions' && { inner: { right: { C: r.u(0.3, 1.5), adsorbates: { 'Cl-': { mu0: r.u(-15e3, 5e3), sites: r.log(-6, -4.8), g: r.pick([0, r.u(-3, 12)]), k: r.log(-5, 0) } } } } }),
        reactions: [{ equation: `${ox} + ${n === 1 ? '' : `${n} `}e- = ${red}`, ...rate }, ...(on === 'couple' ? [{ equation: 'Sr + Cl- = So + e-', ...(r.chance(0.5) ? { k0: r.log(-6, -2) * tethered.surface.Sr.capacity * 1e5, alpha: 0.5 } : { k0: r.log(-6, -2) * tethered.surface.Sr.capacity * 1e5, lambda: r.u(4e4, 1.2e5) }) }] : [])],
      } },
      contacts: { left: ohmic({ carriers: ['e-'], V: 0 }), right: bath(c, { reference: 'Cl-', V: 0 }) },
    };
    if (n === 2 && kinetics === 'marcus') def.interfaces['Pt|sol'].reactions[0] = { equation: `${ox} + 2 e- = ${red}`, k0, alpha: 0.5 }; // (Marcus's is one electron)
    const ionic = 0.5 * Object.entries(z).reduce((t, [q, v]) => t + v * v * c[q], 0), debye = Math.sqrt((78.3 * EPS0 * RT) / (2 * F * F * ionic));
    def.grid = resolved ? { hmin: debye / r.u(3, 10), hmax: Math.max(L / r.u(20, 60), debye), ratio: r.u(1.1, 1.25) } : { hmin: Math.min(L / r.u(20, 40), Math.max(8 * debye, L / 800)), hmax: L / r.u(15, 40), ratio: r.u(1.1, 1.25) };
    return { def, params: { couple, c, L, resolved, kinetics, on, debye, epsr: resolved ? 78.3 : 0, geometry: shape.geometry }, plan: { side: 'left', V: r.u(-0.3, 0.3), equilibrium: true, relative: true, step: r.u(0.005, 0.1), t: r.log(-3, 1), area: shape.area(0), Ifrac: r.u(-0.8, 0.8) } };
  },

  // Solutions that aren't ideal: ions on a lattice against a plate, Debye and Hückel's between two baths, a solute with Redlich and Kister's excess.
  crowd(r) {
    const kind = r.pick(['lattice', 'lattice', 'debye', 'debye', 'kister']), zc = kind === 'debye' ? r.pick([1, 1, 2, 3]) : r.pick([1, 1, 2]), L = r.log(-7.5, -5), shape = round(r, L), drawn = r.log(...(kind === 'debye' ? [-1, zc > 1 ? 1.7 : 2] : [0, 3.3])), less = r.log(-1, 0);
    const solvent = kind === 'debye' ? r.pick([78.3, 78.3, 36, 25]) : 78.3, apart = r.pick([0, 3e-10, 4.5e-10, r.u(2e-10, 9e-10)]), Q = (F * F) / (solvent * EPS0 * RT);
    // (Debye and Hückel's, where its law has that composition: a third under its fold)
    let c1 = drawn;
    while (kind === 'debye' && !dhCompositionAdmissible([5, 2, Q, Q / (4 * Math.PI * AVOGADRO), apart, 1000, 1000, zc, -1], [1.5 * c1, 1.5 * zc * c1])) c1 /= 1.5;
    const far = c1 * less, plate = kind === 'lattice' ? r.chance(0.8) : r.chance(0.3), epsr = plate || r.chance(0.5) ? solvent : 0, salt = (v) => ({ 'M+': v, 'X-': zc * v, ...(kind === 'kister' && { S: r.u(0.05, 0.9) * 2e4 }) }), cMax = r.log(3.5, 4.5);
    let excess;
    do excess = Array.from({ length: r.pick([1, 2, 3]) }, () => r.u(-3, 0.9)); while (!(rkConvex(excess).least > 0.02));
    const statistics = kind === 'lattice' ? [{ type: 'lattice', species: ['M+', 'X-'], cMax }] : kind === 'debye' ? [{ type: 'debye-huckel', species: ['M+', 'X-'], ...(epsr === 0 && { epsr: solvent }), a: apart }] : [{ type: 'redlich-kister', species: ['S'], cMax: 2.2e4, A: excess.map((v) => v * RT) }];
    const near0 = salt(c1), away = salt(plate ? c1 : far), debye = Math.sqrt((solvent * EPS0 * RT) / (F * F * c1 * (zc * zc + zc)));
    const def = {
      T, species: [{ name: 'M+', z: zc, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, ...(kind === 'kister' ? [{ name: 'S', z: 0, cRef: 1000 }] : [])],
      materials: { water: { epsr, species: { 'M+': { D: r.log(-9.3, -8.7), mu0: 0 }, 'X-': { D: r.log(-9.3, -8.7), mu0: 0 }, ...(kind === 'kister' && { S: { D: r.log(-10, -9), mu0: 0 } }) }, statistics } },
      ...(shape.geometry && { geometry: shape.geometry }),
      regions: [{ name: 'sol', material: 'water', length: L, c0: { ...near0 } }],
      contacts: { left: bath(near0, { reference: 'X-', V: 0 }), right: plate ? { V: 0, capacitance: { C: r.log(-1.3, 0), zeroCharge: 0 } } : bath(away, { reference: 'X-', V: 0 }) },
      grid: epsr > 0 ? { hmin: (plate ? 0.1 : 0.3) * debye * r.u(0.3, 1), hmax: Math.max(L / r.u(20, 50), debye), ratio: r.u(1.1, 1.25) } : { hmin: L / 200, hmax: L / 25 },
    };
    return { def, params: { kind, zc, c1, far, plate, epsr, L, debye, statistics, names: ['M+', 'X-'] }, plan: { side: 'right', V: plate ? r.u(-1, 1) * (kind === 'lattice' ? 1.5 : kind === 'debye' ? 0.1 : 0.3) : r.u(-0.1, 0.1), equilibrium: plate, noSteadyCurrent: plate, step: r.u(0.005, 0.1), t: r.log(-6, -1), area: shape.area(L) } };
  },

  // Mixtures by Maxwell and Stefan: three gases between two compositions or sealed in a tube, and a battery's salt in its solvent between two lithium electrodes.
  mixture(r) {
    const gas = r.chance(0.5);
    if (gas) {
      const names = ['A', 'B', 'C'], total = r.u(20, 60), L = r.log(-4, -1), DD = { 'A|B': r.log(-5.3, -4), 'A|C': r.log(-5.3, -4), 'B|C': r.log(-5.3, -4) }, mix = () => { const w = names.map(() => r.log(-2, 0)), t = w.reduce((a, b) => a + b, 0); return Object.fromEntries(names.map((n, k) => [n, (total * w[k]) / t])); };
      const ends = r.pick(['open', 'tube', 'sealed']), [a, b] = [mix(), mix()], hold = (c, some = names) => ({ species: Object.fromEntries(names.map((n) => [n, some.includes(n) ? { type: 'equilibrium', mu: RT * Math.log(c[n]) } : 'blocked'])) });
      // (Duncan and Toor's two bulbs are the sealed one: a step of composition, and the three relaxing)
      const c0 = ends === 'sealed' ? Object.fromEntries(names.map((n) => [n, { x: [0, 0.48 * L, 0.52 * L, L], values: [a[n], a[n], b[n], b[n]] }])) : { ...a };
      if (ends !== 'sealed') delete c0.C;
      const slowest = Math.min(...Object.values(DD));
      return {
        def: { T, species: names.map((name) => ({ name, z: 0, cRef: 1 })), materials: { gas: { epsr: 0, species: Object.fromEntries(names.map((n) => [n, { mu0: 0 }])), maxwellStefan: { closure: { total }, D: DD } } }, regions: [{ name: 'tube', material: 'gas', length: L, c0 }], contacts: ends === 'sealed' ? {} : { left: hold(a, ends === 'tube' ? ['A'] : names), right: hold(b) }, grid: { hmin: L / r.u(40, 100), hmax: L / r.u(15, 30) } },
        params: { gas, ends, total, L, DD }, plan: { side: 'left', V: 0, transientOnly: true, t: ((L * L) / slowest) * r.log(-2, 0.5) },
      };
    }
    const c0 = r.log(2, 3.2), L = r.log(-5, -3.7), cS = r.u(8e3, 15e3), vS = 1 / cS, vm = r.pick([0, r.u(2e-5, 1e-4)]), D0 = r.log(-10.5, -9.3), end = { V: 0, terminal: 'Li+', species: { 'Li+': 'equilibrium', 'X-': 'blocked', S: 'blocked' }, phi: 'bulk' };
    const def = {
      T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': vm, S: vS }, ...(r.chance(0.3) && { solvent: 'S' }) }, D: { 'Li+|S': D0, 'X-|S': D0 * r.log(0, 0.6), 'Li+|X-': D0 * r.log(-1.5, 0) } } } },
      regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': c0, 'X-': c0 } }], contacts: { left: structuredClone(end), right: structuredClone(end) }, grid: { hmin: L / r.u(60, 200), hmax: L / r.u(20, 40) },
    };
    return { def, params: { gas, c0, L, cS, vm, D0 }, plan: { side: 'right', V: r.u(-0.06, 0.06), equilibrium: true, step: r.u(0.002, 0.05), t: ((L * L) / D0) * r.log(-2, 0) } };
  },

  // A cell with what real ones have: traps, Shockley, Read and Hall's and Auger's recombination, Fermi and Dirac's carriers, a gap graded through a layer; lit; flat, or a wire's core and shell.
  graded(r) {
    const mat = r.pick(['Si', 'Si', 'GaAs']), lib = semiconductor(mat), sp = lib.materials[mat].species, trapped = r.chance(0.4), Nt = units.perCm3(r.log(13, 16)), tau = r.log(-9, -5.5), ni = Math.sqrt(sp['e-'].cRef * sp['h+'].cRef * Math.exp(-(sp['e-'].mu0 + sp['h+'].mu0) / RT));
    const t = trapped ? trap(lib, { density: Nt, tauN: tau, tauP: tau * r.log(-1, 1), n1: ni * r.log(-4, 4), charge: r.pick(['acceptor', 'donor']) }) : null, n = r.pick([2, 2, 3]), regions = [], first = r.chance(0.5);
    let x = 0;
    for (let k = 0; k < n; k++) {
      const donor = (k % 2 === 0) === first, flat = units.perCm3(r.log(15.5, 19.3)), length = r.log(-7.2, -5.5), N = !trapped && r.chance(0.25) ? { x: [x, x + length], values: [flat, flat * r.log(-1.5, 0.5)] } : flat, dope = k === 1 && n === 3 && r.chance(0.4) ? {} : donor ? { donors: N } : { acceptors: N };
      // (its gap wider or narrower toward one end by up to 0.3 eV, split between the bands as it falls)
      const widen = r.chance(0.4) ? units.eV(r.u(-0.1, 0.3)) : 0, part = r.u(0, 1), from = x;
      regions.push({ name: `L${k}`, material: mat, length, ...dope, ...(t && { c0: trapC0(t, dope) }),
        ...(widen && { grade: { species: { 'e-': { ...(r.chance(0.3) && { D: { x: [from, from + length], values: [sp['e-'].D, sp['e-'].D * r.log(-1, 0)] }, cRef: { x: [from, from + length], values: [sp['e-'].cRef, sp['e-'].cRef * r.log(-0.5, 0.5)] } }), mu0: { x: [from, from + length], values: [sp['e-'].mu0, sp['e-'].mu0 + part * widen] } }, 'h+': { mu0: { x: [from, from + length], values: [sp['h+'].mu0, sp['h+'].mu0 + (1 - part) * widen] } } }, ...(r.chance(0.3) && { epsr: { x: [from, from + length], values: [lib.materials[mat].epsr, lib.materials[mat].epsr * r.u(0.8, 1.2)] } }) } }) });
      x += length;
    }
    const faces = {};
    for (let k = 1; k < n; k++) faces[`L${k - 1}|L${k}`] = { ...(r.chance(0.2) ? { step: { species: 'e-', value: 0 } } : { dipole: 0 }) };
    // (beside a trap's states, which the contact doesn't hold, its φ is pinned where the end is neutral)
    const contact = () => { const pinned = { phi: { type: 'pinned', zeroCharge: 'neutral' } }; return r.chance(0.2) ? { ...ohmic({ V: 0 }), ...pinned, species: { 'e-': { type: 'velocity', v: r.log(1, 5) }, 'h+': { type: 'velocity', v: r.log(1, 5), offset: 0 } } } : { ...ohmic({ V: 0 }), ...(t && pinned) }; }, pair = 'e- + h+ = 0', auger = r.chance(0.6), library = [t ? t.library : lib], lit = r.chance(0.35), dense = !lit && r.chance(0.7), shape = round(r, x);
    if (dense) library[0].materials[mat] = { ...library[0].materials[mat], statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'], ...(r.chance(0.2) && { order: 0 }) }] };
    const def = {
      T, library, regions, interfaces: faces, ...(shape.geometry && { geometry: shape.geometry }),
      contacts: { left: contact(), right: contact() },
      bulkReactions: [...(t ? t.bulkReactions : [{ equation: pair, srh: { [mat]: { tauN: tau, tauP: tau * r.log(-1, 1), ...(r.chance(0.5) && { n1: ni * r.log(-4, 4) }) } } }]), ...(auger ? [{ equation: pair, auger: { [mat]: { Cn: 1.0e5 * r.log(-0.5, 0.5), Cp: 3.6e4 * r.log(-0.5, 0.5) } } }] : [])],
      ...(lit && !shape.geometry && { light: { sun: { material: mat, flux: r.log(-4.5, -2.5), alpha: r.log(4.5, 6.5), to: x, ...(r.chance(0.3) && { toward: '-x' }) }, ...(r.chance(0.3) && { lamp: { material: mat, rate: r.log(1, 4), from: 0.2 * x, to: 0.6 * x } }) } }),
      grid: { hmin: r.log(-9.7, -9), hmax: x / r.u(25, 80), ratio: r.u(1.1, 1.2) },
    };
    return { def, params: { mat, trapped, Nt, tau, auger, lit: !!def.light, layers: regions.map((q) => [q.length, q.donors, q.acceptors, !!q.grade]), statistics: !!library[0].materials[mat].statistics, geometry: shape.geometry }, plan: { side: 'right', V: r.u(-1, 0.6) * (regions.at(-1).donors ? -1 : 1), equilibrium: !def.light, step: r.u(0.05, 0.3), t: r.log(-9, -6), openCircuit: !!def.light, area: shape.area(x) } };
  },

  // Electrodes through a window of a film: iron passivating under a drop, hydrogen made on adsorbed hydrogen; and an axon, its membrane all along it.
  porous(r) {
    if (r.chance(0.35)) {
      const TT = 291.65, a = r.log(-6, -3.6), area = 2 / a, hh = hodgkinHuxley({ T: TT, area }), sol = aqueous(['Na+', 'K+', 'Cl-'], { epsr: 0, T: TT }), inside = { 'Na+': 50, 'K+': 400, 'Cl-': 40, 'A-': 410 }, E = { 'Na+': 0.05, 'K+': -0.077, 'Cl-': -0.054387 }, zs = { 'Na+': 1, 'K+': 1, 'Cl-': -1 };
      sol.species.push({ name: 'A-', z: -1, cRef: 1000 }); sol.materials.water.species['A-'] = { D: 0, mu0: 0 };
      const sea = Object.fromEntries(Object.keys(E).map((q) => [q, inside[q] * Math.exp((zs[q] * E[q] * F) / (GAS_CONSTANT * TT))])), L = r.log(-2.7, -1.5);
      const def = { T: TT, library: [sol], regions: [{ name: 'axon', material: 'water', length: L, c0: inside }], ports: { membrane: { region: 'axon', V: 0, area, capacitance: { C: 0.01, zeroCharge: 0 }, bath: { c: sea, reference: 'phi' }, gates: hh.gates, species: hh.species } }, contacts: { left: bath(inside, { reference: 'phi', V: -0.065 }) }, grid: { hmin: L / 30, hmax: L / 30 } };
      return { def, params: { axon: true, a, L }, plan: { side: 'left', V: 0, transientOnly: true, t: r.log(-4, -2.3) } };
    }
    const iron = r.chance(0.5), L = r.log(-4.7, -3.5), names = iron ? ['Na+', 'Cl-', 'H+', 'OH-', 'Fe2+'] : ['Na+', 'ClO4-', 'H+'], sol = aqueous(names, { epsr: 0, T, D: { 'H+': IONS['H+'].D, ...(iron && { 'OH-': IONS['OH-'].D }) } }), pH = iron ? r.u(6, 9) : r.u(0, 4), area = 1 / L, C = r.chance(0.6) ? { capacitance: { C: r.u(0.1, 0.4), zeroCharge: r.u(-0.3, 0.3) } } : {};
    const h = 1000 * 10 ** -pH, anion = iron ? 'Cl-' : 'ClO4-', salt = r.log(0, 3), c = { 'Na+': salt, [anion]: salt, 'H+': h };
    if (iron) { c['OH-'] = (1000 * 1e-14 * 1000) / h; c['Fe2+'] = r.log(-5, -2); c[anion] = salt + h + 2 * c['Fe2+'] - c['OH-']; if (!(c[anion] > 0)) { c['Na+'] += c['OH-']; c[anion] = c['Na+'] + h + 2 * c['Fe2+'] - c['OH-']; } } else c[anion] = salt + h;
    const dG = units.eV(r.u(-0.25, 0.25)), sites = r.log(-5.3, -4.5);
    const port = iron
      ? { surface: { 'Fe(OH)2': { mu0: -490e3 + r.u(-15e3, 15e3), capacity: sites, theta0: 1e-4 } }, reactions: [{ equation: 'Fe2+ + 2 e- = Fe(s)', fixed: { 'Fe(s)': 0 }, k0: r.log(-7, -4), alpha: 0.5, bare: true }, { equation: 'Fe(s) + 2 OH- = Fe(OH)2 + 2 e-', fixed: { 'Fe(s)': 0 }, k0: r.log(-6, -3), alpha: 0.5 }] }
      : { surface: { Hads: { mu0: dG, capacity: sites, theta0: 1e-3 } }, reactions: [{ equation: 'H+ + e- = Hads', k0: r.log(-6, -1), ...(r.chance(0.3) ? { lambda: r.u(4e4, 1.2e5) } : { alpha: 0.5 }) }, ...(r.chance(0.7) ? [{ equation: 'Hads + H+ + e- = H2', fixed: { H2: 0 }, k0: r.log(-7, -2), alpha: 0.5 }] : []), { equation: '2 Hads = H2', fixed: { H2: 0 }, k0: r.log(-8, -3) }] };
    const def = {
      T, library: [sol], species: [{ name: 'e-', z: -1 }], regions: [{ name: 'film', material: 'water', length: L, c0: { ...c } }],
      ports: { metal: { region: 'film', window: r.chance(0.5) ? [0, L] : [0, L / 3], terminal: 'e-', V: 0, area, ...C, ...port } },
      contacts: { right: bath(c, { reference: anion, V: 0 }) }, ...(iron && { bulkReactions: [{ equation: 'H+ + OH- = H2O(l)', fixed: { 'H2O(l)': H2Omu }, kf: { water: 1e8 * r.log(-3, 0) } }] }),
      grid: { hmin: L / r.u(60, 200), hmax: L / r.u(15, 30) },
    };
    return { def, params: { iron, pH, salt, L, dG, sites, layer: !!C.capacitance }, plan: { side: 'metal', V: r.u(-0.3, 0.3), equilibrium: false, relative: true, step: r.u(0.005, 0.1), t: r.log(-3, 1) } };
  },

  // A solution carried past (or through) a membrane and stirred: a salt, a trace and a neutral solute between two baths, Péclet numbers to 50.
  flow(r) {
    const z = { 'Na+': 1, 'Ca2+': 2, 'Cl-': -1, G: 0 }, names = Object.keys(z), L = r.log(-5.5, -3.3), mix = () => balanced({ 'Na+': r.log(0, 3), 'Ca2+': r.log(-2, 1.5), 'Cl-': 0, G: r.log(-1, 2) }, z, 'Cl-'), [a, b] = [mix(), mix()], D = { 'Na+': 1.33e-9, 'Ca2+': 0.79e-9, 'Cl-': 2.03e-9, G: 0.67e-9 }, v = ((r.chance(0.5) ? 1 : -1) * r.log(-1, 1.7) * 1e-9) / L, stirred = r.chance(0.4), split = r.chance(0.4), epsr = r.chance(0.25) && L < 3e-5 ? 78.3 : 0;
    const region = (name, length, q) => ({ name, material: 'water', length, c0: { ...q }, velocity: v, ...(stirred && r.chance(0.7) && { mixing: r.log(-10, -7) }) });
    const def = {
      T, species: names.map((name) => ({ name, z: z[name], cRef: 1000 })), materials: { water: { epsr, species: Object.fromEntries(names.map((n) => [n, { D: D[n], mu0: 0 }])) } },
      regions: split ? [region('a', L / 2, a), region('b', L / 2, b)] : [region('a', L, a)],
      ...(split && { interfaces: { 'a|b': { ...(epsr === 0 && { phi: 'uncharged' }), ...(r.chance(0.6) && { species: { [r.pick(names)]: 'blocked' } }) } } }),
      contacts: { left: bath(a, { reference: 'Cl-', V: 0 }), right: bath(b, { reference: 'Cl-', V: 0 }) },
      grid: epsr > 0 ? { hmin: 1e-10 * r.u(1, 3), hmax: L / 30, ratio: 1.2 } : { hmin: L / r.u(200, 1000), hmax: L / r.u(25, 60) },
    };
    return { def, params: { v, Pe: (v * L) / 1e-9, stirred, split, epsr, L, a, b }, plan: { side: 'right', V: r.u(-0.1, 0.1), equilibrium: false, step: r.u(0.005, 0.05), t: ((L * L) / 1e-9) * r.log(-3, 0) } };
  },
};
const H2Omu = -237140; // (25 °C's, at 300 K: named apart, so that it isn't moved to the device's T and the saved cases stay what they were)
// a table the definition takes (bench/curves.js: one with a flat stretch is refused, and is given some of the ideal solution's slope, as the refusal says)
function hostTable(r) {
  for (;;) {
    const t = TABLES[r.pick(Object.keys(TABLES))](r), V = (x) => VT * Math.log(x / (1 - x));
    for (const a of [0, 0.1, 0.3, 1]) { const E = t.E.map((v, k) => v - a * V(t.x[k])); try { ocvTable({ x: t.x, E }, -E[E.length >> 1] * F, RT, 'ocv', (m) => { throw new Error(m); }); return { name: t.name, x: t.x, E }; } catch { /* more of it */ } }
  }
}
