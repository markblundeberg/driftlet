// stress's devices: 1.x's bench/stress.js's six families (semiconductor stacks, MOS capacitors, electrolyte
// cells, electrodes with face reactions, complexing solutions, liquid junctions), written as 2.0
// definitions. Each family draws from the seeded generator in 1.x's order, draw for draw, so case k of
// a family here is case k of 1.x's: the same device, spelled for 2.0 (tools that compare the two
// versions rely on it). Where 2.0 writes a thing otherwise (light as a source, a capacitive face's capacitance,
// a contact's options object) the draw that set it in 1.x sets it here. An electrode's analytic
// diffuse layer can require a wider edge cell than the draw gave it.
//
// families[name](r) → { def, params, plan }: plan says what stress does with the device (bench/stress.js).
import { EPS0, FARADAY, GAS_CONSTANT, units } from '../src/index.js';
import { DEFAULTS as GRID_DEFAULTS } from '../src/grid.js';
import { ohmic, bath, aqueous, semiconductor, metal, half, vacuumZeroCharge, IONS } from '../src/kit.js';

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
