// Devices with no steady state, on purpose, each with films behind a barrier and slow reactions in it, so that a solve meets
// parts that don't balance on its way to refusing. Each draw(r) → { def, call }:
//   limit    a binary salt held past its closed-form limiting current, z·F·D·(1 + z/z')·2c/L, 1.3 to 5 times
//   made     a lamp makes a species in sealed films, and nothing takes any out: the sealed total grows for ever
//   half     a lamp makes a pair of ions; the cation can leave by the contacts, the anion can't
//   holes    lit silicon without recombination, its holes blocked at both contacts
//   starved  two lamps in sealed films: more made still, at two places
import { FARADAY, GAS_CONSTANT } from '../src/index.js';
import { semiconductor } from '../src/kit.js';

const T = 298.15, RT = GAS_CONSTANT * T, F = FARADAY, sp = { D: 1e-9, mu0: 0, cRef: 1000 };
const slow = (r) => r.log(-35, -8), fast = (r) => r.log(-4, 0);
export const endless = {
  limit(r) {
    const c = r.log(0, 3), L = r.log(-6, -4), z = r.pick([1, 2]), D = r.log(-11, -9), Dx = r.log(-11, -9), over = r.u(1.3, 5) * r.pick([1, -1]), I = over * (z * F * D * (1 + z) * 2 * c) / L, H = r.u(40, 120), bars = r.chance(0.7);
    const names = { 'M+': { D, mu0: 0, cRef: 1000 }, X: { D: Dx, mu0: 0, cRef: 1000 }, A: sp, B: sp, C: sp }, up = { ...names, B: { ...sp, mu0: H * RT }, C: { ...sp, mu0: H * RT } }, c0 = { 'M+': c, X: z * c, A: 1, B: 0.5, C: 0.5 }, cb = { ...c0, B: 0.5 * Math.exp(-H), C: 0.5 * Math.exp(-H) };
    const el = (mu) => ({ phi: 'bulk', terminal: 'M+', species: { 'M+': 'equilibrium', X: 'blocked', A: { type: 'equilibrium', mu: mu * RT } } });
    const reg = bars ? [['f0', L / 3, c0], ['bar', L / 3, cb], ['f1', L / 3, c0]] : [['f0', L, c0]];
    return { def: { T, species: [{ name: 'M+', z }, { name: 'X', z: -1 }, ...['A', 'B', 'C'].map((name) => ({ name, z: 0 }))], materials: { f0: { epsr: 0, species: names }, bar: { epsr: 0, species: up }, f1: { epsr: 0, species: names } },
      regions: reg.map(([name, length, c0]) => ({ name, material: name, length, c0 })), interfaces: Array(reg.length - 1).fill({}), bulkReactions: [['A = B', slow(r), fast(r)], ['A = C', slow(r), fast(r)], ['B = C', fast(r), fast(r)]].map(([equation, a, b]) => ({ equation, kf: { f0: a, f1: b } })),
      contacts: { left: { ...el(-5), V: 0 }, right: { ...el(-6), V: 0 } }, grid: { hmin: L / 400, hmax: L / 60 } }, call: { I: { right: I } }, over };
  },
  made(r) {
    const H = r.u(30, 120), L = () => r.log(-7.5, -6.3), up = { ...sp, mu0: H * RT }, film = { epsr: 0, species: { A: sp, B: sp, C: sp } }, c0 = { A: 1, B: 0.5, C: 0.5 };
    const regions = [['f0', L(), c0], ['bar', L(), { A: 1, B: 0.5 * Math.exp(-H), C: 0.5 * Math.exp(-H) }], ['f1', L(), c0]].map(([name, length, c0]) => ({ name, material: name, length, c0 })), G = r.log(-30, 2);
    return { def: { T, species: ['A', 'B', 'C'].map((name) => ({ name, z: 0 })), materials: { f0: film, bar: { epsr: 0, species: { A: sp, B: up, C: up } }, f1: film }, regions, interfaces: Array(2).fill({}),
      bulkReactions: [['A = B', slow(r), fast(r)], ['A = C', slow(r), fast(r)], ['B = C', fast(r), fast(r)]].map(([equation, a, b]) => ({ equation, kf: { f0: a, f1: b } })), contacts: {}, light: { lamp: { material: r.pick(['f0', 'f1']), rate: G, makes: r.pick(['B', 'C', 'A']) } } }, call: {} };
  },
  half(r) {
    const H = r.u(30, 120), c = r.log(-1, 2), G = r.log(-25, 3), el = { V: 0, terminal: 'M+', phi: { type: 'pinned', zeroCharge: 0 }, species: { 'M+': 'equilibrium', X: 'blocked', A: 'blocked', B: 'blocked' } }, film = { epsr: 10, species: { 'M+': sp, X: sp, A: sp, B: sp } }, up = { ...sp, mu0: H * RT }, L = () => r.log(-7.3, -6);
    return { def: { T, species: [{ name: 'M+', z: 1 }, { name: 'X', z: -1 }, { name: 'A', z: 0 }, { name: 'B', z: 0 }], materials: { f0: film, bar: { ...film, species: { ...film.species, B: up } }, f1: film },
      regions: ['f0', 'bar', 'f1'].map((name) => ({ name, material: name, length: L(), c0: { 'M+': c, X: c, A: 1, B: name === 'bar' ? Math.exp(-H) : 1 } })), interfaces: Array(2).fill({ dipole: 0 }), bulkReactions: [{ equation: 'A = B', kf: { f0: slow(r), f1: fast(r) } }],
      contacts: { left: el, right: { ...el } }, light: { lamp: { material: r.pick(['f0', 'f1']), rate: G, makes: 'M+ + X' } } }, call: {} };
  },
  holes(r) {
    const N = r.log(20, 23.5) / 6.02214076e23, d = r.pick(['donors', 'acceptors']), el = { V: 0, terminal: 'e-', phi: { type: 'pinned', zeroCharge: 0 }, species: { 'e-': 'equilibrium', 'h+': 'blocked' } };
    return { def: { T: 300, library: [semiconductor('Si')], regions: [{ name: 'a', material: 'Si', length: r.log(-7, -5.5), donors: N }, ...(r.chance(0.5) ? [{ name: 'b', material: 'Si', length: r.log(-7, -5.5), [d]: N / 10 }] : [])], contacts: { left: el, right: { ...el } }, light: { sun: { material: 'Si', rate: r.log(-12, 3) } } }, call: {} };
  },
};
endless.starved = (r) => { const x = endless.made(r); const s = r.u(0.05, 0.9); x.def.light.drain = { material: 'f1', rate: x.def.light.lamp.rate * s, makes: 'B' }; return x; };
