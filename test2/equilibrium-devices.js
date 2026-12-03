// The equilibrium claim's devices (test2/equilibrium-claim.test.js), one per feature, each at an
// equilibrium (every terminal's level that of every species it can pass, or open-circuit at its rest
// potential) on a coarse admitted mesh, with a third terminal where the definition allows one (a
// port: a conductance on a species, at that species' level, and a capacitance), since with two
// terminals Kirchhoff and the gauge make Y symmetric whatever the physics. Each entry: { def, omegas }
// (omegas without 0 where a terminal's DC current is 0 by structure, a blocked face or a conserved
// coverage: impedance refuses an unresolvable zero there, rightly).
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';
import { saltCell } from './diffuse-fixtures.js';
import * as hh from './hh-fixtures.js';
import * as mfx from './marcus-fixtures.js';
import { bathCell } from './inner-fixtures.js';
import { trapped } from './recombination-fixtures.js';

const T = 298.15, RT = GAS_CONSTANT * T, VT = RT / F;
export const OMEGAS = [0, ...[-2, 0, 2, 4, 6, 8, 10, 12].map((k) => 10 ** k)];
const AC = OMEGAS.slice(1);

// a port in a window of a region: a conductance on one species at its level there (V + offset), and a
// capacitance (an electrode of area per volume)
const port = ({ name = 'mid', region, from, to, V = 0, species, offset, G = 1e3, C = 0.1, area = 1e6 }) => ({
  name, region, from, to, V, ...(species && { terminal: species, species: { [species]: { type: 'conductance', G } }, ...(offset !== undefined && { offset }) }),
  ...(C && { capacitance: { C, zeroCharge: 0 }, area }),
});
// the open-circuit (rest) voltage of a terminal: the device solved with I = 0 there
function rest(def, name) {
  const held = (t) => ({ ...t, V: undefined, I: 0 });
  const d = name === 'left' || name === 'right' ? { ...def, contacts: { ...def.contacts, [name]: held(def.contacts[name]) } } : { ...def, ports: def.ports.map((p) => (p.name === name ? held(p) : p)) };
  const m = compile(d), s = solve(m, null);
  if (!s.ok) throw new Error(`rest at ${name}: ${s.reason}`);
  return solution(m, s.state).terminals[name].V;
}
const atRest = (def, name) => {
  const V = rest(def, name);
  const at = ({ I: _, ...t }) => ({ ...t, V });
  return name === 'left' || name === 'right' ? { ...def, contacts: { ...def.contacts, [name]: at(def.contacts[name]) } } : { ...def, ports: def.ports.map((p) => (p.name === name ? at(p) : p)) };
};

// Pt | ferri/ferro in KCl | a bath, the couple at its c_ref with μ° 0 and held at offset 0, the metal at
// 0 V: every level the reaction reads is 0, its affinity 0 bitwise (r̄ = 0 exactly: where draw.js's
// shortcut once returned the undrawn slope, 91f8654). The face capacitive, its layer analytic (drawn)
function drawnCell(kin) {
  const sp = (D) => ({ D, mu0: 0 });
  return {
    T, species: [{ name: 'ferri', z: -3, cRef: 1 }, { name: 'ferro', z: -4, cRef: 1 }, { name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }],
    materials: { water: { epsr: 0, species: { ferri: sp(7e-10), ferro: sp(7e-10), 'K+': sp(2e-9), 'Cl-': sp(2e-9) } }, Pt: mfx.metal() },
    regions: [{ material: 'Pt', length: 1e-6 }, { name: 'sol', material: 'water', length: 1e-5, c0: { ferri: 1, ferro: 1, 'K+': 107, 'Cl-': 100 } }],
    interfaces: [{ phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0.1, diffuse: { epsr: 78.3 }, reactions: [{ equation: 'ferri + e- = ferro', k0: 1e-3, ...kin }] }],
    contacts: { left: mfx.held(0), right: { V: 0, terminal: 'ferri', phi: 'bulk', species: { ferri: { type: 'equilibrium', offset: 0 }, ferro: { type: 'equilibrium', offset: 0 }, 'K+': { type: 'equilibrium', offset: VT * Math.log(0.107) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(0.1) } } } },
    grid: { hmin: 2e-7, hmax: 1e-6 },
    ports: [port({ region: 'sol', from: 3e-6, to: 6e-6, area: 1e5 })],
  };
}

export function claimDevices() {
  const out = {};
  // ideal Scharfetter–Gummel carriers: the p-n diode, a port on the n side's electrons; on two meshes
  const diode = (grid) => ({ ...fx.diode(), grid, ports: [port({ region: 'n', from: 0.5e-6, to: 1.5e-6, species: 'e-', G: 1e7 })] });
  out['ideal semiconductor: p-n diode, a port on n (coarse, uniform)'] = { def: diode({ hmin: 2e-7, hmax: 2e-7 }) };
  out['ideal semiconductor: p-n diode, a port on n (graded)'] = { def: diode({ hmin: 5e-9, hmax: 4e-7, ratio: 1.4 }) };
  // Fermi–Dirac carriers: a degenerate n⁺ | n junction (statistics.test.js's), a port on n
  {
    const NC = 2.8e25 / 6.02214076e23, NV = 2.65e25 / 6.02214076e23;
    const hold = { V: 0, terminal: 'e-', species: { 'e-': 'equilibrium', 'h+': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' };
    out['Fermi–Dirac: a degenerate n⁺ | n junction, a port on n'] = { def: {
      T: 300, species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
      materials: { si: { epsr: 11.7, species: { 'e-': { D: 3.6e-3, mu0: 0, cRef: NC }, 'h+': { D: 1.2e-3, mu0: 1.12 * F, cRef: NV } }, statistics: [{ type: 'fermi-dirac', species: ['e-', 'h+'] }] } },
      regions: [{ material: 'si', length: 2e-7, fixedCharge: F * 3 * NC }, { name: 'n', material: 'si', length: 2e-7, fixedCharge: F * 0.01 * NC }],
      interfaces: [{ dipole: 0 }], contacts: { left: hold, right: hold }, grid: { hmin: 2e-9, hmax: 2e-8, ratio: 1.3 },
      ports: [port({ region: 'n', from: 1e-7, to: 1.5e-7, species: 'e-', G: 1e9 })],
    } };
  }
  // a charged well behind barriers (faces of dipole 0, μ° steps), at rest between its two contacts
  out['barriers: the charged well, B = 8, both contacts at 0'] = { def: (() => { const d = fx.chargedWell(8); return { ...d, contacts: { ...d.contacts, right: { ...d.contacts.right, V: 0 } }, grid: { hmin: 5e-9, hmax: 2e-8 } }; })() };
  // neutral isomers A ⇌ B between pinned plates, at 0.1 V (no charge moves: equilibrium at any V)
  out['a neutral bulk reaction: isomers between pinned plates at 0.1 V'] = { def: { ...fx.isomers(), grid: { hmin: 1e-7, hmax: 2e-7 } } };
  // diffuse layers: the blocking salt cell, its layers analytic (ε = 0) and resolved, a port each side
  // (ω = 0 left out: across the face only the field couples {left, pa} to {right, pb}, 0 at an
  // equilibrium but not by structure, so impedance refuses it naming that: equilibrium-edges.test.js)
  const ports2 = (V) => [port({ name: 'pa', region: 'a', from: 0.3e-6, to: 0.7e-6, species: 'Na+', offset: VT * Math.log(0.01) }), port({ name: 'pb', region: 'b', from: 0.3e-6, to: 0.7e-6, V, species: 'Na+', offset: VT * Math.log(0.01) })];
  out['a diffuse layer, analytic: the blocking salt cell at 0.1 V'] = { def: { ...saltCell({ V: 0.1, grid: { hmin: 1e-7, hmax: 2e-7 } }), ports: ports2(0.1) }, omegas: AC };
  out['a diffuse layer, resolved: the blocking salt cell at 0.1 V'] = { def: { ...saltCell({ V: 0.1, analytic: false, grid: { hmin: 5e-9, hmax: 1e-7, ratio: 1.3 } }), ports: ports2(0.1) }, omegas: AC };
  // an inner plane with an adsorbate (inner-fixtures' bath cell), blocking, at 0.05 V
  out['adsorption on an inner plane: Cl⁻ on Pt at 0.05 V'] = { def: bathCell(0.05, { ads: { species: 'Cl-', mu0: -10e3, sites: 1e-5, g: 0, k: 1e3 }, grid: { hmin: 2e-7, hmax: 1e-6 } }) };
  // Debye–Hückel: NaCl 100 mol/m³, resolved, a bath left, a capacitive plate right
  out['Debye–Hückel: NaCl between a bath and a plate at 0.05 V'] = { def: {
    T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
    materials: { w: { epsr: 78.3, species: { 'Na+': { D: 1e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } }, statistics: [{ type: 'debye-huckel', species: ['Na+', 'Cl-'], a: 4e-10 }] } },
    regions: [{ name: 'w', material: 'w', length: 1e-6, c0: { 'Na+': 100, 'Cl-': 100 }, grid: { hmin: 5e-9, hmax: 1e-7, ratio: 1.3 } }],
    contacts: { left: { V: 0, terminal: 'Cl-', phi: 'bulk', species: { 'Na+': { type: 'equilibrium', offset: 2 * VT * Math.log(0.1) }, 'Cl-': { type: 'equilibrium', offset: 0 } } }, right: { V: 0.05, phi: { type: 'capacitive', C: 0.2 }, zeroCharge: 0 } },
    ports: [port({ region: 'w', from: 0.3e-6, to: 0.6e-6, species: 'Cl-' })],
  } };
  // Maxwell–Stefan: Li⁺ X⁻ in a solvent S (stefan.test.js's electrolyte, Đ₊₋ cross friction), Li⁺ held at
  // the left, both ions at the right, S blocked, a port on X⁻. (Each species of a cross term reaches a
  // terminal: at a uniform equilibrium a one-sided cross term between a terminal's species and one no
  // terminal passes is a constant rescaling of the latter, invisible at the ports; with X⁻ only blocked,
  // M₊₋ at half its size passed the reciprocity check, and here it fails it by 1.1e-4.) (ω = 0 is in:
  // impedance refused it until its solvent's rows, c_S·v alone, were lent v's resolution there)
  {
    const L = 1e-4, held = (V, both) => ({ V, terminal: 'Li+', species: { 'Li+': { type: 'equilibrium', offset: 0 }, ...(both && { 'X-': { type: 'equilibrium', offset: 0 } }) }, phi: 'bulk' });
    out['Maxwell–Stefan: a concentrated Li⁺ X⁻ in S, a port on X⁻'] = { def: {
      T, species: [{ name: 'Li+', z: 1, cRef: 1000 }, { name: 'X-', z: -1, cRef: 1000 }, { name: 'S', z: 0, cRef: 1000 }],
      materials: { el: { epsr: 0, species: { 'Li+': { mu0: 0 }, 'X-': { mu0: 0 }, S: { mu0: 0 } }, maxwellStefan: { closure: { volumes: { 'Li+': 0, 'X-': 0, S: 1e-4 } }, D: { 'Li+|S': 3e-10, 'X-|S': 7e-10, 'Li+|X-': 1e-10 } } } },
      regions: [{ name: 'el', material: 'el', length: L, c0: { 'Li+': 1000, 'X-': 1000 } }], contacts: { left: held(0), right: held(0, true) }, grid: { hmin: L / 10, hmax: L / 10 },
      ports: [port({ region: 'el', from: 0.3 * L, to: 0.6 * L, species: 'X-', C: 0 })],
    } };
  }
  // drawn kinetics at an affinity of 0 bitwise: Butler–Volmer and Marcus–Hush–Chidsey across the layer
  out['drawn Butler–Volmer, its affinity 0 bitwise'] = { def: drawnCell({ alpha: 0.5 }) };
  out['drawn Marcus–Hush–Chidsey, its affinity 0 bitwise'] = { def: drawnCell({ lambda: mfx.eV(0.5) }) };
  // Marcus at its rest potential: the Fe³⁺/Fe²⁺ cell (marcus-fixtures), the metal open-circuit first
  out['Marcus–Hush–Chidsey at rest: the Fe³⁺/Fe²⁺ cell'] = { def: atRest(mfx.feCell({ lambda: mfx.eV(0.6) }, 0), 'left') };
  // adsorption through a reaction: the adsorbing port (S0 + OH⁻ = Cads + e⁻ on Langmuir sites) at rest
  out['adsorption through a reaction: the adsorbing port at rest'] = { def: atRest(mfx.adsorbing({ lambda: mfx.eV(0.4) }, { drive: { I: 0 } }), 'metal') };
  // Hodgkin–Huxley gates at a Donnan equilibrium: A⁻ blocked at the membrane, Na⁺ K⁺ Cl⁻ in the ratio 2
  // across, the inside bath at −V_T ln 2 (each permeant ion's level equal on both sides), a port inside
  // on K⁺. The gates' rows aren't detailed-balanced (their rates are fitted, not a free energy's), so
  // the Jacobian isn't symmetric; but at equilibrium each gated conductance multiplies an affinity of
  // 0, so the gates drop out of the physical Y, which is what's claimed
  {
    const out0 = { 'Na+': 100, 'K+': 10, 'Cl-': 100, 'A-': 10 }, inn = { 'Na+': 200, 'K+': 20, 'Cl-': 50, 'A-': 170 }, names = ['Na+', 'K+', 'Cl-', 'A-'];
    const d = hh.axon({ right: { V: 0 }, grid: { hmin: 20e-9, hmax: 0.2e-6 } }), Vin = -hh.VT * Math.log(2);
    d.regions[0].c0 = out0; d.regions[1].c0 = inn;
    d.contacts.left = hh.bath(out0, { V: 0 }, names);
    d.contacts.right = hh.bath(inn, { V: Vin }, names);
    d.ports = [port({ region: 'in', from: 0.3e-6, to: 0.6e-6, V: Vin, species: 'K+', offset: hh.VT * Math.log(20 / 1000) })];
    out['Hodgkin–Huxley gates at a Donnan equilibrium'] = { def: d };
  }
  // eddy mixing (a region's mixing D_m) in NaCl at rest between equal baths, strictly neutral
  {
    const L = 1e-4, bath = (V) => ({ V, terminal: 'Cl-', species: { 'Na+': { type: 'equilibrium', offset: 2 * VT * Math.log(0.01) }, 'Cl-': { type: 'equilibrium', offset: 0 } }, phi: 'bulk' });
    out['eddy mixing: NaCl at rest between equal baths'] = { def: {
      T, species: [{ name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
      materials: { w: { epsr: 0, species: { 'Na+': { D: 1.33e-9, mu0: 0 }, 'Cl-': { D: 2.03e-9, mu0: 0 } } } },
      regions: [{ name: 'w', material: 'w', length: L, c0: { 'Na+': 10, 'Cl-': 10 }, mixing: 5e-10 }], contacts: { left: bath(0), right: bath(0) }, grid: { hmin: L / 10, hmax: L / 10 },
      ports: [port({ region: 'w', from: 0.3 * L, to: 0.6 * L, species: 'Cl-', C: 0 })],
    } };
  }
  // a spherical shell of KCl between two 'bulk' contacts holding both ions (geometry's cross-section)
  {
    const L = 90e-6, held = (V) => ({ V, terminal: 'K+', species: { 'K+': { type: 'equilibrium', offset: VT * Math.log(0.001) }, 'Cl-': { type: 'equilibrium', offset: -VT * Math.log(0.001) } }, phi: 'bulk' });
    out['a spherical shell: KCl between bulk contacts'] = { def: {
      T, geometry: { type: 'spherical', r0: 10e-6 }, species: [{ name: 'K+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }],
      materials: { water: { epsr: 78.5, species: { 'K+': { D: 2e-9, mu0: 0 }, 'Cl-': { D: 2e-9, mu0: 0 } } } },
      regions: [{ name: 'w', material: 'water', length: L, c0: { 'K+': 1, 'Cl-': 1 } }], contacts: { left: held(0), right: held(0) }, grid: { hmin: L / 30, hmax: L / 10, ratio: 1.2 },
      ports: [port({ region: 'w', from: 0.3 * L, to: 0.6 * L, species: 'K+', offset: VT * Math.log(0.001), area: 1e5 })],
    } };
  }
  // pinned plates at the neutral end's alignment (zeroCharge 'neutral', alignment.js): a trapped p-n
  // junction at rest, N_t 1e15 cm⁻³ under each ohmic contact (its states at their captures' zero
  // affinity there), a port on n; and a lightly doped n base whose holes leave by a surface velocity
  // at the right end, counted at the link's level (where 'bulk' answered Re Y < 0 at 1e10 rad/s on a
  // 1e10 cm⁻³ base: the equilibrium claim's Break 1)
  {
    const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16);
    const def = trapped(fx.diode({ NA, ND }), { Nt: fx.perCm3(1e15), tauN: 1e-8, tauP: 1e-8, doping: [-NA, ND] });
    out['pinned at the neutral alignment: a trapped p-n junction, a port on n'] = { def: { ...def, grid: { hmin: 2e-8, hmax: 2e-7, ratio: 1.5 }, ports: [port({ region: 'n', from: 0.5e-6, to: 1.5e-6, species: 'e-', G: 1e7 })] } };
    const r = fx.resistor({ ND: fx.perCm3(1e10), L: 2e-6, V: 0, carriers: ['e-', 'h+'] });
    const right = { ...r.contacts.right, phi: 'pinned', zeroCharge: 'neutral', species: { 'e-': { type: 'equilibrium', offset: 0 }, 'h+': { type: 'velocity', v: 1e3, offset: 0 } } };
    out['pinned at the neutral alignment: a 1e10 cm⁻³ base, its holes by a velocity, a port'] = { def: { ...r, contacts: { ...r.contacts, right }, grid: { hmin: 2e-8, hmax: 2e-7, ratio: 1.5 },
      ports: [{ name: 'mid', region: 0, from: 0.8e-6, to: 1.2e-6, V: 0, terminal: 'h+', species: { 'h+': { type: 'conductance', G: 1e3 } }, capacitance: { C: 0.1, zeroCharge: 0 }, area: 1e6 }] } };
  }
  return out;
}
