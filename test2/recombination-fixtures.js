// Recombination's devices (test2/recombination.test.js, the thyristor's), as 1.x definitions.
import { AVOGADRO, FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import * as fx from './slice-fixtures.js';
import { compile } from '../src2/compile.js';
import { solve } from '../src2/steady.js';
import { solution } from '../src2/readout.js';

const RT = GAS_CONSTANT * 300;
export const cm6 = (x) => x * 1e-12 * AVOGADRO ** 2, cm3 = (x) => x * 1e-6 * AVOGADRO; // (per particle → per mol)
export const ni2 = fx.ni2(), ni = Math.sqrt(ni2);
export const carriers = [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }];

// A uniform slab between a capacitive plate (its charge stays 0: the slab is neutral and closed)
// and a blocked face, an excess d of both carriers at the start. ND < 0 is a p slab. Its equilibrium
// n0 p0 = n_i², n0 − p0 = ND, the majority from the root without cancellation and the minority as
// n_i² over it (N_D/2 + √(N_D²/4 + n_i²) for N_D < 0 is a difference of equals: 0 at −1e18 cm⁻³).
export function slab({ ND = fx.perCm3(1e16), d = 0, L = 1e-6, reactions, reversed = false } = {}) {
  const major = Math.abs(ND) / 2 + Math.sqrt((ND * ND) / 4 + ni2), minor = ni2 / major;
  const [n0, p0] = ND >= 0 ? [major, minor] : [minor, major];
  const species = reversed ? [...carriers].reverse() : carriers;
  return {
    n0, p0,
    def: { T: 300, species, materials: { Si: fx.silicon() }, bulkReactions: reactions,
      regions: [{ material: 'Si', length: L, fixedCharge: ND * F, c0: { 'e-': n0 + d, 'h+': p0 + d } }],
      contacts: { left: { V: 0, phi: { type: 'capacitive', C: 0.1 }, zeroCharge: 0 }, right: { V: 0, phi: 'neutral' } } },
  };
}
export const rx = {
  srh: (o = { tauN: 1e-6, tauP: 2e-6 }) => ({ equation: 'e- + h+ = 0', srh: { Si: o } }),
  auger: (Cn = cm6(2.8e-31), Cp = cm6(9.9e-32)) => ({ equation: 'e- + h+ = 0', auger: { Si: { Cn, Cp } } }),
  radiative: (B = cm3(1e-14)) => ({ equation: 'e- + h+ = 0', kf: { Si: B } }),
};

// 1.x's trap(): two immobile states (D = 0), filled by e- + X0 = X- and emptied by X- + h+ = X0 at
// k_n = 1/(τ_n N_t), k_p = 1/(τ_p N_t), the filled state's μ° an electron's μ at n1 above the empty
// one's. In steady state it recombines at the srh law's rate exactly; its charge (Poisson's, which
// the law leaves out) moves the current by O(N_t/N).
export function trapped(def, { Nt, tauN, tauP, doping }) {
  const d = structuredClone(def);
  d.species = [...d.species, { name: 'X0', z: 0 }, { name: 'X-', z: -1 }];
  d.materials.Si.species.X0 = { D: 0, mu0: 0, cRef: Nt };
  d.materials.Si.species['X-'] = { D: 0, mu0: d.materials.Si.species['e-'].mu0 + RT * Math.log(ni / fx.si.Nc), cRef: Nt };
  d.regions.forEach((reg, k) => {
    const n = doping[k] > 0 ? doping[k] : ni2 / -doping[k];
    reg.c0 = { ...reg.c0, X0: (Nt * ni) / (n + ni), 'X-': (Nt * n) / (n + ni) };
  });
  d.bulkReactions = [{ equation: 'e- + X0 = X-', kf: { Si: 1 / (tauN * Nt) } }, { equation: 'X- + h+ = X0', kf: { Si: 1 / (tauP * Nt) } }];
  // (each ohmic contact a pinned plate at the end's neutral alignment: the end box's X⁻ follows its
  // captures, and a 'bulk' end, its neutrality in Gauss's place, let φ there float off V, refused beside
  // ε > 0 since the equilibrium claim's piece. Its zeroCharge, V − φ at the end, from the device solved
  // with 'neutral' ends (zero field there, so the end box neutral): the plate then holds no charge at
  // that state, as 'bulk''s did, and a jump's displacement lands on it, ε·ΔV/L ('neutral' put the end's
  // half box in series: 28% of it)
  const neutral = structuredClone(d);
  for (const side of ['left', 'right']) if (neutral.contacts[side]?.phi === 'bulk') neutral.contacts[side].phi = 'neutral';
  const m = compile(neutral), s = solve(m, null);
  if (!s.ok) throw new Error(`trapped: the neutral ends' solve: ${s.reason}`);
  const sol = solution(m, s.state);
  for (const [side, g] of [['left', 0], ['right', sol.x.length - 1]]) {
    if (d.contacts[side]?.phi !== 'bulk') continue;
    d.contacts[side] = { ...d.contacts[side], phi: 'pinned', zeroCharge: sol.terminals[side].V - sol.phi[g] };
  }
  return d;
}

// The long pn diode with SRH (τ_n = τ_p = τ): 1e16 | 1e16 cm⁻³, each side five diffusion lengths
// (L = √(Dτ)) to an ohmic contact, graded from hmin = 2 nm·scale at the junction and the contacts
// to hmax = 200 nm·scale. p on the left, Va its voltage.
export function longDiode({ Va = 0, tau = 1e-7, scale = 1 } = {}) {
  const NA = fx.perCm3(1e16), ND = fx.perCm3(1e16), Ln = Math.sqrt(fx.si.Dn * tau), Lp = Math.sqrt(fx.si.Dp * tau);
  const grid = { hmin: 2e-9 * scale, hmax: 2e-7 * scale, ratio: 1 + 0.1 * Math.min(1, scale) };
  const d = fx.diode({ NA, ND, Va });
  d.regions[0] = { ...d.regions[0], length: 5 * Ln, grid };
  d.regions[1] = { ...d.regions[1], length: 5 * Lp, grid };
  d.bulkReactions = [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }];
  return { def: d, NA, ND, Ln, Lp, Wp: 5 * Ln, Wn: 5 * Lp, tau };
}

// A pnpn thyristor with SRH: my own geometry, of a textbook's proportions (not taken from a
// source): a p⁺ anode emitter 1e18 cm⁻³, 2 µm; a lightly doped n base 1e15, 10 µm; a p base 1e17,
// 2 µm; an n⁺ cathode emitter 1e18, 2 µm; τ_n = τ_p = 0.1 µs. The anode on the left (or the right,
// mirrored), held as `drive` says; the cathode at 0. Its S: blocking to ~11.1 V at ~0.07 A/m²,
// breakover by the two transistors' gains (α rising with current as the emitters' depletion
// recombination gives way to injection; no avalanche in the model), on from ~0.457 V at ~1.3 A/m².
// Graded from hmin = 2 nm·scale at every face and contact to min(len/30, 1 µm)·scale.
export function thyristor({ drive = { V: 0 }, scale = 1, tau = 1e-7, mirrored = false, reversedSpecies = false } = {}) {
  const grid = (len) => ({ hmin: 2e-9 * scale, hmax: Math.min(len / 30, 1e-6) * scale, ratio: 1 + 0.15 * Math.min(1, scale) });
  const layer = (name, N, len) => ({ name, material: 'Si', length: len, fixedCharge: fx.perCm3(N) * F, grid: grid(len) });
  const regions = [layer('anode', -1e18, 2e-6), layer('nbase', 1e15, 10e-6), layer('pbase', -1e17, 2e-6), layer('cathode', 1e18, 2e-6)];
  const anode = { ...fx.ohmic(0), ...drive };
  if (drive.V === undefined) delete anode.V;
  const species = [...carriers];
  return {
    T: 300, species: reversedSpecies ? species.reverse() : species, materials: { Si: fx.silicon() },
    regions: mirrored ? regions.reverse() : regions,
    contacts: mirrored ? { left: fx.ohmic(0), right: anode } : { left: anode, right: fx.ohmic(0) },
    bulkReactions: [{ equation: 'e- + h+ = 0', srh: { Si: { tauN: tau, tauP: tau } } }],
  };
}
