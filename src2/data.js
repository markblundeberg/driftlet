// Band data for 2.0's semiconductors (Wave 2C), with where each number comes from.
//
// CONTRACT
//
// SEMICONDUCTORS[name] at 300 K: epsr, Eg (eV), chi (eV), Nc and Nv (cm⁻³), mun and mup (cm²/(V·s)),
// and source: what each number rests on, and whether that source was opened.
//   Ge and GaAs: 1.x's table (src/data.js), Sze, Physics of Semiconductor Devices, 2nd ed., 1981,
//     appendix. 1.x's code was opened; Sze was not.
//   Si: epsr, Eg, chi, Nc and the mobilities as 1.x's (Sze 1981; not opened). Nv is not Sze's
//     1.04e19, which with the rest gives n_i = 6.7e9 cm⁻³, about half the accepted n_i² (every diode's
//     J0 halved, every cell's Voc 19 mV high: the 2.0 audit, helper-entries.md ~1650). It is set
//     from the measured intrinsic density instead, n_i(300 K) = 9.65e9 cm⁻³ (Altermatt et al.,
//     J. Appl. Phys. 93, 1598, 2003, as quoted on PVEducation's "Intrinsic Carrier Concentration"
//     page, which was opened; the paper was not), Nv = n_i²·e^{Eg/kT}/Nc = 2.17e19 at kT(300 K).
//     The audit cites, not opened: Sze and Ng, 3rd ed. (2007), Nv = 2.65e19 with n_i = 9.65e9; and
//     Green, J. Appl. Phys. 67, 2944 (1990), Nc = 2.86e19, Nv = 3.10e19. With Eg = 1.12 eV those give
//     n_i of 1.07e10 and 1.16e10, outside 9.65e9–1.0e10; at Eg = 1.1242 eV (a 300 K gap from memory,
//     not opened) 9.83e9 and 1.07e10. So the densities and the gap go together, and Green (1990)
//     is the one source that would settle Nc, Nv and Eg as a set.
// semiconductor(name, { T }) → { species: [e⁻, h⁺], materials: { [name]: … } }, 1.x's form: c_ref
//   = Nc, Nv (mol/m³, ∝ T^1.5), μ°_e⁻ = 0, μ°_h⁺ = Eg(T)·F (Varshni's shift from 300 K, Thurmond's
//   parameters as 1.x tabulates them), D = μkT/q (lattice-limited power laws). Ideal statistics;
//   add Fermi–Dirac for degenerate doping. T in [150, 500] K.
import { FARADAY, GAS_CONSTANT, AVOGADRO, BOLTZMANN, ELEMENTARY_CHARGE } from './constants.js';
import { powr } from './pow.js';

const KT300 = (BOLTZMANN * 300) / ELEMENTARY_CHARGE; // eV
/** Silicon's measured intrinsic density at 300 K, cm⁻³ (Altermatt et al. 2003, via PVEducation). */
export const SI_NI_300 = 9.65e9;
const SI = { epsr: 11.9, Eg: 1.12, chi: 4.05, Nc: 2.8e19, mun: 1500, mup: 450 };

export const SEMICONDUCTORS = Object.freeze({
  Si: Object.freeze({ ...SI, Nv: (SI_NI_300 * SI_NI_300 * Math.exp(SI.Eg / KT300)) / SI.Nc, source: 'Sze 1981 via 1.x (not opened); Nv from n_i = 9.65e9 cm⁻³ (Altermatt 2003, via PVEducation, opened)' }),
  Ge: Object.freeze({ epsr: 16.0, Eg: 0.66, chi: 4.0, Nc: 1.04e19, Nv: 6.0e18, mun: 3900, mup: 1900, source: 'Sze 1981 via 1.x (not opened)' }),
  GaAs: Object.freeze({ epsr: 13.1, Eg: 1.424, chi: 4.07, Nc: 4.7e17, Nv: 7.0e18, mun: 8500, mup: 400, source: 'Sze 1981 via 1.x (not opened)' }),
});

const WITH_T = {
  Si: { alpha: 4.73e-4, beta: 636, gn: 2.42, gp: 2.2 },
  Ge: { alpha: 4.774e-4, beta: 235, gn: 1.66, gp: 2.33 },
  GaAs: { alpha: 5.405e-4, beta: 204, gn: 1.0, gp: 2.1 },
};

export function semiconductor(name, { material = name, T = 300 } = {}) {
  const sc = SEMICONDUCTORS[name];
  if (!sc) throw new RangeError(`semiconductor: no data for '${name}' (${Object.keys(SEMICONDUCTORS).join(', ')})`);
  if (!(T >= 150 && T <= 500)) throw new RangeError(`semiconductor: T from 150 to 500 K (its temperature laws' range), got ${T}`);
  const { alpha, beta, gn, gp } = WITH_T[name], t = T / 300, varshni = (x) => (alpha * x * x) / (x + beta);
  const Eg = sc.Eg - (varshni(T) - varshni(300)), VT = (GAS_CONSTANT * T) / FARADAY, perCm3 = (n) => (n * 1e6) / AVOGADRO;
  return {
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: {
      [material]: {
        epsr: sc.epsr,
        species: {
          'e-': { D: sc.mun * powr(t, -gn) * 1e-4 * VT, mu0: 0, cRef: perCm3(sc.Nc * powr(t, 1.5)) },
          'h+': { D: sc.mup * powr(t, -gp) * 1e-4 * VT, mu0: Eg * FARADAY, cRef: perCm3(sc.Nv * powr(t, 1.5)) },
        },
      },
    },
  };
}
