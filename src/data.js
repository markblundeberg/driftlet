// Band data for 2.0's semiconductors, with where each number comes from.
//
// CONTRACT
//
// SEMICONDUCTORS[name] at 300 K: epsr, Eg (eV), chi (eV), Nc and Nv (cm⁻³), mun and mup (cm²/(V·s)),
// and source: what each number rests on, and whether that source was opened.
//   Ge and GaAs: 1.x's table (src/data.js), Sze, Physics of Semiconductor Devices, 2nd ed., 1981,
//     appendix. 1.x's code was opened; Sze was not.
//   Si: Nc, Nv and Eg as one set, M. A. Green, J. Appl. Phys. 67, 2944 (1990), opened: Table I at
//     300 K, Nc = 2.86e19, Nv = 3.10e19 cm⁻³, Eg = 1.1242 eV, so n_i = √(Nc·Nv)·e^{−Eg/2kT} =
//     1.074e10 cm⁻³ (Table I's 1.07e10; the abstract's 1.08e10 is Green's experimentally deduced
//     1.08(8)e10, its one-σ in the last digit). epsr, chi and the mobilities as 1.x's (Sze 1981; not
//     opened). Later work puts n_i(300 K) lower, from memory and not opened: 1.00e10 (Sproul and Green,
//     J. Appl. Phys. 70, 846, 1991) and 9.65e9 (Altermatt et al., J. Appl. Phys. 93, 1598, 2003, known
//     here through PVEducation's "Intrinsic Carrier Concentration" page). To use 9.65e9, override Nv
//     (the material's h+ cRef, × (0.965/1.074)²) or Eg (its h+ mu0, + 2kT·ln(1.074/0.965) = 5.5 meV):
//     a cell's V_oc moves by kT·ln((1.074/0.965)²) ≈ 5.5 mV, up. (Sze 1981's Nv, 1.04e19, gave n_i =
//     6.7e9 with 1.x's Eg = 1.12 eV, half of n_i²: the 2.0 audit, helper-entries.md ~1650.)
// semiconductor(name, { T }) → { species: [e⁻, h⁺], materials: { [name]: … } }, 1.x's form: c_ref
//   = Nc, Nv (mol/m³), μ°_e⁻ = 0, μ°_h⁺ = Eg(T)·F, D = μkT/q (lattice-limited power laws). Ideal
//   statistics; add Fermi–Dirac for degenerate doping. T in [150, 500] K, 300 by default. Each
//   carrier says it is one (band: 'conduction' | 'valence', its cRef the band's density of states). The
//   material carries the T its data are for (T) and their name (data: { semiconductor: name }), and
//   compile refuses it in a device at another, naming the call that makes them at its T
//   (definition.js: 350 K silicon from 300 K data had n_i² 2.67× low, silently).
//   Si: Green's temperature laws through his 300 K set. Nc = 2.86e19·(T/300)^1.58, Nv =
//     3.10e19·(T/300)^1.85 (eqs. 14 and 15, "within about 2%" over 200–500 K; at 150 K, 2.5% and 5.4%
//     from Table I). Eg(T) = 1.1242 eV plus Table IV's change from 300 K: its 150–300 K fit
//     A + BT + CT² (1.1785, −9.025e-5, −3.05e-7) below, its 250–415 K line 1.206 − 2.73e-4·T above
//     (extrapolated past 415 K, as Table I's own gaps are to 500 K). Their slopes at 300 K are
//     −2.7325e-4 and −2.73e-4 eV/K, so Eg is continuous with a 0.1% kink; Table IV's own values at
//     300 K, 1.12398 and 1.12410 eV, sit 0.2 and 0.1 meV under Table I's. n_i(T) then follows Table I
//     to 0.8% from 150 to 500 K (test/graded.test.js).
//     Its mobilities' exponents, 2.42 and 2.20, are the "Compilation (Ref. 42)" row of Green's Table
//     VI (200–300 K, Jacoboni et al.'s, which Green rates low for its Hall factor), not his assigned
//     2.5(2) and 2.5(3) (opened). From Sze's 1500 and 450 cm²/Vs at 300 K (Green's own: 1430(46) and
//     480(17)) they give 435.7 and 146.3 at 500 K, 6.8% above his Table VII's 408(39) and 137(23),
//     within its uncertainty.
//   Ge and GaAs: Nc, Nv ∝ T^1.5, Eg(T) by Varshni's shift from 300 K (Thurmond's parameters as 1.x
//     tabulates them).
import { FARADAY, GAS_CONSTANT, AVOGADRO } from './constants.js';
import { powr } from './pow.js';
import { optionsProblem } from './options.js';

export const SEMICONDUCTORS = Object.freeze({
  Si: Object.freeze({ epsr: 11.9, Eg: 1.1242, chi: 4.05, Nc: 2.86e19, Nv: 3.10e19, mun: 1500, mup: 450, source: 'Nc, Nv, Eg: Green 1990, Table I (opened); epsr, chi, mobilities: Sze 1981 via 1.x (not opened)' }),
  Ge: Object.freeze({ epsr: 16.0, Eg: 0.66, chi: 4.0, Nc: 1.04e19, Nv: 6.0e18, mun: 3900, mup: 1900, source: 'Sze 1981 via 1.x (not opened)' }),
  GaAs: Object.freeze({ epsr: 13.1, Eg: 1.424, chi: 4.07, Nc: 4.7e17, Nv: 7.0e18, mun: 8500, mup: 400, source: 'Sze 1981 via 1.x (not opened)' }),
});

// each material's temperature laws: Eg's change from 300 K (eV), Nc's and Nv's exponents of T/300,
// and its mobilities' (μ ∝ (T/300)^−g)
const varshni = (alpha, beta) => (T) => (alpha * T * T) / (T + beta) - (alpha * 300 * 300) / (300 + beta);
const greenLow = (T) => -9.025e-5 * T - 3.05e-7 * T * T, greenHigh = (T) => -2.73e-4 * T;
const WITH_T = {
  Si: { dEg: (T) => (T <= 300 ? greenLow(T) - greenLow(300) : greenHigh(T) - greenHigh(300)), nc: 1.58, nv: 1.85, gn: 2.42, gp: 2.2 },
  Ge: { dEg: (T) => -varshni(4.774e-4, 235)(T), nc: 1.5, nv: 1.5, gn: 1.66, gp: 2.33 },
  GaAs: { dEg: (T) => -varshni(5.405e-4, 204)(T), nc: 1.5, nv: 1.5, gn: 1.0, gp: 2.1 },
};

const SEMICONDUCTOR_OPTIONS = new Set(['material', 'T']);
export function semiconductor(name, options = {}) {
  // (an option it doesn't take, or a T that isn't a number, is refused, as 1.x refused both: a misspelt
  // option would come back as the 300 K piece, and T: '350' as a material whose T is a string)
  const problem = optionsProblem('semiconductor', options, SEMICONDUCTOR_OPTIONS);
  if (problem) throw new RangeError(problem);
  const { material = name, T = 300 } = options ?? {}, follows = options?.T === undefined;
  if (typeof T !== 'number') throw new RangeError(`semiconductor: T is a number of kelvin, got the ${typeof T}${typeof T === 'string' ? ` '${T}'` : ''}`);
  const sc = SEMICONDUCTORS[name];
  if (!sc) throw new RangeError(`semiconductor: no data for '${name}' (${Object.keys(SEMICONDUCTORS).join(', ')})`);
  if (!(T >= 150 && T <= 500)) throw new RangeError(`semiconductor: T from 150 to 500 K (its temperature laws' range), got ${T}`);
  const { dEg, nc, nv, gn, gp } = WITH_T[name], t = T / 300;
  const Eg = sc.Eg + dEg(T), VT = (GAS_CONSTANT * T) / FARADAY, perCm3 = (n) => (n * 1e6) / AVOGADRO;
  return {
    species: [{ name: 'e-', z: -1 }, { name: 'h+', z: 1 }],
    materials: {
      [material]: {
        epsr: sc.epsr,
        T,
        data: { semiconductor: name, ...(follows && { T: 'device' }) },
        species: {
          'e-': { D: sc.mun * powr(t, -gn) * 1e-4 * VT, mu0: 0, cRef: perCm3(sc.Nc * powr(t, nc)), band: 'conduction' },
          'h+': { D: sc.mup * powr(t, -gp) * 1e-4 * VT, mu0: Eg * FARADAY, cRef: perCm3(sc.Nv * powr(t, nv)), band: 'valence' },
        },
      },
    },
  };
}
