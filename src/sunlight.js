// CONTRACT
//
// solarPhotonFlux(Eg) gives the ASTM G173-03 global-tilt photon flux above Eg (eV), in mol/(m²·s).
// Eg = 0 includes the whole table. siliconSunlight({ material = 'Si', suns = 1 }) gives fresh
// named Beer–Lambert sources for a definition's light, fitted to cumulative absorption in
// 300 K crystalline silicon from 10 nm to 1 mm. suns scales their flux; at zero the same names
// carry zero flux. Invalid arguments are refused with KitError. SILICON_SUNLIGHT_POWER gives
// the full incident irradiance and each beam's incident irradiance at one sun, in W/m².
import { ELEMENTARY_CHARGE } from './constants.js';
import { need, num, options } from './kit-error.js';

const HC_EV_NM = 6.62607015e-34 * 299792458 * 1e9 / ELEMENTARY_CHARGE;

const AM15G = {
  source: 'https://github.com/pvlib/pvlib-python/blob/v0.13.1/pvlib/data/ASTMG173.csv',
  // Cutoff (nm), integral of I(λ)λ/(hc N_A) up to it (mol/(m²·s)), with I linear between ASTM rows.
  cumulative: [
    [280, 0], [295.3125, 3.893212787e-11], [298.3125, 9.8965239436e-10],
    [299.5, 2.5278676558e-09], [300.8125, 6.2738820928e-09], [301.8125, 1.2210552549e-08],
    [302.5625, 1.8828495922e-08], [302.9375, 2.4228068854e-08], [303.4375, 3.4105337256e-08],
    [304.125, 5.0329487862e-08], [304.5625, 6.2790603956e-08], [304.875, 7.3876208104e-08],
    [305.25, 8.9799785531e-08], [306, 1.2521697464e-07], [306.3125, 1.4070699216e-07],
    [306.5625, 1.5406423561e-07], [306.8125, 1.692132487e-07], [307.0625, 1.865470926e-07],
    [307.3125, 2.062999302e-07], [307.5625, 2.2851399653e-07], [308, 2.7002001782e-07],
    [308.25, 2.94962923e-07], [308.5625, 3.2775310758e-07], [309.1875, 3.9385908217e-07],
    [309.5625, 4.3523514131e-07], [309.875, 4.7297521903e-07], [310.0625, 4.975621639e-07],
    [310.1875, 5.1525214051e-07], [310.3125, 5.3413260699e-07], [310.5, 5.6468756111e-07],
    [310.6875, 5.9818035172e-07], [310.875, 6.3486847625e-07], [311.625, 7.9748409928e-07],
    [311.9375, 8.7022354163e-07], [312.3125, 9.6292054249e-07], [312.8125, 1.0938498724e-06],
    [313.5, 1.2864041091e-06], [313.875, 1.3966514377e-06], [314.3125, 1.5364418074e-06],
    [315.1875, 1.840956158e-06], [316, 2.1026697547e-06], [316.375, 2.23505245e-06],
    [316.6875, 2.3602447451e-06], [317, 2.4967720227e-06], [318.1875, 3.058133297e-06],
    [318.625, 3.2728130889e-06], [320.125, 4.0760024259e-06], [320.4375, 4.2665629095e-06],
    [321.6875, 5.0860466279e-06], [323.3125, 6.051121236e-06], [323.875, 6.4361312226e-06],
    [325.0625, 7.336086824e-06], [325.5625, 7.7540893544e-06], [326, 8.1786490139e-06],
    [327.4375, 9.7354323454e-06], [328.5, 1.0801204331e-05], [328.875, 1.120372262e-05],
    [329.3125, 1.1722348232e-05], [330.375, 1.3078851414e-05], [331.625, 1.4516386882e-05],
    [333.0625, 1.6249409615e-05], [334.1875, 1.755135845e-05], [335.875, 1.9672101739e-05],
    [337.8125, 2.1820059253e-05], [339.5625, 2.4075295702e-05], [342, 2.7444685173e-05],
    [343.5625, 2.969476819e-05], [345.1875, 3.1721495812e-05], [349.875, 3.8280370918e-05],
    [351.4375, 4.0789863341e-05], [353.3125, 4.3639270235e-05], [356.375, 4.897527779e-05],
    [359.3125, 5.2992097633e-05], [360.6875, 5.5366050029e-05], [362.25, 5.7850157405e-05],
    [363.8125, 6.0647136256e-05], [365.5625, 6.3974051197e-05], [372.1875, 7.8418067921e-05],
    [375.875, 8.5335486829e-05], [377.1875, 8.8165655873e-05], [378.875, 9.2512557004e-05],
    [381.5, 9.8530675274e-05], [382.3125, 0.00010010905274], [384, 0.00010267140989],
    [384.75, 0.00010407869213], [389.125, 0.00011322196478], [392.4375, 0.00012185709488],
    [394.3125, 0.00012493277687], [396.1875, 0.00012972502718], [397.75, 0.00013261675077],
    [398.6875, 0.00013546315484], [400.375, 0.00014162863152], [411, 0.00018312346506],
    [420.5, 0.00022302296909], [428.25, 0.00025659624563], [429.5, 0.00026149799899],
    [431.75, 0.00026885240654], [435.125, 0.00028376945723], [437.625, 0.00029605259466],
    [439.75, 0.0003055988475], [446.875, 0.00034247355674], [455.25, 0.00039063980376],
    [471.25, 0.00048699558579], [485.125, 0.00057531374839], [487.625, 0.00058949147344],
    [492.75, 0.00062170731291], [516.125, 0.00077483467661], [520, 0.00079839038798],
    [543.375, 0.00095768778825], [571.75, 0.0011585443371], [595.875, 0.0013326321349],
    [632.75, 0.0016066985273], [663.5, 0.0018404012403], [686.125, 0.0020192899116],
    [696, 0.0020875915056], [716.5, 0.0022445526948], [732.75, 0.0023507879969],
    [759.125, 0.0025525400521], [764.375, 0.00256797675], [767.5, 0.0025843019145],
    [811.875, 0.0029120807229], [834.375, 0.0030528665797], [895.375, 0.0034732289295],
    [929.25, 0.0036514980205], [957.5, 0.0037224815961], [967.75, 0.0037609151375],
    [983.625, 0.0038442574363], [1058.125, 0.0042884057369], [1092.25, 0.0044731866556],
    [1107.001772, 0.0045406707211], [1115.625, 0.0045697651104], [1136.375, 0.0045954427524],
    [1162.25, 0.0046546491744], [1212.25, 0.0048681485448], [1258.75, 0.005087075258],
    [1295.625, 0.0052458687654], [1327.625, 0.0053600023554], [1347.125, 0.0053950168991],
    [1438.5, 0.0054031879576], [1488.625, 0.0054533233873], [1509.75, 0.0055079848902],
    [1599.5, 0.0058099964654], [1696.25, 0.0061057079903], [1761.25, 0.00627091746],
    [1791.875, 0.0063215482994], [1970.625, 0.0063412791221], [2074.375, 0.0064563802498],
    [2196.25, 0.0066421595834], [2313.125, 0.0067940914838], [2381.25, 0.0068594383994],
    [2468.125, 0.0069140426366], [2926.25, 0.0069221922507], [3346.875, 0.0069689107702],
    [4000, 0.0071495769194],
  ],
};

const SILICON = {
  source: 'https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Si/nk/Green-2008.yml',
  // tools/fit-silicon-sunlight.py fits the band edges and log α to minimise squared log
  // error in cumulative absorption at 101 log-spaced depths from 10 nm to 1 mm.
  // Edges in nm: 280, 386.95, 479.21, 716.44, 974.34, hc/(1.12 eV).
  // Rows: ASTM global-tilt flux (mol/(m²·s)), effective α (1/m), incident power (W/m²).
  bands: {
    sun1: [0.00010864798095, 80118822.4494, 36.5122007683],
    sun2: [0.000428482757627, 3970247.15016, 116.920289359],
    sun3: [0.00170700330762, 453600.280787, 343.79199483],
    sun4: [0.00155165697277, 56631.8294871, 224.70137706],
    sun5: [0.000744879702117, 2102.3952976, 85.9231614252],
  },
};

// the beams' α, by which a definition's light is known for silicon's wherever its material
export const SILICON_ALPHAS = Object.freeze(Object.values(SILICON.bands).map(([, alpha]) => alpha));

/** AM1.5G irradiance at one sun, in W/m², over the full spectrum and by silicon beam name. */
export const SILICON_SUNLIGHT_POWER = Object.freeze({
  incident: 1000.370655573442,
  bands: Object.freeze(Object.fromEntries(Object.entries(SILICON.bands).map(([name, [, , power]]) => [name, power]))),
});

/**
 * AM1.5G photon flux above a band gap, in mol/(m²·s).
 * @param {number} Eg Band gap in eV. Zero includes the full reference spectrum.
 */
export function solarPhotonFlux(Eg) {
  need(arguments.length === 1 && num(Eg) && Eg >= 0, 'solarPhotonFlux: give one finite, nonnegative band gap in eV (0 for the full spectrum)');
  const cutoff = HC_EV_NM / Eg;
  const table = AM15G.cumulative;
  let lo = 0, hi = table.length - 1;
  if (Eg === 0 || cutoff >= table[hi][0]) return table[hi][1];
  if (cutoff <= table[lo][0]) return 0;
  while (hi - lo > 1) {
    const mid = (lo + hi) >>> 1;
    if (cutoff < table[mid][0]) hi = mid;
    else lo = mid;
  }
  const [a, fa] = table[lo], [b, fb] = table[hi];
  return fa + (fb - fa) * ((cutoff - a) / (b - a));
}

/**
 * AM1.5G light for crystalline silicon at 300 K, as five Beer–Lambert beams.
 * @param {{ material?: string, suns?: number }} [opts]
 * @returns {Record<string, { material: string, flux: number, alpha: number }>}
 */
export function siliconSunlight(opts = {}) {
  need(arguments.length <= 1, 'siliconSunlight: takes one options object (material, suns)');
  options('siliconSunlight', opts, ['material', 'suns']);
  const { material = 'Si', suns = 1 } = opts;
  need(typeof material === 'string' && material.trim() !== '', 'siliconSunlight: give the material as a name');
  need(num(suns) && suns >= 0, 'siliconSunlight: give suns as a finite, nonnegative multiplier');
  return Object.fromEntries(Object.entries(SILICON.bands).map(([name, [flux, alpha]]) => [name, { material, flux: suns * flux, alpha }]));
}
