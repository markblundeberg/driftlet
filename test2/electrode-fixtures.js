// The electrode's fixtures (electrode.test.js, and bench2): a metal, a contact held through its
// carrier, and 1.x's Fe³⁺/Fe²⁺ thin-layer cell (test/branch.test.js, feSpec): Pt | water | Pt, each
// face capacitive with Butler–Volmer, its layer resolved at hmin 1.4e-10 m. (Its layer holds Cl⁻ at
// 20–72 M at the fold, in an ideal solution, so its numbers are this model's and not water's; it
// keeps ideal statistics, which 2.0 now has others beside: src2/statistics.js. 1.x ran the cell at
// 300 K with 25 °C water, and warned; 2.0 refuses a material whose T isn't the device's, so the
// water here says only that its μ° are 25 °C's, and its D and ε are this model's at 300 K.)
export const metal = (sigma = 9.523809523809524e6) => ({ conductor: { species: 'e-', conductivity: sigma } });
export const held = (c = { V: 0 }) => ({ terminal: 'e-', species: { 'e-': 'equilibrium' }, phi: 'bulk', ...c });
export const feSpecies = () => [{ name: 'Fe3+', z: 3, cRef: 1000 }, { name: 'Fe2+', z: 2, cRef: 1000 }, { name: 'Na+', z: 1, cRef: 1000 }, { name: 'Cl-', z: -1, cRef: 1000 }, { name: 'e-', z: -1 }];

export function feSpec(drive = { I: -62.90054296647188 }, { gridScale = 1, mirrored = false, permuted = false } = {}) {
  const face = { phi: { type: 'capacitive', C: 0.28032231191173196 }, zeroCharge: 0.18351268186233938, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: 0.044465444935077036, alpha: 0.4318889715708792 }] };
  const species = feSpecies();
  const def = {
    T: 300, species: permuted ? [...species].reverse() : species,
    materials: {
      water: { epsr: 78.3, species: { 'Fe3+': { D: 6.04e-10, mu0: -4700 }, 'Fe2+': { D: 7.19e-10, mu0: -78900 }, 'Na+': { D: 1.334e-9, mu0: -261905 }, 'Cl-': { D: 2.032e-9, mu0: -131228 } }, mu0T: 298.15 },
      Pt: metal(9523809.523809524),
    },
    regions: [{ material: 'Pt', length: 1e-6 }, { c0: { 'Fe3+': 49.26617526505966, 'Fe2+': 2.8287313025525, 'Na+': 14.483483670977007, 'Cl-': 167.93947207126098 }, material: 'water', length: 3.029892868410713e-6 }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face, face],
    contacts: mirrored ? { left: held({ ...drive }), right: held() } : { left: held(), right: held({ ...drive }) },
    grid: { hmin: 1.4284780382255565e-10 * gridScale, hmax: 6.391660743434045e-8, ratio: 1.1937939652428031 },
  };
  if (drive.I !== undefined) def.contacts[mirrored ? 'left' : 'right'].V = undefined;
  return def;
}

// The electrode review's thin cell (~/.cache/driftlet-claude/2.0/cold-starts/frumkin.mjs): Pt |
// 0.1 µm of water, Fe³⁺/Fe²⁺ in NaCl | Pt, both faces capacitive (C, zeroCharge zc) with
// Butler–Volmer, the counter face 1e6 times faster; the working metal (left) at V against the
// right's 0. Its grid is the review's middle one unless given.
export function thinCell(V, { k0 = 1e-4, alpha = 0.4, c3 = 10, c2 = 10, salt = 100, C = 0.2, zc = 0, grid = { hmin: 5e-11, hmax: 2e-9, ratio: 1.1 } } = {}) {
  const face = (k) => ({ phi: { type: 'capacitive', C }, zeroCharge: zc, reactions: [{ equation: 'Fe3+ + e- = Fe2+', k0: k, alpha }] });
  const sp = { D: 1e-7, mu0: 0 };
  return { T: 298.15, species: feSpecies(),
    materials: { water: { epsr: 78.4, species: { 'Fe3+': sp, 'Fe2+': sp, 'Na+': sp, 'Cl-': sp } }, Pt: metal(9.5e6) },
    regions: [{ material: 'Pt', length: 1e-6 }, { material: 'water', length: 1e-7, c0: { 'Fe3+': c3, 'Fe2+': c2, 'Na+': salt, 'Cl-': salt + 3 * c3 + 2 * c2 } }, { material: 'Pt', length: 1e-6 }],
    interfaces: [face(k0), face(k0 * 1e6)], contacts: { left: held({ V }), right: held() }, grid };
}
