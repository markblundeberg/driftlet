// Devices with folds and Hopf points in a terminal's voltage, for branch()'s tests. The slice's own
// devices have neither, so these are record-only extensions (compile's options.records) on slice
// definitions, each with its events in closed form. Every law here is synthetic and names what
// does its work (work: { by: 'drive' }): none is a model of a real material.
//
// switchDevice: an n-type resistor between ohmic contacts with an immobile-free pair of neutral
// isomers A ⇌ B at every node. The conversion is bistable and read off the drive:
//   dy/dt = rate·(y(w² − y²) − δ),  y = c_A/c0 − 1,  δ = κ·(ΔV̂ − ΔV̂c),  ΔV̂ = (V_right − V_left)/V_T,
// so on the uniform branch y(w² − y²) = δ: two folds at y = ±w/√3, δ = ±2w³/(3√3), i.e. at
// ΔV = Vc ± V_T·2w³/(3√3·κ). The uniform mode grows at rate·(w² − 3y²): one growing mode on the
// middle leg, none on the outer two (the electrons don't feed back on y). Beside the resistor's
// own segments, each segment has a second electron channel whose conductance is gain·(D_n·N_D/h)
// times the mean of c_A/c0 at its two nodes: so the current is S-shaped in V (three currents at
// one voltage between the folds), and dI/dV includes the y response.
//
// brusselator: neutral X, Y in a film between two pinned blocking plates (the slice's isomer
// cell), at every node the Brusselator's kinetics in x = c_X/c0, y = c_Y/c0 and time k·t:
//   dx/dt = k(a − (b + 1)x + x²y),  dy/dt = k(bx − x²y),  b = b0 + κ·ΔV̂,
// steady at x = a, y = b/a; the uniform modes' trace k(b − 1 − a²) and determinant k²a², so a Hopf
// at b = 1 + a², ΔV = V_T(1 + a² − b0)/κ, with ω = k·a. No current flows at DC (blocking plates).
//
// Every species diffuses (D = 1e-9 m²/s over 1 µm: a ladder of −Dπ²/L² ≈ −1e4 s⁻¹ and faster), so
// only the uniform modes come near zero and no symmetry-breaking branch point is reachable.
import { FARADAY as F, GAS_CONSTANT } from '../src2/constants.js';
import { ohmic, perCm3, si, isomers } from './slice-fixtures.js';

const C0 = 1; // mol/m³, the scale of x, y and c_A
const LN_CREF = Math.log(1000); // every neutral here has cRef 1000 mol/m³: ln c = ln a + ln cRef

// The bistable conversion of A to B at a box of volume vol: the channel's rate (A → B, mol/(m²·s))
// −vol·c0·rate·(y(w² − y²) − δ), and its slopes in ln a_A and in ΔV̂ (the drive difference).
function bistableLaw({ rate, w, kappa, center }) {
  return {
    name: 'synthetic bistable conversion', arity: 2,
    value([vol], x, out) {
      const c = Math.exp(x[0] + LN_CREF), y = c / C0 - 1, delta = kappa * (x[1] - center);
      out[0] = -vol * C0 * rate * (w * w - 3 * y * y) * (c / C0);
      out[1] = vol * C0 * rate * kappa;
      return -vol * C0 * rate * (y * (w * w - y * y) - delta);
    },
  };
}

// The drive difference ΔV̂ as an input: gauge invariant (V̂_t + s moves neither).
const driveDifference = (left = 'left', right = 'right') => ({ drive: [[right, 1], [left, -1]] });

export function switchDevice({
  rate = 1, w = 0.5, Vc = 0.4, halfWidth = 0.1, gain = 2, cells = 6, y0, ND = perCm3(1e16), L = 1e-6,
  mirrored = false, order = 'eAB',
} = {}) {
  const T = 300, VT = (GAS_CONSTANT * T) / F;
  const deltaFold = (2 * w * w * w) / (3 * Math.sqrt(3));
  const kappa = deltaFold / (halfWidth / VT), center = Vc / VT;
  // y0: the lower leg's root at ΔV = 0, unless given (solve y³ − w²y + δ = 0 by Newton from −w)
  if (y0 === undefined) {
    const d = kappa * (0 - center);
    let y = -w * 1.2;
    for (let k = 0; k < 60; k++) y -= (y * (w * w - y * y) - d) / (w * w - 3 * y * y);
    y0 = y;
  }
  const names = { e: { name: 'e-', z: -1 }, A: { name: 'A', z: 0 }, B: { name: 'B', z: 0 } };
  const species = [...order].map((k) => names[k]);
  const index = Object.fromEntries(species.map((s, i) => [s.name, i]));
  const neutral = { D: 1e-9, mu0: 0, cRef: 1000 };
  // mirrored: the drive is on the left terminal, and the device reversed; the law reads the same
  // physical difference (driven over grounded)
  const drivenName = mirrored ? 'left' : 'right', groundName = mirrored ? 'right' : 'left';
  const def = {
    T,
    species,
    materials: { Si: { epsr: si.epsr, species: { 'e-': { D: si.Dn, mu0: 0, cRef: si.Nc }, A: neutral, B: neutral } } },
    regions: [{ material: 'Si', length: L, fixedCharge: ND * F, c0: { A: C0 * (1 + y0), B: C0 * (1 - y0) } }],
    contacts: { left: ohmic(0, ['e-']), right: ohmic(0, ['e-']) },
    grid: { minCells: cells },
  };
  const law = bistableLaw({ rate, w, kappa, center });
  const conductance = {
    name: 'synthetic switched conductance', arity: 3, affinity: { input: 2, sign: 1 },
    value([G], x, out) {
      const m = 0.5 * (Math.exp(x[0] + LN_CREF) + Math.exp(x[1] + LN_CREF)) / C0;
      out[0] = (G * 0.5 * Math.exp(x[0] + LN_CREF) / C0) * x[2];
      out[1] = (G * 0.5 * Math.exp(x[1] + LN_CREF) / C0) * x[2];
      out[2] = G * m;
      return G * m * x[2];
    },
  };
  const records = (recs, { grid }) => {
    const e = index['e-'], A = index.A, B = index.B, last = grid.x.length - 1;
    const channels = [];
    for (let g = 0; g <= last; g++) {
      channels.push({
        id: `bistable@${g}`, carries: 'species', nu: [[`eta@${g}:${A}`, -1], [`eta@${g}:${B}`, 1]], law, params: [grid.vol[g]],
        work: { by: 'drive', name: 'synthetic bistable conversion' },
        inputs: [{ activities: [[`amount@${g}:${A}`, 1]] }, driveDifference(groundName, drivenName)],
      });
    }
    for (let g = 0; g < last; g++) {
      const h = grid.x[g + 1] - grid.x[g], G = (gain * si.Dn * ND) / h;
      channels.push({
        id: `switched@${g}`, carries: 'species', nu: [[`eta@${g}:${e}`, -1], [`eta@${g + 1}:${e}`, 1]], law: conductance, params: [G],
        inputs: [{ activities: [[`amount@${g}:${A}`, 1]] }, { activities: [[`amount@${g + 1}:${A}`, 1]] }, { terms: [[`eta@${g}:${e}`, 1], [`eta@${g + 1}:${e}`, -1]] }],
      });
    }
    recs.push({ id: 'switch', stores: [], holds: [], ties: [], unknowns: [], channels });
    return recs;
  };
  const folds = [Vc - halfWidth, Vc + halfWidth]; // ΔV of the two folds
  // the uniform roots y of y(w² − y²) = δ at a voltage difference ΔV, ascending
  const roots = (dV) => cubicRoots(w, kappa * (dV / VT - center));
  return {
    def, records, VT, folds, roots, growth: (y) => rate * (w * w - 3 * y * y), terminal: drivenName,
    yOf: (model, state) => yOf(model, state, index.A),
    params: { rate, w, kappa, center, gain, deltaFold },
  };
}

// Real roots of y(w² − y²) = d, ascending (one or three).
export function cubicRoots(w, d) {
  // y³ − w²y + d = 0: depressed cubic t³ + pt + q, p = −w², q = d
  const p = -w * w, q = d, disc = (q * q) / 4 + (p * p * p) / 27;
  if (disc > 0) {
    const s = Math.sqrt(disc), u = Math.cbrt(-q / 2 + s), v = Math.cbrt(-q / 2 - s);
    return [u + v];
  }
  const r = 2 * Math.sqrt(-p / 3), phi = Math.acos(Math.max(-1, Math.min(1, (3 * q) / (p * r))));
  return [0, 1, 2].map((k) => r * Math.cos((phi - 2 * Math.PI * k) / 3)).sort((a, b) => a - b);
}

// The mean y = c_A/c0 − 1 over the device's nodes (uniform on the branch).
function yOf(model, state, A) {
  const L = model.layout;
  let sum = 0, count = 0;
  for (let s = 0; s < L.n; s++) {
    if (L.kind[s] !== 'level' || L.species[s] !== A) continue;
    // η_A = ln(c/cRef) for a neutral at μ° 0
    sum += Math.exp(state.u[s] + state.uLo[s] + LN_CREF) / C0 - 1;
    count++;
  }
  return sum / count;
}

// The Brusselator film (above). extra: { bistable: {...} } adds the switch's A ⇌ B conversion to
// the same film (a fold beside the Hopf); order permutes the species.
export function brusselator({ k = 1, a = 1, b0 = 1.5, VH = 0.3, cells = 8, extra = null, order, mirrored = false } = {}) {
  const T = 298.15, VT = (GAS_CONSTANT * T) / F;
  const kappa = (1 + a * a - b0) / (VH / VT);
  const base = isomers({ V: 0, muB: 0 });
  const list = extra ? ['X', 'Y', 'A', 'B'] : ['X', 'Y'];
  const names = order ? [...order] : list;
  const index = Object.fromEntries(names.map((s, i) => [s, i]));
  const neutral = { D: 1e-9, mu0: 0, cRef: 1000 };
  const bx = b0 / a; // the steady y at ΔV = 0
  let yb0 = 0;
  if (extra) {
    const { w, kappa: kb, center } = extra;
    const d = kb * (0 - center);
    let y = -w * 1.2;
    for (let j = 0; j < 60; j++) y -= (y * (w * w - y * y) - d) / (w * w - 3 * y * y);
    yb0 = y;
  }
  const c0 = { X: C0 * a, Y: C0 * bx, A: C0 * (1 + yb0), B: C0 * (1 - yb0) };
  const def = {
    ...base,
    species: names.map((name) => ({ name, z: 0 })),
    materials: { film: { epsr: 10, species: Object.fromEntries(names.map((s) => [s, neutral])) } },
    regions: [{ ...base.regions[0], c0: Object.fromEntries(names.map((s) => [s, c0[s]])) }],
    bulkReactions: [],
    grid: { minCells: cells },
  };
  const drivenName = mirrored ? 'left' : 'right', groundName = mirrored ? 'right' : 'left';
  const kinetics = (which) => ({
    name: `synthetic Brusselator (${which})`, arity: 3,
    value([vol], xin, out) {
      const x = Math.exp(xin[0] + LN_CREF) / C0, y = Math.exp(xin[1] + LN_CREF) / C0, b = b0 + kappa * xin[2], s = vol * C0 * k;
      if (which === 'X') {
        out[0] = s * (-(b + 1) * x + 2 * x * x * y); out[1] = s * x * x * y; out[2] = -s * kappa * x;
        return s * (a - (b + 1) * x + x * x * y);
      }
      out[0] = s * (b * x - 2 * x * x * y); out[1] = -s * x * x * y; out[2] = s * kappa * x;
      return s * (b * x - x * x * y);
    },
  });
  const lawX = kinetics('X'), lawY = kinetics('Y');
  const bist = extra ? bistableLaw(extra) : null;
  const records = (recs, { grid }) => {
    const X = index.X, Y = index.Y, channels = [];
    for (let g = 0; g < grid.x.length; g++) {
      const inputs = [{ activities: [[`amount@${g}:${X}`, 1]] }, { activities: [[`amount@${g}:${Y}`, 1]] }, driveDifference(groundName, drivenName)];
      channels.push({ id: `brusselator@${g}:X`, carries: 'species', nu: [[`eta@${g}:${X}`, 1]], law: lawX, params: [grid.vol[g]], work: { by: 'drive', name: 'synthetic Brusselator' }, inputs });
      channels.push({ id: `brusselator@${g}:Y`, carries: 'species', nu: [[`eta@${g}:${Y}`, 1]], law: lawY, params: [grid.vol[g]], work: { by: 'drive', name: 'synthetic Brusselator' }, inputs });
      if (bist) {
        channels.push({
          id: `bistable@${g}`, carries: 'species', nu: [[`eta@${g}:${index.A}`, -1], [`eta@${g}:${index.B}`, 1]], law: bist, params: [grid.vol[g]],
          work: { by: 'drive', name: 'synthetic bistable conversion' },
          inputs: [{ activities: [[`amount@${g}:${index.A}`, 1]] }, driveDifference(groundName, drivenName)],
        });
      }
    }
    recs.push({ id: 'brusselator', stores: [], holds: [], ties: [], unknowns: [], channels });
    return recs;
  };
  const bOf = (dV) => b0 + kappa * (dV / VT);
  return {
    def, records, VT, terminal: drivenName, hopf: VH, omega: k * a, bOf,
    // the uniform modes at ΔV: k·(tr ± √(tr² − 4det))/2
    modes(dV) {
      const b = bOf(dV), tr = b - 1 - a * a, det = a * a, disc = tr * tr - 4 * det;
      return disc >= 0 ? [{ re: (k * (tr + Math.sqrt(disc))) / 2, im: 0 }, { re: (k * (tr - Math.sqrt(disc))) / 2, im: 0 }]
        : [{ re: (k * tr) / 2, im: (k * Math.sqrt(-disc)) / 2 }, { re: (k * tr) / 2, im: (-k * Math.sqrt(-disc)) / 2 }];
    },
    yOf: extra ? (model, state) => yOf(model, state, index.A) : null,
    params: { k, a, b0, kappa },
  };
}

// The bistable law's parameters placing its folds at ΔV = Vc ± halfWidth (for brusselator's extra).
export function bistableAt({ rate = 1, w = 0.5, Vc, halfWidth, T = 298.15 }) {
  const VT = (GAS_CONSTANT * T) / F, deltaFold = (2 * w * w * w) / (3 * Math.sqrt(3));
  return { rate, w, kappa: deltaFold / (halfWidth / VT), center: Vc / VT, folds: [Vc - halfWidth, Vc + halfWidth] };
}
