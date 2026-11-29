// Devices with folds and Hopf points in a terminal's voltage, for branch()'s tests. The slice's own
// devices have neither, so these are record-only extensions (compile's options.records) on slice
// definitions, each with its events in closed form. Every law here is synthetic and names what
// does its work (work: { by: 'drive' }): none is a model of a real material.
//
// switchDevice: an n-type resistor between ohmic contacts with a pair of neutral isomers A ⇌ B
// at every node. The conversion is bistable and read off the drive:
//   dy/dt = rate·(y(w² − y²) − δ),  y = c_A/c0 − 1,  δ = D·tanh((ΔV̂ − ĉ)/σ̂),  ΔV̂ = ΔV/V_T,
// ΔV the driven terminal's voltage over the grounded one's. On the uniform branch y(w² − y²) = δ,
// with folds where |δ| = δ_f = 2w³/(3√3) (y = ±w/√3): at ΔV = Vc ± halfWidth, σ̂ set so, and
// D = 2δ_f (δ saturates, so y stays inside (−1, 1) however narrow the S). The uniform mode grows
// at rate·(w² − 3y²): one growing mode on the middle leg, none on the outer two (the electrons
// don't feed back on y). Beside the resistor's own segments each segment has a second electron
// channel whose conductance is gain·(D_n·N_D/h) times the mean of c_A/c0 at its two nodes: the
// current is S-shaped in V (three currents at one voltage between the folds), and dI/dV
// includes the y response.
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
// −vol·c0·rate·(y(w² − y²) − δ), δ = D·tanh((ΔV̂ − ĉ)/σ̂), and its slopes in ln a_A and in ΔV̂.
function bistableLaw({ rate, w, D, center, sigma }) {
  return {
    name: 'synthetic bistable conversion', arity: 2,
    value([vol], x, out) {
      const c = Math.exp(x[0] + LN_CREF), y = c / C0 - 1, th = Math.tanh((x[1] - center) / sigma), delta = D * th;
      out[0] = -vol * C0 * rate * (w * w - 3 * y * y) * (c / C0);
      out[1] = (vol * C0 * rate * D * (1 - th * th)) / sigma;
      return -vol * C0 * rate * (y * (w * w - y * y) - delta);
    },
  };
}
const deltaOf = ({ D, center, sigma }, dVhat) => D * Math.tanh((dVhat - center) / sigma);
// the root of y(w² − y²) = δ on the given leg ('upper', 'lower'), or the only one
function rootOn(w, delta, leg = 'upper') {
  const r = cubicRoots(w, delta);
  return leg === 'lower' ? r[0] : r.at(-1);
}

// The drive difference ΔV̂ as an input: gauge invariant (V̂_t + s moves neither).
const driveDifference = (left = 'left', right = 'right') => ({ drive: [[right, 1], [left, -1]] });

export function switchDevice({
  rate = 1, w = 0.5, Vc = 0.4, halfWidth = 0.1, gain = 2, cells = 6, ND = perCm3(1e16), L = 1e-6,
  mirrored = false, order = 'eAB', leg = 'upper',
} = {}) {
  const T = 300, VT = (GAS_CONSTANT * T) / F;
  const bist = bistableAt({ rate, w, Vc, halfWidth, T });
  const y0 = rootOn(w, deltaOf(bist, 0), leg);
  const names = { e: { name: 'e-', z: -1 }, A: { name: 'A', z: 0 }, B: { name: 'B', z: 0 } };
  const species = [...order].map((k) => names[k]);
  const index = Object.fromEntries(species.map((s, i) => [s.name, i]));
  const neutral = { D: 1e-9, mu0: 0, cRef: 1000 };
  // mirrored: the drive on the left terminal, and the law reads the same physical difference
  // (driven over grounded)
  const drivenName = mirrored ? 'left' : 'right', groundName = mirrored ? 'right' : 'left';
  const def = {
    T,
    species,
    materials: { Si: { epsr: si.epsr, species: { 'e-': { D: si.Dn, mu0: 0, cRef: si.Nc }, A: neutral, B: neutral } } },
    regions: [{ material: 'Si', length: L, fixedCharge: ND * F, c0: { A: C0 * (1 + y0), B: C0 * (1 - y0) } }],
    contacts: { left: ohmic(0, ['e-']), right: ohmic(0, ['e-']) },
    grid: { minCells: cells },
  };
  const law = bistableLaw(bist);
  const conductance = {
    name: 'synthetic switched conductance', arity: 3, affinity: { input: 2, sign: 1 },
    value([G], x, out) {
      const m = (0.5 * (Math.exp(x[0] + LN_CREF) + Math.exp(x[1] + LN_CREF))) / C0;
      out[0] = ((G * 0.5 * Math.exp(x[0] + LN_CREF)) / C0) * x[2];
      out[1] = ((G * 0.5 * Math.exp(x[1] + LN_CREF)) / C0) * x[2];
      out[2] = G * m;
      return G * m * x[2];
    },
  };
  const records = (recs, { grid }) => {
    const e = index['e-'], A = index.A, B = index.B, last = grid.x.length - 1;
    const channels = [];
    for (let g = 0; g <= last; g++) {
      channels.push({
        id: `bistable@${g}`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${g}:${A}`, -1], [`eta@${g}:${B}`, 1]], law, params: [grid.vol[g]],
        work: { by: 'drive', name: 'synthetic bistable conversion' },
        inputs: [{ activities: [[`amount@${g}:${A}`, 1]] }, driveDifference(groundName, drivenName)],
      });
    }
    for (let g = 0; g < last; g++) {
      const h = grid.x[g + 1] - grid.x[g], G = (gain * si.Dn * ND) / h;
      channels.push({
        id: `switched@${g}`, carries: 'species', secondLaw: 'dissipative', nu: [[`eta@${g}:${e}`, -1], [`eta@${g + 1}:${e}`, 1]], law: conductance, params: [G],
        inputs: [{ activities: [[`amount@${g}:${A}`, 1]] }, { activities: [[`amount@${g + 1}:${A}`, 1]] }, { terms: [[`eta@${g}:${e}`, 1], [`eta@${g + 1}:${e}`, -1]] }],
      });
    }
    recs.push({ id: 'switch', stores: [], holds: [], ties: [], unknowns: [], channels });
    return recs;
  };
  return {
    def, records, VT, folds: bist.folds, terminal: drivenName,
    // the uniform roots y of y(w² − y²) = δ at a voltage difference ΔV, ascending
    roots: (dV) => cubicRoots(w, deltaOf(bist, dV / VT)),
    growth: (y) => rate * (w * w - 3 * y * y),
    yOf: (model, state) => yOf(model, state, index.A),
    params: { rate, w, gain, ...bist },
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
  const yb0 = extra ? rootOn(extra.w, deltaOf(extra, 0)) : 0;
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
      channels.push({ id: `brusselator@${g}:X`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${g}:${X}`, 1]], law: lawX, params: [grid.vol[g]], work: { by: 'drive', name: 'synthetic Brusselator' }, inputs });
      channels.push({ id: `brusselator@${g}:Y`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${g}:${Y}`, 1]], law: lawY, params: [grid.vol[g]], work: { by: 'drive', name: 'synthetic Brusselator' }, inputs });
      if (bist) {
        channels.push({
          id: `bistable@${g}`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${g}:${index.A}`, -1], [`eta@${g}:${index.B}`, 1]], law: bist, params: [grid.vol[g]],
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

// The bistable law's parameters placing its folds at ΔV = Vc ± halfWidth: D = 2δ_f, and σ̂ so that
// tanh(±halfWidth/(V_T·σ̂)) = ±1/2.
export function bistableAt({ rate = 1, w = 0.5, Vc, halfWidth, T = 298.15 }) {
  const VT = (GAS_CONSTANT * T) / F, deltaFold = (2 * w * w * w) / (3 * Math.sqrt(3));
  return { rate, w, D: 2 * deltaFold, center: Vc / VT, sigma: halfWidth / VT / Math.atanh(0.5), deltaFold, folds: [Vc - halfWidth, Vc + halfWidth] };
}

// The cold review's two-Hopf film (2.0/branch-review/myfix.mjs, brussel2): the Brusselator with
// b(ΔV) = b_H − gap + A·(1 − s(ξ)), s = 2ξ²/(1 + ξ²), ξ = (ΔV − Vc)/d, b_H = 1 + a². The pair's
// Re λ = k(b − b_H)/2 rises to k(A − gap)/2 at Vc and falls back: for gap < A two Hopf points at
// ξ = ∓√(s*/(2 − s*)), s* = 1 − gap/A (directions +1, −1), an unstable window between them; for
// gap ≥ A none (the pair approaches the axis and turns back).
export function brusselatorWindow({ k = 1, a = 1, A = 0.5, gap = 0, Vc = 0.3, d = 0.05, cells = 8 } = {}) {
  const T = 298.15, VT = (GAS_CONSTANT * T) / F, bH = 1 + a * a, dHat = d / VT, cHat = Vc / VT;
  const bOf = (dVhat) => {
    const xi = (dVhat - cHat) / dHat, s = (2 * xi * xi) / (1 + xi * xi);
    return [bH - gap + A * (1 - s), (-A * 4 * xi) / ((1 + xi * xi) * (1 + xi * xi)) / dHat];
  };
  const base = isomers({ V: 0, muB: 0 });
  const neutral = { D: 1e-9, mu0: 0, cRef: 1000 };
  const def = {
    ...base, species: [{ name: 'X', z: 0 }, { name: 'Y', z: 0 }], materials: { film: { epsr: 10, species: { X: neutral, Y: neutral } } },
    regions: [{ ...base.regions[0], c0: { X: C0 * a, Y: (C0 * bOf(0)[0]) / a } }], bulkReactions: [], grid: { minCells: cells },
  };
  const kinetics = (which) => ({
    name: `synthetic Brusselator with a bump (${which})`, arity: 3,
    value([vol], xin, out) {
      const x = Math.exp(xin[0] + LN_CREF) / C0, y = Math.exp(xin[1] + LN_CREF) / C0, [b, db] = bOf(xin[2]), s = vol * C0 * k;
      if (which === 'X') { out[0] = s * (-(b + 1) * x + 2 * x * x * y); out[1] = s * x * x * y; out[2] = -s * db * x; return s * (a - (b + 1) * x + x * x * y); }
      out[0] = s * (b * x - 2 * x * x * y); out[1] = -s * x * x * y; out[2] = s * db * x;
      return s * (b * x - x * x * y);
    },
  });
  const lawX = kinetics('X'), lawY = kinetics('Y');
  const records = (recs, { grid }) => {
    const channels = [];
    for (let g = 0; g < grid.x.length; g++) {
      const inputs = [{ activities: [[`amount@${g}:0`, 1]] }, { activities: [[`amount@${g}:1`, 1]] }, driveDifference()];
      channels.push({ id: `bump@${g}:X`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${g}:0`, 1]], law: lawX, params: [grid.vol[g]], work: { by: 'drive', name: 'synthetic Brusselator' }, inputs });
      channels.push({ id: `bump@${g}:Y`, carries: 'species', secondLaw: 'exchange', nu: [[`eta@${g}:1`, 1]], law: lawY, params: [grid.vol[g]], work: { by: 'drive', name: 'synthetic Brusselator' }, inputs });
    }
    recs.push({ id: 'bump', stores: [], holds: [], ties: [], unknowns: [], channels });
    return recs;
  };
  let hopfs = [];
  if (gap < A) { const s = 1 - gap / A, xi = Math.sqrt(s / (2 - s)); hopfs = [{ V: Vc - xi * d, direction: 1 }, { V: Vc + xi * d, direction: -1 }]; }
  return {
    def, records, VT, hopfs, omega: k * a,
    reAt: (V) => (k / 2) * (bOf(V / VT)[0] - bH), slopeAt: (V) => ((k / 2) * bOf(V / VT)[1]) / VT,
  };
}
