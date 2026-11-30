// Conditions a state must meet that no row says (a0-face-design §2): a diffuse layer's isotherm is
// a model with a mesh condition. Its excess Γ sits on its edge node's balance rows beside the edge
// half-cell's bulk amount w·c (w the node's box, h/2), and that lumped store is passive only while
//     ∂N_i/∂ln c_j at fixed plane charge, N_i = w·c_i + Γ_i(s, c),
// is positive definite on neutral changes of the edge's composition (Σ z_j c_j δln c_j = 0). For a
// z:z salt that is the review's h/2 > λ_D(1 − sech(s/2)) (stage2/a0-review finding 2): below it a
// storage coefficient crosses zero and a mode grows that the device doesn't have (1.x's
// branch.test.js:868 artefact). The face design's choice: check it at every state and refuse below
// it by name, naming the edge width the state needs, never growing the cell silently.
//
// And a second: the isotherm is a semi-infinite layer, so its bulk must reach well past it. With d
// the bulk it has, its region's length (shared with another layer in the same region: half each,
// the midplane), a layer at a small drop holds tanh(d/λ_D) of a semi-infinite one's charge against
// a midplane, coth(d/λ_D) against a bath at d: off by about reach = 2e^{−2d/λ_D}, λ_D its edge's
// bulk Debye length at the layer's ε (the review's thin cell: 3.0% at λ_D/d = 0.48, 51% at 1.9;
// tanh's −3.07% and −51.7%; at larger drops less, the tail the same and the charge larger). Refused
// past reach 1e-2 (d < 2.65 λ_D) by name. A held current can thin the bulk, the layers taking its
// ions (the review's low-salt cell at 3e-5 A/m²: its NaCl from 1 to 0.09 mol/m³ by 5000 s), and
// both refusals name the edge's ions.
//
// And a third: the isotherm is planar. On a curved face (a cross-section A(x), definition.js
// geometry) the layer's own capacitance at small drops is ε(κ + A'/2A) (Debye–Hückel about a sphere,
// ε(κ + 1/r); a cylinder's ε(κ + 1/2r), from memory), the planar ε·κ missing its first-order term,
// so the layer's charge is off by its share of the series capacitance times curvature = λ_D·|A'|/2A
// (λ_D/r on a sphere): −0.065% at r = 1 µm and −5.9% at 10 nm for 100 mol/m³ NaCl beside a 2 F/m²
// gap (the MS review's finding 3, against that closed form; where two like layers face each other
// the first-order terms cancel to (λ_D/r)²). Refused past curvature 1e-2 (1% at most) by name.
//
// admissible(model, u, uLo, Vhat) → null, or the reason (a string): each layer (model.layers, from
// the records) at the state, its ζ and s read from its own stores' inputs.
// layerReach(model, u, uLo, Vhat) → each layer's { face, name, side, debye (m), span (d, m), reach,
// curvature }.
import { affine } from './assemble.js';
import { diffuseLayer, diffuseScratch, diffuseUnits } from './diffuse.js';
import { FARADAY, EPS0 } from './constants.js';
import { crossSection } from './grid.js';

// the smallest eigenvalue of a small symmetric matrix (cyclic Jacobi), m×m in a flat array
function smallest(M, m) {
  const a = Float64Array.from(M);
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) { const v = a[p * m + q]; off += v * v; }
    if (off < 1e-30 * (a.reduce((x, v) => x + v * v, 0) + 1e-300)) break;
    for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) {
      const apq = a[p * m + q];
      if (apq === 0) continue;
      const th = (a[q * m + q] - a[p * m + p]) / (2 * apq), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < m; k++) {
        const akp = a[k * m + p], akq = a[k * m + q];
        a[k * m + p] = c * akp - s * akq; a[k * m + q] = s * akp + c * akq;
      }
      for (let k = 0; k < m; k++) {
        const apk = a[p * m + k], aqk = a[q * m + k];
        a[p * m + k] = c * apk - s * aqk; a[q * m + k] = s * apk + c * aqk;
      }
    }
  }
  let min = Infinity;
  for (let k = 0; k < m; k++) min = Math.min(min, a[k * m + k]);
  return min;
}

// a layer's storage at fixed plane charge, on a basis of neutral directions: its smallest
// eigenvalue with half-cell w, as a function of w
function storage(layer, c, z, s, units) {
  const n = c.length, out = diffuseScratch(n);
  diffuseLayer(Float64Array.from(c), Float64Array.from(z), n, s, units, out);
  // ∂N_i/∂ln c_j |_q, less the half-cell's w·c_i δ_ij
  const G = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const dsdl = (-c[j] * out.dqdc[j]) / out.dqds;
    G[i * n + j] = c[j] * out.dgdc[i * n + j] + out.dgds[i] * dsdl;
  }
  // a basis of neutral directions: Gram–Schmidt of the unit vectors against a = (z_j c_j)
  const a = c.map((v, j) => z[j] * v), aa = a.reduce((x, v) => x + v * v, 0), basis = [];
  for (let k = 0; k < n && basis.length < n - 1; k++) {
    const v = new Float64Array(n);
    v[k] = 1;
    const pa = (a[k]) / aa;
    for (let j = 0; j < n; j++) v[j] -= pa * a[j];
    for (const b of basis) { const d = v.reduce((x, x2, j) => x + x2 * b[j], 0); for (let j = 0; j < n; j++) v[j] -= d * b[j]; }
    const norm = Math.hypot(...v);
    if (norm > 1e-8) { for (let j = 0; j < n; j++) v[j] /= norm; basis.push(v); }
  }
  const m = basis.length;
  return (w) => {
    const B = new Float64Array(m * m);
    for (let p = 0; p < m; p++) for (let q = 0; q < m; q++) {
      let x = 0;
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
        const A = (i === j ? w * c[i] : 0) + 0.5 * (G[i * n + j] + G[j * n + i]);
        x += basis[p][i] * A * basis[q][j];
      }
      B[p * m + q] = x;
    }
    return m ? smallest(B, m) : Infinity;
  };
}

export const REACH = 1e-2, CURVATURE = 1e-2;

// |A'|/2A at a layer's face (1/r on a sphere, 1/2r on a cylinder; a profile's over the layer's own
// λ_D on its side), 0 planar
function bend(model, layer, debye) {
  const { geometry, grid } = model.spec;
  if (!geometry || geometry.type === 'planar') return 0;
  const x = grid.x[layer.edge];
  if (geometry.type === 'spherical' || geometry.type === 'cylindrical') return (geometry.type === 'spherical' ? 1 : 0.5) / (geometry.r0 + x);
  const A = crossSection(geometry), toward = layer.side === 'left' ? -1 : 1, a0 = A.at(x), a1 = A.at(x + toward * debye);
  return a0 > 0 && a1 > 0 ? Math.abs(Math.log(a1 / a0)) / (2 * debye) : Infinity;
}

// a layer at the state: its composition and drop, from its own stores' inputs (ζ_i input 0, s input
// 1, c_i = c_ref,i e^{ζ_i}), its bulk Debye length and the bulk it has (d)
function layerAt(model, layer, u, uLo, Vhat, acc) {
  const L = model.layout, { grid } = model.spec, members = L.stores.filter((st) => st.isotherm === layer.iso);
  if (!members.length) return null;
  const z = members.map((st) => model.spec.species[st.species].z);
  const c = members.map((st, j) => st.params[4 + j] * Math.exp(affine(st.inputs[0], u, uLo, Vhat, acc)));
  const s = affine(members[0].inputs[1], u, uLo, Vhat, acc);
  const ionic = c.reduce((x, v, j) => x + z[j] * z[j] * v, 0), debye = Math.sqrt((layer.epsr * EPS0 * model.RT) / (FARADAY * FARADAY * ionic));
  const r = grid.nodeRegion[layer.edge], shared = model.layers.filter((q) => grid.nodeRegion[q.edge] === r).length;
  const span = (grid.x[grid.regionEnd[r]] - grid.x[grid.regionStart[r]]) / shared;
  return { c, z, s, debye, span, reach: 2 * Math.exp((-2 * span) / debye), curvature: debye * bend(model, layer, debye) };
}

export function layerReach(model, u, uLo, Vhat) {
  const acc = new Float64Array(2), out = [];
  for (const layer of model.layers ?? []) {
    const at = layerAt(model, layer, u, uLo, Vhat, acc);
    if (at) out.push({ face: layer.face, name: model.spec.faces[layer.face].name, side: layer.side, debye: at.debye, span: at.span, reach: at.reach, curvature: at.curvature });
  }
  return out;
}

export function admissible(model, u, uLo, Vhat) {
  const layers = model.layers ?? [];
  if (!layers.length) return null;
  const acc = new Float64Array(2);
  for (const layer of layers) {
    const at = layerAt(model, layer, u, uLo, Vhat, acc);
    if (!at) continue;
    const { c, z, s } = at, name = model.spec.faces[layer.face].name;
    if (!(at.reach <= REACH)) {
      const ionic = c.reduce((x, v, j) => x + Math.abs(z[j]) * v, 0) / 2;
      return `face ${name}'s diffuse layer on its ${layer.side} side reaches across its bulk: λ_D ${at.debye.toExponential(3)} m (its edge's ions at ${ionic.toPrecision(3)} mol/m³ of charge each way) against ${at.span.toExponential(3)} m of bulk to its region's end or the midplane with the next layer, and the analytic layer is semi-infinite: its charge off by about 2e^{−2d/λ_D} = ${at.reach.toPrecision(3)} (past ${REACH}). A longer region, more salt, or the layer resolved (an electrolyte of ε > 0); a held current can bring this on, the layers taking the bulk's ions`;
    }
    if (!(at.curvature <= CURVATURE)) {
      return `face ${name}'s diffuse layer on its ${layer.side} side is curved: λ_D ${at.debye.toExponential(3)} m against the face's radius of curvature ${(at.debye / at.curvature).toExponential(3)} m (|A'|/2A = 1/r on a sphere), λ_D/r = ${at.curvature.toPrecision(3)}, past ${CURVATURE}: the analytic layer is the planar isotherm, its charge off by up to λ_D/r (its share of the series capacitance times it). Resolve the layer (an electrolyte of ε > 0 to the face), or more salt`;
    }
    const units = diffuseUnits(layer.epsr * EPS0, model.RT, FARADAY), w = model.spec.grid.vol[layer.edge] / model.spec.grid.area[layer.edge]; // (the edge half-cell's length: its box over the face's cross-section)
    const f = storage(layer, c, z, s, units);
    if (f(w) > 0) continue;
    // the half-cell this state needs: bisection on w (f increases with w)
    let lo = w, hi = Math.max(2 * w, 1e-12);
    for (let k = 0; k < 200 && !(f(hi) > 0); k++) hi *= 2;
    for (let k = 0; k < 80; k++) { const mid = 0.5 * (lo + hi); if (f(mid) > 0) hi = mid; else lo = mid; }
    const lambda = at.debye;
    return `face ${name}'s diffuse layer on its ${layer.side} side is not a stable store at this state: its edge half-cell is ${w.toExponential(3)} m, and at a diffuse drop of ${(s * model.VT * 1e3).toFixed(2)} mV (λ_D ${lambda.toExponential(3)} m) it needs more than ${hi.toExponential(3)} m (a0-face-design §2; a z:z salt's h/2 > λ_D(1 − sech(s/2))): give that face's edge cell at least ${(2 * hi).toExponential(3)} m (its edge's ions at ${(c.reduce((x, v, j) => x + Math.abs(z[j]) * v, 0) / 2).toPrecision(3)} mol/m³ of charge each way: a held current can thin them, the layers taking the bulk's ions)`;
  }
  return null;
}
