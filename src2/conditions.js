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
// admissible(model, u, uLo, Vhat) → null, or the reason (a string): each layer (model.layers, from
// the records) at the state, its ζ and s read from its own stores' inputs.
import { affine } from './assemble.js';
import { diffuseLayer, diffuseScratch, diffuseUnits } from './diffuse.js';
import { FARADAY, EPS0 } from './constants.js';

// the smallest eigenvalue of a small symmetric matrix (cyclic Jacobi), m×m in a flat array
function smallest(M, m) {
  const a = Float64Array.from(M);
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) off += a[p * m + q] ** 2;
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

export function admissible(model, u, uLo, Vhat) {
  const L = model.layout, layers = model.layers ?? [];
  if (!layers.length) return null;
  const acc = new Float64Array(2);
  for (const layer of layers) {
    const members = L.stores.filter((st) => st.isotherm === layer.iso);
    if (!members.length) continue;
    const z = members.map((st) => model.spec.species[st.species].z);
    // its composition and drop, from its own stores' inputs: ζ_i (input 0), s (input 1), c_i = c_ref,i e^{ζ_i}
    const c = members.map((st, j) => st.params[4 + j] * Math.exp(affine(st.inputs[0], u, uLo, Vhat, acc)));
    const s = affine(members[0].inputs[1], u, uLo, Vhat, acc);
    const units = diffuseUnits(layer.epsr * EPS0, model.RT, FARADAY), w = model.spec.grid.vol[layer.edge];
    const f = storage(layer, c, z, s, units);
    if (f(w) > 0) continue;
    // the half-cell this state needs: bisection on w (f increases with w)
    let lo = w, hi = Math.max(2 * w, 1e-12);
    for (let k = 0; k < 200 && !(f(hi) > 0); k++) hi *= 2;
    for (let k = 0; k < 80; k++) { const mid = 0.5 * (lo + hi); if (f(mid) > 0) hi = mid; else lo = mid; }
    const ionic = c.reduce((x, v, j) => x + z[j] * z[j] * v, 0), lambda = Math.sqrt((layer.epsr * EPS0 * model.RT) / (FARADAY * FARADAY * ionic));
    return `face ${model.spec.faces[layer.face].name}'s diffuse layer on its ${layer.side} side is not a stable store at this state: its edge half-cell is ${w.toExponential(3)} m, and at a diffuse drop of ${(s * model.VT * 1e3).toFixed(2)} mV (λ_D ${lambda.toExponential(3)} m) it needs more than ${hi.toExponential(3)} m (a0-face-design §2; a z:z salt's h/2 > λ_D(1 − sech(s/2))): give that face's edge cell at least ${(2 * hi).toExponential(3)} m`;
  }
  return null;
}
