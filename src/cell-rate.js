// A bulk reaction's rate inside its cells, where the carriers it takes change by more than a little from node to node: across a
// depletion layer they go as e^{±φ̂}, and the rate up and down again, so that what its boxes read at their nodes, or a parabola
// through three of them (grid-error.js spread), misses a total by a tenth on cells that have everything else right.
//
// CONTRACT
//
// ratesWithin(model, state, ws, M, bend, lone, b, e) → whether there is any: sets b of each such channel (its rate integrated over its box, less
// the node's times the box: grid-error.js primitives) and leaves the others. M: mapOf's; bend[g]: φ̂″ in segment g; lone[g]: where one end of it is
// neutral, φ̂″ in the layer of charge at the other, which may stop short of it (else 0). e: a correction of the unknowns: the rate is then
// read at the corrected levels, and b is that integral less the node's rate and its slope along e, which the rows already hold (a peak
// that half an RT of φ̂ moves by a cell is no straight line in it). Between two nodes each species has the profile Scharfetter and Gummel's flux
// has, under φ̂ with that bend,
//   c = e^{−ψ}[c_L(1 − w) + c_R e^P w] + (sh²/DP)[(1 − e^{−Pt})/(1 − e^{−P}) − t],  w(t) = ∫₀ᵗe^ψ/∫₀¹e^ψ,  ψ = Pt + zφ̂″h²t(t − 1)/2
// (in a cell longer than the lone layer it holds: that layer's parabola over its share f of the cell, f² = 2|P|/|zφ̂″|h², and flat beyond),
// s what is made of it there per volume (light's and the reactions', the nodes' mean),
// P its drift as the two nodes' levels and concentrations have it (a model's excess, a graded cRef in it), and the law is read along it: its
// inputs the nodes', straight, and what each ln c does beside its own straight line. Nothing where a participant doesn't move (a
// trap's states: what they are between the nodes is their own balance there, not a profile's), or where ε = 0.
// follows(M, model, q): whether a bulk channel of M is one it can read.
import { affine } from './assemble.js';
import { evaluateForm } from './forms.js';
import { sgFlow } from './constitutive.js';
import { crossSection } from './grid.js';
import { powi } from './pow.js';

// (parts of a segment, an even number on each side of its middle, and of one whose charge could bend φ̂ by over BENT across it; how far an input
// has to change across one, RT; and a share of the whole rate no box is worth reading under, its neighbours' neither)
const PARTS = 16, MANY = 256, BENT = 4, VARIES = 0.3, TRACE = 1e-5;

export function follows(M, { spec }, { g, ends }) {
  const { materials, regions, grid } = spec, mat = materials[regions[grid.nodeRegion[g]].material];
  return mat.epsr > 0 && ends.some(([i]) => spec.species[i].z !== 0) && ends.every(([i]) => mat.D[i] > 0);
}

export function ratesWithin(model, state, ws, M, bend, lone, b, e) {
  const { spec, layout: L } = model, { grid, species, regions, materials } = spec, { ns } = M, V = state.driveSample, acc = new Float64Array(2);
  const A = spec.geometry && spec.geometry.type !== 'planar' ? crossSection(spec.geometry) : null, two = new Float64Array(2);
  const value = (x) => affine(x, state.u, state.uLo, V, acc) + evaluateForm(x.form, e, null, two), read = (q) => q.c.inputs.map(value);
  const along = (q) => { let sum = 0; for (let k = 0; k < q.inputs.length; k++) sum += ws.slopes[q.offset + k] * evaluateForm(q.inputs[k].form, e, null, two); return sum; };
  const reactions = new Map(), kept = new Map(), source = new Float64Array(grid.nNodes * ns), made = (g, i) => source[g * ns + i];
  for (const { c, g, ends } of [...M.bulk, ...M.light]) for (const [i, nu] of ends) source[g * ns + i] += (nu * ws.rate[c.index]) / grid.vol[g];
  for (const q of M.bulk) { if (!reactions.has(q.k)) reactions.set(q.k, new Map()); reactions.get(q.k).set(q.g, q); }
  const conc = (g, i) => { const st = L.stores[M.store[g * ns + i]], c = ws.amount[st.index] / grid.vol[g]; return c * Math.exp(along(st) / ws.amount[st.index]); }, drift = (seg, i) => { // (e^{η_R − η_L} = (c_R/c_L)e^P; a flow's Péclet number is in its flux's drift, not its levels')
    const c = L.channels[M.flux[seg * ns + i]];
    return value(c.inputs[c.inputs.length - 2]) - Math.log(conc(seg + 1, i) / conc(seg, i));
  };
  const partsOf = (seg) => (Math.abs(bend[seg]) * powi(grid.segLength[seg], 2) > 2 * BENT ? MANY : PARTS);
  // species i's ln c at the parts of a segment, less the straight line between its ends
  const profile = (seg, i) => {
    const key = seg * ns + i;
    if (kept.has(key)) return kept.get(key);
    const parts = partsOf(seg), out = new Float64Array(parts + 1), c = L.channels[M.flux[key]], step = Math.log(conc(seg + 1, i) / conc(seg, i));
    kept.set(key, out);
    if (!c || !Number.isFinite(step)) return out;
    const P = drift(seg, i) - (c.law === sgFlow ? c.params[1] : 0), h = grid.segLength[seg], B = (species[i].z * bend[seg] * h * h) / 2;
    const D = materials[regions[grid.nodeRegion[seg]].material].D[i], feed = ((made(seg, i) + made(seg + 1, i)) * h * h) / (2 * D * conc(seg, i)); // (in units of c_L)
    // (ψ at half-part n, and its top)
    const Q = (species[i].z * lone[seg] * h * h) / 2, short = Q !== 0 && Math.abs(B) > Math.abs(P), f = short ? Math.min(1, Math.sqrt(Math.abs(P / Q))) || 1 : 1;
    const psi = (n) => { const t = n / (2 * parts); return !short ? P * t + B * t * (t - 1) : P * (B * P < 0 ? 1 - powi(Math.max(0, 1 - t / f), 2) : powi(Math.max(0, 1 - (1 - t) / f), 2)); };
    const top = !short && B < -Math.abs(P) ? (-B * powi(1 - P / B, 2)) / 4 : Math.max(0, P), w = new Float64Array(parts + 1);
    for (let k = 0; k < parts; k++) w[k + 1] = w[k] + Math.exp(psi(2 * k) - top) + 4 * Math.exp(psi(2 * k + 1) - top) + Math.exp(psi(2 * k + 2) - top);
    for (let k = 1; k < parts; k++) {
      const t = k / parts, share = w[k] / w[parts], x = -psi(2 * k), y = step + P - psi(2 * k), most = Math.max(x, y), straight = (1 - share) * Math.exp(x - most) + share * Math.exp(y - most);
      const fed = feed * (Math.abs(P) < 1e-3 ? (t * (1 - t)) / 2 : (Math.expm1(-P * t) / Math.expm1(-P) - t) / P) * Math.exp(-most);
      out[k] = most + Math.log(Math.max(straight + fed, straight / 100)) - step * t;
    }
    return out;
  };
  // A held level has no slot. Read the inputs in reaction order (features.js kineticsOf), each model's ζ together.
  const inputsOf = ({ k, g }) => {
    const { carriers, nu } = spec.reactions[k], mat = materials[regions[grid.nodeRegion[g]].material];
    const taking = carriers ? [carriers.n, carriers.p] : nu.filter((p) => p.nu < 0).map((p) => p.i);
    return taking.flatMap((i) => mat.models[mat.modelOf[i]]?.species ?? [i]);
  };
  let any = false;
  for (const at of reactions.values()) {
    let whole = 0;
    for (const { c } of at.values()) whole += Math.abs(ws.rate[c.index]);
    for (const [g, q] of at) {
      if (![g - 1, g, g + 1].some((o) => at.has(o) && Math.abs(ws.rate[at.get(o).c.index]) > TRACE * whole) || !follows(M, model, q)) continue;
      const sides = [-1, 1].map((side) => [side, at.get(g + side)]).filter(([, o]) => o && grid.nodeRegion[o.g] === grid.nodeRegion[g]), x0 = read(q), there = sides.map(([, o]) => read(o));
      if (!there.some((x1) => x1.some((x, k) => Math.abs(x - x0[k]) > VARIES))) continue;
      const { law, params, inputs } = q.c, last = inputs.length - 1, x = new Float64Array(inputs.length), slope = new Float64Array(inputs.length);
      const whose = inputsOf(q), mid = law.value(params, Float64Array.from(x0), slope);
      let sum = 0;
      sides.forEach(([side], n) => {
        const seg = side < 0 ? g - 1 : g, h = grid.segLength[seg], parts = partsOf(seg), x1 = there[n], own = new Map(q.ends.map(([i]) => [i, profile(seg, i)]));
        const extra = (j) => {
          const t = j / parts, p = side > 0 ? j : parts - j;
          for (let k = 0; k <= last; k++) x[k] = x0[k] + (x1[k] - x0[k]) * t;
          whose.forEach((i, k) => { x[k] += (own.get(i) ?? profile(seg, i))[p]; });
          for (const [i, nu] of q.ends) x[last] -= nu * own.get(i)[p];
          return (law.value(params, x, slope) - mid) * (A ? A.at(grid.x[g] + side * h * t) : 1);
        };
        // (Simpson's rule from the node, where there is nothing extra, to the middle)
        for (let j = 1; j <= parts / 2; j++) sum += ((j === parts / 2 ? 1 : j % 2 ? 4 : 2) * extra(j) * h) / (3 * parts);
      });
      b[q.c.index] = sum / grid.vol[g] + mid - ws.rate[q.c.index] - along(q.c);
      any = true;
    }
  }
  return any;
}
