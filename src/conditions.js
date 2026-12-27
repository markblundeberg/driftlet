// Conditions a state must meet that no row says: a diffuse layer's isotherm is
// a model with a mesh condition. Its excess Γ sits on its edge node's balance rows beside the edge
// half-cell's bulk amount w·c (w the node's box, h/2), and that lumped store is passive only while
//     ∂N_i/∂ln c_j at fixed plane charge, N_i = w·c_i + Γ_i(s, c),
// is positive definite on neutral changes of the edge's composition (Σ z_j c_j δln c_j = 0). For a
// z:z salt that is h/2 > λ_D(1 − sech(zs/2)), λ_D with its z (s = Fψ/RT, diffuse.js): below it a
// storage coefficient crosses zero and a mode grows that the device doesn't have (1.x's
// branch.test.js:868 artefact). The choice: check it at every state and refuse below
// it by name, naming the edge width the state needs, never growing the cell silently.
//
// And a second: the isotherm is a semi-infinite layer, so its bulk must reach well past it. With d
// the bulk it has, its region's length (shared with another layer in the same region: half each,
// the midplane), a layer at a small drop holds tanh(d/λ_D) of a semi-infinite one's charge against
// a midplane, coth(d/λ_D) against a bath at d: off by about reach = 2e^{−2d/λ_D}, λ_D its edge's
// bulk Debye length at the layer's ε (a thin cell: 3.0% at λ_D/d = 0.48, 51% at 1.9;
// tanh's −3.07% and −51.7%; at larger drops less, the tail the same and the charge larger). Refused
// past reach 1e-2 (d < 2.65 λ_D) by name. A held current can thin the bulk, the layers taking its
// ions (a low-salt cell at 3e-5 A/m² takes its NaCl from 1 to 0.09 mol/m³ in 5000 s), and
// both refusals name the edge's ions.
//
// And Debye–Hückel's (statistics.js): its dilute branch folds where Δ = 2κ − Q f′ Σ z⁴c reaches 0, and
// past the fold a level has no composition on it. A state is refused within DH_MARGIN of the fold
// (dhMargin = Δ/2κ, 1 dilute, 0 at the fold: K's added term goes as 1/Δ, so 1e-6 of it leaves Δ ten
// digits above its own rounding), naming the fold, its node and the ionic strength; and a driver
// whose step overflows names the fold too when that is what it crossed (overflowReason), not just
// "a rate or an amount overflows".
// Short of the fold, the law can still be past where it means anything. DH is first order in the
// ions' interaction (the linearised Poisson–Boltzmann of a point ion with its cloud outside a), so
// it describes a state while (i) every ion's |ln γ| ≤ 1, the correction a perturbation of the ideal
// rather than its equal, and (ii) κa ≤ 1, the Debye length no shorter than the closest approach the
// cloud is placed outside of. A z:z salt's fold has |ln γ| = 2(1 + κa) ≥ 2 (Δ = 0 at z²ℓ_Bκ =
// 4(1 + κa)²), so (i) fires before any z:z fold. (These bound meaning, not accuracy: the textbooks
// put the extended law's accuracy near 0.1 M and the limiting law's near 1e-3 M, from memory; a 1:1
// salt at a = 4 Å in water reaches κa = 1 at 0.58 M, and the limiting law |ln γ| = 1 at 0.72 M.)
// cautions reports each model's worst node past either, never refuses.
// Not a bound on a resolved layer's non-neutrality (its unipolarity). DH is the weak-coupling limit of a unipolar fluid too: the one-component plasma's
// excess free energy tends to −Γ^{3/2}/√3 per ion, DH's −κ³/12π with κ from the mobile ions alone
// (from memory; the algebra by hand), so the local law's sign and size hold in a counter-ion cloud,
// and a uniform unipolar phase (a Donnan membrane's) is its own case. What a layer adds is that the
// composition changes across the ion's cloud. Against the one-loop self-energy of a point ion in the
// layer's own profile (−∇²G + κ²(x)G = 4πℓ_Bδ, by a transverse Fourier transform and 1D Green's
// functions: test/statistics-seams.test.js), the local −z²ℓ_Bκ(x)/2 stays within 11% through
// Gouy–Chapman layers up to an 8 V_T drop, the local Debye length shrinking as the ions crowd
// (λ_local·|∇ln I| ≤ √2 in Gouy–Chapman). A case: 100 mM NaCl at 0.25 V (wall Na⁺
// 28.6, Cl⁻ 793 mM, unipolarity 0.93, κa 0.84, ln γ −0.41, no warning): 10.5% at the wall, 0.04 in
// ln γ, beside MSA's +5.9% at that ionic strength (the coupling, which (i) and (ii) bound). What is
// larger is the wall itself, which no statistics here carries: screened from one side only, a point
// ion's DH energy at contact is 2/3 of the bulk's whether or not the wall is charged, and an image
// charge (a metal's or a dielectric's) is larger still. A unipolarity bound would point at the wrong
// variable.
// And a third: the isotherm is planar. On a curved face (a cross-section A(x), definition.js
// geometry) the layer's own capacitance at small drops is ε(κ + A'/2A) (Debye–Hückel about a sphere,
// ε(κ + 1/r); a cylinder's ε(κ + 1/2r), from memory), the planar ε·κ missing its first-order term,
// so the layer's charge is off by its share of the series capacitance times curvature = λ_D·|A'|/2A
// (λ_D/r on a sphere): −0.065% at r = 1 µm and −5.9% at 10 nm for 100 mol/m³ NaCl beside a 2 F/m²
// gap (against that closed form; where two like layers face each other
// the first-order terms cancel to (λ_D/r)²). Refused past curvature 1e-2 (1% at most) by name.
//
// admissible(model, u, uLo, Vhat) → null, or the reason (a string): each layer (model.layers, from
// the records) at the state, its ζ and s read from its own stores' inputs; and Debye–Hückel's fold.
// layerReach(model, u, uLo, Vhat) → each layer's { face, name, side, debye (m), span (d, m), reach,
// curvature }.
// outside(model, u, uLo, Vhat) → the same, with its facts for a page's words (refusals.js): null, or { why, fault },
// fault { kind: 'fold' } or { kind: 'layer', how: 'drained' | 'reach' | 'curved' | 'cell' | 'drop', face, side, region, … }.
// overflowReason(model, u, uLo, Vhat, plain) → the fold's reason where a Debye–Hückel model is past
// it at the state, else plain (a driver's own words for an overflow).
// And under Boltzmann (ideal) statistics, a band's carriers (a material's species with band:
// 'conduction' or 'valence', as semiconductor() stamps them, whatever their names) dense enough to be degenerate: c/c_ref above DEGENERATE = 1/4, c_ref the band's
// effective density of states at the node. There Boltzmann's c at a level is 8.5% above Fermi–Dirac's
// (e^ζ/𝓕_{1/2}(ζ) = 1.0846 at e^ζ = 1/4, mpmath), and at a c its level is 0.088 V_T (2.3 mV at 300 K)
// off (𝓕_{1/2}⁻¹(1/4) − ln(1/4)); at 1 (1.x's bar) 31% and 9.0 mV, at 5 a junction's V_bi is 42.9 mV
// off. A quarter keeps the silent error under a tenth of V_T and of c. Other species are left alone:
// an ideal solution at c_ref is a modelling choice, not a band filling.
// And a face's layer the grid doesn't resolve: each side of a conductor's or capacitive face whose
// medium screens on the grid (ε > 0, charged species at its edge node), its edge cell longer than
// the local Debye length (resolution = edgeCell/λ_D > 1, readout.js's indicator; λ_D from the edge
// node's stored concentrations). What reads the layer carries the grid's error: a reaction current
// at a charged face up to 0.8·resolution² in the cases measured, an axon's Hopf 5.9% off at 4.2.
// cautions(model, u, uLo, Vhat, elapsed = ∞) → [{ code, message, where, record, node, x, severity, … }], each
// model's or region's worst node, in the warnings' one form ({ code, message, where }, the verbs'
// channel, names.js naming them): Debye–Hückel past its range (code 'statistics.debye-huckel':
// lnGamma, kappaA, ionic (mol/m³); severity max(|ln γ|, κa)), ideal electrons or holes past
// DEGENERATE ('statistics.degenerate': species, ratio c/c_ref = severity), each solution region whose
// ideal solutes sum past CONCENTRATED at some node ('statistics.concentrated': total (mol/m³), species
// { name: c } at that node; severity total/CONCENTRATED), each face side whose
// layer the grid doesn't resolve ('grid.debye': face, side, edgeCell, debye, resolution = severity),
// each analytic layer's plane past the same ceiling (the same code, record its layer's), each strictly neutral region
// whose ions run out inside a cell ('grid.depleted'; depleted, below), a sealed salt's end under current
// ('grid.salt-end': voltageError in V where sized, severity the scale relative to the voltage; saltVoltage),
// each Maxwell–Stefan region whose compression has moved ('mixture.compression': compression =
// ε, severity |ε|; compressed, below), and each region and species whose varying flux drifts through
// cells longer than kT/(qE) ('grid.drift': species, node, x, cell, drift (Pe), field, hmax, diffusion,
// error = severity; drifting, below), and, in a transient (elapsed finite), each contact or reacting face
// whose supply or reaction a first cell keeps ('grid.front': species, side, node, x, cell, share =
// severity; trapped, below). frontCells(model) gives the first two transport channels at each such surface,
// with charging true where a distributed plate covers both the end and its neighbour.
// each device with a region of electrons and holes that has over BREAKDOWN_VOLTS across cells past the field its gap stands
// ('transport.breakdown': field (V/m), volts, gap (eV); severity volts/BREAKDOWN_VOLTS; brokenDown, below; 'transport.outrun': species, speed (m/s),
// volts, and the region's length that slows them; outrun, below).
// The drivers return them as warnings (solve and newton at their state, advance at its end, branch
// the worst over its points, impedance and stability at the state they read) and solution() as
// warnings: never a refusal.
import { affine, evaluateState, workspace } from './assemble.js';
import { levelAt } from './layout.js';
import { diffuseLayer, diffuseScratch, diffuseUnits } from './diffuse.js';
import { FARADAY, EPS0 } from './constants.js';
import { crossSection, cutCells, finerGrid, growSlower } from './grid.js';
import { dhMargin, dhState, DH_MARGIN, KIND } from './statistics.js';
import { fermiHalf, fermiHalfInverse } from './fermi.js';
import { named, nodeWords, wording } from './names.js';
import { fig, figLength, figTime, figVolts, spots, VISIBLE, VISIBLE_VOLTS } from './plain-words.js';
import { c0At, gradedAt, profileAt, switchedOff } from './definition.js';

// the worst of each kind and record over several states' cautions (branch's points)
export function worstCautions(lists) {
  const best = new Map();
  for (const list of lists) for (const c of list) {
    const key = `${c.code}|${c.record}|${c.species ?? ''}|${c.side ?? ''}`, prev = best.get(key);
    if (!prev || c.severity > prev.severity) best.set(key, c);
  }
  return [...best.values()];
}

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

// --- Debye–Hückel: each model's first store at each node (its inputs the model's ζ in its order), cached
const dhCache = new WeakMap();
function dhStores(model) {
  if (!dhCache.has(model)) {
    dhCache.set(model, model.layout.stores.filter((st) => st.law.name === 'statistics' && st.params[2] === KIND.debyeHuckel && st.params[1] === 0)
      .map((st) => ({ st, M: st.params.subarray(2), zeta: new Float64Array(st.params[3]) })));
  }
  return dhCache.get(model);
}
function dhZeta(d, u, uLo, Vhat, acc) {
  for (let q = 0; q < d.zeta.length; q++) d.zeta[q] = affine(d.st.inputs[q], u, uLo, Vhat, acc);
  return d.zeta;
}
const where = (model, d) => `${d.st.record}: ${d.st.id} (x = ${model.spec.grid.x[d.st.box].toExponential(4)} m)`;
function dhFold(model, u, uLo, Vhat) {
  const acc = new Float64Array(2);
  for (const d of dhStores(model)) {
    const margin = dhMargin(d.M, dhZeta(d, u, uLo, Vhat, acc));
    if (margin >= DH_MARGIN) continue;
    const at = dhState(d.M, d.zeta);
    if (!Number.isFinite(margin)) {
      return `${where(model, d)} is past Debye–Hückel's fold: its levels have no composition on the law's dilute branch (the activity coefficients' convexity limit, where ∂c/∂ζ diverges; statistics.js). The extended law doesn't reach these levels: a smaller ionic strength, a larger distance of closest approach a, or ideal statistics`;
    }
    return `${where(model, d)} is at Debye–Hückel's fold: Δ/2κ = ${margin.toExponential(2)} (below ${DH_MARGIN}), its ionic strength ${(at.ionic / 1000).toPrecision(4)} M, where ∂c/∂ζ diverges and the dilute branch ends (statistics.js). A smaller ionic strength, a larger distance of closest approach a, or ideal statistics`;
  }
  return null;
}

export function overflowReason(model, u, uLo, Vhat, plain) {
  return (dhStores(model).length && dhFold(model, u, uLo, Vhat)) || plain;
}

export const DEGENERATE = 0.25;
const carrierCache = new WeakMap();
function idealCarriers(model) {
  if (!carrierCache.has(model)) {
    // (a band carrier by its material's word, band: 'conduction' | 'valence', not by its name: one called n/p
    // or electron/hole would be missed)
    const { regions, materials, grid } = model.spec;
    carrierCache.set(model, model.layout.stores.filter((st) => st.law.name === 'ideal' && st.of === 'species' && st.species >= 0 && st.box >= 0 && materials[regions[grid.nodeRegion[st.box]].material].band?.[st.species]));
  }
  return carrierCache.get(model);
}

// An ideal solution past where it means anything (copper held at 0.6 V in KCl can answer 82 mol/L of Cu²⁺ at
// its surface, every check ok). Ideal statistics, c = c_ref·e^ζ, has no ceiling; a real solution has one.
// Each node of a solution (a material with no band carrier, no conductor and no Maxwell–Stefan closure, whose
// own Σv̄c = 1 bounds it) whose ideal solutes sum past CONCENTRATED, 10 mol/L of solute particles: there each
// has about 5 waters (55.5 mol/L of them, fewer as the solution densifies), less than one hydration shell
// (about 6 for the common ions, from memory), so the ions share their water, and the common salts have
// saturated (KCl at 4.6 mol/L of salt, 9.2 of ions, at 25 °C; NaCl's 6.1, 12.2 of ions, near it; from
// handbook memory). Only hydrate melts (LiCl, water-in-salt LiTFSI) go further, and nothing about them is
// ideal. (A hydrated ion's packing, 1/(N_A a³) = 4.8 mol/L at a = 0.7 nm, would warn on a 3 M KCl salt
// bridge, a standard reference electrode's fill: real solutions share their shells.) It is a ceiling, not an
// accuracy bar: an ideal ion's activity is off by tens of mV from about 0.1 mol/L (Debye–Hückel, conditions'
// debye-huckel caution, measures that). A resolved double layer past it is the same failure (Gouy–Chapman's
// crowding, thousands of mol/L at an electrode; a lattice gas has the ceiling). Warned, in region words, at
// each region's worst node ('statistics.concentrated': total (mol/m³), the species at that node, severity
// total/CONCENTRATED).
export const CONCENTRATED = 10000;
const soluteCache = new WeakMap();
function idealSolutes(model) {
  if (!soluteCache.has(model)) {
    const { regions, materials, grid } = model.spec, byNode = new Map();
    for (const st of model.layout.stores) {
      if (!(st.law.name === 'ideal' && st.of === 'species' && st.species >= 0 && st.box >= 0 && st.measure > 0 && !st.isotherm)) continue;
      const mat = materials[regions[grid.nodeRegion[st.box]].material];
      if (mat.conductor || mat.ms || (mat.band && Object.values(mat.band).some(Boolean))) continue;
      if (!byNode.has(st.box)) byNode.set(st.box, []);
      byNode.get(st.box).push(st);
    }
    soluteCache.set(model, byNode.size ? { byNode, ws: null } : null);
  }
  return soluteCache.get(model);
}
function concentrated(model, u, uLo, Vhat) {
  const at = idealSolutes(model);
  if (!at) return [];
  at.ws ??= workspace(model);
  evaluateState(model, u, uLo, Vhat, at.ws);
  const { grid, species } = model.spec, worst = new Map();
  for (const [g, stores] of at.byNode) {
    let total = 0;
    for (const st of stores) total += at.ws.amount[st.index] / st.measure;
    if (!(total > CONCENTRATED)) continue;
    const r = grid.nodeRegion[g], prev = worst.get(r);
    if (!prev || total > prev.total) worst.set(r, { g, total, stores });
  }
  const out = [];
  for (const [r, { g, total, stores }] of worst) {
    const each = stores.map((st) => [species[st.species].name, at.ws.amount[st.index] / st.measure]).sort((a, b) => b[1] - a[1]);
    const M = (c) => (c / 1000).toPrecision(3), solid = each.some(([n]) => n === 'e-');
    out.push({
      code: 'statistics.concentrated', where: nodeWords(model.spec, g), record: `region:${r}`, node: g, x: grid.x[g], total, species: Object.fromEntries(each), severity: total / CONCENTRATED,
      message: `What is shown at ${nodeWords(model.spec, g)} isn't physical: ${fig(total / 1000, 3)} mol/L of ${each.filter(([, c]) => c > 0.1 * total).map(([n]) => n).join(' and ')}, past the ${CONCENTRATED / 1000} or so ${solid ? 'a solid has room for' : 'where a real solution saturates'}.`,
      fix: solid ? `Give ${model.spec.materials[model.spec.regions[model.spec.grid.nodeRegion[g]].material].name} statistics: [{ type: 'lattice', species: [${each.filter(([, c]) => c > 0.1 * total).map(([n]) => `'${n}'`).join(', ')}], cMax }], or use a smaller drive.` : 'Use a smaller voltage or current, or less salt.',
      detail: `region:${r}: its ideal solutes sum to ${M(total)} mol/L at x = ${grid.x[g].toExponential(4)} m (${each.filter(([, c]) => c > 0.01 * total).map(([n, c]) => `${n} ${M(c)}`).join(', ')}), past ${CONCENTRATED / 1000} mol/L, ${solid ? "where ideal statistics have no ceiling and a solid's sites do: give what sits on its sites statistics: { type: 'lattice', cMax } (docs/statistics.md), or ask whether this state is physical" : 'where an ideal solution means nothing: each solute has about 5 waters there, less than one hydration shell, and the common salts have saturated (KCl at 9.2 mol/L of ions). A real solution would form a salt film or passivate, or its activities move far from ideal; the state solves the model, but the model no longer describes the solution: a smaller drive, or ask whether this state is physical'}`,
    });
  }
  return out;
}

// The same ceiling at an analytic layer's own plane, which no node shows: its ions there at c_i·e^{−z_i s}, what a reaction at
// the plane reads and Frumkin's factor grows with. Said past CROWDED times it: the textbook's layers, mercury's in NaF a volt from its
// zero of charge, come to 11 mol/L and are read by this law all the same. (record: the layer's, so that it says nothing of the region's grid)
function packedPlanes(model, u, uLo, Vhat) {
  const { spec } = model, acc = new Float64Array(2), out = [];
  for (const layer of model.layers ?? []) {
    const at = layerAt(model, layer, u, uLo, Vhat, acc), ions = at && model.layout.stores.filter((st) => st.isotherm === layer.iso).map((st, j) => [spec.species[st.species].name, at.c[j] * Math.exp(-at.z[j] * at.s)]).sort((a, b) => b[1] - a[1]), total = at ? ions.reduce((t, [, c]) => t + c, 0) : 0;
    // (a solution past it already says so itself)
    if (!(total > CROWDED * CONCENTRATED) || at.c.reduce((t, c) => t + c, 0) > CONCENTRATED) continue;
    const name = spec.faces[layer.face].name, drop = at.s * model.VT, main = ions.filter(([, c]) => c > 0.1 * total).map(([n]) => n).join(' and ');
    out.push({
      code: 'statistics.concentrated', where: `face '${name}'`, record: `layer:${layer.face}:${layer.side}`, node: layer.edge, x: spec.grid.x[layer.edge], total, species: Object.fromEntries(ions), severity: total / CONCENTRATED,
      message: `The layer of charge at face '${name}' isn't physical, nor is a reaction that goes by it: it holds ${fig(total / 1000, 3)} mol/L of ${main} at the surface, past the ${CONCENTRATED / 1000} or so where a real solution saturates.`,
      fix: 'Use a smaller voltage or current, or a smaller capacitance: { C }.',
      detail: `face '${name}': its analytic diffuse layer drops ${figVolts(Math.abs(drop))}, and Gouy–Chapman's ideal ions at its plane come to ${(total / 1000).toPrecision(3)} mol/L (${ions.filter(([, c]) => c > 0.01 * total).map(([n, c]) => `${n} ${(c / 1000).toPrecision(3)}`).join(', ')}), past ${CONCENTRATED / 1000} mol/L, where an ideal solution means nothing: real ions have a size, and the layer would thicken instead (statistics: [{ type: 'lattice' }] in a layer resolved on the grid has that ceiling)`,
    });
  }
  return out;
}

// The records a solution is crowded in far past what one holds (CROWDED times CONCENTRATED): a layer of charge there is
// thinner than an atom, so a finer grid only follows it down, and what a warning says of the grid steps aside for that.
const CROWDED = 2;
export const crowded = (warnings) => new Set(warnings.filter((w) => w.code === 'statistics.concentrated' && w.severity > CROWDED).map((w) => w.record));
export const aside = (w, why = "a finer grid can't mend that while the concentration there is past what a solution holds") => ({ ...w, note: true, fix: `Nothing here: ${why}.` });

// A region of electrons and holes whose field is past what its gap stands before carriers multiply, over enough of it for one
// to have the energy: the model has no avalanche, so a voltage or a current it gives there is no real device's. Said of the worst stretch, across regions that meet. The
// field a gap of E_g (eV) stands: 3e7·(E_g/1.12)² V/m, which puts silicon at 3e5 V/cm, germanium at 1e5, gallium arsenide at
// 5e5 and gallium nitride at 2.8e6, each within a third or so of the values given for light doping (from memory). Over BREAKDOWN_VOLTS
// of it together: a heavily doped junction at rest, and a gate's inversion layer, have the field and not the volts.
// E_g is μ°'s where the species say they are bands (c_ref then their densities); else from n_i² and silicon's band densities, scaled by T^1.5, so that μ° and c_ref may be on any scale. Each cell's drop is φ's.
const BREAKDOWN_FIELD = 3e7, BREAKDOWN_VOLTS = 10, BAND_DENSITY = 35; // (√(N_c·N_v), mol/m³, 300 K)
const gapCache = new WeakMap();
// the regions of a gap: [{ r, n, p }], n and p the species of its two bands
export function gapped(model) {
  if (!gapCache.has(model)) {
    const { regions, materials, species } = model.spec;
    gapCache.set(model, regions.flatMap((reg, r) => {
      const mat = materials[reg.material], of = (kind, name) => species.findIndex((sp, i) => mat.present?.[i] && (mat.band?.[i] === kind || sp.name === name));
      if (mat.conductor || !(mat.epsr > 0)) return [];
      const n = of('conduction', 'e-'), p = of('valence', 'h+');
      return n >= 0 && p >= 0 ? [{ r, n, p }] : [];
    }));
  }
  return gapCache.get(model);
}
export function brokenDown(model, u, uLo) {
  const { spec, layout: L } = model, { grid, regions, materials } = spec;
  // (one field can cross from a region into the next: run goes on where they meet)
  let found = null, run = null, worst = null, before = -2;
  for (const { r, n, p } of gapped(model)) {
    if (r !== before + 1) run = null;
    before = r;
    const reg = regions[r], base = materials[reg.material], phi = (g) => { const s = L.slotOf.get(`phi@${g}`); return s === undefined ? NaN : (u[s] + uLo[s]) * model.VT; };
    const banded = base.band?.[n] && base.band?.[p];
    for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
      const h = grid.x[g + 1] - grid.x[g], drop = Math.abs(phi(g + 1) - phi(g)), E = drop / h;
      if (Number.isNaN(E)) continue; // (a face's node whose φ is its other side's: one cell's drop, left out)
      if (!(E > BREAKDOWN_FIELD * 0.1)) { run = null; continue; }
      const m = gradedAt(base, reg, grid.x[g]), gap = model.VT * ((m.mu0[n] + m.mu0[p]) / model.RT + (banded ? 0 : 2 * Math.log(BAND_DENSITY) + 3 * Math.log(spec.T / 300) - Math.log(m.cRef[n] * m.cRef[p])));
      const stands = BREAKDOWN_FIELD * (gap / 1.12) * (gap / 1.12);
      if (!(gap > 0 && E > stands)) { run = null; continue; }
      run ??= { volts: 0, from: grid.x[g], most: 0 };
      run.volts += drop;
      run.to = grid.x[g + 1];
      if (E > run.most) Object.assign(run, { most: E, node: g, gap, stands });
      if (!worst || run.volts > worst.volts) worst = run;
    }
  }
  if (worst?.volts > BREAKDOWN_VOLTS) found = { ...worst, r: grid.nodeRegion[worst.node] };
  if (!found) return [];
  const { r, volts, node, most, gap, stands } = found, where = nodeWords(spec, node), across = found.to - found.from;
  return [{
    code: 'transport.breakdown', where, record: `region:${r}`, node, x: grid.x[node], field: most, volts, gap, severity: volts / BREAKDOWN_VOLTS,
    message: `A real device would have broken down at ${where}: ${figVolts(volts)} lies across ${figLength(across)} there, up to ${fig(most / 1e6)} V/µm, and a band gap of ${fig(gap)} eV stands about ${fig(stands / 1e6)}. driftlet leaves breakdown out, so these voltages and currents aren't a real device's.`,
    fix: "Keep the reverse voltage lower. Where a current is held (I), hold the voltage instead (V) and read the current: past what the light or the junction supplies, only breakdown would carry more.",
    detail: `region:${r}: ${volts.toPrecision(4)} V dropped over ${across.toExponential(3)} m of contiguous cells past ${stands.toExponential(2)} V/m, the field a gap of ${gap.toPrecision(3)} eV stands at light doping (3e7 V/m · (E_g/1.12 eV)²), ${most.toExponential(3)} V/m at most: impact ionization isn't in the model`,
  }];
}

// Electrons or holes drifting faster than a crystal lets them (some 1e5 m/s in silicon, two or three times that in the fastest), where that
// sets the current. The few in a depletion layer or a photodiode outrun it too, and change nothing: slower, there would be more of them, and
// what they carry is what reaches them. It does where a doping sets their number (over OUTRUN_VOLTS of a stretch, or in an undoped bar, neutral
// from end to end), or where they carry more than would fit at that speed: the charge that stands beside them, and the 2ε·V/L² a voltage V
// brings into a length L. Said where the fast stretch takes OUTRUN_VOLTS or more.
const etaSlots = new WeakMap(); // (a layout's slots of the carriers' levels, node by node)
const OUTRUN = 3e5, SATURATED = 1e5, OUTRUN_VOLTS = 0.1; // m/s, m/s, V
export function outrun(model, u, uLo, Vhat) {
  const { spec, layout: L, VT } = model, { grid, regions, materials, species } = spec;
  const carriers = species.flatMap((sp, i) => (sp.name === 'e-' || sp.name === 'h+' ? [i] : []));
  if (!carriers.length) return [];
  if (!etaSlots.has(L)) etaSlots.set(L, ['phi', ...carriers].map((i) => Int32Array.from({ length: grid.nNodes }, (_, g) => L.slotOf.get(i === 'phi' ? `phi@${g}` : `eta@${g}:${i}`) ?? -1)));
  const [phis, ...slots] = etaSlots.get(L), phi = (g) => (phis[g] < 0 ? NaN : u[phis[g]] + uLo[phis[g]]), step = (j, g) => { const a = slots[j][g], b = slots[j][g + 1]; return a < 0 || b < 0 ? NaN : Math.abs(u[b] - u[a] + (uLo[b] - uLo[a])); };
  let amounts = null, run = null;
  const runs = [];
  const density = (g, i) => {
    if (!amounts) { const { amount } = evaluateState(model, u, uLo, Vhat, workspace(model)); amounts = new Map(); for (const st of L.stores) if (st.of === 'species' && !st.isotherm && carriers.includes(st.species) && /^region:/.test(st.record)) amounts.set(`${st.box}:${st.species}`, amount[st.index] / st.measure); }
    return amounts.get(`${g}:${i}`) ?? 0;
  };
  regions.forEach((reg, r) => {
    run = null;
    if (materials[reg.material].conductor) return;
    for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
      const h = grid.x[g + 1] - grid.x[g], m = gradedAt(materials[reg.material], reg, grid.x[g]);
      const push = Math.abs(phi(g + 1) - phi(g)); // (by the field: where few are left, at a contact, they diffuse as fast and it sets nothing)
      const speeds = carriers.map((i, j) => (m.present[i] ? (m.D[i] * Math.min(step(j, g), push)) / h : 0));
      if (!speeds.some((v) => v > OUTRUN)) { run = null; continue; }
      const c = carriers.map((i) => Math.min(density(g, i), density(g + 1, i))), flows = speeds.map((v, j) => (v > 0 ? v * c[j] : 0)), k = flows.indexOf(flows.reduce((a, b) => Math.max(a, b), 0)), i = carriers[k];
      if (!(speeds[k] > OUTRUN)) { run = null; continue; }
      const doping = (reg.fixedProfile ? profileAt(reg.fixedProfile, (grid.x[g] + grid.x[g + 1]) / 2) : reg.fixedCharge) / FARADAY, beside = carriers.reduce((q, i2, j) => (j === k ? q : q + species[i2].z * c[j]), doping);
      if (run?.i !== i) runs.push(run = { r, i, from: grid.x[g], volts: 0, drop: 0, passes: 0, room: 0, held: 0, neutral: true, speed: 0, eps: m.epsr > 0 ? m.epsr * EPS0 : 0 });
      run.volts += step(k, g) * VT; run.drop += push * VT; run.to = grid.x[g + 1];
      run.passes += FARADAY * flows[k] * h; run.room += FARADAY * Math.abs(beside) * h; run.neutral &&= Math.abs(beside + species[i].z * c[k]) < 0.5 * c[k]; if (Math.abs(doping + species[i].z * c[k]) < 0.5 * c[k]) run.held += step(k, g) * VT;
      if (speeds[k] > run.speed) Object.assign(run, { speed: speeds[k], node: g });
    }
  });
  // (what a run carries, and the most that fits at SATURATED, A/m²; a region neutral from end to end holds its number whatever the voltage)
  const size = (q) => q.to - q.from, carries = (q) => q.passes / size(q), most = (q) => (SATURATED * (q.room + (2 * q.eps * q.drop) / size(q))) / size(q);
  const bar = (q) => q.neutral && q.from <= grid.x[grid.regionStart[q.r] + 1] && q.to >= grid.x[grid.regionEnd[q.r] - 1]; // (φ at a contact's node isn't an unknown)
  const worst = runs.filter((q) => q.volts >= OUTRUN_VOLTS && (bar(q) || q.held >= OUTRUN_VOLTS || carries(q) > most(q))).reduce((a, b) => (a?.volts >= b.volts ? a : b), null);
  if (!worst) return [];
  const { r, i, node, speed, volts, from, to } = worst, length = Number(((1.2 * regions[r].length * speed) / OUTRUN).toPrecision(2)), what = species[i].name === 'h+' ? 'holes' : 'electrons';
  return [{
    code: 'transport.outrun', where: nodeWords(spec, node), record: `region:${r}`, node, x: grid.x[node], species: species[i].name, speed, volts, region: regions[r].name, length, severity: speed / OUTRUN,
    message: `The current here may read several times too large: the ${what} at ${nodeWords(spec, node)} move at ${fig(speed / 1000, 2)} km/s, and in a real semiconductor they reach about 100 to 300 and go no faster.`,
    fix: `Make region '${regions[r].name}' longer, length: ${fig(length, 2)} or more at this voltage, or lower the voltage.`,
    detail: `region:${r}: ${species[i].name} at up to ${speed.toExponential(2)} m/s (the lesser of D·|∇μ̄|/RT and μE) over ${(to - from).toExponential(2)} m that takes ${volts.toPrecision(3)} V, carrying ${carries(worst).toExponential(2)} A/m² ${bar(worst) ? 'with the whole region neutral' : worst.held >= OUTRUN_VOLTS ? `their number the doping's over ${worst.held.toPrecision(2)} V of it` : `where ${most(worst).toExponential(2)} would fit at ${SATURATED.toExponential(0)} m/s`}: mobility is a constant here, with no saturation velocity (some ${SATURATED.toExponential(0)} m/s in silicon), so the current grows with the field without end`,
  }];
}

export function cautions(model, u, uLo, Vhat, elapsed = Infinity) {
  const out = [], acc = new Float64Array(2), worst = new Map(); // record → its worst node's
  const { grid, regions, species } = model.spec, deg = new Map();
  for (const st of idealCarriers(model)) {
    const ratio = Math.exp(affine(st.inputs[0], u, uLo, Vhat, acc)); // (an ideal store: c/c_ref = e^ζ)
    if (!(ratio > DEGENERATE)) continue;
    const key = `${grid.nodeRegion[st.box]}:${st.species}`, prev = deg.get(key);
    if (!prev || ratio > prev.ratio) deg.set(key, { st, ratio });
  }
  for (const { st, ratio } of deg.values()) {
    const g = st.box, reg = regions[grid.nodeRegion[g]], name = species[st.species].name, over = ratio / fermiHalf(Math.log(ratio)), off = (fermiHalfInverse(ratio) - Math.log(ratio)) * model.VT;
    out.push({
      code: 'statistics.degenerate', where: nodeWords(model.spec, g), record: st.record, node: g, x: grid.x[g], species: name, ratio, severity: ratio, ...(off <= VISIBLE_VOLTS && { note: true }),
      message: `Voltages can be off by ${figVolts(off)}: ${name} at ${nodeWords(model.spec, g)} is too dense for the Boltzmann statistics used there, which count ${fig(over)} times too many.`,
      fix: `Give ${model.spec.materials[reg.material].name} statistics: [{ type: 'fermi-dirac', species: ['${name}'] }] (beside any it has), or a lower doping or drive.`,
      detail: `region:${grid.nodeRegion[g]}: ${name} reaches ${ratio.toPrecision(3)} of its cRef (the band's effective density of states) at x = ${grid.x[g].toExponential(4)} m under Boltzmann statistics, past ${DEGENERATE}, where they no longer hold (at that level Boltzmann's concentration is ${over.toPrecision(3)} times Fermi–Dirac's): give the material Fermi–Dirac statistics for its ${name}, or ask whether this state is physical`,
    });
  }
  for (const d of dhStores(model)) {
    const at = dhState(d.M, dhZeta(d, u, uLo, Vhat, acc));
    if (!Number.isFinite(at.kappa)) continue; // (past the fold: admissible's)
    const over = Math.max(at.lnGamma, at.kappaA);
    if (!(over > 1)) continue;
    const prev = worst.get(d.st.record);
    if (!prev || over > prev.over) worst.set(d.st.record, { d, at, over });
  }
  for (const { d, at } of worst.values()) {
    // (the ionic strength of the same salt at the law's edge: κa goes as its root, |ln γ| as κa/(1 + κa))
    const { kappaA: k, lnGamma } = at, slope = (lnGamma * (1 + k)) / k, edge = Math.min(1, slope > 1 ? 1 / (slope - 1) : 1), most = (at.ionic * edge * edge) / (k * k);
    out.push({
      code: 'statistics.debye-huckel', where: nodeWords(model.spec, d.st.box), record: d.st.record, node: d.st.box, x: model.spec.grid.x[d.st.box], lnGamma: at.lnGamma, kappaA: at.kappaA, ionic: at.ionic, severity: Math.max(at.lnGamma, at.kappaA),
      message: `The ionic strength at ${nodeWords(model.spec, d.st.box)} is ${fig(at.ionic / 1000)} M, past the ${fig(most / 1000)} M or so where its Debye–Hückel statistics still hold, so concentrations and voltages there are unreliable.`,
      fix: 'Use less salt, or a narrower voltage range.',
      detail: `${where(model, d)}: Debye–Hückel past its range at an ionic strength of ${(at.ionic / 1000).toPrecision(4)} M (the worst node of its model): |ln γ| up to ${at.lnGamma.toPrecision(3)} and κa ${at.kappaA.toPrecision(3)}, where the law asks both ≤ 1 (a first-order theory, its cloud outside a: conditions.js). The state solves the law, but the law no longer describes the solution`,
    });
  }
  for (const w of concentrated(model, u, uLo, Vhat)) out.push(w);
  for (const w of packedPlanes(model, u, uLo, Vhat)) out.push(w);
  for (const w of compressed(model, u, uLo)) out.push(w);
  for (const w of brokenDown(model, u, uLo)) out.push(w);
  for (const w of outrun(model, u, uLo, Vhat)) out.push(w);
  const packed = crowded(out);
  for (const w of unresolved(model, u, uLo, Vhat, elapsed)) out.push(packed.has(`region:${grid.nodeRegion[w.node]}`) ? aside(w) : w);
  // (what a contact's barrier far inside a band makes of its plate's node is the contact's to mend: definition.barrier)
  for (const { side } of (model.spec.warnings ?? []).filter((w) => w.code === 'definition.barrier')) {
    const plate = side === 'left' ? 0 : grid.nNodes - 1;
    out.forEach((w, k) => { if (w.node === plate && ['statistics.degenerate', 'grid.debye'].includes(w.code)) out[k] = aside(w, `that comes of the ${side} contact's zeroCharge`); });
  }
  const drifts = drifting(model, u, uLo, Vhat, elapsed);
  for (const w of drifts) out.push(w);
  // (beside grid.drift in its region, a profile on the move that the grid has in the wrong place: no size to give of what passes)
  for (const w of depleted(model, u, uLo, Vhat, elapsed)) if (!drifts.some((d) => d.record === w.record)) out.push(w);
  if (elapsed < Infinity) for (const w of trapped(model, u, uLo, Vhat, elapsed)) out.push(w);
  // (in the definition's names, as every verb's are: names.js)
  for (const w of out) { w.message = spots(named(model.spec, w.message)); if (w.fix !== undefined) w.fix = spots(named(model.spec, w.fix)); w.detail = named(model.spec, w.detail); w.where = named(model.spec, w.where); if (w.record !== undefined) w.record = named(model.spec, w.record); }
  return out;
}

// each Maxwell–Stefan region with no open end whose compression ε (Σ v̄c = 1 + ε, features.js) has moved
// off 0: a liquid's past LIQUID_SQUEEZE (it is incompressible: its boundary would move, or an osmotic
// pressure rise, neither modelled), a gas's past GAS_SQUEEZE (1 + ε is its pressure ratio p/p₀, but
// its Đ stay the closure's, where they go as 1/p)
export const LIQUID_SQUEEZE = 1e-6, GAS_SQUEEZE = 1e-2;
function compressed(model, u, uLo) {
  const out = [], L = model.layout;
  model.spec.regions.forEach((reg, r) => {
    const ms = model.spec.materials[reg.material].ms, s = L.slotOf.get(`compress@${r}`);
    if (!ms || s === undefined) return;
    const eps = u[s] + uLo[s], gas = ms.closure.total !== null, remedy = `Give that region a contact holding every species${gas ? '' : ' that takes room'}`;
    if (!(Math.abs(eps) > (gas ? GAS_SQUEEZE : LIQUID_SQUEEZE))) return;
    out.push({
      code: 'mixture.compression', where: `region:${r}`, record: `region:${r}`, node: -1, x: NaN, compression: eps, severity: Math.abs(eps),
      message: gas
        ? `The gas in region:${r} is closed in and its pressure is now ${fig(1 + eps, 3)} times the one its diffusion constants hold for, so its flows are off by about that factor.`
        : `What is shown in region:${r} is off: the liquid there is closed in and its volume has changed by ${fig(100 * Math.abs(eps))}%, where a real one would move its boundary or build up pressure.`,
      fix: `${remedy}.`,
      detail: gas
        ? `region:${r}: its gas's pressure is ${(1 + eps).toPrecision(6)} times the closure's (Σ c_i = c_T·(1 + ε), its ends passing more than they let out, or a reaction making moles, in a region with no open end), and its Đ are still the closure's, where a gas's go as 1/p: give it an open end (a contact holding every species), or scale its Đ`
        : `region:${r}: its liquid's volume has moved by ε = ${eps.toPrecision(3)} of the closure's (Σ v̄_i c_i = 1 + ε, in a region with no open end): a liquid doesn't compress, so its boundary would move or its pressure rise (osmosis), neither modelled. What makes or takes volume there (its ends, a port, a reaction) doesn't balance: give it an open end (a contact holding every species)`,
    });
  });
  return out;
}

// Where a layer forms, and how well the grid resolves it. Every node of a material that screens on the grid
// (ε > 0, charged species stored at the node, conductors aside) whose net charge is more than LAYER (1%) of
// its gross, |ρ|/(F·Σ|z|c + |ρ_fixed|), a gate's along the region counted with it: a contact's plate, a face's sides, a junction, a depletion edge
// inside a region, a gate's end. Consecutive such nodes are one layer. A node's resolution is its cell
// (the longer of its segments in its region) over its local Debye length, √(εRT/(F²Σz²c)) from its stored
// concentrations. A layer at a wall (a contact's plate or pinned φ, a capacitive or conductor face, a port
// with a capacitance) is read at its wall node, where its charge sits densest; one with no wall (a junction,
// a depletion edge) at its worst node (a depleted node has a long λ_D: its edges, where the carriers come
// back, carry the resolution). Every kind is read, not faces' alone: a plate at a contact at 10 λ_D is +138%
// off, a junction at 8 λ_D 3–4%. Each kind has its error law, e ≈ A·resolution², measured against the finest
// of seven or eight grids: an electrode's reaction current, through its Frumkin factor, A 0.36–0.42 at +0.3 V
// and 0.06–0.17 at −0.3 V on a thin cell (0.42 taken); a plate's charge, A 0.08–0.13 at resolutions 0.06–0.48
// on a blocking salt cell (0.13 taken; below 0.06 the reference's own error shows); a junction's current, A
// 0.0002–0.0012 on a pn diode at 0.5 and −1 V, resolutions 0.4–9.5 (0.0012 taken). It warns where
// A·resolution² passes ACCURACY, 1%: past resolutions of 0.15 at an electrode, 0.28 at a plate and 2.9 at a
// junction. Measured on three devices, not proved: the law is a measured worst, an order of magnitude past
// resolution ~1, where the error grows slower than r².
const LAYER = 1e-2, ACCURACY = 1e-2;
export const LAYER_LAW = Object.freeze({ electrode: 0.42, plate: 0.13, junction: 0.0012 });
// (a layer is the kind of the place it touches, an electrode before a plate before a junction; its
// resolution its worst node's)
const PRIORITY = { junction: 0, plate: 1, electrode: 2 };
const layerCache = new WeakMap();
function layerNodes(model) {
  if (!layerCache.has(model)) {
    const { spec, layout: L } = model, { grid, regions, materials, faces, contacts, ports = [] } = spec, nodes = [];
    const kind = new Map();
    faces.forEach((fc, f) => {
      const k = fc.structure === 'conductor' ? 'electrode' : fc.structure === 'capacitive' ? 'plate' : null;
      if (k) for (const g of [grid.regionEnd[f], grid.regionStart[f + 1]]) kind.set(g, k);
    });
    for (const [side, g] of [['left', 0], ['right', grid.nNodes - 1]]) {
      const t = contacts[side]?.phi?.type;
      if (t === 'capacitive' || t === 'pinned') kind.set(g, 'plate');
    }
    // Only a physical boundary has a half-box. A distributed port is a wall for the error law alone.
    const edges = new Map(), disp = new Map();
    if (kind.size) for (const c of L.channels) if (c.id.startsWith('disp@')) disp.set(+c.id.slice(5), c);
    for (const g of kind.keys()) {
      const r = grid.nodeRegion[g], start = grid.regionStart[r], end = grid.regionEnd[r], dir = g === start ? 1 : -1;
      const side = dir > 0 ? contacts.left : contacts.right, face = faces[dir > 0 ? r - 1 : r];
      const blocked = face
        ? (face.reactions ?? []).every(switchedOff) && !face.surface?.length && !face.inner?.some(Boolean) && face.links.every((l) => l === 'blocked' || switchedOff(l))
        : side.links.every((l) => l.type === 'blocked');
      const b = Math.floor((start + end) / 2), first = disp.get(Math.min(g, g + dir));
      if (first) edges.set(g, { dir, first, blocked, b, inner: end - start > 1 ? disp.get(Math.min(b, b - dir)) : null });
    }
    for (const p of ports) if (p.capacitance) for (const { g } of p.nodes) kind.set(g, 'plate');
    // (each box's charged species stores, in the stores' order, once: filtered per node it would be quadratic
    // in the nodes)
    const charged = new Map();
    for (const st of L.stores) {
      if (!(st.of === 'species' && !st.isotherm && st.measure > 0 && st.charge !== 0)) continue;
      if (!charged.has(st.box)) charged.set(st.box, []);
      charged.get(st.box).push(st);
    }
    for (let g = 0; g < grid.nNodes; g++) {
      const r = grid.nodeRegion[g], reg = regions[r], base = materials[reg.material];
      if (base.conductor) continue;
      const mat = gradedAt(base, reg, grid.x[g]);
      if (!(mat.epsr > 0)) continue;
      const stores = charged.get(g) ?? [];
      if (!stores.length) continue;
      const lo = g > grid.regionStart[r] ? grid.segLength[g - 1] : 0, hi = g < grid.regionEnd[r] ? grid.segLength[g] : 0;
      const fixed = (reg.fixedProfile ? profileAt(reg.fixedProfile, grid.x[g]) : reg.fixedCharge) / FARADAY;
      nodes.push({ g, epsr: mat.epsr, cell: Math.max(lo, hi), fixed, stores, kind: kind.get(g) ?? 'junction' });
    }
    // (and the gates' plates along the region: under one the ions answer it, no layer)
    const plates = new Map();
    for (const st of L.stores) if (st.of === 'charge' && st.record.startsWith('port:')) plates.set(st.box, [...(plates.get(st.box) ?? []), st]);
    for (const n of nodes) n.plates = plates.get(n.g) ?? [];
    for (const edge of edges.values()) edge.bulk = charged.get(edge.b);
    layerCache.set(model, nodes.length ? { nodes, edges, vol: grid.vol, ws: null } : null);
  }
  return layerCache.get(model);
}

// the sort of layer a node's charge is (the error law's): 'electrode', 'plate' or 'junction'
export const layerKind = (model, node) => layerNodes(model)?.nodes.find(({ g }) => g === node)?.kind ?? 'junction';

// Gauss in the wall box, in mol of charge. A wide box dilutes even a whole layer below
// LAYER. Count it too when it screens at least 1% of the wall displacement, above the
// same 1e-9 of gross charge that check's grid comparison treats as round-off.
const CHARGE_FLOOR = 1e-9;
function wallCharge(grid, n, edge, net, ws) {
  const box = net * grid.vol[n.g], q = edge.dir * ws.rate[edge.first.index] * edge.first.scale - box;
  const fraction = -box / q;
  return fraction > ACCURACY && Number.isFinite(fraction) ? { q, boxFraction: fraction } : null;
}

// At a blocking end of a uniform ideal electrolyte at rest, Π − D²/(2ε) is constant.
// Keep D at an interior node b even in a thin slit, reconstructed from its wall-side segment.
function pressureRatio(model, n, edge, q, ws) {
  const { grid, regions, materials, geometry, ports, reactions, light } = model.spec;
  const { b, bulk, dir, inner } = edge, reg = regions[grid.nodeRegion[n.g]], mat = materials[reg.material];
  if (!edge.blocked || !inner || !bulk || geometry.type !== 'planar' || ports.length || reactions.some((rx) => rx.runs.some(Boolean)) || light.length ||
      reg.fixedCharge || reg.fixedProfile || reg.gradeEpsr || reg.grade.some(Boolean) || reg.velocity || reg.mixing ||
      mat.ms || mat.models?.length || n.stores.some((st) => st.law.name !== 'ideal' || !(mat.D[st.species] > 0))) return;
  // c_w = c_b exp(z t). Sum the linear terms together: the salt pressure difference can
  // be many digits smaller than either ion's contribution near zero charge.
  const concentration = (st) => ws.amount[st.index] / st.measure;
  const t = Math.log(concentration(n.stores[0]) / concentration(bulk[0])) / bulk[0].charge;
  let net = 0, excess = 0;
  for (const st of bulk) {
    const c = concentration(st), x = st.charge * t;
    net += st.charge * c;
    excess += c * (Math.expm1(x) - x);
  }
  const db = dir * ws.rate[inner.index] + net * grid.segLength[Math.min(b, b - dir)] / 2;
  const support = db * db + 2 * n.epsr * EPS0 * model.RT / (FARADAY * FARADAY) * (excess + net * t);
  const ratio = Math.abs(q) / Math.sqrt(support);
  if (Number.isFinite(ratio)) return ratio;
}

// each layer at the state: { kind, node, cell, debye, resolution, error (A·resolution²) } at its worst node
export function layerResolution(model, u, uLo, Vhat, elapsed) {
  const at = layerNodes(model);
  if (!at) return [];
  at.ws ??= workspace(model);
  evaluateState(model, u, uLo, Vhat, at.ws);
  const out = [];
  let run = null, last = -2;
  for (const n of at.nodes) {
    let s2 = 0, gross = Math.abs(n.fixed), net = n.fixed;
    for (const st of n.stores) {
      const c = at.ws.amount[st.index] / st.measure;
      s2 += st.charge * st.charge * c; gross += Math.abs(st.charge) * c; net += st.charge * c;
    }
    for (const st of n.plates) net += (st.charge * at.ws.amount[st.index]) / at.vol[n.g];
    const strong = Math.abs(net) > LAYER * gross;
    const edge = at.edges.get(n.g);
    if (!strong && !(edge && Math.abs(net) > CHARGE_FLOOR * gross)) continue;
    const charge = edge && wallCharge(model.spec.grid, n, edge, net, at.ws);
    if (!strong && !charge) continue;
    const debye = s2 > 0 ? Math.sqrt((n.epsr * EPS0 * model.RT) / (FARADAY * FARADAY * s2)) : Infinity, resolution = n.cell / debye;
    const here = { node: n.g, cell: n.cell, debye, resolution }, wall = n.kind !== 'junction';
    if (charge && elapsed !== undefined) {
      here.boxFraction = charge.boxFraction;
      if (elapsed === Infinity) here.pressureRatio = pressureRatio(model, n, edge, charge.q, at.ws);
    }
    // A dilute wall stands alone so it cannot merge or reclassify a neighbouring layer.
    if (!strong) {
      out.push({ kind: n.kind, from: n.g, to: n.g, worst: here, wall: here });
      continue;
    }
    if (!run || n.g !== last + 1) out.push(run = { kind: n.kind, from: n.g, to: n.g, worst: here, wall: wall ? here : null });
    else {
      run.to = n.g;
      if (PRIORITY[n.kind] > PRIORITY[run.kind]) run.kind = n.kind;
      if (resolution > run.worst.resolution) run.worst = here;
      if (wall && !(run.wall?.resolution >= resolution)) run.wall = here;
    }
    last = n.g;
  }
  // (a layer at a wall is read at the wall, where its charge sits densest; one with none at its worst node)
  return out.map(({ kind, from, to, worst, wall }) => {
    const at = wall ?? worst;
    return { kind, from, to, ...at, readAt: wall ? 'wall' : 'worst', error: LAYER_LAW[kind] * at.resolution * at.resolution };
  });
}

const UNRESOLVED = 0.1;
const KIND_READS = { electrode: 'The reaction current', plate: 'The charge', junction: 'The current through the layer of charge' };
const KIND_WORDS = { electrode: "an electrode's reaction current, through its Frumkin factor", plate: "a plate's charge", junction: "a junction's current" };
function unresolved(model, u, uLo, Vhat, elapsed) {
  const out = [];
  for (const l of layerResolution(model, u, uLo, Vhat, elapsed)) {
    const { boxFraction, pressureRatio: ratio } = l;
    if (!(l.error > ACCURACY || ratio > 1 + ACCURACY)) continue;
    // (the span's ends to as many digits as tell them apart, not 'x = 0.000005 to 0.000005 m')
    const x = model.spec.grid.x, digits = (a, b) => { let p = 4; while (p < 15 && Number(a.toPrecision(p)) === Number(b.toPrecision(p))) p++; return p; };
    const p = l.from === l.to ? 4 : digits(x[l.from], x[l.to]), m = (v) => Number(v.toPrecision(p)), span = l.from === l.to ? `node ${l.node}` : `nodes ${l.from}–${l.to}, x = ${m(x[l.from])} to ${m(x[l.to])} m`;
    // (the law was measured to an order of magnitude past resolution 1; past 10% its number means nothing, as
    // '0.0012·49² = 2.9e+2%' would say of Donnan layers whose E is right to 0.04%)
    const size = l.error <= UNRESOLVED ? `carries an error of about ${LAYER_LAW[l.kind]}·${l.resolution.toPrecision(2)}² = ${(100 * l.error).toPrecision(2)}%` : `is unresolved there: the error law measured for such layers would give ${LAYER_LAW[l.kind]}·${l.resolution.toPrecision(2)}², past ${100 * UNRESOLVED}%, beyond where it was measured, so it can't size this error (which may be anything up to the reading's own size)`;
    const lead = `a layer the grid doesn't resolve (${span}): at its ${l.readAt === 'wall' ? 'wall' : 'worst node'} the cell, ${l.cell.toPrecision(3)} m, is ${l.resolution.toPrecision(3)} times the local Debye length (${l.debye.toPrecision(3)} m)`;
    const boxed = Math.abs(boxFraction - 1) < ACCURACY && l.resolution > 1;
    const balance = ratio > 1 + ACCURACY
      ? `. The wall charge is ${ratio.toPrecision(3)} times what the ion pressure and the field inside the solution support at equilibrium. This measures a mismatch in the diffuse layer (a plate's charge can change much less with a capacitor in series). It gives no error estimate for the terminal reading.`
      : boxed
      ? '. The first half-cell alone screens essentially the entire wall charge. The grid cannot show how that charge spreads out in the layer.'
      : `, so what reads it ${size} (${KIND_WORDS[l.kind]}, by an error law measured on such layers (docs/internals.md, "Messages, warnings"), a worst case below resolution 0.5 and an order of magnitude past 1)`;
    const refine = ratio > 1 + ACCURACY || boxed
      ? ` Reduce hmin and the grid ratio near this wall until the layer charge settles.`
      : `: give the region a finer hmin there (cells of ${(Math.sqrt(ACCURACY / LAYER_LAW[l.kind]) * l.debye).toPrecision(2)} m for ${100 * ACCURACY}%)`;
    // (a cell its law puts at half that error: a finer grid shows the wall denser, its Debye length shorter)
    // (and where its first cell is short enough already, the pressure balance sees the ones after it)
    const short = !(l.error > ACCURACY), cut = short ? growSlower(model.definition, model.spec, l.node) : cutCells(model.definition, model.spec, l.node, Math.sqrt(ACCURACY / LAYER_LAW[l.kind] / 2) * l.debye), reads = KIND_READS[l.kind];
    const at = nodeWords(model.spec, l.node), off = ratio > 1 + ACCURACY ? `The charge at ${at} and the ions drawn beside it disagree by ${ratio < 2 ? `${fig(100 * (ratio - 1))}%` : `a factor of ${fig(ratio)}`}`
      : boxed || l.error > UNRESOLVED ? `${reads} at ${at} may be well off` : `${reads} at ${at} may be off by about ${fig(100 * l.error)}%`;
    out.push({
      ...(boxFraction !== undefined && { boxFraction, boxed }), ...(ratio !== undefined && { pressureRatio: ratio }),
      code: 'grid.debye', where: `the layer at ${nodeWords(model.spec, l.node)}`, kind: l.kind, node: l.node, x: model.spec.grid.x[l.node], cell: l.cell, debye: l.debye, resolution: l.resolution, error: l.error, span: [l.from, l.to], severity: l.resolution,
      message: `${off}: the grid this was calculated on is too coarse for ${l.kind === 'junction' && off.startsWith(reads) ? 'it' : 'the layer of charge there'}, about ${figLength(l.debye)} thick.`,
      regrid: cut.regrid, fix: `${cut.words} (its cells ${short ? 'lengthen too fast from there' : `are ${figLength(l.cell)} long there now`}).`,
      detail: lead + balance + refine,
    });
  }
  return out;
}

// Where a varying flux drifts through long cells. Scharfetter–Gummel's flux through a cell is exact for a
// flux constant across it; where the flux varies, N(x) = N₀ + s·x, the scheme's is N's average weighted by
// e^{−Pe·x/h} from the upstream end, off the midpoint's by λ(Pe)·s·h, λ(Pe) = (coth(Pe/2) − 2/Pe)/2, Pe
// the cell's drift in RT (z·Δφ̂ + Δμ°/RT, less a flow's v·h/D). λ ≈ Pe/12 for a short cell (second order);
// λ → 1/2 for a long one, the upstream value (first order): a diffusion (Pe/2)·coth(Pe/2) times the
// species' own along the drift, which spreads a drifting packet and shifts a swept-out profile upstream.
// What that moves is the species' concentration: a flux error δN at a cell moves δN·τ of it, τ = c_up·(cell
// volume)/N₁ the cell's residence time, N₁ its one-way flux (|∂N/∂η|; ≈ |N| where drift carries it, ≫ |N|
// in a depletion region, where a flux error barely moves the profile; with a region's eddy mixing D_m, its
// D_m·c_up/h beside), once the profile has had τ to
// follow: a stepped state's clock time t since a solve's or cold start's 0 (elapsed: advance passes it)
// caps it at δN·t, so a state just after a jump, where every flux is far from its balance, moves nothing
// yet; a steady state's has had all the time it needs. So each region and species, over its cells of
// Pe > DRIFT_PE: error = Σ λ·s·h·min(τ, t) / (its amount in the region), s·h the mean of the cell's two
// boxes' net divergences, warned past DRIFT_ERROR at its largest cell's numbers. A flux that is
// round-off of what its cells carry one way (below DRIFT_FLOOR of it: an equilibrium) is left alone.
// Measured, not proved: a lit 300 µm n-Si bar's photocurrent was off by 0.8–1.6 times this error at 1,
// 10 and 100 V on grids of 55 to 1227 nodes; a hole packet's spreading in n-Si at 100 V/cm, 1.11 to 3.9
// times D* on cells of 3 to 20 µm, read 0.004 to 0.06 (in a transient it is the profile's misplacement
// now, not the spread it has accumulated, which is larger by about the widths it has moved); a lit GaAs
// junction, its photocarriers swept across a depletion region on cells of 3 kT, 4e-8; a reverse-biased
// Si diode's generated holes, swept likewise, 4.1e-3; a lit p-i-n's holes in its i region at 0.45 V,
// 6.4e-3, their amount 0.69% off a grid four times finer. DRIFT_ERROR is check()'s tolerance, a plot's
// accuracy: the error past which a learner could see it.
export const DRIFT_PE = 1, DRIFT_ERROR = 1e-2;
const DRIFT_FLOOR = 1e-9, DRIFT_AIM = 1e-3;
const driftCache = new WeakMap();
function driftCells(model) {
  if (!driftCache.has(model)) {
    const { spec, layout: L } = model, groups = new Map();
    for (const c of L.channels) {
      const m = /^sg@(\d+):(\d+)$/.exec(c.id);
      if (!m || !c.law || !c.affinity || !c.inputs?.length) continue;
      const g = +m[1], i = +m[2], key = `${spec.grid.nodeRegion[g]}:${i}`;
      if (!groups.has(key)) groups.set(key, { cells: [], stores: [] });
      groups.get(key).cells.push({ g, c });
    }
    // each group's bulk stores of its species, by node (the amount it holds; c = amount/measure)
    for (const st of L.stores) {
      if (st.of !== 'species' || st.isotherm || !(st.measure > 0)) continue;
      const grp = groups.get(`${spec.grid.nodeRegion[st.box]}:${st.species}`);
      if (grp) grp.stores.push(st);
    }
    const out = [];
    for (const [key, { cells, stores }] of groups) {
      if (cells.length < 2 || !stores.length) continue;
      const [r, i] = key.split(':').map(Number), byNode = new Map(stores.map((st) => [st.box, st]));
      out.push({ r, i, cells: cells.sort((a, b) => a.g - b.g), stores, byNode });
    }
    let arity = 0;
    for (const c of L.channels) arity = Math.max(arity, c.inputs?.length ?? 0, c.law?.arity ?? 0);
    driftCache.set(model, { groups: out, ws: null, slope: new Float64Array(arity) });
  }
  return driftCache.get(model);
}
const lambdaOf = (P) => (P < 1e-3 ? P / 12 : (1 / Math.tanh(P / 2) - 2 / P) / 2);
function drifting(model, u, uLo, Vhat, elapsed) {
  const at = driftCells(model);
  if (!at.groups.length) return [];
  at.ws ??= workspace(model);
  evaluateState(model, u, uLo, Vhat, at.ws);
  const { spec } = model, { grid, species } = spec, acc = new Float64Array(2), out = [], slope = at.slope;
  const cAt = (grp, g) => { const st = grp.byNode.get(g); return st ? at.ws.amount[st.index] / st.measure : NaN; };
  for (const grp of at.groups) {
    const { r, i, cells } = grp, mixing = spec.regions[r].mixing > 0 ? spec.regions[r].mixing : 0, n = cells.length, N = new Float64Array(n), d = new Float64Array(n), gross = new Float64Array(n);
    let Nmax = 0, gmax = 0, amount = 0;
    cells.forEach(({ c }, k) => {
      const x = c.inputs.map((q) => affine(q, u, uLo, Vhat, acc)), a = c.affinity.input < 0 ? x.length + c.affinity.input : c.affinity.input;
      N[k] = at.ws.rate[c.index] * c.scale;
      c.law.value(c.params, x, slope);
      gross[k] = Math.max(Math.abs(N[k]), Math.abs(slope[a] * c.scale));
      d[k] = x[x.length - 1] - (c.law.name === 'sgFlow' ? c.params[1] : 0);
      Nmax = Math.max(Nmax, Math.abs(N[k]));
      gmax = Math.max(gmax, gross[k]);
    });
    for (const st of grp.stores) amount += at.ws.amount[st.index];
    if (!(Nmax > DRIFT_FLOOR * gmax) || !(amount > 0)) continue;
    let error = 0, worst = null;
    for (let k = 0; k < n; k++) {
      const P = Math.abs(d[k]);
      if (!(P > DRIFT_PE) || !(gross[k] > 0)) continue;
      const left = k > 0 ? Math.abs(N[k] - N[k - 1]) : NaN, right = k < n - 1 ? Math.abs(N[k + 1] - N[k]) : NaN;
      const s = Number.isNaN(left) ? right : Number.isNaN(right) ? left : (left + right) / 2;
      const g = cells[k].g, h = grid.segLength[g], up = cAt(grp, d[k] > 0 ? g + 1 : g);
      const residence = (up * h * grid.segArea[g]) / (gross[k] + (mixing * up * grid.segArea[g]) / h), part = lambdaOf(P) * s * Math.min(residence, elapsed);
      if (!(part > 0)) continue;
      error += part;
      if (!(worst?.part >= part)) worst = { k, P, part };
    }
    error /= amount;
    if (!(error > DRIFT_ERROR) || !worst) continue;
    const g = cells[worst.k].g, h = grid.segLength[g], z = species[i].z, name = species[i].name, flow = cells[worst.k].c.law.name === 'sgFlow';
    const length = h / worst.P, diffusion = (worst.P / 2) / Math.tanh(worst.P / 2), field = z !== 0 && !flow ? (worst.P * model.RT) / (FARADAY * Math.abs(z) * h) : NaN;
    // the cell that brings the error to DRIFT_AIM, the error going as λ(Pe)·h (each cell's divergence and
    // volume as h, their number as 1/h): λ(Pe·f)·f = λ(Pe)·DRIFT_AIM/error, f by bisection (λ(P)·P increases)
    const target = (lambdaOf(worst.P) * DRIFT_AIM) / error;
    let lo = 0, hi = 1;
    for (let it = 0; it < 60; it++) { const f = (lo + hi) / 2; if (lambdaOf(worst.P * f) * f > target) hi = f; else lo = f; }
    const hmax = lo * h, m = (v) => Number(v.toPrecision(2)).toExponential();
    const by = Number.isFinite(field) ? `a field of ${m(field)} V/m: kT/(${Math.abs(z) === 1 ? '' : Math.abs(z)}qE) is ${m(length)} m` : `a flow: D/v is ${m(length)} m`;
    const cut = cutCells(model.definition, model.spec, g, hmax, true);
    out.push({
      code: 'grid.drift', where: `region:${r}`, record: `segments:${r}`, species: name, node: g, x: grid.x[g], cell: h, drift: worst.P, field, length, hmax, diffusion, error, shift: lambdaOf(worst.P) * h, severity: error,
      message: `About ${fig(100 * error)}% of the ${name} in region:${r} is drawn in the wrong place, and ${elapsed === Infinity ? 'a current it carries can be off by about as much' : `a moving packet of it spreads ${fig(diffusion)} times too fast`}: the grid this was calculated on is too coarse for anything moving this fast.`,
      regrid: cut.regrid, fix: `${cut.words}.`,
      detail: `region:${r}: ${name} drifts through cells of ${m(h)} m at ${worst.P.toPrecision(2)} kT each (${by}) where its flux varies, worst at x = ${m(grid.x[g])} m. Scharfetter–Gummel is first order there: it acts as a diffusion ${diffusion.toPrecision(2)} times ${name}'s own along the drift (a moving packet spreads too fast, a profile swept out sits upstream), moving about ${(100 * error).toPrecision(2)}% of the region's ${name}. An hmax of ${m(hmax)} m there should bring that to ${100 * DRIFT_AIM}% (cells shorter than ${m(length)} m make it second order): dev.regrid, then compare`,
    });
  }
  return out;
}

// Where a strictly neutral region's ions run out inside a cell. Scharfetter–Gummel takes the field constant across a
// cell; where a current drains a salt the field goes as 1/c, so the grid passes more than the solution could, and a
// limiting current goes on climbing with the voltage. How much is exact for ideal ions: with fluxes N_i constant
// in a cell, Nernst–Planck sums to Σc_i′ = −ΣN_i/D_i + ρφ̂′, ρ = −Σz_i c_i the charge that can't move (a membrane's, a porous electrode's double layer's), whatever the field, so what the cell's
// own Σc_i moves by, less that, is the salt it has misplaced. Its sum over the region's cells over the fall the fluxes ask for,
// E = Σ|lost| / Σ_cells Σ_i |N_i|h/D_i, is the share of the flow the grid has made: binary salts against their closed form at
// any drive, and mixtures and an ion-exchange membrane's polarisation against fine grids, read 1 − I/I_grid = E to three digits
// where the region is what limits the current. Where something else does (a slow reaction, a resistance) the flow is off by less.
// What also drives an ion in a cell (a graded μ° or c_ref, an activity, a flow), and a ρ that varies, are taken by the
// trapezoid, its uncertainty (half the product of the two changes) allowed: at equilibrium, where the flux law is
// exact, lost is 0. Eddy mixing D_m carries in parallel: each term is over D + D_m. A liquid with one ion passing has its own
// sum below (liquidLoss). (code 'grid.depleted': species, the ions that fall there by over half,
// cell, severity the share made, below, error what passes over what could, less 1)
const DEPLETED_AIM = VISIBLE / 2, CONTENT_FLOOR = 1e-6, IMMOBILE = 1e-9;
const neutralCache = new WeakMap();
function neutralCells(model) {
  if (!neutralCache.has(model)) {
    const { spec, layout: L, RT } = model, { grid, regions, materials, species } = spec, channels = new Map(), stores = new Map(), out = [];
    regions.forEach((reg, r) => {
      const mat = materials[reg.material];
      if (mat.conductor || mat.ms || mat.epsr > 0 || reg.gradeEpsr) return;
      const ions = species.map((_, i) => i).filter((i) => species[i].z !== 0 && mat.present[i]), fastest = ions.reduce((m, i) => Math.max(m, mat.D[i]), 0), moving = ions.filter((i) => mat.D[i] > IMMOBILE * fastest);
      if (moving.length > 1) out.push({ r, mat, reg, moving, cells: [], sealed: [1, -1].some((s) => moving.every((i) => species[i].z * s < 0 || !L.readbacks.some((rb) => rb.kind === 'supply' && rb.species === i))) });
    });
    if (out.length) {
      for (const c of L.channels) if (/^(sg|mix)@/.test(c.id)) channels.set(c.id, c);
      for (const st of L.stores) if (/^region:/.test(st.record) && st.of === 'species' && st.measure > 0) stores.set(`${st.box}:${st.species}`, st);
    }
    for (const { r, mat, reg, moving, cells } of out) {
      const mix = reg.mixing > 0 ? reg.mixing : 0;
      for (let g = grid.regionStart[r]; g < grid.regionEnd[r]; g++) {
        const flux = moving.map((i) => channels.get(`sg@${g}:${i}`)), at = (i) => [stores.get(`${g}:${i}`), stores.get(`${g + 1}:${i}`)];
        if (flux.some((c) => !c) || moving.some((i) => at(i).some((st) => !st))) continue;
        const mL = gradedAt(mat, reg, grid.x[g]), mR = gradedAt(mat, reg, grid.x[g + 1]), D = gradedAt(mat, reg, 0.5 * (grid.x[g] + grid.x[g + 1])).D, first = moving[0];
        cells.push({
          g, h: grid.segLength[g],
          // (own: the first ion's drift but for φ̂'s step; even: nothing else drives an ion there, read so where a concentration underflows)
          own: (mR.mu0[first] - mL.mu0[first]) / RT - Math.log(mR.cRef[first] / mL.cRef[first]),
          even: !reg.grade.some(Boolean) && flux.every((c) => c.law.name === 'sg' || c.law.name === 'sg-flow'),
          ions: moving.map((i, k) => ({ i, z: species[i].z, D: D[i], share: D[i] / (D[i] + mix), c: flux[k], mix: mix ? channels.get(`mix@${g}:${i}`) : null, Pe: flux[k].law.name === 'sg-flow' ? flux[k].params[1] : 0, at: at(i) })),
        });
      }
    }
    neutralCache.set(model, { regions: out.filter((q) => q.cells.length), ws: null });
  }
  return neutralCache.get(model);
}
// A steady liquid between reversible electrodes, or one against a bath. Only one ion passes, so the
// electrode's supply is its lab flux and the solvent is stagnant even where the volume moves.
function liquidLoss(model, mat, ws) {
  const { spec, layout: L } = model, { grid, regions: [reg], species } = spec, { list, w, closure: { solvent } } = mat.ms;
  const ions = list.filter((i) => species[i].z).map((i) => ({ i })), u = w[list.indexOf(solvent)], last = grid.nNodes - 1;
  if (!u || ions.length !== list.length - 1 || reg.fixedCharge !== 0 || spec.geometry.type !== 'planar' || spec.ports.length || spec.reactions.some((rx) => rx.runs.some(Boolean)) || spec.light.length) return [];
  const [el, far] = [0, last].map((g) => L.readbacks.filter((b) => b.kind === 'supply' && b.node === g)).sort((a, b) => a.length - b.length);
  const sealed = far.length === 1;
  if (el.length !== 1 || !el[0].gauge || (!sealed && far.length !== list.length) || !far.some((b) => b.species === el[0].species)) return [];
  const flux = ws.R[el[0].index - L.n] / mat.D[el[0].species], low = flux < 0 ? el[0].node : last - el[0].node, high = last - low, sign = low === 0 ? 1 : -1;
  const c = Array.from({ length: grid.nNodes }, () => []);
  for (const st of L.stores) if (st.of === 'species' && st.measure > 0) c[st.box][st.species] = ws.amount[st.index] / st.measure;
  const q = c.map((v) => ions.reduce((sum, { i }) => sum + v[i], 0)), s = c.map((v) => v[solvent]);
  const asked = Math.abs(flux) * reg.length;
  if ((!sealed && flux >= 0) || !(asked > CONTENT_FLOOR * q[high] && 2 * q[low] < q[low + sign])) return [];
  // Integrate −t dη_S along the chord in (q, s), exact for a binary salt. The shortfalls add with their signs.
  let lost = 0, moment = 0, held = 0, worst = null;
  for (let g = 0; g < last; g++) {
    const h = grid.segLength[g], m = (q[g] + q[g + 1]) / 2, dq = q[g + 1] - q[g], ds = s[g + 1] - s[g];
    const dG = (u * (m + (s[g] + s[g + 1]) / 2) - 1) * (dq + ds) + (ds ? ((dq * s[g]) / ds - q[g]) * Math.log1p(ds / s[g]) : dq);
    const here = Math.abs(flux) * h - sign * dG;
    held += m * h; lost += here; moment += here * m;
    if (!worst || here > worst.here) worst = { g, h, here, ions };
  }
  // Restore the sealed mean by trimming R off the rich end of G. There q changes at 1/G′.
  const mean = held / reg.length, b = q[high] - mean, K = mean * lost - moment, x = u * (q[high] + s[high]) - 1;
  const slope = 1 / (u * s[high]) + (x * x) / (u * q[high]), R = sealed ? (2 * K) / (b + Math.sqrt(b * b - (2 * K) / slope)) : 0;
  const made = (lost + R) / asked;
  if (!(made > 0 && made < 1)) return [];
  worst.ends = [worst.g, worst.g + 1].map((g) => ions.map(({ i }) => c[g][i]));
  return [{ r: 0, cells: [], asked, made, worst, liquid: true }];
}
// each such region: { r, cells, asked, content (its ions' largest concentration), worst: its cell that has lost most, made: the
// share of what passes that the grid has made }. made is E beside a bath, which holds one end's concentration. Salt sealed in (no terminal
// supplies its anions, a battery's, or its cations) has its mean held instead, and what one end has lost the other has gained: with the
// profile's line moved by d = Σ|lost|, I_grid/I = (1 + d/2c̄)/(1 − E), c̄ the ions' mean (twice the error, at the limit).
function thinned(model, u, uLo, Vhat, elapsed = Infinity) {
  const at = neutralCells(model), { regions, materials } = model.spec, mat = regions.length === 1 ? materials[regions[0].material] : null;
  if (!at.regions.length && !(mat?.ms?.pressure && elapsed === Infinity)) return [];
  at.ws ??= workspace(model);
  const ws = evaluateState(model, u, uLo, Vhat, at.ws), acc = new Float64Array(2), value = (f) => affine(f, u, uLo, Vhat, acc), conc = (st) => ws.amount[st.index] / st.measure;
  if (mat?.ms) return elapsed === Infinity ? liquidLoss(model, mat, ws) : [];
  return at.regions.map(({ r, cells, sealed }) => {
    let asked = 0, lost = 0, signed = 0, moment = 0, content = 0, held = 0, length = 0, worst = null;
    for (const cell of cells) {
      const { h, own, even, ions } = cell, dPhi = (value(ions[0].c.inputs.at(-1)) - own) / ions[0].z;
      let netL = 0, netR = 0, share = 1, moved = 0, unsure = 0;
      for (const { z, D, share: part, c, mix, Pe, at: [a, b] } of ions) {
        const cL = conc(a), cR = conc(b);
        netL += z * cL; netR += z * cR; held += (h * (cL + cR)) / 2;
        const other = (even ? 0 : value(c.inputs.at(-2)) - Math.log(cR / cL) - z * dPhi) - Pe, N = ws.rate[c.index];
        moved += cR - cL + (N * h) / D + ((cL + cR) / 2) * other; unsure += Math.abs((cR - cL) * other) / 2;
        asked += (Math.abs(N + (mix ? ws.rate[mix.index] : 0)) * h * part) / D; content = Math.max(content, cL, cR); share = Math.min(share, part);
      }
      moved += ((netL + netR) / 2) * dPhi; unsure += Math.abs((netR - netL) * dPhi) / 2;
      const here = Math.max(0, Math.abs(moved) - unsure) * share;
      // For a sealed binary, −moved is the missing rise in total ions. Its moment fixes the two ends at fixed mean.
      signed += moved; moment += (length + h / 2) * moved;
      lost += here; length += h;
      if (!(worst?.here >= here)) worst = { ...cell, here, ends: [0, 1].map((e) => ions.map((q) => conc(q.at[e]))) };
    }
    return { r, cells, asked, content, worst, endLoss: [moment / length - signed, moment / length], made: asked > CONTENT_FLOOR * content ? 1 - (1 - lost / asked) / (1 + (sealed ? (lost * length) / (2 * held) : 0)) : 0 };
  });
}
// the share of what passes that the grid has made, where a state's ions run out: what passes less this share of it is what
// the solution could carry (0 where it isn't judged)
export const gridPasses = (model, { u, uLo, driveSample, controls }) => thinned(model, u, uLo, driveSample ?? model.driveSample(controls ?? {})).reduce((m, { made }) => (made > m && made < 1 ? made : m), 0);
function depleted(model, u, uLo, Vhat, elapsed) {
  const { spec } = model, out = [];
  const rows = thinned(model, u, uLo, Vhat, elapsed);
  for (const { r, made, worst, liquid } of rows) {
    if (!(made > VISIBLE)) continue;
    const { ions, ends, h } = worst, totals = ends.map((v) => v.reduce((a, b) => a + b, 0)), low = totals[0] < totals[1] ? 0 : 1;
    // (salt that thins by less within a cell: the share is no size for a reading there, nor says which way it is off)
    if (!(totals[low] < 0.5 * totals[1 - low])) continue;
    const node = worst.g + low, where = nodeWords(spec, node);
    const fell = ions.filter((_, k) => ends[low][k] < 0.5 * ends[1 - low][k]), names = (fell.length ? fell : ions).map((q) => spec.species[q.i].name), list = names.length > 1 ? `${names.slice(0, -1).join(', ')} and ${names.at(-1)}` : names[0];
    const error = made / (1 - made), size = !(error < 1) ? `${fig(1 + error)} times too large` : `${fig(100 * error)}% too large`, finer = (h * DEPLETED_AIM) / made;
    const cut = cutCells(model.definition, spec, node, finer);
    out.push({
      code: 'grid.depleted', where, record: `segments:${r}`, species: names, node, x: spec.grid.x[node], cell: h, error, severity: made,
      message: liquid ? `The limiting current may read about ${size} because the salt runs out within a grid cell at ${where}.` : `The flow at ${where} may read about ${size} (with the current held: the voltage too small, the time to run out too long, by more): ${list} ${names.length > 1 ? 'run' : 'runs'} out there faster than this grid can follow.`,
      regrid: cut.regrid, fix: `${cut.words} (its cells are ${figLength(h)} long there now).`,
      detail: liquid ? `At ${where} the ions thin out faster than the grid resolves. Their friction with the solvent calls for a steeper concentration change than the grid shows. Compare the current on a finer grid.` : `region:${r}: its ions thin out within single cells, worst at ${where}, where the field steepens inside the cell and Scharfetter–Gummel, which holds it constant, passes more than the solution could: of the fall in concentration its fluxes ask for along the region (Σ|N|h/D), part is missing. So a limiting current reads about ${(100 * error).toPrecision(3)}% too large, and goes on climbing with the voltage where it should level off; and at a held current the surface empties late, by three or four times that share (Sand's time, 10 mM AgNO₃ over 20 µm: 46% late where the flow reads 12% too large). Cells of ${finer.toPrecision(2)} m there should bring that to ${100 * DEPLETED_AIM}%`,
    });
  }
  if (!out.length && elapsed < Infinity && rows.length) {
    const w = saltVoltage(model, u, uLo, Vhat, elapsed, rows[0]);
    if (w) out.push(w);
  }
  return out;
}

// A sealed z:z salt under current. Restore the missing drops at fixed flux and mean: each moves the
// poor end by its share of the length beyond it. A transient's fluxes can change, so only a scale.
function saltVoltage(model, u, uLo, Vhat, time, { cells, endLoss }) {
  const { spec, terminals, VT } = model, { regions, grid, contacts: { left, right } } = spec, k = terminals.findIndex((t) => t.drive === 'I');
  if (spec.ports.length || k < 0 || !Vhat[k] || terminals[1 - k].drive !== 'V' || regions.length !== 1 || spec.geometry.type !== 'planar' || spec.reactions.some((rx) => rx.runs.some(Boolean)) || spec.light.length) return;
  if (left.phi.type !== 'bulk' || right.phi.type !== 'bulk') return;
  const { ions, even } = cells[0];
  if (!even || regions[0].fixedCharge !== 0 || spec.species.length !== 2 || ions.length !== 2 || ions[0].z !== -ions[1].z || ions.some((p) => p.mix || p.Pe)) return;
  const pass = ions.find(({ i }) => left.links[i].type === 'equilibrium'), block = ions.find(({ i }) => left.links[i].type === 'blocked');
  if (!pass || !block || right.links[pass.i].type !== 'equilibrium' || right.links[block.i].type !== 'blocked' || left.links[pass.i].offset !== right.links[pass.i].offset) return;
  const side = Vhat[k] * pass.z > 0 ? 1 - k : k, cell = side ? cells.at(-1) : cells[0], node = cell.g + side;
  const { ws } = neutralCells(model), end = (j) => (j ? cells.at(-1) : cells[0]).ions.reduce((v, p) => v + ws.amount[p.at[j].index] / p.at[j].measure, 0);
  // Just after a change of current even the first segment can carry appreciable blocked ion flux.
  if (Math.abs(ws.rate[cell.ions.find((p) => p.i === block.i).c.index] * pass.z) > 0.1 * Math.abs(Vhat[k])) return;
  const salt = end(side), shift = endLoss[side] / salt, slot = model.layout.terminalSlot[k], span = (u[slot] + uLo[slot] - Vhat[1 - k]) * VT;
  // Near a blocking wall the potential and the chemical term each contribute V_T Δln(c)/|z|.
  const volts = (2 * VT * shift) / Math.abs(pass.z), severity = volts / Math.abs(span);
  if (!(salt > 0 && 2 * salt < end(1 - side) && span * Vhat[k] > 0 && volts > VISIBLE_VOLTS && severity > 2 * VISIBLE)) return;
  const where = nodeWords(spec, node), sized = shift < 0.6;
  return {
    code: 'grid.salt-end', where, record: 'segments:0', species: ions.map(({ i }) => spec.species[i].name), node, x: grid.x[node], cell: cell.h, severity, ...(sized && { voltageError: volts }),
    message: `At ${figTime(time)}, the voltage across the electrolyte may be ${sized ? 'about ' + figVolts(volts) : 'far'} too small. The grid can leave too much salt at ${where} and make it seem to last too long.`,
    finer: 4, regrid: { regions: finerGrid(model.definition, spec, 4) }, fix: 'Repeat from the start on a finer grid with dev.regrid(warning.regrid) and compare the voltages at the same time.',
    detail: `The missing concentration changes across the grid, weighted by the fraction of the length beyond each, add up to ${fig(100 * shift)}% of the salt at ${where}. Twice that fraction times the thermal voltage divided by the magnitude of the ion charge number estimates the voltage lost. This exceeds both 5 mV and 2% of the voltage. From 60% of the salt up, the logarithm is too steep to give a size.`,
  };
}

// Where a front is still inside a surface's first cell. Just after a step at a surface (a concentration, a
// voltage, a current) the profile there is √(Dt) deep, and on a cell longer than that the gradient is the
// step over the cell: too small at a surface held at a concentration, and at one a reaction or a current
// sets, the concentration beside it moves too little. Its books close, so only the fluxes show it: of what
// crosses the first cell, N₀, the box past it keeps the share 1 − N₁/N₀ and passes N₁ on. Judged in a
// transient, at a region's ends where something is read (what a contact supplies, what a face's reaction or
// adsorption takes, what crosses from one neutral layer into the next: two liquids just joined), past FRONT_SHARE; where N₁ runs against N₀ it is a flux's turning point, not a front. Left
// alone: a small step (N₀ under FRONT_STEP of what the cell carries one way) that isn't the reading: past the flow elsewhere in the region (FRONT_MAIN of it),
// past rounding (FRONT_LEAST), at a distributed plate's end the ions carrying a current that falls too, and losing FRONT_LOSS of what the
// whole device dissipates, in that cell or, at what the surface or the plate takes, in what lies past it (a resistance in series hides it);
// and a species whose flux is under FRONT_MAIN of the largest at that surface (a trace's).
// Measured: Cottrell's step reads its flux at 0.95 of exact at a share of 0.44, 0.78 at 0.78, 0.53 at 0.92
// and 0.18 at 0.99, so FRONT_SHARE is about 6% low. It judges the moment: the error goes as the front leaves
// the cell, and so does this. A steady state's (a reaction layer thinner than the cell) is grid-voice.js's.
const FRONT_SHARE = 0.5, FRONT_STEP = 0.05, FRONT_MAIN = 0.05, FRONT_LEAST = 1e-9, FRONT_LOSS = 0.03;
const surfaceCache = new WeakMap();
// the (node, species) pairs a reading at a surface takes
function surfacesOf(model) {
  if (!surfaceCache.has(model)) {
    const { layout: L } = model, out = new Set();
    for (const rb of L.readbacks) if (rb.kind === 'supply' && rb.node >= 0) out.add(`${rb.node}:${rb.species}`);
    for (const c of L.channels) if (/^(bv\d+|adsorb|clink)@/.test(c.id)) for (const { row } of c.ends) if (row < L.n && L.node[row] >= 0) out.add(`${L.node[row]}:${L.species[row]}`);
    // (a layer with a field of its own, a junction's, isn't a step of concentration spreading)
    const { grid, species, regions, materials } = model.spec, neutral = (r, i) => { const m = materials[regions[r].material]; return m.present[i] && !m.conductor && (m.epsr === 0 || species[i].z === 0); };
    for (let f = 0; f + 1 < regions.length; f++) for (let i = 0; i < species.length; i++) if (neutral(f, i) && neutral(f + 1, i)) out.add(`${grid.regionEnd[f]}:${i}`).add(`${grid.regionStart[f + 1]}:${i}`);
    surfaceCache.set(model, out);
  }
  return surfaceCache.get(model);
}
export function frontCells(model) {
  const at = driftCells(model);
  if (at.fronts) return at.fronts;
  const surfaces = surfacesOf(model), { ports, species } = model.spec;
  at.fronts = [];
  for (const { r, i, cells } of at.groups) {
    for (const [side, k, next, node] of [['left', 0, 1, cells[0].g], ['right', cells.length - 1, cells.length - 2, cells[cells.length - 1].g + 1]]) {
      if (!surfaces.has(`${node}:${i}`)) continue;
      const charging = species[i].z !== 0 && ports.some((p) => p.region === r && p.capacitance && p.nodes.length > 1 && p.nodes.at(side === 'left' ? 0 : -1).g === node);
      // (what a terminal reads, and what charges a plate, is the charge the region's ions carry together)
      const carried = species[i].z ? at.groups.filter((q) => q.r === r && species[q.i].z !== 0).map((q) => ({ z: species[q.i].z, here: q.cells[k].c, next: q.cells[next].c })) : null;
      // (what a reaction or a link at the surface takes of it: the end's own box holds that back from the first cell)
      const taken = model.layout.channels.flatMap((c) => (/^((bv|pbv)\d+|link|clink)@/.test(c.id) && c.law ? (c.ends ?? []).flatMap((e) => { const p = levelAt(model.layout, e.row); return p?.node === node && p.species === i && e.stoich ? [{ c, stoich: e.stoich }] : []; }) : []));
      // (what a light, and what a reaction, makes in the box past the first cell, and in the end's own)
      const making = (of, g) => model.layout.channels.flatMap((c) => (of(c) && c.law ? (c.ends ?? []).flatMap((e) => { const p = levelAt(model.layout, e.row); return p?.node === g && p.species === i && e.stoich ? [{ c, stoich: e.stoich }] : []; }) : []));
      const lamp = (c) => c.lamp >= 0, rx = (c) => /^rx\d+@/.test(c.id), past = node + (side === 'left' ? 1 : -1), third = cells[2 * next - k];
      at.fronts.push({ r, i, side, node, ...cells[k], next: cells[next].c, charging, carried, taken, lit: making(lamp, past), reacts: making(rx, past), third: third?.c ?? null, madeThere: third ? [...making(lamp, 2 * past - node), ...making(rx, 2 * past - node)] : [], here: [...making(lamp, node), ...making(rx, node)], through: charging ? throughOf(model, at, r, side, node) : null, cells });
    }
  }
  return at.fronts;
}
// What says the current a charging plate's end passes: the terminals driven at a current or behind R on it (a port's, shared by the
// plate's ends; a contact's), and the ions' next the join in the layer beside it. The end's own box charges first, so the first cell's doesn't.
function throughOf(model, at, r, side, node) {
  const { ports, contacts, regions } = model.spec, out = [], ends = new Set(ports.filter((p) => p.region === r && p.capacitance).flatMap((p) => [p.nodes[0].g, p.nodes.at(-1).g]));
  const open = [...ends].filter((g) => (g === 0 ? Object.values(contacts.left.links).some((l) => l.type !== 'blocked') : g === model.spec.grid.nNodes - 1 ? Object.values(contacts.right.links).some((l) => l.type !== 'blocked') : true)).length;
  const own = node === 0 ? 'left' : node === model.spec.grid.nNodes - 1 ? 'right' : null;
  model.terminals.forEach((t, k) => {
    const share = t.name === own ? 1 : ports.some((p) => p.region === r && p.capacitance && p.name === t.name) ? 1 / Math.max(1, open) : 0;
    if (share && t.drive === 'I') out.push({ share, drive: k });
    if (share && t.drive === 'R') out.push({ share, terms: [{ z: 1, c: model.layout.channels.find((c) => c.id === `series@${t.name}`) }] });
  });
  const beside = own ? null : side === 'left' ? r - 1 : r + 1;
  if (beside !== null && regions[beside]) out.push({ share: 1, terms: at.groups.filter((q) => q.r === beside && model.spec.species[q.i].z).map((q) => ({ z: model.spec.species[q.i].z, c: q.cells.at(side === 'left' ? -1 : 0).c })) });
  return out;
}
function trapped(model, u, uLo, Vhat, time) {
  const at = driftCells(model), pairs = frontCells(model);
  if (!pairs.length) return [];
  at.ws ??= workspace(model);
  evaluateState(model, u, uLo, Vhat, at.ws);
  const { grid, species } = model.spec, acc = new Float64Array(2), ends = new Map();
  const flow = (c) => at.ws.rate[c.index] * c.scale;
  // (what a channel dissipates, in RT; the device's, read once where it is asked for: what is in series with the end, not what reacts in its bulk)
  const lost = (c) => { const form = c.inputs[c.affinity.input < 0 ? c.inputs.length + c.affinity.input : c.affinity.input]; return Math.abs(flow(c) * affine(form, u, uLo, Vhat, acc)); };
  let total = null;
  const all = () => (total ??= model.layout.channels.reduce((t, q) => (q.law && q.affinity && q.inputs?.length && !/^rx\d+@/.test(q.id) ? t + lost(q) : t), 0));
  for (const { r, i, side, node, c, g, next, charging, carried, taken, lit, reacts, third, madeThere, here, through, cells } of pairs) {
    const x = c.inputs.map((q) => affine(q, u, uLo, Vhat, acc)), a = c.affinity.input < 0 ? x.length + c.affinity.input : c.affinity.input;
    const inward = side === 'left' ? 1 : -1, N = flow(c), past = flow(next), made = (list) => inward * list.reduce((t, q) => t + q.stoich * flow(q.c), 0);
    c.law.value(c.params, x, at.slope);
    const key = `${r + (side === 'right' ? 1 : 0)}`, end = ends.get(key) ?? { most: 0, fronts: [] };
    ends.set(key, end);
    end.most = Math.max(end.most, Math.abs(N));
    const share = 1 - past / N, oneWay = Math.abs(at.slope[a] * c.scale);
    if (!(share > FRONT_SHARE && share <= 1)) continue;
    // (what the box past the cell keeps: none where a steady light's, or a reaction's, leaves through the cell as it is made. A step and a light
    // just on can leave it none by chance, as the box after it, which they haven't reached, keeps the whole of its light)
    const enoughKept = (of) => Math.abs(of) > FRONT_SHARE * Math.abs(N), kept = N - past + made(lit), next2 = lit.length && third ? past - flow(third) + made(madeThere) : 0;
    if (!enoughKept(kept) && !enoughKept(next2)) continue;
    let loss = Infinity;
    if (!(Math.abs(N) > FRONT_STEP * oneWay)) {
      // (a small one is weighed below, with the other ends'; water whose ions aren't quite a bath's goes on making or taking them)
      if (!enoughKept(kept + made(reacts)) && !enoughKept(next2)) continue;
      if (!(Math.abs(N) > FRONT_LEAST * oneWay) || cells.some(({ c }) => FRONT_MAIN * Math.abs(flow(c)) > Math.abs(N))) continue;
      const I = carried?.reduce((t, q) => t + q.z * flow(q.here), 0), on = charging ? carried.reduce((t, q) => t + q.z * flow(q.next), 0) : 0;
      if (charging && !(Math.abs(I) > FRONT_MAIN * Math.abs(N) && 1 - on / I > FRONT_SHARE)) continue;
      const J = [...taken, ...here].reduce((t, q) => t + q.stoich * flow(q.c), 0);
      loss = Math.max(lost(c), (J * J) / (2 * oneWay));
      if (charging) {
        // (a line's end at a steady current I loses I²·2√(Dt/π)/σ, this grid's less: by this much of I²/G, at what its second cell passes of the first's)
        const x = on / I, missing = (1.3 * Math.sqrt(x)) / (1 + 19 * x + 28 * x * x);
        const most = through.reduce((m, q) => Math.max(m, q.share * Math.abs(q.terms ? q.terms.reduce((t, { z, c: e }) => t + z * flow(e), 0) : Vhat[q.drive])), 0);
        const conductance = carried.reduce((t, q) => { const v = q.here.inputs.map((f) => affine(f, u, uLo, Vhat, acc)); q.here.law.value(q.here.params, v, at.slope); return t + q.z * q.z * Math.abs(at.slope[q.here.affinity.input < 0 ? v.length + q.here.affinity.input : q.here.affinity.input] * q.here.scale); }, 0);
        if (most > 0) loss = (missing * most * most) / conductance;
      }
    }
    end.fronts.push({ loss, r, i, side, node, N: Math.abs(N), share, cell: grid.segLength[g] });
  }
  const out = [], small = [...ends.values()].reduce((t, { fronts }) => t + fronts.reduce((m, f) => (f.loss < Infinity ? Math.max(m, f.loss) : m), 0), 0), enough = small > 0 && small > FRONT_LOSS * all();
  for (const { most, fronts: found } of ends.values()) {
    const fronts = found.filter((f) => f.loss === Infinity || enough);
    const worst = fronts.filter((f) => f.N > FRONT_MAIN * most).reduce((m, f) => (m?.share >= f.share ? m : f), null);
    if (!worst) continue;
    const { r, i, side, node, share, cell } = worst, name = species[i].name, m = (v) => Number(v.toPrecision(2)).toExponential();
    // (and the layer on the other side of a join, where its front is as sharp)
    const cuts = [worst, ...fronts.filter((f) => f.r !== r && f.i === i && f.N > FRONT_MAIN * most)].map((f) => {
      // At a front's start N₁/N₀ grows as Dt/h². Aim well inside √(Dt).
      const by = Math.max(0.001, Math.min(0.25, 0.35 * Math.sqrt(1 - f.share)));
      return cutCells(model.definition, model.spec, f.node, f.cell * by);
    });
    const cut = { words: cuts.map((q, k) => (k ? q.words[0].toLowerCase() + q.words.slice(1) : q.words)).join(' and '), regrid: { ...cuts[0].regrid, regions: Object.assign({}, ...cuts.map((q) => q.regrid.regions)) } };
    out.push({
      code: 'grid.front', where: nodeWords(model.spec, node), record: `segments:${r}`, species: name, side, node, x: grid.x[node], cell, share, severity: share,
      message: `At ${figTime(time)}, the grid can't follow the sharp change in ${name} at ${nodeWords(model.spec, node)}. The flow or concentration there, and any current or voltage that depends on it, may be far off.`,
      regrid: cut.regrid, fix: `${cut.words} if this moment matters (its first cell is ${figLength(cell)} now).`,
      detail: `region:${r}: ${name}'s front is still inside the first cell at ${nodeWords(model.spec, node)}, ${m(cell)} m long. Less than half as much crosses the next cell. The end itself can store charge or take part in a reaction, so this ratio can't say how far off a terminal reading is. If this moment matters, give the region a finer hmin and compare`,
    });
  }
  return out;
}

// An analytic layer's ions run out at its edge: all that count there under DRAINED of their most in its region, which in a
// neutral region only a flow keeps so. A layer past its form there is a limiting current's doing, its Debye length growing
// without bound, and no cell mends it. { species, left (the least share left), current (A/m², or A through a
// cross-section, less what the grid has made of it) } or null.
const DRAINED = 1e-2;
function drained(model, layer, u, uLo, Vhat) {
  const { grid } = model.spec, e = layer.edge, here = thinned(model, u, uLo, Vhat).find((q) => q.r === grid.nodeRegion[e]), cell = here?.cells.find(({ g }) => g === e || g + 1 === e);
  if (!cell) return null;
  const { ws } = neutralCells(model), conc = (st) => ws.amount[st.index] / st.measure, side = cell.g === e ? 0 : 1;
  const share = cell.ions.map((_, k) => conc(cell.ions[k].at[side]) / here.cells.reduce((m, q) => Math.max(m, conc(q.ions[k].at[0]), conc(q.ions[k].at[1])), 0)), gone = cell.ions.filter((_, k) => share[k] < DRAINED);
  if (!gone.length || cell.ions.some((q, k) => share[k] >= DRAINED && Math.abs(q.z) * conc(q.at[side]) > DRAINED * here.content)) return null;
  return { species: gone.map((q) => q.i), left: share.reduce((a, b) => Math.min(a, b)), current: FARADAY * cell.ions.reduce((t, { z, c }) => t + z * ws.rate[c.index] * c.scale, 0) * (1 - (here.made < 1 ? here.made : 0)) };
}

export const admissible = (model, u, uLo, Vhat) => outside(model, u, uLo, Vhat)?.why ?? null;
export function outside(model, u, uLo, Vhat) {
  const fold = dhStores(model).length ? dhFold(model, u, uLo, Vhat) : null;
  if (fold) return { why: fold, fault: { kind: 'fold' } };
  const layers = model.layers ?? [];
  if (!layers.length) return null;
  const acc = new Float64Array(2);
  for (const layer of layers) {
    const at = layerAt(model, layer, u, uLo, Vhat, acc);
    if (!at) continue;
    const { c, z, s } = at, name = model.spec.faces[layer.face].name, k = layer.side === 'left' ? layer.face : layer.face + 1;
    const fault = { kind: 'layer', face: name, side: layer.side, region: k };
    const emptied = () => {
      const gone = drained(model, layer, u, uLo, Vhat);
      return gone && { fault: { ...fault, how: 'drained', species: gone.species, current: gone.current }, why: `face ${name}'s diffuse layer on its ${layer.side} side has lost its salt: ${gone.species.map((i) => model.spec.species[i].name).join(' and ')} at its edge down to ${gone.left.toExponential(2)} of the most in ${wording(model.spec).region(k)}, used up by what flows there (${gone.current.toPrecision(4)} ${model.spec.geometry && model.spec.geometry.type !== 'planar' ? 'A' : 'A/m²'}). That is a limiting current, and the analytic layer, its λ_D ${at.debye.toExponential(3)} m and growing as the salt goes, doesn't reach past it on any grid: a smaller drive, or the layer resolved (an electrolyte of ε > 0)` };
    };
    if (!(at.reach <= REACH)) {
      const gone = emptied();
      if (gone) return gone;
      const ionic = c.reduce((x, v, j) => x + Math.abs(z[j]) * v, 0) / 2;
      return { fault: { ...fault, how: 'reach', debye: at.debye, span: at.span }, why: `face ${name}'s diffuse layer on its ${layer.side} side reaches across its bulk: λ_D ${at.debye.toExponential(3)} m (its edge's ions at ${ionic.toPrecision(3)} mol/m³ of charge each way) against ${at.span.toExponential(3)} m of bulk to its region's end or the midplane with the next layer, and the analytic layer is semi-infinite: its charge off by about 2e^{−2d/λ_D} = ${at.reach.toPrecision(3)} (past ${REACH}). A longer region, more salt, or the layer resolved (an electrolyte of ε > 0); a held current can bring this on, the layers taking the bulk's ions` };
    }
    if (!(at.curvature <= CURVATURE)) {
      return { fault: { ...fault, how: 'curved', debye: at.debye, radius: at.debye / at.curvature }, why: `face ${name}'s diffuse layer on its ${layer.side} side is curved: λ_D ${at.debye.toExponential(3)} m against the face's radius of curvature ${(at.debye / at.curvature).toExponential(3)} m (|A'|/2A = 1/r on a sphere), λ_D/r = ${at.curvature.toPrecision(3)}, past ${CURVATURE}: the analytic layer is the planar isotherm, its charge off by up to λ_D/r (its share of the series capacitance times it). Resolve the layer (an electrolyte of ε > 0 to the face), or more salt` };
    }
    const units = diffuseUnits(layer.epsr * EPS0, model.RT, FARADAY), w = model.spec.grid.vol[layer.edge] / model.spec.grid.area[layer.edge]; // (the edge half-cell's length: its box over the face's cross-section)
    const f = storage(layer, c, z, s, units);
    if (f(w) > 0) continue;
    const gone = emptied();
    if (gone) return gone;
    // the half-cell this state needs: bisection on w (f increases with w)
    let lo = w, hi = Math.max(2 * w, 1e-12);
    for (let k = 0; k < 200 && !(f(hi) > 0); k++) hi *= 2;
    for (let k = 0; k < 80; k++) { const mid = 0.5 * (lo + hi); if (f(mid) > 0) hi = mid; else lo = mid; }
    const lambda = at.debye, volts = `${(s * model.VT * 1e3).toFixed(2)} mV`;
    // (past some drops an asymmetric salt's layer is convex beside no cell at all, or none half its region can hold:
    // a length to give would be no advice)
    if (!(2 * hi < model.spec.regions[k].length / 2)) return { fault: { ...fault, how: 'drop', drop: s * model.VT }, why: `face ${name}'s diffuse layer on its ${layer.side} side is not a stable store at this state, beside any edge cell up to half of ${wording(model.spec).region(k)}: its edge half-cell is ${w.toExponential(3)} m, its diffuse drop ${volts} (λ_D ${lambda.toExponential(3)} m, its edge's ions at ${(c.reduce((x, v, j) => x + Math.abs(z[j]) * v, 0) / 2).toPrecision(3)} mol/m³ of charge each way: a held current can thin them, the layers taking the bulk's ions). A smaller drop (a smaller current or voltage), or more salt` };
    // (a z:z salt's closed form beside the check's own width: the same number, two routes)
    const zz = c.length === 2 && z[0] === -z[1] && Math.abs(c[0] - c[1]) <= 1e-12 * c[0] ? Math.abs(z[0]) : 0;
    const form = zz ? `; for this ${zz}:${zz} salt λ_D(1 − sech(zs/2)) = ${(lambda * (1 - 1 / Math.cosh((zz * s) / 2))).toExponential(3)} m` : '; a z:z salt\'s h/2 > λ_D(1 − sech(zs/2))';
    // (the grid option that sets that cell: the end at the face of the region on the layer's side,
    // its first cell hLeft or its last hRight, which taperedCells caps at hmax and length/minCells
    // and then scales with the rest to fit)
    const key = layer.side === 'left' ? 'hRight' : 'hLeft', reg = model.spec.regions[k];
    const want = (2 * hi).toExponential(3), regrid = reg?.name ? `, or dev.regrid({ regions: { ${JSON.stringify(reg.name)}: { ${reg.grid ? '…its grid, ' : ''}${key}: ${want} } } })` : '';
    return { fault: { ...fault, how: 'cell', key, cell: 2 * w, want: 2 * hi, drop: s * model.VT }, why: `face ${name}'s diffuse layer on its ${layer.side} side is not a stable store at this state: its edge half-cell is ${w.toExponential(3)} m, and at a diffuse drop of ${volts} (λ_D ${lambda.toExponential(3)} m) it needs more than ${hi.toExponential(3)} m (for the edge's store and the layer's together to be convex${form}): give that face's edge cell at least ${want} m, with a margin, ` +
      `as ${key} of ${wording(model.spec).region(k)}, whose ${layer.side === 'left' ? 'right' : 'left'} end is at the face (regions[${k}].grid: { ${key} }${regrid}; it is capped at the region's hmax and length/minCells, and the cells are scaled to fit) ` +
      `(its edge's ions at ${(c.reduce((x, v, j) => x + Math.abs(z[j]) * v, 0) / 2).toPrecision(3)} mol/m³ of charge each way: a held current can thin them, the layers taking the bulk's ions)` };
  }
  return null;
}

// A closed cell's steady state is where its electrodes' reactions have ended (a zinc and a copper plate in juice pass no current at any voltage; a
// Daniell cell whose copper plates on its zinc too has no voltage). Judged on the state: what an electrode's reaction takes or makes and nothing
// feeds has moved, beyond what charging the plates takes, by a quarter of itself since the cell was given (its c0, or the run it goes on from). Not
// of a cell a bath gives ions, nor of an insertion host (which a held voltage fills on purpose: its OCV), nor by a species that reacts in the
// bulk too (its c0 needn't be at rest there), nor by a step that passes no electron (CO settling on a plate).
const spending = new WeakMap(), SPENT = 0.25, TRACE = 1e-4; // (a model's, the species to judge by and how many go with an electron; TRACE of the most given is too little to matter)
const carrier = (name) => name === 'e-' || name === 'h+';
function spendable(model) {
  if (!spending.has(model)) {
    const { spec, terminals } = model, { species, contacts, ports, faces } = spec, on = (list) => (list ?? []).filter((rx) => !switchedOff(rx)), of = (list) => on(list).flatMap((rx) => (rx.nu ?? rx.makes).map((t) => t.i));
    const fed = [contacts.left, contacts.right, ...ports].flatMap((at) => (at.links ?? []).flatMap((l, i) => (l && (l.type ?? l) !== 'blocked' && !switchedOff(l) && !carrier(species[i].name) ? [i] : [])));
    const closed = terminals.filter((t) => t.passes !== false).length > 1 && !fed.some((i) => species[i].z !== 0) && !Object.values(model.definition.materials ?? {}).some((m) => m?.inserted);
    const elsewhere = new Set([...fed, ...of(spec.reactions), ...of(spec.light)]), each = new Map();
    if (closed) for (const { nu } of [...faces, ...ports].flatMap((at) => on(at.reactions))) {
      const mine = nu.filter((t) => t.i !== undefined), electrons = mine.reduce((n, t) => (carrier(species[t.i].name) ? n + Math.abs(t.nu) : n), 0); // (a surface's species has no i)
      if (electrons) for (const t of mine) if (!carrier(species[t.i].name) && !elsewhere.has(t.i)) each.set(t.i, Math.max(each.get(t.i) ?? 0, Math.abs(t.nu) / electrons));
    }
    spending.set(model, each);
  }
  return spending.get(model);
}
// c and before: () => the state's concentrations by species and node, and those of the run it goes on from (null: the c0)
export function runFlat(model, c, before) {
  const list = spendable(model);
  if (!list.size) return [];
  const { species, regions, grid } = model.spec, is = c(), was = before?.();
  const amounts = species.map(({ name, z }, i) => {
    let now = 0, given = 0, room = 0;
    if (!carrier(name)) for (let g = 0; g < grid.nNodes; g++) if (is[name][g] >= 0) { now += is[name][g] * grid.vol[g]; given += (was ? was[name][g] : c0At(regions[grid.nodeRegion[g]], i, grid.x[g])) * grid.vol[g]; room += grid.vol[g]; }
    return { name, z, now, given, room, each: list.get(i) ?? 0 };
  });
  const most = amounts.reduce((m, q) => (q.given > m ? q.given : m), 0), layers = Math.abs(amounts.reduce((sum, q) => sum + (q.z * (q.now - q.given) || 0), 0)), moved = (q) => Math.abs(q.now - q.given) - layers * q.each;
  const spent = amounts.filter((q) => q.each > 0 && Math.max(q.now, q.given) > TRACE * most && moved(q) > SPENT * Math.max(q.now, q.given)).sort((a, b) => moved(b) - moved(a));
  if (!spent.length) return [];
  const words = spent.slice(0, 2).map((q, k) => `${q.name} from ${fig(q.given / q.room)} to ${q.now < 1e-6 * q.given ? 'about 0' : fig(q.now / q.room)}${k ? '' : ' mol/m³'}`).join(' and ');
  return [{
    code: 'steady.run-flat', species: Object.fromEntries(spent.map((q) => [q.name, q.now / q.room])),
    message: `A steady state is where this cell ends, not how it starts. Nothing feeds it what its electrodes use: by then they have brought ${words}, on average. The voltage and current here aren't what it gives before then.`,
    fix: `To see it deliver, run it in time ${was ? 'on from the run: dev.advance({ from: r, ' : 'from its c0, with no from: dev.advance({ '}V: { … }, by: … }).`,
    detail: `what an electrode's reaction takes or makes and nothing feeds, at the start and in this state, its mean where it can be: ${spent.map((q) => `${q.name} ${(q.given / q.room).toExponential(3)} to ${(q.now / q.room).toExponential(3)}`).join(', ')} mol/m³`,
  }];
}
