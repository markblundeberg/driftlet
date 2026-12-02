// Maxwell–Stefan transport (Wave 2C, third step): the fluxes of a concentrated mixture from
//   −(c_i/RT)∇μ̄_i = Σ_j (x_j N_i − x_i N_j)/Đ_ij
// (Taylor and Krishna, Multicomponent Mass Transfer, ch. 2; Newman, Electrochemical Systems, ch. 12
// and 14: from memory, not opened), each species' flux its velocity in the lab: its diffusion in the
// volume-averaged frame and what the volume-averaged velocity v carries, as two channels per species
// and segment (a coupled dissipative group, and a driven one per species, the flow's).
//
// CONTRACT
//
// The diffusion. Write u_i = N_i/c_i (each species' velocity) and the friction matrix
//   M_ij = (1/c_T)·(δ_ij·c_i·Σ_{k≠i} c_k/Đ_ik − (1 − δ_ij)·c_i c_j/Đ_ij),
// a weighted graph Laplacian over every species of the mixture: symmetric, positive semidefinite,
// its null vector 1 (a common velocity drives no diffusion). The equations are M u = −C∇η (η = μ̄/RT,
// C = diag(c)), solvable where Gibbs–Duhem holds, Σ c_i∇η_i = 0. The frame is a weight w, Σ w_i J_i =
// 0: the volume frame (w = v̄, the partial molar volumes: Σ v̄_i J_i = 0), the devices'; the matrix's
// (w = e_matrix, J_matrix = 0), the readouts' t⁰₊ relative to a solvent; 'mass' (w_i = M_i), the
// law's alone. With a = C w and Q = I − 1·aᵀ/(aᵀ1),
//   J = −C·Q·M⁺·Qᵀ·C·∇η = −L∇η,  L = C Q M⁺ Qᵀ C,
// symmetric and positive semidefinite for any state (the second law per segment, Δηᵀ L Δη ≥ 0, even
// where a discrete Gibbs–Duhem fails: Qᵀ takes its residual out along a), zero at a level μ̄ (every
// flux 0 where every Δη is), Σ w_i J_i = 0 exactly, and Σ z_i J_i = 0 wherever the drive carries no
// current. Where Gibbs–Duhem holds, the frame is bookkeeping (it moves every velocity alike, and the
// carried part below takes it back); where it fails it decides where the residual goes, which is
// thermodynamics, not bookkeeping. A liquid's ideal levels on the molar scale under a volume closure
// fail it in the continuum (Σ c_i∇η_i = ∇c_T at uniform p, c_T varying where the v̄ differ). They are
// the levels of a free energy at a fixed volume, F = Σ RT n_i(ln(c_i/c_ref) − 1), which under the
// closure is Flory–Huggins athermal mixing (F = RT Σ n_i ln φ_i plus terms linear in n): its
// potentials are η_i + v̄_i·λ, λ the closure's pressure, and Gibbs–Duhem at a uniform mechanical
// pressure sets ∇λ = −Σ c_k∇η_k (by hand: μ_i = μ° + RT ln c_i − RT v̄_i c_T + v̄_i p keeps Σ x_i dμ_i =
// 0 at fixed T, p). The volume frame's Qᵀ is exactly that: Qᵀ(−C∇η) = −C(∇η − v̄·Σc∇η/Σcv̄). The matrix's
// frame puts the residual in the matrix's equation instead, its own level never entering, Newman's
// binary electrolyte (the solvent's potential from Gibbs–Duhem; from memory, not opened): a different
// thermodynamics from the matrix's own ideal store, which no λ reconciles unless every other species
// has v̄ 0 (where the two frames agree), and for two solutes of different v̄ no free energy at all
// (∂μ_A/∂n_B = −RTv̄_B/V ≠ ∂μ_B/∂n_A). A salt's thermodynamic factor is 1 − φ_e + φ_e·v̄_e/(ν·v̄_S) in
// the volume frame, 1 in the matrix's: a sealed salt relaxes at 0.9625 of Newman's φ_S·D at a salt
// volume fraction of 0.05 (v̄_e/v̄_S = 0.5), 0.85 at 0.3 (1.0), measured. An ideal gas at uniform c_T
// keeps Gibbs–Duhem exactly (also per segment, with logarithmic means). "Ideal" for a liquid under a
// volume closure is so Flory–Huggins's (ideal per unit volume): against the dilute law its factor is
// 1 + (r/ν − 1)·φ_e to first order, r = v̄_e/v̄_S, under 1% per mol/L for a small salt in water (NaCl's
// v̄_e ≈ 17 cm³/mol, from memory), 3.2 for sucrose at 1 mol/L (r = 11.7); a solute of v̄ 0 has the dilute
// law's factor 1.
// The levels (features.js lambdaTerm) are the full potentials, η_i = ln(c_i/c_ref) + z_iφ̂ + μ°_i/RT +
// v̄_i·λ̂, λ̂ = p̂ − c_T at each node (its unknown λ̃ = v̄_max·λ̂, its row uniform mechanical pressure): what
// a contact, a port or a face holds or links is the full potential, so Σ c_i∇η_i = 0 at a uniform
// pressure (Gibbs–Duhem, the frame bookkeeping again, its projection taking out the discretisation's
// residual alone), and a steady current's resistance is friction's alone (Li | salt | Li's R0 = the
// dissipation over I², 9.648e-5 Ω·m² at 1 M; with the levels short of v̄_iλ̂, 46211a1, 9.762e-5, the gap
// booked to the closure's pressure). Where one species alone takes room the others' levels are their
// full potentials already (v̄ 0) and λ̂ moves that one's alone (van 't Hoff's v̄_S·Δc_T); under epsr > 0
// (features.js carriesPressure) it stays its store's.
//
// The carried part (volumeFlux, a driven channel per species: work by the closure's pressure). On a
// segment carrying the volume-averaged velocity v,
//   N_i = J_i + c̃_i·u_ref,  u_ref = (v − Σ_k v̄_k J_k)/(Σ_k v̄_k c̃_k),
// u_ref the frame's own velocity (v/Σv̄c̃ in the volume frame, the matrix's in its frame), the same
// means c̃ as the diffusion's, so Σ v̄_i N_i = v on every segment exactly. Each box's closure Σ v̄_k n_k
// = vol (features.js) then makes v step across a box by the volume that box's sources make, and
// nothing else: uniform in a region where nothing makes or takes volume, and every species, the
// solvent too, has a real, conserved flux. Its work, summed over a segment's species, is −u_ref·Σ c̃_i
// Δη_i: with the levels the full potentials, the discrete Gibbs–Duhem residual times the volume flow,
// the discretisation's (5e-8 of a polarized cell's dissipation; 1e-12 of R0's book); zero where v = 0
// and for an ideal gas at uniform c_T (c̃_i Δη_i = Δc_i exactly with logarithmic means). (With the levels
// short of v̄_iλ̂ it was v·Δλ, 1.2% of the polarized cell's dissipation; in the matrix's frame the
// matrix's level off its Gibbs–Duhem one, nonzero at v = 0.)
//
// On a segment (h long): ∇η → Δη/h, and each c_i is that species' own Scharfetter–Gummel mean,
//   c̃_i = −N_SG,i·h/(D·Δη_i) = c_L·B(d_i)·φ(e_i) = c_R·B(−d_i)·φ(−e_i),  φ(e) = expm1(e)/e,
// the concentration that makes −(D/h)·c̃·Δη the exponentially fitted flux along the species' own
// drift d_i (z_iΔφ̂ + Δμ°/RT): the logarithmic mean where d_i = 0, positive, mirror-symmetric. So the
// dilute limit is SG exactly: with every solute dilute in a solvent that alone takes room (every
// other v̄ 0), N_i = (c̄_T/c̃_solvent)·N_SG,i, which differs from Nernst–Planck at first order in the
// solute fraction (test2/stefan.test.js holds it: the ratio is 1 + (c_L + c_R)/2c_S exactly for a
// neutral solute against a uniform solvent). x_i = c̃_i/c̄_T with c̄_T the two ends' mean total, which
// makes binary diffusion through a stagnant gas (Stefan's tube at its steady state, where the
// stagnant gas's flux is 0 and v = v̄_A·N_A) exact on any grid where c_T is uniform: there u_B = 0
// and the volume frame's flux is the solvent frame's. Elsewhere the coupled fluxes aren't
// exponentially fitted: c̃'s fitting is each species' own, and the coupling between species is
// second order in the grid (a ternary gas through a stagnant third, the concentrated electrolyte's
// polarization, equimolar counter-diffusion between two reservoirs, a sealed tube's relaxation).
//
// The closure (definition.js maxwellStefanOf, features.js): Σ v̄_k c_k = 1 at every node, a liquid's
// partial molar volumes, or a gas's fixed total c_T (every v̄ = 1/c_T, an ideal gas at uniform T and
// p). It is a row per box, the volume-averaged velocity's (each segment's v an unknown, its box's),
// and where no end of a region holds every species, one more: the region's compression ε (Σ v̄c =
// 1 + ε, its last box's row; for a gas 1 + ε = p/p₀). Its derivation and what each case means is
// features.js's, at the closure.
//
// The laws (constitutive.js's form). maxwellStefan: one channel per species of the group, its rate
// species `own`'s diffusive J (mol/(m²·s)). inputs: for every species k of the mixture, in its order,
// (ζ_L,k, ζ_R,k, e_k = η_R − η_L, d_k), sg's four; p = [1/h, m, own, frame (0 solvent, 1 weighted:
// the volume's or the mass's), solvent, w_0…, c_ref_0…, Đ (m×m, row-major, diagonal unused)]. Its
// affinity is its own e (the channel's `affinity`, input 4·own + 2, sign −1). volumeFlux: inputs the
// group's 4m and then v (m/s); p the group's (w the v̄); its rate own's carried flux, its affinity the
// same input. value() runs the dual evaluation on unit seeds, its slopes the duals' (the probes'
// difference check is the independent one); allocation is per (m, width), once.
import * as dual from './dual.js';

const work = new Map();
function scratch(m, width) {
  const key = m * 1024 + width;
  if (!work.has(key)) {
    const reg = () => new Float64Array(width);
    work.set(key, {
      c: Array.from({ length: m }, reg), cL: reg(), cR: reg(), cT: reg(), inv: reg(), t1: reg(), t2: reg(), t3: reg(),
      M: Array.from({ length: m * m }, reg), f: Array.from({ length: m }, reg), u: Array.from({ length: m }, reg), a: Array.from({ length: m }, reg),
      seeds: Array.from({ length: 4 * m + 1 }, reg), out: reg(),
    });
  }
  return work.get(key);
}

// each species' segment mean c̃_k (sg's: from the end the flux comes from, each factor one term) at
// the inputs X, into W.c, and the two ends' total Σ(c_L + c_R) into W.cT; ref0: where p's c_ref start
function means(p, m, ref0, X, W) {
  const { c, cL, cR, cT, t1, t2, t3 } = W;
  cT.fill(0);
  for (let k = 0; k < m; k++) {
    const zL = X[4 * k], zR = X[4 * k + 1], e = X[4 * k + 2], d = X[4 * k + 3], ref = p[ref0 + k];
    dual.exp(cL, zL); dual.scale(cL, cL, ref);
    dual.exp(cR, zR); dual.scale(cR, cR, ref);
    dual.add(cT, cT, cL); dual.add(cT, cT, cR);
    if (e[0] <= 0) { dual.bernoulli(t1, d); dual.phi(t2, e); dual.multiply(c[k], cL, t1); dual.multiply(c[k], c[k], t2); }
    else { dual.scale(t3, d, -1); dual.bernoulli(t1, t3); dual.scale(t3, e, -1); dual.phi(t2, t3); dual.multiply(c[k], cR, t1); dual.multiply(c[k], c[k], t2); }
  }
}

// the mixture's velocities u (all m) at the inputs X (dual registers), into W.u; returns W
function velocities(p, X, W) {
  const m = p[1], frame = p[3], solvent = p[4], w0 = 5, ref0 = 5 + m, D0 = 5 + 2 * m;
  const { c, cT, inv, t1, t2, t3, M, f, u, a } = W;
  means(p, m, ref0, X, W);
  dual.scale(cT, cT, 0.5);
  dual.reciprocal(inv, cT); // 1/c̄_T
  // M (row-major), each entry over c̄_T
  for (let i = 0; i < m; i++) {
    const Mii = M[i * m + i];
    Mii.fill(0);
    for (let j = 0; j < m; j++) {
      if (j === i) continue;
      const Dij = p[D0 + i * m + j];
      dual.multiply(t1, c[i], c[j]); dual.multiply(t1, t1, inv); dual.scale(t1, t1, 1 / Dij);
      M[i * m + j].set(t1); dual.scale(M[i * m + j], M[i * m + j], -1);
      dual.add(Mii, Mii, t1);
    }
  }
  // f = −C·Δη/h, then Qᵀf = f − a·(1ᵀf)/(aᵀ1), a = C w
  t1.fill(0); t2.fill(0);
  for (let k = 0; k < m; k++) {
    dual.multiply(f[k], c[k], X[4 * k + 2]); dual.scale(f[k], f[k], -p[0]);
    dual.scale(a[k], c[k], frame === 0 ? (k === solvent ? 1 : 0) : p[w0 + k]);
    dual.add(t1, t1, f[k]); dual.add(t2, t2, a[k]);
  }
  dual.reciprocal(t3, t2); dual.multiply(t3, t1, t3); // (1ᵀf)/(aᵀ1)
  for (let k = 0; k < m; k++) { dual.multiply(t1, a[k], t3); dual.subtract(f[k], f[k], t1); }
  // M u = Qᵀf, grounded at r (u_r = 0: the solvent in its frame, else the most concentrated): the
  // Laplacian with r's row and column removed is positive definite. Eliminated as Grassmann, Taksar
  // and Heyman's (GTH): each pivot the sum of its row's remaining off-diagonal magnitudes, r's column
  // among them (a Laplacian's Schur complement is one), never a difference; each off-diagonal update
  // adds two same-signed terms. Componentwise accurate where concentrations span decades: by plain
  // elimination the probe's chemical gauge found 2.6e-10 of a residual moved by a reference shift.
  let r = solvent;
  if (frame !== 0) { r = 0; for (let k = 1; k < m; k++) if (c[k][0] > c[r][0]) r = k; }
  const idx = [];
  for (let k = 0; k < m; k++) if (k !== r) idx.push(k);
  const q = idx.length;
  for (let s = 0; s < q; s++) {
    const ps = idx[s], piv = M[ps * m + ps];
    dual.scale(piv, M[ps * m + r], -1);
    for (let v = s + 1; v < q; v++) dual.subtract(piv, piv, M[ps * m + idx[v]]);
    dual.reciprocal(t2, piv);
    for (let t = s + 1; t < q; t++) {
      const pt = idx[t];
      dual.multiply(t1, M[pt * m + ps], t2); // the multiplier (≤ 0)
      for (let v = s + 1; v < q; v++) { const pv = idx[v]; if (pv === pt) continue; dual.multiply(t3, t1, M[ps * m + pv]); dual.subtract(M[pt * m + pv], M[pt * m + pv], t3); }
      dual.multiply(t3, t1, M[ps * m + r]); dual.subtract(M[pt * m + r], M[pt * m + r], t3);
      dual.multiply(t3, t1, f[ps]); dual.subtract(f[pt], f[pt], t3);
    }
  }
  u[r].fill(0);
  for (let s = q - 1; s >= 0; s--) {
    const ps = idx[s];
    u[ps].set(f[ps]);
    for (let v = s + 1; v < q; v++) { const pv = idx[v]; dual.multiply(t1, M[ps * m + pv], u[pv]); dual.subtract(u[ps], u[ps], t1); }
    dual.reciprocal(t2, M[ps * m + ps]); dual.multiply(u[ps], u[ps], t2);
  }
  // the frame: u − 1·(aᵀu)/(aᵀ1)
  if (frame !== 0) {
    t1.fill(0); t2.fill(0);
    for (let k = 0; k < m; k++) { dual.multiply(t3, a[k], u[k]); dual.add(t1, t1, t3); dual.add(t2, t2, a[k]); }
    dual.reciprocal(t3, t2); dual.multiply(t3, t1, t3);
    for (let k = 0; k < m; k++) dual.subtract(u[k], u[k], t3);
  }
  return W;
}

export const maxwellStefan = Object.freeze({
  name: 'maxwell-stefan', version: 1, arity: -1, scratch: 0,
  value(p, x, slope) {
    const n = x.length, W = scratch(p[1], n + 1);
    for (let k = 0; k < n; k++) dual.seed(W.seeds[k], x[k], k);
    velocities(p, W.seeds, W);
    const own = p[2];
    dual.multiply(W.out, W.c[own], W.u[own]);
    for (let k = 0; k < n; k++) slope[k] = W.out[k + 1];
    return W.out[0];
  },
  dual(p, X, out) {
    const W = scratch(p[1], out.length);
    velocities(p, X, W);
    return dual.multiply(out, W.c[p[2]], W.u[p[2]]);
  },
});

// What the lab's motion carries of species own on a segment, given the volume-averaged velocity v: the
// reference velocity of the group's frame, u_ref = (v − Σ_k v̄_k J_k)/(Σ_k v̄_k c̃_k), times c̃_own, so
// that Σ v̄_i (J_i + c̃_i·u_ref) = v exactly (J from the same evaluation as the group's channels: the
// matrix's frame, where its own flux is 0, or the volume frame, where Σ v̄ J = 0). inputs: the group's
// 4m, then v; p: the group's (its own the carried species; the w the partial molar volumes v̄).
function carried(p, X, out, W) {
  const m = p[1], own = p[2], w0 = 5, { c, u, t1, t2, t3 } = W;
  // (in the volume frame Σ v̄ J is 0 by construction: summed, it would be its terms' rounding, which
  // a reference shift moves; only the matrix's frame needs the solve)
  if (p[3] === 0) velocities(p, X, W); else means(p, m, 5 + m, X, W);
  t1.fill(0); t2.fill(0);
  for (let k = 0; k < m; k++) {
    const vk = p[w0 + k];
    if (vk === 0) continue;
    dual.scale(t3, c[k], vk); dual.add(t2, t2, t3); // Σ v̄ c̃
    if (p[3] === 0) { dual.multiply(t3, t3, u[k]); dual.add(t1, t1, t3); } // Σ v̄ J
  }
  dual.subtract(t1, X[4 * m], t1);
  dual.reciprocal(t2, t2);
  dual.multiply(t1, t1, t2); // u_ref
  return dual.multiply(out, c[own], t1);
}

export const volumeFlux = Object.freeze({
  name: 'volume-flux', version: 1, arity: -1, scratch: 0,
  value(p, x, slope) {
    const n = x.length, W = scratch(p[1], n + 1);
    for (let k = 0; k < n; k++) dual.seed(W.seeds[k], x[k], k);
    carried(p, W.seeds, W.out, W);
    for (let k = 0; k < n; k++) slope[k] = W.out[k + 1];
    return W.out[0];
  },
  dual(p, X, out) {
    return carried(p, X, out, scratch(p[1], out.length));
  },
});

// The mixture's L (per unit 1/h) at a uniform composition c (mol/m³, in the mixture's order), for
// readouts: N = −L·Δη/h. p as the law's (its own and inputs aside).
export function transportMatrix(p, c) {
  const m = p[1], ref0 = 5 + m, n = 4 * m, W = scratch(m, n + 1), x = new Float64Array(n);
  for (let k = 0; k < m; k++) { x[4 * k] = Math.log(c[k] / p[ref0 + k]); x[4 * k + 1] = x[4 * k]; }
  for (let k = 0; k < n; k++) dual.seed(W.seeds[k], x[k], k);
  velocities(p, W.seeds, W);
  // at e = 0 every flux is 0 and ∂N_i/∂e_k = c_i ∂u_i/∂e_k = −L_ik/h, h = 1/p[0]
  const L = Array.from({ length: m }, () => new Float64Array(m));
  for (let i = 0; i < m; i++) for (let k = 0; k < m; k++) L[i][k] = (-W.c[i][0] * W.u[i][4 * k + 2 + 1]) / p[0];
  return L;
}
