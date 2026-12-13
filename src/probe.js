// Probes of a compiled model's records at random admissible states, the physics self-checks that
// bind at every stage (the plan's tier one). Each returns a list of violations, empty when the
// records pass; none needs 1.x. They read only roles (channels, stores, inputs, gauge weights),
// so they check an extension's record exactly as a built-in's.
//
//   byKind(model)           the second law per declared kind (below, at byKind): dissipative,
//                           store, tie, driven, modulating, each with its own check.
//   secondLaw(model)        every dissipative channel (a passive species channel with a law),
//                           outside a coupled group:
//                           rate·A > 0 wherever its affinity A (−Σν·level over its endpoints,
//                           held levels their holds': the compiled affinity, which compile has
//                           checked is its law's own affinity input) is nonzero, and rate = 0
//                           where A = 0. The incidence a channel declares and the law it computes
//                           must agree on which way is downhill.
//   coupled(model)          every coupled group (channels of one record sharing a group: drag,
//                           electro-osmosis): its dissipation Σ r_k·A_k ≥ 0 at random states;
//                           every r_k = 0 where every A_k = 0; and there ∂r/∂A (central
//                           differences in the affinities) symmetric (Onsager's reciprocity) and
//                           positive semidefinite. A member whose affinity has no level of its own
//                           to move (both its ends held, inside a port's held window) keeps its
//                           affinity, the drive's: where it is 0 the equilibrium checks run over
//                           the others (a principal submatrix of a PSD L is PSD); where it isn't
//                           they don't (no equilibrium is reachable), and the group is in
//                           `.partlyHeld`, the dissipation's sign still checked. (Counted as a
//                           violation, "no level to move each affinity by", a held Li⁺ window in a
//                           Maxwell–Stefan electrolyte would read 20.)
//                           Per-channel positivity is wrong for these: a dragged flux can run
//                           uphill in its own affinity, paid for by its partner's.
//   electricalGauge(model)  φ̂ + s, η_i + z_i·s, every terminal's V̂ + s (a driven current kept)
//                           leaves every rate, amount,
//                           residual row, readback and terminal charge unchanged.
//   chemicalGauge(def, λ)   η_i + λ_i with μ°_i + λ_i·RT in every material and each contact's level
//                           for i moved with it (offset + λ_i·V_T/z_i, or μ + λ_i·RT) leaves them
//                           unchanged, for λ orthogonal to every reaction (a reference shift).
//                           A conductor has no μ° (its carrier's reference is its contacts'), and
//                           its face's zeroCharge (V_F − φ_edge at zero charge) is in its carrier's
//                           frame: it moves by λ_i·V_T/z_i with it. Covariance holds only so: with
//                           zeroCharge left where it was, the face's stored charge changes (the
//                           Fe cell's by ~9% at λ_e = 0.7), and the probe reports it.
//                           Compile checks the same statically, on each input's declared refs; this
//                           checks that the refs are true of the numbers (the constants move).
//   derivatives(model)      each law's analytic slopes against its dual evaluation, and against
//                           central differences in a well-conditioned regime; the assembled J·v
//                           (the operator's exact action) against central differences of F, M·v
//                           against those of the storage S, and the readbacks' Jr·v, Mr·v and the
//                           terminals' charge Mq·v against those of R, SR and Q; and ∂/∂V̂_t of each
//                           of F, R, S, SR and Q (the stencils' drive parts and drive-only twins,
//                           assemble.js driveDerivative) against central differences in V̂_t.
//   storage(model)          every species store: its amount rises with its own level (∂n/∂η > 0,
//                           the storage half of the second law: M positive on the levels), and
//                           falls with its box's φ̂ by exactly its booked charge, ∂n/∂φ̂ = −z·∂n/∂η
//                           (the Maxwell relation between the amount it stores and the charge it
//                           puts in Gauss), at random states (a held level's store: its ∂n/∂η from
//                           its law's slope and its level's weight before the hold substituted it).
//                           An isotherm's stores (a diffuse layer's Γ_i, reading its plane's φ̂ and
//                           the other ions) are byKind's, checked jointly with its charge (Gibbs).
//   chargeSign(model)       every charge contribution to a Gauss row carries charge down the
//                           potential it reads: a displacement or a plate's charge grows with the
//                           drop it reads (ε > 0, C > 0), a mobile charge store screens (its charge
//                           in the box falls as the box's φ̂ rises).
//   patch(model)            a patch test per transport channel whose law claims exactness for
//                           drift–diffusion (law.patch: SG; two endpoints of one species, ν
//                           opposite): at uniform concentration in any field, and at zero
//                           field for any two concentrations, its flux is G·c·A and G·(c_L − c_R)
//                           with one conductance G > 0 for every sample: the exactness the second
//                           law can't see (a first-order drift scheme is admissible, and not
//                           this). Returns violations, each channel's G in `.conductances`, and
//                           the channels it couldn't sample in `.skipped` (a skip is no pass).
//   exempt(model)           the driven channels (a lamp, a pump, a current source), each with what does its work: what
//                           the second law isn't asked of.
//   flowSplit(model)        each flow's channel (advection, work by 'flow'): what the pump doesn't put
//                           in is dissipated, r·A + carriedPower ≥ 0 at random states, half of them
//                           near rest, to 16ε of the terms summed (the fitted profile's (D/h)∫c·η′²,
//                           constitutive.js sgFlow); byKind's driven check runs it.
//   ledger(model, state, visit)
//                           at a steady state, the second law's ledger in W (per m² planar): what the
//                           driven channels bring in (a light, a flow), what is dissipated, and what
//                           leaves at each terminal, input = dissipation + ties + out to rounding;
//                           any other state refused by name ({ ok: false, reason }). visit(c, terms),
//                           if given, is called once per species channel with the terms it adds to
//                           the book, { dissipated, input, tie } in W (the kit's dissipation(r) splits
//                           the book by them, so its parts and the ledger's total are one sum's).
//
// Static checks moved into compile (layout.js), where a record can't get past them at all: the
// conjugacy of a tie with its multiplier's affinity, a law's affinity input against its own
// endpoints, z declared once (a store's charge, a terminal's charge derived), the chemical gauge
// on declared refs. "Physically wrong" here means breaking a law every device obeys; a record
// contradicting the definition it came from (a seed of the wrong size, B's store with A's μ°) is
// for the analytic device checks.
//
// Random states: levels and φ̂ uniform in ±span thermal units, terminal V̂ likewise, from a fixed
// seed. A violation names the record and channel or row, and the numbers.
import { evaluate, evaluateLaws, workspace, affine, driveDerivative } from './assemble.js';
import { compile } from './compile.js';
import { compileOperator } from './operator.js';
import { conjugacy } from './layout.js';

export function random(seed = 1) {
  let s = seed >>> 0 || 1;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

// (a state, a gate's fraction, inside the bounds its modulating channel holds: a state is never
// outside them, and a gated link's conductance Π x^p is nonnegative only inside)
const stateBounds = (L) => new Map(L.channels.filter((c) => c.secondLaw === 'modulating' && c.rows.length === 1).map((c) => [c.rows[0], c.bounds]));
function randomState(model, rand, span) {
  const L = model.layout, u = new Float64Array(L.n), uLo = new Float64Array(L.n), bounds = stateBounds(L);
  for (let s = 0; s < L.n; s++) {
    const b = L.kind[s] === 'state' ? bounds.get(s) : null;
    u[s] = b ? b[0] + (b[1] - b[0]) * rand() : (2 * rand() - 1) * (L.kind[s] === 'phi' || L.kind[s] === 'level' || L.kind[s] === 'V' ? span : 1e-3);
  }
  const Vhat = Float64Array.from({ length: model.layout.drives }, (_, k) => (k < model.terminals.length ? (2 * rand() - 1) * span : 1)); // (each light at its definition's)
  return { u, uLo, Vhat };
}

// Move slot s so the affine input x reads 0, the low word making it exact: true where it can.
function zero(x, s, u, uLo, Vhat, acc) {
  const k = Array.from(x.form.slots).indexOf(s);
  if (k < 0) return false;
  const w = x.form.weights[k];
  const rest = affine(x, u, uLo, Vhat, acc) - w * (u[s] + uLo[s]);
  u[s] = -rest / w;
  uLo[s] = 0;
  uLo[s] = -affine(x, u, uLo, Vhat, acc) / w;
  return true;
}

export function secondLaw(model, { samples = 64, seed = 1, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), acc = new Float64Array(2), out = [];
  const channels = L.channels.filter((c) => c.secondLaw === 'dissipative' && c.law && !c.group);
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    for (const c of channels) {
      const r = ws.rate[c.index], A = affine(c.A, u, uLo, Vhat, acc);
      // (an affinity exactly 0 where the drive alone sets it, a reaction between two levels a contact
      // holds alike: its rate 0)
      if (A === 0 ? r !== 0 : !(r * A > 0)) out.push({ check: A === 0 ? 'rate = 0 at A = 0' : 'rate·A > 0', record: c.record, channel: c.id, rate: r, affinity: A });
      // at zero affinity: move one of its levels onto it (a channel between two held boxes has
      // its affinity from the drive alone, and is tested off zero only)
      const s = c.A.form.slots[0];
      if (s === undefined) continue;
      const keep = u[s], keepLo = uLo[s];
      zero(c.A, s, u, uLo, Vhat, acc);
      evaluateLaws(model, u, uLo, Vhat, ws);
      const r0 = ws.rate[c.index], A1 = affine(c.A, u, uLo, Vhat, acc);
      const slope = Math.abs(r) / Math.max(Math.abs(A), 1);
      if (!(Math.abs(r0) <= 1e-12 * slope + Math.abs(A1) * slope * 4)) {
        out.push({ check: 'rate = 0 at A = 0', record: c.record, channel: c.id, rate: r0, affinity: A1 });
      }
      u[s] = keep; uLo[s] = keepLo;
      evaluateLaws(model, u, uLo, Vhat, ws);
    }
  }
  return out;
}

// Solve the small dense system A x = b in place (partial pivoting); false where it's singular.
function dense(A, b) {
  const m = b.length;
  for (let c = 0; c < m; c++) {
    let p = c;
    for (let r = c + 1; r < m; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
    if (!(Math.abs(A[p][c]) > 0)) return false;
    [A[c], A[p]] = [A[p], A[c]]; [b[c], b[p]] = [b[p], b[c]];
    for (let r = c + 1; r < m; r++) {
      const f = A[r][c] / A[c][c];
      for (let q = c; q < m; q++) A[r][q] -= f * A[c][q];
      b[r] -= f * b[c];
    }
  }
  for (let c = m - 1; c >= 0; c--) {
    let v = b[c];
    for (let q = c + 1; q < m; q++) v -= A[c][q] * b[q];
    b[c] = v / A[c][c];
  }
  return true;
}

export function coupled(model, { samples = 32, seed = 6, span = 6, h = 1e-6 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), acc = new Float64Array(2), out = [];
  const groups = new Map(), partlyHeld = new Set();
  for (const c of L.channels) if (c.group) { if (!groups.has(c.group)) groups.set(c.group, []); groups.get(c.group).push(c); }
  for (const [name, all] of groups) {
    // one distinct level per affinity to move it with, and the weights it moves each affinity by; a
    // member with none (its levels held, or taken) keeps its affinity
    const slots = [], members = [], held = [];
    for (const c of all) {
      const s = Array.from(c.A.form.slots).find((q) => !slots.includes(q));
      if (s === undefined) { held.push(c); continue; }
      slots.push(s);
      members.push(c);
    }
    const m = members.length;
    const W = members.map((c) => slots.map((s) => { const k = Array.from(c.A.form.slots).indexOf(s); return k < 0 ? 0 : c.A.form.weights[k]; }));
    const affinities = (u, uLo, Vhat) => members.map((c) => affine(c.A, u, uLo, Vhat, acc));
    const rates = (u, uLo, Vhat) => { evaluateLaws(model, u, uLo, Vhat, ws); return members.map((c) => ws.rate[c.index]); };
    // (the held members' share of the dissipation; their affinities at a state, 0 where held alike)
    const heldTerms = (u, uLo, Vhat) => held.map((c) => [ws.rate[c.index], affine(c.A, u, uLo, Vhat, acc)]);
    // move the chosen levels so the affinities become `target`
    const setAffinities = (u, uLo, Vhat, target) => {
      const now = affinities(u, uLo, Vhat), b = target.map((t, k) => t - now[k]), A = W.map((row) => row.slice());
      if (!dense(A, b)) return false;
      slots.forEach((s, k) => { u[s] += b[k]; });
      return true;
    };
    for (let k = 0; k < samples; k++) {
      const { u, uLo, Vhat } = randomState(model, rand, span);
      const A = affinities(u, uLo, Vhat), r = rates(u, uLo, Vhat), fixed = heldTerms(u, uLo, Vhat);
      let diss = 0, size = 0;
      for (let q = 0; q < m; q++) { diss += r[q] * A[q]; size += Math.abs(r[q] * A[q]); }
      for (const [rh, Ah] of fixed) { diss += rh * Ah; size += Math.abs(rh * Ah); }
      if (!(diss >= -1e-12 * size)) out.push({ check: 'coupled: Σ r·A ≥ 0', group: name, dissipation: diss, rates: r, affinities: A });
      // at equilibrium (every affinity of the group at 0): no rate, and a PSD linear response; a held
      // member's affinity is the drive's, so only where every one of them is 0
      if (!m || fixed.some(([, Ah]) => Ah !== 0)) { partlyHeld.add(name); continue; }
      if (!setAffinities(u, uLo, Vhat, new Array(m).fill(0))) { out.push({ check: 'coupled: affinities not independent', group: name }); continue; }
      const r0 = rates(u, uLo, Vhat), scale = Math.max(...r.map(Math.abs), 1e-300);
      if (!r0.every((v) => Math.abs(v) <= 1e-9 * scale)) out.push({ check: 'coupled: r = 0 at A = 0', group: name, rates: r0 });
      const Lmat = members.map(() => new Array(m).fill(0));
      for (let q = 0; q < m; q++) {
        const e = new Array(m).fill(0);
        const up = u.slice(); e[q] = h; setAffinities(up, uLo, Vhat, e);
        const dn = u.slice(); e[q] = -h; setAffinities(dn, uLo, Vhat, e);
        const rp = rates(up, uLo, Vhat), rm = rates(dn, uLo, Vhat);
        for (let p = 0; p < m; p++) Lmat[p][q] = (rp[p] - rm[p]) / (2 * h);
      }
      // reciprocal: L symmetric (an antisymmetric part dissipates nothing and passes the rest)
      const scaleL = Math.max(...Lmat.flat().map(Math.abs), 1e-300);
      let asym = 0;
      for (let p = 0; p < m; p++) for (let q = 0; q < p; q++) asym = Math.max(asym, Math.abs(Lmat[p][q] - Lmat[q][p]));
      if (!(asym <= 1e-6 * scaleL)) out.push({ check: 'coupled: ∂r/∂A not symmetric (Onsager)', group: name, response: Lmat });
      // the symmetric part, positive semidefinite: a Cholesky with a relative floor
      const S = Lmat.map((row, p) => row.map((v, q) => (v + Lmat[q][p]) / 2)), big = Math.max(...S.flat().map(Math.abs), 1e-300);
      for (let c = 0; c < m; c++) {
        for (let j = 0; j < c; j++) S[c][c] -= S[c][j] * S[c][j];
        if (!(S[c][c] >= -1e-8 * big)) { out.push({ check: 'coupled: ∂r/∂A not positive semidefinite', group: name, response: Lmat }); break; }
        const d = Math.sqrt(Math.max(S[c][c], 0));
        for (let p = c + 1; p < m; p++) {
          for (let j = 0; j < c; j++) S[p][c] -= S[p][j] * S[c][j];
          S[p][c] = d > 1e-8 * Math.sqrt(big) ? S[p][c] / d : 0;
        }
      }
    }
  }
  // (non-enumerable: the list compares as its violations alone)
  if (partlyHeld.size) Object.defineProperty(out, 'partlyHeld', { value: [...partlyHeld], enumerable: false });
  return out;
}

function compare(model, a, b, ws, what, out, shift) {
  const L = model.layout;
  let M = Math.abs(shift);
  for (const v of a.u) M = Math.max(M, Math.abs(v));
  for (let r = 0; r < L.nRows; r++) {
    const J = r < L.n ? ws.rowJ[r] : ws.rowJr[r - L.n];
    const tol = 1e-12 * ws.scaleAll[r] + 4e-16 * M * J + Number.MIN_VALUE;
    if (!(Math.abs(a.F[r] - b.F[r]) <= tol)) out.push({ check: `${what}: ${r < L.n ? 'residual' : 'readback'}`, row: r < L.n ? L.keys[r] : L.readbacks[r - L.n].key, before: a.F[r], after: b.F[r], tol });
  }
  for (let t = 0; t < a.Q.length; t++) {
    const tol = 1e-12 * Math.abs(a.Q[t]) + 1e-12 * ws.scaleR.reduce((x, y) => x + y, 0) + 4e-16 * M * (ws.coefMq.reduce((x, y) => x + Math.abs(y), 0)) + Number.MIN_VALUE;
    if (!(Math.abs(a.Q[t] - b.Q[t]) <= tol)) out.push({ check: `${what}: terminal charge`, terminal: model.terminals[t].name, before: a.Q[t], after: b.Q[t] });
  }
  for (const st of L.stores) {
    const x = a.amount[st.index], y = b.amount[st.index];
    if (!(Math.abs(x - y) <= 1e-12 * Math.abs(x) + 4e-16 * M * Math.abs(x) + Number.MIN_VALUE)) out.push({ check: `${what}: amount`, record: st.record, store: st.id, before: x, after: y });
  }
  for (const c of L.channels) {
    if (!c.law) continue;
    const ra = a.rate[c.index], rb = b.rate[c.index];
    let size = 0;
    for (let k = 0; k < c.inputs.length; k++) size += Math.abs(a.slopes[c.offset + k]) * 4e-16 * M * c.inputs[k].form.weights.reduce((t, w) => t + Math.abs(w), 1);
    if (!(Math.abs(ra - rb) <= 1e-12 * Math.abs(ra) + size + Number.MIN_VALUE)) out.push({ check: `${what}: rate`, record: c.record, channel: c.id, before: ra, after: rb });
  }
}
const snapshot = (ws, u) => ({ u, F: ws.Fall.slice(), Q: ws.Q.slice(), rate: ws.rate.slice(), amount: ws.amount.slice(), slopes: ws.slopes });

export function electricalGauge(model, { samples = 16, seed = 2, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), out = [];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    const s = (2 * rand() - 1) * span;
    const a = evaluate(model, u, uLo, Vhat, workspace(model));
    // (a terminal driven by a current keeps its current: only voltages move; its V is an unknown,
    // of gauge 1, so it moves with u)
    const kinds = model.drive().terminalKinds;
    const u2 = u.map((v, j) => v + L.gauge[j] * s), V2 = Vhat.map((v, t) => (kinds[t] === 'I' || t >= kinds.length ? v : v + s)); // (a light's multiple has no gauge)
    const b = evaluate(model, u2, uLo, V2, workspace(model));
    compare(model, snapshot(a, u), snapshot(b, u2), a, `shift ${s.toFixed(3)}`, out, s);
  }
  return out;
}

// The definition with species i's reference moved by λ_i (in RT): its μ° in every material, every graded region and on every face's adsorbates, its
// held level at every contact (an equilibrium link's, or a rate link's outside phase) and in every port's outside phase (its terminal's, each link's), and a conductor's face's zeroCharge, in its carrier's frame (a
// conductor itself has no μ°).
export function shiftReferences(def, lambda) {
  const RT = 8.31446261815324 * (def.T ?? 298.15), VT = RT / 96485.33212331001;
  const d = structuredClone(def);
  const index = new Map(d.species.map((sp, i) => [sp.name, i]));
  for (const mat of Object.values(d.materials)) {
    if (mat.conductor) {
      // (a host's inserted species have their μ°; its carrier none)
      for (const [name, q] of Object.entries(mat.inserted ?? {})) mat.inserted[name] = { ...q, mu0: q.mu0 + lambda[index.get(name)] * RT };
      continue;
    }
    // (a fresh entry each: a definition may share one parameter object between species, as a
    // structured clone keeps it shared)
    for (const [name, p] of Object.entries(mat.species)) mat.species[name] = { ...p, mu0: p.mu0 + lambda[index.get(name)] * RT };
  }
  // (a graded region's μ° profile is its species' too)
  for (const reg of d.regions ?? []) {
    for (const [name, gr] of Object.entries(reg?.grade ?? {})) {
      if (!index.has(name) || !gr?.mu0) continue;
      reg.grade[name] = { ...gr, mu0: { ...gr.mu0, values: gr.mu0.values.map((v) => v + lambda[index.get(name)] * RT) } };
    }
  }
  // (an adsorbate's μ° on a face is its species' too)
  for (const face of Array.isArray(d.interfaces) ? d.interfaces : Object.values(d.interfaces ?? {})) {
    for (const side of Object.values(face?.inner ?? {})) {
      for (const [name, a] of Object.entries(side?.adsorbates ?? {})) side.adsorbates[name] = { ...a, mu0: a.mu0 + lambda[index.get(name)] * RT };
    }
  }
  // each face (an array by position, or keyed 'A|B' by its regions' names) beside a conductor
  const carrier = (r) => d.materials[d.regions[r]?.material]?.conductor?.species;
  const faces = Array.isArray(d.interfaces) ? d.interfaces.map((x, f) => [f, f])
    : Object.keys(d.interfaces ?? {}).map((k) => {
      const [a, b] = k.split('|').map((y) => y.trim());
      return [k, d.regions.findIndex((reg, r) => reg.name?.trim() === a && d.regions[r + 1]?.name?.trim() === b)];
    });
  for (const [k, f] of faces) {
    const x = d.interfaces[k], name = f >= 0 ? carrier(f) ?? carrier(f + 1) : undefined;
    if (name === undefined || !Number.isFinite(x?.zeroCharge)) continue;
    const i = index.get(name);
    d.interfaces[k] = { ...x, zeroCharge: x.zeroCharge + (lambda[i] * VT) / d.species[i].z };
  }
  // a port's outside phase: its terminal species at z·(V + offset), and each link's level given
  // outright (an offset, or a neutral one's μ; a bath's follows its species' μ°, and a link with
  // neither is the terminal's, at the port's offset)
  for (const [k, pt] of (d.ports ?? []).entries()) {
    const q = d.ports[k] = { ...pt };
    if (pt?.terminal !== undefined && index.has(pt.terminal)) {
      const i = index.get(pt.terminal);
      q.offset = (pt.offset ?? 0) + (lambda[i] * VT) / d.species[i].z;
    }
    if (!pt?.species) continue;
    q.species = { ...pt.species };
    for (const [name, raw] of Object.entries(pt.species)) {
      if (typeof raw !== 'object' || !index.has(name)) continue;
      const i = index.get(name), link = { ...raw };
      if (link.offset !== undefined) link.offset += (lambda[i] * VT) / d.species[i].z;
      if (link.mu !== undefined) link.mu += lambda[i] * RT;
      q.species[name] = link;
    }
  }
  for (const side of ['left', 'right']) {
    if (!d.contacts?.[side]?.species) continue;
    const c = d.contacts[side] = { ...d.contacts[side], species: { ...d.contacts[side].species } };
    for (const [name, raw] of Object.entries(c.species)) {
      const i = index.get(name), z = d.species[i].z, link = typeof raw === 'string' ? { type: raw } : { ...raw };
      // (a rate link's outside level as an equilibrium link's: the outside phase's level of i)
      if (link.type === 'blocked') continue;
      if (z === 0) link.mu += lambda[i] * RT;
      else link.offset = (link.offset ?? (c.terminal === name ? 0 : NaN)) + (lambda[i] * VT) / z;
      c.species[name] = link;
    }
  }
  return d;
}

export function chemicalGauge(def, lambda, { samples = 16, seed = 3, span = 20, options = {} } = {}) {
  const A = compile(def, options), B = compile(shiftReferences(def, lambda), options);
  const L = A.layout, rand = random(seed), out = [];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(A, rand, span);
    const a = evaluate(A, u, uLo, Vhat, workspace(A));
    const u2 = u.map((v, j) => v + (L.chem[j] >= 0 ? lambda[L.chem[j]] : 0));
    const b = evaluate(B, u2, uLo, Vhat, workspace(B));
    compare(A, snapshot(a, u), snapshot(b, u2), a, `λ ${lambda}`, out, Math.max(...lambda.map(Math.abs)));
  }
  return out;
}

// Σ coef_j·scatter_j·(form_j·v) over a stencil list, onto `size` rows.
function act(list, coef, v, size) {
  const out = new Float64Array(size);
  list.forEach((j, q) => {
    let f = 0;
    for (let k = 0; k < j.form.slots.length; k++) f += j.form.weights[k] * v[j.form.slots[k]];
    for (let k = 0; k < j.scatter.slots.length; k++) out[j.scatter.slots[k]] += coef[q] * j.scatter.weights[k] * f;
  });
  return out;
}

export function derivatives(model, { samples = 16, seed = 4, span = 4, h = 1e-6 } = {}) {
  const L = model.layout, rand = random(seed), out = [];
  const pieces = [...L.channels.filter((c) => c.law).map((c) => ({ c, kind: 'channel' })), ...L.stores.map((c) => ({ c, kind: 'store' }))];
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    const acc = new Float64Array(2);
    for (const { c } of pieces) {
      const m = c.inputs.length;
      if (!m) continue;
      const x = Float64Array.from(c.inputs, (inp) => affine(inp, u, uLo, Vhat, acc)), slope = new Float64Array(m);
      const value = c.law.value(c.params, x, slope);
      const X = Array.from({ length: m }, (_, j) => { const r = new Float64Array(m + 1); r[0] = x[j]; r[j + 1] = 1; return r; });
      const t = Array.from({ length: Math.max(1, c.law.scratch) }, () => new Float64Array(m + 1)), D = new Float64Array(m + 1);
      c.law.dual(c.params, X, D, t);
      const scale = Math.max(Math.abs(value), ...Array.from(slope, Math.abs));
      if (!(Math.abs(D[0] - value) <= 1e-13 * scale)) out.push({ check: 'dual value', record: c.record, piece: c.id, analytic: value, dual: D[0] });
      for (let j = 0; j < m; j++) {
        if (!(Math.abs(D[j + 1] - slope[j]) <= 1e-12 * scale)) out.push({ check: `dual slope ${j}`, record: c.record, piece: c.id, analytic: slope[j], dual: D[j + 1] });
        const xp = x.slice(), xm = x.slice();
        xp[j] += h; xm[j] -= h;
        const fd = (c.law.value(c.params, xp, new Float64Array(m)) - c.law.value(c.params, xm, new Float64Array(m))) / (2 * h);
        if (!(Math.abs(fd - slope[j]) <= 1e-6 * scale)) out.push({ check: `difference slope ${j}`, record: c.record, piece: c.id, analytic: slope[j], difference: fd });
      }
    }
    // the assembled action against central differences of the whole residual
    const ws = evaluate(model, u, uLo, Vhat, workspace(model));
    const op = compileOperator({ sizes: L.sizes, border: L.border, J: L.stencils.J, M: L.stencils.M }).bind({ J: ws.coefJ, M: ws.coefM });
    const v = Float64Array.from({ length: L.n }, () => 2 * rand() - 1);
    const Jv = op.apply(v, new Float64Array(L.n));
    const P = evaluate(model, u.map((y, j) => y + h * v[j]), uLo, Vhat, workspace(model));
    const Mi = evaluate(model, u.map((y, j) => y - h * v[j]), uLo, Vhat, workspace(model));
    for (let r = 0; r < L.n; r++) {
      const fd = (P.F[r] - Mi.F[r]) / (2 * h);
      if (!(Math.abs(fd - Jv[r]) <= 1e-6 * ws.rowJ[r] + 1e-9 * ws.scale[r])) out.push({ check: 'J·v', row: L.keys[r], action: Jv[r], difference: fd, rowJ: ws.rowJ[r] });
    }
    // M = ∂S/∂x, the storage half: M·v (the operator at a = 0, b = 1, less its unit-weight pins,
    // of which there are none without laws) against central differences of S
    const Mop = compileOperator({ sizes: L.sizes, border: L.border, M: L.stencils.M }).bind({ M: ws.coefM, a: 0, b: 1 });
    const Mv = Mop.apply(v, new Float64Array(L.n));
    for (let r = 0; r < L.n; r++) {
      const fd = (P.S[r] - Mi.S[r]) / (2 * h), size = Math.abs(ws.S[r]) * (1 + Math.abs(v[r]) + 1);
      if (!(Math.abs(fd - Mv[r]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'M·v', row: L.keys[r], action: Mv[r], difference: fd });
    }
    // the readbacks and the terminals' charge: their own stencils against differences
    const H = L.readbacks.length, { Jr, Mr, Mq } = L.stencils;
    const Jrv = act(Jr, ws.coefJr, v, H), Mrv = act(Mr, ws.coefMr, v, H), Mqv = act(Mq, ws.coefMq, v, L.terminals.length);
    for (let q = 0; q < H; q++) {
      const fd = (P.R[q] - Mi.R[q]) / (2 * h);
      if (!(Math.abs(fd - Jrv[q]) <= 1e-6 * ws.rowJr[q] + 1e-9 * ws.scaleR[q] + Number.MIN_VALUE)) out.push({ check: 'Jr·v', row: L.readbacks[q].key, action: Jrv[q], difference: fd });
      const fs = (P.SR[q] - Mi.SR[q]) / (2 * h), size = Math.abs(ws.SR[q]) * 3;
      if (!(Math.abs(fs - Mrv[q]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'Mr·v', row: L.readbacks[q].key, action: Mrv[q], difference: fs });
    }
    for (let t = 0; t < L.terminals.length; t++) {
      const fd = (P.Q[t] - Mi.Q[t]) / (2 * h), size = ws.coefMq.reduce((x, y) => x + Math.abs(y), 0) + Math.abs(ws.Q[t]);
      if (!(Math.abs(fd - Mqv[t]) <= 1e-6 * size + Number.MIN_VALUE)) out.push({ check: 'Mq·v', terminal: model.terminals[t].name, action: Mqv[t], difference: fd });
    }
    // ∂/∂V̂_t of every row, storage, readback and terminal charge (the drive parts of the stencils
    // and their drive-only twins) against central differences in that terminal's V̂ alone
    for (let t = 0; t < L.terminals.length; t++) {
      const up = Vhat.slice(), down = Vhat.slice();
      up[t] += h; down[t] -= h;
      const Pv = evaluate(model, u, uLo, up, workspace(model)), Mv2 = evaluate(model, u, uLo, down, workspace(model));
      const name = model.terminals[t].name;
      const sizeOf = (list, coef) => list.reduce((x, j, q) => x + Math.abs(coef[q]) * (j.drive ? j.drive.weights.reduce((y, w) => y + Math.abs(w), 0) : 0), 0);
      const checks = [
        ['F', 'F', L.n, (r) => 1e-6 * (ws.rowJ[r] + sizeOf(L.stencils.JV, ws.coefJV)) + 1e-9 * ws.scale[r]],
        ['R', 'R', H, (q) => 1e-6 * (ws.rowJr[q] + sizeOf(L.stencils.JrV, ws.coefJrV)) + 1e-9 * ws.scaleR[q]],
        ['S', 'S', L.n, (r) => 1e-6 * Math.abs(ws.S[r]) * 3],
        ['SR', 'SR', H, (q) => 1e-6 * Math.abs(ws.SR[q]) * 3],
        ['Q', 'Q', L.terminals.length, (q) => 1e-6 * (ws.coefMq.reduce((x, y) => x + Math.abs(y), 0) + sizeOf(L.stencils.MqV, ws.coefMqV) + Math.abs(ws.Q[q]))],
      ];
      for (const [which, field, size, tol] of checks) {
        const d = driveDerivative(model, ws, which, t, new Float64Array(size));
        for (let r = 0; r < size; r++) {
          const fd = (Pv[field][r] - Mv2[field][r]) / (2 * h);
          if (!(Math.abs(fd - d[r]) <= tol(r) + Number.MIN_VALUE)) {
            const row = which === 'F' || which === 'S' ? L.keys[r] : which === 'Q' ? model.terminals[r].name : L.readbacks[r].key;
            out.push({ check: `∂${which}/∂V̂ ${name}`, row, stencil: d[r], difference: fd });
          }
        }
      }
    }
  }
  return out;
}

export function storage(model, { samples = 8, seed = 8, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), out = [];
  const weightOn = (x, s) => { const k = Array.from(x.form.slots).indexOf(s); return k < 0 ? 0 : x.form.weights[k]; };
  const phiOf = (r) => (r < L.n ? r : L.slotOf.get(L.readbacks[r - L.n].key) ?? -1);
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    for (const st of L.stores) {
      // (an isotherm's stores read their plane's φ̂ and the other ions' activities by design, and are
      // checked jointly with its charge, byKind's store check: Gibbs, not a store's own Maxwell)
      if (st.of !== 'species' || st.isotherm) continue;
      const slope = (s) => st.inputs.reduce((t, x, j) => t + ws.slopes[st.offset + j] * weightOn(x, s), 0);
      const a = ws.amount[st.index], phi = st.gauss >= 0 ? phiOf(st.gauss) : -1;
      const dEta = st.row < L.n ? slope(st.row) : ws.slopes[st.offset] * st.etaWeight, dPhi = phi >= 0 ? slope(phi) : 0;
      if (!(dEta > 0) && a > 0) out.push({ check: 'storage: the amount rises with its level', record: st.record, store: st.id, slope: dEta });
      // the φ̂ it reads, every φ̂ slot its inputs name, against the charge it books in its own box
      for (const x of st.inputs) for (const s of x.form.slots) if (L.kind[s] === 'phi' && s !== phi) out.push({ check: 'storage: reads a φ̂ it books no charge in', record: st.record, store: st.id, phi: L.keys[s] });
      // ∂n/∂φ̂ = −z·∂n/∂η
      const want = -st.charge * dEta;
      if (!(Math.abs(dPhi - want) <= 1e-12 * Math.abs(st.charge * a) + Number.MIN_VALUE)) out.push({ check: 'storage: ∂n/∂φ̂ is not −z·∂n/∂η (Maxwell)', record: st.record, store: st.id, dPhi, want });
    }
  }
  return out;
}

export function chargeSign(model, { samples = 4, seed = 5, span = 20 } = {}) {
  // For each Gauss row a charge contribution enters, its share of that row, F_r, must grow with
  // the row's own φ̂: a displacement ε/h·(φ̂_L − φ̂_R) out of L, a plate's C·(V − φ) in the edge
  // box's row the other way, a mobile store's −z·c(η − zφ̂) (its slope z²c ≥ 0). A negative ε or
  // a reversed plate fails. (A held φ̂'s Gauss row is a readback, read here like any other.)
  const L = model.layout, rand = random(seed), ws = workspace(model), out = [];
  const phiOf = (r) => (r < L.n ? r : L.slotOf.get(L.readbacks[r - L.n].key) ?? -1); // a held φ̂ has no slot
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    evaluateLaws(model, u, uLo, Vhat, ws);
    const slopeOn = (inputs, offset, s) => {
      let slope = 0;
      inputs.forEach((x, j) => { for (let q = 0; q < x.form.slots.length; q++) if (x.form.slots[q] === s) slope += ws.slopes[offset + j] * x.form.weights[q]; });
      return slope;
    };
    for (const c of L.channels) {
      if (c.carries !== 'charge' || !c.law) continue;
      for (const { row, nu } of c.ends) {
        const s = phiOf(row);
        if (s < 0) continue;
        const share = -nu * slopeOn(c.inputs, c.offset, s);
        if (!(share > 0)) out.push({ check: 'charge carried against its field', record: c.record, channel: c.id, row: L.keys[s], slope: share });
      }
    }
    for (const st of L.stores) {
      if (st.gauss < 0 || !st.inputs.length) continue;
      const s = phiOf(st.gauss);
      if (s < 0) continue;
      const share = -st.charge * slopeOn(st.inputs, st.offset, s);
      if (!(st.terminal >= 0 ? share > 0 : share >= 0)) out.push({ check: 'charge stored against its field', record: st.record, store: st.id, row: L.keys[s], slope: share });
    }
  }
  return out;
}

export function patch(model, { samples = 12, seed = 7, span = 8 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), acc = new Float64Array(2), out = [];
  out.conductances = new Map();
  out.skipped = [];
  const storeAt = new Map();
  for (const st of L.stores) if (st.row >= 0 && st.inputs.length === 1 && st.law.inverse) storeAt.set(st.row, st);
  const slotOf = (x, kind) => Array.from(x.form.slots).find((s) => L.kind[s] === kind);
  const speciesOf = (r) => (r < L.n ? L.species[r] : L.readbacks[r - L.n].species);
  for (const c of L.channels) {
    if (c.carries !== 'species' || !c.law?.patch || c.ends.length !== 2 || c.ends[0].nu !== -c.ends[1].nu) continue;
    if (speciesOf(c.ends[0].row) !== speciesOf(c.ends[1].row)) continue; // (a reaction, not transport)
    // (a link cut at a held window's edge, features.js cutLink, reads its held end at the edge, its
    // φ̂ interpolated, not at that node's store: the patch's premise, the two nodes' c, isn't its)
    if (c.cut) { out.skipped.push(c.id); continue; }
    const [a, b] = c.ends[0].nu < 0 ? c.ends : [c.ends[1], c.ends[0]]; // flux a → b is ν_b·rate
    const sa = storeAt.get(a.row), sb = storeAt.get(b.row);
    if (!sa || !sb) { out.skipped.push(c.id); continue; }
    const etaA = slotOf(sa.inputs[0], 'level'), etaB = slotOf(sb.inputs[0], 'level');
    const phiA = slotOf(sa.inputs[0], 'phi'), phiB = slotOf(sb.inputs[0], 'phi');
    const amountOf = (st, u, Vhat) => st.law.value(st.params, [affine(st.inputs[0], u, null, Vhat, acc)], new Float64Array(1));
    // set the store's level so its concentration is c (where its level is a slot)
    const setConc = (st, eta, cval, u, Vhat) => {
      const w = st.inputs[0].form.weights[Array.from(st.inputs[0].form.slots).indexOf(eta)];
      const want = st.law.inverse(st.params, cval * st.measure), now = affine(st.inputs[0], u, null, Vhat, acc);
      u[eta] += (want - now) / w;
    };
    const G = [];
    for (let k = 0; k < samples; k++) {
      const { u, Vhat } = randomState(model, rand, span);
      const uniform = k % 2 === 0;
      // the end whose level is a slot follows the other (a held box's is its hold's)
      const [lead, follow, eta] = etaB !== undefined ? [sa, sb, etaB] : etaA !== undefined ? [sb, sa, etaA] : [null, null, undefined];
      if (eta === undefined) break;
      const phiF = follow === sb ? phiB : phiA, phiL = follow === sb ? phiA : phiB;
      if (!uniform) {
        // zero field: the following end's φ̂ at the leading end's (where both are slots; a neutral
        // species reads none, and is field-free already; one end's φ̂ held, this sample is skipped)
        if (phiF !== undefined && phiL !== undefined) u[phiF] = u[phiL];
        else if (phiF !== undefined || phiL !== undefined) continue;
      }
      const cl = amountOf(lead, u, Vhat) / lead.measure;
      setConc(follow, eta, uniform ? cl : cl * Math.exp(2 * rand() - 1), u, Vhat);
      evaluateLaws(model, u, null, Vhat, ws);
      const N = b.nu * ws.rate[c.index], A = affine(c.A, u, null, Vhat, acc);
      const ca = amountOf(sa, u, Vhat) / sa.measure, cb = amountOf(sb, u, Vhat) / sb.measure;
      if (uniform && !(Math.abs(A) > 1e-6)) continue; // (a neutral species at uniform c: no affinity)
      G.push({ g: uniform ? N / (ca * A) : N / (ca - cb), uniform, N, A, ca, cb });
    }
    if (!G.length) { out.skipped.push(c.id); continue; }
    const g0 = G[0].g;
    out.conductances.set(c.id, g0);
    for (const s of G) {
      if (!(s.g > 0) || !(Math.abs(s.g - g0) <= 1e-9 * Math.abs(g0))) {
        out.push({ check: s.uniform ? 'patch: uniform c in a field gives G·c·A' : 'patch: zero field gives G·(c_L − c_R)', record: c.record, channel: c.id, G: s.g, first: g0, flux: s.N, affinity: s.A });
        break;
      }
    }
  }
  return out;
}

// The second law per kind: every channel declares one (layout.js refuses
// an undeclared one, and one contradicting what it is), and each kind has its own check.
//   dissipative  r·A > 0 off A = 0 and r = 0 at it (secondLaw), a coupled group's together (coupled);
//                a series resistance into a terminal among them, its affinity V̂_applied − V̂;
//   store        the Jacobian of what it books on its rows, in those rows' own levels, symmetric, by
//                duals: a charge channel (a displacement: ν_a·∂r/∂φ̂_b = ν_b·∂r/∂φ̂_a) and every
//                species store (its amount n on its balance row and −z·n in its Gauss row, in η and
//                φ̂: the Maxwell relation ∂n/∂φ̂ = −z·∂n/∂η), where both its rows are solved; an
//                isotherm's stores and channel jointly (Gibbs), at a neutral bulk on neutral directions;
//                a statistics model's stores jointly, their capacitance positive definite;
//   tie          layout's conjugacy, read again: a kept tie's input is its link's affinity up to a
//                factor (a shared tie is conjugate by construction: R's level is L's);
//   driven       what does its work, named (exempt: what the second law isn't asked of): a lamp, a
//                pump, a terminal's current source;
//   modulating   its bounds held (at its level's lower bound ν·r ≥ 0, at its upper ν·r ≤ 0) and a
//                nonnegative conductance, ∂(ν·r)/∂(its level) ≤ 0 inside them.
//                A flow's channel (work by 'flow': advection, constitutive.js sgFlow) is driven too, and
//                its law splits r·A exactly: the pump's power v·I (carriedPower) and the profile's
//                dissipation r·A + v·I, which must be ≥ 0 at every state (flowSplit; it needn't vanish
//                at A = 0: the level can rise and fall again across a cell). A light's (work by
//                'light') makes its species at a rate the light alone sets, r ≠ 0 at A = 0, so
//                nothing is asked of its sign: the ledger (below) counts it.
// byKind(model) → { dissipative, store, tie, driven, modulating }, each { channels (how many
// declare it), violations }.
export function byKind(model, { samples = 16, seed = 9, span = 8 } = {}) {
  const L = model.layout, count = (k) => L.channels.filter((c) => c.secondLaw === k).length;
  return {
    dissipative: { channels: count('dissipative'), violations: [...secondLaw(model, { samples: 4 * samples, span: 20 }), ...coupled(model, { samples: 2 * samples })] },
    store: { channels: count('store'), violations: storeSymmetry(model, { samples, seed, span }) },
    tie: { channels: count('tie'), violations: L.ties.flatMap((t) => {
      const c = L.channels.find((ch) => ch.slot === t.slot && ch.secondLaw === 'tie');
      const why = c && (c.A.form.slots.length || t.input.form.slots.length) ? conjugacy(t, c) : null;
      return why ? [{ check: 'tie: its row is its link\'s affinity', record: t.record, channel: c.id, why }] : [];
    }) },
    driven: { channels: count('driven'), violations: [...L.channels.filter((c) => c.secondLaw === 'driven' && !c.work).map((c) => ({ check: 'driven: names its work', record: c.record, channel: c.id })), ...flowSplit(model, { samples: 4 * samples, seed, span })] },
    modulating: { channels: count('modulating'), violations: modulating(model, { samples, seed, span }) },
  };
}

// A flow's channels: what the pump doesn't put in is dissipated, r·A + v·I ≥ 0 (the fitted profile's
// (D/h)∫c·η′² ds, constitutive.js sgFlow), at random states, to its rounding: 16ε of |r·A| and the
// terms v·I sums (carriedScale). Half the samples at span, half at span·10^{−15u} (u uniform on
// [0, 1]): near rest, where the two are first order and their sum second (at span 20 alone it never
// goes there; at 1e-6 alone it would find negatives on a healthy device).
// Returns the violations, and in `.nearest` the smallest |A| it sampled.
export function flowSplit(model, { samples = 64, seed = 1, span = 20 } = {}) {
  const L = model.layout, rand = random(seed), ws = workspace(model), acc = new Float64Array(2), out = [];
  const channels = L.channels.filter((c) => c.secondLaw === 'driven' && c.work?.by === 'flow' && c.law?.carriedPower);
  out.nearest = Infinity;
  if (!channels.length) return out;
  const x = new Float64Array(channels.reduce((m, c) => Math.max(m, c.inputs.length), 0));
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, (k % 2 ? span * 10 ** (-15 * rand()) : span) / 4);
    evaluateLaws(model, u, uLo, Vhat, ws);
    for (const c of channels) {
      c.inputs.forEach((q, j) => { x[j] = affine(q, u, uLo, Vhat, acc); });
      const r = ws.rate[c.index], A = affine(c.A, u, uLo, Vhat, acc), P = c.law.carriedPower(c.params, x), diss = r * A + P;
      if (!Number.isFinite(diss)) continue; // (a flux beyond a double)
      out.nearest = Math.min(out.nearest, Math.abs(A));
      if (!(diss >= -16 * Number.EPSILON * (Math.abs(r * A) + c.law.carriedScale(c.params, x)))) out.push({ check: 'flow: what the pump doesn\'t put in is dissipated', record: c.record, channel: c.id, dissipation: diss, rA: r * A, power: P });
    }
  }
  return out;
}

// ledger(model, state) → the second law's ledger at a steady state, in W (J/s; W/m² planar). Each
// solved balance row's channels sum to its storage, 0 there, so Σ_rows level × (its channels' ν·r)
// telescopes onto the held boxes: Σ_c s·r·A = Σ_h R_h·η_h over every species channel (A = −Σν·η its
// affinity, s its scale, R_h what a held box supplies). Read as what comes in, what is lost and what
// leaves: input, each driven channel's −r·A·RT by what does its work (a light's at the levels of what
// it makes; a flow's, the pump's power v·I·RT, constitutive.js sgFlow carriedPower), and each reaction's
// fixed participants' r·fixedA·RT ('fixed: …', a chemostat's, the constant in its A); dissipation, every
// dissipative channel's r·A·RT and each flow's (r·A + v·I)·RT, its fitted profile's; ties, the ideal
// links' (0 to rounding: their levels equal); out, each terminal's Σ −R_h·μ̄_h (what leaves it, at its
// level). The identity: input = dissipation + ties + out, to rounding (residual, against scale,
// Σ|terms|), at any steady state. What it checks: that each channel's affinity is its scattered ν's (a
// scale on the affinity, or one missing from the scatter, shows), that the balance rows are at rest and
// that the supplies are their rows' completed balances. It is a tautology for how a flow's r·A splits
// between pump and dissipation (flowSplit checks the dissipation's sign, test/flow.test.js its value
// against the closed form), for a light's rate and for which kind a channel is booked under.
export function ledger(model, state, visit) {
  // (a transient's stores take up free energy too, which isn't in this book: energy.js has it. Booked
  // without it, a Stefan tube mid-filling would read a residual of a tenth of its scale and say nothing)
  if (state?.status !== 'steady') return { ok: false, reason: `ledger: the state must be a steady state Newton certified (status 'steady'; this one is ${JSON.stringify(state?.status)}): while a state moves its stores take up free energy too, which dissipation(r) books` };
  const L = model.layout, RT = model.RT, outs = new Map();
  const { input, dissipation, ties, scale: gross, ws, Vhat } = channelBook(model, state, visit), { u, uLo } = state, acc = new Float64Array(2);
  let scale = gross;
  for (const h of L.holds) {
    if (h.neutral) continue;
    const rb = L.readbacks[h.readback];
    if (rb.kind !== 'supply') continue;
    const p = -ws.R[rb.index - L.n] * affine(h.level, u, uLo, Vhat, acc) * RT, name = model.terminals[rb.terminal].name;
    outs.set(name, (outs.get(name) ?? 0) + p);
    scale += Math.abs(p);
  }
  const inTotal = input.reduce((a, x) => a + x.power, 0), outTotal = [...outs.values()].reduce((a, b) => a + b, 0);
  return {
    ok: true, input, dissipation, ties,
    out: [...outs].map(([terminal, power]) => ({ terminal, power })),
    residual: inTotal - dissipation - ties - outTotal, scale,
  };
}

// The channels' side of that book, at any state, steady or moving: what each dissipates, the work a driven
// one or a fixed participant brings in, the ties (the kit's dissipation(r) reads a transient's here; what
// its stores take up and what leaves it are energy.js's).
export function channelBook(model, state, visit) {
  const L = model.layout, RT = model.RT, Vhat = state.driveSample ?? model.driveSample(state.controls ?? {});
  const { u, uLo } = state, ws = evaluate(model, u, uLo, Vhat, workspace(model)), acc = new Float64Array(2);
  const input = new Map();
  let dissipation = 0, ties = 0, scale = 0;
  const x = new Float64Array(L.channels.reduce((m, c) => Math.max(m, c.inputs?.length ?? 0), 1));
  for (const c of L.channels) {
    if (c.carries !== 'species') continue;
    const r = (c.slot >= 0 ? u[c.slot] + uLo[c.slot] : ws.rate[c.index]) * c.scale, A = affine(c.A, u, uLo, Vhat, acc), p = r * A * RT;
    scale += Math.abs(p);
    let dissipated = 0, power = 0, key = null, tie = 0;
    if (c.secondLaw === 'driven') {
      // (a flow's r·A splits exactly: the pump's v·I in, r·A + v·I dissipated; a light's all input)
      power = -p;
      if (c.work.by === 'flow' && c.law?.carriedPower) {
        c.inputs.forEach((q, k) => { x[k] = affine(q, u, uLo, Vhat, acc); });
        power = c.law.carriedPower(c.params, x) * c.scale * RT;
        dissipated = p + power;
      }
      key = `${c.work.by}: ${c.work.name}`;
    } else if (c.secondLaw === 'tie') tie = p;
    else {
      dissipated = p;
      // (a reaction's fixed participants, a chemostat: their share of its affinity, r·fixedA·RT, comes
      // in from outside the device, at no level of its own, so the telescoping sum doesn't see it)
      if (c.fixed) {
        key = `fixed: ${c.fixed.name}`;
        power = r * c.fixed.a * RT;
        scale += Math.abs(power);
      }
    }
    dissipation += dissipated;
    ties += tie;
    if (key !== null) input.set(key, (input.get(key) ?? 0) + power);
    if (visit) visit(c, { dissipated, input: key === null ? null : { work: key, power }, tie });
  }
  return { input: [...input].map(([work, power]) => ({ work, power })), dissipation, ties, scale, ws, Vhat };
}

// One input as a dual over the given slots: its value, then its weight on each.
function dualInput(x, lanes, u, uLo, Vhat, acc) {
  const out = new Float64Array(lanes.length + 1);
  out[0] = affine(x, u, uLo, Vhat, acc);
  x.form.slots.forEach((s, k) => { const j = lanes.indexOf(s); if (j >= 0) out[j + 1] += x.form.weights[k]; });
  return out;
}
function lawDual(law, params, X, m) {
  const t = Array.from({ length: Math.max(1, law.scratch) }, () => new Float64Array(m + 1)), D = new Float64Array(m + 1);
  law.dual(params, X, D, t);
  return D;
}

export function storeSymmetry(model, { samples = 16, seed = 9, span = 8 } = {}) {
  const L = model.layout, rand = random(seed), acc = new Float64Array(2), out = [];
  // each piece: its lanes (the solved levels of its rows) and its outputs' weights on its value
  const pieces = [];
  for (const c of L.channels) {
    if (c.secondLaw !== 'store' || c.isotherm) continue;
    pieces.push({ what: c, lanes: Array.from(c.rows), weights: Array.from(c.nu), inputs: c.inputs, law: c.law, params: c.params });
  }
  for (const st of L.stores) {
    if (st.of !== 'species' || st.isotherm || st.statistic || !(st.row >= 0 && st.row < L.n) || !(st.gauss >= 0 && st.gauss < L.n) || st.charge === 0) continue;
    pieces.push({ what: st, lanes: [st.row, st.gauss], weights: [1, -st.charge], inputs: st.inputs, law: st.law, params: st.params });
  }
  out.push(...isothermSymmetry(model, rand, span, samples), ...statisticsSymmetry(model, rand, span, samples));
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    for (const p of pieces) {
      const m = p.lanes.length;
      const D = lawDual(p.law, p.params, p.inputs.map((x) => dualInput(x, p.lanes, u, uLo, Vhat, acc)), m);
      // J_ab = w_a·∂value/∂lane_b
      let size = 0;
      for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) size = Math.max(size, Math.abs(p.weights[a] * D[b + 1]));
      for (let a = 0; a < m; a++) for (let b = a + 1; b < m; b++) {
        const ab = p.weights[a] * D[b + 1], ba = p.weights[b] * D[a + 1];
        if (!(Math.abs(ab - ba) <= 1e-12 * size + Number.MIN_VALUE)) {
          out.push({ check: 'store: its Jacobian is symmetric', record: p.what.record, piece: p.what.id, rows: [L.keys[p.lanes[a]], L.keys[p.lanes[b]]], ab, ba });
        }
      }
    }
  }
  return out;
}

// A statistics model's stores at a node (statistics.js; their amounts n_a = vol·c_a(ζ) on the
// members' balance rows, −z_a·n_a in the node's Gauss row) are symmetric jointly, as the Hessian of
// the model's pressure, not store by store (each reads the others' ζ); and their capacitance in
// the members' levels, vol·K, positive definite (the statistics convex), by its Cholesky factor.
// Each sample: a random state, every member's dual over the lanes (the members' levels, the box's
// φ̂ where solved).
function statisticsSymmetry(model, rand, span, samples) {
  const L = model.layout, acc = new Float64Array(2), out = [], groups = new Map();
  for (const st of L.stores) if (st.statistic && st.row >= 0 && st.row < L.n) { if (!groups.has(st.statistic)) groups.set(st.statistic, []); groups.get(st.statistic).push(st); }
  for (let k = 0; k < samples; k++) {
    const { u, uLo, Vhat } = randomState(model, rand, span);
    for (const [id, stores] of groups) {
      const E = stores[0].gauss, lanes = [...stores.map((st) => st.row), ...(E >= 0 && E < L.n ? [E] : [])], m = lanes.length, ns = stores.length;
      const J = Array.from({ length: m }, () => new Float64Array(m));
      for (const st of stores) {
        const D = lawDual(st.law, st.params, st.inputs.map((x) => dualInput(x, lanes, u, uLo, Vhat, acc)), m);
        const rows = [[lanes.indexOf(st.row), 1], ...(m > ns ? [[ns, -st.charge]] : [])];
        for (const [a, w] of rows) for (let b = 0; b < m; b++) J[a][b] += w * D[b + 1];
      }
      if (!J.every((row) => row.every(Number.isFinite))) continue; // (a state past a model's fold: no composition there)
      let size = 0;
      for (let a = 0; a < m; a++) for (let b = 0; b < m; b++) size = Math.max(size, Math.abs(J[a][b]));
      for (let a = 0; a < m; a++) for (let b = a + 1; b < m; b++) {
        if (!(Math.abs(J[a][b] - J[b][a]) <= 1e-12 * size + Number.MIN_VALUE)) out.push({ check: 'store: a statistics model\'s stores are jointly symmetric', record: stores[0].record, piece: id, rows: [L.keys[lanes[a]], L.keys[lanes[b]]], ab: J[a][b], ba: J[b][a] });
      }
      // Cholesky of the members' block
      const C = Array.from({ length: ns }, (_, a) => Float64Array.from({ length: ns }, (_, b) => J[a][b]));
      for (let j = 0; j < ns; j++) {
        let d = C[j][j];
        for (let q = 0; q < j; q++) d -= C[j][q] * C[j][q];
        if (!(d > 1e-14 * Math.abs(J[j][j]))) { out.push({ check: 'store: a statistics model\'s capacitance is positive definite (convex)', record: stores[0].record, piece: id, pivot: d }); break; }
        C[j][j] = Math.sqrt(d);
        for (let i = j + 1; i < ns; i++) { let v = C[i][j]; for (let q = 0; q < j; q++) v -= C[i][q] * C[j][q]; C[i][j] = v / C[j][j]; }
      }
    }
  }
  return out;
}

// An isotherm (a diffuse layer: its excesses on its edge's balance rows, its charge displacement
// from its plane to its edge, src/diffuse.js) is symmetric jointly, as the Hessian of its grand
// potential (Gibbs adsorption), not piece by piece; and only where its bulk is neutral, along
// neutral changes of composition (its charge's linear term, zero there, keeps it finite off them).
// Each sample: a random state with the edge's φ̂ moved to make its composition neutral, the joint
// Jacobian of every piece's output on the rows (a store's amount on its balance row and −z·amount
// in its Gauss row, a channel's −ν·r, as assembled) over the lanes (the members' levels, the
// plane's φ̂), and aᵀJb against bᵀJa for directions a, b with Σ z c δη = 0 and the edge's φ̂ held.
function isothermSymmetry(model, rand, span, samples) {
  const L = model.layout, acc = new Float64Array(2), out = [], groups = new Map();
  for (const st of L.stores) if (st.isotherm) { if (!groups.has(st.isotherm)) groups.set(st.isotherm, { stores: [], channel: null }); groups.get(st.isotherm).stores.push(st); }
  for (const c of L.channels) if (c.isotherm && groups.has(c.isotherm)) groups.get(c.isotherm).channel = c;
  for (const [id, { stores, channel }] of groups) {
    if (!channel) continue;
    const E = stores[0].gauss, P = channel.rows[0] === E ? channel.rows[1] : channel.rows[0];
    const z = stores.map((st) => st.charge), lanes = [...stores.map((st) => st.row), P, E], m = lanes.length;
    for (let k = 0; k < samples; k++) {
      const { u, uLo, Vhat } = randomState(model, rand, span);
      // the edge's φ̂ that makes its bulk composition neutral: Σ z c(φ̂_E) decreases in φ̂_E
      const charge = (phi) => { u[E] = phi; uLo[E] = 0; return stores.reduce((q, st, j) => q + z[j] * st.params[4 + j] * Math.exp(affine(st.inputs[0], u, uLo, Vhat, acc)), 0); };
      let lo = -200, hi = 200;
      for (let it = 0; it < 200; it++) { const mid = 0.5 * (lo + hi); if (charge(mid) > 0) lo = mid; else hi = mid; }
      u[E] = 0.5 * (lo + hi);
      const J = Array.from({ length: m }, () => new Float64Array(m));
      const add = (rowsW, D) => rowsW.forEach(([row, w]) => { const a = lanes.indexOf(row); if (a >= 0) for (let b = 0; b < m; b++) J[a][b] += w * D[b + 1]; });
      for (const st of stores) add([[st.row, 1], [st.gauss, -st.charge]], lawDual(st.law, st.params, st.inputs.map((x) => dualInput(x, lanes, u, uLo, Vhat, acc)), m));
      add(Array.from(channel.rows, (r, q) => [r, -channel.nu[q]]), lawDual(channel.law, channel.params, channel.inputs.map((x) => dualInput(x, lanes, u, uLo, Vhat, acc)), m));
      // directions: neutral in the members' levels (c_j δη_j weighted by z_j sums to 0), the plane free, the edge held
      const c = stores.map((st, j) => st.params[4 + j] * Math.exp(affine(st.inputs[0], u, uLo, Vhat, acc)));
      const dir = () => {
        const v = new Float64Array(m);
        for (let j = 0; j < stores.length; j++) v[j] = 2 * rand() - 1;
        v[stores.length] = 2 * rand() - 1;
        const w = v.slice(0, stores.length).reduce((q, x, j) => q + z[j] * c[j] * x, 0), zz = z.reduce((q, x, j) => q + x * x * c[j], 0);
        for (let j = 0; j < stores.length; j++) v[j] -= (w * z[j]) / zz;
        return v;
      };
      const a = dir(), b = dir(), form = (x, y) => { let t = 0; for (let p = 0; p < m; p++) for (let q = 0; q < m; q++) t += x[p] * J[p][q] * y[q]; return t; };
      let size = 0;
      for (let p = 0; p < m; p++) for (let q = 0; q < m; q++) size = Math.max(size, Math.abs(J[p][q]));
      const ab = form(a, b), ba = form(b, a);
      if (!(Math.abs(ab - ba) <= 1e-9 * size * m + Number.MIN_VALUE)) out.push({ check: 'store: an isotherm\'s Jacobian is symmetric (Gibbs), on neutral directions', record: channel.record, piece: id, ab, ba });
    }
  }
  return out;
}

export function modulating(model, { samples = 16, seed = 9, span = 8 } = {}) {
  const L = model.layout, rand = random(seed), acc = new Float64Array(2), out = [];
  for (const c of L.channels) {
    if (c.secondLaw !== 'modulating') continue;
    const s = c.rows[0], nu = c.nu[0], [lo, hi] = c.bounds;
    if (s === undefined) continue; // (a gate on a held level holds nothing)
    for (let k = 0; k < samples; k++) {
      const { u, uLo, Vhat } = randomState(model, rand, span);
      const at = (v) => {
        u[s] = v; uLo[s] = 0;
        return nu * lawDual(c.law, c.params, c.inputs.map((x) => dualInput(x, [s], u, uLo, Vhat, acc)), 1)[0];
      };
      const rLo = at(lo), rHi = at(hi);
      if (!(rLo >= 0)) out.push({ check: 'modulating: it holds its lower bound', record: c.record, channel: c.id, level: lo, rate: rLo });
      if (!(rHi <= 0)) out.push({ check: 'modulating: it holds its upper bound', record: c.record, channel: c.id, level: hi, rate: rHi });
      u[s] = lo + (hi - lo) * rand(); uLo[s] = 0;
      const D = lawDual(c.law, c.params, c.inputs.map((x) => dualInput(x, [s], u, uLo, Vhat, acc)), 1);
      if (!(nu * D[1] <= 0)) out.push({ check: 'modulating: a nonnegative conductance', record: c.record, channel: c.id, level: u[s], slope: nu * D[1] });
    }
  }
  return out;
}

export function exempt(model) {
  return model.layout.channels.filter((c) => c.secondLaw === 'driven').map((c) => ({ record: c.record, channel: c.id, work: c.work }));
}
