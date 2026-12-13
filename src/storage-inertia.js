// The storage form's inertia: stability's 'stable' shortcut checks the convexity it rests on. And
// the dissipation form's, on the same states, for stability's certificate at any drive.
//
// storageInertia(model, ws, cache, laws = [], { pin = [] }) → { ok, negative, zero, nonpositive, size, work, reason? }
// (pin: kinds of unknown held at 0, ['compression'] to ask whether a negative is a liquid's ε's)
// dissipationForms(model, ws, cache, laws) → prepared forms (J, M expanded once), then
// dissipationInertia(forms, shift = 0, margin = 0, split = true) → { ok, nonpositive, negative?,
// zero?, size, work, reason? } for H − shift·Q − margin·I:
// H the symmetric part of δx·(J δx) over the storing rows (each paired with its own slot, as Q is),
// I in the Ruiz-scaled variables (entries at most 1). The dissipation form also keeps a mixture's
// closures' hidden constraints (hiddenRows, below), which pin its velocities; forms.unpinned names the
// closures that couldn't be (a store a contact holds). laws (steady.js lawsOf) add the constraint
// rows wᵀM δx = 0, a dense border carried through the elimination and diagonalised with the last
// block (a conserved direction spans the device: its zero meets its law there); without them a
// closed device's form has a zero per law. A slot that only a storing row's rate reads is a
// variable (its direction is then a zero unless something dissipates on it: never dropped).
//
// At detailed balance stability decides 'stable' without a complete mode count: the continuity
// Jacobian is a sum of g·ννᵀ in the levels, so every finite rate is real and ≤ 0, provided the
// stored amounts' free energy is convex on the states the algebraic rows allow (the store kind).
// A feature's own guard (the diffuse layer's mesh condition) isn't enough alone: with it bypassed on
// CaCl₂ the shortcut would say 'stable' while the held-voltage Y(s) has a pole at s ≈ +8e8 s⁻¹. This
// checks it on the device as a whole.
//
// The form is the second variation of the free energy over RT, δη·δn: Q(x) = Σ x_r (M x)_r over
// the rows that store (a species balance, whose slot is its level η = μ̄/RT; a terminal's, whose
// slot is V̂ and whose storage is its charge over F, its row paired unfolded where a conductor's
// balance rows are folded into it), symmetrised (the store kind's own check, the
// probes' byKind, is that it's symmetric where it's defined), on the null space of the algebraic
// rows' Jacobian A (Gauss, neutrality, a face's algebraic rows). The unknowns are every slot that
// Q or A reads (a gate's state is neither: its rows relax on their own at detailed balance).
// The KKT form K = [[Q, Aᵀ], [A, 0]], A with m rows of rank r, has In(K) = In(Q on null A) +
// (r, r, m − r) (Sylvester's law, in a basis of null A and a complement A maps one to one). So
// nonpositive = n₋(K) + n₀(K) − m counts the form's directions that aren't positive whatever r is:
// one factorization decides a definite form (the dissipation form's test), and nothing about how
// nearly A's rows depend on each other can move that count. Splitting it needs r: the same form
// with Q a positive diagonal has n₋(K₀) = r, so negative = n₋(K) − n₋(K₀) and zero = n₀(K) − n₀(K₀),
// given only when K₀ calls each of its pivots an exact zero (within ROUND) or resolves it beyond
// MARGIN (a nearly dependent pair of rows gives K₀ a pivot near −σ², which K and K₀ needn't classify
// alike: the thin cell's 7e-7 in the scaled variables made the difference "1 negative, −1 zero" on a
// definite form). The storage form, which needs the split (a zero is allowed, a negative isn't),
// refuses without it. negative counts the directions in which the free energy curves down: the
// shortcut stands only when it is 0. A zero of Q there (a strictly neutral node's local gauge,
// δη_i = z_i with δφ = 1, stores nothing) is allowed: semidefinite is enough, its rates are then 0 or
// infinite, and 'stable' still needs every verified rate decaying.
//
// Both inertias come from a block LDLᵀ in the operator's node blocks (the pivot blocks' inertias
// add up to K's: Haynsworth), each unknown and each of A's rows in its own block (the operator is
// block tridiagonal, so K is), after a symmetric Ruiz scaling (inertia is a congruence invariant;
// carriers 12 decades apart get like weights). Each pivot block is diagonalised (Jacobi): an
// eigenvalue within ZERO of the terms it was formed from is a zero (the dissipation form's
// decisions, which subtract a margin first; ROUND for the storage form, which has none and whose
// curvatures between ROUND and MARGIN are refused as unresolved, and for K₀), kept out of the inverse, and
// allowed only if its vector doesn't reach the next block (a decoupled null direction). One that
// does, and ok is false with the reason: nothing is decided here. Unknowns outside the node blocks (a
// sealed liquid's compression ε, whose row is its last box's closure, and that box's free species)
// and their rows are a dense border, scaled with the blocks (one Ruiz scaling) and carried as the
// laws' columns are. There the laws matter: on the algebraic rows alone ε is free, and with the levels
// the full potentials (η_i ∋ v̄_i·λ̂) the pairing per box is the ideal Hessian less δε·Σ_k δn_k,
// indefinite (compress the solvent, add salt); a nonzero mode keeps every conserved amount, which
// pins ε, so storageInertia takes the laws given (stability gives them where there is a border)
// and the form is then convex: measured against dense eigenvalues, test/stability-dissipation. work is
// Σ m³ over the pivot blocks of the factorizations made (split: false skips K₀ where it isn't needed).
// The block LDLᵀ is unpivoted: each count is exact for the computed pivots, and their signs are
// right while no pivot block is near singular; that it holds here is measured (dense eigenvalues,
// test/stability-dissipation.test.js), not proved.
import { compileOperator } from './operator.js';

const ZERO = 1e-10, ROUND = 1e-12, REACH = 1e-8, SWEEPS = 4;
export const MARGIN = 1e-8;
const STORES = new Set(['balance', 'terminal']), CONSTRAINTS = new Set(['gauss', 'neutrality', 'algebraic']);

// pin: kinds of unknown held at 0 (['compression']: the form on δε = 0, to say whether a negative
// direction is a liquid's compression's, which the model gives no energy), or slots (a driven
// terminal's V̂: the device with that terminal held, stability-nyquist.js)
export function storageInertia(model, ws, cache = {}, laws = [], { pin = [] } = {}) {
  const forms = prepareForms(model, ws, cache, 'storage', laws, pin);
  return forms.reason ? forms : inertia(forms, 'storage', 0);
}

// The dissipation form's inertia, H − shift·Q on the same null space (H the symmetric part of the
// pairing δx·(J δx) over the storing rows, Q the storage form): with Q convex (storageInertia: no
// negative direction) and H − τQ positive definite there, every finite rate of −J v = λ M v has
// Re λ ≤ −τ (stability.js, the dissipation certificate). prepared: dissipationForms' result, so a
// search over the shift expands J and M once.
// laws: stability's conserved amounts (steady.js lawsOf), each a constraint row wᵀM δx = 0 that its
// deflated pencil keeps (a finite nonzero mode satisfies it anyway: wᵀJ = 0), carried as a border.
export function dissipationForms(model, ws, cache = {}, laws = [], { pin = [] } = {}) {
  return prepareForms(model, ws, cache, 'dissipation', laws, pin);
}
export function dissipationInertia(forms, shift = 0, margin = 0, split = true) {
  return forms.reason ? forms : inertia(forms, 'dissipation', shift, margin, split);
}

function prepareForms(model, ws, cache, kind, laws = [], pin = []) {
  const L = model.layout, n = L.n;
  const refuse = (reason) => ({ ok: false, reason });
  // (the border: unknowns in no node block, a sealed liquid's compression ε, whose row is its last
  // box's closure; each read across the device, carried as a dense column beside the laws')
  const nI = n - L.border;
  cache.inertiaPlan ??= compileOperator({ sizes: L.sizes, border: L.border, J: L.stencils.J, M: L.stencils.M });
  const plan = cache.inertiaPlan;
  const expanded = (a, b) => { const E = plan.bind({ J: ws.coefJ, M: ws.coefM, a, b }).expand(); return { ...E.A, Bb: E.B.re, Cb: E.C.re, Db: E.D.re, h: E.h, order: E.order }; };
  const J = expanded(1, 0), M = expanded(0, 1);
  if (J.h !== L.border || J.order.some((v, k) => v !== k)) return refuse('the operator\'s border isn\'t the layout\'s, which this check doesn\'t cover');
  const { sizes, offA, offB, offC, offX } = J, nb = J.n;
  const blockOf = new Int32Array(n).fill(-1);
  for (let b = 0; b < nb; b++) blockOf.fill(b, offX[b], offX[b] + sizes[b]);
  const at = (X, r, s) => {
    if (r >= nI) return s >= nI ? X.Db[(r - nI) * L.border + s - nI] : X.Cb[(r - nI) * nI + s];
    if (s >= nI) return X.Bb[(s - nI) * nI + r];
    const i = blockOf[r], j = blockOf[s];
    if (Math.abs(i - j) > 1) return 0;
    const values = j === i ? X.B : j < i ? X.A : X.C, off = (j === i ? offB : j < i ? offA : offC)[i];
    return values[off + (r - offX[i]) * sizes[j] + (s - offX[j])];
  };
  const store = (r) => STORES.has(L.rowKind[r]), constraint = (r) => CONSTRAINTS.has(L.rowKind[r]);
  // the slots a row's entries may sit in: its block's neighbours and the border (a border row: all)
  const near = (r) => { if (r >= nI) return [0, n]; const top = Math.min(blockOf[r] + 1, nb - 1); return [offX[Math.max(blockOf[r] - 1, 0)], offX[top] + sizes[top]]; };
  const scan = (r, visit) => { const [lo, hi] = near(r); for (let s = lo; s < hi; s++) visit(s); if (hi <= nI) for (let s = nI; s < n; s++) visit(s); };
  // A conductor behind a current-driven terminal has its carrier's balance rows folded into the
  // terminal's row (layout.js terminalRows: Σ w·row added, exact at a solution). Paired with V̂ as it
  // is, the row's storage is the face node's, which nothing stores against V̂: the pairing is then
  // neither symmetric nor convex (a Fe³⁺/Fe²⁺ cell at a held current). Any
  // combination of a mode's rows is zero too, so pair the row unfolded: less w·row of each folded row
  // that stores (the rest store nothing, and their rates telescope in the sum). Each must read only
  // slots beside the terminal's block, as the form's entries are.
  const unfold = new Map();
  for (let t = 0; t < (L.terminalFold?.length ?? 0); t++) {
    const ts = L.terminalSlot[t], list = [];
    if (ts < 0) continue;
    if (ts >= nI && L.terminalFold[t].length) return refuse(`the terminal ${L.keys[ts]}'s voltage is outside the node blocks and its row is folded, which this check doesn't cover`);
    for (const [k, w] of L.terminalFold[t]) {
      const [lo, hi] = near(k);
      let stores = false;
      for (let s = lo; s < hi && !stores; s++) stores = at(M, k, s) !== 0;
      if (!stores) continue;
      for (let s = lo; s < hi; s++) if ((at(M, k, s) !== 0 || at(J, k, s) !== 0) && (blockOf[s] < 0 || Math.abs(blockOf[s] - blockOf[ts]) > 1)) return refuse(`the terminal ${L.keys[ts]}'s folded row ${L.keys[k]} reads past the blocks beside the terminal's, which this check doesn't cover`);
      list.push([k, w]);
    }
    if (list.length) unfold.set(ts, list);
  }
  // a storing row's entries, unfolded
  const row = (X, r, s) => {
    let v = at(X, r, s);
    const list = unfold.get(r);
    if (list) for (const [k, w] of list) v -= w * at(X, k, s);
    return v;
  };
  // the unknowns the form reads: every storing slot, and any slot a stored amount (or, for the
  // dissipation form, a storing row's rate) or an algebraic row reads. (A slot that only an algebraic
  // row reads, a face's flux there, is free in it: the null space only grows, so a negative direction
  // can't hide; in the dissipation form such a slot is a zero, which withholds the certificate.)
  const reads = new Uint8Array(n);
  for (let r = 0; r < n; r++) {
    if (store(r)) reads[r] = 1;
    else if (!constraint(r)) continue;
    scan(r, (s) => {
      if (store(r) ? row(M, r, s) !== 0 || (kind === 'dissipation' && row(J, r, s) !== 0) : at(J, r, s) !== 0) reads[s] = 1;
    });
  }
  // each law's row over the slots (its amounts' slopes, as the pencil's law rows): a variable each
  const lawRows = laws.map((law) => {
    const row = new Map();
    for (const { store, weight } of law.terms) {
      for (let k = 0; k < store.inputs.length; k++) {
        const f = store.inputs[k].form, c = weight * ws.slopes[store.offset + k];
        for (let j = 0; j < f.slots.length; j++) {
          const slot = f.slots[j];
          if (slot >= n) continue; // (a drive's sample: no unknown)
          row.set(slot, (row.get(slot) ?? 0) + c * f.weights[j]);
          reads[slot] = 1;
        }
      }
    }
    return row;
  });
  // the closures' hidden constraints (the dissipation form's): see hiddenRows
  const hidden = kind === 'dissipation' ? hiddenRows(L, J, M, at, scan, blockOf, nI) : { rows: [], deltas: 0 };
  if (hidden.reason) return refuse(hidden.reason);
  for (let s = 0; s < n; s++) if (pin.includes(L.kind[s]) || pin.includes(s)) reads[s] = 0;
  // K's indices: per block, its variables then its constraints
  const index = [], border = [];
  for (let b = 0; b < nb; b++) {
    const list = [];
    for (let s = offX[b]; s < offX[b] + sizes[b]; s++) if (reads[s]) list.push({ slot: s, con: false });
    for (let r = offX[b]; r < offX[b] + sizes[b]; r++) if (constraint(r)) list.push({ slot: r, con: true });
    index.push(list);
  }
  for (let s = nI; s < n; s++) if (reads[s]) border.push({ slot: s, con: false });
  for (let r = nI; r < n; r++) if (constraint(r)) border.push({ slot: r, con: true });
  // A's rows touching no variable constrain nothing here (a neutral hold's own row)
  const touches = (e) => { let any = false; scan(e.slot, (s) => { if (!any && reads[s] && at(J, e.slot, s) !== 0) any = true; }); return any; };
  for (const list of [...index, border]) for (let k = list.length - 1; k >= 0; k--) if (list[k].con && !touches(list[k])) list.splice(k, 1);
  // (each δ a border variable; each hidden row in its stores' block, or the border's beside a border store)
  for (let d = 0; d < hidden.deltas; d++) border.push({ slot: -1, con: false, delta: d });
  for (const h of hidden.rows) (h.block >= 0 ? index[h.block] : border).push({ slot: -1, con: true, hidden: h });
  // a gate's state, when a storing row's rate reads it, is a variable with no diagonal of its own
  // (its row isn't a storing row): the form can't be definite there, whatever the device does
  const gates = kind === 'dissipation' ? index.reduce((t, I) => t + I.filter((e) => !e.con && L.rowKind[e.slot] === 'state').length, 0) : 0;
  return { J, M, at, row, store, index, nb, lawRows, gates, border, hidden: hidden.rows.length, unpinned: hidden.unpinned ?? [], unfold };
}

// The Hermitian part of e^{−iθ}(D + iωQ) on the same states, D the unsymmetrised pairing of J:
// cos θ·H + sin θ·(ωQ − iS), S the skew part of D. As a real symmetric form on (Re v, Im v), each
// unknown and constraint twice; at θ = 0 it is H itself, once. → { ok, reason? } where it is
// positive definite by margin, with norm2(r): the squared dual norm sup |r·v|²/form(v), from above,
// of a real functional r(slot, part), the form taken less the margin.
export function accretiveForm(forms, { theta = 0, omega = 0, margin = MARGIN } = {}) {
  if (forms.reason) return forms;
  const twice = theta !== 0, parts = twice ? [0, 1] : [0], double = (list) => parts.flatMap((part) => list.map((e) => ({ ...e, part })));
  const turned = { ...forms, index: forms.index.map(double), border: double(forms.border), lawRows: parts.flatMap((part) => forms.lawRows.map((on) => ({ get: (slot, p) => (p === part ? on.get(slot) : 0) }))),
    ...(twice && { turn: { c: Math.cos(theta), s: Math.sin(theta), omega } }) };
  const factor = {}, r = inertia(turned, 'dissipation', 0, margin, false, factor);
  if (!r.ok || r.nonpositive) return { ok: false, reason: r.reason, nonpositive: r.nonpositive, work: r.work };
  return { ok: true, work: r.work, norm2: (f) => dual(factor, (e) => (e.con || e.delta !== undefined ? 0 : f(e.slot, e.part))) };
}

// fᵀK⁻¹f from the factors, zᵀD⁻¹z of the forward elimination, plus the rounding its terms could hide
// (the constraints' pivots are negative, so the terms cancel)
function dual({ index, border, scale, outer, blocks, last }, f) {
  let sum = 0, gross = 0, prev = null;
  const width = last.m + last.nl, rb = new Float64Array(last.nl), tail = new Float64Array(width);
  border.forEach((e, l) => { rb[l] = f(e) * outer[l]; });
  const add = (z, X, m) => {
    for (let i = 0; i < m; i++) if (z[i] !== 0) for (let j = 0; j < m; j++) { const v = z[i] * X[i * m + j] * z[j]; sum += v; gross += Math.abs(v); }
  };
  for (let b = 0; b < index.length; b++) {
    const I = index[b], m = I.length;
    if (!m) { prev = null; continue; }
    const z = Float64Array.from(I, (e, i) => f(e) * scale[b][i]);
    if (prev) {
      const { m: p, XU } = prev.f;
      for (let i = 0; i < p; i++) if (prev.z[i] !== 0) for (let j = 0; j < m; j++) z[j] -= XU[i * m + j] * prev.z[i];
    }
    if (b === last.b) { tail.set(z); break; }
    const F = blocks[b];
    add(z, F.inverse, m);
    if (last.nl) for (let i = 0; i < m; i++) if (z[i] !== 0) for (let l = 0; l < last.nl; l++) rb[l] -= F.XG[i * last.nl + l] * z[i];
    prev = { z, f: F };
  }
  tail.set(rb, last.m);
  add(tail, last.inverse, width);
  return Math.max(sum, 0) + 1e-12 * gross;
}

// (factor, given: filled with the scaled form's factors, for dual)
function inertia({ J, M, at, row, store, index, nb, lawRows = [], border = [], turn = null }, kind, shift, margin = 0, split = true, factor = null) {
  const refuse = (reason) => ({ ok: false, reason });
  // the pairing of a storing row (unfolded) with its own slot: δx_r·(X δx)_r, symmetrised
  const pair = (X, p, q) => ((store(p.slot) ? row(X, p.slot, q.slot) : 0) + (store(q.slot) ? row(X, q.slot, p.slot) : 0)) / 2;
  // (turned, accretiveForm: the symmetric part on like parts of (Re v, Im v), ± the skew part across them)
  const skew = (p, q) => ((store(p.slot) ? row(J, p.slot, q.slot) : 0) - (store(q.slot) ? row(J, q.slot, p.slot) : 0)) / 2;
  const turned = (p, q) => (p.part === q.part ? turn.c * pair(J, p, q) + turn.s * turn.omega * pair(M, p, q) : (p.part ? -turn.s : turn.s) * skew(p, q));
  // (a hidden row's entry on a variable: its coefficient, −1 on its δ; δ is read by nothing else)
  const onHidden = (h, q) => (q.delta !== undefined ? (q.delta === h.delta ? -1 : 0) : h.coef.get(q.slot) ?? 0);
  const entry = (p, q, reference) => {
    if (p.con && q.con) return 0;
    if (turn) {
      if (p.con || q.con) { if (p.part !== q.part) return 0; } else if (p.delta === undefined && q.delta === undefined && !reference) return turned(p, q);
    }
    if (p.hidden) return onHidden(p.hidden, q);
    if (q.hidden) return onHidden(q.hidden, p);
    if (p.delta !== undefined || q.delta !== undefined) return reference && p === q ? 1 : 0;
    if (p.con) return at(J, p.slot, q.slot);
    if (q.con) return at(J, q.slot, p.slot);
    if (reference) return p.slot === q.slot ? 1 : 0;
    if (kind === 'storage') return pair(M, p, q);
    return shift ? pair(J, p, q) - shift * pair(M, p, q) : pair(J, p, q);
  };
  const blocks = (reference) => {
    const diag = [], upper = [];
    for (let b = 0; b < nb; b++) {
      const I = index[b], m = I.length;
      diag.push(Float64Array.from({ length: m * m }, (_, k) => entry(I[Math.floor(k / m)], I[k % m], reference)));
      const N = b + 1 < nb ? index[b + 1] : [], w = N.length;
      upper.push(Float64Array.from({ length: m * w }, (_, k) => entry(I[Math.floor(k / w)], N[k % w], reference)));
    }
    return { diag, upper };
  };
  // the device's form first; the reference's diagonal is 1 in the scaled variables, so scale it first.
  // The border's unknowns and rows (a sealed liquid's compression ε, its last box's closure and free
  // species) are scaled with the node blocks, one symmetric Ruiz scaling over both: scaled apart, ε's
  // column read its closure rows (vol/v̄) and its pressure relations (vol) 1e4 apart, and K₀ a pivot of
  // −2e-8 of its block's scale, refused as nearly dependent rows the dense form shows aren't (their
  // least singular value 0.13 of the largest)
  const nbd = border.length;
  const K = blocks(false), raw = (reference) => ({
    G: index.map((I) => Float64Array.from({ length: I.length * nbd }, (_, k) => entry(I[Math.floor(k / nbd)], border[k % nbd], reference))),
    B: Float64Array.from({ length: nbd * nbd }, (_, k) => entry(border[Math.floor(k / nbd)], border[k % nbd], reference)),
  });
  const R = raw(false), { scale, outer } = ruiz(K, index, R, nbd), K0 = split || kind === 'storage' ? blocks(true) : null;
  if (K0) applyScale(K0, index, scale, true);
  // (margin: less margin·I in the scaled variables, whose entries are at most 1: a form that stays
  // definite under it was definite by more than the factorization's rounding)
  if (margin) index.forEach((I, b) => I.forEach((e, i) => { if (!e.con) K.diag[b][i * I.length + i] -= margin; }));
  // the border's columns, G (K's) and G0 (K₀'s), with their own block B and B0: the border's unknowns
  // and rows first, then the laws, each law's column in the scaled variables and scaled to a unit
  // maximum (a congruence: the inertia is the same)
  const nl = nbd + lawRows.length, R0 = raw(true);
  const G = index.map((I) => new Float64Array(I.length * nl)), G0 = index.map((I) => new Float64Array(I.length * nl));
  const B = new Float64Array(nl * nl), B0 = new Float64Array(nl * nl);
  index.forEach((I, b) => I.forEach((e, i) => {
    for (let l = 0; l < nbd; l++) {
      G[b][i * nl + l] = R.G[b][i * nbd + l];
      G0[b][i * nl + l] = R0.G[b][i * nbd + l] * scale[b][i] * outer[l];
    }
  }));
  for (let l = 0; l < nbd; l++) for (let q = 0; q < nbd; q++) {
    B[l * nl + q] = R.B[l * nbd + q];
    B0[l * nl + q] = l === q && !border[l].con ? 1 : R0.B[l * nbd + q] * outer[l] * outer[q];
  }
  if (margin) border.forEach((e, l) => { if (!e.con) B[l * nl + l] -= margin; });
  for (let j = 0; j < lawRows.length; j++) {
    const l = nbd + j, law = lawRows[j], on = (e) => (e.con ? 0 : law.get(e.slot, e.part) ?? 0);
    let big = 0;
    index.forEach((I, b) => I.forEach((e, i) => { const v = on(e) * scale[b][i]; G[b][i * nl + l] = G0[b][i * nl + l] = v; big = Math.max(big, Math.abs(v)); }));
    border.forEach((e, q) => { const v = on(e) * outer[q]; B[q * nl + l] = B[l * nl + q] = B0[q * nl + l] = B0[l * nl + q] = v; big = Math.max(big, Math.abs(v)); });
    if (big > 0) {
      for (const X of [G, G0]) for (const g of X) for (let i = l; i < g.length; i += nl) g[i] /= big;
      for (let q = 0; q < nl; q++) for (const X of [B, B0]) { X[q * nl + l] /= big; if (q !== l) X[l * nl + q] /= big; }
    }
  }
  // In(K) = In(form on the null space) + (r, r, m − r), r the constraints' rank and m their count
  // (with A of full row rank: Sylvester's law in a basis of null A and a complement A maps one to
  // one; a dependent row adds a zero to K and one to m alike). So the form's directions that aren't
  // positive number n₋(K) + n₀(K) − m whatever r is: that count, from K alone, decides the
  // dissipation form. Splitting it into negatives and zeros needs r, from K₀ (n₋(K₀) = r): only
  // when K₀ resolves every constraint pivot by MARGIN or calls it an exact zero (a nearly
  // dependent pair of rows, the thin cell's 7e-7 in the scaled variables, gives K₀ a pivot near
  // −σ², which the two factorizations needn't classify alike: n₋(K) − n₋(K₀) then miscounts).
  const m = index.reduce((t, I) => t + I.filter((e) => e.con).length, 0) + border.filter((e) => e.con).length + lawRows.length;
  const size = index.reduce((t, l) => t + l.length, 0) + nbd;
  // (the dissipation form's zero within ZERO for a decision: conservative, a margin below it; the
  // bare form, a diagnosis only, resolves signs down to ROUND)
  // The storage form has no margin to subtract (its true zeros, a neutral node's gauge, come out at
  // 1e-16–3e-14 of their block's scale): a zero is one within ROUND, and a curvature between ROUND
  // and MARGIN of its scale is unresolved, not a zero (a curvature of −1e-11 passed as a zero would be
  // divided by in the bound; the bypassed CaCl₂ layer at 0.4057163 V has one of −1.8e-11, where
  // admissible() already refuses it).
  const a = ldl(K, index, kind, G, nl, kind === 'storage' || !margin ? ROUND : ZERO, B, factor);
  if (factor) Object.assign(factor, { index, border, scale, outer });
  if (a.reason) return refuse(a.reason);
  if (kind === 'storage' && a.gray) return refuse(`the stored amounts' curvature in ${a.gray} direction${a.gray > 1 ? 's' : ''} is within ${MARGIN} of its scale, so its sign (convex or not) isn't resolved`);
  const nonpositive = a.negative + a.zero - m;
  if (nonpositive < 0) return refuse(`the ${kind} form's factorization counted more positive directions than it has variables (${-nonpositive} too many): its signs aren't resolved`);
  if (kind === 'dissipation' && !split) return { ok: true, nonpositive, size, work: a.work };
  const b = ldl(K0, index, kind, G0, nl, ROUND, B0);
  const work = a.work + (b.work ?? 0);
  const negative = a.negative - (b.negative ?? 0), zero = a.zero - (b.zero ?? 0);
  const clean = !b.reason && !b.gray && negative >= 0 && zero >= 0;
  if (kind === 'dissipation') return { ok: true, nonpositive, ...(clean && { negative, zero }), size, work };
  if (b.reason) return refuse(b.reason);
  if (!clean) return refuse(`the constraint rows are nearly dependent here (a pivot of the reference form within ${MARGIN} of its scale), so the count can't tell the form's directions from theirs`);
  return { ok: true, negative, zero, nonpositive, size, work };
}

// The closures' hidden constraints, for the dissipation form. A Maxwell–Stefan mixture's velocity v
// (features.js mixturePlan) is a slot no algebraic row reads: its row is its box's closure,
// Σ w·n + t·ε = const over the box's stores (t the region's compression's weight, where it has one),
// which reads only amounts. So on A's null space v is free, and H, which a storing row's rate makes
// read it (what v carries) but which has no diagonal there, is zero or indefinite in it: at rest the
// dense form's zeros are exactly the segments' velocities (10 of 10 on the claim's sealed cell, its
// H 3e-21 of its scale there), and at 10 mV the same directions read −1 of it. Along a mode the
// closure holds at all times, and its stores' rows are balances: λ·(Σ w·M x + t·ε̂) = 0 with λ·M x =
// −J x on those rows, so Σ (w/t)·(J x)_row = λ·ε̂ =: δ, the region's dilation rate, one border unknown
// per compression (Σ w·(J x)_row = 0 where the closure has no compression), true for every finite mode,
// λ = 0 too (there J x = 0). These rows say the volume each box gains is the dilation's share: they
// fix v by the volume the sources make (in a sealed cell whose exchanged species take no room, v = 0),
// the index-2 constraint a DAE's velocity under incompressibility has. With them the claim's cell's
// (H, Q) rates on the constrained space are its verified modes to six digits at rest
// (test/stability-dissipation.test.js). Each closure is checked to be what this rests on: its row's
// Jacobian is Σ w·(its stores' rows of M) plus its terms (no other store on those rows), to 64ε of its
// scale; one that isn't refuses the form (a hidden row built on it would be wrong).
function hiddenRows(L, J, M, at, scan, blockOf, nI) {
  const rows = [], compressions = new Map(), unpinned = [];
  for (const cl of L.closures ?? []) {
    if (cl.free < 0) continue; // (a liquid's pressure relation: λ̃'s own row, index 1)
    const name = L.keys[cl.slot];
    if (cl.terms.some(([t]) => L.kind[t] !== 'compression') || cl.terms.length > 1) return { reason: `the closure on ${name} has a term other than its region's compression, which the dissipation form's hidden constraints don't cover` };
    const t = cl.terms.length ? cl.terms[0][1] : 1;
    const storeRows = cl.stores.map(({ store, w }) => [store.row, w]);
    // (a store a contact holds has no balance row: what the box gains of it is the contact's supply, so
    // the box's hidden constraint reads λ, and its velocity is left free: named, for the reason)
    const held = cl.stores.find(({ store }) => store.row < 0 || store.row >= L.n);
    if (held) { unpinned.push(name); continue; }
    for (const [r] of storeRows) {
      if (L.stores.filter((st) => st.row === r).length !== 1) return { reason: `the closure on ${name} reads a store whose row ${L.keys[r]} holds another store, which the dissipation form's hidden constraints don't cover` };
    }
    // its row's Jacobian against Σ w·M_row + terms
    let worst = 0, scale = 0;
    const seen = new Set();
    const check = (s) => {
      if (seen.has(s)) return;
      seen.add(s);
      let v = at(J, cl.slot, s), size = Math.abs(v);
      for (const [r, w] of storeRows) { const q = w * at(M, r, s); v -= q; size += Math.abs(q); }
      for (const [k, w] of cl.terms) if (k === s) { v -= w; size += Math.abs(w); }
      worst = Math.max(worst, Math.abs(v)); scale = Math.max(scale, size);
    };
    scan(cl.slot, check);
    for (const [r] of storeRows) scan(r, check);
    if (!(worst <= 64 * Number.EPSILON * scale)) return { reason: `the closure on ${name} isn't Σ w·amount over its stores (${worst.toExponential(2)} of ${scale.toExponential(2)} off), which the dissipation form's hidden constraints rest on` };
    const coef = new Map();
    for (const [r, w] of storeRows) scan(r, (s) => { const v = at(J, r, s); if (v !== 0) coef.set(s, (coef.get(s) ?? 0) + (w / t) * v); });
    const blocks = new Set(storeRows.map(([r]) => (r >= nI ? -1 : blockOf[r])));
    if (blocks.size !== 1) return { reason: `the closure on ${name} sums stores of more than one block` };
    let delta = -1;
    if (cl.terms.length) {
      const k = cl.terms[0][0];
      if (!compressions.has(k)) compressions.set(k, compressions.size);
      delta = compressions.get(k);
    }
    rows.push({ name, coef, delta, block: [...blocks][0] });
  }
  return { rows, deltas: compressions.size, unpinned };
}

// symmetric scaling d·K·d toward unit row maxima (each sweep d_i /= √max_j |K_ij|), over the node
// blocks and, where there is one, the border (R: its columns G against the blocks' unknowns, its own
// block B, w wide), scaled in place: returns the blocks' scale and the border's (outer)
function ruiz(K, index, R = null, w = 0) {
  const nb = index.length, scale = index.map((l) => new Float64Array(l.length).fill(1)), outer = new Float64Array(w).fill(1);
  for (let sweep = 0; sweep < SWEEPS; sweep++) {
    const big = index.map((l) => new Float64Array(l.length)), bigB = new Float64Array(w);
    for (let b = 0; b < nb; b++) {
      const m = index[b].length, u = b + 1 < nb ? index[b + 1].length : 0;
      for (let i = 0; i < m; i++) {
        for (let j = 0; j < m; j++) big[b][i] = Math.max(big[b][i], Math.abs(K.diag[b][i * m + j]));
        for (let j = 0; j < u; j++) {
          const v = Math.abs(K.upper[b][i * u + j]);
          big[b][i] = Math.max(big[b][i], v);
          big[b + 1][j] = Math.max(big[b + 1][j], v);
        }
        for (let l = 0; l < w; l++) {
          const v = Math.abs(R.G[b][i * w + l]);
          big[b][i] = Math.max(big[b][i], v);
          bigB[l] = Math.max(bigB[l], v);
        }
      }
    }
    for (let l = 0; l < w; l++) for (let q = 0; q < w; q++) bigB[l] = Math.max(bigB[l], Math.abs(R.B[l * w + q]));
    const inv = (v) => (v > 0 && Number.isFinite(v) ? 1 / Math.sqrt(v) : 1);
    const d = big.map((l) => l.map(inv)), e = bigB.map(inv);
    applyScale(K, index, d, false);
    for (let b = 0; b < nb; b++) {
      for (let i = 0; i < scale[b].length; i++) {
        scale[b][i] *= d[b][i];
        for (let l = 0; l < w; l++) R.G[b][i * w + l] *= d[b][i] * e[l];
      }
    }
    for (let l = 0; l < w; l++) { outer[l] *= e[l]; for (let q = 0; q < w; q++) R.B[l * w + q] *= e[l] * e[q]; }
  }
  return { scale, outer };
}

// d·K·d; with reference, the variables' diagonal is left as it is (the reference store: 1 after scaling)
function applyScale(K, index, d, reference) {
  const nb = index.length;
  for (let b = 0; b < nb; b++) {
    const m = index[b].length, w = b + 1 < nb ? index[b + 1].length : 0;
    for (let i = 0; i < m; i++) {
      for (let j = 0; j < m; j++) if (!(reference && i === j && !index[b][i].con)) K.diag[b][i * m + j] *= d[b][i] * d[b][j];
      for (let j = 0; j < w; j++) K.upper[b][i * w + j] *= d[b][i] * d[b + 1][j];
    }
  }
}

// block LDLᵀ: S_b = K_bb − U_{b−1}ᵀ S_{b−1}⁺ U_{b−1}, each S_b diagonalised; Σ its signs is K's inertia.
// A border of nl law columns G (zero diagonal) rides along: G_b −= U_{b−1}ᵀ S_{b−1}⁺ G_{b−1}, the
// border's own block gathers −G_bᵀ S_b⁺ G_b, and it is diagonalised with the last block (a conserved
// direction spans the device, so its zero meets its law only there).
// keep, given: gets each block's inverse S⁺ with S⁺U and S⁺g, and the last's with the border.
function ldl(K, index, kind, G = null, nl = 0, tol = ZERO, B = null, keep = null) {
  const inverted = ({ values, vectors }, m, gross) => {
    const X = new Float64Array(m * m);
    for (let k = 0; k < m; k++) if (Math.abs(values[k]) > tol * gross) for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) X[i * m + j] += (vectors[i * m + k] * vectors[j * m + k]) / values[k];
    return X;
  };
  if (keep) keep.blocks = [];
  const nb = index.length;
  let last = nb - 1;
  while (last >= 0 && index[last].length === 0) last--;
  const border = B ? Float64Array.from(B) : new Float64Array(nl * nl);
  let negative = 0, zero = 0, gray = 0, work = 0, prev = null, borderGross = 0;
  for (const v of border) borderGross = Math.max(borderGross, Math.abs(v)); // prev: { m, inverse, g } of block b − 1
  for (let b = 0; b < nb; b++) {
    const m = index[b].length;
    if (m === 0) { prev = null; continue; }
    const S = Float64Array.from(K.diag[b]), g = nl ? Float64Array.from(G[b]) : null;
    let gross = 0;
    for (const v of S) gross = Math.max(gross, Math.abs(v));
    if (prev && prev.m) {
      const U = K.upper[b - 1], p = prev.m, X = prev.inverse;
      // S −= Uᵀ X U  (U is p × m), and g −= Uᵀ X g_prev
      const XU = new Float64Array(p * m);
      for (let i = 0; i < p; i++) for (let j = 0; j < m; j++) {
        let t = 0;
        for (let k = 0; k < p; k++) t += X[i * p + k] * U[k * m + j];
        XU[i * m + j] = t;
      }
      for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
        let t = 0, a = 0;
        for (let k = 0; k < p; k++) { const q = U[k * m + i] * XU[k * m + j]; t += q; a += Math.abs(q); }
        S[i * m + j] -= t;
        gross = Math.max(gross, a);
      }
      if (nl) for (let i = 0; i < m; i++) for (let l = 0; l < nl; l++) {
        let t = 0;
        for (let k = 0; k < p; k++) t += XU[k * m + i] * prev.g[k * nl + l];
        g[i * nl + l] -= t;
      }
    }
    for (let i = 0; i < m; i++) for (let j = 0; j < i; j++) S[i * m + j] = S[j * m + i] = (S[i * m + j] + S[j * m + i]) / 2;
    if (nl && b === last) {
      // the last block and the border together: [[S, g], [gᵀ, border]]
      const w = m + nl, T = new Float64Array(w * w);
      for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) T[i * w + j] = S[i * m + j];
      for (let i = 0; i < m; i++) for (let l = 0; l < nl; l++) {
        T[i * w + m + l] = T[(m + l) * w + i] = g[i * nl + l];
        gross = Math.max(gross, Math.abs(g[i * nl + l]));
      }
      for (let l = 0; l < nl; l++) for (let q = 0; q < nl; q++) T[(m + l) * w + m + q] = (border[l * nl + q] + border[q * nl + l]) / 2;
      gross = Math.max(gross, borderGross);
      const eig = jacobi(T, w), { values } = eig;
      work += w * w * w;
      if (keep) keep.last = { b, m, nl, inverse: inverted(eig, w, gross) };
      for (const e of values) {
        if (!Number.isFinite(e)) return { reason: `the ${kind} form's last pivot block, with its conserved amounts, is not finite` };
        if (Math.abs(e) <= tol * gross) zero++;
        else {
          if (Math.abs(e) <= MARGIN * gross) gray++;
          if (e < 0) negative++;
        }
      }
      return { negative, zero, gray, work };
    }
    const { values, vectors } = jacobi(S, m);
    work += m * m * m;
    const inverse = new Float64Array(m * m);
    const next = b + 1 < nb ? K.upper[b] : null, w = b + 1 < nb ? index[b + 1].length : 0;
    let reach = 0, reachG = 0;
    if (next) for (const v of next) reach = Math.max(reach, Math.abs(v));
    if (nl) for (const v of g) reachG = Math.max(reachG, Math.abs(v));
    for (let k = 0; k < m; k++) {
      const e = values[k];
      if (!Number.isFinite(e)) return { reason: `the ${kind} form's pivot block in node block ${b} is not finite` };
      if (Math.abs(e) <= tol * gross) {
        zero++;
        // a null direction is allowed only if it stays in its block
        for (let j = 0; j < w; j++) {
          let t = 0;
          for (let i = 0; i < m; i++) t += vectors[i * m + k] * next[i * w + j];
          if (Math.abs(t) > REACH * reach) return { reason: `the ${kind} form is singular in node block ${b}, in a direction that reaches the next block` };
        }
        for (let l = 0; l < nl; l++) {
          let t = 0;
          for (let i = 0; i < m; i++) t += vectors[i * m + k] * g[i * nl + l];
          if (Math.abs(t) > REACH * reachG) return { reason: `the ${kind} form is singular in node block ${b}, in a direction a conserved amount reaches` };
        }
        continue;
      }
      if (Math.abs(e) <= MARGIN * gross) gray++;
      if (e < 0) negative++;
      for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) inverse[i * m + j] += (vectors[i * m + k] * vectors[j * m + k]) / e;
    }
    if (nl) for (let l = 0; l < nl; l++) for (let q = 0; q < nl; q++) {
      let t = 0, a = 0;
      for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const v = g[i * nl + l] * inverse[i * m + j] * g[j * nl + q]; t += v; a += Math.abs(v); }
      border[l * nl + q] -= t;
      borderGross = Math.max(borderGross, a);
    }
    prev = { m, inverse, g };
    if (keep) {
      const onto = (R, width) => { const X = new Float64Array(m * width); for (let i = 0; i < m; i++) for (let k = 0; k < m; k++) { const v = inverse[i * m + k]; if (v !== 0) for (let j = 0; j < width; j++) X[i * width + j] += v * R[k * width + j]; } return X; };
      keep.blocks[b] = { m, inverse, XU: next ? onto(next, w) : null, XG: nl ? onto(g, nl) : null };
      if (b === last) keep.last = { b: -1, m: 0, nl: 0, inverse: new Float64Array(0) };
    }
  }
  return { negative, zero, gray, work };
}

// cyclic Jacobi on a small symmetric matrix (row-major, m × m): eigenvalues, and eigenvectors in columns
function jacobi(S, m) {
  const a = Float64Array.from(S), v = new Float64Array(m * m);
  for (let i = 0; i < m; i++) v[i * m + i] = 1;
  for (let sweep = 0; sweep < 64; sweep++) {
    let off = 0, diag = 0;
    for (let i = 0; i < m; i++) {
      diag += a[i * m + i] * a[i * m + i];
      for (let j = i + 1; j < m; j++) off += a[i * m + j] * a[i * m + j];
    }
    if (!(off > 1e-34 * diag)) break;
    for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) {
      const apq = a[p * m + q];
      if (apq === 0) continue;
      const theta = (a[q * m + q] - a[p * m + p]) / (2 * apq);
      const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.hypot(1, theta));
      const c = 1 / Math.hypot(1, t), s = t * c;
      for (let k = 0; k < m; k++) {
        const kp = a[k * m + p], kq = a[k * m + q];
        a[k * m + p] = c * kp - s * kq;
        a[k * m + q] = s * kp + c * kq;
      }
      for (let k = 0; k < m; k++) {
        const pk = a[p * m + k], qk = a[q * m + k];
        a[p * m + k] = c * pk - s * qk;
        a[q * m + k] = s * pk + c * qk;
      }
      for (let k = 0; k < m; k++) {
        const kp = v[k * m + p], kq = v[k * m + q];
        v[k * m + p] = c * kp - s * kq;
        v[k * m + q] = s * kp + c * kq;
      }
    }
  }
  return { values: Array.from({ length: m }, (_, i) => a[i * m + i]), vectors: v };
}
